#!/usr/bin/env python3
"""Fetch two cross-taxon sequence panels from NCBI nuccore.

Shipped with an example configuration (gyrA as the chromosomal species
marker, blaTEM-1 as the mobile resistance determinant). Everything that is
target-specific lives in the CONFIGURATION block below and can be overridden
from a JSON file named by the LAMP_CONFIG environment variable.

FASTA is cached under output/specificity/cache/ keyed by panel group, so a
re-run costs no network. Run directly:  python3 scripts/fetch_panel.py
"""
import json
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "output" / "specificity" / "cache"

# No API key available -> NCBI's anonymous ceiling is 3 requests/second.
# Sitting exactly on the ceiling makes efetch hand back empty 200 bodies, so
# the interval is set a shade below it.
_RATE_LOCK = threading.Lock()
_LAST = [0.0]
MIN_INTERVAL = 0.45


# --------------------------------------------------------------- CONFIGURATION
# Panel A is the chromosomal marker used for species identification; panel B is
# the mobile determinant. Both labels are arbitrary and only name the outputs.
SPECIES_PANEL = "gyrA"
DETERMINANT_PANEL = "blaTEM1"
# Entrez fragments. The species marker is searched by gene name; the
# determinant by gene name OR free text, because allele records vary.
SPECIES_GENE = "gyrA"
DETERMINANT_TERM = "(blaTEM-1[Gene] OR blaTEM[All Fields])"
SPECIES_SLEN = (1500, 3500)
DETERMINANT_SLEN = (600, 20000)
INCLUDE_SYNTHETIC = True   # cloning vectors carry mobile resistance genes
MAX_RECORD_NT = 50_000     # drop assemblies and long scaffolds

SPECIES_PANEL_TAXA = [
    "Klebsiella pneumoniae",
    "Klebsiella variicola",
    "Klebsiella quasipneumoniae",
    "Klebsiella quasivariicola",
    "Klebsiella africana",
    "Klebsiella oxytoca",
    "Klebsiella michiganensis",
    "Klebsiella grimontii",
    "Klebsiella aerogenes",
    "Escherichia coli",
    "Enterobacter cloacae",
    "Citrobacter freundii",
    "Salmonella enterica",
    "Serratia marcescens",
    "Proteus mirabilis",
    "Raoultella ornithinolytica",
]

DETERMINANT_PANEL_GENERA = [
    "Klebsiella",
    "Escherichia",
    "Salmonella",
    "Enterobacter",
    "Citrobacter",
    "Acinetobacter",
    "Pseudomonas",
    "Shigella",
]

# Reference records the binding layout is learned from. Replace them with the
# records your own primer sets were designed on.
REFERENCES = {
    # gyrA from a public RefSeq genome, with 200 nt of flank.
    "species_reference": ("NC_016845.1", 3735897, 3738930),
    # Public RefSeq blaTEM-1 record.
    "determinant_reference": ("NG_050145.1", 1, 1061),
}


def _throttle():
    with _RATE_LOCK:
        wait = MIN_INTERVAL - (time.monotonic() - _LAST[0])
        if wait > 0:
            time.sleep(wait)
        _LAST[0] = time.monotonic()


def _get(endpoint, **params):
    """One E-utilities call, rate limited, with backoff on 429/5xx."""
    url = f"{EUTILS}/{endpoint}.fcgi?" + urllib.parse.urlencode(params)
    last = 6
    for attempt in range(last + 1):
        _throttle()
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or attempt == last:
                raise
        except (urllib.error.URLError, TimeoutError):
            if attempt == last:
                raise
        time.sleep(2 ** attempt)
    raise RuntimeError(f"giving up on {endpoint}")


def esearch_ids(term, retmax):
    raw = _get("esearch", db="nuccore", term=term, retmax=retmax, retmode="json")
    return json.loads(raw)["esearchresult"].get("idlist", [])


def efetch_fasta(ids):
    """efetch can answer 200 with an empty body when NCBI is busy; retry until
    every requested record is actually in the FASTA."""
    if not ids:
        return ""
    for attempt in range(5):
        fasta = _get("efetch", db="nuccore", id=",".join(ids), rettype="fasta",
                     retmode="text")
        if fasta.count(">") >= len(ids):
            return fasta
        time.sleep(1 + 2 * attempt)
    raise RuntimeError(f"efetch returned {fasta.count('>')}/{len(ids)} records")


def fetch_group(name, term, retmax, fallback=None):
    """Return FASTA text for one panel group, from cache when present."""
    path = CACHE / f"{name}.fasta"
    # An empty cached file is a real answer: the search found nothing. efetch
    # raises rather than caching a truncated reply, so this cannot mask a loss.
    if path.exists():
        return path.read_text()
    ids = esearch_ids(term, retmax)
    if len(ids) < 4 and fallback:
        ids = sorted(set(ids) | set(esearch_ids(fallback, retmax)))
    fasta = efetch_fasta(ids)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(fasta)
    return fasta


# NCBI records some taxa under a reclassified name; accept either spelling.
ORGANISM_ALIASES = {
    "Raoultella ornithinolytica": ("Raoultella ornithinolytica",
                                   "Klebsiella ornithinolytica"),
}


SPECIES_CDS_NT = 2634     # gyrA coding sequence
MIN_RECORD_FRACTION = 0.9  # a shorter record cannot hold F3..B3
MIN_GENE_NT = int(MIN_RECORD_FRACTION * SPECIES_CDS_NT)

from lamp_config import apply as _apply_config  # noqa: E402

_apply_config(globals(), (
    "SPECIES_PANEL", "DETERMINANT_PANEL", "SPECIES_GENE", "DETERMINANT_TERM",
    "SPECIES_SLEN", "DETERMINANT_SLEN", "INCLUDE_SYNTHETIC", "MAX_RECORD_NT",
    "SPECIES_PANEL_TAXA", "DETERMINANT_PANEL_GENERA", "ORGANISM_ALIASES",
    "REFERENCES", "SPECIES_CDS_NT", "MIN_RECORD_FRACTION",
))
MIN_GENE_NT = int(MIN_RECORD_FRACTION * SPECIES_CDS_NT)


def fetch_gene_regions(taxon, n_records=24, flank=300):
    """gyrA regions cut straight out of annotated genomes.

    Short partial gyrA entries covering only the QRDR dominate GenBank for the
    sister species and miss a LAMP target placed elsewhere in the gene. The Identical Protein Groups report lists, for every
    genome encoding a given GyrA protein, the nucleotide accession and the
    exact gene coordinates, which gives a full-length gene per genome.
    """
    name = f"{SPECIES_PANEL}gene__{taxon.replace(' ', '_')}"
    path = CACHE / f"{name}.fasta"
    if path.exists():
        return path.read_text()

    # 800:950[SLEN] keeps complete GyrA proteins (about 875 aa). Without it the
    # most relevant hits are partial fragments, whose genes are too short to
    # carry the target region.
    raw = _get("esearch", db="protein", retmax=20, retmode="json",
               term=f'"{taxon}"[Organism] AND "DNA gyrase subunit A"[Title] '
                    f'AND 800:950[SLEN]')
    ids = json.loads(raw)["esearchresult"].get("idlist", [])
    if not ids:
        raw = _get("esearch", db="protein", retmax=20, retmode="json",
                   term=f'"{taxon}"[Organism] AND gyrA[Gene] AND 800:950[SLEN]')
        ids = json.loads(raw)["esearchresult"].get("idlist", [])

    chunks, regions = [], []
    names = ORGANISM_ALIASES.get(taxon, (taxon,))
    by_protein, seen_assembly = {}, set()
    # A single widespread GyrA can be shared by hundreds of thousands of
    # genomes, so take the groups one at a time and stop once there are enough
    # candidates, rather than pulling every table up front.
    for n_done, pid in enumerate(ids[:8], start=1):
        table = _get("efetch", db="protein", id=pid, rettype="ipg",
                     retmode="text")
        for line in table.splitlines()[1:]:
            # Trailing Strain/Assembly fields can be absent, so index defensively.
            col = line.split("\t")
            if len(col) < 9 or not col[8].startswith(names):
                continue
            acc, lo, hi = col[2], col[3], col[4]
            # Assembly is blank on many INSDC rows; fall back to the accession
            # so distinct genomes are not collapsed onto one empty key. The
            # same genome is listed twice, once under RefSeq and once under
            # INSDC, so strip the RefSeq prefix before comparing.
            assembly = (col[10] if len(col) > 10 else "") or acc
            key = assembly.split("_", 1)[-1] if assembly[:3] in ("NZ_", "NC_") \
                else assembly
            key = key.split(".")[0]
            if not acc or not lo.isdigit() or key in seen_assembly:
                continue
            # Many entries annotate only a fragment of gyrA on a short contig.
            # A fragment cannot contain the target region, so skip it here
            # rather than spend a request fetching it.
            if abs(int(hi) - int(lo)) < MIN_GENE_NT:
                continue
            seen_assembly.add(key)
            by_protein.setdefault(col[6], []).append((acc, int(lo), int(hi)))

        if n_done >= 2 and sum(map(len, by_protein.values())) >= 2 * n_records:
            break

    # A gene near the edge of a short WGS contig comes back clipped and is
    # then too short to span the target, so take complete chromosomes first.
    for rows in by_protein.values():
        rows.sort(key=lambda r: not r[0].startswith(
            ("NC_", "NZ_CP", "NZ_AP", "CP", "AP", "U0")))

    # Round-robin across the distinct GyrA variants so the sample spans
    # the protein diversity of the taxon rather than one allele's genomes.
    groups = list(by_protein.values())
    for rank in range(max((len(g) for g in groups), default=0)):
        for group in groups:
            if rank < len(group):
                regions.append(group[rank])

    # A gene sitting at the edge of a short WGS contig comes back clipped and
    # cannot span the target, so keep working down the candidates until enough
    # records carry the whole gene.
    attempts = 0
    for acc, lo, hi in regions:
        if len(chunks) >= n_records or attempts >= 3 * n_records:
            break
        attempts += 1
        lo, hi = sorted((lo, hi))
        text = _get("efetch", db="nuccore", id=acc, rettype="fasta",
                    retmode="text", seq_start=max(1, lo - flank),
                    seq_stop=hi + flank)
        if ">" in text and len(text) - text.index("\n") >= hi - lo:
            chunks.append(text.strip())
    fasta = "\n".join(chunks) + ("\n" if chunks else "")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(fasta)
    return fasta


def fetch_reference(name):
    acc, start, stop = REFERENCES[name]
    path = CACHE / f"{name}.fasta"
    if path.exists() and path.stat().st_size > 0:
        return path.read_text()
    fasta = _get("efetch", db="nuccore", id=acc, rettype="fasta", retmode="text",
                 seq_start=start, seq_stop=stop)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(fasta)
    return fasta


def parse_fasta(text):
    """[(accession, header, sequence_upper), ...]"""
    out, acc, hdr, seq = [], None, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc:
                out.append((acc, hdr, "".join(seq).upper()))
            hdr = line[1:].strip()
            acc = hdr.split()[0]
            seq = []
        elif line.strip():
            seq.append(line.strip())
    if acc:
        out.append((acc, hdr, "".join(seq).upper()))
    return out


# wgs[Filter] drops whole-genome-shotgun *master* records: they match on the
# nominal SLEN but carry no retrievable sequence.
def species_term(taxon):
    lo, hi = SPECIES_SLEN
    return (f'"{taxon}"[Organism] AND {SPECIES_GENE}[Gene] AND {lo}:{hi}[SLEN] '
            f'NOT wgs[Filter]')


def species_fallback(taxon):
    """Rare species have few [Gene]-indexed records; widen to free text."""
    lo, hi = SPECIES_SLEN
    return (f'"{taxon}"[Organism] AND {SPECIES_GENE}[All Fields] '
            f'AND {lo}:{hi}[SLEN] NOT wgs[Filter]')


def determinant_term(genus):
    lo, hi = DETERMINANT_SLEN
    return (f'"{genus}"[Organism] AND {DETERMINANT_TERM} '
            f'AND {lo}:{hi}[SLEN] NOT wgs[Filter]')


def synthetic_term():
    lo, hi = DETERMINANT_SLEN
    return ('("synthetic construct"[Organism] OR "Cloning vector"[Title]) '
            f'AND {DETERMINANT_TERM} AND {lo}:{hi}[SLEN] NOT wgs[Filter]')


def build_panels(per_taxon=12, per_host=20):
    """Fetch both panels. Returns dict: panel -> group -> [(acc, hdr, seq)]."""
    jobs = [(f"{SPECIES_PANEL}__{t.replace(' ', '_')}", species_term(t), per_taxon,
             species_fallback(t)) for t in SPECIES_PANEL_TAXA]
    jobs += [(f"{DETERMINANT_PANEL}__{g}", determinant_term(g), per_host, None)
             for g in DETERMINANT_PANEL_GENERA]
    if INCLUDE_SYNTHETIC:
        jobs.append((f"{DETERMINANT_PANEL}__Synthetic_vector", synthetic_term(),
                     per_host, None))

    with ThreadPoolExecutor(max_workers=3) as pool:
        texts = list(pool.map(lambda j: fetch_group(*j), jobs))
        gene_texts = list(pool.map(fetch_gene_regions, SPECIES_PANEL_TAXA))

    panels = {SPECIES_PANEL: {}, DETERMINANT_PANEL: {}}
    for job, text in zip(jobs, texts):
        name = job[0]
        panel, group = name.split("__", 1)
        recs = parse_fasta(text)
        # Drop assemblies/long scaffolds: they bloat the scan without adding taxa.
        recs = [r for r in recs if len(r[2]) <= MAX_RECORD_NT]
        panels[panel][group.replace("_", " ")] = recs

    for taxon, text in zip(SPECIES_PANEL_TAXA, gene_texts):
        recs = panels[SPECIES_PANEL].setdefault(taxon, [])
        seen = {r[2] for r in recs}
        for rec in parse_fasta(text):
            if len(rec[2]) <= MAX_RECORD_NT and rec[2] not in seen:
                seen.add(rec[2])
                recs.append(rec)

    for key, panel in (("species_reference", SPECIES_PANEL),
                       ("determinant_reference", DETERMINANT_PANEL)):
        panels[panel]["__reference__"] = parse_fasta(fetch_reference(key))
    return panels


def main():
    panels = build_panels()
    lines = []
    for panel, groups in panels.items():
        for group, recs in sorted(groups.items()):
            lines.append(f"{panel}\t{group}\t{len(recs)}\t"
                         + ",".join(a for a, _, _ in recs))
            print(f"{panel:9s} {group:30s} {len(recs):3d} records")
    total = sum(len(r) for g in panels.values() for r in g.values())
    print(f"total records: {total}")
    (CACHE.parent / "panel_accessions.tsv").write_text("\n".join(lines) + "\n")
    return panels


if __name__ == "__main__":
    sys.exit(0 if main() else 0)

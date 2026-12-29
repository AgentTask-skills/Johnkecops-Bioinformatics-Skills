#!/usr/bin/env python3
"""Exact in-silico LAMP primer-binding model for two primer sets.

Every primer component is aligned to both strands of every target by an
exhaustive ungapped scan, and a LAMP product is called only when all six sites
are present, correctly ordered, correctly spaced and free of mismatches in the
3'-terminal extension-blocking zone. Single-component homology, which is what a
BLAST hit reports, is not sufficient.

Run:  python3 scripts/primer_specificity.py
"""
import csv
import json
import multiprocessing as mp
import statistics
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_panel import build_panels  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "output" / "specificity"

COMPONENTS = ("F3", "F2", "F1c", "B1c", "B2", "B3")

# No primers ship with the skill. Supply them through LAMP_CONFIG as
# {"gyrA": {"F3": ..., "F2": ..., ...}, "blaTEM1": {...}}.
PRIMER_SETS = {}

# Acceptance thresholds for a predicted LAMP product.
MAX_MISMATCH = 2          # per component, over the whole oligo
# Length of the extension-blocking zone. It is measured from the 3' terminus of
# each oligonucleotide as designed. For F3, F2, B2 and B3 that terminus is the
# priming end directly. For F1c and B1c it is the end that self-primes once the
# dumbbell has formed, so the same rule applies to all six.
THREE_PRIME_NT = 5
SPAN_MIN, SPAN_MAX = 120, 250   # F2 start to B2 end, nt

from lamp_config import apply as _apply_config  # noqa: E402

_apply_config(globals(), (
    "PRIMER_SETS", "MAX_MISMATCH", "THREE_PRIME_NT", "SPAN_MIN", "SPAN_MAX",
))

# Inclusion criterion, fixed in advance and applied to both panels: a record
# enters the analysis only if it is at least 90% of the reference coding
# sequence. Shorter entries - mostly QRDR fragments for gyrA - cannot contain
# the complete F3-to-B3 region, so scoring them would measure how much of the
# gene the database entry happens to cover rather than how well the primers
# match. CDS lengths: gyrA, 2634 nt; blaTEM-1, 861 nt.
REFERENCE_CDS_NT = {"gyrA": 2634, "blaTEM1": 861}
MIN_RECORD_FRACTION = 0.9

_COMP = str.maketrans("ACGTN", "TGCAN")


def check_primer_sets(sets):
    """Stop before any network call if a primer is missing or a placeholder."""
    for panel in REFERENCE_CDS_NT:
        for name in COMPONENTS:
            oligo = sets.get(panel, {}).get(name, "")
            if not oligo or set(oligo) - set("ACGT"):
                raise SystemExit(
                    f"PRIMER_SETS[{panel!r}][{name!r}] is not an ACGT sequence "
                    f"({oligo!r}); set it in the file named by LAMP_CONFIG")


def rc(seq):
    return seq.translate(_COMP)[::-1]


def _encode(seq):
    return np.frombuffer(seq.encode("ascii"), dtype=np.uint8)


def _scan_strand(oligo_arr, seq_arr):
    """Lowest Hamming distance of the oligo over one strand.

    Returns (mismatches, start, three_prime_mismatches) or None if the strand
    is shorter than the oligo. Ties resolve to the lowest start position,
    which is what argmin returns.
    """
    length = oligo_arr.size
    if seq_arr.size < length:
        return None
    windows = np.lib.stride_tricks.sliding_window_view(seq_arr, length)
    mism = (windows != oligo_arr).sum(axis=1)
    start = int(mism.argmin())
    tail = int((windows[start, -THREE_PRIME_NT:]
                != oligo_arr[-THREE_PRIME_NT:]).sum())
    return int(mism[start]), start, tail


def best_hit(oligo, seq, rc_seq=None):
    """Best ungapped alignment of one oligo against both strands of a target.

    The oligo is searched as written on each strand, which covers both relative
    orientations. The oligo's own 3' terminus therefore always maps to the
    right-hand edge of the matched window on the strand it matched.

    Returns a dict with mismatches, identity %, strand, the start on that
    strand, the footprint in plus-strand coordinates, and the number of
    mismatches inside the 3'-terminal extension-blocking zone.
    """
    rc_seq = rc(seq) if rc_seq is None else rc_seq
    arr = _encode(oligo)
    n, length = len(seq), len(oligo)

    plus = _scan_strand(arr, _encode(seq))
    minus = _scan_strand(arr, _encode(rc_seq))
    if plus is None and minus is None:
        return None
    # Keep the plus strand unless the minus strand is strictly better, so the
    # result is deterministic for a sequence that matches equally well on both.
    if plus is None or (minus is not None and minus[0] < plus[0]):
        mism, start, tail = minus
        strand = "-"
        plus_start, plus_end = n - start - length, n - start
    else:
        mism, start, tail = plus
        strand = "+"
        plus_start, plus_end = start, start + length

    return {
        "mismatches": mism,
        "identity": round(100.0 * (length - mism) / length, 2),
        "strand": strand,
        "start": start,
        "plus_start": plus_start,
        "plus_end": plus_end,
        "three_prime_mismatches": tail,
        "length": length,
    }


def learn_layout(oligos, ref_seq, tolerance=0):
    """Derive the template rule from a reference target.

    Records, for each component, the strand it binds relative to the strand F3
    binds (the sense strand), the 5'->3' order of the six sites along that
    strand, and the F2-start-to-B2-end span. Nothing about orientation is
    assumed; it is read off the reference.
    """
    rc_ref = rc(ref_seq)
    hits = {name: best_hit(seq, ref_seq, rc_ref) for name, seq in oligos.items()}
    missing = [n for n, h in hits.items() if h is None or h["mismatches"] > tolerance]
    if missing:
        worst = max((hits[n]["mismatches"] for n in missing if hits[n]), default=None)
        raise ValueError(f"no site within {tolerance} mismatches for {missing} "
                         f"(worst {worst})")

    sense = hits["F3"]["strand"]
    coords = _sense_coords(hits, len(ref_seq), sense)
    order = sorted(coords, key=lambda n: coords[n][0])
    return {
        "sense_strand_of_reference": sense,
        "relative_orientation": {n: ("same" if h["strand"] == sense else "opposite")
                                 for n, h in hits.items()},
        "order": order,
        "span": coords["B2"][1] - coords["F2"][0],
        "reference_positions": {n: coords[n][0] for n in order},
    }


def _sense_coords(hits, n, sense):
    """Footprints in coordinates running 5'->3' along the sense strand."""
    out = {}
    for name, h in hits.items():
        if sense == "+":
            out[name] = (h["plus_start"], h["plus_end"])
        else:
            out[name] = (n - h["plus_end"], n - h["plus_start"])
    return out


def evaluate(seq, oligos, layout):
    """Score one target sequence. Returns (per-component hits, verdict dict)."""
    rc_seq = rc(seq)
    hits = {name: best_hit(s, seq, rc_seq) for name, s in oligos.items()}
    if any(h is None for h in hits.values()):
        return hits, {"amplifiable": False, "reason": "sequence shorter than primer",
                      "sites_found": 0, "span": None}

    sites_found = sum(h["mismatches"] <= MAX_MISMATCH for h in hits.values())
    reasons = []
    if sites_found < len(oligos):
        reasons.append("missing site(s)")
    if any(h["three_prime_mismatches"] > 0 for h in hits.values()):
        reasons.append("3' terminal mismatch")

    sense = hits["F3"]["strand"]
    coords = _sense_coords(hits, len(seq), sense)
    if [n for n in sorted(coords, key=lambda x: coords[x][0])] != layout["order"]:
        reasons.append("sites out of order")
    for name, h in hits.items():
        expected = layout["relative_orientation"][name]
        actual = "same" if h["strand"] == sense else "opposite"
        if expected != actual:
            reasons.append(f"{name} on wrong strand")

    span = coords["B2"][1] - coords["F2"][0]
    if not (SPAN_MIN <= span <= SPAN_MAX):
        reasons.append("F2-B2 span out of range")

    return hits, {"amplifiable": not reasons,
                  "reason": "; ".join(reasons) or "all criteria met",
                  "sites_found": sites_found,
                  "span": span}


def _worker(job):
    group, acc, header, seq, panel = job
    oligos, layout = PRIMER_SETS[panel], _LAYOUTS[panel]
    hits, verdict = evaluate(seq, oligos, layout)
    rows = []
    for name in COMPONENTS:
        h = hits[name]
        rows.append({
            "panel": panel, "taxon": group, "accession": acc,
            "sequence_length": len(seq), "component": name,
            "mismatches": h["mismatches"] if h else "",
            "identity_percent": h["identity"] if h else "",
            "strand": h["strand"] if h else "",
            "start": h["plus_start"] if h else "",
            "three_prime_5nt_mismatches": h["three_prime_mismatches"] if h else "",
            "sites_found": verdict["sites_found"],
            "f2_b2_span": verdict["span"],
            "amplifiable": verdict["amplifiable"],
            "reason": verdict["reason"],
            "description": header,
        })
    return rows


_LAYOUTS = {}


def _init(layouts):
    global _LAYOUTS
    _LAYOUTS = layouts


def summarise(rows):
    """Per-taxon aggregates: n, median mismatches per component, identity
    range, and how many sequences are predicted amplifiable."""
    by_taxon = {}
    for r in rows:
        by_taxon.setdefault(r["taxon"], []).append(r)

    out = {}
    for taxon, trows in by_taxon.items():
        seqs = {}
        for r in trows:
            seqs.setdefault(r["accession"], {})[r["component"]] = r
        n = len(seqs)
        per_comp = {}
        for name in COMPONENTS:
            mm = [s[name]["mismatches"] for s in seqs.values() if name in s]
            ident = [s[name]["identity_percent"] for s in seqs.values() if name in s]
            per_comp[name] = {
                "median_mismatches": statistics.median(mm) if mm else None,
                "min_identity": min(ident) if ident else None,
                "max_identity": max(ident) if ident else None,
                "n_with_3prime_mismatch": sum(
                    s[name]["three_prime_5nt_mismatches"] > 0
                    for s in seqs.values() if name in s),
            }
        # Which components block extension, and how many sequences are kept out
        # by a 3'-terminal mismatch and nothing else. Where that number is high
        # the taxon is separated by very little.
        blocking = [c for c in COMPONENTS
                    if n and per_comp[c]["n_with_3prime_mismatch"] == n]
        only_3prime = sum(
            1 for s in seqs.values()
            if next(iter(s.values()))["reason"] == "3' terminal mismatch")
        amp = sum(1 for s in seqs.values()
                  if next(iter(s.values()))["amplifiable"])
        all_six = sum(1 for s in seqs.values()
                      if next(iter(s.values()))["sites_found"] == len(COMPONENTS))
        out[taxon] = {
            "n_sequences": n,
            "components": per_comp,
            "n_all_six_sites": all_six,
            "percent_all_six_sites": round(100.0 * all_six / n, 1) if n else 0.0,
            "n_amplifiable": amp,
            "percent_amplifiable": round(100.0 * amp / n, 1) if n else 0.0,
            "components_blocking_every_sequence": blocking,
            "n_excluded_by_3prime_mismatch_only": only_3prime,
            "accessions": sorted(seqs),
        }
    return out


def run_panel(panel, groups, pool):
    floor = int(REFERENCE_CDS_NT[panel] * MIN_RECORD_FRACTION)
    jobs, excluded = [], {}
    for group, recs in groups.items():
        if group == "__reference__":
            continue
        kept = [r for r in recs if len(r[2]) >= floor]
        excluded[group] = len(recs) - len(kept)
        jobs += [(group, acc, header, seq, panel) for acc, header, seq in kept]
    rows = [r for batch in pool.map(_worker, jobs, chunksize=4) for r in batch]
    return rows, {"min_record_nt": floor, "excluded_per_group": excluded}


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    check_primer_sets(PRIMER_SETS)
    started = time.time()
    panels = build_panels()

    layouts, layout_notes, summary_extra = {}, {}, {}
    for panel in PRIMER_SETS:
        oligos = PRIMER_SETS[panel]
        ref = panels[panel]["__reference__"][0]
        try:
            layouts[panel] = learn_layout(oligos, ref[2])
            layout_notes[panel] = f"learned from stated reference {ref[0]}"
        except ValueError as exc:
            # The stated reference does not carry the sites. Fall back to the
            # panel sequence that matches best and say so in the output.
            best, best_score = None, None
            for group, recs in panels[panel].items():
                if group == "__reference__":
                    continue
                for acc, _, seq in recs:
                    rc_seq = rc(seq)
                    score = sum(best_hit(o, seq, rc_seq)["mismatches"]
                                for o in oligos.values())
                    if best_score is None or score < best_score:
                        best, best_score = (acc, seq), score
            layouts[panel] = learn_layout(oligos, best[1], tolerance=MAX_MISMATCH)
            layout_notes[panel] = (f"stated reference {ref[0]} rejected: {exc}. "
                                   f"Layout learned instead from the best-matching "
                                   f"panel record {best[0]} "
                                   f"({best_score} mismatches over all six "
                                   f"components).")
            summary_extra[panel] = {
                "stated_reference": ref[0],
                "stated_reference_hits": {
                    n: best_hit(o, ref[2]) for n, o in oligos.items()},
            }
        print(f"{panel}: {layout_notes[panel]}")
        print(f"  order {' < '.join(layouts[panel]['order'])}, "
              f"span {layouts[panel]['span']} nt")

    with mp.Pool(8, initializer=_init, initargs=(layouts,)) as pool:
        gyra_rows, gyra_incl = run_panel("gyrA", panels["gyrA"], pool)
        blatem_rows, blatem_incl = run_panel("blaTEM1", panels["blaTEM1"], pool)

    write_csv(OUT / "gyrA_cross_taxon.csv", gyra_rows)
    write_csv(OUT / "blaTEM1_cross_taxon.csv", blatem_rows)

    summary = {
        "criteria": {
            "max_mismatches_per_component": MAX_MISMATCH,
            "three_prime_zone_nt": THREE_PRIME_NT,
            "three_prime_mismatches_allowed": 0,
            "f2_b2_span_nt": [SPAN_MIN, SPAN_MAX],
            "min_record_fraction_of_cds": MIN_RECORD_FRACTION,
        },
        "inclusion": {"gyrA": gyra_incl, "blaTEM1": blatem_incl},
        "layouts": {p: {**layouts[p], "note": layout_notes[p],
                        **summary_extra.get(p, {})} for p in layouts},
        "gyrA": summarise(gyra_rows),
        "blaTEM1": summarise(blatem_rows),
        "runtime_seconds": round(time.time() - started, 1),
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))

    print(f"\n{len(gyra_rows)//6} gyrA and {len(blatem_rows)//6} blaTEM-1 "
          f"sequences scanned in {summary['runtime_seconds']} s")
    for panel in ("gyrA", "blaTEM1"):
        print(f"\n-- {panel} --")
        for taxon, s in sorted(summary[panel].items()):
            print(f"  {taxon:28s} n={s['n_sequences']:3d}  "
                  f"all six sites {s['percent_all_six_sites']:5.1f}%  "
                  f"amplifiable {s['percent_amplifiable']:5.1f}%")
    return summary


if __name__ == "__main__":
    main()

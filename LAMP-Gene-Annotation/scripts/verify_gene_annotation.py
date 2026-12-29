#!/usr/bin/env python3
"""Check that an accession or locus tag really is the gene it is cited as.

Manuscripts routinely cite a locus tag as the design template for a primer set
without anyone re-reading the annotation. A locus tag that sits next to the gene
of interest, or that shares a functional class with it, is easy to mistake for
it. The primers can then be right while the citation is wrong, which is the
harder error to notice.

Usage:
    python3 verify_gene_annotation.py --locus LOCUS_TAG --expect GENE
    python3 verify_gene_annotation.py --accession ACCESSION --expect GENE
    python3 verify_gene_annotation.py --accession ACCESSION --region START STOP \
        --oligos F3_SEQUENCE F2_SEQUENCE

With --oligos the script also reports the best ungapped match of each
oligonucleotide against the record, which is the direct test of whether the
cited region can be the design template at all.
"""

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
MIN_INTERVAL = 0.45  # anonymous NCBI ceiling is 3 req/s; stay under it
_last = [0.0]


def _get(endpoint, **params):
    wait = MIN_INTERVAL - (time.monotonic() - _last[0])
    if wait > 0:
        time.sleep(wait)
    _last[0] = time.monotonic()
    url = f"{EUTILS}/{endpoint}.fcgi?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "lamp-gene-annotation"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                return fh.read().decode("utf-8", "replace")
        except Exception:
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)


def lookup_locus(locus):
    res = json.loads(_get("esearch", db="gene", term=locus, retmode="json"))
    ids = res["esearchresult"].get("idlist", [])
    if not ids:
        return None
    summary = json.loads(_get("esummary", db="gene", id=ids[0], retmode="json"))
    rec = summary["result"][ids[0]]
    info = (rec.get("genomicinfo") or [{}])[0]
    return {
        "uid": ids[0],
        "symbol": rec.get("name"),
        "description": rec.get("description"),
        "aliases": rec.get("otheraliases"),
        "organism": (rec.get("organism") or {}).get("scientificname"),
        "accession": info.get("chraccver"),
        "start": info.get("chrstart"),
        "stop": info.get("chrstop"),
    }


def fetch_fasta(accession, region=None):
    params = dict(db="nuccore", id=accession, rettype="fasta", retmode="text")
    if region:
        params["seq_start"], params["seq_stop"] = region
    text = _get("efetch", **params)
    lines = text.splitlines()
    header = lines[0][1:] if lines and lines[0].startswith(">") else ""
    return header, "".join(lines[1:]).upper()


_COMP = str.maketrans("ACGTN", "TGCAN")


def rc(seq):
    return seq.translate(_COMP)[::-1]


def best_match(oligo, target):
    """Fewest-mismatch ungapped hit of `oligo` on either strand of `target`."""
    best = None
    for strand, probe in (("+", oligo), ("-", rc(oligo))):
        n = len(probe)
        for i in range(len(target) - n + 1):
            mm = sum(1 for a, b in zip(target[i:i + n], probe) if a != b)
            if best is None or mm < best["mismatches"]:
                best = {
                    "mismatches": mm,
                    "identity": round(100 * (n - mm) / n, 2),
                    "strand": strand,
                    "start": i,
                }
                if mm == 0:
                    return best
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--locus", help="locus tag as indexed by NCBI Gene")
    ap.add_argument("--accession", help="nucleotide accession")
    ap.add_argument("--region", nargs=2, type=int, metavar=("START", "STOP"))
    ap.add_argument("--expect", help="gene symbol or fragment the record should name")
    ap.add_argument("--oligos", nargs="*", default=[], help="primer sequences to test")
    args = ap.parse_args()

    if not args.locus and not args.accession:
        ap.error("give --locus or --accession")

    verdict = 0

    if args.locus:
        rec = lookup_locus(args.locus)
        if rec is None:
            print(f"{args.locus}: not found in NCBI Gene")
            return 2
        print(f"locus      : {args.locus}")
        print(f"symbol     : {rec['symbol']}")
        print(f"description: {rec['description']}")
        print(f"organism   : {rec['organism']}")
        print(f"record     : {rec['accession']} {rec['start']}..{rec['stop']}")
        if args.expect:
            hay = " ".join(
                str(rec.get(k) or "") for k in ("symbol", "description", "aliases")
            ).lower()
            ok = args.expect.lower() in hay
            print(f"expected   : {args.expect} -> {'MATCH' if ok else 'MISMATCH'}")
            if not ok:
                print(
                    "  the cited locus is not the gene it is cited as; correct the "
                    "citation before using this record as a design template"
                )
                verdict = 1
        if not args.accession:
            args.accession = rec["accession"]
            if rec["start"] and rec["stop"]:
                lo, hi = sorted((int(rec["start"]), int(rec["stop"])))
                args.region = [max(1, lo - 200), hi + 200]

    if args.accession:
        header, seq = fetch_fasta(args.accession, args.region)
        print(f"\nrecord     : {header[:110]}")
        print(f"length     : {len(seq)} nt")
        if args.expect and args.expect.lower() not in header.lower():
            print(
                f"note       : '{args.expect}' does not appear in the record title"
            )
        for oligo in args.oligos:
            hit = best_match(oligo.upper(), seq)
            flag = "" if hit["mismatches"] <= 2 else "   <-- does not bind"
            print(
                f"  {oligo:<24} {hit['mismatches']:>2} mismatch(es)  "
                f"{hit['identity']:>6.2f}%  strand {hit['strand']}{flag}"
            )
            if hit["mismatches"] > 2:
                verdict = 1
        if args.oligos and verdict:
            print(
                "\nAt least one oligonucleotide does not bind this record. If the "
                "oligos match the intended gene elsewhere, the record is wrong, "
                "not the primers."
            )
    return verdict


if __name__ == "__main__":
    sys.exit(main())

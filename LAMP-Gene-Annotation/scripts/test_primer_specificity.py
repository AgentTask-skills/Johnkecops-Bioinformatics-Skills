#!/usr/bin/env python3
"""Checks for the LAMP binding model, on synthetic templates of known truth.

Runs standalone:  python3 scripts/test_primer_specificity.py
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

from primer_specificity import (  # noqa: E402
    COMPONENTS, best_hit, check_primer_sets, evaluate, learn_layout, rc,
)

# Gaps between the six footprints of the synthetic template.
GAPS = {"F2": 10, "F1c": 30, "B1c": 15, "B2": 40, "B3": 5}
# On the sense strand F1c, B2 and B3 appear as their reverse complements.
FLIPPED = {"F1c", "B2", "B3"}
ORDER = ["F3", "F2", "F1c", "B1c", "B2", "B3"]


def filler(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


# Random 20-mers: they target no real gene.
OLIGOS = {name: filler(20, 1000 + i) for i, name in enumerate(COMPONENTS)}


def build_template(order=ORDER, gaps=None, seed=1):
    """Assemble a template carrying the six sites, and report where each sits."""
    gaps = {**GAPS, **(gaps or {})}
    parts, positions, pos = [filler(120, seed)], {}, 120
    for i, name in enumerate(order):
        if i:
            gap = gaps[name]
            parts.append(filler(gap, seed + i + 1))
            pos += gap
        block = rc(OLIGOS[name]) if name in FLIPPED else OLIGOS[name]
        positions[name] = pos
        parts.append(block)
        pos += len(block)
    parts.append(filler(120, seed + 99))
    return "".join(parts), positions


def mutate(seq, index, base=None):
    old = seq[index]
    new = base or next(b for b in "ACGT" if b != old)
    return seq[:index] + new + seq[index + 1:]


def check(name, condition):
    assert condition, f"FAILED: {name}"
    print(f"  ok  {name}")


def main():
    template, pos = build_template()
    layout = learn_layout(OLIGOS, template)

    print("layout learned from synthetic template")
    check("six sites in canonical order",
          layout["order"] == ORDER)
    check("F2-B2 span is 165 nt as built", layout["span"] == 165)
    check("F1c, B2 and B3 bind the strand opposite F3",
          {n for n, v in layout["relative_orientation"].items()
           if v == "opposite"} == FLIPPED)

    print("perfect template")
    hits, verdict = evaluate(template, OLIGOS, layout)
    check("amplifiable", verdict["amplifiable"] is True)
    check("every component at 100% identity",
          all(h["identity"] == 100.0 for h in hits.values()))
    check("all six sites counted", verdict["sites_found"] == 6)

    print("one internal mismatch in F2")
    # Middle of the F2 footprint, well clear of the 3'-terminal zone.
    internal = mutate(template, pos["F2"] + 8)
    hits, verdict = evaluate(internal, OLIGOS, layout)
    check("F2 site still found", hits["F2"]["mismatches"] == 1)
    check("mismatch is outside the 3' zone",
          hits["F2"]["three_prime_mismatches"] == 0)
    check("still amplifiable", verdict["amplifiable"] is True)

    print("one mismatch at the 3'-terminal base of F2")
    terminal = mutate(template, pos["F2"] + len(OLIGOS["F2"]) - 1)
    hits, verdict = evaluate(terminal, OLIGOS, layout)
    check("F2 site still found", hits["F2"]["mismatches"] == 1)
    check("mismatch lands in the 3' zone",
          hits["F2"]["three_prime_mismatches"] == 1)
    check("not amplifiable", verdict["amplifiable"] is False)
    check("reason names the 3' terminal mismatch",
          "3' terminal mismatch" in verdict["reason"])

    print("sites out of order")
    shuffled, _ = build_template(order=["F3", "B1c", "F1c", "F2", "B2", "B3"],
                                 gaps={"B1c": 10, "F1c": 30, "F2": 15})
    _, verdict = evaluate(shuffled, OLIGOS, layout)
    check("not amplifiable", verdict["amplifiable"] is False)
    check("reason names the ordering", "out of order" in verdict["reason"])

    print("F2-B2 span stretched to about 400 nt")
    stretched, _ = build_template(gaps={"B2": 40 + 230})
    hits, verdict = evaluate(stretched, OLIGOS, layout)
    check("all six sites still present", verdict["sites_found"] == 6)
    check("span is out of range", verdict["span"] == 395)
    check("not amplifiable", verdict["amplifiable"] is False)
    check("reason names the span", "span out of range" in verdict["reason"])

    print("reverse-complemented template")
    flipped = rc(template)
    hits, verdict = evaluate(flipped, OLIGOS, layout)
    check("still amplifiable", verdict["amplifiable"] is True)
    check("F3 now detected on the minus strand", hits["F3"]["strand"] == "-")
    check("every component still at 100% identity",
          all(h["identity"] == 100.0 for h in hits.values()))

    print("best_hit basics")
    hit = best_hit("ACGTACGTAC", "TTTT" + "ACGTACGTAC" + "TTTT")
    check("exact hit scores zero mismatches", hit["mismatches"] == 0)
    check("exact hit reports its start", hit["plus_start"] == 4)
    check("oligo longer than target returns nothing",
          best_hit("ACGTACGTAC", "ACGT") is None)

    print("primer set validation")
    check_primer_sets({"gyrA": OLIGOS, "blaTEM1": OLIGOS})
    check("real sequences accepted", True)
    for label, bad in (("empty config", {}),
                       ("placeholder", {"gyrA": {**OLIGOS, "F3": "YOUR_F3_SEQUENCE"},
                                        "blaTEM1": OLIGOS})):
        try:
            check_primer_sets(bad)
        except SystemExit:
            rejected = True
        else:
            rejected = False
        check(f"{label} rejected", rejected)

    print("\nall checks passed")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Build output/specificity/RESULTS_FOR_MANUSCRIPT.md from summary.json.

Every number in the tables and in the prose is read from the analysis output,
so the text cannot drift away from the data.

Run:  python3 scripts/make_results.py
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "output" / "specificity"
COMPONENTS = ["F3", "F2", "F1c", "B1c", "B2", "B3"]

GYRA_ORDER = [
    "Klebsiella pneumoniae",
    "Klebsiella variicola",
    "Klebsiella quasipneumoniae",
    "Klebsiella quasivariicola",
    "Klebsiella africana",
    "Klebsiella oxytoca",
    "Klebsiella michiganensis",
    "Klebsiella grimontii",
    "Klebsiella aerogenes",
    "Raoultella ornithinolytica",
    "Escherichia coli",
    "Enterobacter cloacae",
    "Citrobacter freundii",
    "Salmonella enterica",
    "Serratia marcescens",
    "Proteus mirabilis",
]
KPC_COMPLEX = GYRA_ORDER[1:5]          # K. pneumoniae complex, excluding K. pneumoniae
OTHER_KLEBSIELLA = GYRA_ORDER[5:9]
OUTGROUP = GYRA_ORDER[9:]

BLATEM_ORDER = ["Klebsiella", "Escherichia", "Salmonella", "Enterobacter",
                "Citrobacter", "Shigella", "Acinetobacter", "Pseudomonas",
                "Synthetic vector"]
BLATEM_LABEL = {
    "Klebsiella": "*Klebsiella* spp.",
    "Escherichia": "*Escherichia* spp.",
    "Salmonella": "*Salmonella* spp.",
    "Enterobacter": "*Enterobacter* spp.",
    "Citrobacter": "*Citrobacter* spp.",
    "Shigella": "*Shigella* spp.",
    "Acinetobacter": "*Acinetobacter* spp.",
    "Pseudomonas": "*Pseudomonas* spp.",
    "Synthetic vector": "Synthetic constructs and cloning vectors",
}


def ital(taxon):
    return f"*{taxon}*"


def short(taxon):
    """*K. pneumoniae* rather than the full binomial, for running text."""
    genus, species = taxon.split(" ", 1)
    return f"*{genus[0]}. {species}*"


def join_and(items):
    items = list(items)
    if len(items) < 2:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def fmt(value):
    return "–" if value is None else f"{value:g}"


def blocking_sentence(gyra, near_miss, zone_nt):
    """Name the components whose 3'-terminal mismatch does the excluding."""
    parts = []
    for taxon in near_miss:
        st = gyra[taxon]
        blocking = st["components_blocking_every_sequence"]
        if not blocking:
            continue
        only = st["n_excluded_by_3prime_mismatch_only"]
        parts.append(f"{short(taxon)} by {join_and(blocking)} "
                     f"({only} of {st['n_sequences']} sequences excluded on "
                     f"that ground alone)")
    if not parts:
        return ""
    lead = (f"These sequences fail because one or more components carry a "
            f"mismatch inside the 3'-terminal {zone_nt} nt: {join_and(parts)}.")
    singles = [short(t) for t in near_miss
               if len(gyra[t]["components_blocking_every_sequence"]) == 1]
    if singles:
        lead += (f" For {join_and(singles)} a single terminal mismatch is the "
                 f"only thing that separates the taxon from the target.")
    return lead


def kp_medians(kp):
    """State the K. pneumoniae median mismatch load without assuming it is 0."""
    medians = {c: kp["components"][c]["median_mismatches"] for c in COMPONENTS}
    if set(medians.values()) == {0}:
        return ("Every one of the six components bound at a median of zero "
                "mismatches, that is at 100% identity.")
    worst = max(medians, key=lambda c: medians[c])
    return (f"The median mismatch load was {fmt(min(medians.values()))} to "
            f"{fmt(max(medians.values()))} nucleotides per component, highest "
            f"at {worst}.")


def conserved_components(stats):
    """Components whose median best-hit identity is 100%."""
    return [c for c in COMPONENTS
            if stats["components"][c]["median_mismatches"] == 0]


def species_table(gyra):
    head = ("| Taxon | n | F3 | F2 | F1c | B1c | B2 | B3 | All six sites (%) "
            "| Predicted amplifiable (%) |")
    rule = "|" + "---|" * 10
    lines = [head, rule]
    for taxon in GYRA_ORDER:
        s = gyra.get(taxon)
        if not s:
            continue
        medians = " | ".join(fmt(s["components"][c]["median_mismatches"])
                             for c in COMPONENTS)
        lines.append(f"| {ital(taxon)} | {s['n_sequences']} | {medians} | "
                     f"{s['percent_all_six_sites']:g} | "
                     f"{s['percent_amplifiable']:g} |")
    return "\n".join(lines)


def blatem_comment(group, s):
    pct = s["percent_amplifiable"]
    if pct >= 99:
        return "Priming predicted in every record examined"
    if pct == 0:
        return "No record carried a complete, correctly spaced site set"
    return (f"Priming predicted in {s['n_amplifiable']} of {s['n_sequences']} "
            f"records; the remainder carry divergent or truncated *bla*TEM "
            f"variants")


def host_table(blatem):
    lines = ["| Host group | n | Components with 100% identity | "
             "Predicted amplifiable (%) | Comment |",
             "|" + "---|" * 5]
    for group in BLATEM_ORDER:
        s = blatem.get(group)
        if not s:
            continue
        cons = conserved_components(s)
        label = f"{len(cons)}/6" + (f" ({', '.join(cons)})" if cons else "")
        lines.append(f"| {BLATEM_LABEL[group]} | {s['n_sequences']} | {label} | "
                     f"{s['percent_amplifiable']:g} | {blatem_comment(group, s)} |")
    return "\n".join(lines)


def accession_block(section, order, label=ital):
    lines = []
    for key in order:
        s = section.get(key)
        if not s:
            continue
        lines.append(f"**{label(key)}** (n = {s['n_sequences']})  ")
        lines.append(", ".join(s["accessions"]))
        lines.append("")
    return "\n".join(lines)


def main():
    data = json.loads((OUT / "summary.json").read_text())
    gyra, blatem = data["gyrA"], data["blaTEM1"]
    crit = data["criteria"]
    layout = data["layouts"]["gyrA"]
    bl_layout = data["layouts"]["blaTEM1"]

    n_gyra = sum(s["n_sequences"] for s in gyra.values())
    n_blatem = sum(s["n_sequences"] for s in blatem.values())
    kp = gyra["Klebsiella pneumoniae"]

    amplifiable_taxa = [t for t in GYRA_ORDER
                        if gyra.get(t, {}).get("percent_amplifiable", 0) > 0]
    non_kp_amplifiable = [t for t in amplifiable_taxa if t != "Klebsiella pneumoniae"]

    # Sister species that keep the whole site set without being amplifiable.
    near_miss = [t for t in KPC_COMPLEX
                 if gyra.get(t) and gyra[t]["percent_all_six_sites"] > 0
                 and gyra[t]["percent_amplifiable"] == 0]
    blocking_txt = blocking_sentence(
        gyra, near_miss, data["criteria"]["three_prime_zone_nt"])
    near_miss_txt = join_and(
        f"{short(t)} ({gyra[t]['percent_all_six_sites']:g}% of "
        f"{gyra[t]['n_sequences']})" for t in near_miss)

    outgroup_max = max((gyra[t]["percent_all_six_sites"]
                        for t in OTHER_KLEBSIELLA + OUTGROUP if t in gyra),
                       default=0)
    blatem_hosts = [g for g in BLATEM_ORDER
                    if blatem.get(g, {}).get("percent_amplifiable", 0) > 0]

    doc = f"""# Cross-taxon in silico specificity of the LAMP primer sets

Generated from `output/specificity/summary.json`. Scan completed in \
{data['runtime_seconds']} s.

## Acceptance criteria used

A sequence was recorded as **predicted amplifiable** only when all of the
following held: every one of the six components bound with no more than
{crit['max_mismatches_per_component']} mismatches over its full length; no component carried a mismatch
within its 3'-terminal {crit['three_prime_zone_nt']} nt; the six sites occurred in the order
{' < '.join(layout['order'])} along one strand with the orientations seen on the
reference; and the F2-start to B2-end distance fell between \
{crit['f2_b2_span_nt'][0]} and {crit['f2_b2_span_nt'][1]} nt. Records shorter than \
{crit['min_record_fraction_of_cds']:.0%} of the reference coding sequence were excluded, because a partial
entry cannot contain the complete F3-to-B3 region.

The template rule was not assumed. It was learned by aligning the six
components to the reference record, which gave the order
{' < '.join(layout['order'])} and an F2-to-B2 span of {layout['span']} nt.

---

## Cross-taxon binding of the *gyrA* primer set

Median number of mismatches per component, and the proportion of sequences
meeting the full set of amplification criteria.

{species_table(gyra)}

n, number of sequences analysed. Values under the component headings are
median mismatches over the full oligonucleotide. "All six sites" counts
sequences in which every component bound with no more than \
{crit['max_mismatches_per_component']} mismatches.

---

## Host range of the *bla*TEM-1 primer-binding sites

{host_table(blatem)}

A component was scored as fully conserved when its median best-hit identity
across the group was 100%.

---

## Results text

{prose(data, gyra, blatem, n_gyra, n_blatem, kp, near_miss_txt, near_miss,
       non_kp_amplifiable, outgroup_max, blatem_hosts, layout, bl_layout,
       blocking_txt)}

---

## What this analysis cannot establish

In silico only: the scan predicts priming on database sequences, not that a
reaction runs. Efficiency, time to positive, detection limit, dimer formation and
genomic background are untested. GenBank sampling is uneven and carries species
misassignments, and indels inside a site are scored as mismatches. Confirm with
an inclusivity and exclusivity panel on characterised isolates.

---

## Accession lists for the supplementary material

### *gyrA* panel

{accession_block(gyra, GYRA_ORDER)}
### *bla*TEM-1 panel

{accession_block(blatem, BLATEM_ORDER, label=lambda g: BLATEM_LABEL[g])}
"""
    path = OUT / "RESULTS_FOR_MANUSCRIPT.md"
    path.write_text(doc)
    print(f"wrote {path}")


def prose(data, gyra, blatem, n_gyra, n_blatem, kp, near_miss_txt, near_miss,
          non_kp_amplifiable, outgroup_max, blatem_hosts, layout, bl_layout,
          blocking_txt):
    """Results prose, with every quantity taken from the analysis output."""
    kp_line = (f"all {kp['n_sequences']}" if kp["percent_amplifiable"] == 100
               else f"{kp['n_amplifiable']} of {kp['n_sequences']}")
    other_kleb = join_and(short(t) for t in OTHER_KLEBSIELLA if t in gyra)
    outgroup = join_and(short(t) for t in OUTGROUP if t in gyra)

    genera = [g for g in blatem_hosts if g != "Synthetic vector"]
    hosts = join_and(f"*{g}*" for g in genera)
    if "Synthetic vector" in blatem_hosts:
        hosts += ", and in synthetic constructs and cloning vectors"

    if outgroup_max == 0:
        sites_phrase = "no sequence carried all six sites"
    else:
        sites_phrase = (f"no more than {outgroup_max:g}% of sequences carried "
                        f"all six sites")

    if non_kp_amplifiable:
        verdict = (f"Sequences outside *K. pneumoniae* also met every criterion: "
                   f"{join_and(short(t) for t in non_kp_amplifiable)}. The set is "
                   f"therefore not specific to *K. pneumoniae* at the level this "
                   f"analysis can resolve.")
    else:
        verdict = ("No sequence from any other taxon met the full set of "
                   "criteria, so amplification is predicted for "
                   "*K. pneumoniae* alone across the panel examined.")

    paras = [
        f"The *gyrA* set was scanned against {n_gyra} sequences from {len(gyra)} "
        f"taxa. {kp_medians(kp)} In *K. pneumoniae*, {kp_line} sequences met "
        f"every criterion ({kp['percent_amplifiable']:g}%), with a reference "
        f"F2-to-B2 span of {layout['span']} nt. {verdict}"]
    if near_miss:
        paras.append(
            f"Thin margin: {near_miss_txt} carried all six sites without being "
            f"predicted amplifiable. {blocking_txt} Treat this separation as a "
            f"prediction that needs an exclusivity panel.")
    paras.append(
        f"Among the other *Klebsiella* species ({other_kleb}) and other genera "
        f"({outgroup}), {sites_phrase}.")
    paras.append(
        f"The *bla*TEM-1 set was scanned against {n_blatem} sequences. Priming "
        f"is predicted in {hosts or 'no host group'}; the reference F2-to-B2 "
        f"span was {bl_layout['span']} nt. A positive signal reports the gene, "
        f"not the host organism or its resistance phenotype.")
    for panel, lay in data["layouts"].items():
        if "stated_reference" not in lay:
            continue
        ident = [h["identity"] for h in lay["stated_reference_hits"].values() if h]
        found = (f" (best-hit identity {min(ident):g}% to {max(ident):g}%)"
                 if ident else "")
        paras.append(
            f"Reference check: the {panel} set does not bind its stated "
            f"reference {lay['stated_reference']}{found}, so the layout was "
            f"learned from the best-matching panel record. Verify that citation.")
    return "\n\n".join(paras)


if __name__ == "__main__":
    main()

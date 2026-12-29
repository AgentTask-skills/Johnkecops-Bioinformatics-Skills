---
name: LAMP-Gene-Annotation
description: >
  Validate LAMP primer sets against their gene targets and across taxa, and check
  that a cited accession or locus tag really is the gene it is cited as. Use when
  designing or reviewing a LAMP or isothermal assay, when a reviewer asks for
  species specificity to be demonstrated beyond BLAST, when building a
  cross-taxon or exclusivity sequence panel from NCBI, or when verifying the
  design template behind a published primer set. Triggers on: LAMP primer
  specificity, LAMP primer design validation, cross-taxon in silico panel,
  exclusivity panel, gene annotation verification, locus tag check, blaTEM,
  gyrA, Klebsiella pneumoniae species complex, primer mismatch analysis,
  3-prime terminal mismatch, in silico PCR specificity.
license: MIT
metadata:
  version: "1.0.0"
---

# LAMP gene annotation and cross-taxon specificity

Two jobs that are usually done badly and are cheap to do properly:

1. **Check the annotation.** Confirm the accession or locus tag cited as a
   primer set's design template is actually that gene.
2. **Check the specificity.** Decide whether a LAMP primer set can amplify a
   non-target organism, using the criterion LAMP actually imposes rather than a
   homology score.

Both run in minutes on a laptop. Both regularly overturn what a manuscript says.

---

## Rule 0 — verify the annotation before anything else

A locus tag cited as the design template is often never re-read. Neighbouring
loci and loci of the same functional class are easy to confuse.

Anonymised case: a primer set was documented with a locus tag as its design
template. NCBI Gene annotated that locus as a different protein of the same
functional class, and none of the six primer components bound the region. The
primers were correct and matched authentic copies of the intended gene; the
**citation** was wrong, which is the harder error to notice because everything
downstream still works.

```bash
python3 scripts/verify_gene_annotation.py --locus <LOCUS_TAG> --expect <GENE> \
    --oligos <F3_SEQUENCE> <F2_SEQUENCE>
```

Exits non-zero when the symbol does not match `--expect` or an oligo fails to
bind. Run it on every cited reference record before trusting the table.

**If the oligos match the intended gene elsewhere, the record is wrong, not the
primers.** Say that explicitly; do not quietly swap the accession.

---

## Rule 1 — component homology is not amplification

A BLAST hit scores one oligonucleotide at a time. LAMP needs **six** binding
sites present together, in the right order and orientation, at the right
spacing, with extensible 3′ ends. A set of six perfect single-component hits
scattered across a genome predicts nothing.

Score a sequence **predicted amplifiable** only when all of the following hold:

| Condition | Default |
|---|---|
| mismatches per component, whole oligo | ≤ 2 |
| mismatches in the 3′-terminal zone of any component | 0 |
| 3′-terminal zone length | 5 nt |
| six sites in the order required for LAMP | yes |
| F2-start to B2-end span | 120–250 nt |

The 3′ rule carries most of the discriminating power: extension efficiency
falls sharply when a mismatch sits at or near the 3′ terminus, which is the
mechanism mismatch-refractory LAMP and MAMA PCR exploit deliberately. See
`references/binding-model.md` for the rationale and the citations.

**Learn the layout, never assume it.** Align the six components to the
reference record first and take the observed order, strand and span from that.
If the learned layout disagrees with the coordinates in the paper, one of them
is wrong and that is itself a finding.

---

## Building the panel

Read `references/panel-building.md` before changing taxa. The traps:

- **`gene[Gene]` records are usually fragments.** For *gyrA* almost every
  standalone record is a QRDR fragment of a few hundred bases, while LAMP
  targets commonly sit elsewhere in the CDS. Build the panel from **Identical
  Protein Groups / annotated genome coordinates** instead, taking the full CDS
  plus ~300 nt of flank.
- **Exclude short records up front.** A record under ~90% of the reference CDS
  cannot contain the whole F3-to-B3 region; a partial record scored as
  "no amplification" is a false negative. Fix the criterion before the scan,
  state it, and report how many records it dropped.
- **Sit below NCBI's rate ceiling.** 3 req/s anonymous; at exactly 3 req/s
  `efetch` returns empty 200 bodies. Use ~0.45 s between calls, 3 threads.
- **Cache to disk.** The fetch is the only slow step (~12 min for ~400 records);
  everything after it should re-run in seconds.
- **Include the sister species.** For a species marker, the panel is worthless
  without the target's own species complex. A panel of distant genera will
  always look clean.

---

## Running it

```bash
export LAMP_CONFIG=scripts/example_config.json   # edit this, not the scripts
python3 scripts/fetch_panel.py                   # builds + caches both panels
python3 scripts/primer_specificity.py            # scan; 8 processes, ~2 s
python3 scripts/make_heatmap.py                  # 300 dpi TIFF + JPG
python3 scripts/make_results.py                  # tables + prose from the JSON
python3 scripts/test_primer_specificity.py       # 28 assertions, ~0.2 s
```

`example_config.json` holds both panels, the primer sets and the thresholds.
Any key in it overrides the module constant of the same name; an unknown key is
an error rather than a silent no-op. It ships as a template: a chromosomal
species marker (*gyrA*) and a mobile determinant (*bla*TEM) in *Klebsiella*,
with **no primer sequences**. Fill in `PRIMER_SETS` first; the scan refuses to
start on placeholders. For another target also change `SPECIES_GENE`,
`DETERMINANT_TERM`, the two taxon lists, `REFERENCES` and `SPECIES_CDS_NT`.

`make_results.py` regenerates every number in the write-up from `summary.json`,
so no figure in the text can drift from the data. Keep that property.

---

## Reading the output

Specificity is not one number. Report two regimes separately:

- **Wide separation** — no sequence carries all six sites, failures are
  multiple and independent (mismatch load, order, strand, span). The claim is
  solid here.
- **Thin margin** — the non-target keeps all six sites and is excluded by one
  or two terminal bases. The claim is a *prediction*, and a homology search
  would not have separated them at all.

A typical thin margin: every target sequence amplifies and no non-target does,
but one or two sister species keep all six sites and are excluded by **a single
3′-terminal mismatch in one component**. Those are often the species clinical
laboratories misreport as the target. Leading with "100% specific" and hiding
that in a supplement would be misleading. Put it in the Results and again in the
Discussion, and name the exclusivity panel as the decisive experiment.

For a mobile determinant (a plasmid-borne resistance gene), expect broad
cross-genus priming and frame it correctly: the channel reports **presence of
the gene in the sample**, not the identity of the host, and not the organism's
resistance phenotype.

---

## Reporting

`references/reporting-checklist.md` has the full list. The short version:

- One table of median mismatches per component per taxon, plus "% carrying all
  six sites" and "% predicted amplifiable" — the gap between those two columns
  is where the thin margins live.
- One heat map; greyscale-safe, annotated with the numbers.
- A host-range table for any mobile determinant.
- Every accession, so the panel can be rebuilt.
- An explicit statement of what the analysis cannot establish: it predicts
  priming, not amplification efficiency, time to positive, limit of detection,
  dimer formation or behaviour on genomic background.
- State that database panels are an uneven, species-misassignment-prone sample,
  and that taxa with few records support weak conclusions.

Never describe an in-silico-only primer set as a diagnostic assay. It is a
candidate design until an inclusivity and exclusivity panel has been run.

---

## Pitfalls

- Reporting E-values for 16–22 nt oligos as if they meant something. They scale
  with query length; judge short-oligo specificity by identity, coverage and
  off-target hits together, never by E-value alone.
- BLASTing FIP or BIP whole. They are chimeras of two non-adjacent regions;
  search F1c, F2, B1c and B2 separately.
- Forgetting that primers sited in promoter or intergenic regions track
  promoter variants, not the gene. An outer primer upstream of the CDS can carry
  an internal mismatch and still be predicted to extend, but it is a weak anchor.
- Treating an ungapped scan as if it handled indels. An insertion inside a
  binding site is scored as a run of mismatches. Say so.
- Letting a prose number and the JSON disagree. Generate the prose.

---

## Files

| Path | What it is |
|---|---|
| `scripts/verify_gene_annotation.py` | Rule 0: locus/accession → symbol, description, oligo binding |
| `scripts/fetch_panel.py` | NCBI panel builder, cached, rate-limited |
| `scripts/primer_specificity.py` | The binding model; learns the layout, scans both strands |
| `scripts/make_heatmap.py` | Publication figure, 300 dpi TIFF + JPG |
| `scripts/make_results.py` | Tables and prose generated from `summary.json` |
| `scripts/test_primer_specificity.py` | 28 assertions on synthetic templates |
| `scripts/lamp_config.py` | JSON override layer, with typo checking |
| `scripts/example_config.json` | Config template; add your own primers |
| `references/binding-model.md` | Why the composite criterion, with citations |
| `references/panel-building.md` | NCBI query patterns and the fragment trap |
| `references/reporting-checklist.md` | What a referee will ask for |

Requires `numpy` and `matplotlib`; NCBI E-utilities access for the fetch step
only.

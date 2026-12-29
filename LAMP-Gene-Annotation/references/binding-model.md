# The binding model, and why it is not a homology search

## What LAMP requires

A LAMP reaction needs six binding regions on one target: F3, F2, F1c, B1c, B2,
B3. F2 and F1c are joined into FIP, B1c and B2 into BIP. Amplification starts
only when the inner primers prime, the outer primers displace the nascent
strands, and the F1/B1 regions fold into the dumbbell that drives cycling.

Three consequences follow, and all three are invisible to a per-oligo homology
search:

1. **All six sites must be present.** Five perfect sites and one absent site
   gives no product.
2. **Order, strand and spacing matter.** The six sites must lie along one
   strand in the LAMP arrangement. An F2-to-B2 span far outside the design
   window will not loop.
3. **3' ends must be extensible.** A primer whose 3' terminus is mismatched is
   not extended efficiently, however well the rest of it matches.

## The composite criterion

A sequence is scored **predicted amplifiable** only when:

- every component binds with at most `MAX_MISMATCH` (default 2) mismatches
  over its full length;
- no component carries a mismatch within `THREE_PRIME_NT` (default 5) bases of
  its 3' terminus;
- the six sites occur in the order learned from the reference record;
- the F2-start to B2-end distance lies within `[SPAN_MIN, SPAN_MAX]`
  (default 120–250 nt; the NEB design default is 120–160, widened to tolerate
  small indels between taxa).

Report the two outcomes separately: the fraction of sequences carrying all six
sites, and the fraction predicted amplifiable. The gap between them is the set
of near-misses, and that is where a thin specificity margin shows up.

## Why the 3' zone is treated separately

Extension efficiency depends on both the position and the type of a mismatch,
and a mismatch at or close to the 3' terminus is far more destructive than an
internal one of the same kind. The effect is strong enough to be used
deliberately:

- Ri, M. R. et al. (2023). Models for prediction of single base primer
  extension efficiency from position and type of single mismatch in
  primer-template duplex. *Heliyon*, 9(8), e18829.
  https://doi.org/10.1016/j.heliyon.2023.e18829
- Wang, S. et al. (2026). A mismatch refractory (Mr.) LAMP-lateral flow assay
  biosensor ... single-nucleotide variant detection. *Biosensors and
  Bioelectronics*, 292, 118096. https://doi.org/10.1016/j.bios.2025.118096
- Sharmin, M. et al. (2026). A low-cost rpoB-based multiplex MAMA PCR for
  differentiation of the *Klebsiella pneumoniae* species complex.
  *Microbiology Spectrum*, e01392-26.
  https://doi.org/10.1128/spectrum.01392-26
- Zhou, Y. et al. (2019). A mismatch-tolerant RT-LAMP method ... *Frontiers in
  Microbiology*, 10, 1056. https://doi.org/10.3389/fmicb.2019.01056 — the
  converse: tolerating mismatches in LAMP needs deliberate intervention.

For the in-silico-specificity methodology itself:

- Pitsch, J. W. et al. (2025). CREPE (CREate Primers and Evaluate).
  *Genes*, 16(9), 1062. https://doi.org/10.3390/genes16091062
- Padhi, B. K., Pelletier, G., & Shwed, P. S. (2020). A bioinformatics workflow
  for the evaluation of RT-qPCR primer specificity. *Regulatory Toxicology and
  Pharmacology*, 111, 104575. https://doi.org/10.1016/j.yrtph.2020.104575
- Kalendar, R. et al. (2024). In silico PCR analysis. *Frontiers in
  Bioinformatics*, 4, 1464197. https://doi.org/10.3389/fbinf.2024.1464197

All DOIs above were resolved in Crossref and screened against Retraction Watch.

## Learning the layout

Do not hard-code which strand each component binds. Align the six components to
the reference record, record the observed order, the per-component orientation
and the F2-to-B2 span, and use that as the template rule for every other
sequence. Two benefits:

- it works for primer sets whose reported coordinates use a different
  convention from yours;
- if the learned layout contradicts the coordinates in the paper, you have
  found an error worth reporting.

If the stated reference yields no acceptable layout at all, the stated
reference is probably not the gene — go back to Rule 0.

## What the model cannot tell you

It predicts whether each primer can anneal and be extended on a database
sequence. It does not predict that a reaction runs. Amplification efficiency,
time to positive, limit of detection, loop-primer behaviour, primer dimer
formation and non-specific amplification from genomic background are all
outside its scope and cannot be inferred from binding-site conservation.
The scan is ungapped, so an indel inside a binding site is scored as a run of
mismatches rather than as an indel.

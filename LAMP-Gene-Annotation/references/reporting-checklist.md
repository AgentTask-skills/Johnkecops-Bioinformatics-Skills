# Reporting checklist

What a referee will ask for once the analysis exists.

## Methods

- [ ] Panel composition: every taxon, with n per taxon, and how records were
      retrieved (genome coordinates / IPG, not just `[Gene]`).
- [ ] Inclusion criterion and how many records it removed, stated as
      pre-specified.
- [ ] The acceptance criteria as numbers: mismatch ceiling, 3' zone length,
      ordering requirement, span window.
- [ ] A sentence saying the layout was **learned from the reference**, with the
      learned order and span, not assumed.
- [ ] One sentence on why single-component homology is insufficient.
- [ ] Reproducibility: language, cores, runtime, and the fact that the panel is
      cached.

## Results

- [ ] Per-taxon table: median mismatches per component, **% carrying all six
      sites**, **% predicted amplifiable**. Both percentages — the gap between
      them is the near-miss population.
- [ ] A heat map, greyscale-safe, cells annotated with the numbers, taxa
      grouped (target / congeners / other genera) with visual separators.
- [ ] For each non-target that keeps all six sites, **which component excluded
      it and on how many sequences**. "Excluded by <component> in n of n" is the
      finding; "0% amplifiable" alone hides it.
- [ ] Host-range table for any mobile determinant, by genus, including the
      synthetic/vector background.
- [ ] Any annotation error found during the work, stated plainly, with what was
      corrected and what was left alone.

## Discussion

- [ ] Separate the regime where separation is wide (multiple independent
      failures) from the regime where it is thin (one or two terminal bases).
- [ ] For a thin margin, name the mechanism (3'-terminal mismatch), cite the
      assays that use it deliberately, and say that here it is incidental
      rather than designed.
- [ ] Name the decisive experiment: an exclusivity panel of the species
      complex, on characterised isolates.
- [ ] For a resistance determinant, state that the channel reports presence of
      the gene in the sample, not the host's identity and not its phenotype.
- [ ] A remedy if the discrimination fails at the bench: reposition the
      component, or place a deliberate second mismatch near its 3' end.

## Limitations — do not omit any of these

- [ ] In silico throughout; no primer synthesised, no reaction run.
- [ ] Unmeasured: amplification efficiency, time to positive, limit of
      detection, reproducibility, cross-reactivity against live organisms,
      dimer formation, behaviour on genomic background.
- [ ] Database panels are uneven and carry species misassignment; thin taxa
      support weak conclusions.
- [ ] Ungapped scan: indels inside a binding site are scored as mismatches.
- [ ] Any primer sited in a promoter or intergenic region tracks promoter
      variants rather than the gene.

## Language

- [ ] "Candidate design", never "assay" or "diagnostic", until validated.
- [ ] No comparison with an earlier version of the same manuscript.
- [ ] No claim stronger than the composite criterion supports: it predicts
      priming, not amplification.

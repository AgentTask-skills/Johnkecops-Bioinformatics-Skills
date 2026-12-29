# Building a cross-taxon panel from NCBI

## The fragment trap

`"<Organism>"[Organism] AND <gene>[Gene]` looks like the obvious query and is
usually wrong for LAMP work. For *gyrA*, nearly every standalone GenBank entry
is a QRDR fragment of a few hundred bases deposited for resistance typing. A
LAMP target elsewhere in the CDS cannot be contained in a QRDR fragment, and
every such record would be scored
"no amplification" for the wrong reason.

Build the panel from **annotated genomes** instead: resolve the gene through
Identical Protein Groups or genome coordinates and cut the full CDS plus about
300 nt of flank out of each record. `fetch_panel.py` does this, with the
`[Gene]` query kept only as a supplementary source.

For a mobile determinant the opposite holds: allele records are short, complete
and plentiful, and a free-text arm is needed because allele names vary
(`blaTEM-1`, `blaTEM`, `TEM-1`, `blaTEM-116` ...). Hence
`(blaTEM-1[Gene] OR blaTEM[All Fields])`.

## Query patterns that work

```
# chromosomal species marker, full-length only
"<Taxon>"[Organism] AND <gene>[Gene] AND 1500:3500[SLEN] NOT wgs[Filter]

# fallback for rare species with few indexed records
"<Taxon>"[Organism] AND <gene>[All Fields] AND 1500:3500[SLEN] NOT wgs[Filter]

# mobile determinant by host genus
"<Genus>"[Organism] AND (<gene>[Gene] OR <gene-stem>[All Fields])
    AND 600:20000[SLEN] NOT wgs[Filter]

# the vector background a resistance marker always has
("synthetic construct"[Organism] OR "Cloning vector"[Title]) AND <gene term>
```

`NOT wgs[Filter]` matters: whole-genome-shotgun *master* records match on
nominal length but carry no retrievable sequence.

## Inclusion criterion, fixed in advance

Drop records shorter than ~90% of the reference CDS, because a partial entry
cannot contain the complete F3-to-B3 region. Decide this before the scan,
state it in the methods, and report how many records it removed. Deciding it
afterwards is post-hoc filtering.

Also cap record length (~50 kb) to keep assemblies and long scaffolds out of
the scan; they add runtime, not taxa.

## Rate limits

NCBI allows 3 requests/second without an API key. Sitting exactly on the
ceiling makes `efetch` return empty 200 bodies, which look like empty result
sets rather than errors. Use ~0.45 s between calls with at most 3 threads, and
back off on 429 and 5xx. Cache every group to disk keyed by panel and taxon, so
re-runs cost no network — the fetch is the only slow step in the pipeline.

## Choosing taxa

For a species marker the panel must contain, in this order of importance:

1. the target species;
2. **its own species complex** — the sister species routinely misidentified as
   the target. Omitting these makes any panel look clean and answers nothing;
3. the remaining congeners;
4. other genera in the same order, including the ones a clinical sample would
   realistically contain.

For the example config that is *K. pneumoniae*; then *K. variicola*,
*K. quasipneumoniae*, *K. quasivariicola* and *K. africana*; then *K. oxytoca*,
*K. michiganensis*, *K. grimontii*, *K. aerogenes*; then *Raoultella*,
*Escherichia*, *Enterobacter*, *Citrobacter*, *Salmonella*, *Serratia* and
*Proteus*.

Aim for 10–30 sequences per taxon. Fewer than about 5 supports no conclusion
worth printing; say so for any thin taxon rather than reporting its percentage
as if it were solid.

## Known limitation to state

GenBank is an uneven sample of circulating organisms and carries species
misassignments, particularly inside species complexes — which is precisely the
region where the margin is thinnest. The panel bounds what is deposited, not
what exists.

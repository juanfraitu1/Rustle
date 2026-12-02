# PREREG: a family's variation graph as a classifier of all assembled loci (register 2023, 2026-12-01)

## Current state
Registered before any result. Script `bench/o2_truth/graph_recruit.py`, workspace `r2023_graph_recruit`.
RUN 2026-12-01 (job 4528199): H1, H2, H3 all fail as registered; cohesion holds for NPIP, separation does not. Result in the register row; `r2023_graph_recruit/{a1,hg}.txt`, `posthoc.txt` (after the result).

## Question (user, after row 2022)
One number, or a pair, that shows from the graph that NPIP (and each other mainstay) is a gene family: row 2022's separation
rested on as many random controls as members; here every assembled locus of the sample is scored.

## Method
- Seed of a family's graph = the loci of the `families` stage family holding most loci named by the family's pattern
  (`famtruth.MAINSTAYS`, `YAGS`); the annotation does not choose the seed loci.
- Every assembled locus (whole span, interspersed repeats as N) is aligned to the seed loci (minimap2 `-cx asm20 -N 50`);
  loci with >= 200 aligned bases are candidates; seed + candidates go into one seqwish graph (`-k 19`).
- SCORE = share of a locus's non-repeat bases on nodes that a seed locus other than itself walks; no candidate = 0.
- Judge = `annot_related/chm13.related.gtf` gene names: positive = locus on a gene named by the pattern, negative = locus on
  any other annotated gene; unannotated loci are counted, not judged. Families with fewer than 3 positives are not judged.
- Samples: A119b (`r1920_mono_from_primaries/real_a1/g`), HG002 on CHM13 (`r1931_hg002_sequences/hg/g`).

## Claims, for every judged family of a sample
- H1 AUC >= 0.99.
- H2 cohesion: >= 0.80 of positives score >= 0.30.
- H3 separation: of annotated loci scoring >= 0.30, >= 0.80 are positives.

## Predictions
H1 holds everywhere but says little: almost all negatives score 0. H2 fails for GOLGA6L (diverged copies, row 2022) and
perhaps one Y family. H3 fails for NPIP (clone-named relatives and the PDXDC2P-NPIPB14P readthrough count as negatives) and
for GOLGA8 against GOLGA6L; it holds for TBC1D3, CT47A, TSPY.

## Described, not judged
Lowest positive and highest negative per family; the negatives over the line by name; unannotated loci over the line.

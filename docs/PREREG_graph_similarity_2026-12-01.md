# PREREG: the similarity + coverage definition in a family's variation graph (register 2022, 2026-12-01)

## Current state
Registered before any result. Script `bench/o2_truth/graph_similarity.py`, workspace `r2022_graph_similarity`.
RUN 2026-12-01 (job 4528189): G1, G3, G4 hold; G2 fails as written on A119b (controls share with each other, never with a member). Result in the register row; `r2022_graph_similarity/summary.txt`, `{a1,hg}.{m,u}.tsv`.

## Question (user, after row 2021)
For NPIP and the other mainstay families: do their variation graphs look alike, and does row 2021's definition (aligned share
of the shorter sequence) carry over to the graph, so that it also explains the graphs?

## Method
- Families: `famtruth.MAINSTAYS` (NPIP, TBC1D3, GOLGA8, GOLGA6L, CT47A, XAGE, SPATA31) and `YAGS`, as the `families` stage
  holds them (`bench/denovo_eval/family_graph.py` picks the stage's family and writes its whole loci, introns included).
- One graph per family of its member loci PLUS as many control loci drawn (seed 2022) from other families of the run; built as
  `family_graph.py` builds it (minimap2 `-cx asm20 -X`, seqwish `-k 19`), interspersed repeats as N.
- GRAPH COVERAGE of a locus = share of its non-repeat bases on nodes that another locus's path also walks. A pair is ALIKE IN
  THE GRAPH when the nodes both paths walk hold >= 30% of the shorter locus and >= 200 bases (row 2021's rule, read on nodes).
- Samples: A119b (`r1920_mono_from_primaries/real_a1/g`; testis, where these families are expressed) and HG002 on CHM13
  (`r1931_hg002_sequences/hg/g`). Families with fewer than 3 loci in a run are listed, not judged.

## Claims (pooled over the judged families of a sample, each sample)
- G1 members: >= 0.80 of member loci have graph coverage >= 0.30.
- G2 controls: <= 0.05 of control loci have graph coverage >= 0.30.
- G3 the definition carries over: alike-in-the-graph equals alike-by-pairwise-alignment for >= 0.90 of all pairs.
- G4 the graphs look alike: in every judged family the median member coverage is >= 0.50.

## Predictions
G2 and G3 hold. G1 holds on A119b. G4 FAILS for one or two families (a stage family that glues a mainstay to unrelated
loci, or GOLGA6L with its repeats); HG002 judges few families.

## Described, not judged
The same without repeat masking; graph bases over sequence bases per family; member pairs alike in the graph.

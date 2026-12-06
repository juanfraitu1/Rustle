# Pre-registration, row 2193: copies of a family across six apes grouped by correlation clustering (2026-12-06)

User goal of 2026-12-06: other places for correlation clustering or IsoCon's kind of clustering. Written before the script
exists; no grouping of any kind was computed. Survey of the places already tested: `docs/CLUSTERING_OTHER_PLACES_2026-12-06.md`.

## Why here
Rows 2082 / 2087 relate copies across species by the NEAREST copy (per copy, per species). That gives pairs, not groups, and
it chains. A cross-species copy table, "splicing by orthology v by copy" (open item of row 2087) and "a species lacks this
copy" (O3) all need groups with at most one copy per species. That is a correlation clustering: similar copies of different
species attract, two copies of one species repel.

## Data (existing, nothing rerun)
`r2082_copy_age/out2/FAMILY/{copies.tsv,pairs.paf}` for the eleven families and six single-copy controls of row 2082, six
apes; `genes.pkl` for gene positions and symbols.

## Method (fixed)
- Distance d of two copies = row 2082's (`copy_age.distances`: differences / columns of the longest alignment).
- Expected distance e(A, B) of a species pair = median d over the six controls.
- Sign: copies of different species +1 when d <= 2 x e(A, B), else -1 (no distance = -1); copies of one species -1.
- Grouping CC: minimise disagreements; pivot algorithm, 200 random orders (seed 2193), then single-copy moves until none
  improves; best of the 200.
- Baseline RBH: reciprocal nearest copies between two species joined, groups = connected components.
- Truth, independent of the copies' sequence: position. Flank of a copy = the 10 nearest named genes (symbol not LOC, not a
  family member) on each side on its contig. Two copies of different species are SAME PLACE when they share >= 3 flank
  symbols. A copy is judgeable with >= 5 named flank genes.

## Claims (families pooled, controls apart)
- K0 gate: every control is one group of six under CC and all its pairs are same place.
- K1 precision: of cross-species pairs CC puts in one group (both judgeable), same place >= 0.80.
- K2 reach: of (copy, other species) cells with a same-place copy there, the copy's CC group holds one, >= 0.60.
- K3 against the baseline: CC precision >= RBH precision and CC reach >= RBH reach - 0.02; and RBH has groups with two copies
  of one species (CC has none by construction; reported).

## Predicted
K0 holds. K1 fails (about 0.6: tandem arrays and gene conversion make the nearest sequence sit at another place). K2 holds
narrowly. K3 holds on precision, fails on reach.

## Reading
K1-K3 hold: an opt-in copy-group table is worth building, the user decides. K1 fails for both: sequence does not follow
place in these families (itself the finding: conversion or independent duplication); no grouping rule from distance. CC not
above RBH: the nearest-copy rule stays, closed.
Limits: annotated copies only; same place by gene symbols needs named neighbours; row 2082's member lists hold fusion
partners (row 2116).

## Result (2026-12-06, workspace `r2193_copy_groups`, 1 min on the login node)
K0 HOLDS. K1 FAILS: 148 of 231 (0.641; baseline 1,661 of 2,671 = 0.622). K2 FAILS: 275 of 4,139 (0.066; baseline 0.404).
K3: precision holds, reach fails. 1,014 of 1,101 groups are single copies. Reading as registered: no grouping rule from
distance, the nearest-copy rule stays; closed. Slips: a tally bug crashed the first run after one family's line was written
(fixed, no method change); the summary labels of reach were swapped in the second run (fixed); "none by construction" was
wrong, the method made 15 groups with two copies of a species. Table and per-family reading:
`docs/CLUSTERING_OTHER_PLACES_2026-12-06.md`.

# PREREG: the family graph = nodes a majority of the seed loci walk (register 2026, 2026-12-01)

## Current state
Registered before any result. `bench/o2_truth/graph_recruit.py rescore`, workspace `r2026_graph_majority`.
RUN 2026-12-01 (job 4528226): M1 fails on WTC11 r3 by one gene (separation holds on four samples), M2 fails, M3 holds. A quarter of the seed (described) meets both NPIP bars on four samples. Result in the register row; `r2026_graph_majority/SAMPLE.fSHARE.txt`.

## Question (user, after row 2025)
Row 2025's outsiders on the NPIP exon graph match exons of the seed that are not NPIP exons: the stage's family holds a few
odd loci. Does counting only nodes that a majority of the seed loci walk restore separation without losing the NPIP genes?

## Method
Row 2025 unchanged (exon graphs, per gene by best locus, annotated relatives count as members, line 0.30) except the score:
a node counts for a locus when at least HALF of the seed loci other than that locus walk it (rounded up, at least one).
Samples: A119b, HG002, WTC11 r1 (graphs of rows 2024 / 2025, seen) and WTC11 r3 (`r2016_editing_fold_allreads/wtc3/g`), not
used for any graph before.

## Claims
- M1: NPIP meets K1 (>= 0.80 of named genes on the graph) and K2 (>= 0.80 of genes on the graph are named or relatives) on
  all four samples.
- M2: no NPIP gene on the graph in row 2025 is lost (A119b 19, HG002 11, WTC11 r1 6).
- M3: on A119b at least 6 of the 9 judged families meet both bars (row 2025: 4).

## Predictions
K2 for NPIP now holds on A119b and WTC11 r1. M2 FAILS: one to three NPIP genes drop on A119b, because loci cover different
parts of the gene and a majority of 28 seed loci is a high bar for any single exon; so M1 is uncertain. M3: 5 or 6.

## Described, not judged
The same at shares 0.1 and 0.25; row 2025's rule (one seed locus) on WTC11 r3.

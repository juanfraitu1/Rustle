# PREREG: the family graph as a classifier, built from exons only (register 2024, 2026-12-01)

## Current state
Registered before any result. `bench/o2_truth/graph_recruit.py prep-exons`, workspace `r2024_graph_recruit_exons`.
RUN 2026-12-01 (job 4528213): E1 fails (outsiders fall, named loci lost); per gene, post hoc, NPIP keeps 19 of 19 and 11 of 12 genes. Result in the register row; `r2024_graph_recruit_exons/{a1,hg}.txt`, `posthoc.txt`, `posthoc_genes.txt` (after the result).

## Question (user, after row 2023)
Row 2023's whole-locus graphs recognise the duplicated segment: NPIP's graph also holds SMG1 / PKD1 pseudogenes and other
neighbours. Does a graph of exons only separate the gene family?

## Method
Row 2023 unchanged (seed = the stage's family, score = share of a locus on nodes a seed locus walks, line 0.30, judge =
annotated gene names, same families, A119b and HG002) except the sequence of a locus: an unspliced locus = its longest exon,
a spliced locus = the exons of its most-reads spliced transcript joined; interspersed repeats as N.

## Claims, for every judged family of a sample (as row 2023)
- H1 AUC >= 0.99. H2 >= 0.80 of positives score >= 0.30. H3 of annotated loci scoring >= 0.30, >= 0.80 are positives.
- E1 (the comparison): for NPIP on both samples, annotated outsiders over the line fall to at most half of row 2023's
  (A119b <= 27, HG002 <= 37) with no named locus lost (63 of 63, 76 of 76).

## Predictions
E1 holds. H3 holds for NPIP narrowly on A119b (0.80-0.85), and for TBC1D3; it still fails for GOLGA8 (GOLGA6 are real
paralogues outside the name pattern), DAZ (DAZL) and TSPY / RBMY (pseudogenes outside the patterns), so H3 fails as an
every-family claim. H2 fails again for GOLGA6L, SPATA31, HSFY. Families passing all three: 4 to 6 of 13 (row 2023: 2).

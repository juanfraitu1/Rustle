# PREREG: the quarter rule for the family graph on an unused sample (register 2027, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528231): Q1 fails (7 of 9), Q2 holds (0 outsiders); `r2027_graph_quarter/wtc2.f0.25.txt`. `bench/o2_truth/graph_recruit.py` (`prep-exons`, `score`, `rescore 0.25`, `genes`), workspace
`r2027_graph_quarter`.

## Question (user, after row 2026)
Row 2026 registered "half of the seed loci" and failed by one gene on WTC11 r3; a quarter met both NPIP bars on all four
samples but was read off the tables. Here the quarter is the registered rule, on a sample used in none of rows 2022-2026.

## Method
Exactly row 2026 with share 0.25: exon graph (seed = the `families` stage family holding most NPIP-named loci), a node counts
for a locus when at least a quarter of the other seed loci walk it, a gene = its best locus, line 0.30, annotated relatives
(`chm13.related`) count as members.
Sample: WTC11 r2 (`r2008_retro_edges/default/x`, pipeline to `families` at the defaults of 2026-11-30). It is a replicate of
the cell line of r1 and r3: new reads, not a new individual or tissue.

## Claims (NPIP; other families are judged only with >= 3 named genes assembled and are reported)
- Q1 cohesion: >= 0.80 of the NPIP-named genes are on the graph.
- Q2 separation: >= 0.80 of the annotated genes on the graph are NPIP-named or listed relatives.
If fewer than 3 NPIP-named genes are assembled the row is NOT JUDGED.

## Predictions
Both hold: 5 to 8 named genes with at most one off the graph, at most one outsider gene.

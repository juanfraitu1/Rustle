# PREREG: a coverage analogue for graph-to-graph alignment (register 2037, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528308): V3 holds (the intron-inclusive coverage is best: 0.586 / 0.800 / 0.825); V1, V2 hold on HG002 and WTC11 r1, fail on A119b. `r2037_graph_coverage/SAMPLE.txt`. `bench/o2_truth/graph_pair_similarity.py` (coverage columns, `spans`), workspace
`r2037_graph_coverage`.

## Question (user, 2026-12-01)
How could the graph-to-graph alignment be improved; can it have an analogue of coverage? Row 2036's scores were all measured
on the SMALLER locus (how much of it has a counterpart), which is the analogue of identity over the aligned part. Coverage
is how much of EACH graph the alignment explains.

## Coverage analogues (per linked pair of row 2035; each is the smaller of the two loci's values)
- C-exon: aligned exon bases / all exon bases of the locus.
- C-junction: junctions the other locus also has / all junctions of the locus.
- C-reads: reads on isoforms all of whose junctions the other locus has / all reads of the locus (coverage of what is
  expressed, not of what is listed).
- C-locus: aligned bases of the whole locus span, introns included, repeats masked / its non-repeat bases (minimap2 asm20 of
  the spans). Reason to expect a signal: copies of a recent duplication share their introns, older paralogues only exons.
Truth and samples as row 2036 (same family v older relative; A119b, HG002, WTC11 r1).

## Claims, each sample
- V1: at least one coverage analogue reaches AUC >= 0.80 for same family v older relative.
- V2: that analogue's AUC is at least 0.03 above sequence identity's (row 2036: 0.57 / 0.71 / 0.75).
- V3 (which one): C-locus has the highest AUC of the four.

## Predictions
V3 holds (introns are where age shows). V1 holds on HG002 and WTC11 r1 and fails on A119b (about 0.70 there). V2 holds on
two of three. The exon, junction and read analogues stay under 0.75.

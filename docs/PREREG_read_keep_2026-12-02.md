# PREREG: keep an exon link when coverage OR shared reads support it (register 2072, 2026-12-02)

## Current state
Registered before any result. RUN 2026-12-02: K1 FAILS on all four, close: members placed B / R / K A119b 491 / 419 / 478 (0.97 of B), HG002 225 / 172 / 210 (0.93), WTC11 r1 151 / 98 / 139 (0.92), held-out WTC11 r3 157 / 107 / 142 (0.90). K2 HOLDS on all four: precision B -> K 0.652 -> 0.796, 0.628 -> 0.809, 0.273 -> 0.534, 0.269 -> 0.549 (R was 0.879 / 0.878 / 0.678 / 0.644). K3 HOLDS on all four (+59, +38, +41, +35 genes over R). Headline FAILS. Pair recall B -> K 0.656 -> 0.787, 0.654 -> 0.637, 0.552 -> 0.420, 0.570 -> 0.459. SAY: on A119b K beats the ungated exon components on pair precision (+0.14) AND pair recall (+0.13), with 97% of their member genes; on the other samples it keeps 90-93% of members at +0.18 to +0.28 precision. The read witness and the coverage witness together are the best trade of rows 2067-2072; no arm finds more member genes than the ungated components, and none reaches the stage (0.883 / 0.819 on A119b). End of this line. `r2072_read_keep/SAMPLE.{K,pairscore}.txt`, job 4534310

## Question (user /goal, 2026-12-02, after rows 2067 / 2069 / 2070)
More members found AND fewer unrelated recalled. Row 2070 (reads propose, coverage >= 0.30 disposes) reached precision
0.64-0.88 but members stayed under the ungated exon components (B). Post hoc on A119b: 46 of the 109 member genes B places
and row 2070 does not are KRAB-ZNFs, exon-linked pairs of LOW intron coverage. Idea: shared multimapping reads are a second,
independent witness for such a pair.

## Arm K (`exon_families.py families PREFIX SPANS.paf 0.30 0.30 CAND.paf CAND.pairs`)
Row 2070's R, except that a spliced shared-exon edge passes the gate when its locus coverage is >= 0.30 OR the pair is a
read-candidate pair of row 2070 (`r2070_read_candidates_coverage/SAMPLE.cand.pairs`, member_discovery at row 1915's
defaults). No new threshold, no new alignment.

## Samples, scoring
As rows 2067-2070: A119b, HG002, WTC11 r1, held-out WTC11 r3; pairscore default level, same-symbol pairs set aside; members
placed = distinct genes in hit pairs. Compared with B, G, R.

## Claims, each sample
- K1 more members: members placed (K) >= members placed (B).
- K2 fewer unrelated: K precision >= B precision + 0.10.
- K3 the read witness adds members: members placed (K) > members placed (R).
Goal met = K1 and K2 on all four samples.

## Predictions
K3 holds on all four. K2 holds on all four but K's precision falls 0.03-0.08 under R's. K1 fails on all four (reads reach
part of the ZNF pairs only; B's remaining members come from chaining). Headline fails.

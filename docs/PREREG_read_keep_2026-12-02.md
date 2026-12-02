# PREREG: keep an exon link when coverage OR shared reads support it (register 2072, 2026-12-02)

## Current state
Registered before any result.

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

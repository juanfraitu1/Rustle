# PREREG r2061: do the putative consensuses HG002's DNA lacks at their copy exist elsewhere in HG002? (2026-12-02)

User: "Yes let's do it" (the side check proposed after row 2059, before option 2).

## Panel
Row 2059's calls with median AF < 0.05 on >= 5 DNA sites (expected 7: F0 x2, F25 x2, F81 x2, F192). Consensus
(`r2056_count_rule/run.putative.fa`) aligned with minimap2 splice:hq -c -N 20 to CHM13, HG002 v1.1 mat and pat.
`bench/o2_truth/putative_where.py`, workspace `r2061_putative_where`.

## Rule
EXISTS on a haplotype = best hit covers >= 0.90 of the consensus at identity >= 0.995 and above CHM13's best identity.
AT COPY = it overlaps a row 2058 hit of the call's own CHM13 copy on that haplotype; else ELSEWHERE.

## Bar
W1: >= 0.50 of the calls exist ELSEWHERE in HG002 (then "absent at the copy, present elsewhere" is worth turning into a rule
for real extra copies). Fewer: these calls are mostly wrong consensuses.

## Prediction
FAILS: the consensuses mix reads from several copies (F81: 107 differences), so most will not match any one HG002 place
at 0.995.

## Current state (2026-12-02)
Numbered 2060 at first; another session owns row 2060, renumbered 2061 (nothing else changed). W1 FAILS: 0 of 7 elsewhere,
3 at their own copy on one haplotype (F0_0 mat, F25_0 / F25_1 pat), 4 nowhere at >= 0.995 (F0_1, F192, F81 x2).

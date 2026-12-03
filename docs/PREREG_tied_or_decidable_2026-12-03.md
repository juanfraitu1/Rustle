# PREREG row 2090: reads with no difference at all belong to every place; the rest is the pool (2026-12-03)

Registered before any count. `bench/o2_truth/own_genome_sim.py tiedsplit` with `OGS_RULES=2` (self-test passes).
Workspace `~/ws/r2090_tied_or_decidable`. Data, truth and arms of rows 2085 / 2088 / 2089 (HG002 on CHM13).

## The user's ruling (2026-12-03)
"The reads that are truly tied and with no difference at all should be accepted as belonging to all; maybe the pool is
those reads in which there is at least 1 nucleotide or intron to go about."

## Definitions
- **No difference at all.** Two alignments of one read have the same SHAPE: the same CIGAR in the read's own orientation
  with intron lengths dropped. Then they differ in no matched or mismatched base, no indel, no clipped base and no intron
  position: nothing in the read tells the two places apart.
- **Accepted places** of a read = its primary and every family alignment within 10 `ms` of it with the same shape.
- **Right, with every identical place accepted** = one of the accepted places is the right place (truth by place, rules 2).
- **Contested pool** (row 2088, 1,155 reads) split: `no difference` when an alignment of the opposite class (right against
  wrong) has the primary's shape; `something to go on` otherwise.

## Gate
S0: the scored reads and the primary's figure of row 2085 are reproduced (125,509 reads, 124,828 right).

## What is reported
The share of reads that are shared (another place of no difference); the overall figure with every identical place
accepted, beside the primary's 0.9946; the two parts of the pool with the primary and both arms of row 2089 on each.

## Bar
- T1: on the reads with something to go on, the family-wise arm is at least 0.05 above the primary.

## Prediction
About 40% of the pool is `no difference`. With identical places accepted the overall figure rises by about 0.001.
T1 FAILS: on the reads with something to go on the primary is right about 0.75 and the family-wise arm below it.

## Reading
T1 holds -> on the reads that carry a difference, the family-wise choice is a gain: it gets a confirmation on another
sample. T1 fails -> the per-read family-wise choice stays closed on the user's own definition of the pool, and the
`no difference` reads are reported as shared, which is what the pipeline writes.

## Current state (2026-12-03)
First run: S0 failed by 79 reads. My counter left out the reads whose primary is on no family copy, which row 2085
scores; the right count was identical. Counter corrected, re-run, S0 HOLDS (125,509; 124,828). First output kept
(`result.first.txt`); no other figure changed except the denominators.
- Shared reads (another place of no difference at all): 763 of 125,509 (0.6%).
- Right with every identical place accepted: 124,857 = 0.9948 (primary alone 0.9946).

| contested pool | reads | primary right | fewest differences | family-wise |
|---|---|---|---|---|
| no difference at all | 75 | 46 = 0.613 | 0.613 | 0.493 |
| something to go on | 1,080 | 750 = 0.694 | 0.669 | 0.660 |
- T1 FAILS (0.660 against 0.694).
Prediction: wrong on the split (I expected about 40% with no difference; it is 6.5%), right on T1.
Reading: the contested reads are almost all reads WITH a difference to go on, and on them the primary is right more
often than either rule. The reads with no difference at all are 0.6% of the family reads; accepting every identical
place for them is what the pipeline writes, and it changes the overall figure by 29 reads.

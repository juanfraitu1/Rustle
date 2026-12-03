# PREREG row 2089: a family-wise choice among a read's alignments, on the contested pool (2026-12-03)

Registered before any result. `bench/o2_truth/own_genome_sim.py familywise` with `OGS_RULES=2` (self-test passes).
Workspace `~/ws/r2089_family_wise_rerank`. Follows row 2088 (ceiling: 359 reads can be fixed, 796 can be broken).

## Question (advisor, through the user)
"minimap2 may give the same score to two alignments with one substitution each; with a family-wise view we can recognise
one as an error or locate the differences that place the read more specifically."

## What a family-wise view can add to the alignment score
A position where two reference copies differ is already in the score: a read with one copy's base loses a mismatch at the
other. What the aligner cannot know is what THIS individual's copy looks like. So the rule:
- **Own alleles.** At each family copy, from the reads placed there without any rival (one alignment within 10 `ms` of
  the read's best): a base in >= 3 of them and >= 0.2 of those covering the position is the individual's allele at that
  place (row 1783's thresholds, taken unchanged; nothing is tuned here).
- **Choice.** Among a read's alignments on family copies within 10 `ms` of the primary, each is counted for differences:
  mismatched bases + indel events + clipped bases. The read moves to another alignment only when that one has at least
  one difference fewer than the primary (equal: the primary stays).
  - Arm N: differences from the reference.
  - Arm F (family-wise): a mismatch equal to the individual's own allele at that place is not counted. A mismatch seen
    only in this read stays a difference at every copy: an error does not move a read.
  - Arm P: the primary (minimap2).

## Data and truth
HG002 on CHM13, row 2085's D1 (rules 2, right by place). The contested pool of row 2088: 1,155 reads, primary right 796.
The pool comes from the data the rule is scored on; the rule is fixed here and not tuned, and a confirmation on another
sample is run only if F1 and F2 hold.

## Gate
S0: the pool is reproduced (1,155 reads, primary right 796).

## Bars
- F1: arm F is right on the pool for at least 0.05 more than the primary (0.689 -> >= 0.739).
- F2: over all reads, arm F fixes at least twice as many as it breaks, and at least 20.
- F3: arm F is at least 0.02 above arm N on the pool (the family context adds to counting differences).

## Prediction
All three FAIL: F about 0.69-0.71, fixes and breaks about equal. (Row 1783, the same idea on the older truth, moved 5
reads right and 12 wrong.)

## Reading
F1 and F2 hold -> the family-wise choice is a gain on the reads minimap2 cannot decide; confirm on the chimpanzee, then
it is the user's call whether it becomes a stage. Otherwise -> the per-read family-wise re-assignment is closed on the
corrected truth as well, with the size of what was at stake (359 reads, 0.29%).

## Current state (2026-12-03, 2 min)
S0 HOLDS (1,155 reads, primary right 796). Own alleles: 7,593, from 126,173 reads placed without a rival.
| arm | right on the pool | moved off the primary | fixed | broken |
|---|---|---|---|---|
| P primary (minimap2) | 796 = 0.689 | 0 | 0 | 0 |
| N fewest differences from the reference | 768 = 0.665 | 195 | 22 | 50 |
| F family-wise (own alleles not counted) | 750 = 0.649 | 543 | 43 | 89 |
F1 FAILS, F2 FAILS, F3 FAILS: as predicted.
Reading (registered): the per-read family-wise re-assignment is closed on the corrected truth as well. What was at
stake: at most 359 reads, 0.29% of the family reads. No confirmation run (F1 and F2 did not hold).
Note: the family-wise arm does find more right moves than plain counting (43 against 22), and more wrong ones (89
against 50); among the reads minimap2 cannot decide, its primary is right 69% of the time and neither rule beats that.

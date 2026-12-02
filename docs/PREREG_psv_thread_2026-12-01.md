# PREREG: can a read be threaded through the copy that its own PSV columns pick, when every reference copy is a path? (register 2046, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (login node, ~3 min): BOTH FAIL as predicted. All decidable 17,992: primary wrong 62, vote fixes 9, breaks 89; near ties (S2) fixes 2 of 44, breaks 29. `r2046_psv_thread/hg.txt`.

## Question (user, 2026-12-01)
The assembler ignores small differences (SNPs, small indels) that the `--eqx` CIGAR shows. If a family graph offered every
copy as a path, the read's own differences at the columns where the paths differ (PSVs) should say which path it threads.
Row 1777 tested this with the SAMPLE's alleles added as bubbles (failed every bar) and row 1783 with certified own alleles
(failed). Not tested: the plain form, paths = every reference copy (this includes annotated, unexpressed copies).

## Method
HG002 origin truth `r1785_truth_repair/hg/reads.tsv` (status `decidable`: origin known against HG002's own haplotypes;
candidate 0 = the primary), records `r1776_hg002_room/mm.sel.bam` (CHM13, `splice:hq --eqx -Y -N 50 -p 0.1`).
Per read: paths = its candidate places whose record aligns >= 0.9 of the primary's aligned read bases (a place covering
less is not a path the read could thread). Each record -> events in ORIGINAL read coordinates (X and I per base, D one per
event at its read position). Over the read interval every path covers, a column is a PSV column when the paths' events
there differ; the vote = the path with the fewest events on PSV columns (= fewest events in the shared interval, since
columns equal in all paths add equally). Unique minimum = a call; else tie.
Judged: primary right / wrong (0 in origin or not); vote at an origin, elsewhere, or tie.
Fixed = primary wrong and vote at an origin; broken = primary right and vote unique elsewhere. All strata, and S2 apart.

## Claims
- T1 threading helps: fixed >= 0.10 of the wrong primaries AND fixed >= 2 x broken.
- T2 it is not just the primary again: the vote differs from the primary for >= 5% of the reads where it calls.

## Predictions
Both FAIL: on reference paths the PSV vote is the alignment score restricted to the shared interval, so it agrees with the
primary; where it differs it is through clipping / partial paths, and it breaks as many as it fixes.
If T1 holds, threading on reference paths is a candidate for the reads with wrong primaries (then the next check is a
second sample with truth, KB3781).

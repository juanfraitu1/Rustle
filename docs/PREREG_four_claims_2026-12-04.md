# PREREG rows 2096-2099: four ways to say more than "the primary", none of them re-placing a read (2026-12-04)

Registered before any count. `bench/o2_truth/own_genome_sim.py readtab` (one table per reference) and `readstat` (the four
analyses); self-test passes. Workspaces `~/ws/r2096_reference_choice` (tables and results of all four),
`r2097_confidence_vs_mapq`, `r2098_counts_per_place`, `r2099_sets_at_place_level`. No new mapping.

## Why (user, 2026-12-03 / 04)
Rows 2094 and 2095: a set of near-tied places is not a sharp claim over minimap2's primary, and choosing ONE place is
closed. The user asked what else could put us "slightly better than minimap2, or more"; I named four directions and
the user asked for all four to be registered and run together. The register holds no earlier test of any of them.

## Data
HG002 reads, truth by place, classes and denominators of row 2085 (rules 2), on 17 human references:
- development (9): CHM13 and the eight haplotypes of row 2086. The model of row 2095 was fitted on them.
- new (8): the haplotypes of HG00621, HG01106, HG02148, HG03540 (mapped for row 2095, never used to shape a rule).
What was SEEN of these 17 before today: each reference's share of rightly placed primaries, the set counts at copy
level (rows 2094, 2095), and the weights of row 2095's model (MAPQ -0.90, `ms` gap -0.75). Not seen: `de` per
reference or family, MAPQ against the `ms` lead as a ranking of reads, any count per place, sets at place level.

A **place** is the truth's own unit: a copy, or the whole array when the copy lies in an array of the counterpart
tables (overlapping arrays of the two haplotypes' tables merged); a record on no copy model is its own place.
Gate for all rows, G0: "the primary's place equals the read's true place" agrees with the class RIGHT for >= 0.999 of
the reads with one true place, on every reference; and the copy-level shares of reads with one place reproduce rows
2094 / 2095 (CHM13: 0.9723 exact ties, 0.9536 within 10).

## Row 2096: can the BAM alone say which reference places the reads best?
The same reads are placed right 96.4-99.5% of the time depending on the human assembly: a spread larger than any rule
has gained. Statistic, fixed here: the mean `de` (minimap2's divergence) of the primaries.
- R1: over the 17 references, Spearman of the mean `de` with the share of rightly placed primaries <= -0.60.
- R2: per family with >= 50 reads on every reference and a spread of >= 0.05 in its share right: the median over
  families of the Spearman (family mean `de`, family share right) across references <= -0.50, on >= 10 families.
Reported: the same with the share of reads that have a rival within 10 `ms`, and with the mean MAPQ; the rank by truth
of the reference with the lowest mean `de`.
Prediction: R1 FAILS (two humans differ from a third by about the same amount everywhere; the failures sit in a few
families). R2 HOLDS (where a reference lacks or has diverged a copy, that family's reads align with more differences).
Limit: CHM13 is complete, the other 16 are contig-level; 17 points; one individual's reads.

## Row 2097: is the `ms` lead a better confidence than MAPQ?
Per read: wrong = not RIGHT (WRONG, ABSENT, off a copy). Our confidence = the primary's `ms` minus the best `ms` of a
record at another copy (no such record = highest); "clear" = lead > 10, the class of stage `o2`. minimap2's = MAPQ.
- M1: AUC (a right read ranks above a wrong one) of the lead >= AUC of MAPQ + 0.02, on >= 6 of the 8 new references.
- M2: wrong reads among the clear reads <= 0.9 x the wrong reads among as many reads taken by highest MAPQ (reads of
  one MAPQ value taken in proportion), on >= 6 of 8.
Prediction: both FAIL. MAPQ is computed from the same chain scores and carried the larger weight in row 2095's model;
I expect the two within 0.02 of each other.

## Row 2098: reads per place
Reads with one true place. Truth = reads per place. Estimates on the same reads: `primary` (each read to its primary's
place); `split 10` (equally over the places of the records within 10 `ms`); `split ties`; `EM` (the engine of stage
`o2`, `eq_classes.em_weighted`: candidates within 10, weight exp(-gap), reads with one place placed). Measure:
misallocated share = half the sum over places of |estimate - truth|, over the reads.
- Q1: EM's misallocated share <= 0.9 x the primary's, on >= 6 of the 8 new references.
- Q2 (reported with a verdict): the same for `split 10`.
Prediction: Q2 FAILS (a split moves more right reads off their place than wrong ones onto it). Q1 FAILS narrowly: the
EM pulls the split back towards the larger place, I expect it within 10% of the primary either way. Row 1970 found no
quantification advantage on planted reads; here the errors are systematic, which is the reason to look.
Limit: places, not copies inside arrays; reads with two possible true places are left out.

## Row 2099: sets, counted at the truth's own level
Rows 2094 / 2095 counted two copies of one array as two places for sharpness and as one for containment. Here both at
place level. Containment does not change (already known).
- P1: reads with one place >= 0.98, set within 10 `ms`, on >= 6 of the 8 new references.
- P2: the same for exact ties.
Seen at copy level on these references: within 10: 0 of 8; exact ties: 4 of 8.
Prediction: P2 HOLDS, P1 FAILS (0.95-0.975: many near ties are with records on no copy model or in another array).
A holding bar here makes the wording of the method document sharper ("places", not "copies"); it does not undo the
verdicts of rows 2094 and 2095, which were registered at copy level.

## What none of the four does
Re-place a read, change a default, or test an ape (the apes have no third genome here).

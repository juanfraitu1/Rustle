# PREREG row 2095: the set of exact `ms` ties, and a set chosen with more of the BAM record (2026-12-03)

Registered before any count on the confirmation references and before the model is fitted.
`bench/o2_truth/own_genome_sim.py setthird / setother` with `OGS_FEAT_OUT`, and `setmodel` (self-test passes).
Workspace `~/ws/r2095_tie_set_features`. Follows row 2094 (not confirmed: the set of band 10 gives 3-7% of the reads a set).

## Question (user, 2026-12-03)
"Can we make the exact-tie set a registered test? Maybe we can use the `ms` tag plus other aspects of the BAM, like the
CIGAR, eqx, minimizers."

## What is already known (so this row is not read as new where it is not)
- Arm A's numbers on CHM13, the eight haplotypes of row 2086 and the two apes were SEEN as a reported band of row 2094:
  one place 0.969-0.997, wrong primaries repaired 0.02-0.38. Those eleven references are development here.
- Choosing ONE place with the CIGAR / = X differences, error context, PSVs or own alleles is closed (rows 1922, 1923,
  2046, 2089, 2090). Arm B does not choose one place: it decides which near-tied records enter the SET.

## Arms
- A, exact ties: the primary and every record whose `ms` equals the read's best.
- B, model: the primary and every record within 50 `ms` of the read's best that a logistic model accepts. Features of
  the record against the primary, all read off the BAM: `ms` gap to the primary and to the best, AS gap, NM difference,
  `de` difference (divergence), log ratio of `cm` (minimizers on the chain) and of `s1` (chaining score), difference in
  aligned read bases (clipping), same CIGAR shape (= / X / I / D in read orientation, intron lengths dropped: row
  2090), difference in intron count, the primary's MAPQ, records within 10 of the best, read length.
  Label: the record is at a right place and the primary is not. Fitted ONCE on the nine human development references
  (CHM13 + row 2086's eight), ridge 1e-3; the cut is the one that leaves 0.985 of those reads with one place. Frozen
  (`model.json`) before the confirmation references are scored.

Truth, classes, places and denominators: row 2094's, unchanged.

## Confirmation references (unseen: never mapped)
Maternal and paternal assemblies of HG00621, HG01106, HG02148, HG03540 (HPRC year 1, workspace `hprc_panel_2026-12-03`),
HG002 reads, mapped and given copy models with row 2086's commands.
Apes (KB3781, AG18354, other haplotype): arm A was seen, so it is reported only; arm B is a transfer of the frozen
model to genomes it was not fitted on, reported with the same bars, no verdict on the row.

## Gates
- G0: arm A and band 10 computed from the feature tables reproduce row 2094's counts on HG002 on CHM13 (191 and 357
  repaired; one place 0.9723 and 0.9536).
- G1: each new reference scores >= 0.80 of its reads (row 2086's gate).

## Bars, on the eight unseen haplotypes
- A1: at least 0.98 of the reads get one place, on >= 6 of 8.
- A2: at least 0.10 of the wrong primaries have the right place in the set, on >= 6 of 8.
  (0.10 is set from the seen references: 8 of 9 human ones reach it. A low bar: the arm can never be worse than the
  primary; what is confirmed is that the gain is there on genomes not looked at.)
- B1: at least 0.98 of the reads get one place, on >= 6 of 8.
- B2: wrong primaries repaired >= arm A's share + 0.10 on the same reference, on >= 6 of 8.
Arm A is confirmed by A1 and A2; arm B by B1 and B2. Arm B confirmed = a candidate for an opt-in output, not a default.

## Prediction
A1 holds (narrowly: 6 or 7 of 8). A2 holds. B1 holds (the cut is set for it). B2 FAILS: within near ties the records
differ little beyond `ms` itself (row 1922: identical AS, NM and clipping in 96% of the planted ties), so I expect the
model to repair about what the `ms` band repairs at the same share of reads, +0.00 to +0.08 over arm A.

## Limits
One individual's reads (HG002) on every human reference; the model is fitted on human references only; places inside
an array count as different places for sharpness; the set is made of minimap2's records (`-N 20 -p 0.5`), so a right
place minimap2 did not report cannot be in any set.

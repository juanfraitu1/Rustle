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

## Current state (2026-12-03, job 4544960)
G0 HOLDS (CHM13 from the feature tables: 191 and 357 repaired, one place 0.9723 and 0.9536, as row 2094).
G1 HOLDS on all eight new references (scored share 0.877-0.966).
Model: 276,930 records of nine references, 8,938 repairs; cut 0.1297. Largest standardised weights: records within 10
of the best -1.07, intron-count difference +1.01, the primary's MAPQ -0.90, gap to the best -0.75, `cm` ratio +0.46;
same CIGAR shape +0.01. `model.json` was frozen before the new references were scored.

| unseen reference | arm | primary right | right place in the set | wrong primaries repaired | share | reads with one place |
|---|---|---|---|---|---|---|
| HG00621.maternal | A exact ties | 0.9896 | 0.9908 | 147 of 1072 | 0.137 | 0.9746 |
| HG00621.maternal | B model | 0.9896 | 0.9909 | 159 of 1072 | 0.148 | 0.9711 |
| HG00621.maternal | band 10 | 0.9896 | 0.9945 | 596 of 1072 | 0.556 | 0.9401 |
| HG01106.maternal | A exact ties | 0.9918 | 0.9934 | 202 of 800 | 0.253 | 0.9903 |
| HG01106.maternal | B model | 0.9918 | 0.9932 | 170 of 800 | 0.212 | 0.9906 |
| HG01106.maternal | band 10 | 0.9918 | 0.9954 | 446 of 800 | 0.557 | 0.9440 |
| HG02148.maternal | A exact ties | 0.9909 | 0.9943 | 414 of 946 | 0.438 | 0.9895 |
| HG02148.maternal | B model | 0.9909 | 0.9944 | 428 of 946 | 0.452 | 0.9898 |
| HG02148.maternal | band 10 | 0.9909 | 0.9959 | 605 of 946 | 0.640 | 0.9620 |
| HG03540.maternal | A exact ties | 0.9708 | 0.9729 | 259 of 1948 | 0.133 | 0.9696 |
| HG03540.maternal | B model | 0.9708 | 0.9729 | 254 of 1948 | 0.130 | 0.9656 |
| HG03540.maternal | band 10 | 0.9708 | 0.9751 | 521 of 1948 | 0.267 | 0.9254 |
| HG00621.paternal | A exact ties | 0.9875 | 0.9880 | 65 of 679 | 0.096 | 0.9686 |
| HG00621.paternal | B model | 0.9875 | 0.9884 | 104 of 679 | 0.153 | 0.9705 |
| HG00621.paternal | band 10 | 0.9875 | 0.9898 | 263 of 679 | 0.387 | 0.9356 |
| HG01106.paternal | A exact ties | 0.9644 | 0.9651 | 78 of 2634 | 0.030 | 0.9738 |
| HG01106.paternal | B model | 0.9644 | 0.9654 | 113 of 2634 | 0.043 | 0.9753 |
| HG01106.paternal | band 10 | 0.9644 | 0.9662 | 206 of 2634 | 0.078 | 0.9418 |
| HG02148.paternal | A exact ties | 0.9881 | 0.9922 | 502 of 1292 | 0.389 | 0.9856 |
| HG02148.paternal | B model | 0.9881 | 0.9924 | 526 of 1292 | 0.407 | 0.9859 |
| HG02148.paternal | band 10 | 0.9881 | 0.9971 | 1114 of 1292 | 0.862 | 0.9325 |
| HG03540.paternal | A exact ties | 0.9923 | 0.9941 | 233 of 732 | 0.318 | 0.9854 |
| HG03540.paternal | B model | 0.9923 | 0.9942 | 242 of 732 | 0.331 | 0.9876 |
| HG03540.paternal | band 10 | 0.9923 | 0.9969 | 579 of 732 | 0.791 | 0.9559 |

**NEITHER ARM CONFIRMED.**
- A1 FAILS: exact ties leave >= 0.98 of the reads with one place on 4 of 8 (0.969-0.990; bar 6 of 8). Predicted to hold: wrong.
- A2 HOLDS: >= 0.10 of the wrong primaries repaired on 6 of 8 (0.03-0.44), as predicted.
- B1 FAILS: 4 of 8 (the cut set on the development references does not carry over). Predicted to hold: wrong.
- B2 FAILS: 0 of 8; the model repairs -0.04 to +0.06 of the wrong primaries against exact ties, as predicted.
- Apes (reported): the model is at or under exact ties on both (KB3781 10 against 15 repaired, AG18354 53 against 56).

Reading: the other fields of the BAM record (AS, NM, `de`, `cm`, `s1`, clipping, CIGAR shape) do not say which
near-tied record is the right place beyond what `ms` says; the closed per-read rows said so for choosing one place,
this row says it for choosing the members of a set. What stands on the unseen references: the right place is among
the exact `ms` ties for 3-44% of the wrong primaries, among the records within 10 for 8-86%; the price is 1-3% and
4-7% of the reads given about two places. A set can only add; it is never under the primary.
Files: workspace `r2095_tie_set_features/` (`confirm.txt`, `dev.apply.txt`, `ape.apply.txt`, `model.json`, feature tables, BAMs).

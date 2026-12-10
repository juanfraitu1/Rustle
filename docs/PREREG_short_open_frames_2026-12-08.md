# Row 2232: open frames from 50 amino acids (2026-12-08)

User, 2026-12-08: "lets do 50 aminoacids, also in CAT they use 50% similarity and 35% coverage".
From row 2231's per-family look on A119b: DEFB (15 of 15 truth pairs) and SPANXN (9 of 10) are missed because no
open frame under 100 amino acids is taken (`MIN_AA = 100` in `tools/transcript_proteins.py`).
On the user's second remark: the protein rule here is already 50 / 0.35 (identity >= 50 %, alignment >= 0.35 of the
longer protein), the blastp rule of Yoo et al.; it counts identical positions. Counting similar positions
(BLOSUM62 score above zero) at 50 was tested without the repeat filter and failed (rows 2196, 2223); it is run
again here as a description, with the filter on.

## The change (fixed before the run)
`RUSTLE_PROTEINS_MIN_AA=50` (opt-in; default 100). Everything else today's default: every transcript's longest
open frame, exact Smith-Waterman BLOSUM62 with score floor 112, identity 50, cover 0.35, repeat filter
(`*.te_simple.bed`), union with the stage's families.

## Samples
A119b (seen: the short families were found there), and unseen for this question: human testis, WTC11 r1, gorilla
testis, mouse testis. Reference = the same pipeline at 100 (row 2231 Amendment 2 tables).

## Claims
- **M1 (short families): on A119b at least 10 of the 15 DEFB pairs and 7 of the 10 SPANXN pairs are found.**
- **M2 (recall): wide recall is not lower in any of the five samples and at least 0.005 higher in three.**
- **M3 (no flood): predicted pairs at most 1.2 times the reference in every sample, and the related share of the
  false pairs not lower by more than 0.02.**
Description: identity replaced by similar positions at 50 (`PF_MEASURE=similar`), same samples; the largest protein
families; TCEAL / APOL / GAGE v PAGE with it.

## Verdict rule
M1-M3 hold -> candidate default (the user's call). M3 fails -> short open frames need their own guard; say which.

## My predictions
M1 holds for SPANXN, fails for DEFB (a 60-70 residue alignment at 50 % identity scores near the floor of 112).
M2 holds. M3 fails on the deep samples (short chance open frames chain).

## Limits
One threshold, chosen by the user. The score floor of 112 was set for longer proteins.

## Outcome (run 2026-12-08, jobs 4577617-4577621; a first submission failed on a module missing from the snapshot)
| sample | wide recall at 100 | at 50 | pairs at 100 | at 50 | related share of false pairs 100 -> 50 |
|---|---|---|---|---|---|
| A119b | 0.798 | 0.805 | 103,811 | 126,331 | 0.80 -> 0.66 |
| human testis | 0.811 | 0.817 | 112,385 | 130,914 | 0.74 -> 0.64 |
| WTC11 r1 | 0.801 | 0.835 | 65,289 | 65,688 | 0.98 -> 0.98 |
| gorilla testis | 0.831 | 0.840 | 81,836 | 83,097 | 0.89 -> 0.88 |
| mouse testis | 0.683 | 0.698 | 19,610 | 22,573 | 0.49 -> 0.46 |

- **M1 FAILS**: SPANXN 10 of 10 (from 6), DEFB 0 of 15. Predicted.
- **M2 HOLDS**: recall +0.006 to +0.034 in all five. Newly found: metallothioneins (0 -> 6 of 6 on the testis
  samples, 1 -> 15 of 15 on WTC11 r1), CCL 3 of 6, OR2L 3 of 3, mouse Klk1b 36 -> 55 of 55, Zfp / Gm 68 -> 113 of 121.
- **M3 FAILS**: pairs 1.22 x on A119b (1.17, 1.01, 1.02, 1.15 elsewhere); related share of the false pairs falls by
  0.15 / 0.11 on the deep human samples and 0.04 in mouse testis. Predicted for the deep samples. New protein
  families of 97-208 units appear there (not identified).
DEFB not diagnosed (no pair in either arm; mouse Defb 3 of 58).

Similar positions instead of identity, at 50 (description, repeat filter on): wide recall 0.871 / 0.879 / 0.881 /
0.887 / 0.984; TCEAL 36 of 36, APOL 15 of 15, GAGE v PAGE 72 of 72, PAGE 15 of 15, mouse Gm 7,852 of 7,859. Predicted
pairs 2,320,044 / 2,335,937 / 437,717 / 1,041,000 / 55,775 (7 to 22 times in the primates, 2.8 times in mouse);
largest protein family 2,506 / 2,511 / 799 / 577 / 385. It finds exactly the families identity misses and chains
in the primates.
Verdict: 50 amino acids is not a candidate default by the bars (M3); `RUSTLE_PROTEINS_MIN_AA` stays opt-in at 100.

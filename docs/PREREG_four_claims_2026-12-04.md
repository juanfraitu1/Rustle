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

## Current state (2026-12-04, jobs 4545424 tables, then the analysis alone)
The first job built the 17 tables and its analysis step stopped on a missing import in the snapshot folder
(infrastructure; no count was made). The analysis was rerun on the same tables with the same script.

**G0: FAILS in its first part.** The copy-level shares reproduce rows 2094 / 2095 on every reference (CHM13 0.9723 and
0.9536). But "primary's place = true place" agrees with the class RIGHT for 0.989-0.9999, under 0.999 on 13 of 17. Every
disagreement is one way (checked on three references: 239, 1,342 and 299 reads, none the other way): the primary is
at ANOTHER COPY OF THE SAME MERGED ARRAY where the truth table names one copy, so my place unit is coarser than the
truth's for 0.1-1.1% of the reads. Rows 2096 and 2097 do not use places. Rows 2098 and 2099 do: their numbers stand
under this failed gate and are to be read as "arrays merged across the two haplotypes' tables".

| reference | primary right | mean `de` | AUC lead | AUC MAPQ | wrong among clear reads | same number of reads by MAPQ | misallocated: primary | EM | split 10 | one place: ties | within 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CHM13 (dev) | 0.9946 | 0.00888 | 0.9182 | 0.8784 | 263 | 218.0 | 0.0029 | 0.0038 | 0.0039 | 0.9972 | 0.9935 |
| HG00438.maternal (dev) | 0.9722 | 0.01007 | 0.7626 | 0.8199 | 2004 | 1850.9 | 0.0157 | 0.0154 | 0.0150 | 0.9965 | 0.9767 |
| HG00438.paternal (dev) | 0.9812 | 0.00969 | 0.9002 | 0.8725 | 578 | 527.3 | 0.0157 | 0.0098 | 0.0167 | 0.9854 | 0.9682 |
| HG02257.maternal (dev) | 0.9815 | 0.01039 | 0.9066 | 0.7881 | 951 | 1002.9 | 0.0163 | 0.0157 | 0.0228 | 0.9938 | 0.9676 |
| HG02257.paternal (dev) | 0.9872 | 0.01173 | 0.8101 | 0.7671 | 756 | 711.3 | 0.0107 | 0.0085 | 0.0179 | 0.9937 | 0.9706 |
| HG03516.maternal (dev) | 0.9890 | 0.00756 | 0.8484 | 0.8367 | 445 | 420.2 | 0.0083 | 0.0074 | 0.0141 | 0.9955 | 0.9771 |
| HG03516.paternal (dev) | 0.9799 | 0.00928 | 0.7353 | 0.5848 | 1902 | 1884.4 | 0.0177 | 0.0175 | 0.0200 | 0.9965 | 0.9906 |
| HG01891.maternal (dev) | 0.9907 | 0.01048 | 0.8392 | 0.8342 | 501 | 474.8 | 0.0063 | 0.0062 | 0.0103 | 0.9968 | 0.9837 |
| HG01891.paternal (dev) | 0.9853 | 0.01282 | 0.7646 | 0.8900 | 1452 | 858.2 | 0.0040 | 0.0036 | 0.0106 | 0.9974 | 0.9798 |
| HG00621.maternal (new) | 0.9896 | 0.00981 | 0.7522 | 0.7929 | 537 | 507.0 | 0.0091 | 0.0085 | 0.0132 | 0.9965 | 0.9784 |
| HG00621.paternal (new) | 0.9875 | 0.01179 | 0.7220 | 0.7433 | 883 | 697.0 | 0.0089 | 0.0091 | 0.0145 | 0.9957 | 0.9816 |
| HG01106.maternal (new) | 0.9918 | 0.01101 | 0.8632 | 0.8177 | 394 | 364.2 | 0.0065 | 0.0053 | 0.0111 | 0.9975 | 0.9845 |
| HG01106.paternal (new) | 0.9644 | 0.01139 | 0.7028 | 0.6211 | 3659 | 3399.8 | 0.0233 | 0.0235 | 0.0281 | 0.9967 | 0.9821 |
| HG02148.maternal (new) | 0.9909 | 0.01027 | 0.9147 | 0.9069 | 318 | 262.7 | 0.0065 | 0.0062 | 0.0117 | 0.9916 | 0.9775 |
| HG02148.paternal (new) | 0.9881 | 0.00996 | 0.9230 | 0.9148 | 275 | 254.6 | 0.0098 | 0.0088 | 0.0166 | 0.9916 | 0.9682 |
| HG03540.maternal (new) | 0.9708 | 0.00960 | 0.9197 | 0.8548 | 1200 | 1253.6 | 0.0061 | 0.0050 | 0.0111 | 0.9938 | 0.9676 |
| HG03540.paternal (new) | 0.9923 | 0.00832 | 0.9354 | 0.9108 | 213 | 184.8 | 0.0058 | 0.0053 | 0.0093 | 0.9924 | 0.9770 |

- **Row 2096: BOTH FAIL.** R1: Spearman of the mean `de` with the share placed right -0.20 over 17 references (bar
  -0.60; as predicted). R2: 17 families qualify, median Spearman -0.09 (bar -0.50; I predicted it would hold: wrong).
  Reported: share of reads with a rival within 10 `ms` -0.36, mean MAPQ +0.26; the reference with the lowest `de`
  (HG03516 maternal) is 7th of 17 by truth. The BAM does not say which human assembly places the reads best.
- **Row 2097: BOTH FAIL (as predicted).** M1: the lead's AUC is >= MAPQ's + 0.02 on 4 of 8 new references (higher at
  all on 6 of 8, and on 13 of 17). M2: 0 of 8; at the number of reads we call clear, MAPQ keeps FEWER wrong reads on 15
  of 17 references. Neither confidence is better than the other; "clear" is not a better filter than MAPQ.
- **Row 2098: BOTH FAIL (as predicted).** Q1: the EM's misallocated share is <= 0.9 x the primary's on 2 of 8 new
  references (lower at all on 6 of 8; 0.5-2.4% of the reads are misallocated either way). Q2: 0 of 8, an equal split
  is worse than the primary on 16 of 17. The EM did not converge in 5,000 rounds on 6 of 17 references (last step
  2e-5 to 2.5e-4 reads a round). No quantification advantage on real reads either (row 1970 said so for planted ones).
- **Row 2099: P2 HOLDS, P1 FAILS (as predicted), under the failed gate above.** Exact ties: 0.992-0.9975 of the reads
  get one place on 8 of 8 new and 9 of 9 development references. Within 10 `ms`: 0.968-0.985, >= 0.98 on 3 of 8.

What this adds to rows 2094 / 2095: for the set of exact `ms` ties, at the truth's own level, more than 99% of the
reads keep one place on every one of 17 human references, and the set holds the right place for 3-44% of the wrongly
placed reads (>= 10% on 6 of 8 unseen references, row 2095 A2). That is the one statement of "at least as good as the
primary, and a little better" that every registered bar it was put to has met, with the place unit's caveat.
Files: workspace `r2096_reference_choice/` (`result.txt`, one read table per reference, the scorer's snapshot).

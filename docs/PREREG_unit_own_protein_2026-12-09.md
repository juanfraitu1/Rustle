# Row 2237: a locus takes its protein only from inside itself (2026-12-09)

User, 2026-12-08: "can we focus on false positives, how can we remove them? while gaining more family members".

## Step 0 (A119b, WTC11 r1; false pairs of the similar-position + MCL form, row 2236)
The false pairs are three things.
1. **Zinc fingers** (A119b 79,840 of 137,832; WTC11 r1 64,028 of 93,148): real relatives the truth does not list.
2. **Old superfamilies across gene trees**: RAB with RHO / RAS / RAP, CDK with MAPK and other kinases, DDX. These are
   the bulk of the "unrelated" false pairs; they share a fold and are real, very old relatives.
3. **A foreign gene inside a large family**: CYP3A7, ANKRD, CCDC, PRPSAP, FOXO each paired with some 400 zinc fingers.
   Cause found for CYP3A7: a protein unit is a stretch of overlapping coding pieces and takes the name of its
   commonest stage locus; a read-through transcript chains a zinc-finger gene 90 kb upstream into the CYP3A7 stretch,
   and the zinc-finger protein (the longest) becomes CYP3A7's protein. Of 1,957 stage-locus units on A119b, 160 carry
   a protein whose coding pieces lie outside the locus (median 8 kb away); 18 of 382 on WTC11 r3, 14 of 250 in mouse
   cortex. This is a defect of the unit naming, in the default (identity) form too.

## The change (`PF_UNIT_OWN=1`, off by default until the user decides)
A transcript whose coding pieces lie outside the stretch's commonest stage locus does not take that locus's name: it
keeps its own stage locus, or becomes a unit outside any stage family. The locus then takes its longest protein
from its own transcripts.

## Arms and samples
Identity 50 / components (the default) and similar 50 / MCL 2.0 (the opt-in), each with and without the change; all
13 scored samples. None has been run with the change; all were seen without it.

## Claims
- **U1: with the change no protein unit named after a stage locus has its protein outside that locus (by
  construction; checked).**
- **U2: wide recall not lower by more than 0.005 in any sample, either form.**
- **U3: unrelated false pairs fall in at least 10 of 13 samples, either form.**
- **U4: on A119b the CYP with zinc-finger false pairs are gone.**
Description: predicted pairs, related false pairs, known pairs gained.

## Verdict rule
U1, U2, U4 hold and U3 holds -> offered to the user as a correction of the default unit naming (old numbers kept as
superseded). U2 fails -> the change stays opt-in and the lost pairs are named.

## My predictions
U1, U2, U4 hold. U3 holds for the similar form and is weak for the identity form (falls, by a few hundred pairs).
Recall moves by less than 0.005 either way. The old-superfamily pairs (class 2) stay: this change does not touch them.

## Limits
Outside transcripts without a stage locus share one unit per stretch. Classes 1 and 2 are not errors of the method
and no rule here removes them.

## Outcome (run 2026-12-09, job 4578107)
Old naming -> with the change. Recall = wide recall.

| sample | identity: recall | unrelated false | predicted pairs | similar + MCL: recall | unrelated false |
|---|---|---|---|---|---|
| A119b | 0.798 -> 0.798 | 20,139 -> 3,381 | 103,811 -> 87,085 | 0.850 -> 0.850 | 29,068 -> 16,461 |
| human testis | 0.811 -> 0.812 | 28,182 -> 3,819 | 112,385 -> 88,042 | 0.861 -> 0.861 | 38,639 -> 20,074 |
| gorilla testis | 0.831 -> 0.831 | 8,662 -> 3,052 | 81,836 -> 76,233 | 0.848 -> 0.848 | 12,615 -> 11,223 |
| gorilla OR6737 | 0.714 -> 0.714 | 2,861 -> 1,757 | 72,999 -> 71,900 | 0.753 -> 0.753 | 11,745 -> 10,516 |
| HG002 | 0.786 -> 0.808 | 5,929 -> 5,174 | 74,125 -> 73,753 | 0.789 -> 0.809 | 8,352 -> 7,485 |
| WTC11 r1 / r2 / r3 | 0.801 -> 0.812 / 0.793 -> 0.803 / 0.781 -> 0.792 | 1,369 -> 1,297 / 1,140 -> 1,109 / 706 -> 604 | about equal | unchanged (0.818 / 0.814 / 0.805) | 10,452 -> 10,245 / 9,058 -> 9,006 / 9,730 -> 8,250 |
| gorilla KB3781 | 0.827 -> 0.827 | 1,272 -> 1,262 | equal | 0.837 -> 0.837 | 8,103 -> 8,093 |
| mouse testis | 0.683 -> 0.683 | 5,770 -> 5,746 | equal | 0.702 -> 0.702 | 8,139 -> 8,109 |
| mouse adrenal | 0.884 -> 0.885 | 21,893 -> 22,603 | 32,902 -> 33,845 | 0.889 -> 0.889 | 38,100 -> 36,724 |
| mouse cortex | 0.907 -> 0.915 | 27,995 -> 27,974 | equal | 0.924 -> 0.932 | 45,516 -> 45,762 |
| mouse heart | 0.827 -> 0.846 | 23,551 -> 23,748 | equal | 0.838 -> 0.857 | 36,671 -> 36,893 |

- **U1 FAILS narrowly**: proteins still outside their locus on three samples (A119b 8, HG002 2, human testis 22;
  before: 160 on A119b); zero on the other ten. Cause of the remainder not looked at.
- **U2 HOLDS**: recall never lower; higher by 0.008-0.022 on HG002, the three WTC11 replicates (identity form),
  mouse cortex and heart (loci that carried a neighbour's protein get their own back).
- **U3 HOLDS**: unrelated false pairs fall in 11 of 13 samples in both forms (rise slightly in mouse adrenal and
  heart for identity, cortex and heart for similar). On the deep testis samples the identity form loses 83 % and
  86 % of them (20,139 -> 3,381; 28,182 -> 3,819).
- **U4 HOLDS**: CYP with zinc-finger false pairs on A119b 740 -> 0 (identity), 776 -> 0 (similar).
Predictions: U1 predicted to hold, fails by a few units. "Small effect for identity" WRONG: the identity form
gains most, because one foreign member of a 400-member family is 400 pairs.
With the change, similar + MCL against identity on A119b: recall 0.850 v 0.798, unrelated false 16,461 v 3,381.
What is left in the similar form is class 2 (old superfamilies), which no rule here removes.
Verdict by the registered rule (U1 fails): stays behind `PF_UNIT_OWN=1`; offered to the user as a correction of the
unit naming. No default changed.

## DEFAULT since 2026-12-09 (user: "yes lets make it the default")
`protein_families.py` names units this way unless `PF_UNIT_OWN=0`. Protein-tier numbers of earlier rows (2201-2236)
were made with the old naming and stand as SUPERSEDED where they differ; the table above gives old and new for the
default identity form on all 13 samples. New reference tables: workspace `r2237_unit_own_protein/T.id.union.copies.tsv`.

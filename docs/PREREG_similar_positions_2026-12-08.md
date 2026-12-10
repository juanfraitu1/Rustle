# Row 2233: similar positions instead of identical ones in the protein tier (2026-12-08)

User goal, 2026-12-08: test whether counting similar positions (BLOSUM62 score above zero) recovers the diverged
families (TCEAL, APOL, GAGE with PAGE) without chaining; thresholds 60, 65, 70 %, cover 0.35, repeat filter on;
A119b plus at least three samples unseen for this question; bar: those families recovered and predicted pairs at
most 1.5 times the identity rule. No default changes.

Known before (row 2232, description): similarity at 50 recovers TCEAL 36 of 36, APOL 15 of 15, GAGE with PAGE 72 of
72 on A119b, at 7-22 times the predicted pairs in primates (one family of 2,500 units). Seen with it: A119b, human
testis, WTC11 r1, gorilla testis, mouse testis.

## Fixed before the run
`PF_MEASURE=similar` (share of aligned positions whose BLOSUM62 score is above zero), `PF_IDENT` = 60, 65, 70,
`PF_COVER` 0.35, exact Smith-Waterman with score floor 112, repeat filter `*.te_simple.bed`, open frames from 100
amino acids (today's default), union with the stage's families. Reference = the identity rule at 50 with the same
filter (row 2231 Amendment 2 tables). Score: `pairscore.py --level eutheria`, per-family readout.
Samples: A119b (seen) and, unseen for this question, HG002, WTC11 r2, gorilla OR6737, mouse adrenal.

## Claims, per threshold
- **H1 (the diverged families): on A119b TCEAL >= 30 of 36, APOL >= 12 of 15, GAGE with PAGE >= 60 of 72.**
- **H2 (no chain): predicted pairs at most 1.5 times the identity rule's in every one of the five samples.**
- **H3: wide recall not lower than the identity rule's in any sample.**
A threshold passes if H1, H2 and H3 hold.
Description: the same families on the unseen samples where they are expressed; the largest protein family; the
related share of the false pairs.

## Verdict rule
A threshold passes -> candidate for the protein tier's measure (the user's call; nothing changes here).
None passes -> similarity alone does not separate the diverged families from the chain; report the closest.

## My predictions
60: H1 holds, H2 fails. 70: H2 holds, H1 fails. 65: one of the two fails. No threshold passes.

## Limits
Three thresholds on one measure. H1 is judged on a sample where the families were already seen with similarity at
50. The truth lists few zinc-finger pairs, so their false pairs dominate every count.

## Outcome (run 2026-12-08, jobs 4577706-4577710)
**No threshold passes.** Wide recall and predicted pairs (times the identity rule's):

| sample | identity 50 | similar 60 | similar 65 | similar 70 |
|---|---|---|---|---|
| A119b | 0.798, 103,811 | 0.806, 1.50 x | 0.791, 1.08 x | 0.777, 0.83 x |
| HG002 | 0.786, 74,125 | 0.794, 1.31 x | 0.768, 1.02 x | 0.732, 0.79 x |
| WTC11 r2 | 0.793, 49,204 | 0.810, 1.38 x | 0.772, 1.07 x | 0.772, 0.90 x |
| gorilla OR6737 | 0.714, 72,999 | 0.726, 1.35 x | 0.705, 1.05 x | 0.675, 0.86 x |
| mouse adrenal | 0.884, 32,902 | 0.899, 1.44 x | 0.851, 1.08 x | 0.797, 0.74 x |

The diverged families on A119b (truth pairs found; identity / 60 / 65 / 70): TCEAL 10 / 13 / 10 / 10 of 36; APOL
6 / 6 / 6 / 2 of 15; GAGE with PAGE 12 / 12 / 12 / 12 of 72; PAGE 3 / 3 / 3 / 3 of 15. Unseen samples: TCEAL 0 / 4 /
1 / 0 of 15 (HG002), 6 / 7 / 6 / 6 of 21 (WTC11 r2), 2 / 9 / 6 / 2 of 28 (gorilla); APOL 3 / 3 / 3 / 1 of 6 and of 10.

- **H1 FAILS at 60, 65 and 70**: none of the three families reaches its bar at any threshold.
- **H2 HOLDS at 60** (1.31-1.50 times; A119b at 1.497), at 65 and at 70.
- **H3 HOLDS at 60** (recall +0.008 to +0.017 in all five), **FAILS at 65 and 70** (lower in all five).
Predictions: "no threshold passes" right; the reasons wrong for 60 (predicted: families recovered, chain; found:
no chain, families not recovered).
What it shows: TCEAL, APOL and GAGE with PAGE are tied only between 50 and 60 % similar positions (row 2232: all
recovered at 50), the same band in which the chain of 2,500 units forms. One similarity threshold does not
separate them. Similarity at 60 is a slightly looser identity rule: +0.01 to +0.02 wide recall for 1.3-1.5 times
the pairs, the extra pairs mostly zinc fingers. Largest protein family at 60 / 65 / 70: A119b 465 / 429 / 380.
At 65 and 70 pairs between real family members are lost (PRR 11 -> 7, BEX 6 -> 2, mouse Zfp 317 -> 272 -> 220).
No default changed.

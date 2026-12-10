# Row 2234: similar positions at 50 with a guard against the chain (2026-12-08)

User, 2026-12-08: "lets test similarity at 50% with something other than a threshold to stop the chain".
Rows 2232 / 2233: at 50 % similar positions TCEAL, APOL and GAGE with PAGE are all tied, and connected components
chain 2,500 units into one family (7-22 times the predicted pairs in primates); raising the threshold to 60 loses
those families. So the links are kept at 50 and the grouping is changed.

## Arms (fixed before the run; all with `PF_MEASURE=similar`, `PF_IDENT=50`, score floor 112, repeat filter on,
open frames from 100 amino acids, union with the stage's families)
- **chain**: connected components, cover 0.35 (the failing form, for reference).
- **mcl**: the same links clustered by MCL, inflation 2.0, weight = similar share x covered share of the longer
  protein (`PF_CLUSTER=mcl`, the stage's clustering; tested with the identity rule in row 2167).
- **whole**: connected components, but a link must cover 0.70 of the longer protein (`PF_COVER=0.7`): two proteins
  that resemble each other along their length, not in one shared domain.
- **both**: MCL on the links of **whole**.
Reference = identity 50 / cover 0.35 with the same filter (row 2231 tables).

## Samples
A119b (the families were seen there) and HG002 (seen at 60-70); not yet used with similarity: WTC11 r3, gorilla
KB3781, mouse cortex.

## Claims, per arm (the bars of row 2233)
- **H1: on A119b TCEAL >= 30 of 36, APOL >= 12 of 15, GAGE with PAGE >= 60 of 72.**
- **H2: predicted pairs at most 1.5 times the identity rule's in every one of the five samples.**
- **H3: wide recall not lower than the identity rule's in any sample.**
An arm passes if H1, H2, H3 hold. Description: largest protein family; zinc-finger pairs; related share of false pairs.

## Verdict rule
An arm passes -> candidate measure and grouping for the protein tier (the user's call; nothing changes here).
None passes -> report the closest and what blocks it.

## My predictions
mcl: H1 holds for GAGE with PAGE and TCEAL, H3 fails (MCL cuts the zinc fingers, which hold a fifth to a half of
the truth pairs). whole: H2 holds, H1 fails on TCEAL (several pairs cover 0.5-0.6). both: as whole. No arm passes.

## Limits
The cover of 0.70 is one more number, chosen before the run from the TCEAL / APOL / PAGE covers seen in row 2231
(0.52-1.08). MCL has one inflation value. H1 is judged on a sample where these families were already looked at.

## Outcome (run 2026-12-08, jobs 4577835-4577839)
**No arm passes; MCL is the closest and misses two bars narrowly.** Wide recall, predicted pairs as a multiple of
the identity rule's:

| sample | identity | chain | mcl | whole | both |
|---|---|---|---|---|---|
| A119b | 0.798 | 0.864, 20.8 x | 0.850, 1.35 x | 0.807, 1.23 x | 0.801, 0.85 x |
| HG002 | 0.786 | 0.822, 6.3 x | 0.789, 1.30 x | 0.738, 1.21 x | 0.710, 0.84 x |
| WTC11 r3 | 0.781 | 0.840, 9.6 x | 0.805, 1.49 x | 0.761, 1.35 x | 0.743, 0.97 x |
| gorilla KB3781 | 0.827 | 0.906, 3.4 x | 0.837, 1.44 x | 0.810, 1.33 x | 0.806, 0.89 x |
| mouse cortex | 0.907 | 0.924, 10.0 x | 0.924, 1.62 x | 0.921, 1.48 x | 0.913, 1.07 x |

A119b, truth pairs found (identity / chain / mcl / whole / both): TCEAL 10 / 36 / 16 / 13 / 13 of 36; APOL 6 / 15 /
15 / 15 / 15 of 15; GAGE with PAGE 12 / 72 / 72 / 12 / 12 of 72; PAGE 3 / 15 / 15 / 10 / 10 of 15; FCGR 3 / 9 / 9 / 9 / 9
of 9; zinc fingers 416 / 416 / 414 / 416 / 404 of 445. Largest protein family: 2,391 / 451 / 437 / 348.

- **mcl**: H1 FAILS on TCEAL alone (16 of 36; APOL and GAGE with PAGE complete). H2 FAILS on mouse cortex alone
  (1.62; the four primates 1.30-1.49). H3 HOLDS (+0.003 to +0.052 in all five).
- **whole**: H1 FAILS (TCEAL 13, GAGE with PAGE 12), H2 holds, H3 FAILS (HG002 -0.048, WTC11 r3 -0.020, KB3781
  -0.017: NPIPB, CEACAM / PSG and zinc-finger pairs between proteins of unequal length are lost).
- **both**: H1 and H3 FAIL.
Predictions: "no arm passes" right. Wrong on MCL: it does not cut the zinc fingers (414 of 416 on A119b, 291 of 303
on HG002); it splits TCEAL instead. Right on the 0.70 cover losing TCEAL; not foreseen that it loses NPIPB.
The extra pairs of mcl are mostly zinc fingers (A119b 58,253 -> 64,239 false zinc-finger pairs) and related genes
(related share of false pairs 0.80 -> 0.79 on A119b, 0.92 -> 0.91 on HG002, 0.30 -> 0.31 in mouse cortex).
No default changed.

# Row 2235: similar positions at 50 grouped by MCL, confirming run (2026-12-08)

User, 2026-12-08: "lets try the 50% with mcl opt in and confirm".
Row 2234: this form raised wide recall on five samples at 1.3-1.6 times the identity rule's predicted pairs and
missed two bars (TCEAL on A119b; the pair bar on mouse cortex). It is now an opt-in of stage `proteins`
(`RUSTLE_PROTEINS_SIMILAR=1` = `PF_MEASURE=similar PF_CLUSTER=mcl`). This row confirms it on samples that have
not been run in this form.

## Fixed before the run
Links: >= 50 % similar positions (BLOSUM62 above zero), cover 0.35, score floor 112; MCL inflation 2.0, weight =
similar share x covered share; repeat filter on; open frames from 100 amino acids; union with the stage's
families. Reference = identity 50 / cover 0.35, connected components, same filter (row 2231 tables).
Samples (none run with similarity + MCL): human testis, WTC11 r1, WTC11 r2, gorilla testis, gorilla OR6737, mouse
testis, mouse adrenal, mouse heart. Mouse heart has not been run with similarity at all; the others were run with
another similarity form (rows 2232 / 2233).

## Claims
- **C1: wide recall not lower than the identity rule's in any of the eight samples.**
- **C2: predicted pairs at most 1.5 times the identity rule's in each of the five primate samples.**
- **C2m: the same bar in each of the three mouse samples.**
- **C3: no protein family above 600 units in any sample (no chain).**
- **C4: TCEAL and APOL pairs found are never fewer than with the identity rule, and more in at least half of the
  samples where the family has truth pairs.**
Description: per-family gains and losses; zinc fingers; related share of false pairs.

## Verdict rule
C1, C2, C3, C4 hold -> the opt-in is confirmed for primates and offered as a default (the user's call). C2m is
reported as it falls: row 2234 saw 1.62 in mouse cortex, so mouse may need its own judgement.

## My predictions
C1, C3, C4 hold. C2 holds, with one cell-line sample close to 1.5. C2m fails in at least one mouse sample.

## Limits
MCL inflation is not tuned. The pair bar is a ratio to a table whose pairs are mostly zinc fingers.

## Outcome (run 2026-12-08, jobs 4578016-4578024)
| sample | wide recall, identity | similar + MCL | predicted pairs x | largest protein family | TCEAL | APOL |
|---|---|---|---|---|---|---|
| human testis | 0.811 | 0.861 | 1.34 | 450 | 10 -> 16 of 36 | 6 -> 15 of 15 |
| WTC11 r1 | 0.801 | 0.818 | 1.43 | 384 | 6 -> 12 of 28 | - |
| WTC11 r2 | 0.793 | 0.814 | **1.55** | 336 | 6 -> 9 of 21 | - |
| gorilla testis | 0.831 | 0.848 | 1.32 | 422 | 6 -> 12 of 28 | 3 -> 6 of 10 |
| gorilla OR6737 | 0.714 | 0.753 | 1.46 | 425 | 2 -> 12 of 28 | 3 -> 6 of 10 |
| mouse testis | 0.683 | 0.702 | 1.27 | 375 | 0 -> 3 of 3 | - |
| mouse adrenal | 0.884 | 0.889 | **1.74** | 280 | 1 -> 4 of 10 | 0 -> 2 of 2 |
| mouse heart | 0.827 | 0.838 | **1.57** | 290 | 0 -> 3 of 3 | 1 -> 0 of 1 |

- **C1 HOLDS**: recall higher in all eight (+0.005 to +0.050).
- **C2 FAILS** by one sample: WTC11 r2 at 1.55 (the other four primates 1.32-1.46). Predicted to hold with one close.
- **C2m FAILS**: mouse adrenal 1.74, heart 1.57 (testis 1.27). Predicted.
- **C3 HOLDS**: largest protein family 280-450 (the plain chain: 339-2,365).
- **C4 FAILS** by one pair: TCEAL more in all eight, APOL more in four of five; mouse heart loses its one Apol pair.
Gains elsewhere: GAGE with PAGE 12 -> 72 of 72, PAGE 3 -> 15 of 15, FCGR 3 -> 9 of 9 (human testis); XAGE pairs 0 ->
12 / 10 (gorilla); mouse Sycp / 1700013H16Rik with Gm 0 -> 89 of 91 each. Losses: MCL splits part of the zinc
fingers in gorilla (139 -> 132, 142 -> 135) and mouse testis (Zfp 67 -> 46 of 118, Zfp with Gm 68 -> 39 of 121);
CEACAM 6 -> 3; mouse Ifi 18 -> 10 (adrenal).
Through the driver (`driver/`, WTC11 r1, `RUSTLE_PROTEINS_SIMILAR=1`): exit 0, largest protein families 380 / 100 /
89 / 37; the driver test passes with the two new cases.
Verdict by the registered rule: not confirmed as a default (C2 and C4 each miss by one cell). It stays OPT-IN.
What holds on all 13 samples of rows 2234 + 2235: recall is higher everywhere and there is no chain.

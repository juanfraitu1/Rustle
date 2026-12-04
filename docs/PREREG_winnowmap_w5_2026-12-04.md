# PREREG row 2106: Winnowmap with minimap2's seed window (w = 5), so that its repeat weighting is tested alone (2026-12-04)

Registered before any count. Scorer `bench/o2_truth/three_methods.py` (unchanged, snapshot of row 2102), workspace
`~/ws/r2106_winnowmap_w5`.

## Current state
RUN 2026-12-04 (job 4545847, 3,486 s). See "Outcome" at the end.

## Why
Row 2102 ran Winnowmap as shipped: its splice presets keep a seed window of 25, minimap2's use 5. The follow-up of
row 2102 found that the window alone makes 1,419 of 1,451 HLA-DRB reads align across two copies (minimap2 `-w 25`
does the same). So row 2102 tested "weighting + sparser seeds" together. The advisor's claim is about the weighting.

Seen before registering: everything of row 2102 and its follow-up, including a local run of the 1,451 HLA-DRB reads
on 0.8 Mb of chr6 (Winnowmap `-w 5`: 639 across both copies without weighting, 93 with). Nothing of the arms below
on the whole sample.

## Data, truth, population
Those of row 2102: HG002 reads, truth by place (row 2085, rules 2), CHM13 (125,509 scored, 681 not right under the
primary) and HG01106 paternal (114,405 scored, 4,073 not right). Whole sample.

## Arms (each on both references; options of the reference's minimap2 run plus `-w 5`)
- **P** minimap2's primary (the reference arm).
- **W0** Winnowmap 2.03, `-w 5`, no `-W`: the fork without its weighting. Control.
- **W1** Winnowmap 2.03, `-w 5 -W` (the k = 15 lists of rows 1782 / 2102). **Verdict arm.**
- **W2** the patched build of row 1784 (Winnowmap2 method on for spliced reads), `-w 5 -W`. **Verdict arm.**

Gate G0: every index log reads `skip: 5`. Gate S0: the scorer gives 125,509 / 124,828 on CHM13.

## Bars (those of row 2102; n0 = reads P does not place right)
HELPS: fixed - broken >= 0.10 x n0 and fixed >= 2 x broken. HURTS: net <= -0.10 x n0. Otherwise NO DIFFERENCE.
"The weighting helps" = W1 or W2 HELPS on CHM13 and on HG01106 paternal, each against P.
Second reading, registered because row 2102 showed family F232 (HLA-DRB) is scored by the larger half of two-copy
alignments: the same verdicts without F232. If the two readings differ, both are reported and the one without F232
is the one quoted.
Reported, no bar: W1 against W0 (fixed / broken with W0 as the base: the weighting inside the fork); primaries of
F232 across both copies per arm; moved reads; the gain and control halves of the row 2102 panel.

## Predictions (mine)
G0 holds. W1 and W2: NO DIFFERENCE on both references, with and without F232 (CHM13 net -100 to +20; HG01106
paternal net -300 to +300). W0 about the same as W1 (W1 against W0 within +-50 on CHM13). F232 reads across both
copies under W1: under 500 on CHM13.

## Limits
One individual's reads, two references, one k-mer list threshold (Winnowmap's documented 0.9998), no grid over w.
`-w 5` is not a setting Winnowmap's authors recommend.

## Outcome (2026-12-04)
G0 HOLDS (six logs `skip: 5`). S0 HOLDS (125,509 / 124,828).

| arm | CHM13: fixed / broken, net, verdict | HG01106 paternal: fixed / broken, net, verdict | CHM13 without F232 | HG01106 paternal without F232 |
|---|---|---|---|---|
| W0 fork, no weighting | 123 / 599, -476, HURTS | 1,320 / 2,241, -921, HURTS | 110 / 577, -467, HURTS | 98 / 236, -138, NO DIFFERENCE |
| W1 weighting | 125 / 584, -459, HURTS | 135 / 2,364, -2,229, HURTS | 114 / 576, -462, HURTS | 95 / 236, -141, NO DIFFERENCE |
| W2 weighting + Winnowmap2 method | 223 / 2,170, -1,947, HURTS | 250 / 2,335, -2,085, HURTS | 210 / 412, -202, HURTS | 149 / 313, -164, NO DIFFERENCE |

**The weighting does not help**: neither verdict arm HELPS on either reference, in either reading. The two readings
differ on HG01106 paternal (HURTS with F232, NO DIFFERENCE without); the one without F232 is the one to quote.

Reported, no bar:
- W1 against W0 (the weighting inside the fork), without F232: 30 / 25 (+5) on CHM13, 18 / 21 (-3) on HG01106
  paternal. With F232: +17 and -1,308 (1,311 of the breaks are F232). The weighting moves almost nothing; what
  Winnowmap loses against minimap2 it loses already without its weighting (W0), i.e. it is the fork (based on an
  older minimap2), not the repeat-aware seeds. Largest families on CHM13: F16 (6 / 152), F3 (35 / 136).
- F232 reads minimap2 keeps in one copy and the arm aligns across both: CHM13 W0 645, W1 96, W2 1,386; HG01106
  paternal W0 1,958, W1 2,084, W2 2,250. So `-w 5` removes the cross-copy alignments on CHM13 for W1 only, and not
  on HG01106 paternal; F232 stays a family the scorer cannot judge.
- Against row 2102 (w = 25), without F232: W1 -408 / -102 then, -462 / -141 now; W2 -326 / -309 then, -202 / -164 now.
  The seed window was not what cost Winnowmap its reads outside HLA-DRB.

Predictions: G0 right. W1 / W2 NO DIFFERENCE: WRONG on CHM13 (HURTS, -459 and -1,947 against my -100 to +20; without
F232 still HURTS), wrong on HG01106 paternal with F232, right without. W0 about W1 on CHM13: right (+17). F232 across
both copies under W1 on CHM13 under 500: right (96).

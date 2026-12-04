# PREREG row 2106: Winnowmap with minimap2's seed window (w = 5), so that its repeat weighting is tested alone (2026-12-04)

Registered before any count. Scorer `bench/o2_truth/three_methods.py` (unchanged, snapshot of row 2102), workspace
`~/ws/r2106_winnowmap_w5`.

## Current state
REGISTERED 2026-12-04, not run.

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

# Row 2236: MCL inflation for the similar-position protein tier, and what the extra pairs are (2026-12-08)

User, 2026-12-08: "can we test other inflations and the pair count?"
Row 2235: similar positions at 50 grouped by MCL (inflation 2.0) raises wide recall on every sample and does not
chain, but predicted pairs are 1.27-1.74 times the identity rule's (bar 1.5) and TCEAL stays split.

## Fixed before the run
Same links as rows 2234 / 2235 (their alignment tables are reused); `PF_INFLATION` = 1.4, 1.7, 2.0, 2.5, 3.0, 4.0.
- **Tuning samples** (row 2234's): A119b, HG002, WTC11 r3, gorilla KB3781, mouse cortex.
- **Confirming samples** (row 2235's): human testis, WTC11 r1, WTC11 r2, gorilla testis, gorilla OR6737, mouse
  testis, adrenal, heart. All 13 were seen at inflation 2.0, none at another value.
- **Picking rule:** among the inflations whose predicted pairs are at most 1.5 times the identity rule's in all five
  tuning samples, the one with the highest mean wide recall; if none qualifies, the one with the lowest worst ratio.

## Claims, for the picked inflation on the eight confirming samples
- **K1: wide recall not lower than the identity rule's in any.**
- **K2: predicted pairs at most 1.5 times the identity rule's in every one.**
- **K3: TCEAL pairs found never fewer than with the identity rule.**

## The pair count (description, every inflation, all 13 samples)
Predicted pairs split into: truth pairs found; false pairs that are related genes by another source; false pairs
that are unrelated; and of all false pairs, those in a zinc-finger family key (ZNF, ZFP, ZSCAN, ZKSCAN, KRBOX, Zfp).
The ratio to the identity rule is given for each part, because the total is dominated by zinc fingers.

## Verdict rule
K1-K3 hold -> that inflation is the form to offer as a default (the user's call). Otherwise the opt-in keeps 2.0
unless the picked value is better on every claim.

## My predictions
The rule picks 2.5 or 3.0. On the confirming samples K1 and K3 hold; K2 fails in mouse adrenal. Lower inflation
keeps TCEAL whole but multiplies pairs; no value gives TCEAL >= 30 of 36 on A119b under 1.5 times the pairs.
The unrelated false pairs grow by a larger factor than the total in the cell lines.

## Limits
Six values of one parameter; the pair bar is the one set in row 2233.

## Outcome (run 2026-12-08, job 4578058)
Tuning samples, wide recall and pairs x identity (A119b / HG002 / WTC11 r3 / KB3781 / mouse cortex):
| inflation | recall | pairs x | mean recall | worst ratio |
|---|---|---|---|---|
| 1.4 | 0.860 / 0.815 / 0.837 / 0.879 / 0.924 | 1.94 / 1.58 / 1.72 / 1.72 / 1.86 | 0.863 | 1.94 |
| 1.7 | 0.861 / 0.791 / 0.837 / 0.860 / 0.924 | 1.51 / 1.36 / 1.55 / 1.50 / 1.71 | 0.855 | 1.71 |
| 2.0 | 0.850 / 0.789 / 0.805 / 0.837 / 0.924 | 1.35 / 1.30 / 1.49 / 1.44 / 1.62 | 0.841 | 1.62 |
| 2.5 | 0.814 / 0.778 / 0.801 / 0.850 / 0.923 | 1.29 / 1.24 / 1.42 / 1.38 / 1.57 | 0.833 | 1.57 |
| 3.0 | 0.811 / 0.767 / 0.798 / 0.823 / 0.921 | 1.24 / 1.19 / 1.36 / 1.30 / 1.49 | 0.824 | 1.49 |
| 4.0 | 0.649 / 0.403 / 0.346 / 0.317 / 0.296 | 0.14-0.32 | 0.402 | 0.32 |
| identity | 0.798 / 0.786 / 0.781 / 0.827 / 0.907 | 1 | 0.820 | |

**The rule picks 3.0** (the only value besides 4.0 under 1.5 times on all five). On the eight confirming samples:
**K1 HOLDS** (recall +0.002 to +0.016), **K2 FAILS** (mouse adrenal 1.63; the other seven 1.20-1.46), **K3 HOLDS**.
Predicted.
But 3.0 no longer does what the form is for. A119b, pairs found at identity / 1.4 / 1.7 / 2.0 / 2.5 / 3.0 / 4.0:
TCEAL 10 / 36 / 36 / 16 / 13 / 13 / 13 of 36; GAGE with PAGE 12 / 72 / 72 / 72 / 12 / 12 / 12 of 72; PAGE 3 / 15 / 15 /
15 / 10 / 10 / 10; APOL 6 / 15 at every value; zinc fingers 416 / 414 ... 414 / 31. TCEAL is whole only at 1.4 and
1.7 (confirming samples at 1.7: 36 of 36, 28 of 28, 21 of 21, 28 of 28, 28 of 28); GAGE with PAGE is lost from 2.5.
At 1.7 on the confirming samples: recall 0.870 / 0.843 / 0.834 / 0.865 / 0.780 / 0.702 / 0.893 / 0.839, pairs 1.42 /
1.49 / 1.59 / 1.44 / 1.56 / 1.32 / 1.86 / 1.66 times. At 4.0 the zinc fingers fall apart and recall collapses.
No inflation gives both the families and the pair bar.

## The pair count (identity -> inflation 2.0)
| sample | found | related false | unrelated false | pairs outside zinc fingers |
|---|---|---|---|---|
| A119b | 2,032 -> 2,165 | 81,640 -> 108,764 | 20,139 -> 29,068 (1.44 x) | 3.9 x |
| HG002 | 621 -> 623 | 67,575 -> 87,068 | 5,929 -> 8,352 (1.41 x) | 3.8 x |
| human testis | 2,337 -> 2,481 | 81,866 -> 109,811 | 28,182 -> 38,639 (1.37 x) | 3.4 x |
| WTC11 r1 / r2 / r3 | 511 -> 522 / 460 -> 472 / 517 -> 533 | 63,409 -> 82,696 / 47,604 -> 66,935 / 62,391 -> 84,453 | 1,369 -> 10,452 / 1,140 -> 9,058 / 706 -> 9,730 (7.6 / 7.9 / 13.8 x) | 4.7 / 4.7 / 4.9 x |
| gorilla testis / OR6737 / KB3781 | 1,151 -> 1,174 / 615 -> 648 / 396 -> 401 | 72,023 -> 94,150 / 69,523 -> 94,020 / 64,098 -> 86,041 | 8,662 -> 12,615 / 2,861 -> 11,745 / 1,272 -> 8,103 (1.5 / 4.1 / 6.4 x) | 2.7 / 3.6 / 3.9 x |
| mouse testis / adrenal / heart / cortex | 8,218 -> 8,445 / 1,500 -> 1,507 / 1,252 -> 1,268 / 1,535 -> 1,564 | 5,622 -> 8,309 / 9,509 -> 17,638 / 9,363 -> 15,828 / 12,200 -> 20,385 | 5,770 -> 8,139 / 21,893 -> 38,100 / 23,551 -> 36,671 / 27,995 -> 45,516 (1.4-1.7 x) | 1.4 / 3.6 / 3.3 / 3.3 x |

The total-pairs ratio (1.3-1.7) hid the cost: the identity table is nine-tenths zinc-finger pairs, which barely
move (A119b 93,554 -> 100,061). Outside the zinc fingers the predicted pairs are 3-5 times the identity rule's in
every sample but mouse testis. Most of the new pairs are related genes by another source (older relatives); the
unrelated ones grow 1.4 times on the deep samples and 4-14 times on the cell lines and two gorilla samples, from a
small base (about 1,000 to about 9,000). Predicted for the cell lines.
Verdict: by the rule, 3.0, and it fails K2; the opt-in keeps 2.0. No default changed.

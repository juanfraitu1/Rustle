# Row 2240: why known pairs are still missed, and the score floor as the lever (2026-12-09)

User goal, 2026-12-09: examine the 91 targeted pairs that stayed missed with `PF_UNIT_SPLIT=1` (row 2239), examine
the pairs with no alignment at the score floor, then test lowering or replacing the floor (`PF_SW_SCORE`, 112) on
all 13 scored samples against the current default. No default changes.

## Examination 1: the 91 pairs (A119b; script `r2239_unit_split/missed/diag.py`)
107 targeted, 16 found with the split, 91 still missed:
- **44: the gene still has no protein because all its open frames are in repeats** (HMGN2 with HMGN4, ANP32D with
  ANP32A, MOAP1 with CCDC8 / PNMA8A / PNMA2). Step 0 of row 2239 filed these under "another gene's unit" wrongly: the
  cause is the repeat filter.
- **40: every coding transcript of the gene shares coding bases with a longer protein kept for another gene**
  (CYP4X1 with CYP4Z1, ZC3H11A with ZC3H11B, RBM4 with RBM4B, TAS2R14 with TAS2R19, NOS1AP with C1orf226): the two
  genes overlap or a read-through transcript carries both, so no non-overlapping second protein exists.
- **4: both have a protein now, identity under 50** (PCDHA8 / 9 / 12 with PCDHAC1 39-42 %, ZIM2 with ZNF696 34 %).
- **2: both have a protein now, no alignment at the score floor** (AC105052.1 with POLR2J3).
- **1: other** (BOLA2B).

## Examination 2: the pairs with no alignment at the score floor (A119b, default; `floor.py`, `floor_best.tsv`)
115 gene pairs (114 after merging the two orders). Best exact Smith-Waterman score of each:
0-40: 29; 40-60: 9; 60-80: 7; 80-100: 37; 100-112: 32. Shorter protein under 120 amino acids in 77, 120-150 in 11,
150-200 in 14, longer in 12. They are GAGE with PAGE (identity 33-41 %, similar 47-51 %, score 93-110, proteins of
110-117), TCEAL (identity 25-31 %, similar 40-54 %, score 94-111), C3orf56 with PRR23 (37 %), CCDC8 with PNMA6E (25 %).
**None of the 114 would pass identity 50 with cover 0.35 if there were no score floor at all**; the highest identity
among them is 41 %. Under the identity rule the floor is not what excludes these pairs. With similar positions
about a third reach 50 %.

## Test (fixed before the run)
Arms, all on the default form unless said (identity 50, cover 0.35, components, repeat filter, unit naming of row
2237):
- **flat80**: `PF_SW_SCORE=80`.
- **scaled**: `PF_SW_SCALE=0.8` (floor = 0.8 x the shorter protein's length, never above 112: 80 for 100 amino
  acids, 112 from 140).
- **sim80** (description, because examination 2 says the floor can only matter there): similar positions 50 + MCL 2.0
  with `PF_SW_SCORE=80`, against the same form at 112 (row 2237 tables).
Samples: all 13. Reference: the default tables of row 2237.

## Bars (the goal's), for flat80 and scaled against the default
- **B1: wide recall not lower in any sample.**
- **B2: unrelated false pairs at most 1.10 times in every sample.**
- **B3: largest protein family at most 1.10 times in every sample.**
- **B4: at least 40 of the 115 pairs found on A119b.**

## My predictions
flat80 and scaled: B1, B2, B3 hold with next to no change; **B4 fails with 0 to 3 of 115** (examination 2). sim80:
finds 30-50 of the 115 on A119b relative to sim at 112 (GAGE with PAGE2B / PAGE2), and adds unrelated false pairs.

## Limits
B4 is judged on the sample the pairs were listed on. sim80 has no bar of its own.

## Outcome (run 2026-12-09, job 4578348)
**The score floor is not the lever. Both default-form arms FAIL B4 with 0 pairs.**
- **flat80 and scaled** give the same tables as each other in every sample. Against the default: wide recall
  identical in all 13 (**B1 holds**, no pair gained anywhere); largest family identical (**B3 holds**); unrelated
  false pairs identical or 1.00-1.04 times in 12 samples and 1.44 times on HG002 (5,174 -> 7,459; **B2 FAILS** there);
  **B4 FAILS: 0 of the score-floor pairs found on A119b** (counted by gene name: 106 distinct name pairs of the 115).
  Predicted (0 to 3). A pair that reaches identity 50 over 0.35 of the longer protein already scores above 112.
- **sim80** (similar positions 50 + MCL, floor 80, against the same form at 112; description): wide recall never
  lower, +0.004 to +0.025 on eight samples (WTC11 r1 0.818 -> 0.843, r2 0.814 -> 0.834, r3 0.805 -> 0.823, OR6737
  0.753 -> 0.763, A119b 0.850 -> 0.855, human testis 0.861 -> 0.865, gorilla testis 0.848 -> 0.854), unchanged in
  HG002, KB3781 and the four mouse samples; unrelated false pairs 1.00-1.04 times; largest family unchanged. Of the
  106 pairs on A119b the similar form already finds 45 at floor 112 and 51 at floor 80. Predicted 30-50 relative
  gain: wrong, the gain from the floor is 6; the similar measure itself brings the 45.
What the examinations and this test say together: the pairs still missed by the default are missed by the identity
bar (short, diverged proteins: GAGE with PAGE, TCEAL), by the repeat filter, or because two genes share coding
bases; not by the score floor. Within the similar-position opt-in a floor of 80 is a small free gain on cell lines.
No default changed. `PF_SW_SCALE` stays in the script, off.

# Rows 2280, 2281: junction share as a tier test; every isoform's protein against one per locus

**Current state:** row 2280 RUN 2026-12-10: J1 and J3 HOLD, J2 FAILS on HG002, J4 FAILS (the junction share agrees
with the tiers but adds nothing to plain similarity). Row 2281 RUN 2026-12-10: K1 and K2 FAIL, every isoform's protein
is not a candidate, CLOSED.

User, 2026-12-10: "lets do the junction share and the every isoform protein vs one per locus". Both follow from the
question whether a locus A and its copy A' can be called a multi-copy family when their graphs are similar, and
whether diverged copies should be compared through the proteins of all their isoforms.

No default is changed by either row. A bar that holds makes a candidate for the user.

## Row 2280: the share of junctions carried to the nearest locus, as a test of recent copy against older relative
Workspace `r2280_junction_share`. Code: `bench/pan_graph/sample_graphs.py use ... --loci`, `tiers`.

What was seen before this file: the pooled counts of row 2277 on A119b and HG002 (multi-copy loci carry 804 of 904
junctions to their nearest locus, older relatives 807 of 3,568, control loci 26 of 2,685). No value per locus was
read on any sample, and no graph of WTC11 exists.

Fixed before the run.
- Graphs: a sample's own gene families with selective protein links (`PAN_CODON_LINKS=unaligned`), panels of row
  2275 for A119b and HG002; a new panel for WTC11 (replicate 1), same selection, leaving out every gene name and
  region of the two earlier panels and of `seen_hg.txt`.
- Per locus with a spliced transcript: nearest = the other spliced locus of its graph with the most shared bases.
  Junction share = junctions carried to the nearest locus / its own junctions. Two plain similarity measures beside
  it: shared graph bases / the shorter locus; matching bases of the best DNA record / the shorter locus.
- Labels: the pipeline's tiers. Multi-copy = a locus of a multi-copy family (stage table); older relative = a locus
  that is in a gene family only by the protein tier; control = a locus of neither, matched in size and introns.
- The cut on the junction share is taken on A119b alone (highest mean of the two classes' shares on the right side;
  the lowest such cut) and applied unchanged to HG002 and WTC11.
- J1: on HG002 and on WTC11, loci with a neighbour: junction share separates multi-copy loci from older relatives
  with AUC >= 0.90.
- J2: with A119b's cut, on HG002 and on WTC11: >= 0.85 of the multi-copy loci at or above it and >= 0.85 of the
  older relatives below it.
- J3: on HG002 and on WTC11, of the loci with at least one carried junction, >= 0.95 are family loci whose nearest
  locus is of their own family (a carried junction means a relative). Stated: the share of older relatives and of
  control loci with a carried junction.
- J4: the junction share adds to plain similarity: its AUC is >= 0.02 above that of the shared graph bases AND of the
  DNA alignment, on both samples. If J1 to J3 hold and J4 fails, the junction share is a reading of the same
  similarity at the splice sites, not a new test.
- Stated: the same with every locus (a locus without a neighbour has share 0); named pairs by the age of the
  duplication in Ensembl (within primates, before primates, not listed), as an outside label; counts per class.
- Limit stated now: the tier labels come from the pipeline (sequence and protein alignment), so J1 to J3 show that
  the junction share agrees with the tiers, not that the tiers are right. WTC11 and HG002 are both human.

Predicted: J1 holds (AUC 0.92 or more); J2 holds on the multi-copy side (>= 0.85) and on the older side (>= 0.90);
J3 holds; about half of the older relatives have a carried junction; J4 FAILS, the DNA alignment separates the
tiers at least as well (selective links exist only where there is no DNA record). Few multi-copy loci per sample
(about 40): wide intervals.

## Row 2281: every distinct protein of a locus against one per locus, in the protein tier
Workspace `r2281_all_isoform_proteins`. Code: `bench/pan_graph/protein_families.py`, opt-in `PF_UNIT_PROTEINS=all`
(unset = unchanged; self-test).

Fixed before the run.
- Default arm: the protein tier as it is (one protein per unit = the longest; exact Smith-Waterman, similar
  positions >= 50 %, cover 0.35 of the longer protein, score floor 80, MCL 2.0, open frames in repeats left out):
  the `sim80` tables of row 2240, re-run on one sample to show they reproduce.
- New arm: every distinct protein of a unit's transcripts is aligned (a protein contained in a longer one of the
  same unit is left out); two units are linked when ANY pair of their proteins meets the same rule, with the best
  pair's weight; everything else unchanged.
- Samples: eleven of row 2240's thirteen (A119b, HG002, WTC11 r1 / r2 / r3, gorilla KB3781, orangutan OR6737, mouse
  testis / adrenal / cortex / heart). The two six-ape testis runs are left out for compute (A119b is the deep one).
- Score: `pairscore.py` as in row 2240 (truth pairs up to Eutheria; mouse at its wide level).
- K1, gain: recall rises by >= 0.010 on at least 6 of the 11 samples.
- K2, no harm, on every sample: unrelated false pairs <= 1.10 x the default's, and the largest family <= 1.10 x the
  default's (the bars of row 2240).
- Candidate only if K1 and K2 hold. Stated: proteins aligned, time, pairs found and predicted per sample.

Seen before this file: the number of proteins the new arm aligns on three samples (A119b 64,394 against 25,796;
WTC11 r2 21,060 against 12,573; mouse testis 12,810 against 9,645). No alignment of the new arm was run.

Predicted: recall +0.000 to +0.008 (K1 FAILS: the tier's misses are unexpressed genes and loci without an open frame);
unrelated false pairs rise by 5-30 % on the deep samples (K2 FAILS on A119b); two to seven times the alignment time.
Estimated cost: one to two node-hours.

## Outcome
### Row 2280 (job 4592787, 3 min; `r2280_junction_share/tiers.txt`, per-locus tables `*.loci.tsv`)
Cut taken on A119b: junction share >= 0.928 = recent copy. WTC11 panel: 60 families of 215 eligible, 488 loci.

| loci with a neighbour | A119b (cut taken here) | HG002 | WTC11 (new panel) |
|---|---|---|---|
| multi-copy loci / older relatives | 42 / 159 | 44 / 159 | 10 / 165 |
| separation (AUC) by junction share | 0.935 | 0.965 | 0.994 |
| ... by shared graph bases | 0.997 | 1.000 | 1.000 |
| ... by DNA alignment | 0.955 | 1.000 | 1.000 |
| multi-copy loci at or above the cut | 36 of 42 (0.857) | 35 of 44 (0.795) | 10 of 10 |
| older relatives below the cut | 156 of 159 (0.981) | 157 of 159 (0.987) | 163 of 165 (0.988) |
| loci with a carried junction whose nearest is of their family | 132 of 134 (0.985) | 135 of 137 (0.985) | 114 of 116 (0.983) |
| older relatives (all) with a carried junction | 92 of 209 (0.440) | 91 of 212 (0.429) | 104 of 234 (0.444) |
| control loci with a carried junction | 2 of 251 | 2 of 256 | 2 of 244 |

- J1 HOLDS: AUC 0.965 (HG002) and 0.994 (WTC11, ten multi-copy loci only: the panel selection takes families with
  an older relative, and WTC11's have few multi-copy loci).
- J2 FAILS: on HG002 35 of 44 multi-copy loci (0.795) reach the cut, under 0.85; the older side holds on both
  (0.987, 0.988); WTC11 holds on both sides. One in five recent copies carries fewer than 0.93 of its junctions.
- J3 HOLDS: a locus with a carried junction has a relative as its nearest locus in 0.985 and 0.983 of cases; the two
  control loci per sample are split loci of one gene.
- J4 FAILS: shared graph bases and the DNA alignment separate the tiers perfectly on both test samples (1.000); the
  junction share is below both. Part of that is by construction: the multi-copy tier is defined by sequence
  alignment, so a sequence measure cannot lose against its own definition. Either way the junction share is not a
  better test of recent against old than the similarity it is read through.
- Outside label: of named pairs that Ensembl dates before the primates, 0 to 2 % reach the cut (median share 0.33
  to 0.38). Pairs dated within the primates with two names: 1, 3 and 2; multi-copy loci are mostly unnamed, so the
  outside label says nothing about the recent side.
- Predicted: J1 holds (right); J2 multi-copy side holds (WRONG on HG002, 0.795); older side holds (right); J3 holds
  (right); about half of the older relatives have a carried junction (0.43-0.44, right); J4 fails (right).
- What can be said: (1) a junction carried between two loci means they are relatives (0.98, three samples; the rest
  are two halves of one gene); (2) recent copies carry nearly all their junctions and older relatives few (AUC
  0.97-0.99), but a fixed cut misses one recent copy in five and plain similarity does the same job better;
  (3) 0.44 of older relatives share at least one intron position with a relative, the others none.
- Not a candidate as a classifier. No code is wired; `sample_graphs.py use --loci` and `tiers` stay as bench tools.

### Row 2281 (job 4592788, 91 min on one node = 1.5 node-hours; `r2281_all_isoform_proteins/*.wide.txt`)
The default arm re-run with the patched script and the switch unset is byte-identical on mouse testis.

| sample | recall, default > every isoform | pairs found | pairs predicted | unrelated false pairs | largest family | proteins aligned | alignment, s |
|---|---|---|---|---|---|---|---|
| A119b | 0.855 > 0.858 (+0.003) | 2,177 > 2,186 | 127,867 > 174,972 | 16,784 > 45,256 (x 2.70) | 453 > 495 | 25,796 > 64,746 | 2,446 |
| HG002 | 0.809 > 0.829 (+0.020) | 639 > 655 | 96,134 > 120,816 | 7,550 > 19,674 (x 2.61) | 415 > 445 | 16,597 > 42,586 | 5,438 |
| WTC11 r1 | 0.843 > 0.803 (-0.040) | 538 > 512 | 93,547 > 99,469 | 10,251 > 13,009 (x 1.27) | 384 > 395 | 13,484 > 26,830 | 3,864 |
| WTC11 r2 | 0.834 > 0.834 | 484 > 484 | 76,533 > 77,762 | 9,034 > 9,811 (x 1.09) | 338 > 348 | 12,573 > 21,166 | 1,879 |
| WTC11 r3 | 0.823 > 0.810 (-0.013) | 545 > 536 | 93,370 > 98,506 | 8,299 > 11,134 (x 1.34) | 387 > 392 | 13,562 > 27,266 | 3,683 |
| gorilla KB3781 | 0.837 > 0.860 (+0.023) | 401 > 412 | 94,609 > 103,368 | 8,117 > 11,495 (x 1.42) | 412 > 428 | 13,843 > 28,749 | 3,568 |
| orangutan OR6737 | 0.763 > 0.758 (-0.005) | 657 > 653 | 105,289 > 116,572 | 10,562 > 15,086 (x 1.43) | 428 > 448 | 15,883 > 32,253 | 4,198 |
| mouse testis | 0.702 > 0.702 | 8,445 > 8,448 | 25,246 > 27,374 | 8,401 > 10,363 (x 1.23) | 375 > 375 | 9,645 > 12,961 | 547 |
| mouse adrenal | 0.889 > 0.889 | 1,508 > 1,508 | 55,935 > 57,825 | 36,767 > 38,323 (x 1.04) | 280 > 289 | 12,152 > 17,260 | 1,653 |
| mouse cortex | 0.932 > 0.932 | 1,578 > 1,578 | 67,867 > 71,366 | 45,847 > 48,621 (x 1.06) | 330 > 337 | 12,738 > 21,340 | 3,572 |
| mouse heart | 0.857 > 0.857 | 1,296 > 1,296 | 54,147 > 56,224 | 36,987 > 38,578 (x 1.04) | 294 > 298 | 11,263 > 16,371 | 1,883 |

- K1 FAILS: recall rises by 0.010 or more on 2 of 11 samples (HG002, gorilla), is unchanged on five, and FALLS on
  three (WTC11 r1 -0.040, r3 -0.013, orangutan -0.005). The extra links change how MCL cuts the families, so known
  pairs that were together are split; the cause of the fall was not traced further.
- K2 FAILS on seven samples: unrelated false pairs 1.23 to 2.70 times the default's (A119b and HG002 2.6-2.7 x).
  The largest family stays within 1.10 x everywhere.
- Predicted: recall +0.000 to +0.008 (the size was wrong both ways: -0.040 to +0.023; K1 fails as predicted);
  unrelated false pairs +5-30 % on deep samples (WRONG in size: +161-170 %); two to seven times the time (2.4 x on
  A119b, about right).
- Every isoform's protein is not a candidate and is closed: one protein per locus, the longest, stays. The switch
  `PF_UNIT_PROTEINS=all` stays in the bench script as the record of the test; it is not in the driver.
- For the question that started it: comparing all protein isoforms does not find the diverged copies that one
  protein per locus misses. The tier's misses are genes the sample does not express and loci without an open frame
  (row 2239), which more isoforms of the same loci cannot supply.

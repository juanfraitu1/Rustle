# Rows 2280, 2281: junction share as a tier test; every isoform's protein against one per locus

**Current state:** REGISTERED 2026-12-10, before either run. Outcome: see the end of this file.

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

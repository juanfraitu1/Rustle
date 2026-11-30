# Pre-registration: RNA editing DETECTION on a non-reference individual, against its own DNA (register 2017, 2026-11-30)

Row 2011 showed that calling editing from a sequence's A>G differences to the REFERENCE fails on a sample that is not
the reference individual (OR6737: 37 sequences v 31 in a control class). The correction built since (rows 2014-2016)
writes its own list of editing sites: sites where two sequences of ONE sample, at one locus and isoform, differ by
A>G and nothing else (`OUT.editing.tsv`). That list is the detector. It has DNA truth so far only on the reference
individual (KB3781: 68 not in the DNA, 2 in) and on HG002's tied reads during development (48 v 0).

## Judged: HG002 (not the reference individual: reads on CHM13), ALL reads of its family loci
Never run on this path. `locus_sequences.py --editing 2` (the rule frozen in row 2015) on the family loci of
`r1931_hg002_sequences/hg`, prepared as in row 2004. Truth: `editing_truth.py` on the plain dump (reads of every
sequence with a substitution aligned to HG002's maternal and paternal assemblies, `r1776_hg002_room/{mat,pat}.mmi`): a
site is in the DNA when most carrying reads match a haplotype there.
- D1 (precision): detected editing sites that can be looked up, not in the DNA >= 0.90. Underpowered under 30.
- D2 (better than the naive call): the same share among ALL linked A>G substitutions of HG002's sequences (the call
  against the reference) is the baseline; D1's share must exceed it by >= 0.20.
- D3 (contrast): folds on A>G >= 3 x the largest control and >= 5 x the mean (G>A, C>T, T>C).
- D4: `check.py` counts 0 folded sequences without a kept sequence carrying the same other alleles.

Predictions: D1 holds (about 0.95); D2 holds (baseline about 0.45); D3 holds (about 8 x); D4 holds.

## Limits known before looking
One individual, a B-cell line, family loci only. A site is looked up only if it is a linked substitution of a kept
sequence in the plain run. Editing sites carried by one molecule kind only (no unedited partner in the cell) are not
detected by design: recall is not measured here.

## Outcome (2026-12-01, job 4527011, frozen md5 passed; judged as written)
HG002, all reads at the family loci (4.29 M reads, 114 M records), 1622 groups, 16540 sequences.
- D1 HOLDS: 457 detected editing sites could be looked up, 433 not in HG002's DNA = 0.947 (predicted about 0.95). 470 not looked up.
- D2 HOLDS: baseline (all linked A>G substitutions against the reference) 4403 of 7071 = 0.623; margin 0.324 >= 0.20.
  Prediction of the baseline (about 0.45) WRONG: it is 0.62, so the gain over the naive call is smaller than expected.
- D3 HOLDS: folds A>G 481 v G>A 18, C>T 35, T>C 8: 13.7 x the largest control, 23.7 x the mean (predicted about 8 x).
- D4 HOLDS: 159 sequences gone, 0 without a kept sequence carrying the same other alleles.
Flagged groups 180 -> 173. Not measured: recall; the 470 sites not looked up; tissues other than this cell line.

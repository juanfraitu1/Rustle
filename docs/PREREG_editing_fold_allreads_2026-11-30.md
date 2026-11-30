# Pre-registration: the RNA-editing fold on all reads of the family loci, fresh sample and replicate (register 2016, 2026-11-30)

Row 2015 left the tightened fold unjudged for editing itself: the tied-read path of a small sample has a few hundred
sequences. The all-reads path (`locus_sequences.py`, every read of every family locus) has thousands.

Rule, frozen: `locus_sequences.py --editing 2` = `recurrence_test.fold_edited` as tightened in row 2015 (>= 2 A>G
differences on the transcript strand, nothing else where both are covered, and no other allele outside what both
cover). Controls: `--editing-change GA|CT|TC`.

Samples: WTC11 (human iPSC on CHM13) replicate 1 (assembled in row 2015; only its tied reads were read) and replicate 3
(`WTC11_r3_mm.bam`, never run). Per replicate: pipeline `assemble` + `families` at today's defaults, the family loci
and their reads as in row 2004 (`missing_real.py regions`), then the detector plain, with the fold, and with the three
controls. A fold = a distinct (locus, isoform, reads with G, reads of the other form).

## Bars
- H1 (replicate 1) and H2 (replicate 3): folds on A>G >= 3 x the largest control AND >= 5 x the mean of the three.
  Underpowered under 10 folds on A>G.
- H3 (both): `check.py` on the dumps counts 0 folded sequences without a kept sequence carrying the same other alleles.
- H4 (replication): of replicate 1's editing sites (chromosome, position), at least half are editing sites in
  replicate 3 too. An allele would replicate as well, so H4 says the calls are not noise; H1 / H2 say they are not
  alleles.
Not a bar (seen samples, same job): the tightened rule on KB3781 and OR6737, folds against controls, and KB3781's
folded sites against its haplotypes.

Predictions: H1 and H2 hold (about 6 x the largest control), one chance in five that one is underpowered; H3 holds;
H4 holds (about 0.6).

## Limits known before looking
No DNA of WTC11 is used: the controls stand in for it. One cell line, one tissue. k = 2. Opt-in; a default is the
user's decision.

## Outcome (job 4526955, 34 min; frozen.md5 verified)

| bar | result | verdict | predicted |
|---|---|---|---|
| H1 replicate 1: folds on A>G >= 3 x the largest control and >= 5 x the mean | 11 v 1 / 0 / 3: 3.7 x and 8.3 x | HOLDS (narrowly on the largest control) | hold at about 6 x: right, lower than predicted |
| H2 replicate 3: the same | 18 v 0 / 2 / 2: 9 x and 13.5 x | HOLDS | right |
| H3 folded sequences without a kept one carrying the same other alleles | 0 of 4 and 0 of 9 | HOLDS | right |
| H4 replicate 1's editing sites found again in replicate 3 | 8 of 14 = 0.57 | HOLDS | about 0.6: right |

Not bars (seen samples, tightened rule): KB3781 82 folds v 5 / 3 / 7, folded sites 68 not in its haplotypes and 2 in
(35 not looked up), 0 of 42 violations, flagged groups 75 -> 70; OR6737 67 folds v 15 / 7 / 2 (4.5 x the largest, 8.4 x
the mean), 0 of 30 violations, flagged groups 82 -> 79.

Reading. On a sample and a replicate never used, the fold joins sequences that differ only by A>G several times more
often than the same rule finds for the other transitions, joins nothing with another kind of difference, and finds
more than half of its sites again in the second replicate. The size of the effect in WTC11 is small: 14 and 27 editing
sites, 3 and 8 sequences fewer of about 1,800 to 1,950, one flagged group fewer in replicate 3. It is larger where
editing is (KB3781 fibroblast: 42 sequences, 5 flagged groups).
Standing: opt-in everywhere (`RUSTLE_O2_EDITING=2`, `recurrence_test.py --editing 2`, `locus_sequences.py --editing 2`);
a default is the user's decision. One A>G site alone is still not corrected.

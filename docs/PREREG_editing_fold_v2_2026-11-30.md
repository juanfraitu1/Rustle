# Pre-registration: the RNA-editing fold, tightened, on a fresh sample (register 2015, 2026-11-30)

Follows row 2014, where F1-F3 held and F4 failed: the fold joined a sequence to one that carries another kind of
difference (an indel, another substitution) at a site the first does not reach.

## Change (made before this text; `recurrence_test.fold_edited`)
A sequence joins another only if, besides differing at >= 2 A>G sites and nothing else where both are covered, NEITHER
carries a non-A>G allele outside the sites both cover. Everything else as row 2014 (k = 2, transcript strand, the host
has at least as many reads). `--editing 2` now means this rule.

## Development (the two samples of row 2014, already seen; `r2015_editing_fold_v2/dev.sbatch`)
| | HG002 | A119b |
|---|---|---|
| folds on A>G (row 2014's rule) | 59 (68) | 21 (36) |
| controls G>A / C>T / T>C | 3 / 2 / 0 | 0 / 5 / 1 |
| folded sequences with no kept sequence carrying the same other alleles (`check.py`) | 0 of 37 (8 of 45) | 0 of 14 (9 of 25) |
| folded sites against the haplotypes | 48 not in the DNA, 0 in, 80 not looked up | no haplotypes |
The tightening costs a seventh of the folds on HG002 and two fifths on A119b, whose ratio to the largest control drops
to 4.2 (it was 7.2). The bar below is therefore set on both the largest and the mean control, before the fresh sample
is read.

## Judged
Fresh sample: WTC11 replicate 1 (human iPSC, `reads/HSA/WTC11_r1_mm.bam` on CHM13): never run through the multi-copy
stages, never read for editing. Pipeline at today's defaults (`assemble`, `families`, `o2` with `RUSTLE_O2_SEQUENCES=1
RUSTLE_O2_EDITING=2`), controls from the cache with `recurrence_test.py --editing 2 --editing-change GA|CT|TC`.
Second sample: OR6737's tied reads (`r1920_mono_from_primaries/real_or`, cache): another species; its all-reads dump
was read post hoc in row 2011 with the earlier rule, so it is not fresh.
- G1 (WTC11): folds on A>G >= 3 x the largest control AND >= 5 x the mean of the three. Underpowered under 10 folds.
- G2 (WTC11): `check.py` counts 0 folded sequences without a kept sequence carrying the same other alleles.
- G3 (WTC11, the switch): the driver's `g.o2.sequences.editing.tsv` equals the table of the direct call.
- G4 (OR6737): G1's two ratios and G2's zero.

Predictions: G1 holds (about 4 x the largest control) unless underpowered, which I rate at one in three; G2 holds; G3
holds; G4 holds narrowly and is the one I am least sure of.

## Limits known before looking
No DNA truth on WTC11 or OR6737: the controls stand in for it (HG002's haplotypes are the only direct check, in
development above). Tied reads only. k = 2. Opt-in; a default is the user's decision.

## Outcome (jobs 4526899 assembly 11 min, 4526901 judged 18 min; frozen.md5 verified)

| bar | result | verdict | predicted |
|---|---|---|---|
| G1 WTC11: folds on A>G against the controls | 4 folds (controls 2 / 0 / 2) | UNDERPOWERED (under 10 folds) | hold, underpowered one time in three |
| G2 WTC11: folded sequences without a kept one carrying the same other alleles | 0 of 2 | HOLDS | right |
| G3 the driver's editing table equals the direct call's | equal (4 rows) | HOLDS | right |
| G4 OR6737 tied reads | 0 folds on A>G (controls 1 / 0 / 0), 0 violations | UNDERPOWERED | hold narrowly: WRONG |

Reading. The switch works end to end and the tightened rule joins nothing it should not, but the tied-read path of
these two samples has too little material to judge editing: 275 kept sequences on WTC11 and 392 on OR6737, against
1,911 on HG002 and 7,005 on A119b. Editing is judged next on the all-reads path (`locus_sequences.py`), row 2016.

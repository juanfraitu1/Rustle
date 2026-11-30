# Pre-registration: the RNA-editing fold of the sequence test, judged (register 2014, 2026-11-30)

Follows row 2011 (`PREREG_rna_editing_2026-11-30.md`), where the fold was built after the pre-registration and only
described. Here it is judged, on the pipeline's own path: `recurrence_test.py --editing 2` (the `o2` stage's sequence
test on the tied reads of each group of copies).

Rule, frozen (`recurrence_test.fold_edited`, k = 2): in a locus and isoform, a sequence that differs from another one
with at least as many reads only at A>G sites on the transcript strand, at least 2 of them, joins it; the sites are
written to `OUT.editing.tsv`. Control = the same rule on G>A, C>T, T>C (`--editing-change`): pairs that alleles alone
make.

## Samples
- A119b (human testis on CHM13): never used for editing, no sequence test run on it before. Contrast only (no
  haplotypes of its own).
- HG002 (on CHM13, own maternal / paternal assemblies): its tied-read sequences were read in row 2011 for the class
  measured against the reference (E1, E3); the fold was never run on it. Truth = `r2011_rna_editing/hg.sites.tsv`
  (a folded site that is a linked substitution of a kept sequence of >= 3 reads can be looked up).

## Bars
- F1 (truth, HG002): folded sites that can be looked up, not in the DNA >= 0.90. Underpowered under 30 such sites.
- F2 (contrast, A119b, fresh): folds on A>G >= 5 x the largest control. Underpowered under 10 folds on A>G.
- F3 (contrast, HG002): the same, >= 5 x.
- F4 (no harm, HG002): sequences kept without the fold that are confirmed by a haplotype in row 1931's own count are not
  judged here; instead the plain check: the fold removes no sequence whose linked substitutions include a change other
  than A>G that the host lacks (by construction; counted from the two outputs, must be 0).
A fold = a distinct (locus, isoform, reads with G, reads of the other form) of the editing table.

Predictions: F1 holds (about 0.93); F2 holds, weakly (about 6 x; testis, and it may be underpowered); F3 holds (above
10 x); F4 holds.

## Limits known before looking
Tied reads only (multi-copy loci), two human samples on one reference, k = 2 only. Two heterozygous A>G variants on
one haplotype are folded; the controls estimate how often. A119b's verdict has no DNA behind it.

## Outcome (job 4526701, 105 min, 98 of them A119b's first collection; frozen.md5 verified in the job)

| bar | result | verdict | predicted |
|---|---|---|---|
| F1 HG002: folded sites not in its haplotypes >= 0.90 | 63 of 64 looked up = 0.984 (93 of 157 not looked up) | HOLDS | about 0.93: right |
| F2 A119b (fresh): folds on A>G >= 5 x the largest control | 36 v 5 (C>T; T>C 4, G>A 1) = 7.2 x | HOLDS | about 6 x: right; not underpowered |
| F3 HG002: the same | 68 v 3 (G>A; C>T 2, T>C 0) = 22.7 x | HOLDS | right |
| F4 no folded sequence shows another kind of difference from every kept sequence | HG002 5 of 45, A119b 9 of 25 | FAILS as written | hold: WRONG |

Effect: HG002 1,911 -> 1,865 kept sequences (157 editing sites at 24 loci), A119b 7,005 -> 6,979 (89 sites at 19 loci).

F4. The bar was ill-posed and the engine does what it was written to do, but the finding is real: the fold, like
IsoCon's own folding in `decide`, compares two sequences only at the sites BOTH cover. A shorter sequence is folded
into a longer one that carries an insertion or another substitution beyond the shorter one's reach. Traced case:
A119b DN_chr13_13476040_2.5, a 2-read sequence joined to one carrying 13476924IA that its reads do not reach. The
other 13 were not traced one by one (chains of folds give the same picture). So about one folded sequence in five is
joined on partial evidence; its reads are not lost, they are counted with the host. Tightening (fold only when the two
cover the same sites) is untested and would be a new rule.

What may be said: the fold marks editing (0.98 of the folded sites that can be checked are absent from the
individual's own DNA; on a sample never used, 7 times the folds that alleles alone make). Not: that every folded
sequence is the same molecule kind as its host over its whole length.
Wired, opt-in: `RUSTLE_O2_EDITING=2` with `RUSTLE_O2_SEQUENCES=1` in `tools/rustle_pipeline.sh` (the `o2` stage; output
`PREFIX.o2.sequences.editing.tsv`); the driver line was checked for syntax only, the option itself ran in this job.

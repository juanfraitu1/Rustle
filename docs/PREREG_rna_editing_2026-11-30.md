# Pre-registration: RNA editing in the sequences of a locus, detection and correction (register 2011, 2026-11-30)

User /goal: improve the RNA editing detection and correction.

## What exists
`copy_assign` (the legacy assignment) down-weights A/G columns that vary inside a copy; it is off in the default pooled
mode. The current sequence step (`recurrence_test.py`, IsoCon's test; `locus_sequences.py`) knows nothing of editing:
an edited molecule that recurs is a sequence of its own and is counted like an allele or a copy. Row 2010 met one such
cluster called as a missing copy.

## Development (KB3781 on its own reference, `r2004_o3_real_removal/A.kb/full.dump.tsv`, looked at)
`bench/o2_families/editing_truth.py`: every linked substitution of every sequence, the change on the transcript strand,
and whether the read base is in either haplotype assembly. 6,508 distinct sites outside the mitochondrion.
- "Not in the DNA" alone is not editing: 33% to 49% of every kind of change is absent from the haplotypes (sequences
  with many differences of all kinds, a few loci). A>G is the highest (0.54) with an excess of about 330 sites.
- The sequence, not the site, is the unit. Sequences whose linked substitutions are ALL A>G with >= 2 sites: 109 of
  1,520 sequences, 490 sites, 476 not in the DNA (0.97). The same class for the other transitions: T>C 9 sequences,
  G>A 7, C>T 2, and their sites ARE in the DNA (34 of 38). One A>G site alone: 87 sequences, 56 not in the DNA (0.64).
- Weaker marks: level under 0.3 (179 of 197 not in the DNA), soft-masked reference (372 of 488), another A>G within
  50 bases (457 of 617), no G upstream (656 of 906 v 94 of 250).

## Rule, frozen
DETECTION. A sequence is an EDITED FORM when its linked substitutions are all A>G on the transcript strand and there are
at least 2 (`editing_truth.py summary`: the class `A>G`).
CORRECTION (built after this text, opt-in `--editing 2`): in a cell (locus, isoform) a sequence that differs from
another one only by carrying A>G substitutions the other lacks, at least 2 of them, is folded into it; its sites are
written as editing sites with their level. A single A>G site is reported, not folded.

## Judged
- E1 (truth, HG002 on CHM13, its own maternal / paternal assemblies; the tied-read sequences of row 1931, never read
  for this): sites of the class not in the DNA >= 0.90. Underpowered if the class has fewer than 30 sites.
- E2 (contrast, no DNA needed; OR6737, another gorilla, `A.or/full.dump.tsv`): sequences of the class >= 5 x the
  largest control class (all T>C, all G>A, all C>T, >= 2 sites). The control classes estimate the alleles folded by
  mistake.
- E3 (HG002, same contrast): >= 5 x.

Predictions: E1 holds if powered (about 0.93) but I expect it underpowered (tied reads are few); E2 holds with a
smaller ratio than KB3781's 12 (about 6: a non-reference individual has more allele-only sequences in every class);
E3 holds.

## Limits known before looking
Editing is told from an allele by the kind of change only: two heterozygous A>G variants on one haplotype are folded
(the control classes say how often). Level and repeats are not used. Family loci only (the dumps of row 2004). One
edited site alone stays a sequence. Reads are assumed transcript-strand (PacBio Kinnex, -uf).

## Outcome (jobs r2011j 4526660, r2011f 4526662, r2011c 4526673; frozen.md5 verified in the judging job)

| bar | result | verdict | predicted |
|---|---|---|---|
| E1 HG002: sites of the class not in the DNA >= 0.90 | 145 of 153 = 0.948 (27 sequences) | HOLDS | value right (0.93); "underpowered" WRONG |
| E2 OR6737: class >= 5 x the largest control class | 37 v 31 (C>T; T>C 24, G>A 19) = 1.2 x | FAILS | hold at about 6 x: WRONG |
| E3 HG002: the same contrast | 27 v 2 = 13.5 x | HOLDS | right |

Reading. The detection rule as written compares a sequence with the REFERENCE. On the reference individual, and on
HG002's tied-read sequences, it marks editing (0.97 and 0.95 of the sites absent from the DNA). On another individual
read at all its family loci it does not: the animal's own variants fill every class (homozygous differences from the
reference are in every sequence of a locus), and OR6737 (testis) shows about 12 more A>G-only sequences than the
controls predict. Do not use the class against the reference as an editing call on a sample that is not the reference.

## The correction, built after the pre-registration (`recurrence_test.fold_edited`, `locus_sequences.py --editing 2`)
It compares the sequences of one locus and isoform WITH EACH OTHER, so a difference every sequence shares cannot fold
anything. Post hoc, not a bar:
| | KB3781 | OR6737 |
|---|---|---|
| folds on A>G | 91 (169 sites, 22 loci) | 78 (161 sites, 28 loci) |
| the same rule on G>A / C>T / T>C (alleles alone) | 8 / 3 / 7 | 15 / 7 / 2 |
| counted sequences (dump) | 3,661 -> 3,615 | 3,551 -> 3,521 |
| flagged groups, count of sequences | 75 -> 70 of 592 | 82 -> 78 of 1,037 |
| flagged groups, conflicts | 69 -> 63 | 69 -> 65 |
KB3781's folded sites against its haplotypes: 85 not in the DNA, 2 in the DNA, 40 not looked up (not linked
substitutions of a dumped sequence). In the other individual the fold on A>G is 5.2 x the largest control (78 v 15),
which puts the folds that are really alleles at roughly one in ten to one in five. Not judged on a fresh sample.
Not wired: the pipeline driver (another session is editing it; a default or an environment switch is the user's call)
and `recurrence_test.py`'s own command line (the `o2` stage's sequence count). `--editing-change GA|CT|TC` is the
control only.

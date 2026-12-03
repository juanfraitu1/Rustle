# PREREG row 2083: placed sequences on a reference that is not the individual's own, with copies removed

2026-12-03. Workspace `r2083_foreign_removal`. Written before any run of this row.

## Why (step 2 of the five agreed with the user; it also carries steps 3 and 4)

Rows 2018 / 2020 judged the placed sequences on individuals mapped to their OWN assembly, where everything the reference
lacks is the removed copy or the second allele. The realistic case is a reference of another individual. Row 2019 tried it
without removal (HG002 on CHM13, haplotype truth) and was not readable. Checked before this registration, truth classes
only (the labels were not joined): with today's whole-file calls the same truth names 3 `separate place` and 13 `allele`
among 99 clusters (43 `in neither haplotype`, 40 `no plain reads`): two human genomes differ by too few expressed copies
for a blind test, and that truth leaves five in six clusters unjudged.

So: HG002 on CHM13 with one expressed copy (>= 30 reads) per family of the CHM13 run (row 1931) set to N. Positives =
removed copies (truth = the read's primary on the full CHM13). Nulls = clusters at loci that took no read of a removed
copy: on a foreign reference these are the individual's ordinary differences (alleles, homozygous differences), the
background a real run has.

## Procedure

`hide_real.py --parts 2 --seed 2083`; recipe of row 2020's parts (regions clamped at 0, the universe checked), today's
parallel detector, `placed_sequences.py calls`, contig = `place_reassign.window` (linked sites + the reads' span), re-alignment,
`place_reassign.py score`. Label as the tool's: `alone` (< 20 other reads at the locus), `apart` (pull < 0.01), else `pulls_locus`.
Part 0 = development, part 1 = judged.

## Claims (part 1)

- **F1 (assignable on a foreign reference)**: >= 70% of the reads of the removed copies with a cluster of their own are on
  a contig of their copy. Prediction: holds.
- **F2**: >= 80% of the removed-copy clusters hold at least half of their reads. Prediction: holds.
- **F3 (copy against the individual's ordinary differences; step 3)**: the share of the locus's other reads a contig takes
  separates removed-copy clusters from null clusters, AUC >= 0.80. Prediction: FAILS (a homozygous difference leaves no
  other read to pull, as a copy does).
- **F4**: of the clusters called `apart`, >= 50% hold a removed copy. Prediction: FAILS.
- **F5 (recall of the calling rule; step 4)**: >= 40% of the removed copies have a cluster of their own. Prediction: holds
  narrowly (row 2020: 37 of 98).

## Limits

One individual and one reference; the positives are copies we removed (expressed, >= 30 reads), the nulls are everything
else the two genomes differ by, real missing copies among them counted as nulls (3 `separate place` clusters known); the
share of positives is set by the design, so F4 is an upper bound for a real sample; part 1's nulls overlap part 0's (the
same genome), only the removed copies differ.

## Current state

Run. Outputs `r2083_foreign_removal/c{0,1}/{calls.tsv,W.fa,W.tsv,W.new.bam,W.score.txt}`.

## Outcome (judged: part 1; development part 0 in brackets)

| claim | result | verdict |
|---|---|---|
| F1 reads of the removed copies on a contig of their copy | 230,057 of 248,645 = 0.925 (0.740) | HOLDS |
| F2 removed-copy clusters holding half their reads | 33 of 44 = 0.75 (30 of 38) | FAILS, my prediction wrong |
| F3 pull separates removed copy from null | AUC 0.948 (0.906) | HOLDS, my prediction wrong |
| F4 `apart` clusters that hold a removed copy | 33 of 78 = 0.42 (23 of 72 = 0.32) | FAILS |
| F5 removed copies with a cluster of their own | 31 of 80 = 0.39 (30 of 80) | FAILS by one copy, my prediction wrong |

F1's pooled share is carried by one deep copy: 20 of 31 copies have >= 70% of their reads on a contig (part 0: 19 of 30).
Labels, part 1: removed-copy clusters 33 `apart`, 8 `alone`, 3 `pulls_locus`; null clusters 35 `apart`, 11 `alone`, 260
`pulls_locus`; other clusters of groups with a removed copy 10 `apart`, 19 `pulls_locus`. Other reads of the absorbing locus
on the contig: 0.3%.

Reading: on a reference that is not the individual's own, the reads of a missing copy still go to its placed sequence, and
most of the individual's ordinary differences are told apart by taking the locus's own reads (`pulls_locus`). What stays
open: 1 in 9 background clusters is `apart` too, so with as many removed copies as this design has, fewer than half of the
`apart` calls are copies, and a real sample has far fewer; the calling rule reaches 4 in 10 removed copies; a fifth to a
third of the removed copies sit at a locus with no reads of its own (`alone`, not judged).

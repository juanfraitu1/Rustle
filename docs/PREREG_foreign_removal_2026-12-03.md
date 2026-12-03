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

Registered, not run.

# PREREG: is the read length the limit for placing HG002's near ties? (register 2049, 2026-12-01; test C of `CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`)

## Current state
Registered before any result. RUN 2026-12-01 (job 4532091): C1 HOLDS on the bar (>= 4 kb bin = 48 reads; the populated bins fall with length), C2 HOLDS (0.593 within 5 kb, 0.948 within 10 kb). `r2049_read_length_reach/c1.txt`, `c2.txt`.

## Question (user, 2026-12-01)
Row 2044: for 91% of HG002's undecidable near ties the tied copies are identical over the whole read. Would longer reads reach
a difference? (The advisor's Strainy argument rests on long genomic reads.)

## Method
- C1 observed: row 1829's judged near ties (`classes.classes.tsv`, classes 2-6; 2 = undecidable, 3-6 decidable) by the read's
  length (primary record, `as_tabs/sel.bam`), bins < 1.5 kb, 1.5-2.5, 2.5-4, >= 4 kb; decidable share per bin.
- C2 reach: the 8,417 undecidable reads remapped to HG002 v1.1 mat / pat exactly as row 2044 (splice:hq, -N 20 -p 0.5; tied =
  lowest NM with >= 0.98 of its aligned bases; places by `neutral_truth.same_place`, repair on). For every pair of tied places
  in ONE haplotype (pairs across haplotypes may be alleles of one copy), the genomic bases beyond the read's ends, read
  orientation, until the two copies first differ (either side, the nearer); a read needs the largest of its pairs.
  Genomic = what a DNA read (or an unspliced pre-mRNA read) would reach; a spliced cDNA read reaches less.
  Cap 50 kb (contig end = no difference seen).

## Claims
- C1 longer reads are more often decidable: share in the >= 4 kb bin >= 1.5 x the < 1.5 kb bin.
- C2 a modestly longer DNA read would separate them: >= 0.50 of the reads with two tied places in one haplotype are separated
  within 5 kb beyond the read.

## Predictions
C1 FAILS (decidability follows the family, not the length; Kinnex reads are mostly full transcripts already). C2 HOLDS
(segmental duplicates differ in introns and flanks within a few kb). If both hold as predicted: the limit is that cDNA does
not carry the intron / flank differences, i.e. longer TRANSCRIPT reads would not help; DNA-level linking would.

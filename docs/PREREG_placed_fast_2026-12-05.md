# PREREG row 2159: stage `placed` without the whole-genome realignment

Written 2026-12-05 before the truth run. User decision of the day (AskUserQuestion): "Check on truth, then default".

## Current state
PREREG, not run.

## Why
Stage `placed` realigns the reads of the called loci to genome + placed sequences. On gorilla OR6737 that is 145 of
261 s and 87 GB (minimap2 builds a whole-genome index to map 7,067 reads); on row 2083's part c1 it was 4,204 s.
The run's own BAM already holds the genome scores (`ms`) of those reads, made by the same alignment command.

## The change
Align the reads to the placed sequences ONLY; take each read's genome scores from the run's BAM
(`place_reassign.read_places` reads both). A read's primary is the placed sequence only when its score there is above
every genome score of the read. `PREFIX.placed.bam` then holds the alignments to the placed sequences alone.

## Seen before writing this (development, no claim)
OR6737 (job 4550595): 36 s for the step v 156 s; of 9,431 (read, sequence) pairs 9,430 on the same side (on / not on
the sequence), 201 leads differ by a few points, 888 pairs have an alignment in one version only (none changes side).

## Data and procedure (unseen for this change)
Row 2083's removal parts c0 and c1 (HG002 on CHM13, 80 copies set to N each): the same reads (`W.names`, `W.bed`),
the same contigs (`W.fa`, `W.tsv`), the scorer of row 2083 (`place_reassign.py score`), only the realignment replaced.
Baseline (row 2083): removed copies' reads on a contig of the copy c0 0.740, c1 0.925.

## Claims
- F1 (the user's bar). The share of removed copies' reads on a contig of the copy stays within 0.01 of the baseline
  on both parts.
- F2. At least 95% of the clusters keep their call (alone / apart / pulls_locus) on both parts.
- F3. The step is at least 5 times faster on both parts (wall time against 2083's alignment time in `W.mm.log`).

My prediction: all three hold.

## What follows
All three hold: the fast path becomes the default of stage `placed`; `RUSTLE_PLACED_GENOME=1` gives the whole-genome
realignment of rows 2018-2083. F1 or F2 fails: not adopted, the driver stays as it is.

## Limits known beforehand
One individual, one aligner preset; scores of the two alignments come from different indexes (seeding cut-offs differ);
the placed BAM no longer shows a read's genome alignments.

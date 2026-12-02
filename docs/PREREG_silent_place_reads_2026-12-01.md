# PREREG: do reads originate at the family places called silent, and would a tie rule give them back? (register 2041, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (login node, seconds): Z1 fails (1 read originates at the 8 silent places); at the expressed places 642 of 1,181 origin reads have their primary elsewhere, 22% of them exact ties. `r2041_silent_place_reads/hg.txt`. `bench/o2_truth/silent_place_reads.py`, workspace `r2041_silent_place_reads`.

## Question (user, 2026-12-01; the advisor: assigning reads to copies is the most important)
A member without an assembled locus gets no read. If its place is seeded from the family (row 2038), could contested
alignments be given to it, because they truly belong there?

## Method
HG002 has a per-read origin truth (`r1785_truth_repair/hg/reads.tsv`: 42,770 reads judged against its own haplotypes; every
candidate place with its alignment score, candidate 0 = the primary, and the candidates the read can originate from).
For every NPIP and TBC1D3 place of row 2038 in HG002 (silent and expressed): truth reads with a candidate there, with their
primary there, with their origin there, and with their origin there while the primary is elsewhere; for the last group the
score gap between the primary and the origin (0 = exact tie, 1-9, >= 10).
A minimap2 secondary cannot outscore its primary, so "maps better here" can only mean a tie, or a read whose true copy
differs from the reference.

## Claims
- Z1 reads are hidden at silent places: at least one silent place has >= 5 judged reads with their origin there and their
  primary elsewhere.
- Z2 a tie rule would give them back: of all such reads over the silent places, >= 0.80 are exact score ties with the primary.

## Predictions
Z1 holds (the silent NPIPA5 has near-identical NPIPA sisters that take its reads). Z2 holds (those reads are exact ties).
If Z1 fails, the silent places of HG002 are truly not expressed among the truth reads.

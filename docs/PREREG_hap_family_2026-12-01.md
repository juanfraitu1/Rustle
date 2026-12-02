# PREREG, STEP 0: a family's copies in the reference and in haplotype assemblies as paths; do reads pick a non-reference path? (register 2031, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528275): P1 fails on the ratio (0.425 against 0.359 and 0.393), P2 holds (5 diverged copies specific to HG002). `r2031_hap_family/{copies,score}.txt`, `g/copies.tsv`, `g/SAMPLE.reads.tsv`. `bench/o3_graph/hap_family.py`, workspace `r2031_hap_family`.

## Question (user, 2026-12-01)
Can the family graph be enriched with haplotypes so that it serves O3 (copies the reference lacks)? Step 0 on the one
individual with truth: HG002, whose own maternal and paternal assemblies (hg002v1.1) are added. An UPPER BOUND: the
individual's own haplotypes are in the graph.

## Method
- Seeds: one spliced annotated transcript per NPIP / TBC1D3 gene (CHM13). Each seed is aligned spliced to CHM13, to the
  maternal and to the paternal assembly (minimap2 `-x splice:hq -N 200 -p 0.7`); a COPY = one place (>= 0.7 of a seed,
  overlapping places merged); its path = its exon blocks joined.
- A haplotype copy against its nearest CHM13 copy: IDENTICAL, ALLELE-LIKE (< 0.005 different), DIVERGED (>= 0.005, or no
  CHM13 copy covers 0.9 of it).
- Reads: primaries at the CHM13 copies' places, of HG002 (`HG002_kinnex.t2t.bam`) and, as controls from other individuals,
  WTC11 r1 and A119b. Reads are aligned to all copy paths (minimap2 `map-hifi --eqx -N 300 -p 0.5`): the same information
  as the haplotype paths of the graph, without a graph aligner (rows 1943-1945).
- A read PREFERS a haplotype copy when, over its longest aligned stretch, a non-identical haplotype copy has at least 2 fewer
  differences than every CHM13 copy.

## Claims
- P1 the paths carry the individual: the share of family reads preferring an HG002 haplotype copy is >= 0.05 for HG002 and
  at least 3 times the share for each control individual.
- P2 non-reference copies are found: at least 3 DIVERGED haplotype copies have >= 5 preferring HG002 reads, each with a
  control rate (per read of the family) at most a third of HG002's.

## Predictions
P1: HG002 0.10-0.30; the ratio to the controls about 2-4, so the 3 x half is uncertain (the controls share common alleles
with HG002). P2 fails by count (one or two such copies): few diverged copies are expressed in a cell line.

## Not claimed
Copy number; a copy in no assembly; that a diverged copy is an extra copy and not a diverged allele (reported with its
nearest CHM13 copy for a look by hand).

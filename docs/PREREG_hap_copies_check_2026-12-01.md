# PREREG: what the HG002-specific haplotype copies of row 2031 are (register 2032, 2026-12-01; goal step 1)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528284): D1 = class redefined (12 of 18 diverged copies are a large indel in the path, not sequence); D2 = two candidate extra copies, both TBC1D3; row 2031's P2 recounted to 1 copy. Tables `r2032_hap_copies_check/g/check.tsv`, `recount.txt`. `bench/o3_graph/hap_family.py flanks / check`, workspace `r2032_hap_copies_check` (reads
`r2031_hap_family/g/`). Step 1 of `docs/GOAL_o3_haplotype_paths_2026-12-01.md`.

## Question
Row 2031 found five DIVERGED haplotype copies specific to HG002 and one allele-like maternal TBC1D3 copy with 490 of 501
reads. Is each one's difference from CHM13 sequence, or only the exon structure of the path I built? Is it an extra copy or
the allele of a CHM13 copy?

## Method (all haplotype copies, the six are read out)
- Sequence against structure: the copy's path aligned to its best CHM13 copy path; substitutions and indels under 10 bases
  count as SMALL differences, indels of 10 bases or more as structure. `sequence` = small differences >= 0.005 of the
  aligned bases; `structure only` = below that with >= 10 large-indel bases or under 0.9 of the copy covered; else
  `allele-like` / `identical`.
- Place: the copy with 100 kb each side aligned to CHM13 (minimap2 `-x asm5`); the CHM13 position under the copy's middle;
  `at a reference copy` (a CHM13 copy of the family within 2 kb), `shares its reference copy with another copy of the
  haplotype` (the candidate extra copy), `no reference copy at its place`, `unplaced`. MAPQ and identity are reported: in
  segmental duplications a place with MAPQ under 20 is not trusted.

## Decision rules
- D1: the DIVERGED class is KEPT when at least two thirds of the diverged copies are `sequence`; otherwise it is redefined
  as small differences >= 0.005 and row 2031's P2 is recounted with the new class.
- D2: a copy is called a candidate EXTRA copy only with place verdict `shares...` or `no reference copy at its place` at
  MAPQ >= 20.

## Predictions
D1: kept (most of the 18 are sequence; the paternal TBC1D3 copy is structure only). Of the six read-out copies at most one
is a candidate extra copy; the two NPIP pairs at chr16:12 Mb and chr16:21.5-21.7 Mb are alleles at a reference copy.

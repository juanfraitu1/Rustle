# PREREG: haplotype paths from a panel that does not contain the individual (register 2033, 2026-12-01; goal step 2)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528295): R2, R3 hold; R1 fails narrowly (0.773); R4 fails (36 panel copies fit HG002 reads better than its own assemblies); neither TBC1D3 candidate found. `r2033_hap_panel/score.txt`. `bench/o3_graph/hap_family.py score-panel`, workspace `r2033_hap_panel`. Step 2 of
`docs/GOAL_o3_haplotype_paths_2026-12-01.md`.

## Question
Rows 2031 / 2032 used HG002's own haplotypes (an upper bound). With a panel of OTHER people's haplotypes, are HG002's
non-reference copies still found, and how many copies are called that HG002's own assemblies do not have?

## Method
- Paths: NPIP / TBC1D3 copies of CHM13 and of eight HPRC year-1 haplotypes (HG00438, HG02257, HG03516, HG01891, maternal and
  paternal; chosen before any result, HG002 and its parents are not among them), found as in row 2031. HG002's own maternal
  and paternal copies are in the alignment target only as truth.
- Reads of row 2031 (HG002; WTC11 r1 and A119b as other individuals), aligned to all paths.
- Per HG002 read: CALL = a non-identical panel copy has at least 2 fewer differences than every CHM13 copy. OWN-TRUE = the
  same for one of HG002's own non-identical copies (row 2031's verdict). BEYOND-OWN = the panel copy also has at least 2
  fewer differences than every own copy (a sequence the individual's assemblies do not have).
- Known copies: the ten HG002-specific copies of row 2032 (8 alleles at a reference copy, 2 TBC1D3 candidate extra copies).
  A known copy is FOUND when at least half of the reads preferring it are calls.

## Claims
- R1 read precision: >= 0.80 of calls are own-true.
- R2 read recall: >= 0.50 of own-true reads are calls.
- R3 known copies: >= 5 of the 10 are found; the two TBC1D3 candidates are reported one by one.
- R4 false copies: at most 2 panel copies have >= 5 HG002 reads beyond the own assemblies.

## Predictions
R1 holds (about 0.85). R2 holds (about 0.6). R3 fails (3 or 4 of 10: the length alleles are personal); of the two TBC1D3
candidates the maternal one (490 reads) is found, the paternal one is not. R4 holds (0 or 1).

## Reported, not judged
The share of calls in the other two individuals; panel copies with >= 5 HG002 calls and a control rate at most a third.

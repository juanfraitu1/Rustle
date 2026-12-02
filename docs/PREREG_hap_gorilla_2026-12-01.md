# PREREG: haplotype paths in a second individual, gorilla KB3781 (register 2034, 2026-12-01; goal step 3)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528290): G1 holds (7 copies specific to KB3781), G2 fails narrowly (1.85 x), G3 = two candidate extra copies (LRPAP1, MAPKBP1), one doubtful call set aside. `r2034_hap_gorilla/{score,check}.txt`. `bench/o3_graph/hap_family.py` (`seeds-ggo`, `copies`, `score`, `flanks`, `check`), workspace
`r2034_hap_gorilla`. Step 3 of `docs/GOAL_o3_haplotype_paths_2026-12-01.md`.

## Question
Do rows 2031 / 2032 repeat on an individual and families not used in rows 2021-2033? Gorilla KB3781 (fibroblast) with its
own maternal and paternal assemblies; families = the gorilla mainstays (LRPAP1, MAPKBP1, JMJD7-PLA2G4B, SPTBN5).
The reference (`GGO.fa`) is the T2T assembly of the SAME animal: a haplotype path differs from it only where the reference
carries the other haplotype or was collapsed, so fewer non-reference copies are expected than in HG002 on CHM13.

## Method
Row 2031's, unchanged: seeds (one per annotated gene of a family: its exon union), copies in the reference, maternal and
paternal assemblies, reads of KB3781 and of another gorilla (OR6737, testis) as the control, a read prefers a haplotype copy
at 2 fewer differences than every reference copy. Then row 2032's check of every haplotype copy (small differences against
large indels; place in the reference from 100 kb flanks).

## Claims
- G1: at least 3 haplotype copies are specific to KB3781: >= 5 preferring KB3781 reads and an OR6737 rate (per family read)
  at most a third.
- G2: the share of family reads preferring a haplotype copy is at least twice as high in KB3781 as in OR6737 (in HG002 the
  ratio to other people was 1.1).
- G3: every specific copy gets a verdict (sequence, length, allele-like; at a reference copy or a candidate extra copy at
  MAPQ >= 20). Reported; a candidate extra copy is not required.

## Predictions
G1 fails (0-2 copies: fibroblast depth on these families and a reference of the same animal). G2 holds (a reference of
the same animal makes the haplotype paths personal). No candidate extra copy.

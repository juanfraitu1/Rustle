# PREREG r2068 (report only): row 2066 frozen, on the chimp T2T individual against its own species reference (2026-12-02)

User: "yes, go ahead" (approving the draft: chimp PTR AG18354; reference = its own pri haplotype; CHM13 as reference dropped).
Rows 2064, 2065, 2067 belong to another session; this is 2068.

## Question
Does row 2066's HG002 pattern hold in a great ape when the method is frozen and only the inputs change? The pattern: extra
units in local arrays carry >= 0.10 of the family's expression (lower bound), distant extras are silent.

## Inputs (workspace `r2068_ape_extra_expression`)
- Reference = PTR pri (mPanTro3 v2.1, `genomes/PTR/PTR.fa`, the genome the BAM uses); second haplotype = alt (v2.0,
  `genomes/PTR/haps/alt.fa`). Extra = copies alt has and pri lacks: what a single-haplotype species reference misses in
  this individual. Contigs renamed to chromosome names (chrN_PRI / chrN_ALT; pri from the assembly report, alt from the FASTA
  headers; both use chimp numbering) so the chromosome penalty works. Pri holds X and Y, alt neither.
- Copies = row 2058's CHM13 copy spans (`r2058_assembly_copies/copies.fa`), aligned as in row 2058 (asm20) to pri and alt;
  loci and counts as row 2058. Panel = families with alt loci > pri loci; families with a pri locus on X / Y are listed
  but not read (`bench/o2_truth/ape_extra_prep.py panel`).
- Family reads = reads of `reads/PTR/PTR_AG18354_lcl_mm.bam` with any alignment (primary, secondary, supplementary)
  overlapping a pri locus of the family (HG002 used copy_phasing piles from CHM13 alignments; this is the nearest analogue
  on the pri genome). Re-aligned to pri and alt with row 2056's recipe (splice:hq, primary only), MAPQ >= 10.

## Method: frozen
`bench/o2_truth/extra_expression_fixed.py score-nohand`, all settings of row 2066 unchanged (identity-profile matching,
chromosome penalty 1.0, floor 0.85, 2 Mb arrays, lower bound, 100-read floor). Arguments: CHM = pri PAF, MAT = pri PAF,
PAT = alt PAF (pri against itself has no extras). The only code change: H0 is skipped (its hand values exist for HG002
only). Gate S0: the same command on HG002's inputs gives row 2066's output line for line, except the H0 line.

## Reading (fixed here)
Gate: >= 5 evaluable families, else "too few to read" (described only). Lower bound >= 0.10 in >= 1/3 of evaluable families
= a single-haplotype reference misplaces a real share of expression; fewer = extras mostly silent or minor. Described:
local arrays vs singleton extras and whether singleton extras are silent; families on X / Y.

## Prediction
Fewer extras than HG002 (two haplotypes of one individual differ less than HG002 from CHM13); positives, if any, in tandem
arrays; the 5-family gate may not be reached.

## Caveats
Only the 293 human-defined families (chimp-specific families not probed). pri is v2.1 and alt v2.0. Cell line (LCL), one
individual. Read selection differs from HG002's (see above).

## Current state (2026-12-02, job 4534073)
S0 HOLDS. Panel: 25 of 358 families have more loci on alt than pri (92 extras); 58 families with a pri locus on X / Y listed
(none would be extra: alt has no X / Y). Family reads: 12,594 in total. 23 of 25 family-haplotypes with extras have < 100
reads (the big arrays F5, F17, F48 have 0-5). Evaluable: 2 (F114 0.330, a singleton extra on chr12_ALT with 33 of 100 reads,
right at the floor; F90 0.000, array with a silent unit). READING: TOO FEW TO READ (described only). Prediction held.
Neither a replication nor a contradiction: the LCL library is too shallow for these families. Unexplained: F304, F74 hit
alt only (0 pri loci).

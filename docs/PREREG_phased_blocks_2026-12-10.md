# Phased variants, second form: every linked block, an editing flag, a third-group flag: pre-registration (row 2331)

2026-12-10. Follows row 2330 (`PREREG_phased_variants_2026-12-10.md`), same user goal. Written after the design part
below and before the test part was run.

## Current state

- RUN 2026-12-10 (job 4599359, 17 min on one node). **On HG002 chr1-15 every bar holds except the X control** (W1 0.982,
  W1a 0.983, W2 0.739, W3 2 of 32,058, W4, W5, T1 0.995). **On the orangutan W1 / W1a fail narrowly (0.974 / 0.973); on
  the chimpanzee they fail outright (0.657 / 0.640)**: that library holds reads of a Bornean orangutan. By the
  registered decision the strict tier is confident on HG002 only.
- Follow-up: FILTER `dense` (row 2332).

## Why (design part, HG002 chr16-22 only, the chromosomes already seen by rows 2212-2215)

Row 2330: the phase is right, but as a list of variants the stage's sites are 0.974 true and hold half of the parents'
heterozygous substitutions. Counted on chr16-22 (`r2330_phased_variants/diag`, `r2331_phased_blocks/design`):

| the parents' heterozygous substitutions in callable regions (10,872) | |
|---|---|
| in the VCF of row 2330 | 6,760 |
| missed: in a block of >= 2 linked sites that does not link to the gene's first block (the stage keeps one block per gene) | 2,132 |
| missed: changed base on fewer than 5 reads | 1,007 |
| missed: a site that links to nothing | 558 |
| missed: changed base outside 0.2-0.8 of the reads | 415 |

| sites of the design run by kind | heterozygous in the parents |
|---|---|
| blocks whose sites are all A>G on the transcript strand | 44 of 606 = 0.07 |
| the gene's first block otherwise | 6,165 of 6,293 = 0.980 |
| a further block, apart from the other blocks | 1,755 of 1,826 = 0.961 |
| a further block inside the span of another block | 363 of 483 = 0.752 |
| a site that links to nothing: A>G on the transcript strand / other | 172 of 2,340 = 0.07 / 961 of 1,149 = 0.84 |

## What is built (still opt-in through `HAP_FASTA`; the gene's haplotypes and the stage's default products unchanged)

1. **Blocks.** Sites that do not link to the gene's first block are grown into further blocks by the same linkage
   rule (deepest remaining site first). Every block of >= 2 sites is a phase set of the VCF. INFO `HAP` marks the block
   that is the gene's two haplotypes (the read table's numbers).
2. **FILTER `editing`**: every site of the block (or the single site) is A>G on the transcript strand.
3. **FILTER `third`**: a further block whose span overlaps the span of an earlier block of the gene (more than two
   groups of reads at one place).
4. `lone` as before: a site that links to nothing and is not `editing`.
5. The transcripts per haplotype (`.hap.gtf`, `.hap.fa`) are written only for genes whose own block is `PASS`.

No threshold of the stage changes. Not built: indels, homozygous differences, reads below the site rules.

## Test part

Truth as in row 2330 (gene windows on the two assemblies of the same individual).

- **HG002 chr1-15**: opened so far only as the table of row 2330.
- **Chimpanzee AG18354** (cell line) and **Bornean orangutan AG05252** (fibroblast): reads on their own primary
  assembly, truth = primary against alternate assembly; gene models and family loci of `r2054_ape_t2t_individuals`.
  Never run through the stage. Autosomes.
- Gorilla KB3781 and HG002 chr16-22: reported, seen.

| | measure | bar | predicted |
|---|---|---|---|
| W1 | `PASS` sites heterozygous in the truth | >= 0.98 | fails narrowly on HG002 (0.970-0.979) |
| W1a | `PASS` sites of the gene's own block (`HAP`) | >= 0.98 | holds narrowly |
| W2 | the truth's heterozygous substitutions in callable regions found as `PASS` | >= 0.70 | fails on HG002 chr1-15 (0.62-0.68), holds on the apes |
| W3 | `PASS` sites on the wrong side within their block | <= 0.01 | holds |
| W4 | `editing` sites heterozygous <= 0.20; `third` sites heterozygous at least 0.10 below `PASS` | both | hold |
| W5 | the stage's five default products on chr21, against the script of HEAD | byte-identical | holds |
| T1 | the two sequences of a transcript: each nearer to a different assembly than the other sequence is | >= 0.97 | holds |
| X | HG002 chrX outside the pseudoautosomal regions: `PASS` sites per callable Mb against chr1-15 | <= 0.05 x | fails (the X / Y gene pair of row 2330) |

## Decision

W1a, W3, W4, W5 and T1 hold on HG002 chr1-15, on the chimpanzee and on the orangutan: the strict tier (`PASS` with
`HAP`) is a list of haplotype-specific variants that can be called confident, with these numbers, and the transcripts
per haplotype stand on it. W1 and W2 decide what may be said about the wider tier. Nothing is retuned inside this row.
Default or opt-in stays the user's call. Wall limit 1 h 30 on one node; estimate 1 node-hour.

## Result (2026-12-10)

Run directory `r2331_phased_blocks` (`run.sbatch`, one folder per individual). W5: the five default products of chr21
are byte-identical to those of the script of HEAD.

| | HG002 chr1-15 | chimpanzee AG18354 | orangutan AG05252 | HG002 chr16-22 (seen) | KB3781 (seen) | bar | |
|---|---|---|---|---|---|---|---|
| W1 `PASS` heterozygous | 32,095 of 32,685 = 0.982 | 19,312 of 29,381 = 0.657 | 53,419 of 54,837 = 0.974 | 0.974 | 0.975 | 0.98 | holds on HG002 (predicted to fail: wrong); FAILS on both apes |
| W1a `PASS` + `HAP` | 21,212 of 21,573 = 0.983 | 16,118 of 25,190 = 0.640 | 42,481 of 43,649 = 0.973 | 0.980 | 0.977 | 0.98 | holds on HG002; FAILS on both apes |
| W2 truth found as `PASS` | 32,101 of 43,457 = 0.739 | 0.710 | 0.779 | 0.737 | 0.833 | 0.70 | HOLDS (predicted to fail on HG002: wrong) |
| found in the VCF, not `editing` | 0.860 | 0.849 | 0.864 | 0.850 | 0.883 | | |
| W3 wrong side within the block | 2 of 32,058 | 5 of 19,279 | 16 of 53,399 | 0 of 8,002 | 0 of 35,824 | 0.01 | HOLDS |
| W4 `editing` heterozygous | 0.132 | 0.107 | 0.183 | 0.073 | 0.160 | <= 0.20 | HOLDS |
| W4 `third` heterozygous | 0.836 | 0.398 | 0.834 | 0.717 | 0.624 | PASS - 0.10 | HOLDS |
| `lone` heterozygous | 0.858 | 0.894 | 0.910 | 0.836 | 0.923 | | |
| T1 sequences on different assemblies | 5,946 of 5,977 = 0.995 (all chromosomes) | 7,343 of 7,636 = 0.962 | 8,958 of 9,003 = 0.995 | | 0.997 | 0.97 | holds; FAILS on the chimpanzee |

X control (HG002): 73 `PASS` sites in 2.83 callable Mb = 25.8 per Mb against 451 on chr1-15 = 0.057 x (bar 0.05): fails
narrowly, as predicted.

### The chimpanzee library holds orangutan reads (post hoc)

7,922 of the chimpanzee's 9,072 own-block sites that are in neither assembly sit in 317 genes without a single
confirmed site, about 25 per gene, of every substitution type. Reads of 150 such genes were split by the base they
carry at those sites and aligned to six genomes (`r2331_phased_blocks/foreign`, job 4599424):

| reads | differences per 100 bp on chimpanzee | on Bornean orangutan | on human |
|---|---|---|---|
| with the reference base (3,804) | 0.29 | 2.78 | 1.21 |
| with the changed base (2,531) | 2.62 | **0.31** | 2.65 |

The reads with the changed base are orangutan reads. `PTR_AG18354_lcl` therefore contains reads of a Bornean
orangutan (same sequencing project as the orangutan libraries). In the orangutan library the reads with the changed
base fit no genome well (2.2-2.8 per 100 bp on both orangutans): second copies, not another species. HG002: the same
(4.3 on human).

Site density tells these blocks apart (post hoc, all four individuals): `PASS` blocks of 5 or more sites at 10 or more
sites per kb of covered sequence are heterozygous in 0.03 (chimpanzee), 0.38 (gorilla), 0.71 (orangutan), 0.67
(HG002) of their sites; the other `PASS` sites in 0.928, 0.992, 0.988, 0.985. Row 2332 tests this as a flag.

# Phased variants, third form: FILTER `dense`: pre-registration (row 2332)

2026-12-10. Follows rows 2330 and 2331 (`PREREG_phased_variants_2026-12-10.md`, `PREREG_phased_blocks_2026-12-10.md`),
same user goal. Written before the run.

## Current state

- RUN 2026-12-10 (job 4599456, 21 min on one node). **D1, D2, D4, D5, T1 HOLD on both fresh apes; D3 fails narrowly on
  the bonobo (0.683).** `PASS` sites are heterozygous in the truth in 0.992 (Sumatran orangutan) and 0.983 (bonobo),
  with 0 and 2 sites on the wrong side. By the registered decision: in a clean library `PASS` is a confident list of
  haplotype-specific variants. Opt-in (`HAP_FASTA`); a default is the user's call.

## Why

Row 2331: outside HG002 the `PASS` sites stay under 0.98, and one library (chimpanzee AG18354) holds reads of another
species. In all four individuals the false `PASS` sites concentrate in blocks with far more sites than two alleles of
one ape gene have: blocks of 5 or more sites at 10 or more per kb of covered sequence are 0.03-0.71 true, the other
`PASS` sites 0.985-0.992 (chimpanzee 0.928). Ten per kb is 1 %, several times the heterozygosity of any great ape.

## What is built

**FILTER `dense`**: a block of >= 5 linked sites with >= 10 sites per kb of callable sequence between its first and
last site (`DENSE` in `hap_phase.py`). It ranks after `editing` and before `third`. A gene whose own block is `dense`
gets no transcripts per haplotype. Nothing else changes; the stage's default products are untouched. Stated limit:
a truly hypervariable gene (the HLA genes) is flagged too.

The cut was read off HG002, KB3781, chimpanzee AG18354 and orangutan AG05252, so all four are seen.

## Test

Fresh: **Sumatran orangutan AG06213** (fibroblast; primary v alternate assembly) and **bonobo PR00251** (fibroblast,
fragmentary RNA; maternal v paternal assembly), gene models and family loci of `r2054_ape_t2t_individuals`, autosomes.
Neither was run through the stage before. The four seen individuals are rerun and reported.

| | measure | bar | predicted |
|---|---|---|---|
| D1 | `PASS` sites heterozygous in the truth | >= 0.98 | Sumatran orangutan: fails narrowly (0.96-0.98; reads of the other orangutan species, 0.4 % apart, would not be dense); bonobo: holds |
| D2 | `dense` sites heterozygous | <= 0.50, and they are <= 0.05 of the heterozygous `PASS` + `dense` sites | holds |
| D3 | the truth's heterozygous substitutions in callable regions found as `PASS` | >= 0.70 | holds on the orangutan; bonobo uncertain (thin library) |
| D4 | `PASS` sites on the wrong side within their block | <= 0.01 | holds |
| D5 | the stage's five default products on HG002 chr21, against the script of HEAD | byte-identical | holds |
| T1 | the two sequences of a transcript each nearer to a different assembly | >= 0.97 | holds |

## Decision

D1, D4, T1 hold on both fresh apes: `PASS` is a confident list of haplotype-specific variants in any clean library.
D1 fails on one: say on which and why, and the claim stays "0.97-0.98, phase right". Nothing is retuned inside this
row. Default or opt-in stays the user's call. Wall limit 1 h 30 on one node; estimate under 1 node-hour.

## Result (2026-12-10)

Run directory `r2332_phased_dense` (one folder per individual). D5: the five default products of chr21 are
byte-identical to those of the script of HEAD.

| | Sumatran orangutan AG06213 (fresh) | bonobo PR00251 (fresh) | bar | |
|---|---|---|---|---|
| D1 `PASS` heterozygous | 43,151 of 43,481 = 0.992 | 47,831 of 48,649 = 0.983 | 0.98 | HOLDS (orangutan predicted to fail narrowly: wrong) |
| D2 `dense` heterozygous | 956 of 2,531 = 0.378 | 1,002 of 2,245 = 0.446 | <= 0.50 | HOLDS |
| D2 true sites lost to `dense` | 0.022 | 0.021 | <= 0.05 | HOLDS |
| D3 truth found as `PASS` | 43,151 of 52,043 = 0.829 | 47,836 of 70,058 = 0.683 | 0.70 | holds / FAILS narrowly on the bonobo |
| found in the VCF, not `editing` | 0.881 | 0.861 | | |
| D4 wrong side within the block | 0 of 43,146 | 2 of 47,764 | 0.01 | HOLDS |
| T1 sequences on different assemblies | 11,717 of 11,737 = 0.998 | 7,336 of 7,363 = 0.996 | 0.97 | HOLDS |

The four seen individuals with the flag (cut read off them):

| | HG002 chr1-15 | HG002 chr16-22 | KB3781 | orangutan AG05252 | chimpanzee AG18354 (library with orangutan reads) |
|---|---|---|---|---|---|
| `PASS` heterozygous | 31,775 of 32,190 = 0.987 | 0.977 | 35,458 of 35,753 = 0.992 | 51,416 of 52,021 = 0.988 | 19,063 of 20,544 = 0.928 |
| truth found as `PASS` | 0.731 | 0.730 | 0.824 | 0.750 | 0.700 |
| wrong side | 2 of 31,739 | 0 of 7,926 | 0 of 35,446 | 16 of 51,398 | 5 of 19,036 |
| `dense` heterozygous | 347 of 562 | 82 of 138 | 415 of 1,115 | 2,238 of 3,310 | 298 of 9,481 = 0.031 |
| T1 | 0.995 | | 0.998 | 0.996 | 0.984 |

HG002 chrX outside the pseudoautosomal regions: 44 `PASS` sites in 2.83 callable Mb = 15.5 per Mb against 440 on
chr1-15 = 0.035 x (the bar of rows 2330 / 2331 was 0.05; not a bar here).

- `dense` takes 8,588 of the 10,069 false `PASS` sites of the chimpanzee library (row 2331) and leaves 1,481:
  0.928 is not a confident list. A library with many `dense` sites (chimpanzee 9,507 of 30,089 `PASS` + `dense`
  sites = 0.32, against 0.03-0.06 in the five other libraries) should be read as contaminated, not rescued.
- Not checked: whether the `dense` blocks of the other libraries are second copies or foreign reads.

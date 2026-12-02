# PREREG: does a personal reference from the individual's own DNA reads fix wrong primaries? (register 2053, 2026-12-01)

## Current state
Registered before any result.

## Question (user, 2026-12-01: option 2 after rows 2049-2051; user approved using the same individual's DNA by asking for it)
Row 2041: most wrong primaries score LOWER at their true copy because HG002 differs from CHM13 there. Row 2031 used HG002's
finished assemblies (upper bound). Realistic arm: only the individual's raw DNA reads.

## Method
HG002 HiFi DNA (row 2042's two HPRC cells, ~16x) aligned `map-hifi` to CHM13, kept within the loci of the r1785 truth's
decidable reads +- 20 kb; `bcftools mpileup --config pacbio-ccs` + `call -mv`, SNVs with QUAL >= 20 and DP >= 4, ALT allele
of hom-alt AND het sites written into CHM13 (`bcftools consensus`, SNVs only so the truth coordinates hold; indels and
phasing not used). The truth's reads (`r1776_hg002_room/hg.sel.fa`) re-aligned exactly as `mm.sel.bam`
(`splice:hq -uf --eqx -Y -N 50 -p 0.1`). Scored on the 18,294 decidable reads: primary at an origin locus or not, CHM13
(the truth's own picks) against personal. Script `bench/o2_truth/personal_ref.py`.

## Claim
- P1 fixes >= 0.20 of CHM13's wrong primaries AND fixes >= 2 x breaks.

## Prediction
P1 HOLDS: reference differences are the main cause of wrong primaries (row 2041), and HiFi DNA maps uniquely in most
duplicates. Risks: het SNVs written as ALT make one allele wrong for the other haplotype's reads (breaks); DNA reads
mis-mapped between copies put one copy's variants on another.

**Deviation (2026-12-02, AFTER the first result was seen):** the first run (job 4532290) called `bcftools consensus`
without `-H`, and bcftools 1.25 then writes IUPAC codes at het sites (113,349 het, 44,792 hom, 99 1/2), which minimap2
reads as N. That is not the registered arm (het ALT written in). Result of that run, kept on record: CHM13 wrong 65,
personal wrong 130, fixes 12, breaks 77 -> P1 FAILS. The registered arm is rerun with `-H A`, same calls, same alignment;
the bar is unchanged, and both runs are reported.

## Current state (2026-12-02)
P1 FAILS as registered (`-H A`): fixes 9 of 65 wrong primaries, breaks 123 (S2 stratum: 7 fixed, 80 broken).
IUPAC run: 12 v 77. Phased per-haplotype references: see row 2050 (FAIL).

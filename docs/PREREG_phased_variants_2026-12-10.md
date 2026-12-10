# Phased variants and transcripts per haplotype from the `haplotypes` stage: pre-registration (row 2330)

2026-12-10. User goal: "ensure that rustle can perform phased assemblies for transcriptome or that it can confidently
identify haplotype-specific variants in transcripts". Written before any of the runs below.

## Current state

- RUN 2026-12-10 (job 4599246, 20 min on one node). **V3 HOLDS; V1, V2, V4, T1 FAIL on HG002 chr1-15.** The products are
  written and valid (bcftools reads the VCF; the stage's five default products are byte-identical with and without
  `HAP_FASTA`). What can be said: the **phase** of the linked sites is right (0 of 21,264 on the wrong side); as a
  **list of variants** the linked sites are 0.974 heterozygous in the parents (bar 0.98) and hold 0.49 of the parents'
  heterozygous substitutions in the callable regions on HG002 (0.79 on the gorilla).
- The follow-up (further linked blocks per gene, an editing flag) is row 2331.

## What exists and what is missing

The stage `haplotypes` (rows 2213-2215, `docs/HAPLOTYPES.md`) splits the reads of a single-copy gene into its two
haplotypes (reads on the right parent 0.995 / 0.999) and tests isoform and junction use between them. Against what
the vault's reference tool for this task writes (longcallR, `Huang_2026_LongRNA_SNP_Phasing`: phased VCF, haplotagged
reads, allele-specific tests), two things are missing:

1. **The sites were never judged as variants.** `sitecheck` (row 2215) judges on which side a site was placed, only in
   genes whose haplotypes land on opposite parents. A gene whose only site is false is "not judged" there. A gene's
   first site is taken with no second site confirming it.
2. **No product in a standard form**: no VCF, no statement of where a call was possible, no transcript per haplotype.

## What is built (opt-in, `HAP_FASTA=genome.fa` read by `hap_phase.py report`; the stage's other products unchanged)

| file | content |
|---|---|
| `PREFIX.hap.vcf` | the phased substitutions. Gene with >= 2 phased sites: `PASS`, `GT` phased (left = haplotype 0 of the gene), `PS` = the gene's first site. A gene's only site: FILTER `lone`, `GT 0/1`. Read counts per base and haplotype |
| `PREFIX.hap.callable.bed` | per gene, where >= 12 used reads cover: outside it no statement is made |
| `PREFIX.hap.transcripts.tsv` | per transcript of a gene with two haplotypes: reads with exactly its intron chain, by haplotype |
| `PREFIX.hap.gtf`, `PREFIX.hap.fa` | a transcript per haplotype that has >= 2 such reads, in genes with >= 2 linked sites; the sequence is the reference with that haplotype's base at the linked sites |

No rule of the phasing changes. Not built here: indels, homozygous differences from the reference, single-exon
transcripts by haplotype, a driver switch (the variable is passed in the environment).

## Truth

The parents' assemblies of the same individual. One window per gene (its callable span + 1 kb each side) is aligned to
the maternal and to the paternal assembly (`minimap2 -c --cs -x asm5`, primary chains with mapping quality >= 20). A
position is judged when both parents cover it. It is **heterozygous** when the parents' bases differ (substitutions
only). `bench/o2_families/hap_truth.py`.

## Samples

- **HG002** (Kinnex, on CHM13; gene models and family loci of `r1931_hg002_sequences/hg`; parents `r1776_hg002_room`).
  **chr1-15 = fresh** for this stage and carry the bars. chr16-19 chose the linkage rule (row 2215) and chr20-22 were
  the failed first design's part (row 2212): reported apart as seen. chrX outside the pseudoautosomal regions = control
  (one X in a male: every site there is false).
- **Gorilla KB3781** (on its own assembly; `r1928_real_haplotypes/kb`; parents `o2contested/haps`), autosomes: second
  species, same bars, but seen by row 2215.

## Bars (judged on HG002 chr1-15; repeated on KB3781)

| | measure | bar | predicted |
|---|---|---|---|
| V1 | `PASS` sites that are heterozygous in the parents, with the changed base on exactly one of them | >= 0.98 | holds, about 0.99 |
| V1b | the same for `lone` sites | >= 0.98 to ever count as `PASS`; reported | fails, 0.90-0.95 (editing sites and recurrent errors) |
| V2 | heterozygous substitutions of the parents inside the callable regions that are in the VCF (`PASS` or `lone`) | >= 0.80 | holds narrowly, 0.80-0.85; `PASS` alone 0.60-0.70 |
| V3 | of `PASS` heterozygous sites in genes with >= 2 of them: on the wrong side | <= 0.01, and >= 0.97 of those genes without a wrong site | holds |
| V4 | `PASS` sites per callable Mb on chrX outside the pseudoautosomal regions, against chr1-15 | <= 0.05 x | holds |
| T1 | transcripts with both haplotype sequences, the two different: of those the parents decide (each sequence has fewer differences on one parent), on opposite parents | >= 0.97 | holds |

Differences in T1 = `NM` plus unaligned bases of `minimap2 -c -x splice:hq` on each parent.

## Decision

All of V1, V2, V3, V4, T1 hold on HG002 chr1-15: the products are sound, a candidate for the user (default or opt-in is
the user's call). A failing bar is reported as failing and nothing is retuned inside this row. V1b decides only whether
`lone` sites stay flagged. Wall limit 1 h 30 on one node (reaching it = FAIL). Cost estimate: under 2 node-hours.

## Result (2026-12-10)

Run directory `r2330_phased_variants` (`run.sbatch`, `hg/`, `kb/`, `same/`). The gene models are those of the runs of
2026-11-23; the stage reads any assembly.

| | HG002 chr1-15 (fresh) | HG002 chr16-22 (seen) | KB3781 autosomes (seen) | bar | |
|---|---|---|---|---|---|
| callable | 73.3 Mb | 17.3 Mb | 42.2 Mb | | |
| V1 `PASS` sites heterozygous in the parents | 21,283 of 21,842 = 0.974 | 6,187 of 6,368 = 0.972 | 33,936 of 34,793 = 0.975 | 0.98 | FAILS |
| V1b `lone` sites heterozygous | 1,867 of 2,439 = 0.765 | 573 of 763 = 0.751 | 1,525 of 1,717 = 0.888 | 0.98 | fails (predicted 0.90-0.95: worse) |
| V2 parents' heterozygous substitutions in the VCF | 23,159 of 43,457 = 0.533 | 6,760 of 10,872 = 0.622 | 35,463 of 43,018 = 0.824 | 0.80 | FAILS on HG002 (predicted 0.80-0.85: wrong) |
| the same, `PASS` only | 0.490 | 0.569 | 0.789 | | |
| V3 `PASS` sites on the wrong side | 0 of 21,264 | 0 of 6,184 | 0 of 33,924 | 0.01 | HOLDS |
| V3 genes without a wrong site | 3,435 of 3,435 | 1,051 of 1,051 | 5,247 of 5,247 | 0.97 | HOLDS |
| T1 haplotype sequences on opposite parents | 4,740 of 5,597 = 0.847 (all chromosomes) | | 8,467 of 10,948 = 0.773 | 0.97 | FAILS (the measure was wrong, see below) |

V4: chrX outside the pseudoautosomal regions has 63 `PASS` sites in 2.83 callable Mb = 22.3 per Mb against 303.3 on
chr1-15 = 0.073 x (bar 0.05): **FAILS**. 35 of the 63 are in one gene at chrX:3.44 Mb (the X copy of an X / Y gene pair
just outside the pseudoautosomal region: reads of the Y copy).

Counts: HG002 31,994 sites (28,736 linked), 14,869 transcripts by haplotype; KB3781 36,612 sites (34,871 linked),
28,558 transcripts by haplotype.

### What the failures are (post hoc, HG002 chr16-22 only; chr1-15 was not opened beyond the table above)

- **V1.** Of the 179 `PASS` sites in neither parent: 92 are A>G on the transcript strand with the parents equal to the
  reference around them (RNA editing; edited and unedited reads of a cluster link like two haplotypes); 61 are other
  substitutions with the parents equal to the reference, concentrated in a few genes with many such sites (reads of a
  second copy of the gene that the families did not list, as on chrX); 21 sit within 5 bp of a place where the parents
  do differ (a real difference written another way, e.g. four neighbouring substitutions against an insertion); 5 other.
  109 of the 179 are in 32 genes with no true site at all, 70 in 37 genes that also have true sites.
- **V1b.** 160 of 186 false `lone` sites are A>G on the transcript strand: a gene's only site is mostly an editing site
  when it is false. They stay flagged.
- **V2.** See row 2331 (reasons counted there).
- **T1 was the wrong measure** (my design error). A haplotype sequence that carries no changed base is the reference
  sequence, and which parent it is nearer to is then decided by the differences the stage does not call (homozygous
  ones, indels, missed sites). The measure that tests the sequences: per parent, which of the two sequences is nearer.
  Post hoc: the two sequences are each nearer to a different parent in 5,961 of 6,038 pairs = 0.987 (HG002) and 11,561
  of 11,615 = 0.995 (KB3781), by exactly the number of differing bases in 5,906 and 11,472. The 62 + 44 pairs with
  both on one parent are the false sites of V1.

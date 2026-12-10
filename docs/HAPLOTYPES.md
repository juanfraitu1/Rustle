# Haplotypes per gene, and comparing samples on them

## Current state (2026-12-08, register rows 2212-2215)

- **Stage `haplotypes`** is a default side product of `all` (user 2026-12-08; `RUSTLE_HAPLOTYPES=0` = off). It splits the
  reads of every gene outside the families into the gene's two haplotypes, without an annotation and without a
  variant caller, and tests isoform use and junction use between them.
- **Linkage rule since 2026-12-08 (user, row 2215):** a site joins a gene's haplotypes only when at least 0.8 of the
  reads linking it agree (`HAP_LINK_SHARE` unset = 0.8; `=0` = the rule before). Rows 2213 and 2214 were measured
  with the rule before; the numbers under "Evidence" say which rule each one comes from.
- **Stage `hapcompare`** (by name only, not part of `all`) compares two samples on merged gene models.
- **Not part of the thesis objectives** (O1-O3 are about multi-copy families; this is about single-copy genes). The
  user wants it kept for later comparisons between tissues and species.
- Code: `bench/o2_families/hap_phase.py`, `bench/o2_families/hap_compare.py`, driver functions `stage_haplotypes`,
  `all_haplotypes`, `stage_hapcompare` in `tools/rustle_pipeline.sh`; tests
  `haplotypes_reads_the_final_assembly_and_the_family_loci` and `hapcompare_reads_both_samples_on_merged_models` in
  `tests/pipeline_driver_dispatch.rs`; both scripts have `--selftest`.
- Study files (pre-registration, result, amendments): `PREREG_haplotype_isoforms_2026-12-08.md` (row 2212, the first
  design, failed), `PREREG_haplotype_phase_2026-12-08.md` (2213), `PREREG_haplotype_compare_2026-12-08.md` (2214),
  `PREREG_haplotype_followup_2026-12-08.md` (2215).

## 1. What the stage does

Input: the assembly (`PREFIX.final.gtf`, else `PREFIX.gtf`), the BAM, and `PREFIX.fam.loci.tsv` when the families ran.
The BAM must have `=` / `X` in its CIGARs (`minimap2 --eqx`); the stage refuses a BAM with `M`.

Per gene (a gene = the span of its transcripts; genes overlapping a family locus are left out; reads overlapping
another gene are left out):

1. **Reads.** Primary records with mapping quality >= 20. Genes with fewer than 20 such reads are skipped. Above about
   2,000 reads a fixed subset is taken (by a hash of the read name, so a rerun takes the same reads).
2. **Sites.** A position is a site when at least 5 reads carry the same substitution there, at least 12 reads cover
   it, and the substitution is on 0.2-0.8 of the covering reads. Insertions and deletions are not used.
3. **Links.** Two sites are linked by every read that covers both: +1 when the read carries the changed base at both
   or at neither, -1 otherwise.
4. **Phasing.** The deepest site starts haplotype 0. The site with the largest link score to the sites already placed
   joins next, on the side the score says, as long as the score is at least 3 **and at least 0.8 of its linking reads
   agree** (the second condition is the rule of 2026-12-08). Sites that never reach this stay out.
5. **Reads.** A read goes to the haplotype its phased sites vote for; a read with no phased site, or a tied vote,
   stays unassigned.
6. **Tests**, only where both haplotypes have at least 5 reads. Isoform use: chi-square on the reads per intron chain
   by haplotype, call at Bonferroni 0.05. Junction use: per intron, the reads using it of those spanning it, by
   haplotype, Fisher exact test, Benjamini-Hochberg, call at q < 0.05 and a difference in usage >= 0.3 (the test of
   longcallR, through `bench/asj_o2/asj_o2.py`).

The haplotype numbers 0 and 1 are per gene. They say nothing across genes and nothing about which parent is which.

### Products

| file | content |
|---|---|
| `PREFIX.hap.reads.tsv.gz` | gene, read, haplotype (0 / 1); only assigned reads |
| `PREFIX.hap.genes.tsv` | gene, chrom, reads, haplotype0_reads, haplotype1_reads, phased_sites, isoform_use_p, isoform_use_call |
| `PREFIX.hap.junctions.tsv` | gene, chrom, intron_start, intron_end, used0, spanning0, used1, spanning1, p, q, difference, call |
| `PREFIX.hap.sites.tsv` | gene, chrom, position, changed_base, haplotype_of_changed_base (what `hapcompare same` matches on) |
| `PREFIX.hap.usage.tsv` | per intron on >= 3 reads: used, spanning, and the same per haplotype (what the differential test reads) |
| `PREFIX.hap.log` | one summary line |

### Running it

```bash
bash tools/rustle_pipeline.sh haplotypes --bam reads.bam --fasta genome.fa --out PREFIX --bin ~/rustle_target/release --threads 72
```

Needs pysam, scipy and numpy in `RUSTLE_PYTHON`; without them `all` skips the stage and says so. Time: 308 s at 72
threads on gorilla KB3781 (5 M reads in genes). Inside `all` the stage reruns only when its tables are older than the
assembly or the family loci, so **a run made before 2026-12-08 keeps tables of the rule before until
`PREFIX.hap.genes.tsv` is removed.**

Switches read by `hap_phase.py` only (none of them is a pipeline default other than as stated): `HAP_LINK` (link score,
3), `HAP_LINK_SHARE` (0.8), `HAP_DUMP=1` (with `collect`: per read its vote at each phased site, the input of `sitecheck`).

## 2. Evidence

Truth = the reads aligned to the maternal and to the paternal assembly of the same individual; the parent with fewer
differences wins; a read with equal differences has no truth. Samples: human HG002 (chr16-19) and gorilla KB3781
(autosomes). Neither was used to design the site rules of step 2; the linkage rule of step 4 was chosen on them.

| measure | HG002, rule before | HG002, rule now | KB3781, rule before | KB3781, rule now |
|---|---|---|---|---|
| reads on the right parent (of assigned reads with truth) | 0.993 | 0.995 | 0.998 | 0.999 |
| genes whose two haplotypes land on opposite parents | 1,213 of 1,243 (0.976) | 1,200 of 1,239 (0.969) | 6,799 of 6,859 (0.991) | 6,781 of 6,861 (0.988) |
| genes with both parents in the truth that get two haplotypes | 1,262 of 1,464 (0.862) | 1,266 of 1,464 (0.865) | 6,856 of 7,682 (0.892) | 6,862 of 7,682 (0.893) |
| reads assigned | 457,081 of 1,088,620 | 456,459 | 2,815,790 of 4,638,023 | 2,816,855 |
| isoform-use calls confirmed by the truth | 39 of 42 | 38 of 40 | 191 of 197 | 189 of 191 |
| junction calls confirmed by the truth | 43 of 45 | 41 of 43 | 358 of 400 | 352 of 385 |
| phased sites on the wrong side | 348 of 6,343 (0.055) | 3 of 5,010 | 421 of 38,407 (0.011) | 5 of 35,849 |

Rows 2213 (rule before) and 2215 (both rules, same reads and truth).

- **Why the rule changed (row 2215).** Between the three WTC11 replicates, 260 of 6,854 genes with two or more shared
  sites had a site phased opposite ways. These were single or scattered sites, hardly ever a block (0, 5 and 2 genes
  per pair), and the third replicate sided with either replicate equally, so no replicate was at fault (row 2214,
  amendment 1). A higher link score did not remove them (score >= 6: 0.032; >= 10: 0.025, against 0.038). The share of
  agreeing reads did: 0 of 6,326.
- **What the wrong sites cost before.** A wrong site moved a median of 4 reads (HG002) and 2 reads (KB3781), together
  0.37 % and 0.09 % of the assigned reads. The gain of the new rule is therefore small in reads and large in the site
  table that samples are matched on.
- **Costs of the new rule.** Slightly fewer genes with opposite parents (0.976 -> 0.969, 0.991 -> 0.988) and 2 + 6
  fewer confirmed junction calls.
- **Limit.** The rule was chosen among three arms on HG002, KB3781 and WTC11 themselves. No third sample with parents'
  assemblies exists here, so it has not been judged on a sample outside them. The ENCODE run below used it and all
  shared sites agreed there (1,558 of 1,558; 924 of 924), which is agreement, not truth.
- **Read level (row 2213, amendment 2, rule before).** Of the reads the truth can decide, 0.841 (HG002) and 0.914
  (KB3781) get a haplotype, and 0.993 / 0.998 of those are right.
- **The first design failed (row 2212):** clustering the reads of each isoform separately ties cluster and isoform by
  construction; purity 0.800. Phasing per gene across isoforms (row 2213) replaced it.

## 3. Comparing two samples: stage `hapcompare`

```bash
RUSTLE_HAPCOMPARE_WITH=PREFIX_B,BAM_B RUSTLE_HAPCOMPARE_MODE=same \
bash tools/rustle_pipeline.sh hapcompare --bam BAM_A --fasta genome.fa --out PREFIX_A --bin ~/rustle_target/release --threads 36
```

`PREFIX_B` must be an existing run (`PREFIX_B.final.gtf` or `.gtf`). Both samples are read again on **merged gene
models** (the genes of both assemblies, overlapping spans joined, strand ignored; family loci of either sample left
out), because gene ids are per assembly. Products: `PREFIX_A.hapcompare.tsv`, `.log`, `.models.gtf`, `.A.hap.*`, `.B.hap.*`.

- `RUSTLE_HAPCOMPARE_MODE=same` (one individual): the haplotypes of a gene are matched between the samples by their
  shared phased sites (same position and base); the table has the usage per haplotype per sample in one numbering.
- `RUSTLE_HAPCOMPARE_MODE=across` (default; two individuals): haplotypes are not matched; per junction, whether it is
  allele-specific in each sample, and the differential test.
- **Differential test:** Fisher exact on (using, spanning but not using) between the samples, junctions with >= 10
  spanning reads in both, Benjamini-Hochberg, call at q < 0.05 and a difference >= 0.3.

Quick validation (about 6 minutes at 36 threads): two WTC11 replicates in `same` mode. Expect `M1 matched` near 0.98
and `D1 differential pooled` at or near 0 (measured: 0.980 and 0 of 127,351, rule before).

For more than two samples the stage is the wrong tool: a junction's gene differs from pair to pair. Use
`hap_compare.py models` on all assemblies once, `hap_phase.py report MODELS.gtf BAM PREFIX THREADS FAM1,FAM2,... --extra`
per sample, then `hap_compare.py same | across | follow` on the prefixes (this is what the ENCODE run did).

### What the comparisons showed

| comparison | result | row |
|---|---|---|
| WTC11 replicates (same individual, same cells) | haplotypes matched in 0.983-0.986 of genes; the differential test calls at most 21 of 82,344 (0.026 %); a junction call repeats in 0.79-0.98 of the cases the other replicate can test | 2214, rule before |
| gorilla testis OR6737 v fibroblast KB3781 | 1.4-1.7 % of junctions differ; **tissue and animal confounded** | 2214, rule before |
| ENCODE, lung v right atrium within a donor (two donors) | 1.8 % and 1.6 % of junctions differ | 2215 |
| ENCODE, donor v donor within a tissue | 1.6 % (lung) and 1.2 % (atrium) | 2215 |
| ENCODE, calls testable in all four pairs (1,330) | 238 follow the tissue, 149 the individual, 942 neither; by size of the difference 382 / 251 / 697 | 2215 |
| ENCODE, allele-specific calls | 0.71-0.96 repeat in the same donor's other tissue; 9 per tissue are shared between the donors | 2215 |
| ENCODE, haplotypes matched across a donor's tissues | 0.922 and 0.943 (unmatched genes share no site; shared sites all agree) | 2215 |
| human testis A119b v chimpanzee testis | 0.95 of human junctions placed on the chimpanzee genome, 0.41 of those used there; 6.0 % of shared junctions differ; **species and individual confounded** | 2215, rule before |
| allele-specific calls across species | 3 of 94 testable are allele-specific in both | 2215 |

How to read these, and how not to:

- A differential call between two samples is not sampling noise: the same test at the same depths calls nothing
  between replicates. It says nothing about the cause.
- **The tissue effect is not much larger than the individual effect** (lung against atrium, two donors; I predicted five
  to one and found 1.6 to 1). A pair of samples that differs in tissue AND individual, like the gorilla pair or any
  ape testis against its cell line, cannot be read as a tissue effect.
- "Individual" in the ENCODE result includes genotype, age, sex and everything that differs between the two donors'
  libraries (donor B has a third of the reads). 149 is an upper bound on what genotype explains.
- Most calls (942 of 1,330) are called in one pair only or mixed. With two donors and two tissues they cannot be attributed.
- Between species, placement uses two 200 bp windows at the intron ends (`minimap2 -c -x asm20 -s 40`; the preset's
  own score floor of 200 drops every imperfect window). How much of the 6 % is placement error was not measured.

## 4. Data

| sample | BAM (workspace `reads/`) | used for |
|---|---|---|
| HG002 | `HSA/HG002_kinnex.t2t.bam` (chr16-19) | truth, parents `r1776_hg002_room/{mat,pat}.mmi` |
| gorilla KB3781 fibroblast | `GGO/GGO_KB3781_fib_mm.bam` | truth, parents `o2contested/haps/KB3781.{mat,pat}.mmi`; comparison |
| gorilla OR6737 testis | `GGO/GGO_mm.bam` | comparison |
| WTC11 r1, r2, r3 | `HSA/WTC11_r{1,2,3}_mm.bam` | replicate control |
| A119b testis, chimpanzee testis | `HSA/A119b.t2t.bam`, `PTR/PTR_mm.bam` | between species |
| ENCODE donor ENCDO856ZOJ lung / right atrium | `HSA/ENC_a1.bam` (ENCSR261GOA, ENCFF552NVU), `HSA/ENC_a2.bam` (ENCSR553SVP, ENCFF899MTI) | tissue v individual |
| ENCODE donor ENCDO520EJG lung / right atrium | `HSA/ENC_b1.bam` (ENCSR986WKB, ENCFF341BSQ), `HSA/ENC_b2.bam` (ENCSR435UUS, ENCFF242WRZ) | tissue v individual |

ENCODE files: PacBio Sequel II long-read RNA, downloaded 2026-12-08 from encodeproject.org, checksums verified
(`r2215_haplotype_followup/encode/dl/md5.txt`), mapped to CHM13 with the flags of `genomes/map_reads.sbatch`; reads are
oriented (GT-AG on the read strand 0.97-0.99). Run directories: `r2212_haplotype_isoforms`, `r2213_haplotype_phase`,
`r2214_haplotype_compare`, `r2215_haplotype_followup` (and `/encode`).

## 5. Open

- The 0.8 rule on a sample outside HG002, KB3781 and WTC11 (only replicate agreement is possible; no third truth sample).
- Whether the junctions that follow the individual sit near a heterozygous site of that donor (genotype against batch).
- A second donor pair or tissue pair.
- Placement error of the cross-species comparison.
- X and Y were not judged against the truth.
- `hapcompare` for more than two samples (today by hand, see section 3).
- A whole `all` run with the stage inside was not repeated after the rule change; the stage itself was run end to end.

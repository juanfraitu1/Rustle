# Rustle

Rustle is a transcript assembler for long RNA reads (PacBio Iso-Seq / HiFi, Oxford Nanopore cDNA and direct RNA). It
takes reads and a genome, with no annotation required, and writes:

- **the transcripts** of one sample, or one shared transcript set for several samples (GTF);
- **reads per transcript and sample**, ready for differential isoform usage, with the tests included;
- **multi-copy gene families**: which loci are copies of one another, with the reads that map equally well to several
  copies used rather than discarded, and a flag for expressed copies the reference genome lacks;
- **haplotypes per gene**: phased variants and isoform usage by haplotype within one sample.

It is one Rust program, `rustle`; a driver script runs its stages (`rustle run` is the same as `tools/rustle_pipeline.sh`).

- [Install](#install)
- [Quick start](#quick-start)
- [Input](#input)
- [Output](#output)
- [Options](#options)
- [Worked example: differential isoform usage](#worked-example-differential-isoform-usage)
- [Gene families](#gene-families)
- [Limits](#limits)
- [Documentation](#documentation)

## Install

Linux x86-64. [pixi](https://pixi.sh) is the only thing to install first: it provides the Rust toolchain, a C compiler,
minimap2 2.30 and the other tools at pinned versions. A run needs `rustle`, minimap2 and,
for the protein stage and the optional search for family members (`RUSTLE_FAMILY_MEMBERS=1`), mmseqs2.

```bash
git clone https://github.com/juanfraitu1/Rustle && cd Rustle
pixi install -e full && pixi shell -e full     # stay in this shell for everything below
cargo build --release                          # about 2 minutes on 72 cores
pixi run -e full build-minimap2-gate           # optional: makes the gene-family stage about 5x faster (downloads minimap2: needs internet)
```

Check the installation (15 seconds; expect three transcripts in `run/test/s.final.gtf`; this small BAM has no `=` / `X`
CIGARs, so three `FAILED` lines about family labels and haplotypes are expected):

```bash
tools/rustle_pipeline.sh all --bam test_data/synthetic_family/reads_sorted.bam \
  --fasta test_data/synthetic_family/ref.fa --out run/test/s
```

## Quick start

You need a genome FASTA and long RNA reads, either as FASTQ or as a BAM you already aligned. No annotation is needed.
Every command below writes the transcripts to `PREFIX.final.gtf`.

### A. From reads

```bash
# map: also writes genome.fa.fai when there is none       -> run/s1.bam
tools/rustle_pipeline.sh map --reads s1.fastq.gz --reads-type flnc --fasta genome.fa --out run/s1 --threads 32

# assemble                                                -> run/s1.final.gtf
tools/rustle_pipeline.sh assemble --bam run/s1.bam --fasta genome.fa --out run/s1 --threads 32
```

`--reads-type` is `flnc` (PacBio after `isoseq refine`), `ccs` (PacBio CCS, not refined), `ont-cdna` or `ont-drna`.

### B. From your own BAM

Any sorted, indexed minimap2 BAM of spliced long-read alignments gives the transcripts:

```bash
tools/rustle_pipeline.sh assemble --bam my.bam --fasta genome.fa --out run/my --threads 32     # -> run/my.final.gtf
```

`genome.fa` must be the FASTA the reads were aligned to. Missing indexes (`.bai`, `.fai`) are made beside the files. The reads must be in transcript orientation
(PacBio FLNC and nanopore direct RNA are; for other reads use `map`, which orients them).

To make the BAM yourself the way `map` does (minimap2 2.30, PacBio FLNC):

```bash
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 --secondary=yes -t 32 genome.fa s1.fastq.gz \
  | target/release/rustle bam-sort my.bam --threads 32          # or samtools sort and samtools index
```

**Long reads only.** `assemble`, `all` and `merged` first read the BAM's first 20,000 records (`rustle check-bam`,
0.1 s). A BAM of short reads (95 % of reads under 700 bp, or mostly paired) is refused. A BAM without minimap2's
secondary alignments (`--secondary=no`, fewer than `-N 50`, or another aligner) or without `=` / `X` CIGARs (`--eqx`)
gets a warning and the `map` command that realigns its reads Rustle's way. Started at a terminal, the run asks whether
to do that now and then continues with the realigned BAM.

For nanopore direct RNA replace `-ax splice:hq -uf` with `-ax splice -uf -k14`. `-p 0.8` (lowest score of a secondary
alignment, as a share of the primary's) is the default since 2026-12-21; it was 0.1. We measured that it loses nothing the
pipeline uses: it keeps 99.4-99.8 % of the secondary alignments that score within 10 of a read's best (the near-tied
multimappers, the only ones a stage acts on), every product of `all` agrees with the `-p 0.1` mapping, and the BAM is half
the size ([docs/FAMILIES.md](docs/FAMILIES.md), "Are the `-p 0.1` BAMs needed?"). A BAM mapped with `-p 0.1` still works;
`RUSTLE_MAP_P=0.1` makes `map` write one. The options `--eqx -N 50 -p 0.8
--secondary=yes` matter for the gene-family and haplotype stages of `all` only: on a BAM without `=` / `X` CIGARs those
stages print `FAILED` lines and the transcripts are still complete. On the bundled library below, a BAM from plain
`minimap2 -ax splice:hq -uf` gave the same transcripts as the full option set.

### C. With a guide annotation

```bash
tools/rustle_pipeline.sh assemble --bam my.bam --fasta genome.fa --out run/my --guide annotation.gtf --threads 32
```

This writes two files, so one run gives both answers:

| file | what it is |
|---|---|
| `run/my.final.gtf` | the assembly **without** the annotation (identical to the run without `--guide`) |
| `run/my.guided.gtf` | the assembly **with** it: annotated transcripts the reads support are added (column 2 = `guide`), and assembled transcripts that are fragments or weakly supported variants of annotated ones are removed |

`--names annotation.gtf` is different: it changes no transcript and only copies the annotation's gene and transcript
names onto `run/my.final.gtf`, as `run/my.final.named.gtf`.

### D. Compare with another assembler

Run the other tool on the same BAM, then score both against an annotation with
[gffcompare](https://github.com/gpertea/gffcompare). StringTie and gffcompare come with `pixi install -e bench`.

```bash
stringtie -L -p 32 -o run/stringtie.gtf my.bam                            # without annotation
stringtie -L -p 32 -G annotation.gtf -o run/stringtie.guided.gtf my.bam   # with annotation

gffcompare -r annotation.gtf -o run/cmp        run/my.final.gtf  run/stringtie.gtf
gffcompare -r annotation.gtf -o run/cmp_guided run/my.guided.gtf run/stringtie.guided.gtf
```

`run/cmp.stats` has, per GTF, sensitivity and precision at the intron-chain and transcript level. Compare like with
like: `final.gtf` against StringTie without `-G`, `guided.gtf` against StringTie with `-G`.

### E. More than transcripts

```bash
# gene families, haplotypes, missing copies as well          -> run/one/s1.final.gtf + the tables under Output
tools/rustle_pipeline.sh all --bam run/s1.bam --fasta genome.fa --out run/one/s1 --threads 32

# several samples: one shared transcript set and a count table -> run/all/x.final.gtf, run/all/x.counts.tsv
tools/rustle_pipeline.sh all --bam run/s1.bam,run/s2.bam,run/s3.bam,run/s4.bam --samples S1,S2,S3,S4 \
  --fasta genome.fa --out run/all/x --threads 32

# differential isoform usage between conditions              -> run/all/usage/
tools/rustle_pipeline.sh usage run/all/x design.tsv run/all/usage --contrast treated:control --threads 32
```

A run is resumable: the same command again continues after the last finished stage.

On a 72-core node with the human genome, mapping 500,000 reads takes about 7 minutes and assembling two such libraries
together about 10 minutes. The first `all` run on a genome writes a minimap2 index beside the FASTA (12 GB for human).

### Try it on the bundled reads (under a minute)

```bash
mkdir -p run/try && gunzip -c test_data/usage_example/genome.fa.gz > run/try/genome.fa
tools/rustle_pipeline.sh map --reads test_data/usage_example/lung_d1.fq.gz --reads-type flnc \
  --fasta run/try/genome.fa --out run/try/s1
tools/rustle_pipeline.sh assemble --bam run/try/s1.bam --fasta run/try/genome.fa --out run/try/s1
grep -c -P '\ttranscript\t' run/try/s1.final.gtf     # 76
```

2,941 PacBio reads of a 1.5 Mb region of human chromosome 2 give 76 transcripts. StringTie 3.0.3 `-L` on the same BAM
writes 63; 43 intron chains are shared.

## Input

| input | notes |
|---|---|
| reads | FASTQ (gzipped or not) or unaligned BAM, given to the `map` stage; or your own aligned BAM (Quick start B) |
| `--reads-type` | `flnc` (PacBio after `isoseq refine`), `ccs` (PacBio CCS, not refined), `ont-cdna`, `ont-drna` |
| genome | FASTA, not gzipped, with its `.fai` (`map` writes it; or `rustle fasta-index genome.fa`) |
| annotation | optional, GTF: see `--guide` and `--names` |

## Output

All files start with the prefix given to `--out`.

| file | content |
|---|---|
| `PREFIX.final.gtf` | **the transcripts.** Each carries its amount (`count`, `cov`, `TPM`: every primary read, shared among the transcripts it fits), the number of reads that show its whole intron chain (`reads`) and its longest open reading frame as attributes |
| `PREFIX.guided.gtf` | with `--guide`: the transcripts with the annotation taken into account |
| `PREFIX.gtf` and other `PREFIX.*.gtf` | intermediate layers; use `final.gtf` |
| `PREFIX.counts.tsv` | several samples: `transcript_id`, `gene_id`, one column of reads per sample |
| `PREFIX.fam.copies.tsv` | the gene families: one row per copy |
| `PREFIX.copies.families.tsv` | per family: its copies, their reads, and how the shared reads were resolved |
| `PREFIX.copies.group_counts.tsv` | reads per group of near-identical copies: the amount to report for copies reads cannot tell apart |
| `PREFIX.hap.genes.tsv`, `PREFIX.hap.junctions.tsv` | one sample: isoform and junction usage by haplotype, with tests |
| `PREFIX.hap.vcf` | the phased variants behind the haplotypes (trust the rows with FILTER `PASS`) |
| `PREFIX.*.log` | one log per stage; a failed stage names its log |

The counts are fractional: a read that fits several transcripts is shared among them by an EM. Round them for a package
that wants integers.

## Options

```
tools/rustle_pipeline.sh STAGE --bam READS.bam --fasta GENOME.fa --out PREFIX [options]
```

| stage | does |
|---|---|
| `map` | reads to a sorted, indexed BAM |
| `assemble` | the transcripts only (`PREFIX.final.gtf`) |
| `all` | transcripts, gene families, per-family report, haplotypes, missing copies |
| `placed` | opt-in, after `all`: sequences the reference lacks at family loci, placed as extra sequences with their reads realigned; a copy or an allele, see [docs/FAMILIES.md](docs/FAMILIES.md), chapter "Missing copies" |

| option | meaning |
|---|---|
| `--threads N` | threads |
| `--bam a.bam,b.bam --samples A,B` | several samples: one pooled assembly and the count table |
| `--avoid REGIONS.bed` | leave out the reads of these regions (rRNA arrays, satellites, other repeats) before any stage reads the BAM; genes inside them lose their reads too |
| `--avoid-repeats RMSK.out` `--avoid-classes SINE,LINE` | leave out the unspliced reads in these repeat classes (Alus are a SINE family; `Alu`, `L1`, `LTR` also work); spliced reads stay |
| `--label-repeats RMSK.out` | mark the transcripts of `PREFIX.final.gtf` that lie mostly in repeats (`repeat_class "LINE/L1"; repeat_share "0.87"`); none is dropped. Also takes a BED with the class in column 4 |
| `--guide ANNOT.gtf` | also write `PREFIX.guided.gtf`: the assembly plus the annotated transcripts the reads support |
| `--names ANNOT.gtf` | also write `PREFIX.final.named.gtf`: the same transcripts with the annotation's gene and transcript names |
| `--to STAGE`, `--from STAGE` | stop or start part way (`all --to assemble` = transcripts only) |
| `--bin DIR` | the folder of the program `rustle`, when it is not `target/release/` |

`tools/rustle_pipeline.sh --help` gives the short form; the header of that script lists every stage and switch.

## Worked example: differential isoform usage

The repository carries a small real data set: four PacBio libraries from ENCODE, lung and right heart atrium of two
donors, cut to the reads of a 1.5 Mb region of chromosome 2, with that region of the human genome (CHM13). The question:
which transcripts change their share of their gene's reads between lung and atrium?

One script runs everything (1 to 3 minutes):

```bash
test_data/usage_example/run.sh run/usage_example 8      # output folder, threads
```

It does the three steps of the quick start. Written out:

**1. Map each library.**

```bash
mkdir -p run/usage_example
gunzip -c test_data/usage_example/genome.fa.gz > run/usage_example/genome.fa
for s in lung_d1 lung_d2 atrium_d1 atrium_d2; do
  tools/rustle_pipeline.sh map --reads test_data/usage_example/$s.fq.gz --reads-type flnc \
    --fasta run/usage_example/genome.fa --out run/usage_example/$s
done
```

**2. Assemble the four libraries together.** Differential usage needs one transcript set for all samples.

```bash
cd run/usage_example
../../tools/rustle_pipeline.sh all --bam lung_d1.bam,lung_d2.bam,atrium_d1.bam,atrium_d2.bam \
  --samples lung_d1,lung_d2,atrium_d1,atrium_d2 --fasta genome.fa --out x
```

This gives 119 transcripts in `x.final.gtf` and the count table `x.counts.tsv`:

```
transcript_id            gene_id                  lung_d1  lung_d2  atrium_d1  atrium_d2
DN_chr2_part_178142_15   DN_chr2_part_178142_15    570.15   108.22      76.11      33.39
DN_chr2_part_178129_16   DN_chr2_part_178142_15     79.17    16.44     166.03      96.13
DN_chr2_part_177417_16   DN_chr2_part_178142_15     30.29     6.05       0.00       0.00
...
```

**3. Describe the design and test.** `design.tsv` names each sample, its condition and its BAM:

```
sample     condition  bam
lung_d1    lung       lung_d1.bam
lung_d2    lung       lung_d2.bam
atrium_d1  atrium     atrium_d1.bam
atrium_d2  atrium     atrium_d2.bam
```

```bash
../../tools/rustle_pipeline.sh usage x design.tsv usage --contrast atrium:lung
```

**Result.** `usage/transcripts.atrium_vs_lung.tsv` has one row per tested transcript. `usage_diff` is the transcript's
share of its gene's reads in atrium minus its share in lung:

```
transcript_id            gene_id                  pval      regular_FDR  usage_diff
DN_chr2_part_178129_16   DN_chr2_part_178142_15   1.3e-05   0.00034       0.41
DN_chr2_part_178142_15   DN_chr2_part_178142_15   5.1e-05   0.00063      -0.42
DN_chr2_part_382149_8    DN_chr2_part_382149_8    0.0013    0.011        -0.62
DN_chr2_part_317547_24   DN_chr2_part_382149_8    0.012     0.072         0.63
...
```

Reading the first two rows against the count table above: in lung, transcript `178142_15` holds more than half of its
gene's reads and `178129_16` about a tenth; in atrium the order is reversed. That is an isoform switch, and both donors
show it. In all, 25 transcripts in 5 genes are tested and 3 are called in 2 genes (a call is FDR <= 0.05 and a
difference of at least 0.1).

`usage/junctions.atrium_vs_lung.tsv` asks the same question one splice junction at a time, counted directly from the
reads, so it does not depend on the transcript models. Of 126 junctions, 54 sit at a splice site with two or more
alternatives and enter the usage test: 25 are called, in 12 genes.

The example shows the method end to end on real reads. Four libraries of one region are not a finding about lung and
atrium.

**Going further**

- The transcript test is the model of satuRn. `usage/transcripts.atrium_vs_lung.table.tsv` is the input table for
  satuRn, DEXSeq, DRIMSeq and edgeR themselves; `bench/dtu/standard_tools.R` runs them on it.
- Transcripts from another assembler (any GTF with `transcript_id` and `gene_id`) can go through the same counting and
  the same tests, so that only the transcript set differs.
- `--haplotypes` tests junction usage per haplotype, for libraries of one individual.

All three, with the meaning of every output column: [docs/WALKTHROUGH.md](docs/WALKTHROUGH.md).

## Gene families

Genes that exist in several near-identical copies are where read mapping is least reliable: a read from one copy aligns
equally well to its siblings, and most tools either pick one place at random or drop the read. `all` handles them in
three steps:

1. **Find the families.** Loci whose transcripts share exons are grouped into families, from the reads and the genome
   alone (with an annotation as an option).
2. **Resolve the shared reads.** A read tied between copies is assigned by the bases and junctions that tell the copies
   apart, or left unassigned when nothing does. It is never split evenly.
3. **Flag missing copies.** Reads that fit no copy of their family well point to an expressed copy the reference does
   not contain. The opt-in stage `placed` gives such reads a sequence of their own; when that works and when it does
   not, with a runnable example: [docs/FAMILIES.md](docs/FAMILIES.md), chapter "Missing copies".

Details: [docs/FAMILIES.md](docs/FAMILIES.md).

## Limits

- Developed and checked on PacBio reads. Nanopore cDNA and direct RNA run through every step, but were measured on one
  cell line only, where more transcripts came out cut short than with PacBio.
- A pooled assembly of several samples is somewhat less precise than a single sample's: expect more low-count
  transcripts.
- The transcript-level usage test with two samples a side is conservative and can make no call where other packages
  do; the script warns when that happens. Three or more samples a side have not been tested on real data.
- Linux x86-64 only.

## Documentation

| question | where |
|---|---|
| step-by-step use, differential usage, comparing with other tools, troubleshooting | [docs/WALKTHROUGH.md](docs/WALKTHROUGH.md) |
| every output file, haplotypes, multimapping reads, performance | [docs/PIPELINE.md](docs/PIPELINE.md) |
| gene families | [docs/FAMILIES.md](docs/FAMILIES.md) |
| every command of the program | `rustle --help`, `rustle COMMAND --help` |
| every environment switch | the header of `tools/rustle_pipeline.sh`; the full list: `grep -rhoE 'RUSTLE_[A-Z0-9_]+' src tools/rustle_pipeline.sh \| sort -u` |
| every study behind a default, with its outcome | [docs/NEGATIVE_RESULTS_REGISTER.md](docs/NEGATIVE_RESULTS_REGISTER.md) |
| developing: build profiles, tests, conventions | [AGENTS.md](AGENTS.md) |

Comments in the code cite working notes (`docs/LEDGER_*.md`, `docs/PREREG_*.md`, `docs/archive/...`) that are not part of
this repository, and Python scripts that became commands of `rustle` or were studies: they are at the git tag
`python-2026-12-23` (`git show python-2026-12-23:tools/NAME.py`). Since 2026-12-13 the code names the three subjects `families`, `copies` and `missing`; the notes were
written under the labels O1, O2 and O3, so a cited `LEDGER_COPIES.md` is the note `LEDGER_O2.md`.

Rustle is the software of a doctoral thesis on multi-copy gene families in great-ape long-read RNA. Questions and bug
reports: the [issue tracker](https://github.com/juanfraitu1/Rustle/issues).

## License

MIT. See [LICENSE](LICENSE).

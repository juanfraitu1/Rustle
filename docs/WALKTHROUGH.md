# From reads to differential isoform usage: a walkthrough

## Current state (2026-12-11)

- Every command on this page was run on 2026-12-10 / 11 (Linux x86-64). Sections 1-2 work from a fresh clone with
  nothing but `pixi` installed; sections 5-6 need extra tools, named there.
- The path: **reads -> alignments -> transcripts -> reads per transcript and library -> usage tests.** Two commands
  do the work (`tools/rustle_pipeline.sh`, `tools/diff_usage.py`); a bundled example runs all of it in one to three minutes.
- Developed and checked on PacBio reads. Nanopore reads run through every step; no usage result on them exists.
- What the usage tests were and were not shown to do is in section 4.4. Read it before quoting a call.

| step | command | what you get |
|---|---|---|
| 1 build | `pixi install -e full`, `cargo build --release` | binaries in `target/release/` |
| 2 map | `rustle_pipeline.sh map` | `PREFIX.bam` per library |
| 3 assemble | `rustle_pipeline.sh all --bam a.bam,b.bam,... --samples A,B,...` | one transcript set `PREFIX.final.gtf`, reads per transcript and library `PREFIX.counts.tsv` |
| 4 test | `diff_usage.py PREFIX design.tsv OUT` | per contrast: usage tests at transcript level and at junction level |
| 5 compare | `utilities sample-counts`, `gffcompare`, `bench/dtu/standard_tools.R` | the same counts and tests on another tool's transcripts; the standard R packages on Rustle's table |

## 1. Install and build

```bash
git clone https://github.com/juanfraitu1/Rustle && cd Rustle
# pixi (https://pixi.sh) is the only thing to install first. The `full` environment holds the Rust toolchain, a C
# compiler, minimap2 2.30, samtools and python3 with pysam / numpy / scipy, each at a pinned version.
pixi install -e full && pixi shell -e full       # stay in this shell for everything below
cargo build --release                            # about 4 min on 72 cores
pixi run -e full build-minimap2-gate             # optional: the gene-family stage is about 5x slower without it
```

Check (15 seconds, three transcripts expected in `run/test/s.final.gtf`):

```bash
tools/rustle_pipeline.sh all --bam test_data/synthetic_family/reads_sorted.bam --fasta test_data/synthetic_family/ref.fa --out run/test/s
```

## 2. The whole path on the bundled example (1 to 3 minutes)

`test_data/usage_example/` holds four small PacBio libraries: lung and right atrium of two donors (ENCODE
ENCSR261GOA, ENCSR986WKB, ENCSR553SVP, ENCSR435UUS), cut to the reads of one 1.5 Mb region of chromosome 2, and that
region of CHM13 as the genome.

```bash
test_data/usage_example/run.sh run/usage_example 8        # OUT_DIR, threads
```

The script is the three commands of sections 3 and 4, nothing else: read it. Expected:

| | expected |
|---|---|
| `run/usage_example/x.final.gtf` | 85 transcripts |
| `run/usage_example/x.counts.tsv` | 85 rows, four count columns |
| transcript level | 25 transcripts in 5 genes tested; 6 calls in 2 genes |
| junction level | 126 units tested; 28 calls by Fisher's test; 54 units in the usage test, 25 calls in 12 genes |

A different count means the installation differs from the one checked here (minimap2 version first). The example
shows that the chain runs; four libraries of one region are not a result about lung and atrium.

## 3. Your data, step by step

### 3.1 Map

```bash
samtools faidx genome.fa
tools/rustle_pipeline.sh map --reads s1.fastq.gz --reads-type flnc --fasta genome.fa --out run/s1 --threads 72    # -> run/s1.bam
```

| `--reads-type` | reads |
|---|---|
| `flnc` | PacBio, oriented, tail and primers removed (`isoseq refine`) |
| `ccs` | PacBio CCS reads not refined: oriented by their polyA tail first |
| `ont-cdna` | nanopore cDNA: the same orienting |
| `ont-drna` | nanopore direct RNA |

`--reads` takes FASTQ (gzipped or not) or an unaligned BAM. Use this stage, not your own minimap2 call: later stages
read the secondary alignments and the `=` / `X` CIGARs it asks for. A BAM you already have works when it was made with
`minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes` (2.30), sorted and indexed.

### 3.2 Assemble one sample (optional: to look at a library on its own)

```bash
tools/rustle_pipeline.sh all --bam run/s1.bam --fasta genome.fa --out run/one/s1 --threads 72
```

| file | content |
|---|---|
| `PREFIX.final.gtf` | **the transcripts.** Use this one |
| `PREFIX.gtf` | the assembly before the last layers (one-read models, rescued chains, extension to gene families) |
| `PREFIX.fam.copies.tsv`, `PREFIX.o2.families.tsv` | gene families and the per-family report (the tool's own subject; not needed for usage) |
| `PREFIX.hap.*` | haplotypes per gene, phased variants, usage by haplotype (section 6) |
| `PREFIX.*.log` | one log per stage; a failed stage names its log |

The run is resumable: the same command again continues after the last finished stage. `--to STAGE` / `--from STAGE`
stop or start part way (`all --to assemble` = transcripts only, without the family stages). The first run on a genome
writes a minimap2 index (12 GB for human).

With an annotation: `--guide ANNOT.gtf` also writes `PREFIX.guided.gtf` (the assembly with the annotation's
transcripts that the reads support in full); `--names ANNOT.gtf` writes `PREFIX.final.named.gtf` (the same models with
the annotation's gene and transcript names as attributes). Neither was tried in the several-sample mode of 3.3.

### 3.3 Assemble several samples together

Differential usage needs one transcript set for all libraries. Give the BAMs and a name for each:

```bash
tools/rustle_pipeline.sh all --bam run/s1.bam,run/s2.bam,run/s3.bam,run/s4.bam --samples S1,S2,S3,S4 \
  --fasta genome.fa --out run/all/x --threads 72
```

| file | content |
|---|---|
| `run/all/x.final.gtf` | the transcripts of the pooled reads |
| `run/all/x.counts.tsv` | `transcript_id`, `gene_id`, one column of reads per sample |
| `run/all/x.pooled.bam` | all libraries in one BAM (as large as the inputs together) |
| `run/all/x.samples/` | per-sample files of the family stages |

- **The counts are fractional.** A read that fits several transcripts is shared among them by an EM that also uses
  how well the read's ends fit (`utilities sample-counts --split em-ends`, the default; `--split even` = 1/k each).
  Round them for a package that wants integers (the script of 4.3 does).
- A pooled assembly is less precise than a single sample's (register row 1503): expect more low-count transcripts.
- Time on a 72-core node, human genome: two libraries of 500,000 reads each took 10 min.

## 4. Differential usage

### 4.1 Design file

Tab or space separated. `sample` = a column of the count table. The `bam` column turns the junction level on.

```
sample  condition   bam
S1      control     run/s1.bam
S2      control     run/s2.bam
S3      treated     run/s3.bam
S4      treated     run/s4.bam
```

### 4.2 Run

```bash
tools/diff_usage.py run/all/x design.tsv run/all/usage --threads 72 --contrast treated:control
```

`--contrast B:A` = condition B against A (differences are B - A); without it every pair of conditions is run. A
contrast needs at least three libraries in total. Written to `run/all/usage/`:

| file | content |
|---|---|
| `transcripts.B_vs_A.tsv` | **transcript level.** Per tested transcript: `pval`, `regular_FDR`, `empirical_FDR`, `usage_diff` (its share of the gene's reads, B - A) |
| `transcripts.B_vs_A.table.tsv` | the tested transcripts x libraries: the input for other packages (4.3) |
| `junctions.B_vs_A.tsv` | **junction level.** Per unit (an intron among the introns that share its donor or its acceptor): reads for / against per library, `psi_diff`, Fisher's test, and the usage test where a site keeps two or more units |
| `junctions.B_vs_A.table.tsv` | the same shape as the transcript table, for junctions |
| `junctions/SAMPLE.introns.tsv` | reads per intron and library (made once, reused; delete the folder after changing a BAM) |

- **Tested** = at least 5 reads in at least 2 libraries, in a gene with at least 2 such transcripts and at least 10
  reads per library.
- **A call** = FDR <= 0.05 and |difference| >= 0.1. The last line of each test prints tests, calls and genes with a call.
- The test is the model of satuRn (quasi-binomial per transcript, variance shrunk across transcripts), written out in
  `bench/dtu/usage_test.py`; it returns the package's numbers (row 2308). `empirical_FDR` is filled from 500 tests on.
- The junction level does not depend on the transcript models being right: it is counted from the reads.

### 4.3 The standard packages on the same table

Needs R with the packages, e.g. in a folder of its own: `pixi init dtu && cd dtu && pixi add bioconductor-saturn
bioconductor-drimseq bioconductor-dexseq bioconductor-edger bioconductor-isoformswitchanalyzer`.

```bash
Rscript bench/dtu/standard_tools.R dexseq run/all/usage/transcripts.treated_vs_control.table.tsv out.dexseq.tsv S1,S2 S3,S4
python3 bench/dtu/usage_test.py calls out.dexseq.tsv --fdr-col FDR
```

The first word is the package: `saturn`, `drimseq`, `dexseq`, `edger`, or `isoformswitch` (that one takes the whole
count table and the GTF: `... isoformswitch run/all/x.counts.tsv out.tsv S1,S2 S3,S4 run/all/x.final.gtf`). The two
lists are the libraries of condition A and of condition B. On the bundled example DEXSeq gives 6 calls in 2 genes.

### 4.4 What was shown, and what was not

- **Junction level, with rMATS's model** (`--rmats /path/to/rMATSexe`): on the four whole libraries 2,536 calls
  between the tissues against 43 with the labels swapped across donors (row 2309). This is the result that holds.
- **Transcript level, two libraries a side:** the own test (= satuRn) made no call on the whole libraries; on the same
  table edgeR made 71, DRIMSeq 218, DEXSeq 707 (21 with swapped labels) (row 2334). No truth exists for these, and
  whether they stay quiet between replicates of one condition was not run. Two a side is the smallest design with a
  variance; **three or more a side is untested on real data** (on planted counts the planted switches are found,
  `tools/test_diff_usage.py`).
- Fisher's test pools the libraries of a condition: it has no replicate variance and calls too much. Read it as a
  screen, not as a result.
- Not there: covariates and paired designs in the own test (the R packages take them), more than two conditions in
  one fit, plots.

Details and numbers: `docs/DIFFERENTIAL_USAGE.md`.

## 5. Comparing with other tools

**The same counting and the same tests on another assembler's transcripts.** Anything that writes a GTF with
`transcript_id` and `gene_id` can go through the same two steps, so that only the transcript set differs. Checked
with StringTie 3 on the bundled example (82 transcripts, 17 tested, 6 calls in 2 genes):

```bash
stringtie -L -p 8 -o run/all/other.gtf run/all/x.pooled.bam                                # or any other tool
target/release/utilities sample-counts --gtf run/all/other.gtf --bam run/s1.bam,run/s2.bam,run/s3.bam,run/s4.bam \
  --samples S1,S2,S3,S4 --out run/all/other.counts.tsv
ln -s x.molecules.tsv run/all/other.molecules.tsv; ln -s x.molecules.tsv.asbin run/all/other.molecules.tsv.asbin   # junction level
tools/diff_usage.py run/all/other design.tsv run/all/usage_other --threads 72
```

`diff_usage.py PREFIX` reads `PREFIX.counts.tsv` and `PREFIX.final.gtf` or `PREFIX.gtf`. The junction tables are the
same for every transcript set (they come from the reads); only the gene a junction is listed under changes.

**Another tool's own counts** (Oarfish, bambu, IsoQuant): bring them to the shape of `transcripts.*.table.tsv`
(`transcript_id`, `gene_id`, one column per library) and run `bench/dtu/usage_test.py` or `standard_tools.R` on it.

**The transcript sets against each other, or against an annotation:**

```bash
gffcompare -r annotation.gtf -o cmp run/all/x.final.gtf run/all/other.gtf      # cmp.stats: intron-chain sensitivity and precision
```

`stringtie` and `gffcompare` are in the `bench` environment of this repository (`pixi install -e bench`). Recorded
comparisons of this assembler with StringTie, FLAIR, IsoQuant and bambu, and how each was run:
`docs/PREREG_assembly_compare_2026-11-20.md`, `docs/PREREG_wtc11_compare_2026-11-21.md`.

## 6. Usage by haplotype within one sample

A single-sample run with `--fasta` also splits the reads of each single-copy gene into the gene's two haplotypes and
tests isoform use and junction use between them (stage `haplotypes`, part of `all`):

| file | content |
|---|---|
| `PREFIX.hap.genes.tsv`, `PREFIX.hap.junctions.tsv` | isoform use and junction use by haplotype, with tests |
| `PREFIX.hap.vcf` | the phased substitutions behind the split; trust the rows with FILTER `PASS` |
| `PREFIX.hap.gtf`, `PREFIX.hap.fa` | a transcript per haplotype |

Stage `hapcompare` compares two samples on these. Both, with their evidence and limits: `docs/HAPLOTYPES.md`.

## 7. When something fails

| message or symptom | cause |
|---|---|
| `no binaries in DIR` | `cargo build --release` was not run, or the binaries are elsewhere: add `--bin DIR` |
| `no minimap2 on PATH`, or other numbers than section 2 | run inside `pixi shell -e full` (minimap2 2.30 is pinned there) |
| no `.fai` / no `.bai` | `samtools faidx genome.fa`; `samtools index reads.bam` |
| a stage `FAILED (see PREFIX.x.log)` | read that log; fix; run the same command again, it resumes |
| `sample X is not a column of the count table` | the names in `design.tsv` must be those given to `--samples` |
| `haplotypes needs pysam, scipy and numpy` | run inside the pixi environment, or point `RUSTLE_PYTHON` at a python that has them |

## 8. Where to read more

| question | document |
|---|---|
| every stage, switch and product | the header of `tools/rustle_pipeline.sh`; `tools/rustle_pipeline.sh --help` |
| the usage tests: models, numbers, limits | `docs/DIFFERENTIAL_USAGE.md` |
| how the counts were checked | `docs/PREREG_counts_em_2026-12-10.md` |
| nanopore reads | `docs/STEP0_read_types_2026-11-26.md` |
| speed and memory | `docs/PERFORMANCE.md` |
| haplotypes and phased variants | `docs/HAPLOTYPES.md` |
| what the tool is for (multi-copy gene families) | `README.md`, `docs/THESIS_OBJECTIVES.md` |
| every tested and refuted idea | `docs/NEGATIVE_RESULTS_REGISTER.md` |

# From reads to differential isoform usage: a walkthrough

## Current state (2026-12-11)

- Every command on this page was run on 2026-12-10 / 11 (Linux x86-64). Sections 1-2 work from a fresh clone with
  nothing but `pixi` installed; sections 5-6 need extra tools, named there.
- The path: **reads -> alignments -> transcripts -> reads per transcript and library -> usage tests.** Two commands
  do the work (`tools/rustle_pipeline.sh`, its stage `usage`); a bundled example runs all of it in one to three minutes.
- Developed and checked on PacBio reads. Nanopore reads run through every step; the one usage result on them is
  row 2345 (appendix, closing statement).
- What the usage tests were and were not shown to do is in section 4.4. Read it before quoting a call.

| step | command | what you get |
|---|---|---|
| 1 build | `pixi install -e full`, `cargo build --release` | binaries in `target/release/` |
| 2 map | `rustle_pipeline.sh map` | `PREFIX.bam` per library |
| 3 assemble | `rustle_pipeline.sh all --bam a.bam,b.bam,... --samples A,B,...` | one transcript set `PREFIX.final.gtf`, reads per transcript and library `PREFIX.counts.tsv` |
| 4 test | `usage PREFIX design.tsv OUT` | per contrast: usage tests at transcript level and at junction level |
| 5 compare | `rustle sample-counts`, `gffcompare`, `bench/dtu/standard_tools.R` | the same counts and tests on another tool's transcripts; the standard R packages on Rustle's table |

## 1. Install and build

```bash
git clone https://github.com/juanfraitu1/Rustle && cd Rustle
# pixi (https://pixi.sh) is the only thing to install first. The `full` environment holds the Rust toolchain, a C
# compiler and minimap2 2.30, each at a pinned version.
pixi install -e full && pixi shell -e full       # stay in this shell for everything below
cargo build --release                            # about 2 min on 72 cores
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
| `run/usage_example/x.final.gtf` | 119 transcripts (with the defaults of row 2707, 2027-01-02) |
| `run/usage_example/x.counts.tsv` | 119 rows, four count columns |
| transcript level | 25 transcripts in 5 genes tested; 3 calls in 2 genes |
| junction level | 126 units tested; 28 calls by Fisher's test; 54 units in the usage test, 25 calls in 12 genes |

A different count means the installation differs from the one checked here (minimap2 version first). The example
shows that the chain runs; four libraries of one region are not a result about lung and atrium.

## 3. Your data, step by step

### 3.1 Map

```bash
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
`minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 --secondary=yes` (2.30), sorted and indexed. `-p 0.8` is the default
since 2026-12-21 (before: 0.1, which also works): it keeps the near-tied secondary alignments the later stages use
(99.4-99.8 % of those within 10 of a read's best score) in half the file; `RUSTLE_MAP_P=0.1` gives the old mapping.

### 3.2 Assemble one sample (optional: to look at a library on its own)

```bash
tools/rustle_pipeline.sh all --bam run/s1.bam --fasta genome.fa --out run/one/s1 --threads 72
```

| file | content |
|---|---|
| `PREFIX.final.gtf` | **the transcripts.** Use this one |
| `PREFIX.gtf` | the assembly before the last layers (one-read models, rescued chains, extension to gene families) |
| `PREFIX.fam.copies.tsv`, `PREFIX.copies.families.tsv` | gene families and the per-family report (the tool's own subject; not needed for usage) |
| `PREFIX.hap.*` | haplotypes per gene, phased variants, usage by haplotype (section 6) |
| `PREFIX.*.log` | one log per stage; a failed stage names its log |

The run is resumable: the same command again continues after the last finished stage. `--to STAGE` / `--from STAGE`
stop or start part way (`all --to assemble` = transcripts only, without the family stages). The first run on a genome
writes a minimap2 index (12 GB for human).

With an annotation: `--guide ANNOT.gtf` also writes `PREFIX.guided.gtf` (the assembly with the annotation's
transcripts that the reads support in full); `--names ANNOT.gtf` writes `PREFIX.final.named.gtf` (the same models with
the annotation's gene and transcript names as attributes). Neither was tried in the several-sample mode of 3.3.

**Genes without introns.** A single-exon transcript passes three rules a spliced one does not: a support floor (the
0.82 quantile of the run's multi-exon read support, 12 to 15 reads on a deep library), the overlap rule (dropped when it
touches an exon of a spliced transcript on either strand, or the intron span of one on its own strand) and the
internal-priming rule. On two human samples an annotated intronless gene or processed pseudogene with 10 or more
unspliced reads gets a transcript in 0.18 to 0.38 of cases, a spliced gene at that depth in 0.48 to 0.96; the overlap rule
is the cause in two thirds. Four arms that loosen it were tested and none is a candidate (register row 2378): the
share of such genes with a transcript rose by at most 0.021 on the human samples and 0.070 on a gorilla sample (bar
0.10); the added single-exon models lie mostly inside other genes (0.06 to 0.10 of them on an annotated single-exon
gene on the human samples, bar 0.30); and three of the four arms lower whole-sample precision by 0.008 to 0.019 on
the human samples (bar 0.002). Spliced transcripts and the SIRV spike-ins did not change. The switches stay opt-in:
`RUSTLE_ASSEMBLE_ARGS="--polish-mono-overlap-ratio 2"` or `--polish-mono-spare`. An expressed
intronless gene missing from `PREFIX.final.gtf` is therefore not evidence that it is silent.

Since 2026-12-22 (row 2603) a further step, on by default, finds more of them: single-exon models of `PREFIX.final.gtf` also come from
3 or more unspliced reads that start and end together; the figures above are from before it. On nine ape libraries the
share of expressed single-exon genes with a model rose from 0.09-0.37 to 0.21-0.67 (StringTie 0.24-0.47, FLAIR
0.30-0.74); it stays under StringTie on one of them. Spliced transcripts do not change. Most of the added models match no
annotation, and transcript-level precision falls by 0.2 to 1.6 points. `RUSTLE_FINAL_END_LAYERS=none` turns it off. Rule,
table and limits: "Single-exon models from end clusters" in `docs/PIPELINE.md`.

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
  how well the read's ends fit (`rustle sample-counts --split em-ends`, the default; `--split even` = 1/k each).
  Round them for a package that wants integers (the script of 4.3 does).
- A pooled assembly is less precise than a single sample's (register row 1503): expect more low-count transcripts.
- Time on a 72-core node, human genome: two libraries of 500,000 reads each took 10 min.

## 4. Differential usage

### 4.1 Design file

Tab or space separated. `sample` = a column of the count table. The `bam` column turns the junction level on. More
columns after it are covariates (e.g. `donor` for a paired design; section 4.5).

```
sample  condition   bam
S1      control     run/s1.bam
S2      control     run/s2.bam
S3      treated     run/s3.bam
S4      treated     run/s4.bam
```

### 4.2 Run

```bash
tools/rustle_pipeline.sh usage run/all/x design.tsv run/all/usage --threads 72 --contrast treated:control
```

`--contrast B:A` = condition B against A (differences are B - A); without it every pair of conditions is run. A
contrast needs at least three libraries in total. Written to `run/all/usage/`:

| file | content |
|---|---|
| `transcripts.B_vs_A.tsv` | **transcript level.** Per tested transcript: `pval`, `regular_FDR`, `empirical_FDR`, `usage_diff` (its share of the gene's reads, B - A), `shares_reads_with` (a label, below) |
| `transcripts.B_vs_A.table.tsv` | the tested transcripts x libraries: the input for other packages (4.3) |
| `junctions.B_vs_A.tsv` | **junction level.** Per unit (an intron among the introns that share its donor or its acceptor): reads for / against per library, `psi_diff`, Fisher's test, and the usage test where a site keeps two or more units |
| `junctions.B_vs_A.table.tsv` | the same shape as the transcript table, for junctions |
| `junctions/SAMPLE.introns.tsv` | reads per intron and library (made once, reused while newer than the BAM and the GTF) |

- **Tested** = at least 5 reads in at least 2 libraries, in a gene with at least 2 such transcripts and at least 10
  reads per library.
- **A call** = FDR <= 0.05 and |difference| >= 0.1. The last line of each test prints tests, calls and genes with a call.
- The test is the model of satuRn (quasi-binomial per transcript, variance shrunk across transcripts), written out in
  `src/usage/stats.rs`; it returns the package's numbers (row 2308). `empirical_FDR` is filled from 500 tests on.
- The junction level does not depend on the transcript models being right: it is counted from the reads.
- **A warning instead of silence.** When ten or more genes pass plain FDR and the transcript test keeps calls in less
  than a quarter of them, or in none (rows 2342, 2679), the log says so and `transcripts.B_vs_A.tsv.warning` is written
  (`--no-warn` turns it off). It means: read the `regular_FDR` column before concluding that the other genes do not
  switch. It is not a call.
- **`shares_reads_with`** names, on a call, the other genes that have a call too and that at least 0.2 of this gene's
  reads fit equally well (`PREFIX.counts.shared.tsv`); `.` = none. A switch in one of two near-identical genes can show
  as a call in the other, so look at both. It removes nothing. On planted genes with a near-identical paralog a third of
  the labelled calls were false and 2 % of the others with `regular_FDR`; it does not see reads mapped to the wrong gene
  outright (row 2672). Transcript level only.
- **Per haplotype (opt-in, one individual only).** `--haplotypes` phases each library, matches the two haplotypes
  across libraries and tests junction usage per haplotype -> `haplotypes.B_vs_A.tsv`. It warns when the libraries do
  not look like one individual; across different people the result has no meaning (rows 2343, 2350).

### 4.3 The standard packages on the same table

Needs R with the packages, e.g. in a folder of its own: `pixi init dtu && cd dtu && pixi add bioconductor-saturn
bioconductor-drimseq bioconductor-dexseq bioconductor-edger bioconductor-isoformswitchanalyzer`.

```bash
Rscript bench/dtu/standard_tools.R dexseq run/all/usage/transcripts.treated_vs_control.table.tsv out.dexseq.tsv S1,S2 S3,S4
target/release/rustle usage calls out.dexseq.tsv --fdr-col FDR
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
  variance. **Three or more a side on real data** was tested on sequin spike-ins between cell lines (rows 2345,
  2377): the call is silent or nearly so there; read the appendix's reading rule before using it. On planted counts
  the planted switches are found (`tests/usage.rs`).
- Fisher's test pools the libraries of a condition: it has no replicate variance and calls too much. Read it as a
  screen, not as a result.
- Covariates and paired designs, more than two conditions in one fit, a gene-level summary, leafcutter input and
  plots: since 2026-12-15 in stage `usage` (section 4.5); nothing of them is checked against truth.

### 4.5 Covariates, paired designs, > 2 conditions, gene level, leafcutter, plots (2026-12-15)

Stage `usage` does these by itself:

- **Covariates / paired designs:** add columns to the design, after `bam` when there is one:
  `sample condition bam donor`. Numbers enter as numbers, anything else as categories. Every usage test of the run
  (transcripts, junction sites, haplotypes) is then `rustle usage glm` on `OUT_DIR/design.model.tsv`, same columns.
- **More than two conditions:** besides the pairwise contrasts, `transcripts.joint.tsv` tests every condition at once
  (F-test on all libraries; no empirical null there, read `regular_FDR`; `usage_diff` = largest minus smallest mean
  usage).
- **Gene level:** `transcripts.B_vs_A.genes.tsv` (Simes over a gene's transcripts, BH over genes, the top transcript).
- **leafcutter:** with the bam column, `leafcutter_perind_numers.counts.gz` + `leafcutter_groups.txt` for `leafcutter_ds.R`.
- **Plots:** `transcripts.B_vs_A.volcano.svg` (`--no-plots` = none). One gene's usage per library:
  `rustle usage bars TABLE design.tsv GENE_ID out.svg`.

The steps can also be run by hand (`rustle usage --help`):

```bash
X=OUT_DIR/transcripts.atrium_vs_lung; R=target/release/rustle
$R usage prep  run/all/x.counts.tsv $X.table.tsv --samples L1,L2,A1,A2                # the tested transcripts
$R usage test  $X.table.tsv $X.tsv --a L1,L2 --b A1,A2 --warn                         # two groups
$R usage glm   $X.table.tsv design.tsv $X.glm.tsv --contrast atrium:lung --warn       # with covariates
$R usage glm   $X.table.tsv design.tsv $X.joint.tsv --joint
$R usage gene  $X.glm.tsv $X.genes.tsv [--p-col empirical_pval]
$R usage calls $X.tsv [--fdr-col regular_FDR]
$R usage leafcutter OUT_DIR/lc A=OUT_DIR/junctions/A.introns.tsv B=... --design design.tsv
$R usage volcano $X.glm.tsv volcano.svg
```

What is known about them:
- `glm` is the own test (section 4.2) with a design matrix: on two conditions with no covariate it gives the same
  numbers as `usage test`, byte for byte on the four ENCODE libraries (8,728 transcripts).
- Paired by donor on those four libraries (2 v 2, one residual df): no call from the empirical null, 470 units at plain
  FDR, 0 with the labels swapped across donors. This is a read with no bar set beforehand, not a result. Nothing here
  was checked against truth on real data.
- `leafcutter` clusters introns that share a donor or an acceptor on one strand and rounds counts split between tied
  places. Row names use the first and last intron base (1-based); leafcutter's own clustering uses different offsets,
  so check them before you join to its exon files.

- **Planted switches with known truth** (rows 2337-2351): which unit and test to use, the test's zero-call hole and
  its warning, per-haplotype units (`--haplotypes`, one individual): the appendix, "Which unit and which test".

Details and numbers: the appendix at the end of this page.

## 5. Comparing with other tools

**The same counting and the same tests on another assembler's transcripts.** Anything that writes a GTF with
`transcript_id` and `gene_id` can go through the same two steps, so that only the transcript set differs. Checked
with StringTie 3 on the bundled example (82 transcripts, 17 tested, 6 calls in 2 genes):

```bash
stringtie -L -p 8 -o run/all/other.gtf run/all/x.pooled.bam                                # or any other tool
target/release/utilities sample-counts --gtf run/all/other.gtf --bam run/s1.bam,run/s2.bam,run/s3.bam,run/s4.bam \
  --samples S1,S2,S3,S4 --share-ties --shared run/all/other.counts.shared.tsv --out run/all/other.counts.tsv
ln -s x.molecules.tsv run/all/other.molecules.tsv; ln -s x.molecules.tsv.asbin run/all/other.molecules.tsv.asbin   # junction level
tools/rustle_pipeline.sh usage run/all/other design.tsv run/all/usage_other --threads 72
```

`usage PREFIX` reads `PREFIX.counts.tsv` and `PREFIX.final.gtf` or `PREFIX.gtf`. The junction tables are the
same for every transcript set (they come from the reads); only the gene a junction is listed under changes.

**Another tool's own counts** (Oarfish, bambu, IsoQuant): bring them to the shape of `transcripts.*.table.tsv`
(`transcript_id`, `gene_id`, one column per library) and run `rustle usage prep` / `test` or `standard_tools.R` on it.

**The transcript sets against each other, or against an annotation:**

```bash
gffcompare -r annotation.gtf -o cmp run/all/x.final.gtf run/all/other.gtf      # cmp.stats: intron-chain sensitivity and precision
```

`stringtie` and `gffcompare` are in the `bench` environment of this repository (`pixi install -e bench`). Recorded
comparisons of this assembler with StringTie, FLAIR, IsoQuant and bambu: rows 1838 and 1862 of
`docs/NEGATIVE_RESULTS_REGISTER.md`.

## 6. Usage by haplotype within one sample

A single-sample run with `--fasta` also splits the reads of each single-copy gene into the gene's two haplotypes and
tests isoform use and junction use between them (stage `haplotypes`, part of `all`):

| file | content |
|---|---|
| `PREFIX.hap.genes.tsv`, `PREFIX.hap.junctions.tsv` | isoform use and junction use by haplotype, with tests |
| `PREFIX.hap.vcf` | the phased substitutions behind the split; trust the rows with FILTER `PASS` |
| `PREFIX.hap.gtf`, `PREFIX.hap.fa` | a transcript per haplotype |

Stage `hapcompare` compares two samples on these. Both, with their evidence and limits: `docs/PIPELINE.md`, chapter 3.

## 7. Splicing differences between two species (opt-in)

Stage `xlift` moves an assembly onto another species' genome, with no annotation, and compares it junction by junction
with that species' own assembly. `test_data/xlift_example/run.sh run/xlift_example` runs it on two small synthetic
genomes in seconds and must print the one planted difference.

```bash
tools/rustle_pipeline.sh xlift --fasta A.fa --out A_PREFIX --target B.fa \
    --target-gtf B_PREFIX.final.gtf --target-bam B.bam --boundary
```

`A_PREFIX.xlift.xcmp.junctions.tsv` has one row per junction of A, with a `status`:

| status | meaning |
|---|---|
| `shared` | B's assembly uses the junction |
| `lacks` | B has the splice site and enough reads on the gene to expect at least 8, and no B read carries the junction |
| `dropped`, `weak`, `shifted` | B's assembly lacks it but B's reads carry it (`--target-bam`): a filter loss, not a difference |
| `moved` | the lift put the exon boundary a few bases off (`--boundary`): an artifact, about 1 `lacks` call in 20 |
| `not_judged`, `no_site` | too few reads in B to say, or no GT / GC .. AG at the place |

Read `lacks` as a splicing difference only with both switches on, and only for junctions the source clearly uses (at
least 10 reads and 20 % of the gene's reads). On four ape pairs that leaves 96 to 228 junctions per pair; 62 to 75 % of
those that can be checked repeat in a second tissue, and a weaker splice site explains 29 to 40 % (registers 2536,
2544, 2547, 2548). What does not work: using the lifted assembly as a `--guide`, a read-share test on one library per
species, and gene families (the lift places a gene once).

## 8. When something fails

| message or symptom | cause |
|---|---|
| `no binaries in DIR` | `cargo build --release` was not run, or the binaries are elsewhere: add `--bin DIR` |
| `no minimap2 on PATH`, or other numbers than section 2 | run inside `pixi shell -e full` (minimap2 2.30 is pinned there) |
| no `.fai` / no `.bai` | `map`, `assemble` and `all` make a missing one beside the file; if that folder is read-only, copy the file or make it yourself: `target/release/rustle fasta-index genome.fa`, `target/release/rustle bam-index reads.bam` |
| `another run is writing PREFIX.*` | a run on the same `--out` has not ended; wait, or name another prefix |
| `minimap2 was killed, most likely for memory: once more on N threads` | a deep library on a node with little memory (seen at 40 GB of BAM on 250 GB): the run goes on by itself and its products are complete. Slurm may still list the job as OUT_OF_MEMORY although it ended with exit 0. If the second try is killed too, run the stage `copies` again on a larger node |
| a stage `FAILED (see PREFIX.x.log)` | read that log; fix; run the same command again, it resumes |
| `sample X is not a column of the count table` | the names in `design.tsv` must be those given to `--samples` |

## 9. Where to read more

| question | document |
|---|---|
| every stage, switch and product | the header of `tools/rustle_pipeline.sh`; `tools/rustle_pipeline.sh --help` |
| the usage tests: models, numbers, limits | the appendix below |
| how the counts were checked; nanopore reads | rows 2325 and 1973 of `docs/NEGATIVE_RESULTS_REGISTER.md` |
| speed and memory, datasets, every product of the pipeline | `docs/PIPELINE.md` |
| what the tool is for (multi-copy gene families) | `README.md`, `docs/FAMILIES.md` |
| every tested and refuted idea | `docs/NEGATIVE_RESULTS_REGISTER.md` |

---

<!-- appendix: formerly docs/DIFFERENTIAL_USAGE.md -->

## Appendix. The usage tests in detail (formerly `docs/DIFFERENTIAL_USAGE.md`)

### Current state (2026-12-10)
One call takes a multi-sample run and a design file to result tables at transcript and junction level
(stage `usage`, `rustle usage`; register row 2334). Nothing in it is a pipeline default.

| Step of the analysis | Module | State |
|---|---|---|
| One transcript set for all samples | `rustle_pipeline.sh all --bam a.bam,b.bam --samples A,B` (pooled assembly) | default product |
| Reads per transcript and sample | `rustle sample-counts` -> `PREFIX.counts.tsv` (EM with the fit of the read's ends, row 2325; tied reads shared equally, row 2669) | default product |
| Reads per junction and sample | `rustle psi-bunches --introns`, with the range tied reads allow | run by the front-end, once per library |
| Design, contrasts, the chain | `rustle usage` | row 2334 |
| Which units are tested | `rustle usage prep` (>= 5 reads in >= 2 libraries, >= 2 transcripts, >= 10 reads per library) | there |
| Test with replicate variance | `rustle usage test`: satuRn's model written out, the package's numbers (row 2308); on transcripts and on junction units | there, two conditions per contrast |
| rMATS's model at junctions | `src/usage/junctions.rs`, calls the rMATS program when `--rmats` names it | optional; the model is not written out here |
| The standard packages | `bench/dtu/standard_tools.R`: satuRn, DRIMSeq, DEXSeq, edgeR diffSplice, IsoformSwitchAnalyzeR on the same table | checked, row 2334 |

**Can the analysis be done with Rustle alone?** The chain is complete and runs without R: tables, filter, a
replicate-aware test, calls. Its limit is the test, not a missing module: it is satuRn's, and with two libraries a side
it made no call on tissue data (rows 2308, 2323, 2334). On planted counts with three libraries a side it finds the
planted switches (`tests/usage.rs`). On real data with three or more a side: rows 2345 and 2377 in the
closing statement below (sequin spike-ins between cell lines; the call found none of 9 and 1 of 6 testable genes).

**Is it ready for the standard tools?** Yes for the five packages above: each read the tables as written (row 2334).
The junction-level result that holds on real data (2,536 tissue calls against 43 on swapped labels, row 2309) comes
from rMATS's model, a called program.

**Which unit and which test (rows 2337-2351, 2026-12-11; a recommendation, no default was changed).** Use the
transcript table with the front-end's own test (satuRn's model with its empirical-null step): on planted switches
transcripts found more than junction sites or the branch points of the locus graph under every test, and this test
made no call on any real replicate split or swapped-label contrast and few false calls on planted null genes
(14 fresh planted sets of rows 2338, 2342, 2349: at three libraries a side no call at all on two sets and recall
0.12-0.74 on the other twelve; 0-0.15 at two a side; false share at most 0.085, above 0.05 on two sets). Its hole: when many units truly differ the empirical step returns few or no
calls (none in 4 of 12 fresh planted cases). The front-end says so in the log and in `RESULT.tsv.warning` when
calls are left in less than a quarter of the ten or more genes that pass plain FDR (row 2679; before, only when no call was left);
then read `regular_FDR`. The warning is a pointer, not a result. A fixed fallback (plain FDR at 0.01 in that case) was tested and is not
offered: it stayed clean but recovered a fraction of what plain FDR 0.05 finds and nothing in one case (row 2342).
Switching to plain FDR automatically when 1 % of the units pass it is not offered either: it recovered the losses but
its false share went above 0.05 on a third of the fresh cases (row 2349). Plain FDR is a column to read, not a call.
Add the junction table when the event matters more than the isoform. Comparing the two conditions' graphs edge by
edge is not usable on real libraries. For copies of a family the transcript table gives better counts than the
family graph. When all libraries come from ONE individual, `--haplotypes` (opt-in) tests junction usage per phased
haplotype: it found 0.14-0.16 of switches carried by one haplotype where the transcript table found none, stayed
quiet on replicate splits and swapped labels, and matched haplotypes across libraries without error on planted reads
(row 2343); across different people the matching is not meaningful, and the table step warns when the libraries do
not look like one individual (row 2350). Between species, matching junctions on an
ortholog graph and lifting them with sequence windows gave the same intron for all 21,409 junctions scored by both
(row 2344): no graph is needed for single-copy genes.

### How to run
```bash
# 1. one transcript set and the count table
tools/rustle_pipeline.sh all --bam s1.bam,s2.bam,s3.bam,s4.bam --samples S1,S2,S3,S4 --fasta genome.fa --out run/x --threads 72

# 2. design.tsv (tab or space separated; the bam column turns the junction level on)
#      sample  condition   bam
#      S1      progenitor  s1.bam
#      S2      progenitor  s2.bam
#      S3      neuron      s3.bam
#      S4      neuron      s4.bam

# 3. tables and tests; --contrast B:A = B against A, default every pair of conditions
tools/rustle_pipeline.sh usage run/x design.tsv run/usage --threads 72 [--contrast neuron:progenitor] [--rmats /path/to/rMATSexe]
```
Needs the program only. Written to `run/usage/`:

| File | Content |
|---|---|
| `transcripts.B_vs_A.table.tsv` | tested transcripts x libraries (`transcript_id`, `gene_id`, counts): the table the packages take |
| `transcripts.B_vs_A.tsv` | per transcript: `pval`, `regular_FDR`, `empirical_FDR`, `usage_diff` (B - A) |
| `junctions.B_vs_A.table.tsv` | the same shape for junctions: unit = intron at a splice site, "gene" = the site |
| `junctions.B_vs_A.tsv` | per unit: gene, counts, `psi_diff`, Fisher, rMATS (with `--rmats`), and the usage test for sites that keep >= 2 units |
| `junctions/SAMPLE.introns.tsv`, `.psi.tsv` | reads per intron and library; made once and reused while newer than the BAM and the GTF |

A call = FDR <= 0.05 and |difference| >= 0.1. The log line of each test gives tests, calls and genes with a call.
A contrast needs at least three libraries; one against one is refused.

The standard packages, on the same table (R with the packages installed, e.g. `pixi add bioconductor-saturn
bioconductor-drimseq bioconductor-dexseq bioconductor-isoformswitchanalyzer` in a folder of its own):
```bash
Rscript bench/dtu/standard_tools.R dexseq  run/usage/transcripts.B_vs_A.table.tsv out.dexseq.tsv S1,S2 S3,S4
Rscript bench/dtu/standard_tools.R saturn  run/usage/junctions.B_vs_A.table.tsv   out.jx.tsv     S1,S2 S3,S4
Rscript bench/dtu/standard_tools.R isoformswitch run/x.counts.tsv out.isa.tsv S1,S2 S3,S4 run/x.final.gtf
target/release/rustle usage calls out.dexseq.tsv --fdr-col FDR
```
The counts are fractional (EM); the script rounds them for DEXSeq.

### What row 2334 measured (four ENCODE libraries, two donors x lung / right atrium, 8,728 transcripts tested)
| Test on the same table | Calls, lung v atrium | Calls, swapped labels | Rows with a p-value |
|---|---|---|---|
| own test = satuRn 1.18.0 | 0 | 0 | all |
| edgeR 4.8.2 diffSplice | 71 (55 genes) | 0 | all |
| DRIMSeq 1.38.0 | 218 (133 genes) | 0 | 0.941 (tissue), 0.994 (swapped) |
| DEXSeq 1.56.0 | 707 (383 genes) | 21 (0.0024) | all |
| IsoformSwitchAnalyzeR 2.12.0 (its satuRn test) | 0 of 1,642 after its own filter | not run | all |

These call counts are a read, not a result: no bar was set on them, there is no truth for the tissue difference, and
two donors a side is the smallest design with a variance. Whether the calls of edgeR, DRIMSeq and DEXSeq stay quiet
between replicates of one condition (the check the plain-FDR rule of row 2308 failed) has not been run.
The front-end changed no number: 69,509 junction units, 2,536 / 43 rMATS calls, 16,956 units in the usage test, as in
rows 2309 and 2323; junction dumps byte-identical.

### What rows 2337-2351 measured (planted switches with known truth; the script, `tools/graph_usage.py`, is in the history before 2026-12-24)
Six libraries, three a side, drawn from one mapped pool of planted reads on the pooled ENCODE assembly; 300 of 1,500
genes switched; a gene is called when one of its units is. Details and bars: `PREREG_graph_usage_2026-12-10.md`,
`PREREG_usage_followup_2026-12-11.md`,
`PREREG_usage_candidates_2026-12-11.md`, `PREREG_usage_autonull_2026-12-11.md` (local notes, not in the repository).

| Row | Question | Result |
|---|---|---|
| 2337 | Is the locus graph a better unit than transcripts or junction sites? | No. Recall with the front-end's test: transcripts 0.33 / 0.20, junction sites 0.28 / 0.09, branch points of the graph 0.25 / 0.16. Graph against graph by presence: 0. On one genome the locus graph is the splice graph (20 of 20 loci checked against `vg rna`) |
| 2338 | Which test? | Fresh sets, recall (false share) at 3 v 3: front-end's test 0.31-0.34 (<= 0.01), plain FDR 0.44-0.51 (0.04-0.06), DEXSeq 0.41-0.45 (0.05), DRIMSeq 0.49-0.50 (0.06), edgeR diffSplice 0. At 2 v 2: 0.11-0.15, 0.31-0.36 (0.05-0.09), 0.18-0.47 (0.02-0.24), 0.30-0.33 (0.05-0.07), 0. On the WTC11 replicate split r1 + r3 v r2 plain FDR, DEXSeq and DRIMSeq call 0.0054-0.0085 of the tests (bar 0.005); the front-end's test and edgeR call nothing on any real null |
| 2339 | Isoform absent in one condition; retained intron / alternative end | Presence finds 0.95-0.96 of absent-isoform switches on planted data but calls 0.041 of the edges on ENCODE swapped labels: not usable. One-sided switches (143 genes): branch points 61, junction sites 0, transcripts 93 (plain FDR) |
| 2340 | Conditions that differ in sequence | Copies: copy-share error 0.018 from the transcript table, 0.072-0.075 from the family graph; recall 0.86 v 0.61-0.67 (plain FDR). Haplotypes, opposite switches with the gene total unchanged: transcript table 0 of 300, units per phased haplotype 0.33-0.36 at false share <= 0.045 |
| 2342 | A warning and a fallback for the test's zero-call hole | Six fresh sets (5 / 20 / 33 % of genes switched, two designs), 3 v 3 and 2 v 2. The current test makes no call in 4 of 12 cases. Fallback (plain FDR 0.01 when that happens): false share <= 0.045, real nulls <= 0.0017, but recall 0.11-0.63 against 0.32-0.93 for plain FDR 0.05, and none in one case: not offered. Warning: `--warn` |
| 2343 | Per-haplotype units from the front-end (`--haplotypes`) | A switch on one haplotype, gene total moving 2/3 -> 1/2: per haplotype 0.157 / 0.143 (false share 0.02), transcript table 0.000 / 0.003 with the same test (0.163 / 0.173 against 0.210 / 0.187 under plain FDR). Haplotypes matched across six libraries: all right. WTC11 replicate splits 2 calls of 32,464 tests at most; ENCODE swapped labels 0. One individual only |
| 2344 | Different genomes: junctions matched on an ortholog graph or lifted by sequence windows | Six ape testis libraries, 211 single-copy ortholog graphs, 30 ordered pairs: same intron for 21,409 of 21,409 junctions, same 835 differential calls; 0.7 % scored by the graph only, 1.0 % by the windows only. One library per species: species and individual are confounded |
| 2349 | One rule for switching to plain FDR (when >= 1 % of the units pass it) | Six more fresh sets. Recall never below the current test and the five large losses recovered, 0 calls on every real null, but false share above 0.05 in 4 of 12 cases (up to 0.093): not offered. The current test itself reached 0.085 and 0.052 on two of these sets |
| 2350 | Is `--haplotypes` being run on one individual? | Share of genes phased in both libraries that share a phased site: 0.92-0.999 within an individual (WTC11, each ENCODE donor, planted), 0.50-0.54 across the two donors. Below 0.80 the table step prints a WARNING and writes `.warning`. Front-end end to end on three whole WTC11 libraries: 0 calls of 32,274 tests |
| 2351 | Junction table row order | Was different every run (and the gene label of an intron shared by two genes with it: 9 of 69,509 rows). Now fixed: two runs byte-identical; all other columns unchanged |

The empirical-null step made no call at all on three of the planted sets where a large share of the units differed
(rows 2339 and 2340), with the true counts as input too. On the gene set it was a cliff at the threshold (smallest
empirical FDR 0.055 while 544 units pass plain FDR), on the small copies table the fitted null swallowed the signal
(smallest 0.71).

### Closing statement (2026-12-11, rows 2307-2377)
**What can be claimed.**
- One command takes a multi-sample run and a design to usage tables at transcript and junction level; the test is
  satuRn's model and returns that package's numbers (row 2308).
- **Unit: the transcript table.** On planted switches it found more than junction sites, branch points of the locus
  graph or a graph-against-graph comparison under every test tried (row 2337).
- **Test: the front-end's own, at three or more libraries a side.** On 14 fresh planted sets (1,500 genes, 5-33 %
  switched, six libraries) it found 0.12-0.74 of the switched genes on twelve sets and nothing on two, with a false
  share of at most 0.085 (above 0.05 on two sets). It made no call on three WTC11 replicate splits and on the ENCODE
  libraries with the labels swapped across donors. Large switches and absent isoforms are found far more often than
  moderate ones (a share moving from 2/3 to 1/2: at most 0.11 of them found on any set). Six more fresh sets in row 2377: 0.15-0.86 on five,
  nothing on one, false share at most 0.015.
- **Junction level with rMATS's model** on four whole ENCODE libraries: 2,536 calls between tissues against 43 with
  swapped labels (row 2309).
- **Per phased haplotype, for libraries of one individual** (`--haplotypes`): 0.14-0.16 of switches carried by one
  haplotype where the transcript table found none; at most 2 calls in 32,464 tests on replicate splits (rows 2343, 2350).

**What cannot be claimed.**
- That the transcript-level call works on a contrast of two cell lines. Row 2345 (public nanopore cDNA reads, H1975 v
  HCC827, three libraries a side, sequin spike-ins with 28 switched and 38 unchanged genes): the front-end's call
  returned nothing in 23,046 tests and the warning fired. Read by plain FDR 0.05 the same table gives 6 of the 9
  switched sequin genes that pass the filters on Rustle's own transcripts (9 of 11 with the sequin annotation), no
  unchanged gene (1 with the annotation), every direction right; DEXSeq, DRIMSeq and edgeR agree (6-7 of 9). The
  junction table at its default call found 8 of the 10 switched genes it has a unit for and no unchanged one. So on
  such a contrast: read the junction table, and `regular_FDR` in the transcript table, as columns, not as the call
  (the reading rule below; on PacBio the junction table's default call was nearly silent as well).
  The sequin truth is small: the mixes' dose leaves 17 of 28 switched genes under the filters at 6 M reads a library
  (row 2358). The PacBio files of that study could not be used (the deep ones are raw subreads, the consensus runs
  too shallow); the PacBio test is row 2377, next.
- The same on PacBio consensus reads. Row 2377 (LongBench Kinnex, eight lung cancer cell lines, first 5 M reads
  each; five lines with sequin mix A against three with mix B; 31,637 tests): 6 of the 28 switched sequin genes
  pass the filters on Rustle's transcripts. The front-end's call found 1 of the 6, plain FDR 0.05 found 3; no
  unchanged gene was called and every direction was right (2 of 2, 6 of 6). A cap on the width of the fitted null
  (sd at most 1.1) was tested in the same row and is not a candidate: 2 of 6 here (the bar was 3); on six fresh
  planted sets its false share was more than 0.01 above the current test's twice, and at two libraries a side two
  of the sets where the test returns nothing stayed at zero.
- **Reading rule when the contrast is two cell lines or tissues and the warning fires** (rows 2342, 2345, 2349,
  2377). The call is not the result there. Read two columns, as lists to check and not as calls:
  1. `junctions.B_vs_A.tsv`, `usage_FDR` <= 0.05 and |`psi_diff`| >= 0.1, beside `usage_empirical_FDR`. On the
     nanopore sequins both columns give 8 of the 10 switched genes with a unit (row 2345). On the PacBio run the
     empirical column gives 1 of 6 and `usage_FDR` 5 of 6 (row 2377, scored afterwards): the junction table's
     empirical step can go silent too. No unchanged gene was called by either column in either run. The false
     share of `usage_FDR` at junction level was not measured on planted sets.
  2. `transcripts.B_vs_A.tsv`, `regular_FDR` <= 0.05 and |`usage_diff`| >= 0.1. On sequins: 6 of 9 and 3 of 6
     testable switched genes, no unchanged gene, every direction right (rows 2345, 2377). Measured false share
     on planted sets: above 0.05 in 4 of the 12 cases of row 2349 (highest 0.093) and 0.111 (4 of 36 calls) on one
     of the six sets of row 2377; on one WTC11 replicate split it called 0.0064 of the tests (row 2338).
  The warning also fired on one comparison of replicates (row 2342): it says where to look, not that a switch exists.
- Two libraries a side: recall 0-0.15 on planted sets; treat a result there as a screen.
- That an empty result means no switch: the test can return nothing while hundreds of units pass plain FDR; the
  front-end warns. Plain FDR is a column to read, not a call (false share up to 0.111; rows 2349, 2377).
- Per-haplotype results across different people; usage of multi-copy families between species; nanopore reads
  beyond row 2345;
  covariates, paired designs, more than two conditions in one fit.

**Closed: tested, not to be offered again.**

| Idea | Row | Why closed |
|---|---|---|
| Junction sites or the locus graph's branch points as the unit in place of transcripts | 2337 | lower recall under every test; on one genome the locus variation graph is the splice graph |
| Comparing the two conditions' graphs edge by edge (presence) | 2337, 2339 | 4 % of edges differ between swapped labels |
| Another package as the test (DEXSeq, DRIMSeq, edgeR diffSplice, plain FDR) | 2338, 2339 | DEXSeq, DRIMSeq and plain FDR went above 0.005 calls on a real replicate split; edgeR diffSplice found only isoforms absent in one condition |
| Copy counts from the family graph in place of the transcript table | 2340 | larger copy-share error, lower recall |
| A stricter plain-FDR cut when the test returns nothing | 2342 | recovers a fraction, nothing in one case |
| Switching to plain FDR automatically when many units pass it | 2349 | false share above 0.05 in a third of the cases |
| A cap on the width of the fitted null (sd at most 1.1) | 2377 | false share more than 0.01 above the current test on two planted sets; two sets at two libraries a side stay at zero; 2 of 6 sequin genes on PacBio (bar 3) |
| Matching junctions between species on a graph instead of lifting them | 2344 | identical result on all 21,409 junctions of single-copy genes |

### Limits
- Developed on PacBio reads; the multi-sample mode runs on nanopore reads (clone test of 2026-12-10). The one usage
  result on nanopore reads is row 2345 (above).
- The pooled assembly is less precise than a single sample's (row 1503); `--guide` gives annotated names, not tried here.
- Inside multi-copy families the junction calls did not depend on how tied reads are counted (row 2310, `--col`).

<!-- formerly tools/container/README.md -->
## Rustle in a container (Apptainer / Singularity)

One `.sif` file holds the pipeline and every tool it calls, so it runs on any x86-64 Linux with Apptainer or
SingularityCE, no install and no network. A frozen **bundle** holds every input of the image. With it the image can be
rebuilt even after the original download sites are gone.

### Run

```bash
apptainer run  rustle.sif all --bam x.bam --fasta genome.fa --out out/x --threads 16   # = tools/rustle_pipeline.sh all ...
apptainer exec rustle.sif rustle_pipeline.sh map --reads r.fq.gz --reads-type flnc --fasta genome.fa --out out/r
apptainer exec rustle.sif minimap2 --version                                             # any bundled tool
apptainer exec rustle.sif cat /opt/rustle/VERSION                                        # commit + uncommitted state built in
```

Your home directory and the current directory are mounted automatically. Mount other data with `--bind /data`.
`--cleanenv` keeps host variables such as PYTHONPATH and RUSTLE_* out of the container; to set a switch, use
`--env RUSTLE_X=1`.

Inside the image:
- `/opt/rustle` is the repository snapshot.
- `target/release` holds its binaries.
- `/opt/envs/{full,bench,graph}` are the pixi envs: tools, Rust and C toolchains, the opt-in bench and graph tools.
- `minimap2-gate` is built in.
- `/opt/bundle/git/sedef.git` is the SEDEF source (`SEDEF_SRC`).

The FLAIR, SQANTI3 and IsoCon comparator envs are not included.

### Docker / Podman

Docker can't run a `.sif` file. `docker_archive.sh` writes the same image as a Docker archive, and needs no Docker to
do it:

```bash
tools/container/docker_archive.sh IMAGES/rustle.sif rustle-docker.tar.gz          # on Fritz
docker load < rustle-docker.tar.gz                                                 # on the other machine (apptainer: gunzip first, then docker-archive://)
docker run --rm -v $PWD:/w -w /w rustle:<tag> all --bam x.bam --fasta g.fa --out out/x --threads 16
```

### Working on the code without rebuilding the image

```bash
apptainer exec --bind ~/Rustle rustle.sif rustle-dev ~/Rustle build                # offline cargo build -> ~/Rustle/target-container
apptainer exec --bind ~/Rustle,/data rustle.sif rustle-dev ~/Rustle all --bam ... # your live scripts + those binaries
```

### Rebuild the image after changing the code (no network needed)

```bash
sbatch -p singlenode -t 1:00:00 --wrap "tools/container/build.sh BUNDLE IMAGES app"   # a few minutes
```

`build.sh` packs the repository as it is on disk: tracked files plus new files that are not ignored, uncommitted
edits included. Each build is a new `IMAGES/rustle-<date>-<commit>[-dirty].sif`, and `IMAGES/rustle.sif` points at the newest.
`build.sh BUNDLE IMAGES all` also rebuilds `rustle-deps.sif` when `pixi.lock`, `deps.def` or the minimap2-gate patch changed.

### When dependencies change (the only step that needs the internet)

| changed | run (login node) | then |
|---|---|---|
| `pixi.lock` (a tool added or updated) | `tools/container/bundle.sh BUNDLE envs` | `build.sh BUNDLE IMAGES all` |
| `Cargo.lock` (a crate added) | `tools/container/bundle.sh BUNDLE cargo` | `build.sh BUNDLE IMAGES app` |
| first time, or the base OS layer | `tools/container/bundle.sh BUNDLE` | `build.sh BUNDLE IMAGES all` |

`build.sh` refuses to build if `pixi.lock` or `Cargo.lock` no longer matches the bundle, so a stale image can't be made
by accident.

### What to keep, so it still works if this cluster or the download sites go away

- **The image** (`rustle-*.sif`, about 2 GB) runs on its own. That is all a user of the pipeline needs.
- **The bundle** (about 2.7 GB) is everything needed to rebuild:
  - `base.sif`: AlmaLinux 9 with the system tools;
  - `env-*.sh`: self-extracting archives of every conda package in `pixi.lock`;
  - `cargo-vendor/`: every crate;
  - `git/`: minimap2 and SEDEF mirrors;
  - `MANIFEST.sha256`: checksums.

  Copy it together with the repository.
- The recipes are `tools/container/*` in this repository.
- On Fritz the workspace expires (31 Jan 2027 at last check). A copy of the bundle, the image and the recipes is in
  `$HPCVAULT/rustle_container/` (tar + sha256). An off-Fritz copy is on PSU Roar: `/storage/group/kdm16/default/jxi21/fritz/container_2026-12-18/`
  (bundle, images, recipes).
- Tested 2026-12-18 on Roar (RHEL 8.10, glibc 2.28, Apptainer 1.5.4). The shipped image ran there, and so did an image
  rebuilt from the bundle alone, with the source taken back out of the image (no git, no Fritz). Both gave products
  byte-identical to Fritz.

---

### Checking the Rustle container on another machine (about 5 minutes)

The files are on Roar (`/storage/group/kdm16/default/jxi21/fritz/container_2026-12-18/`) and on Fritz
(`~/ws/container/images/`):
- `images/rustle-docker.tar.gz` (3.0 GB): the Docker version;
- `images/rustle.sif` (2.0 GB): the Apptainer / Singularity version;
- `container/expected_usage_example.sha256`: the expected results.

Copy whichever one your machine can run, plus the `.sha256` file, for example:
`rsync -a psu:/storage/group/kdm16/default/jxi21/fritz/container_2026-12-18/{images/rustle-docker.tar.gz,container/expected_usage_example.sha256} .`

#### With Docker (or Podman: replace `docker` by `podman`)

```bash
docker load < rustle-docker.tar.gz                    # prints: Loaded image: rustle:20261218-0851-4ad7f114-dirty
mkdir -p w
docker run --rm -v "$PWD/w:/w" --entrypoint bash rustle:20261218-0851-4ad7f114-dirty \
  /opt/rustle/test_data/usage_example/run.sh /w/out 8
(cd w/out && sha256sum -c ../../expected_usage_example.sha256)      # every line should say OK
```

On a Mac with Apple silicon, add `--platform linux/amd64` to `docker run`. The image is x86-64, so it runs under
emulation and takes longer.

#### With Apptainer / Singularity

```bash
mkdir -p w
apptainer exec --containall --cleanenv --bind "$PWD/w:/w" rustle.sif bash /opt/rustle/test_data/usage_example/run.sh /w/out 8
(cd w/out && sha256sum -c ../../expected_usage_example.sha256)      # every line should say OK
```

#### What to report back

- Did it finish? The last line names the transcripts file, e.g. `transcripts: 119 in /w/out/x.final.gtf`.
- Do all 21 lines say `OK`? If any say `FAILED`, send those lines and the last 30 lines of `w/out/x.final.log`.
- The machine: OS, and `docker --version` or `apptainer --version`.
- No internet is needed for any of this. To prove it, run with networking off: add `--network none` to `docker run`.

#### Running your own data

```bash
docker run --rm -v /path/to/data:/data rustle:<tag> all --bam /data/x.bam --fasta /data/genome.fa --out /data/out/x --threads 16
apptainer run --bind /path/to/data rustle.sif all --bam /path/to/data/x.bam --fasta /path/to/data/genome.fa --out /path/to/data/out/x
```

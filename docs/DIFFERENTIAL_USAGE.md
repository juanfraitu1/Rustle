# Differential isoform usage with Rustle: what there is and how to run it

## Current state (2026-12-10)
Step by step from the clone, with a bundled example and the comparison with other tools: `docs/WALKTHROUGH.md`.

One call takes a multi-sample run and a design file to result tables at transcript and junction level
(`tools/diff_usage.py`, register row 2334). Nothing in it is a pipeline default; the driver is unchanged.

| Step of the analysis | Module | State |
|---|---|---|
| One transcript set for all samples | `rustle_pipeline.sh all --bam a.bam,b.bam --samples A,B` (pooled assembly) | default product |
| Reads per transcript and sample | `utilities sample-counts` -> `PREFIX.counts.tsv` (EM with the fit of the read's ends, row 2325) | default product |
| Reads per junction and sample | `tools/psi_bunches.py --introns`, with the range tied reads allow | run by the front-end, once per library |
| Design, contrasts, the chain | `tools/diff_usage.py` | new, row 2334 |
| Which units are tested | `bench/dtu/usage_test.py prep` (>= 5 reads in >= 2 libraries, >= 2 transcripts, >= 10 reads per library) | there |
| Test with replicate variance | `bench/dtu/usage_test.py test`: satuRn's model written out, the package's numbers (row 2308); on transcripts and on junction units | there, two conditions per contrast |
| rMATS's model at junctions | `bench/dtu/junction_test.py`, calls the rMATS program when `--rmats` names it | optional; the model is not written out here |
| The standard packages | `bench/dtu/standard_tools.R`: satuRn, DRIMSeq, DEXSeq, edgeR diffSplice, IsoformSwitchAnalyzeR on the same table | checked, row 2334 |

**Can the analysis be done with Rustle alone?** The chain is complete and runs without R: tables, filter, a
replicate-aware test, calls. Its limit is the test, not a missing module: it is satuRn's, and with two libraries a side
it made no call on tissue data (rows 2308, 2323, 2334). On planted counts with three libraries a side it finds the
planted switches (`tools/test_diff_usage.py`). On real data with three or more a side it is untested.

**Is it ready for the standard tools?** Yes for the five packages above: each read the tables as written (row 2334).
The junction-level result that holds on real data (2,536 tissue calls against 43 on swapped labels, row 2309) comes
from rMATS's model, a called program.

Not there: covariates or paired designs in the own test (the packages take a design formula; the script passes the
group only), a gene-level summary beyond "genes with a call", plots, leafcutter's input format, more than two
conditions in one fit (each contrast uses the libraries of its two conditions).

## How to run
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
tools/diff_usage.py run/x design.tsv run/usage --threads 72 [--contrast neuron:progenitor] [--rmats /path/to/rMATSexe]
```
Needs python3 with numpy, scipy and pysam (the repository's pixi environment). Written to `run/usage/`:

| File | Content |
|---|---|
| `transcripts.B_vs_A.table.tsv` | tested transcripts x libraries (`transcript_id`, `gene_id`, counts): the table the packages take |
| `transcripts.B_vs_A.tsv` | per transcript: `pval`, `regular_FDR`, `empirical_FDR`, `usage_diff` (B - A) |
| `junctions.B_vs_A.table.tsv` | the same shape for junctions: unit = intron at a splice site, "gene" = the site |
| `junctions.B_vs_A.tsv` | per unit: gene, counts, `psi_diff`, Fisher, rMATS (with `--rmats`), and the usage test for sites that keep >= 2 units |
| `junctions/SAMPLE.introns.tsv`, `.psi.tsv` | reads per intron and library; made once and reused (delete the folder after changing a BAM) |

A call = FDR <= 0.05 and |difference| >= 0.1. The log line of each test gives tests, calls and genes with a call.
A contrast needs at least three libraries; one against one is refused.

The standard packages, on the same table (R with the packages installed, e.g. `pixi add bioconductor-saturn
bioconductor-drimseq bioconductor-dexseq bioconductor-isoformswitchanalyzer` in a folder of its own):
```bash
Rscript bench/dtu/standard_tools.R dexseq  run/usage/transcripts.B_vs_A.table.tsv out.dexseq.tsv S1,S2 S3,S4
Rscript bench/dtu/standard_tools.R saturn  run/usage/junctions.B_vs_A.table.tsv   out.jx.tsv     S1,S2 S3,S4
Rscript bench/dtu/standard_tools.R isoformswitch run/x.counts.tsv out.isa.tsv S1,S2 S3,S4 run/x.final.gtf
python3 bench/dtu/usage_test.py calls out.dexseq.tsv --fdr-col FDR
```
The counts are fractional (EM); the script rounds them for DEXSeq.

## What row 2334 measured (four ENCODE libraries, two donors x lung / right atrium, 8,728 transcripts tested)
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

## Limits
- Developed on PacBio reads; the multi-sample mode runs on nanopore reads (clone test of 2026-12-10), no usage result
  on them exists.
- The pooled assembly is less precise than a single sample's (row 1503); `--guide` gives annotated names, not tried here.
- Inside multi-copy families the junction calls did not depend on how tied reads are counted (row 2310, `--col`).

# GOAL: can Rustle's products feed a differential isoform usage / differential splicing test? (written 2026-12-10 for `/goal`)

## Current state
STEPS 0-5 RUN AND REPORTED 2026-12-10 (rows 2307-2310 + 2323; results and limits in
`docs/PREREG_differential_usage_2026-12-10.md`, advisor answer N27). Junction level holds with a replicate model;
transcript level made no call at 2 v 2 (not shown); the 1/k counts fail against Oarfish. Nothing committed.
Left open (the user's call): more replicates per condition; an EM for the counts; whether the port moves out of `bench/`.
Since then: the EM is the default (row 2325); a front-end `tools/diff_usage.py` calls the scripts where they are, in
`bench/dtu/`, and the standard packages were run on its tables (row 2334, `docs/DIFFERENTIAL_USAGE.md`).

As written before the run, read from the code and the register on 2026-12-10:
- Shared transcript set + counts exist: `tools/rustle_pipeline.sh all --bam a.bam,b.bam --samples A,B` pools, assembles
  once and writes `PREFIX.counts.tsv` (`utilities sample-counts`, a read fitting k transcripts adds 1/k to each, no EM)
  and `PREFIX.copy_counts.tsv`. It is the v1 of 2026-11-02 (row 1503: pooled chain precision 20.2 v 22.0, bar failed);
  not re-run on the defaults of December.
- Junction usage exists: stage `psi` (per sample, with the range tied reads allow), stage `hapcompare` (two samples,
  Fisher + Benjamini-Hochberg; row 2214: at most 0.00026 of tests called between WTC11 replicates).
- No test with replicate variance exists. Row 2254: a count test without it called up to 0.12 of families between
  replicates. Row 2209: rMATS's model with individuals as replicates held all three bars.
- No dataset on disk has replicates in two conditions. Row 2215 names ENCODE two donors x two tissues (ENCSR261GOA,
  ENCSR553SVP, ENCSR986WKB, ENCSR435UUS; 4.2 GB). CORRECTED 2026-12-10: they were downloaded and mapped on
  2026-12-08 (row 2215, amendment 1): `reads/HSA/ENC_{a1,a2,b1,b2}.bam`. Pre-registration of this goal:
  `docs/PREREG_differential_usage_2026-12-10.md` (rows 2307-2310).

## Goal
Reach a statement the advisor can check: given replicates in two conditions, do Rustle's shared transcript set, count
table and junction usage give a differential usage result that is quiet between replicates and finds the condition?
Five steps, each pre-registered before its result is read.

**Step 0. Does the multi-sample mode still run?** Two WTC11 replicates on a two-chromosome subset with today's binary and
defaults. Done when `PREFIX.counts.tsv` exists, its counts sum to the compatible reads the log reports, and the
transcript set is compared (new v lost chains) with each sample's own run. No bar; a failure here is repaired before
step 1 and reported as a repair.

**Step 1. Are the counts usable?** The 1/k counts of `sample-counts` against an EM quantifier (Oarfish, or IsoQuant
with the same GTF as reference) on the same transcripts and BAM. Done when the row reports the correlation and the share
of transcripts whose share of their gene differs by more than 0.1, for single-copy genes and multi-copy families
separately.

**Step 2. Transcript level, with replicates.** The four ENCODE libraries, one pooled transcript set, the count table
given to one existing package (satuRn or DRIMSeq; chosen in the PREREG, not after). Two contrasts on the same table:
- tissue contrast, donors as replicates (the signal);
- swapped labels, {donor 1 tissue A, donor 2 tissue B} v the reverse (the null: tissue cancels).
Done when the row reports calls per contrast, the ratio of the two, and the null rate against its bar.

**Step 3. Junction level, same design.** `psi` tables of the four libraries into rMATS's model (as row 2209) and the
Fisher test of `hapcompare`, same two contrasts. Done when the row says which of the two stays quiet on the swapped
labels and how many transcript-level calls of step 2 have a junction-level call in the same gene.

**Step 4. Multi-copy families.** The calls of steps 2 and 3 inside multi-copy families, reported apart: how many
survive when tied reads are counted at each end of the range `psi` gives them. Done when the row gives calls kept,
calls lost and calls that appear only at one end of the range.

**Step 5. Write it up.** One entry in `docs/ADVISOR_QUESTIONS.md` (what Rustle supplies, what the outside package
supplies, what is not shown), memory updated.

## Rules
- Every step from 1 on is a register row with a PREREG document, bars and a stated prediction; failures are reported as
  failures. Check `docs/NEGATIVE_RESULTS_REGISTER.md` before each PREREG (rows 1503, 2209, 2214, 2215, 2254 at least).
- Panel first: step 2 runs on two chromosomes before the whole libraries; wall limit about 1 h 30 for the panel.
- No test without replicate variance (row 2254 is closed in that form).
- Say with every number: which libraries, which contrast, how many tests were made, and that two donors per tissue is
  the smallest design that has a variance at all.
- There is no truth for the tissue contrast. A call is a call, not a confirmed difference; the null rate is the only
  figure with a bar on it.
- Change no pipeline default, wire nothing into the driver, copy nothing to the advisor share, publish nothing. Commit
  only when the user asks.
- Stop and ask if a step needs more than one node for 6 hours, a download beyond the 4.2 GB named, or a decision below.

## Finished when
Steps 0-5 are reported with their tables, the advisor entry says what holds in words that can be checked, and memory
and the register are up to date.

## Open before starting (the user's call)
- The download of the four ENCODE libraries (4.2 GB), or another dataset with at least two replicates per condition.
- The statistics from an existing package (my recommendation, as rMATS in row 2209), or its logic ported into the
  repository, which the advisor usually prefers; porting would be a step 6 after the package is shown to work.
- Pooled assembly (v1, less precise than a single sample) or a guide GTF (`assemble --guide`) as the shared transcript
  set; the goal as written uses the pooled one.
- Whether step 4 belongs here or waits until steps 2 and 3 are read.

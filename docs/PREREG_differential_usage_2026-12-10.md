# PREREG rows 2307-2310: can Rustle's products feed a differential isoform usage / differential splicing test?

Written 2026-12-10 before any run. User `/goal` of the day: perform `docs/GOAL_differential_usage_2026-12-10.md`, with
the ENCODE libraries, a statistics package installed through pixi (its logic ported if it works) and the pooled
assembly. The bars below are my proposal; the user may move them, and then the outcome is read again against theirs.

## Current state
RUN 2026-12-10 (jobs 4595414, 4595453, 4595487, 4595489; 1.4 node-hours). Junction level HOLDS with a replicate model
(rMATS: 2,536 tissue calls against 43 on swapped labels). Transcript level: NO CALL under the registered rule, so not
judged. Rustle's 1/k counts FAIL both bars against Oarfish. The port reproduces satuRn exactly.

## Result
Pooled run of the four ENCODE libraries: 1,137 s, no repair needed, 55,264 transcripts; reads counted on a transcript
2,157,607 of 2,602,541 (a1), 2,079,388 of 2,489,878 (a2), 568,988 of 777,819 (b1), 669,008 of 767,087 (b2).

| row | claim | result | bar | outcome |
|---|---|---|---|---|
| step 0 | multi-sample mode runs at today's defaults | ran, 321 s on the panel; counts sum to the compatible reads; the pooled set holds 0.93 / 0.91 / 0.93 of each replicate's own chains (416 / 403 / 443 lost) | none | read |
| 2307 | C1 Spearman, 1/k against Oarfish | 0.783 / 0.796 / 0.788 / 0.857 | >= 0.90 each | **fails** |
| 2307 | C2 single-copy transcripts whose share differs by > 0.1 | 0.141 / 0.117 / 0.143 / 0.089 | <= 0.10 each | **fails** (three of four) |
| 2308 | D1 swapped labels, calls / tests | 0 of 10,337 | <= 0.005 | holds (empty) |
| 2308 | D2 tissue calls >= 10 x swapped | 0 against 0 | >= 50 calls to judge | **not judged** |
| 2308 | D3 WTC11 panel, two replicates v one | 0 / 0 / 0 of 2,960 | <= 0.005 each | holds |
| 2308 | P1 port against satuRn, tissue contrast | p-value Spearman 1.00000, largest ratio of p-values 1.00; calls 0 v 0 (plain FDR: 66 v 66, all shared) | >= 0.99, Jaccard >= 0.95 | Spearman holds; Jaccard has nothing to compare under the registered call |
| 2309 | J1 rMATS, swapped labels, calls / tests | 43 of 69,509 = 0.00062 | <= 0.005 | **holds** |
| 2309 | J2 rMATS, tissue calls >= 10 x swapped | 2,536 against 43 (59 x) | >= 10 x | **holds** |
| 2309 | J3 Fisher on summed counts fails the null | 350 of 69,509 = 0.00504 | > 0.005 predicted | as predicted, by a hair (8 x rMATS's 43) |
| 2310 | M1 transcripts inside families | no call | >= 30 calls to judge | not judged |
| 2310 | M1 junctions inside families, kept at the other end | 43 of 43 | >= 0.80 | **holds** |
| 2310 | M2 junctions inside families, swapped labels | 1 of 1,003 and 1 of 1,549 | <= 0.005 | holds |
| 2310 | M2 transcripts inside families | 146 and 111 tests | >= 200 tests to judge | not judged |
| 2323 | Q1 / Q2 the port on junction units (not blind) | empirical FDR: 0 calls in T, N, D of 16,956 | | Q1 holds (empty), Q2 not judged |

Beside, no bar:
- **Donor contrast:** transcripts 0 calls; junctions (rMATS) 845 of 69,509 = 0.0122, a third of the tissue rate.
- **Other end of the range:** counting tied reads adds 546 testable junction units inside families (1,003 -> 1,549) and
  11 tissue calls there; outside families 2,492 of 2,493 calls are kept. Transcript table without tied reads: 10,289
  tests against 10,337.
- **Multi-copy against single-copy in row 2307:** 0.070 / 0.057 / 0.106 / 0.094 of transcripts differ by > 0.1, not
  worse than single-copy.
- **Oarfish counts more reads** than the 1/k table in every library (2,426,938 against 2,157,602 in a1).

After the fact (not registered, no bar may be read from it):
- **Why the transcript level is empty.** satuRn's last step re-scales the p-values against a null fitted to the middle
  of the z-scores. For the tissue contrast that null has sd 1.26 (Rustle's counts), 1.49 (Oarfish's) and 1.59
  (junction units): with two libraries a side and a tissue difference in many genes, the middle of the distribution is
  already wide, and the re-scaling removes every call. With the plain Benjamini-Hochberg FDR the same test gives
  **66 tissue calls in 44 genes, 0 on swapped labels, 0 between donors**; on Oarfish's counts 87, 0, 0 (52 transcripts
  called on both tables). 42 of the 44 genes also hold a junction call of row 2309.
- **But the plain FDR is not clean on real replicates:** on the WTC11 panel it calls 19 of 2,960 = 0.0064 in the split
  that sets r2 apart (0 in the other two), above the 0.005 bar. The empirical step is what removed those.
- **Row 2323, plain FDR:** the ported test on junction units gives 901 tissue calls of 16,956, 0 on swapped labels, 0
  between donors; 891 of the 901 are also rMATS calls (rMATS calls 2,275 on the same units).
- **The one place the port and the package differ** (Oarfish table, swapped and donor contrasts, p-values up to 2.8 x
  apart): the package's fit does not converge on one gene (estimate 1.9e15); its variance then shifts the prior for
  every transcript (prior degrees of freedom 3.91 against 4.23). The port's closed form has no such case.

My predictions: C1 holds WRONG (fails); C2 fails right; multi-copy worse than single-copy WRONG; D1 right; D2 holds
WRONG (no call at all; I expected several hundred among 20,000-30,000 tests, there were 10,337); D3 fails on the r2
split WRONG under the registered call (right only under the plain FDR); J1, J2, J3 right; a third to a half of
transcript-level genes with a junction call: not readable (no transcript call; 42 of 44 after the fact); M1 transcripts
fail: not judged; M1 junctions, M2 right; row 2323 empirical collapse right, plain FDR 901 calls against my 1,500-2,500.

- **May be said:** on four libraries of two donors and two tissues, Rustle's pooled transcript set and per-library
  junction counts, given to a replicate model (rMATS's), call 2,536 junction units between lung and atrium and 43 when
  the labels are swapped; inside multi-copy families the calls do not depend on how tied reads are counted. A test
  without replicate variance calls eight times more on the swapped labels.
- **May not be said:** that differential transcript usage works (the registered test made no call; 66 calls exist only
  under a rule chosen afterwards, and that rule fails the replicate bar on one WTC11 split); that the calls are true
  differences (no truth; a call is a call); that the 1/k counts are as good as an EM's (they fail both bars); anything
  about power beyond a 2 v 2 design; that the swapped-label null is a full null (it is quiet partly because tissue
  inflates its variance); that donor differences are biology (donor = individual, sex, batch and depth).
- **The port.** `bench/dtu/usage_test.py` (numpy / scipy) is satuRn's test written out and gives the package's numbers.
  It was written during development, before the ENCODE bars were read; by the registered rule "it works" was not
  shown at transcript level, so it stays a bench script, wired nowhere.
- **Files:** workspace `r2307_differential_usage/` (`enc/` = the pooled run + every table: `x.counts.tsv`,
  `oar.counts.tsv`, `dtu*.{T,N,D}.{saturn,port}.tsv`, `jx.{placed_w,max_w}.{T,N,D}.tsv`, `lo.counts.tsv`; `p0/` = the
  WTC11 panel; `stats.sh`, `frozen/` = the scripts as run, `*.out` = job logs), `r2323_dtu_port_on_junctions/`,
  `dtu_env/` (pixi: satuRn 1.18.0, DRIMSeq, Oarfish 0.14.0). Rerun = `sbatch enc.sbatch` (every step skipped when its
  product exists).

## Correction to the goal document
The goal document says the four ENCODE libraries were not downloaded. They were: another session fetched and mapped them
on 2026-12-08 (row 2215, amendment 1), checksums verified, CHM13, the flags of `genomes/map_reads.sbatch`. This goal
uses those BAMs and downloads nothing.

## Data
| name | library | donor | tissue | reads |
|---|---|---|---|---|
| a1 | `reads/HSA/ENC_a1.bam` (ENCSR261GOA) | ENCDO856ZOJ, female, 59 | lower lobe of left lung | 2,608,190 |
| a2 | `reads/HSA/ENC_a2.bam` (ENCSR553SVP) | ENCDO856ZOJ | right cardiac atrium | 2,498,466 |
| b1 | `reads/HSA/ENC_b1.bam` (ENCSR986WKB) | ENCDO520EJG, male, 60 | lower lobe of left lung | 802,228 |
| b2 | `reads/HSA/ENC_b2.bam` (ENCSR435UUS) | ENCDO520EJG | right cardiac atrium | 780,480 |

Development data (scripts are written and frozen on it, no bar except D3): WTC11 r1, r2, r3, chr17 + chr19 only.
The ENCODE four are run once, after the scripts are frozen (commit or md5 recorded in the job log).

Three contrasts on the ENCODE table, the same everywhere below:
- **T, tissue:** {a1, b1} v {a2, b2}, donors as replicates. The signal.
- **N, swapped labels:** {a1, b2} v {a2, b1}. Tissue and donor both cancel; the null.
- **D, donor:** {a1, a2} v {b1, b2}. Read, no bar (individual, sex, batch and a threefold depth difference in one).

Known beforehand (row 2215, amendment 1): with a Fisher test between two single libraries, donor against donor differs
at 0.012-0.016 of junctions and lung against atrium at 0.016-0.018. A test without replicate variance does not separate
them.

## Step 0 (no row, no bar): does the multi-sample mode run?
`tools/rustle_pipeline.sh all --bam r1,r2,r3 --samples wtc1,wtc2,wtc3` on the chr17 + chr19 records of the three WTC11
BAMs, today's binary and defaults. Reported: it ran or what had to be repaired; `PREFIX.counts.tsv` sums against the
log's compatible reads; pooled transcript set against each replicate's own run on the same records (chains new, chains
lost); wall time per stage. The time decides the whole run: if the legacy per-sample `assign` step extrapolates to more
than 4 node-hours on the ENCODE four, the whole run stops after `families` and `utilities sample-counts` is called by
hand with the script's own command (`PREFIX.copy_counts.tsv` is then not made; no bar reads it).

## Row 2307, step 1: are the 1/k counts usable?
Oarfish 0.14.0 (EM, reads mapped by Oarfish to the transcript sequences of the pooled GTF, `gffread -w`) against
`PREFIX.counts.tsv`, per ENCODE library. Transcripts with >= 10 reads by either method.
- **C1** Spearman correlation of the two counts >= 0.90 in each of the four libraries.
- **C2** In single-copy genes with >= 2 transcripts and >= 20 reads by both methods: share of transcripts whose share
  of their gene differs by more than 0.1 is <= 0.10 in each library.
- Read, no bar: the same share inside multi-copy families (family = `PREFIX.fam.copies.tsv` of the pooled run).
- **Prediction:** C1 holds (about 0.93). C2 fails (0.15-0.25): a read cut short at its 5' end fits several isoforms
  and 1/k gives each the same part, where the EM gives it to the abundant one. Multi-copy worse than single-copy.
- If C2 fails, step 2 is read on both count tables and the overlap of calls is reported; no rule is changed.

## Row 2308, step 2: transcript level, with replicates
Package: **satuRn 1.18.0** (quasi-binomial model per transcript, empirical-Bayes variance, empirical null), chosen now.
DRIMSeq is installed and is run only if satuRn cannot run on a 2 v 2 design; that would be reported as a change.
Input `PREFIX.counts.tsv` of the pooled ENCODE run. Tested: transcripts of genes with >= 2 transcripts, with >= 5 reads
in >= 2 libraries, in genes with >= 10 reads in all four. Call = satuRn's `empirical_FDR` <= 0.05 (its `regular_FDR`
where the empirical null cannot be fitted, said so) and a difference of usage >= 0.1 between the group means.
- **D1** N calls / tests <= 0.005.
- **D2** T calls >= 10 x N calls. Fewer than 50 T calls = not judged.
- **D3** (development data, WTC11 chr17 + chr19, three splits of two replicates against one): calls / tests <= 0.005 in
  each split.
- Read, no bar: D calls; T calls on Oarfish's counts and their overlap with T calls on Rustle's counts; p-value
  histogram of N.
- **Prediction:** D1 holds (under 0.001), D2 holds (several hundred T calls among 20,000-30,000 tests). D3 fails on the
  split that sets r2 apart (its shorter reads, rows 2254 / 2257) and holds on the other two.
- Limits known now: N is a weak null. Inside each swapped group the two libraries differ by tissue AND donor, so the
  variance is largest exactly where the tissue effect is, and N is quiet partly for that reason. D3 is the only null
  with real replicates and has one residual degree of freedom. Two donors per tissue is the smallest design that has a
  variance; no truth exists for T.
- **Port.** "It works" = D1 and D2 hold. Then the package's logic is written in Python (`bench/dtu/usage_test.py`,
  numpy / scipy only) and must reproduce the package on the same table: **P1** Spearman of the p-values >= 0.99 and
  Jaccard of the T call sets >= 0.95. If D1 or D2 fails, nothing is ported.

## Row 2309, step 3: junction level, same design
`tools/psi_bunches.py` on the pooled GTF, once per ENCODE library (`--window 10 --introns`), count = `placed_w`.
Test unit = an intron at one of its sites (donor or acceptor) where the site has >= 2 introns; inclusion = the intron's
reads, exclusion = the other introns' reads at that site; testable = >= 10 reads at the site in all four libraries.
Two tests on the same units: rMATS 4.4.0's model (`rMATSexe -c 0.0001`, as row 2209) with the two libraries of a group
as replicates, and Fisher's exact test on the counts summed per group (the test of `hapcompare`). Call = Benjamini-
Hochberg <= 0.05 and a difference of mean PSI >= 0.1.
- **J1** rMATS: N calls / tests <= 0.005.
- **J2** rMATS: T calls >= 10 x N calls. Fewer than 50 T calls = not judged.
- **J3** (a prediction of failure, registered as such): Fisher on summed counts gives N calls / tests > 0.005. The a
  libraries are three times deeper, so the summed swapped groups are still mostly lung against mostly atrium.
- Read, no bar: genes with a transcript-level T call (row 2308) that also hold a junction-level T call; D calls.
- **Prediction:** J1 holds, J2 holds, J3 as stated (Fisher fails the null). A third to a half of the genes called at
  transcript level also have a junction call (the rest differ by their ends, which no junction shows).

## Row 2310, step 4: multi-copy families
Family = `PREFIX.fam.copies.tsv` of the pooled run. Two ends of the range:
- transcript level: `hi` = the table of row 2308 (every primary); `lo` = the same counting on BAMs without the reads
  that have a second place within 10 ms of their best (the counting pool of row 2211, from each BAM's score table);
- junction level: `lo` = `placed_w` (row 2309), `hi` = `max_w`.
Same tests, same thresholds, contrasts T and N at both ends.
- **M1** Of the T calls inside families at the default end (transcripts `hi`, junctions `lo`), the share also called
  at the other end >= 0.80. Fewer than 30 such calls = not judged (per level).
- **M2** N calls / tests inside families <= 0.005 at both ends (per level; fewer than 200 tests = not judged).
- Read, no bar: the same shares outside families; calls lost because the unit is no longer testable against calls
  lost with the test still made; calls that appear only at the other end.
- **Prediction:** M1 fails at transcript level (0.6-0.75; taking the tied reads away leaves recent copies with too few
  reads to test) and holds at junction level; M2 holds. Outside families >= 0.95 at both levels.

## Amendments, written 2026-12-10 on the development panel, before the ENCODE run was read
1. **Oarfish mode.** Oarfish 0.14.0 in raw-read mode stops on the pooled transcripts ("1684 seed occurrences share a
   label with different content"). Row 2307 uses its alignment mode instead: reads mapped to the transcript sequences
   with `minimap2 -ax map-hifi --eqx -N 100`, then `oarfish --alignments`, default filters.
2. **Junction unit floor (rows 2309, 2310).** A unit also needs >= 5 reads of the intron in >= 2 libraries. Without it
   the panel gave 59,986 units on two chromosomes, most of them single stray reads at a deep site, and a null rate
   measured over those is diluted.
3. **Tested transcripts, exact wording (row 2308).** Transcripts with >= 5 reads in >= 2 libraries; of these, the genes
   that keep >= 2 such transcripts and have >= 10 reads over the kept transcripts in every library. A transcript's
   usage is over the kept transcripts of its gene (the package computes it so).
4. **Score tables of the ENCODE BAMs** (`BAM.as_table.tsv`, made 2026-12-08) are read, never rebuilt; `-1` in
   `second_ms` = no second place.

Step 0 and D3, read on the panel (WTC11 r1-r3, chr17 + chr19): see Result.

## Row 2323, added 2026-12-10 AFTER rows 2307-2310 were read: the ported test on junction units
Written knowing the ENCODE results of rows 2308 and 2309 (transcript level: no call under the registered rule; junction
level: rMATS's model 2,536 T calls against 43 N). So this row is a report, and its bars cannot count as blind.
Question: the user asked for the package's logic to be ported if it works; it is ported and reproduces the package,
but the transcript level made no call. Does the same ported test work on junction units, where a signal is known?
`bench/dtu/junction_table.py` turns the units of row 2309 (`jx.placed_w.{T,N,D}.tsv`) into a table (unit = intron at a
site, total = the site's kept units; sites that keep one unit left out), `usage_test.py test` on it.
- **Q1** N calls / tests <= 0.005 and **Q2** T calls >= 10 x N calls (under 50 T calls = not judged), under the
  registered call (empirical FDR <= 0.05 and difference >= 0.1).
- Read: the same under the plain Benjamini-Hochberg FDR; overlap of the T calls with rMATS's on shared units.
- **Prediction:** under the empirical FDR the T calls collapse as at transcript level (Q2 not judged). Under the plain
  FDR about 1,500-2,500 T calls, under 50 N calls, half to two thirds shared with rMATS.

## Step 5
One entry in `docs/ADVISOR_QUESTIONS.md`; memory; register outcomes.

## Rules
- No default changed, nothing wired into the driver, nothing copied to the advisor share, nothing published. Commit
  only when the user asks.
- A call is a call, not a confirmed difference. The null rates are the only figures with bars.
- Any change made after an ENCODE result has been read is a new row; WTC11 chr17 + chr19 is the only development data.
- Cost estimate before submitting: step 0 about 0.5 node-hour, the ENCODE pooled run 2-4, steps 1-4 about 2;
  6-7 node-hours in all. Stop and ask above 12.

## Row 2334, added 2026-12-10 (evening): the front-end and the standard packages on its tables
User /goal: "polish the machinery for differential isoform usage, do we have enough modules to make analysis ourselves
or at least have it ready for standard tools?" Written BEFORE the job ran, knowing rows 2307-2310, 2323, 2325.
What was built: `tools/diff_usage.py` (one call: multi-sample prefix + design file -> transcript and junction tables and
tests, by calling the scripts of `bench/dtu/`), `bench/dtu/standard_tools.R` (satuRn, DRIMSeq, DEXSeq, edgeR diffSplice,
IsoformSwitchAnalyzeR on the same table), `tools/test_diff_usage.py` (planted counts, 3 v 3). rMATS became optional in
`junction_test.py`. No test, filter or unit was changed.
Run: workspace `r2334_usage_tools`, the four ENCODE libraries of row 2307, count table = `em-ends` of row 2325,
contrasts T (lung v right atrium) and N (swapped labels). Junction dumps are made anew by the front-end with the POOLED
run's score table (`PREFIX.molecules.tsv`) in place of the per-BAM tables of row 2309.
- **R1, the front-end changes no number.** Junction units and rMATS calls equal row 2309's exactly (T 69,509 units,
  2,536 calls; N 43 calls); the usage test on junction units has row 2323's 16,956 units.
- **R2, the tables are what the packages take.** Each of satuRn 1.18.0, DRIMSeq 1.38.0, DEXSeq 1.56.0, edgeR 4.8.2
  (diffSpliceDGE) returns a p-value for >= 0.95 of the rows of `transcripts.*.table.tsv`, and IsoformSwitchAnalyzeR
  2.12.0 imports `PREFIX.counts.tsv` + `PREFIX.final.gtf` and returns its test table, with no edit of table or GTF
  (rounding fractional counts where a package wants integers is done by the script and is said). A package that needs
  an edit fails R2 for that package; the edit is reported.
- **Read, no bar, not a result about tissue:** calls per package on T and N (FDR <= 0.05, usage difference >= 0.1).
- **Prediction:** R1 holds. R2 holds for satuRn, DRIMSeq, DEXSeq, edgeR; IsoformSwitchAnalyzeR fails on the first try
  at import (transcripts without a strand, or the GTF against the count table). satuRn and the port: 0 calls on both
  contrasts. DRIMSeq and DEXSeq: hundreds of T calls and more than 0.005 of tests on N (both are known to be liberal
  with two libraries a side); edgeR between them and satuRn.
- Cost: under 2 node-hours. No default changed, driver untouched, nothing published or copied to the advisor share.

### Result of row 2334 (jobs 4599503 + 4599506, 2026-12-10; 0.4 node-hours)
Job 4599503 stopped its junction half at an import: the frozen copy of the scripts lacked
`bench/denovo_eval/exonshare.py` (a fault of the copy; the repository has the file). Job 4599506 ran the front-end again
on the completed copy; the transcript tables of the two jobs are byte-identical.
- **R1 HOLDS.** Junction dumps of the four libraries byte-identical to row 2309's (pooled score table = per-BAM tables).
  T: 69,509 units, rMATS 2,536 calls; N: 43 (Fisher 350); usage test on junction units 16,956, 0 calls. Without
  `--rmats` the same units are written, rMATS columns nan.
- **R2 HOLDS for satuRn, DEXSeq, edgeR (p-value for 8,728 of 8,728 rows) and IsoformSwitchAnalyzeR** (imports
  `x.counts.tsv` + `x.final.gtf` unedited, tests 1,642 isoforms after its own filter). **R2 FAILS for DRIMSeq on T by
  the registered bar: 8,210 of 8,728 = 0.941** (N: 0.994); the package returns no p-value for the rest, no edit helps.
- **Read** (`em-ends` counts, 8,728 transcripts in 2,877 genes; calls = FDR <= 0.05 and usage difference >= 0.1; T / N):
  own test and satuRn 0 / 0; edgeR diffSplice 71 / 0; DRIMSeq 218 / 0; DEXSeq 707 / 21 (0.0024);
  IsoformSwitchAnalyzeR (satuRn inside) 0 on T.
- **Predictions:** R1 right. R2 wrong twice: IsoformSwitchAnalyzeR imported at the first try, DRIMSeq missed the bar
  on T. "DRIMSeq and DEXSeq loud on N" WRONG (0 and 0.0024, both under 0.005). Hundreds of T calls and edgeR in between: right.
- **What it does not show:** that the T calls of edgeR, DRIMSeq or DEXSeq are real. No bar was set on them; the
  replicate-split null that the plain-FDR rule of row 2308 failed (WTC11, two replicates v one) was not run on them.
How to run and the module table: `docs/DIFFERENTIAL_USAGE.md`.

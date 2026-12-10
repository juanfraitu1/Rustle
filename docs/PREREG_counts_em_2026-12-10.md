# PREREG row 2325: an EM in place of the 1/k split of `utilities sample-counts`

Written 2026-12-10 after the development run, before the test sets were made. User, 2026-12-10, after row 2307 (the
1/k counts fail against Oarfish): "lets implement an EM instead of the 1/k, can we make an artifact that proves it
works?". The bars below are my proposal; the user may move them, and then the outcome is read again against theirs.

## Current state
RUN 2026-12-10 (jobs 4596111, 4596236, 4596237, 4596238, 4596317; about 0.7 node-hour). **K1, K2, K3 HOLD on all three
planted sets; S1 (spike-ins) holds; K4 (agreement with Oarfish on tissue reads) FAILS in two of four libraries.**
By the rule written below, `em-ends` is now the default of `utilities sample-counts`; `--split even` gives the old
table byte for byte, `--split em` the plain EM. Whole `cargo test` passes (40 suites). Page:
https://claude.ai/artifact/RmDnHyyvUaboMCwBrAzRLn (private; build `artifact_counts_em_2026-12-10/build.py`).

## Result
Planted truth, test sets (pooled ENCODE assembly, 3,000 genes, 6,000 planted isoforms among 16,165 / 16,415):

| set | split | leak | share_err | within_25 |
|---|---|---|---|---|
| A-E (70 % complete) | even | 0.067 | 0.049 | 0.952 |
| | em | 0.000 | 0.035 | 0.949 |
| | **em-ends** | **0.001** | **0.016** | **0.991** |
| | Oarfish | 0.000 | 0.034 | 0.953 |
| A-D (uneven depth) | even | 0.071 | 0.053 | 0.907 |
| | em | 0.000 | 0.045 | 0.925 |
| | **em-ends** | **0.000** | **0.024** | **0.964** |
| | Oarfish | 0.000 | 0.044 | 0.924 |
| B-E (30 % complete) | even | 0.155 | 0.106 | 0.607 |
| | em | 0.001 | 0.082 | 0.732 |
| | **em-ends** | **0.002** | **0.034** | **0.921** |
| | Oarfish | 0.000 | 0.082 | 0.713 |

| bar | result | outcome |
|---|---|---|
| K1 leak <= 0.02 | 0.001 / 0.000 / 0.002 | holds |
| K2 share_err <= 0.6 x even | 0.016 v 0.029; 0.024 v 0.032; 0.034 v 0.064 | holds |
| K3 share_err <= plain em | 0.016 v 0.035; 0.024 v 0.045; 0.034 v 0.082 | holds |
| K4 C2 against Oarfish <= 0.10 per library | 0.120 / 0.096 / 0.102 / 0.062 | **fails** (two of four) |
| S1 spike-ins, em-ends against em | share_err 0.0619 v 0.0677; starved 4 v 8 of 69 | holds |

Real reads against Oarfish (no bar except K4): Spearman `even` 0.78 / 0.80 / 0.79 / 0.86, `em` 0.91 / 0.92 / 0.91 /
0.94, `em-ends` 0.75 / 0.78 / 0.80 / 0.87; C2 `em` 0.047 / 0.036 / 0.038 / 0.023. So the plain EM passes both bars of
row 2307 and the end-fit EM passes neither in full. Spike-ins, beside: `even` share_err 0.0632, starved 5; Oarfish
0.0728, starved 10. satuRn on the `em-ends` table: 8,728 tests, 0 calls in T, N and D (plain BH: 27, 0, 0).

How to read the conflict: Oarfish is a plain EM; on the planted truth it errs as `em` does (share_err 0.082 v 0.082
on set B-E) and on the spike-ins it starves the most isoforms. Agreement with it therefore measures "being a plain
EM", not being right. Both truths that exist (planted, spike-ins) put `em-ends` first; the spike-in margin is small
(7 genes, one library) and the planted reads are kinder than real ones. Which is right on tissue reads is NOT shown.

My predictions: K1-K3 right (K2 was not close on set B: 0.034 against a bar of 0.064); K4 three of four WRONG (two of
four); "C1 stays under 0.90 because of the fit rule" WRONG in its reason: the plain EM reaches 0.91-0.94 with the same
fit rule, so the split was the cause; S1 right; satuRn makes no call right.

- **May be said:** on reads planted with known counts, the EM with end fit puts 0.1-0.2 % of reads on isoforms that
  got none (even split 7-16 %) and halves to thirds the share error, also when 70 % of the reads are cut; on spike-ins
  it leaves the fewest isoforms empty.
- **May not be said:** that it is the better count on tissue reads (no truth there, and it disagrees with Oarfish);
  that it changes the differential-usage result (it does not); anything about reads with read-through, internal
  priming or a sample that differs from the reference.
- Not done: `tools/rustle_samples.sh` has no option to pass `--split` (call the binary for another split); the
  driver was not touched. `~/rustle_target/release/utilities` was replaced with the new build (atomic).
- Files: workspace `r2325_counts_em/` (`dev/`, `setA/`, `setB/` planted sets with reads, BAMs, count tables;
  `real/` the four ENCODE libraries per split; `sirv/`; `sim.sbatch`, `real.sbatch`, `test.sbatch`, `cargo_test.log`).

## What is built
`utilities sample-counts --split even|em|em-ends` (`src/sample_counts.rs`; which reads fit which transcripts is
unchanged, only how a read that fits several is shared):
- `even`: 1/k to each of the k transcripts (the table of rows 2307-2310).
- `em`: EM on the transcript abundances, every fit weighted alike. Known flaw, kept as a comparison arm: an isoform
  whose reads all fit a longer one too ends with nothing.
- `em-ends`: the same EM with an end term. A read end within 50 bases of the transcript's end has density 1 / 101; any
  other end has density 1 / transcript length (a cut read may end anywhere). A read that spans a short isoform end to
  end is then far more likely its own than a cut read of a longer one. 50 was set before any run (the planter trims
  0-20 bases; real start sites scatter more); it was not tuned.

## Truth
`bench/dtu/sim_truth.py pick` draws 3,000 genes with >= 3 distinct intron chains from a real assembly;
`bench/o2_families/plant.py --from-run` gives reads to TWO isoforms per gene, 2 : 1 (the one with most exons first),
with sequencing errors, 0-20 bases off each end, and a share of the reads cut at the 5' end at a uniform point. The
reads are mapped with the usual minimap2 flags and counted on the WHOLE assembly, so the gene's other transcripts are
there to take reads they did not get. Scenario E = 60 reads per gene; D = one gene in ten at 600, the others at 20.
Measures, over the planted genes: `leak` = share of the counted reads on transcripts that got none; `share_err` = mean
|estimated - true share of the gene| over the planted isoforms; `within_25` = planted isoforms within 25 % of their
true count. Oarfish 0.14.0 (alignment mode) is counted beside as a known tool, not as truth.

Development (WTC11 r1 assembly of row 2250, seed 11, 70 % of reads complete), job 4596111:

| scenario | split | leak | share_err | within_25 |
|---|---|---|---|---|
| E | even | 0.080 | 0.054 | 0.939 |
| E | em | 0.001 | 0.035 | 0.959 |
| E | em-ends | 0.001 | 0.020 | 0.985 |
| E | Oarfish | 0.000 | 0.031 | 0.967 |
| D | even | 0.082 | 0.057 | 0.893 |
| D | em | 0.003 | 0.044 | 0.932 |
| D | em-ends | 0.004 | 0.029 | 0.955 |
| D | Oarfish | 0.000 | 0.040 | 0.938 |

## Test (made once, after this text)
Assembly = the pooled ENCODE run of row 2307 (`r2307_differential_usage/enc/x.final.gtf`), other genes, other seeds:
- set A: seed 2325, scenarios E and D, 70 % of reads complete (the planter's default);
- set B: seed 2326, scenario E, 30 % complete (most reads cut: the planter's default is kind to an end term).
Bars, on each of the three scored sets (A-E, A-D, B-E):
- **K1** `em-ends` leak <= 0.02.
- **K2** `em-ends` share_err <= 0.6 x that of `even`.
- **K3** `em-ends` share_err <= that of plain `em` (the end term earns its place).
Real reads, the four ENCODE libraries, against Oarfish (row 2307's measures, not a truth):
- **K4** C2 (single-copy transcripts whose share of the gene differs by > 0.1) <= 0.10 in each library with `em-ends`.
- Read, no bar: C1 (Spearman); satuRn's contrasts T / N / D on the `em-ends` table.
- **Prediction:** K1, K2, K3 hold on set A; on set B K1 and K3 hold and K2 is close to its bar. K4 holds in three of
  four. C1 stays under 0.90: Oarfish counts reads that Rustle's fit rule (exact junctions, contiguous) leaves out, and
  no split changes that. satuRn still makes no call (the count table was not why).

## Amendment 1, written 2026-12-10 after sets A-E, B-E and K4 were read, before any spike-in count
Read so far: on the planted truth `em-ends` is the best arm; on real reads it is the plain `em` that agrees with Oarfish
(K4 fails for `em-ends` in two of four libraries). Oarfish is itself a plain EM, and on the planted truth it errs like
`em`, so agreement with it cannot say which arm is right on real reads. A real-read truth is needed.
**Spike-ins.** The LRGASP mouse ES library carries Lexogen SIRV-Set 4, whose isoform module is mix E0: the 69 isoforms
of SIRV1-7 in equal molar amounts (from the set's description; no file here states the mix, so this is taken on the
supplier's word). Reads: `r1801_sirv_wrong/sirv.bam`; transcripts: the 69 true isoforms (`sirv.truth.gtf`, SIRV1-7).
Measures over the 69: `share_err` = mean |estimated share of the gene - 1 / isoforms of the gene|; `starved` = isoforms
with under 10 % of their gene's equal share.
- **S1** `em-ends` share_err <= that of `em`, and starved isoforms of `em-ends` <= those of `em`.
- Read, no bar: `even` and Oarfish. **`even` is favoured by this truth by construction** (equal amounts, and it splits
  equally), so its figure says nothing for a library where isoforms differ.
- **Prediction:** S1 holds; `em` starves several of the contained isoforms (SIRV genes have many), `em-ends` few.
- Limits: equal moles are not equal reads (long isoforms give fewer complete reads); 7 genes; one library.

## What follows
If K1-K3 hold on all three sets, `em-ends` becomes the default of `sample-counts` (the user asked for the EM in place
of 1/k); `--split even` keeps the old table. If any fails, the default stays `even` and the user decides.

## Limits known now
- A planted truth: reads of two isoforms per gene at 2 : 1, no read-through, no chimera, no internal priming, sample =
  reference. Real libraries have all of these.
- Truncation is at the 5' end only and uniform; real 3' ends vary too.
- Reads that fit no transcript stay uncounted in every mode (17 % of the ENCODE reads).
- Oarfish is a comparison, not a truth, on real reads.

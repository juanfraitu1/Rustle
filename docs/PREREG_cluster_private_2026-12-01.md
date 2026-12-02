# PREREG: does clustering fix wrong copies when the sample differs from the reference? (register 2047, 2026-12-01; test B of `docs/CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`)

## Current state
Registered before any result. RUN 2026-12-01 (job 4531766, 12 min): B1 FAILS as predicted. Pooled: primary wrong 8,810, copy_phasing places 3,207 tied reads, fixes 4, breaks 37; control (sample = reference) fixes 0, breaks 0. Scores in `r2047_cluster_private/*.score.txt`.

## Question (user, 2026-12-01, after row 2046; the advisor holds clustering is imperative for O2)
On HG002 clustering gave no gain over the primary (row 1823), but the reads there mostly match the reference. Where the
sample carries its own variants per copy, a cluster of a copy's reads might pool what single reads lack.

## Method
Planted, FRESH seeds 2047, 2048, 2049 (never used), `plant.py CAT GFF CHM13 --scenarios E,S,D --private 0.001 --het 0.001`
(defaults otherwise: 60 reads, 2 isoforms, ragged 20); `units.py`. Reads aligned as the HG002 truth was
(`minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1`). `copy_phasing run --clusterer cc --semi --guard --tie-ms 10`
(row 1823's settings) per scenario, copies = planted copies (merged exons of their planted isoforms), families = plant's.
Scorer `bench/o2_families/cluster_assign.py score`: reads of families with >= 2 units, judged at the UNIT level
(reference-identical copies are one unit). Primary = planted copy the primary's blocks overlap most. Arm = copy_phasing's
copy where it places a read, else the primary. Fixes / breaks as in row 1823.
Control (descriptive): seed 2047 with `--private 0` (sample = reference).

## Claims (pooled over 3 seeds x 3 scenarios)
- B1 the advisor is right: fixes >= 0.20 x the primary's wrong reads AND fixes > breaks, and fixes > breaks on each seed.

## Prediction
B1 FAILS: copy_phasing names a copy through the reference differences the alignment score already uses; private variants
group reads but do not name the reference copy. Confidence low: this is the one case where pooling reads could win.
If B1 holds: clustering is a candidate for O2 on samples that differ from the reference; then KB3781 / a fresh real check.
Panel limit 1 h 30 (job wall); hitting it = FAIL.

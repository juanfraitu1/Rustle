# PREREG: seed-free gene families from shared exons, genome-wide (register 2035, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528297): S1 fails on three samples, S2 on two; components chain (5,265 loci on A119b). `r2035_exon_families/SAMPLE.{families,pairscore}.txt`. `bench/o2_truth/exon_families.py`, workspace `r2035_exon_families`.

## Question (user, 2026-12-01)
Rows 2022-2030 refine a family the `families` stage already found. Do shared exons DEFINE families without that seed, over
every assembled locus, and how does the result score against the stage on the standing measure (pair precision and recall,
`bench/denovo_eval/pairscore.py`, default level)?

## Method
- One sequence per locus: every exon of every isoform, overlapping exons merged, joined (interspersed repeats as N).
  minimap2 all against all (`-c -X -x asm20 -k15 -w10 -N 200 -p 0.05`, as row 2021).
- An exon of A is shared with B when at least half of it lies in A's stretches aligned to B.
- EDGE, two spliced loci: each has >= 2 exons shared with the other, and the locus with fewer exons has at least half of
  its exons shared (row 2030's member rule, pairwise). EDGE, two single-exon loci: the alignment covers >= half of the
  shorter and >= 200 bases. No edge between a spliced and a single-exon locus, nor between loci overlapping on the genome.
- FAMILY = connected component of >= 2 loci. No seed; no clustering step.
- Scored exactly as the stage's own table of the same run, in the same call and environment (`r1662_edgemiss/env.sh`).
- Samples: A119b (`r1920_mono_from_primaries/real_a1/g`), WTC11 r1 (`r2015_editing_fold_v2/wtc1/g`), HG002 on CHM13
  (`r1931_hg002_sequences/hg/g`). The pair score of this rule has not been computed on any of them.

## Claims, each sample
- S1 precision: not more than 0.02 below the stage's (`PREFIX.fam.copies.tsv`) on the same run.
- S2 recall: not more than 0.05 below the stage's.
"Shared exons define families as well as the stage" = S1 and S2 on all three samples.

## Predictions
S1 holds everywhere (the exon rule is stricter than the stage's edge). S2 FAILS: recall about three quarters of the stage's
(two shared exons is a high bar for diverged paralogues, and no spliced-unspliced edges). Components will not chain into a
giant family with repeats masked (largest under 300 loci).

## Reported
Families, loci in families, the largest components, and the stage's numbers beside them.

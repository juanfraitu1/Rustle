# PREREG: family membership on shared exons and isoforms, fusions as mixed chains (register 2030, 2026-12-01; DEVELOPMENT)

## Current state
Registered before any result. RUN 2026-12-01 (login node, from row 2028's graphs): X1 and X3 hold, X2 and X4 fail; `r2030_exon_labels/SAMPLE.txt`, `SAMPLE/NAME.labels.tsv`. `bench/o2_truth/graph_recruit.py exon-labels`, workspace `r2030_exon_labels`.

CORRECTION 2026-12-01: the first run merged exons that meet inside one graph node (shared bases were counted per node, not per position). Fixed (an exon = intervals inside nodes); same rule rerun: X1 holds, X2 fails on WTC11 r3 only (0.82), X3 and X4 fail. First tables: `r2030_exon_labels/first_run/`.

## Question (user, after row 2029)
Row 2029's labels by share of bases failed. Define the family on exons and isoforms instead, with a place for gene fusions
and pseudogenes.

## Rule (on row 2028's all-isoform graphs)
- Every exon of every isoform = the stretch of its path between its boundaries. Two exons are one class when the graph bases
  they share are >= half of the shorter one (single linkage).
- FAMILY EXON: a class holding exons of at least a quarter of the other seed loci (at least 2 loci).
- MEMBER: a locus with a spliced isoform that has >= 2 family exons, and they are >= half of its exons.
- FUSION: not a member, but an isoform with >= 2 family exons among other exons. Attached, not a member.
- UNSPLICED: a single-exon locus whose exon is a family exon (the processed-copy case; the `families` stage's own
  unspliced-members rule stays the reference for those).
- DROPPED: a locus of the stage's family with none of these.
- Judge: gene names as row 2029 after its correction (named, relative, readthrough partner, outsider).
Samples: the five human samples (all seen: development). NPIP judged; TBC1D3 and GOLGA8 reported.

## Claims (NPIP, each sample unless said)
- X1 cohesion: >= 0.80 of named genes are MEMBER.
- X2 separation: >= 0.90 of member genes are named, relatives or readthrough partners.
- X3 fusions: pooled, >= 0.50 of annotated FUSION genes are named, relatives or readthrough partners.
- X4 tightening: no dropped locus is on a named gene or a relative.

## Predictions
X1 holds. X2 holds on all five (PKD1 / SMG1 pseudogene exons are in too few seed loci to be family exons). X3 fails or is
empty (few fusion genes). X4 fails on WTC11 r3 (the NPIPB6 locus again).

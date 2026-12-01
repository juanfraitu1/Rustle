# PREREG row 2020: the placed sequence as the locus with the cluster's differences written in

2026-12-01. Workspace `r2020_place_consensus`. Scripts `bench/o2_families/place_reassign.py`, `tools/placed_sequences.py`.
Written before any run of the new arm.

## Why

Row 2018 (KB3781, removed copies): a read of the cluster placed as a contig makes the copy's reads assignable (0.745).
Row 2019 (HG002 on CHM13): not readable, and only 0.29 of the cluster reads moved to their contig. Suspected (untested):
the contig is one read of median length, unspliced, so longer reads are clipped on it. The user agreed to: a placed sequence
spanning the whole locus, a count that requires the cluster's own reads to move, and a judged run on HG002 with copies
removed from its own assembly.

## Arms

- **M** (row 2018's): the cluster's read of median length.
- **C** (new): the locus's own genomic sequence (span +- 200 bases) with the cluster's linked sites written in
  (substitutions, insertions, deletions, as the detector's dump lists them). Introns stay, no read is clipped, no read's
  own errors enter.
- New count for both arms: a read is ON the contig only when its primary there is strictly ahead of every other alignment
  on `ms`. (A contig that copies its locus ties with it for every read that covers none of the differing sites.)

## Data

- Development: KB3781 part 0 of row 2004 (seen in row 2018), and HG002 removal part 0.
- Judged: HG002 on its own paternal assembly (`stage/hg002.pat.bam`, genome `hg002.pat.fa`, run of row 2013), one expressed
  copy (>= 30 reads) per family set to N, families dealt into two parts with seed 2020 (recipe of row 2004); **part 1**.
  Clusters = `placed_sequences.py calls` (row 2010's rule without truth).

## Claims (HG002 part 1, arm C unless said)

- **C1**: >= 70% of the reads of the removed copies that have a cluster of their own are on a contig of their copy.
  Prediction: holds.
- **C2**: >= 80% of the removed-copy clusters have at least half of their reads on their contig. Prediction: holds.
- **C3**: <= 5% of the other reads of the absorbing locus are on the contig. Prediction: holds.
- **C4**: C1's share is at least 0.05 above arm M's. Prediction: FAILS (M was already good where a diverged copy is missing).
- **C5**: null clusters (nothing removed in their group): >= 60% of their reads are on their contig. Prediction: holds.
- **C6**: the share of the locus's other reads a contig takes still separates removed-copy from null clusters, AUC >= 0.80.
  Prediction: FAILS (with a contig that copies the locus the other reads stay for alleles and copies alike).

C becomes the tool's default only if C1-C3 and C5 hold. If C6 fails, the `apart` / `pulls_locus` call is withdrawn from the
tool and the copy-or-allele question is stated as open.

## Amendments after development on KB3781 part 0, before any HG002 score

First development run (job 4527641; arm C as first written): removed copies' reads on a contig of the copy M 0.947, C 0.720;
null clusters' reads on their contig M 0.290, C 0.339. Looking at the clusters where C moved nothing showed three faults of
my implementation, fixed before HG002 is scored:

1. A group's reads can be read at a place far from the locus that names the cluster (sites 170 kb from the locus span in
   one case), and the contig was cut from the locus span: no site was written in. The contig is now cut around the cluster's
   own sites (first to last, +- 5 kb) on the locus's chromosome.
2. A merged cluster's union of sites can hold two bases at one position. The contig now takes the sites of the cluster's
   largest member sequence (`rep_sites`, new column of `placed_sequences.py calls`).
3. Two clusters of one locus give near-identical contigs that tie on each other's reads. A read is ON contig k when its
   `ms` on k is ahead of everything that is no contig of that locus, and no sibling contig fits it better.

Also: the kind of a cluster (removed copy / other cluster of such a group / null) is taken from the truth in the scorer, since
truth-free calls carry none: null = no read of a removed copy among the locus's primaries nor in the cluster.
Claims unchanged. The development part is run again with these fixes before HG002.

## Limits

Two individuals, removed copies only (no blind discovery); the reference is one haplotype, so the other haplotype's alleles
are the nulls; arm C can only show differences the reads show while aligned at the absorbing locus; clusters come from a
rule with recall about 0.4; the paternal assembly has no X.

## Current state

Registered, not run.

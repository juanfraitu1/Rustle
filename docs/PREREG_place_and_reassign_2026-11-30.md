# PREREG row 2018: place a flagged cluster's sequence in the reference; do its reads become assignable?

2026-11-30. Workspace `r2018_place_and_reassign`. Script `bench/o2_families/place_reassign.py`. Written before any run.

## The advisor's reasoning (relayed by the user)

O2 assigns reads to copies. Where clustering shows a distinct signal that is nowhere in the genome, that may be a copy the
reference lacks; "if only we could place its reference somewhere, the reads supporting it would be assignable".
Rows 2004 / 2010 measured the first half (the signal exists; on a complete reference most such signals are the second
allele). The last step was never run.

## Test

Removal experiment of row 2004 (KB3781 on its own reference, one expressed copy per family set to N; the truth of every
read is its primary on the full reference). Clusters = the calls of row 2010's rule, unchanged (`linked_divergence.py
--merged --rule 1,20,0`): in groups that took a removed copy's reads (pos) and in groups that took none (null).

Per cluster: the read of median length is added to the reduced reference as a contig; every read with a primary on a
called locus, and every read of a removed copy, is aligned again (same minimap2 command). The contig's own read is never
counted.

Part 0 = development (never judged for row 2010's rule; its calls are made here). Parts 1 + 2 pooled = judged.

## Claims (parts 1 + 2)

- **A1 (the reads become assignable)**: for clusters that hold a removed copy (>= 80% of their reads), >= 70% of ALL reads
  of that copy have their primary on the contig. Prediction: holds.
- **A2 (they are decided, not tied)**: of the cluster reads on the contig, >= 50% lead every other alignment by more than
  10 `ms` (row 2002's "placed"). Prediction: holds, weakly.
- **A3 (the absorbing locus keeps its own reads)**: <= 5% of the locus's other reads move to the contig. Prediction: holds.
- **A4 (the catch)**: the same step on null clusters takes >= 25% of the locus's reads in at least half of them: placing
  makes reads assignable for an allele as for a copy. Prediction: holds.

Worth an opt-in stage if A1-A3 hold; A4 says what its output may be called ("sequence the reference lacks", not "copy").

## Amendment after the development part, before parts 1 + 2 were run

Development (part 0, job 4526640): 23 clusters hold a removed copy, 37 null clusters.

- Scoring fix: a removed copy can sit in several clusters; A1 is counted per COPY (its reads on any contig of the copy),
  not per cluster (the per-cluster sum counted such a copy's reads once per cluster).
- New claim from what development showed (contig of a removed copy: 0.8% of the locus's other reads move, 98% of its reads
  lead by > 10 `ms`; null contigs: 16.5% and 67%):
  **A5 (placing may tell a copy from an allele)**: per cluster, the share of the locus's other reads the contig takes
  separates removed-copy clusters from null clusters with AUC >= 0.80 on parts 1 + 2. Prediction: holds. The share of the
  cluster's reads leading by > 10 `ms` is reported beside it, without a claim.
- Development also suggests A4 will fail (11 of 37 null contigs take >= 25%): the claim stays as registered.

## Limits

One gorilla individual; removed copies have >= 30 reads; the contig is one read (HiFi errors included), unspliced, so its
alignments are compared with spliced ones on `ms`; clusters come from row 2010's rule (recall 0.39 of positive groups);
`linked_divergence.py`, `missing_real.py` are another session's uncommitted scripts, used as they are in the tree.

## Current state

Run. Outputs `r2018_place_and_reassign/p{0,1,2}.{fa,tsv,new.bam,score.txt}`.

## Outcome (parts 1 + 2 pooled; part 1 / part 2 in brackets)

| claim | result | verdict |
|---|---|---|
| A1 reads of a removed copy on a contig of that copy | 20,968 of 28,139 = 0.745 (0.697 / 0.908); 14 of 22 copies >= 70% | HOLDS |
| A2 cluster reads on the contig that lead by > 10 `ms` | 2,288 of 3,450 = 0.663 (0.600 / 0.922) | HOLDS |
| A3 other reads of the absorbing locus that move to the contig | 11 of 5,251 = 0.002 | HOLDS |
| A4 null contigs that take >= 25% of their locus | 28 of 85 (bar: half) | FAILS, my prediction wrong |
| A5 share of the locus's other reads taken, removed copy v null | AUC 0.887 (26 v 71 clusters) | HOLDS |

Null contigs take 10-14% of their locus's other reads (classes of row 2010: allele 12-20%, in neither haplotype 7-13%,
separate place 2.5% on one cluster); removed-copy contigs 0.1-0.3%. Share of the cluster's reads leading by > 10 `ms`: AUC 0.692.

Reading: with its sequence placed, a removed copy's reads are assignable and decided, and the locus that absorbed them
keeps its own. A contig that pulls the locus's own reads behaves like an allele of that locus. My interpretation, untested:
that share is a proxy for how little the contig differs from the locus. Not shown: a blind discovery; any sample but KB3781;
contigs polished from several reads. Nothing is wired into the pipeline.

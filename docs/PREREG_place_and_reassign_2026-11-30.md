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

## Limits

One gorilla individual; removed copies have >= 30 reads; the contig is one read (HiFi errors included), unspliced, so its
alignments are compared with spliced ones on `ms`; clusters come from row 2010's rule (recall 0.39 of positive groups);
`linked_divergence.py`, `missing_real.py` are another session's uncommitted scripts, used as they are in the tree.

## Current state

Registered, not run.

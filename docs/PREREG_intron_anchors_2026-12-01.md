# PREREG step 0: do HG002's undecidable near ties have intron-carrying anchors at every tied copy? (register 2052, 2026-12-01)

## Current state
Registered before any result.

## Question (user, 2026-12-01: option 1 of 3 after rows 2049-2051)
Row 2049: tied copies differ in introns / flanks, not in the exons the read covers. Reads that keep an intron can be placed;
if every tied copy has some, they could set per-copy abundance for an EM that shares out the undecidable reads (no
per-read placement: those reads are identical at both copies, and there is no per-read truth for them).

## Method
Row 1829's 8,417 undecidable HG002 near ties (`r1829_near_tie_census/layer2/truth`), tied places = truth loci with
AS >= best - 10 that have a record of the read. Anchor = a primary of the WHOLE HG002 library on CHM13 with MAPQ >= 20, same
strand, overlapping the read's blocks there; intron anchor = >= 50 aligned bases inside the read's own introns at that place.
Script `bench/o2_truth/intron_anchors.py`. MAPQ >= 20 stands in for a clear lead (row 1786: wrong 0.08-0.9% above a lead of 10).

## Claim
- S1 >= 0.30 of the judged undecidable reads have >= 2 intron anchors at EVERY tied place -> worth a registered EM test.
Described: the same with any anchor (what an abundance EM already sees), reads unspliced at some place.

## Prediction
S1 FAILS: intron retention is a few % of reads per gene, and tied places are often low-expressed copies. Low confidence.
Caveat: the existing EM already counts uniquely placed reads per copy; the gain is only where intron anchors exist and
other anchors do not.

**Deviation (2026-12-02, before any result was seen):** the first run (job 4532281) hit the 1 h 30 wall with no output.
The scan now stops at a place once it has 2 anchors and 2 intron anchors (enough for S1 and every counter; the
min_anchors / min_intron_anchors columns are capped at 2), and the reads are spread over 8 worker processes. The bar is unchanged.

## Current state (2026-12-02)
S1 FAILS: 0.193 of 8,389 undecidable reads have >= 2 intron anchors at every tied place (bar 0.30); 0.799 lack any at
some tied copy. The EM test is not run.

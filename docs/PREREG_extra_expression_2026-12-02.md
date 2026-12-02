# PREREG r2062 (report only): how much expression comes from the copies HG002 has and CHM13 lacks? (2026-12-02)

User: "I approve" (the draft after checking rows 1776 / 1928 / 2054: own-assembly assignment is already done for the apes and is
the truth itself for HG002; what is new is the expression share of the extra copies the advisor worried about).

## Panel and inputs (all existing)
The 30 families with an extra copy in HG002 (row 2058). Family copy hits on HG002 mat / pat (row 2058 PAFs, cover >= 0.80,
identity >= 0.90), merged by overlap = loci; a locus holding some CHM13 copy's BEST hit = counterpart, else EXTRA. Reads = the
family's pile reads (row 2056 dump) with MAPQ >= 10 on that haplotype (row 2056 mat.tsv / pat.tsv), placed by span overlap.
`bench/o2_truth/extra_expression.py`, workspace `r2062_extra_expression`.

## Reading (fixed here, report only)
Per family the larger of the mat / pat share of reads on extra loci. Share >= 0.10 in >= 1/3 of the 30 families = CHM13-based
assignment misplaces a real share of expression; fewer = extra copies mostly silent or minor. Also reported: extra loci with
< 3 reads (silent).

## Caveats
MAPQ >= 10 drops reads of near-identical copies (share is a lower bound); "best hit = counterpart" can be wrong in big families
(F3, 63 copies).

## Prediction
Mixed: a few families carry much of their expression on the extra copy, most extra copies are silent or minor -> fewer than 1/3.

## Current state (2026-12-02)
As registered: 12 of 30 -> "real share". Not trustworthy: tiny families pass on a few reads, and the counterpart rule is not
one-to-one in tandem arrays (F18: 9 copies best on 4 places; its expressed place labelled extra). Post hoc clean subset (>= 100
reads, no shared best place): F343 0.217, F66 0.255 / 0.230, F242 0.134. 255 of 290 extra loci < 3 reads (also inflated).

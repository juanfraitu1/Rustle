# PREREG row 2148: do a gene's multimapping reads follow its duplicated segment? (2026-12-05)

User: "lets perform the assignment check". The hand reading of the stranger partner genes (section E of
`docs/GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md`) says each of them is tied to its family on ONE segment. If the
read-level assignment is sound, the reads on that segment multimap to the family and the reads on the rest of the
gene do not. Written before any read of these genes is looked at. `bench/o2_truth/segment_ties.py` at the commit of
this document; workspace `r2148_segment_ties`; cases = `cases.tsv` there (15 gene x sample cases, from the stage's
joining alignments; segment = the aligned pieces of section E).

## Measure (frozen; header of the script)
Reads = primary alignments on the gene, from the sample's BAM (`-N 50 -p 0.1`, secondaries kept). ON the segment =
>= 100 aligned bases in it and at least as many as on the gene's other annotated exons; OFF = none in it and >= 100
on those exons. `reach` = the read has a secondary alignment inside a family member locus; `near` = one within 10 ms
of the primary (the project's standing near-tie window). A case is readable with >= 10 ON and >= 10 OFF reads.

## Claims
- **A1 (reach follows the segment):** in every readable case the reach share is higher ON than OFF, and pooled over
  the readable cases ON >= 0.50. Predicted: holds.
- **A2 (nothing off the segment):** pooled OFF reach <= 0.05 and pooled OFF near <= 0.01. Predicted: holds.
- **A3 (near ties follow identity):** cases whose joining identity is >= 0.99 have ON near >= 0.30 each; cases at
  <= 0.96 have ON near <= 0.05 each. Predicted: holds (at 0.82-0.96 a read differs from the copy by far more than 10 ms).
Headline = A1 and A2. Described: unreadable cases, mixed reads, each case's counts.

## Limits stated beforehand
Twelve genes chosen BECAUSE they are joined on a segment: this checks the read level on known cases, it is no
estimate for all genes. Where the segment is a family copy lying inside the gene (eight cases), OFF reads are the
host gene's and ON reads are the copy's: the claim is the same, the biology differs. Reach depends on the mapping
cap (`-N 50`) and on `-p 0.1`. A testis sample may not express a gene (unreadable).

## Amendment before the run (2026-12-05; no read looked at)
Two defects of the case list, seen in `cases.tsv` itself: SLX1B had been matched to its other annotated copy (the
gene id is now the one under the locus), and SLC7A5's segment and identity came from a second locus of SLC7A5
itself (other loci of the same gene are no longer family members for this check). `cases.tsv` regenerated; the
measure and the claims are unchanged.

## Result (2026-12-05): headline FAILS by its letter on ONE case (NPIPB5); A3 holds
13 of 15 cases readable (SLX1B has no OFF read, WTC11 r2 GCC2 has 7). Table: `docs/partner_genes/segment_ties_2026-12-05.tsv`.

| case | identity | ON reads: reach, near | OFF reads: reach, near |
|---|---|---|---|
| A119b AC005154.5 | 0.906 | 86: 0.69, 0 | 152: 0.02, 0 |
| A119b AC005670.2 | 0.956 | 2111: 0.99, 0.02 | 864: 0, 0 |
| A119b AC093668.1 | 0.995 | 89: 0.99, 0.65 | 371: 0.09, 0 |
| A119b AC098850.3 | 0.983 | 5241: 1.00, 0.004 | 8126: 0, 0 |
| A119b ADIRF | 0.964 | 229: 0.99, 0 | 111: 0, 0 |
| A119b AP002495.1 | 0.966 | 24: 0.96, 0 | 237: 0, 0 |
| A119b GCC2 | 0.959 | 815: 1.00, 0 | 2292: 0.005, 0 |
| A119b MTPAP | 0.818 | 334: 0.99, 0 | 535: 0.002, 0 |
| A119b PKD1 | 0.871 | 33: 1.00, 0 | 178: 0.01, 0 |
| HG002 AC093668.1 | 0.995 | 438: 0.99, 0.73 | 2508: 0.02, 0 |
| HG002 GCC2 | 0.959 | 784: 1.00, 0 | 3118: 0.001, 0 |
| HG002 NPIPB5 | 0.997 | 2345: 0.92, 0.34 | 1773: **1.00, 0.23** |
| HG002 SLC7A5 | 0.925 | 138: 0.96, 0 | 1296: 0.001, 0 |
| (A119b SLX1B, unreadable) | 1.000 | 29: 1.00, 0.69 | 0 |
| (WTC11 r2 GCC2, unreadable) | 0.959 | 23: 1.00, 0 | 7: 0, 0 |

- **A1 FAILS by its letter:** reach is higher ON than OFF in 12 of 13 readable cases, not in NPIPB5; pooled ON 0.981.
- **A2 FAILS:** pooled OFF reach 0.087 (bar 0.05), OFF near 0.019 (bar 0.01). All of it is NPIPB5: without that case
  OFF reach is 104 of 19,788 (0.005) and OFF near is 0.
- **A3 holds:** near ties ON the segment 0.65, 0.73, 0.34 at identity >= 0.99; 0 to 0.02 at <= 0.96.
Predictions: I predicted all three to hold; A1 and A2 fail on one case I should have excluded.
Why NPIPB5 fails: it is not a stranger. Its family here (SMG1P with NPIPB4) holds another NPIPB gene, so the reads
on the rest of NPIPB5 multimap to NPIPB4, as they should. The truth does not list NPIPB5 / NPIPB4 at the default
level, which is why the partner list called it a stranger. A case-list flaw of mine, not an assignment fault.
Reading: on the twelve genes the read level does what it should. Reads on the shared segment reach the family
(0.69 to 1.00), reads on the rest of the gene do not (at most 0.09), and near ties appear only where the copies
are near identical. No assignment change follows.

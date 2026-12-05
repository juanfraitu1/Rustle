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

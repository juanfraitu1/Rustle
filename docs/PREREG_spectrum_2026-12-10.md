# Row 2303: is recognition of a related pair a predictable function of its divergence?

Registered 2026-12-10, before any pair was aligned (user 2026-12-10: spliced nucleotides should recognise related
sequences up to a point, protein should extend that where few changes show at the protein level, and missing
members after extensive divergence is acceptable). A measure with four claims; nothing of the pipeline is touched.
Script `bench/denovo_eval/spectrum.py` (self-test), workspace `r2303_spectrum`.

## Data, fixed
Level A of row 2284 (every curated gene expressed, CHM13): the 5,412 truth pairs (level eutheria). Found or not:
the stage table and the two-tier table of row 2293's default arm, and today's bridge table (row 2299's hit dumps).

## Divergence of a pair, from outside the pipeline
- Nucleotide identity: exact local alignment (Smith-Waterman, EDNAFULL, gap 16 / 4; row 2295 showed 10 / 1 is
  unusable) of the two genes' longest curated transcripts, repeats of `hs1.te_simple.bed` masked.
- Protein identity: exact local alignment (BLOSUM62, gap 11 / 1) of the two genes' longest ANNOTATED proteins
  (RefSeq on CHM13, `gffread -y`), so the axis does not depend on the pipeline's frame call.
- Identity = matches / alignment columns; a value counts only when the score is above the 99th percentile of 1,000
  random gene pairs outside the truth (seed 1), otherwise the pair is in the class "none".
- Classes: nucleotide >= 0.95, 0.90-0.95, 0.85-0.90, 0.80-0.85, 0.75-0.80, 0.70-0.75, 0.60-0.70, < 0.60, none;
  protein in steps of 0.10 from >= 0.90 down to < 0.30, none, no annotated protein on a gene.

## Stated per class
Pairs, share found by the stage, by the two tiers, by the two tiers with the bridge; the cross table of the two
axes; the pairs missed by the two tiers at protein identity 0.60 or more, by row 2284's cause.

## Claims (classes of 50 pairs or more)
- S1, nucleotides are predictable: stage recall never rises by more than 0.05 as nucleotide identity falls.
- S2, the handover: stage recall is at least 0.5 in every class at 0.85 identity or more and at most 0.2 in every
  class under 0.75.
- S3, protein extends it predictably: two-tier recall never rises by more than 0.05 as protein identity falls, and
  is at least 0.90 in every class at 0.60 protein identity or more.
- S4, the exceptions have one cause: of the pairs the two tiers miss at protein identity 0.60 or more, at least
  0.80 are missed for the frame call (no open frame of 100 amino acids, a neighbour's protein, a frame in repeats).
All four hold: the method is a predictable spectrum up to the frame call. A failed claim is reported with the class
that breaks it; nothing is tuned.

## My predictions
S1 HOLDS. S2 FAILS on its first half (stage recall under 0.5 somewhere at 0.85-0.90: the stage's gates, not the
alignment, lose pairs there) and holds on the second. S3 FAILS on the 0.90 level (short proteins sit at high
identity and are missed) though recall falls smoothly. S4 HOLDS (0.80-0.90). Half of the truth pairs have no
nucleotide alignment above chance.

## Cost
One node for a few minutes; under 0.1 node-hours.

## Limits known before the run
Level A only (sample = reference; no expression or assembly loss). One transcript and one protein per gene. The
truth is Ensembl's paralogue table, so "related" is its definition. The 0.05 tolerance and 50-pair floor are mine.

## Outcome

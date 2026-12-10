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
Run 2026-12-10 (workspace `r2303_spectrum`: `table.txt` registered, `posthoc.txt`, `*.pairs.tsv` per pair).

### Current state
**S1 HOLDS, S2 FAILS, S3 FAILS, S4 HOLDS.** Recognition falls smoothly with divergence on both axes, protein
carries it well past where nucleotides stop, and the misses at low divergence are the frame call. The two failed
claims are a slower handover than I registered (S2) and a dip of the two tiers at 0.80-0.90 protein identity (S3).

One limit found after the run: the protein axis of the registered run used the Liftoff RefSeq file
(`annot_dl/refseq.gff3.gz`), an older release than the one level A is built from; 1,868 of the 5,412 pairs had a gene
without a protein there. The table was repeated POST HOC with NCBI's own annotation of CHM13 (GCF_009914755.1,
RS_2026_11, downloaded to `r2303_spectrum/ncbi/`; 296 pairs without a protein). All four verdicts are the same.
Protein numbers below are the post hoc ones; the nucleotide axis is identical in both.

Stage and nucleotide identity (longest curated transcripts, repeats masked):
| nucleotide identity | pairs | found by the stage | by the two tiers | with the bridge |
|---|---|---|---|---|
| >= 0.95 | 1,893 | 0.936 | 0.959 | 0.959 |
| 0.90-0.95 | 546 | 0.711 | 0.978 | 0.982 |
| 0.85-0.90 | 358 | 0.668 | 0.936 | 0.936 |
| 0.80-0.85 | 373 | 0.340 | 0.839 | 0.839 |
| 0.75-0.80 | 467 | 0.263 | 0.893 | 0.895 |
| 0.70-0.75 | 423 | 0.251 | 0.920 | 0.924 |
| 0.60-0.70 | 824 | 0.075 | 0.807 | 0.813 |
| < 0.60 | 176 | 0.040 | 0.636 | 0.636 |
| no alignment above chance | 352 | 0.009 | 0.020 | 0.020 |

Two tiers and protein identity (longest annotated proteins, post hoc annotation):
| protein identity | pairs | found by the stage | by the two tiers | with the bridge |
|---|---|---|---|---|
| >= 0.90 | 2,180 | 0.888 | 0.965 | 0.966 |
| 0.80-0.90 | 548 | 0.582 | 0.907 | 0.907 |
| 0.70-0.80 | 420 | 0.336 | 0.943 | 0.948 |
| 0.60-0.70 | 476 | 0.296 | 0.931 | 0.933 |
| 0.50-0.60 | 476 | 0.202 | 0.960 | 0.962 |
| 0.40-0.50 | 437 | 0.151 | 0.819 | 0.828 |
| 0.30-0.40 | 221 | 0.077 | 0.561 | 0.561 |
| < 0.30 | 32 | 0.000 | 0.094 | 0.094 |
| no alignment above chance | 326 | 0.006 | 0.123 | 0.123 |
| no annotated protein on a gene | 296 | 0.368 | 0.561 | 0.561 |

- S1 (stage recall never rises as nucleotide identity falls): HOLDS, the curve falls in every step.
- S2 (stage >= 0.5 at 0.85 or more, <= 0.2 under 0.75): the first half holds (0.936, 0.711, 0.668); the second
  FAILS on one class, 0.251 at 0.70-0.75. The stage does not stop at a line: it finds a third of the pairs at
  0.80-0.85 and a quarter down to 0.70, then almost none.
- S3 (two tiers never rise as protein identity falls, >= 0.90 at 0.60 or more): FAILS. Registered run: 0.878 at
  0.80-0.90. Post hoc every class at 0.60 or more is at 0.90 or above (0.965, 0.907, 0.943, 0.931), but the dip at
  0.80-0.90 followed by 0.960 at 0.50-0.60 is a rise of 0.053, over the tolerance of 0.05.
- S4 (misses at protein identity 0.60 or more are the frame call, 0.80 needed): HOLDS, 154 of 184 (0.84); post hoc
  159 of 185 (0.86): no open frame of 100 amino acids 97, a neighbour's protein 62; the other 26 are the score
  floor 11, cover 10, clustering 5.
- The 352 pairs with no nucleotide alignment above chance and the 326 with no protein alignment above chance are
  almost never found (0.02 and 0.12): the far end of the spectrum.

### In plain words
- Spliced nucleotides recognise a related pair almost always at 0.95 identity or more (0.94), about two times in
  three from 0.85 to 0.95, one time in three to four from 0.70 to 0.85, and hardly ever below 0.70.
- Protein extends that: with the protein tier the same pairs are found at 0.84 to 0.98 all the way down to 0.70
  nucleotide identity and still at 0.81 between 0.60 and 0.70. On the protein axis recognition stays above 0.90
  down to 0.50 protein identity, is 0.82 at 0.40-0.50, 0.56 at 0.30-0.40 and is lost under 0.30.
- Where it is not predictable: about 185 pairs are missed although their proteins are 60 % identical or more, and
  86 % of those are missed for how the frame is called (a protein under 100 amino acids, or a frame taken from a
  neighbouring gene), not for divergence. That is the dip at 0.80-0.90.

### Predictions
S1 holds: right. S2 fails on its first half: WRONG (the first half holds; it fails on the second, 0.251 at
0.70-0.75). S3 fails on the 0.90 level: right for the registered run (0.878), by the rise only post hoc. S4 holds at
0.80-0.90: right (0.84 / 0.86). Half of the pairs without a nucleotide alignment: WRONG (352 of 5,412, 0.07).

### Recommendation
Use the two tables as the thesis line for "how far each tier reaches" (a figure can be drawn from
`r2303_spectrum/posthoc.pairs.tsv`). Do not tune the stage or the protein rule on them. The one lever they point at
is the frame call (rows 2301 / 2302).

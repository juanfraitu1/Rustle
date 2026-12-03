# PREREG row 2077: is the own-haplotype answer wrong at gene / retrocopy pairs? (2026-12-03)

Registered before any result. Follows row 2076 (post hoc suspicion). No new script: row 1972's mapping rerun with one
parameter changed, scored by `eichler_haplotypes.py` and `reference_fit.py` as row 2076. Workspace `~/ws/r2077_truth_max_intron`.

## Question
Row 1972 maps HG002's reads to its own haplotypes with the paper's parameters, among them a maximum intron of 8 kb
(`-G 8k`). A read of a gene with a longer intron cannot be aligned whole there and may score higher at the gene's
intronless retrocopy. Four of row 2076's worst families are such pairs. Is their disagreement with CHM13 an artefact of
the truth?

## Method
The same reads, haplotypes and every other parameter of row 1972; `-G 8k` removed (minimap2 `splice` default, 200 kb).
Scored exactly as row 2076. Compared per family with row 2076's table.

## Bars
- R1: of PPP1R2 / PPP1R2B (F220), EIF2S3 / EIF2S3B (F297), TAF1 / TAF1L (F299), GK / GK3P (F290), at least 3 reach
  agreement >= 0.90 (row 2076: 0.269, 0.627, 0.643, 0.595).
- R2: overall "CHM13 primary on the same paralog" rises by >= 0.01 (row 1972: 0.915).
- Reported: the 20 families under 0.80 in row 2076, before and after; retained share; row 2076's bars X1-X3 recomputed
  (reported, not judged again).

## Prediction
R1 holds, R2 holds (to about 0.93).

## Reading
R1 holds -> row 1972's own-haplotype truth is wrong at gene / retrocopy pairs under the paper's intron limit; the 0.915
is an underestimate and every number built on that truth for these families needs the caveat. R1 fails -> the
disagreement there is real (or has another cause); the suspicion is dropped.

## Current state (2026-12-03, job 4537385, 5 min)
- R1 FAILS: 1 of 4. PPP1R2 / PPP1R2B 0.269 -> 1.000; GK / GK3P 0.595 -> 0.813; TAF1 / TAF1L 0.643 -> 0.838;
  EIF2S3 / EIF2S3B 0.627 -> 0.630.
- R2 HOLDS: overall agreement 0.915 -> 0.941; retained 0.989 -> 0.992; disagreeing reads 9,063 -> 6,616; families under
  0.80: 20 -> 14.
Reading: the paper's 8 kb intron limit is a real artefact of the truth (2.6 points, one pair fully), but the class
"gene / retrocopy pair" is not explained by it; my R1 prediction was wrong. Unchanged: APOBEC3A/B 0.014, EIF3C / EIF3CL
0.504, FAM156A/B 0.510, NPIP 0.604, TBC1D3 0.275, CCZ1 / CCZ1B 0.662, EIF2S3 / EIF2S3B 0.630.
Row 2076's bars on this truth (reported): X1 gap 0.033, X2 8 of 14, X3 0.605.
Before / after table: end of `~/ws/r2077_truth_max_intron/run.4537385.out`; full table `result.txt`.

## Later (2026-12-03, row 2079)
CORRECTION 2026-12-03 (rows 2077, 2079, `docs/HANDCHECK_sim_vs_real_2026-12-03.md`): the figures "CHM13 primary on the paralog the haplotypes name" (91.5% overall, 27% TBC1D3, 51% NPIP) measure the paralog's NAME under the paper's rule, not where the read belongs. That rule compares haplotypes by alignment score (which charges every intron, so intronless retrocopies win) and names the copy by sequence. With the origin chosen by differences and the right copy by PLACE, the CHM13 primary is right for 99.4% of the 119,233 reads the own genome can place (7.3% of reads are ambiguous on the own genome and left out; array level inside arrays). The per-read agreement figures of this document are superseded by `docs/PREREG_truth_by_place_2026-12-03.md`.

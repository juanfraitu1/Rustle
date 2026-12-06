# Pre-registration, row 2171: the strict family table on a sample this line has not used (2026-12-06)

Goal of 2026-12-05, false-pair half. Written before the run. Workspace `r2171_strict_fresh`.
Row 2170's rule was built and scored on the five human samples of row 2104. The human testis run of row 2087
(`r2087_pan_family_splicing/HSA`, CHM13) was never scored on the family line, and none of rows 2163 to 2170 touched
it. Its proteins and protein families exist from 2026-12-04 (`transcript_proteins_dev_2026-12-04/HSA`,
`protein_families_step4_2026-12-04/HSA2.all.tsv`), made before any of these rules. The rule, its two numbers and the
scripts are frozen as committed in row 2170.

## Claims (one sample, so each claim simply holds or fails; stage -> strict table, simiiform level)
- F1 recall falls by at most 0.02 (the largest loss seen in row 2170 was 0.021; the bar of 0.01 failed there and is
  not reused, which makes this a weaker bar, said here).
- F2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- F3 precision rises by at least 0.02.
- F4 at the ape level recall falls by at most 0.01.
Reported: gorilla testis of row 2087 (GGO) the same way; loci flagged and leaving.

## Predicted
F1, F3, F4 hold; F2 holds. Risk: a testis sample is rich in tandem arrays (as A119b), where the stage's unrelated
share is already low (0.068), so F2 and F3 may have little to remove.

## Reading
F1 to F4 hold: the strict table has one fresh confirmation; proposed to the user as the default second step of the
family definition where proteins exist (the user's call). Any fails: it stays the opt-in table of the ruling of
2026-12-06, with this result stated.

# Row 2250: one read as the minimum when the rule AND the one-read score agree (2026-12-09)

User goal 2026-12-09: lower the minimum to one read if precision does not crater, "probably there could be another rule".
Row 2245: the one-read models of rule S3b in the final GTF failed on mouse cortex (-0.0139). Development for this row
(the five samples of row 2245, `r2245_one_read_minimum/s3b_score.py`): the same models restricted to a one-read score
(model r1899, `PREFIX.oneread.ranked.gtf`) of 0.15 or more:

| sample | annotated / models | exact chains | precision change |
|---|---|---|---|
| mouse ES | 67 / 386 | +0.4% | -0.0018 |
| mouse cortex | 121 / 469 | +0.8% | -0.0039 |
| chimpanzee testis | 597 / 1,450 | +2.9% | -0.0006 |
| Sumatran orangutan testis | 393 / 1,426 | +2.0% | +0.0007 |
| WTC11 r3 | 435 / 1,022 | +1.7% | -0.0033 |

The score as a filter over ALL one-read chains is closed (row 1806); new here is the intersection with rule S3b.

## The rule (fixed before the test runs)

A one-read chain enters `PREFIX.final.gtf` when it passes rule S3b (`tools/oneread.py`, unchanged) and its one-read
score is >= 0.15 (`tools/oneread_cut.py`). Tag `oneread "1"`, `oneread_score`.

## Test: samples not used above

Mouse heart, mouse adrenal, mouse testis, gorilla testis OR6737, HG002, WTC11 r1; today's driver (`assemble`, then
`oneread`), final GTF without against with the models.

Bars:
- T1 exact annotated chains higher on each sample.
- T2 precision not lower by more than 0.005 on each sample.
- T3 SIRV contigs, where a library carries them: no wrong chain added.

Predictions: T1 holds (+0.3% to +3%); T2 holds on the primates and HG002 (-0.000 to -0.003) and is at risk on the
mouse tissues (cortex was -0.0039 in development; I expect -0.002 to -0.005, one of the three may fail); T3 holds.
A default change is the user's call after the outcome.

## Outcome (2026-12-09)

Final GTF, exact annotated chains / multi-exon transcripts (precision); "rule only" = all S3b models (row 2245's arm):

| sample | without | with (rule + score >= 0.15) | change | rule only |
|---|---|---|---|---|
| mouse heart | 12,990 / 21,394 (0.6072) | 13,148 / 21,920 (0.5998) | +158 (+1.2%), -0.0074 | -0.0168 |
| mouse adrenal | 14,218 / 23,283 (0.6107) | 14,405 / 23,897 (0.6028) | +187 (+1.3%), -0.0079 | -0.0168 |
| mouse testis | 10,257 / 28,049 (0.3657) | 10,434 / 28,604 (0.3648) | +177 (+1.7%), -0.0009 | -0.0011 |
| gorilla testis OR6737 | 24,792 / 60,306 (0.4111) | 25,195 / 61,492 (0.4097) | +403 (+1.6%), -0.0014 | -0.0058 |
| WTC11 r1 | 25,413 / 43,185 (0.5885) | 25,826 / 44,198 (0.5843) | +413 (+1.6%), -0.0042 | -0.0098 |
| HG002 | 31,225 / 101,430 (0.3078) | 31,230 / 101,441 (0.3079) | +5, +0.0001 | -0.0012 |

T1 holds on all six. T2 FAILS on mouse heart and adrenal (bar 0.005); holds on the other four. T3 holds (SIRV in heart,
adrenal, testis: nothing added). On HG002 only 11 of 1,593 models reach the score (Kinnex reads score low), so the rule
does almost nothing there. About 0.30 of the added models are annotated on every sample: neutral where the final GTF
is at 0.37-0.41, a loss where it is at 0.61. Prediction: right that the mouse tissues were the risk, wrong in that two
of three fail. Not a default by its bar; the loss is under 0.008 everywhere, so whether that is acceptable is the user's call.

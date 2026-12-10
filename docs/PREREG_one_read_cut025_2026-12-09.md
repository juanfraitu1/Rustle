# Pre-registration: one read as the minimum at one-read score >= 0.25 (register 2268, 2026-12-09)

Follows row 2250 (`docs/PREREG_one_read_scored_2026-12-09.md`): rule S3b + score >= 0.15 failed its precision bar on
mouse heart and adrenal (-0.0074, -0.0079). Workspace `r2268_one_read_cut025`.

## Development (the five samples of row 2250 that carry models, `r2262_end_rescue_depth/onecut.py`)
Annotated / models and precision change of the final GTF by score cut:

| sample | >= 0.15 | >= 0.2 | >= 0.25 | >= 0.3 |
|---|---|---|---|---|
| mouse heart | 158 / 526, -0.0074 | 100 / 318, -0.0043 | 59 / 182, -0.0024 | 40 / 110, -0.0012 |
| mouse adrenal | 187 / 614, -0.0079 | 124 / 367, -0.0042 | 75 / 208, -0.0022 | 42 / 128, -0.0015 |
| mouse testis | 177 / 555, -0.0009 | 163 / 504, -0.0007 | 140 / 435, -0.0007 | 113 / 354, -0.0006 |
| gorilla testis | 403 / 1,186, -0.0014 | 211 / 581, -0.0005 | 103 / 290, -0.0003 | 52 / 143, -0.0001 |
| WTC11 r1 | 413 / 1,013, -0.0041 | 283 / 670, -0.0025 | 200 / 453, -0.0015 | 147 / 322, -0.0010 |

The annotated share of the models does not rise with the cut (about 0.3 to 0.45); the higher cut only admits fewer.

## Rule (fixed here)
Rule S3b + one-read score >= 0.25 (`RUSTLE_ONEREAD=1 RUSTLE_ONEREAD_MIN_SCORE=0.25`); nothing else changes.

## Test
Never used for the one-read rule: PTR_AG18354, PPA_PR00251, PPY_mm, PAB_mm, A119b (page runs of today, default seeding,
`oneread` stage on a copy of the prefix). Mouse ES and cortex (their models exist from row 2245; they were development
samples for the cut 0.15, not for 0.25; all five mouse tissues have now been touched, so there is no fully unseen mouse sample).
- T1: exact annotated chains higher on each of the seven samples.
- T2: precision not lower by more than 0.003 on each.
- T3: SIRV (ES, cortex): no wrong chain added.
Predictions: T1 holds but the gain is small (+0.1% to +0.8%); T2 holds everywhere (-0.000 to -0.0025); T3 holds.
A default change is the user's call.

## Outcome (2026-12-09, job 4591846, `r2268_one_read_cut025/*/score.txt`)

Final GTF, exact annotated chains / multi-exon chains (precision), without -> with the one-read models at score >= 0.25:

| sample | without | with | change |
|---|---|---|---|
| PTR_AG18354 | 27,575 / 66,215 (0.4164) | 27,659 / 66,372 (0.4167) | +84 (+0.3%), +0.0003 |
| PPA_PR00251 | 19,418 / 71,716 (0.2708) | 19,741 / 72,445 (0.2725) | +323 (+1.7%), +0.0017 |
| PPY_mm | 19,667 / 84,670 (0.2323) | 19,778 / 85,013 (0.2326) | +111 (+0.6%), +0.0003 |
| PAB_mm | 15,656 / 55,470 (0.2822) | 15,848 / 56,025 (0.2829) | +192 (+1.2%), +0.0007 |
| A119b | 35,983 / 153,761 (0.2340) | 36,162 / 154,431 (0.2342) | +179 (+0.5%), +0.0002 |
| mouse ES | 17,716 / 52,804 (0.3355) | 17,739 / 52,906 (0.3353) | +23 (+0.1%), -0.0002 |
| mouse cortex | 15,647 / 31,448 (0.4976) | 15,687 / 31,591 (0.4966) | +40 (+0.3%), -0.0010 |

T1, T2, T3 ALL HOLD (SIRV: ES 48 of 50 and cortex 44 of 44 unchanged, nothing added). Predictions right; the ape / human
samples gained precision, which I had put at zero or slightly negative. With the development samples the worst case is
mouse heart at -0.0024. Caveat as registered: no mouse tissue was fully unseen. Default: the user's call.

## DEFAULT (user, 2026-12-09)
`RUSTLE_ONEREAD` unset = 1 with `RUSTLE_ONEREAD_MIN_SCORE` unset = 0.25 (empty = no cut, `RUSTLE_ONEREAD=0` = off).
The layered report is no longer deferred under `all` (it must see the run's reads for the append).

## Driver checks (2026-12-09, jobs 4592075 and 4592107, `r2268_one_read_cut025/drv`, `g10/`)
Plain `assemble` at the defaults, mouse heart, window 3: 186 of 1,060 one-read models kept (the standalone stage on the
older prefix gave 182 of 1,055); final GTF 13,066 / 21,611 (0.6046) against 13,007 / 21,425 (0.6071) without the models:
+59 chains, -0.0025, as in development. SIRV 48 of 48. Run time 244 s.
Window 10 (the user's seeding default of the same evening), all defaults: mouse heart 13,072 / 21,637 (0.6042), SIRV 48
of 48, none wrong; mouse adrenal 14,331 / 23,601 (0.6072), SIRV 51 of 52 as before. Against window 3 on heart: +6
exact chains, -0.0004 precision. Driver tests 31 + 10 + 41 pass.

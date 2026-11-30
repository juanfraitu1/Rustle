# PREREG row 2002: the primary against the truth by its lead on `ms` and on AS together

2026-11-30. Workspace `r2002_as_ms_grid`. Script `bench/o2_truth/as_ms_grid.py`. Written before any count of this grid.

## Question (user)

"Accepting all the ties is correct, and the near ties in which minimap2 has already determined the mapping are good
enough. Probably the `ms` already disambiguated some, or the only group worth accepting everything is the tied `ms`."
Rows 1786 and 1954 binned the lead on AS, or cut `ms` at 10 only. This row crosses the two leads in fine bins.

## Data (cached)

Truth tables of row 1785 (`r1785_truth_repair/{hg,kb}/reads.tsv`: HG002 on CHM13, KB3781 on its own assembly; family reads,
strata weighted to the sample as in row 1954) and the samples' score tables. Both seen before (rows 1785-1791, 1954).

Lead of the primary over the best other alignment, on `ms` and on AS; bins: below a rival, 0, 1-5, 6-10, > 10. Per cell:
primary at the origin / not (decidable reads), several copies of the individual fit equally (truth: tie), unjudged.

## Claims (HG002; a bin is read only with >= 30 sampled decidable reads; KB3781 beside it, same rule)

- **M1 (exact `ms` ties are the group to accept whole)**: at `ms` lead 0, several-copies + primary-wrong are >= 50% of
  (decidable + several). Prediction: holds.
- **M2 (near ties are decided)**: at `ms` lead 1-5 and at 6-10 the primary is right for >= 95% of the decidable reads.
  Prediction: 6-10 holds, 1-5 FAILS.
- **M3 (and need nothing else)**: at `ms` lead 1-10 several-copies are <= 20% of (decidable + several).
  Prediction: FAILS (row 1949: reads that fit several copies need the band within 10).
- **M4 (`ms` decides where AS ties)**: reads with AS lead <= 0 and `ms` lead >= 1: primary right >= 95%.
  Prediction: holds.

The user's rule stands if M1-M3 hold.

## Limits

One human and one gorilla individual; family reads only; the truth has unjudged reads (reported per cell) and cannot
exclude mislabelled paralogs; "several copies fit" on HG002 includes ties the truth cannot split further (row 1791);
the origin's own `ms` is not in the truth table (only AS per locus).

## Current state

Run (17 s). Outputs `r2002_as_ms_grid/{hg,kb}.txt` (the full 5 x 5 grids).

## Outcome

HG002, by the primary's lead on `ms` (reads weighted to the sample; [n] = sampled decidable reads):

| `ms` lead | reads | primary right, of decidable | several copies fit, of decidable + several |
|---|---|---|---|
| below a rival | 528 | 0.950 [38] | 0.305 |
| 0 | 3,679 | 0.486 [34] | 0.987 |
| 1-5 | 1,846 | 0.840 [104] | 0.897 |
| 6-10 | 1,343 | 0.972 [281] | 0.649 |
| > 10 | 118,727 | 0.999 [14,739] | 0.035 |

KB3781: several copies fit 0.969 / 0.991 / 0.813 / 0.007 at 0 / 1-5 / 6-10 / > 10; at most 7 decidable reads inside the band
(not read); > 10: primary right 1.000 [20,643].

- **M1 HOLDS** (0.993 at `ms` lead 0). **M2**: 6-10 holds (0.972), **1-5 FAILS** (0.840). **M3 FAILS**: at 1-10 several-copy
  reads are 79% of (decidable + several). **M4 HOLDS** (0.994 [500]). All four as predicted.
- The two scores agree inside the band: 3,643 of the 3,679 `ms`-tied reads are also AS-tied; only 35 AS-tied reads have an
  `ms` lead. `ms` does not untie what AS ties.
- Where they disagree it is outside the band: 3,396 reads whose primary is below a rival on AS and more than 10 ahead on
  `ms`; the primary is right in 0.999 [487].
- The user's rule as stated does not stand (M2 at 1-5, M3). What the grid supports: `ms` lead 0-5 behaves like a tie (accept
  every place), 6-10 = the primary is right when the read can be judged but two thirds of those reads fit several copies of
  the individual, > 10 = placed.
- Limit that matters here: "several copies fit" includes the ties the truth cannot split (about 30% of the ties in row 1791).

# PREREG row 2267: seeding with ties within 5 and within 10 ms (2026-12-09)

## Current state
RUN 2026-12-09: does NOT contribute, the window stays 3. Final GTF, canonical row, six planted sets summed:

| arm | isoforms found | expressed copies found | false copies | isoform precision | WTC11 r2 exact chains | WTC11 r2 precision |
|---|---|---|---|---|---|---|
| default (3) | 838 | 391 | 93 | 0.783 | 20,062 | 0.6393 |
| G5 | 842 | 391 | 110 | 0.735 | 20,069 | 0.6389 |
| G10 | 842 | 391 | 125 | 0.702 | 20,073 | 0.6386 |

B1 holds narrowly for both (+4 planted isoforms, bar 3; real chains +0.03% / +0.05%, bar 0.1%). B2 fails for both:
false copies +17 / +32 (bar +2), planted precision -0.048 / -0.081 (bar -0.01); real precision holds.
Prediction "G5: no gain" wrong by one isoform; "G10 fails B2" right. Output `r2267_seed_gap_5_10/score.txt`.

Registered before any run. User question 2026-12-09: would widening the tie window of the seeding default
(every primary + every alignment within 3 `ms` of the read's best) to 5 or 10 contribute anything?

## Arms
`seedrule_bam.py --mode strict --mapq -1 --gap G`, then `assemble --seed-pool all`, snapshot driver and binaries of
row 2204 (the same as row 2243, so only G differs).
- S0 = G 3 (today's default; runs of row 2243 reused, not redone)
- G5 = G 5, G10 = G 10

## Data
- Planted sets of row 2243: seeds 2243-2245, scenarios E (every copy expressed) and S (half silent), six sets.
  They were looked at under G 3, never under G 5 / 10.
- Real: WTC11 r2 against RefSeq exact chains (`chainscore.py`).
- Scored on `x.final.gtf` (the bars) and `x.gtf` (reported), planted with `score.py --canonical`, CANONICAL row.

## Bars, each arm against S0
- B1 gain, any one of: >= 3 more planted canonical isoforms found (sum of six sets); >= 1 more expressed copy
  found; >= 0.1% more exact chains on WTC11 r2.
- B2 cost, all of: false copies (S sets, sum) <= S0 + 2; planted canonical isoform precision >= S0 - 0.01
  (pooled); WTC11 r2 precision >= S0 - 0.001.
- "Contributes" = B1 and B2 both hold. Anything else = does not contribute; the window stays 3.

## Predictions
G5: B1 fails (no gain; gap 4-5 is still about one site, few reads). G10: B1 fails or gains a handful of chains,
B2 fails on false copies (row 2204 arm V: +13 silent copies with everything within 10).

## Limits
Sample = reference on the planted sets (no private variants). One real sample. A pass makes a candidate, not a default.

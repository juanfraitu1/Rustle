# Row 2129: the third tier of the ranked list read from the assembler's tables (pre-registered 2026-12-04)

## Current state
Pre-registered before any cut against another tool was computed for the new tier. Result (row 2129): B1 and B2 hold; the user made `tables` the default on 2026-12-04 (`RUSTLE_RANKED_TAIL` unset = `tables`, 0 = off, 1 = the relaxed assembly).

## What is tested
Tier 3 of `PREFIX.ranked.gtf` today (`RUSTLE_RANKED_TAIL=1`, rows 1884 / 1891) = the multi-exon chains of one more assembly
with a one-read floor and four dropping rules off. The new opt-in `RUSTLE_RANKED_TAIL=tables` (`tools/ranked_list.py
--tail-tables`) reads the tier instead from tables the pipeline already writes: `PREFIX.polish_reasons.tsv` of the default
run, then the same table of the floor-1 run (every multi-exon row, every rule; the default run's row wins a chain), by
reads. No third assembly; each chain carries `dropped_by`.

**Already seen (row 2126, so not decided here):** on OR6737 and KB3781 (runs of row 1966) the tables hold 0.951 / 0.974 of
today's tier 3 and add 4% chains of their own; annotated share (RefSeq) both 2.2%, tier 3 only 1.9% / 1.7%, tables only
1.5% / 1.8%. The bar stated there (0.99 of tier 3, at most 1% extra) was MISSED: the new tier is another chain set.

**Not yet seen:** any ranked-list cut at another tool's output size with the new tier, and the new tier on a human or a
mouse sample.

## Runs (cached only; scorer `bench/ranked_tiers/tier_vs_rivals.py`, truth and rival outputs of row 1880's `sets.tsv`)
- Gorilla, like for like: OR6737 and KB3781, runs of row 1966 (`or.t98`, `kb.t98`: tiers 1-2, both tables and today's
  tier 3 from ONE run).
- Human, new tier only: HG002 and A119b, the `all` runs at today's defaults in `r2109_exon_share_threshold/t0.1/{hg,a1}`.
  Today's tier 3 exists for these two samples only at the defaults of 2026-11-22 (row 1884: HG002 at FLAIR's size 45,207
  correct against FLAIR's 38,489); that figure is context, not a like-for-like arm.
- Mouse, new tier only: heart, `r1991_two_read_copies/confirm/heart`.

## Bars, fixed now
- **B1 (the claim today's tier 3 carries).** HG002: the list with the table tier, cut at FLAIR's size, holds at least FLAIR's
  correct chains; A119b: the same. Predicted: holds on both.
- **B2 (gorillas, like for like).** At every other tool's output size the list with the table tier holds at least 0.99 of
  the correct chains of the list with today's tier 3. Predicted: holds (sizes inside tiers 1-2 are equal by construction).
- **B3.** Tiers 1 and 2 are the same lines in both lists (checked by the tool's self-check and by equal counts here).
- Reported, not a bar: size and annotated share of the table tier per sample; annotated chains gained and lost against
  today's tier 3, separately (gorillas); mouse heart at each tool's size.

## Reading
- B1 and B2 hold: `tables` is a candidate to stand for value 1. Which value, if any, becomes a default is the user's
  decision; nothing changes here.
- B1 fails: the table tier does not carry the HG002 statement; value 1 stays the only tier with that claim.

## Limits
Human and mouse have no like-for-like arm: today's tier 3 on today's defaults needs the relaxed assembly (HG002 about 20
minutes on one node, mouse heart about 5; not run, the user's call). RefSeq is the truth, as in row 1880; the ape RefSeq
caveat of that row applies. The ranking inside the tier (reads) is not tuned.

# PREREG row 2109: is there an exon-share threshold between 0.5 and 0 that transfers? (2026-12-04)

User, after row 2105 ("lets check all 3"). Workspace `r2109_exon_share_threshold`.

## Why
Row 2105: with the exon-sharing rule at 0.5 (default) recall off A119b is 0.43 - 0.52; with no rule it is
0.62 - 0.66 but human precision falls by 0.20 - 0.31. Nothing between was measured. Thresholds are a closed
class unless the choice is made on some samples and judged on others, so that is the design.

## What runs
The `families` stage only, on copies of row 2104's seven assemblies (as row 2105 Part B), with
`RUSTLE_MIN_EXON_SHARE` = 0.1, 0.2, 0.3, 0.4. Everything else as row 2104. Scoring unchanged
(`pairscore.py --wide-level eutheria`). Baseline S = row 2104 (0.5); N = row 2105 (0.0).

## Rule (fixed before any count)
- **Tuning samples:** A119b, WTC11 r1, OR6737.
- **Choice:** among the four thresholds, keep those with precision_wide >= S - 0.02 on all three tuning samples.
  t* = the kept threshold with the largest summed recall gain over S on the three. No threshold kept, or
  summed gain <= 0: the row ends, no candidate.
- **Held out:** HG002 and KB3781 (other individuals); WTC11 r2, r3 (replicates of a tuning sample).
- **H1 (t* transfers):** at t*, recall >= S + 0.03 and precision_wide >= S - 0.02 on HG002 AND KB3781, and on
  at least one of WTC11 r2 / r3.
- A pass makes a candidate, not a default.

Limit, said beforehand: every sample was already seen at 0.5 and at 0 (rows 2104, 2105), so "held out" here
means only that the threshold is not chosen on them.

## Prediction
No candidate. The truth pairs the gate drops have exon share near 0 (row 2104, after the fact), so 0.4 - 0.2
should gain little recall, and 0.1 should lose human precision. Either no threshold is kept, or t* fails H1 on recall.

## Cost
Four jobs, one node each, about 0.5 h: about 2 to 3 node-hours.

## Current state
Registered; jobs submitted 2026-12-04. No count yet.

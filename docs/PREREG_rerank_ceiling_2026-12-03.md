# PREREG row 2088: the ceiling of re-ranking a read's alignments (2026-12-03, report)

Registered before any count. `bench/o2_truth/own_genome_sim.py ceiling` with `OGS_RULES=2` (self-test passes).
Workspace `~/ws/r2088_rerank_ceiling`. Data and rules of row 2085's D1 (HG002 on CHM13); no new mapping.

## Question (advisor, through the user)
"minimap2 and the assembly are blind to a family-wise way of assigning reads: seeing what the other members support,
correcting errors or singling out PSVs would place a read more specifically." Every method of that kind chooses among the
read's alignments on the reference. Earlier tests of it (rows 1777, 1783, 2046, 2047) were scored on the older truth.
On the truth by place: how many wrongly placed reads have the right place among their alignments at all?

## What is counted
- The 597 reads whose CHM13 primary is at the WRONG place (row 2085 D1): the best `ms` of an alignment at the right place
  (of any possible origin copy) against the primary's: ties or beats it / within 10 / more than 10 below / none.
- The 124,828 reads whose primary is RIGHT: those with a family alignment at a WRONG place that ties the primary or is
  within 10: what a re-ranking rule can break.

## Gate
S0: the run reproduces row 2085's D1 (RIGHT 124,828, WRONG 597).

## Bars
- Z1: at least half of the 597 have the right place within 10 `ms` of the primary (ties included). Holds -> there is
  something for a family-wise rule to gain, and it gets its own registered test on these reads. Fails -> closed with the
  number.
- Z2 (reported): reads at risk per read that can be fixed (RIGHT primaries with a wrong-place alignment within 10,
  divided by Z1's count).

## Prediction
Z1 FAILS: about a third within 10 (a wrong primary is mostly a read whose right place is not among the alignments, or
far below). Z2 above 5.

## Limits
One individual, one reference; array level inside arrays (a wrong unit inside the right array is not counted as wrong
here, so the unit-level question is outside this ceiling); 3.5% of reads undefined.

## Current state (2026-12-03, 2 min)
S0 HOLDS (124,828 right, 597 wrong, as row 2085).
| the 597 reads with the primary at a wrong place: best alignment at the right place | reads | share |
|---|---|---|
| ties or beats the primary | 193 | 0.323 |
| within 10 of the primary | 166 | 0.278 |
| more than 10 below | 228 | 0.382 |
| none | 10 | 0.017 |
- Z1 HOLDS: 359 of 597 (0.601) are within reach of a re-ranking rule (I predicted about a third). 0.29% of all scored reads.
- Z2: 796 reads with a RIGHT primary have a wrong-place family alignment within 10 (466 tie or beat it): 2.2 at risk per
  read that can be fixed.
The contested pool is 1,155 reads; the primary is right in 796 of them (0.689), at exact ties in 466 of 659 (0.707).
A family-wise rule gains only if it is right more often than that on this pool; the most it can add is 359 reads.
Next (own registered row): such a rule on the contested pool.

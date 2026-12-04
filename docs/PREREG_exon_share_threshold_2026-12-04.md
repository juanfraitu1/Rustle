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
Run 2026-12-04 (jobs 4546046 - 4546049, 4 x 41 min = about 2.7 node-hours). Every log shows its threshold.

**No threshold is kept: the row ends, no candidate (as predicted). H1 is not judged.**
All four thresholds fail the precision bar on the tuning sample A119b (needs >= 0.833).

precision_wide / recall (0.5 = row 2104, 0 = row 2105):

| sample | 0.5 | 0.4 | 0.3 | 0.2 | 0.1 | 0 |
|---|---|---|---|---|---|---|
| A119b (tuning) | 0.853 / 0.763 | 0.812 / 0.764 | 0.802 / 0.767 | 0.790 / 0.776 | 0.790 / 0.778 | 0.698 / 0.788 |
| WTC11 r1 (tuning) | 0.764 / 0.453 | 0.751 / 0.457 | 0.748 / 0.453 | 0.590 / 0.540 | 0.577 / 0.540 | 0.479 / 0.624 |
| OR6737 (tuning) | 0.276 / 0.520 | 0.277 / 0.530 | 0.274 / 0.548 | 0.276 / 0.577 | 0.278 / 0.600 | 0.261 / 0.639 |
| HG002 | 0.770 / 0.425 | 0.762 / 0.423 | 0.756 / 0.481 | 0.710 / 0.514 | 0.713 / 0.523 | 0.574 / 0.650 |
| KB3781 | 0.287 / 0.440 | 0.287 / 0.444 | 0.274 / 0.444 | 0.284 / 0.509 | 0.296 / 0.551 | 0.279 / 0.630 |
| WTC11 r2 | 0.744 / 0.496 | 0.731 / 0.500 | 0.726 / 0.525 | 0.597 / 0.596 | 0.553 / 0.600 | 0.435 / 0.657 |
| WTC11 r3 | 0.767 / 0.494 | 0.741 / 0.500 | 0.734 / 0.513 | 0.610 / 0.598 | 0.593 / 0.601 | 0.517 / 0.636 |

Descriptive, no bar:
- A119b loses precision at once (0.853 -> 0.812 at 0.4: 84 more false pairs for 2 more true ones) and gains
  almost no recall at any threshold. 0.5 is where A119b is best; the other samples pay for it in recall.
- Human samples other than A119b: 0.4 and 0.3 change little (HG002 at 0.3: recall +0.056, precision -0.014);
  between 0.3 and 0.2 precision breaks (WTC11 -0.14 to -0.16) while recall rises by 0.07 - 0.09.
- Gorillas: recall rises steadily with no precision loss down to 0.1 (OR6737 0.520 -> 0.600, KB3781 0.440 ->
  0.551, precision unchanged); only 0 costs precision. Not a candidate under the registered rule (the choice had
  to hold on A119b and WTC11 too), and both gorillas were looked at here.
- My reason was partly wrong: I expected little recall from 0.4 - 0.2; 0.2 gains 0.06 - 0.10 on five samples.

## After the fact (2026-12-04, descriptive; user: "why A119b loses precision so quickly")
False pairs of A119b at 0.5 against 0.4 (`PAIRSCORE_FALSEDUMP`, workspace `r2114_hg002_good_seeding/a1_false`):
85 new, 1 gone. 84 of the 85 are ONE merge: the loci of GOLGA6L4, GOLGA6L9 and GOLGA6L10 join the family that
holds GOLGA6A-D, GOLGA8 (14 genes) and GOLGA2 (3 x 21 pairs + pairs among the joined loci). 73 of the 85 are
"related" by the scorer (same HGNC group or Compara at some level), none is counted as an older relative at the
wide level. So the drop 0.853 -> 0.812 is a single family merge of golgin relatives, not a general loss; the
row's rule (precision within 0.02 on A119b) failed on that one event. The verdict stands as registered.
Later steps on A119b (same method; new false pairs grouped into connected gene groups):

| step | new false | related | groups | largest groups |
|---|---|---|---|---|
| 0.5 -> 0.4 | 85 | 73 | 2 | GOLGA 84 |
| 0.4 -> 0.3 | 28 | 25 | 15 | ANKRD20A 8, HLA 4, BOLA / SLX 3 |
| 0.3 -> 0.2 | 46 | 42 | 14 | ZNF 13, TUBB 11, ZNF 4, ZNF 4 |
| 0.2 -> 0.1 | 1 | 0 | 1 | - |
| 0.1 -> 0 | 297 | 174 | 54 | GOLGA + AC091167 51, ZNF 51, ZNF 27, a mixed group 21 |

Only the first step is a single merge. 0.4 -> 0.2 is many small additions, nine in ten of them related genes;
the step to no rule is broad (54 groups) and four in ten of its pairs are unrelated genes.

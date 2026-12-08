# PREREG row 2206: a per-copy test at the bases that distinguish the copies (2026-12-07)

User /goal: "develop a per copy test at distinguishing bases by default. The layers use alignment scores, not a check that
reads carry this copy's own variants (the IsoCon and DuploMap standard). Test on CT47A1-4, which have 125-131 reads each."

## What exists and what is new
- Row 1870 (standalone, annotated copies): CT47A1-4 on A119b had 125-131 reads and none at a distinguishing base.
- Rows 2074 / 2075 (`bench/o2_truth/psv_labels.py`, stage switch `RUSTLE_O2_PSV=1`, opt-in): pairwise votes; `supported`
  holds (0.94-0.99 of supported places real), the sign of silence failed twice, so the label is one-sided.
- New, `PSV_RULE=3` in the same tool: a test per copy with two sides and counts.

## The test (frozen before the fresh sets)
Reads = the near-tied reads of the stage's tie table (AS gap <= 10) with a record at two or more loci. Per read, over the
read positions that all of its tied records cover by = or X and where they do not all mismatch: mismatches per copy.
The read CARRIES a copy that alone has the fewest, FITS every copy that shares the fewest, LACKS a copy with more.
Reads that tell no copy from another are not counted. Per copy: own (carry), fit, lack.

| label | rule |
|---|---|
| supported | own >= 2 and P(Binomial(own + lack, 0.002) >= own) < 0.001 |
| not_carried | fit = 0 and lack >= 59 (upper bound on the copy's share of the reads, 95%: 1 - 0.05^(1/lack) <= 0.05) |
| identical | own = 0 and (fit > 0 or lack = 0): the reads that fit it fit another copy as well |
| unconfirmed | the rest |

Columns `own_reads`, `fit_reads`, `lack_reads`, `own_share_max`. Substitutions only; bases of the reference copies.

## Development (seen data, not evidence)
Seeds 2138-2140 (row 2138's sets) and A119b chrX. Two rules were dropped there: "a base that is this copy's alone"
(CT47A2-6 have none) and "no read carries it alone" for `not_carried` (it called 164 of 573 expressed loci at 60 reads,
because identical expressed siblings share every read). With the rule above: supported 103 of 104, 187 of 188, 241 of
242 expressed at 3 / 10 / 60 reads; not_carried 12 of 12 silent, all at 60 reads. 59 is the value the 0.05 bound gives,
not a fitted one (20 gave 37 of 42, 10 gave 55 of 62).

## Test
Planted sets, fresh seeds 2206, 2207, 2208 x 3 / 10 / 60 / 200 reads per isoform x E (all expressed), S (half silent),
stage at defaults, every labelled locus with truth (`PSV_ALL=1`), pooled over seeds.

| bar | holds when |
|---|---|
| B1 | supported loci are expressed: >= 0.95 at every depth |
| B2 | not_carried loci are silent: >= 0.90, pooled over the four depths (fewer than 20 loci = too few to judge) |
| B3 | expressed loci called not_carried: <= 0.01 at every depth |

DEFAULT (the user asked for it): if B1 and B3 hold, `RUSTLE_O2_PSV` unset = on with this rule (`=0` off). If B2 fails or
is too few, `not_carried` is still written but documented as unjudged.

## Prediction (mine)
B1 and B3 hold. B2 holds if it reaches 20 loci; I expect it to (200-read sets).

## Described, no bar
- CT47A on A119b (stage run of row 2087, whole genome): expected from development CT47A1 `not_carried` (87 reads lack it,
  share <= 0.034), CT47A3-6 `identical`, CT47A2 and CT47A7 `identical` (a second sequence fits them with others), none
  `supported`. This differs from row 1870's wording "CT47A1-4": on today's run only A1 has a base no read carries.
- HG002 against the truth by place of row 1785 (`score-hg`): supported -> a read originates there.
- Run time on A119b and HG002; label counts.

Limits: sample = reference on planted sets; no indels; a copy absent from the reference cannot be supported.

## Result (2026-12-07, jobs 4563751 and 4563943)
Fresh seeds 2206-2208, every labelled locus with truth, pooled over seeds:

| reads | supported: expressed / silent | not_carried: expressed / silent | expressed loci called not_carried |
|---|---|---|---|
| 3 | 103 / 2 (0.981) | 0 / 0 | 0 of 532 |
| 10 | 188 / 2 (0.989) | 0 / 2 | 0 of 540 |
| 60 | 237 / 2 (0.992) | 0 / 10 | 0 of 561 |
| 200 | 274 / 2 (0.993) | 2 / 23 | 2 of 578 (0.003) |

**B1 HOLDS, B2 HOLDS (35 of 37 = 0.946), B3 HOLDS.** Predictions right. The default is on (`RUSTLE_O2_PSV`, `=0` off).

CT47A on A119b, whole genome (about 93-95 near-tied reads per copy):

| copy | carry it alone | fit it (with others) | lack it | label |
|---|---|---|---|---|
| CT47A7 | 0 | 10 | 80 | identical |
| CT47A6, A5, A4, A3 | 0 | 90 | 0 | identical |
| CT47A2 | 0 | 62 | 28 | identical |
| CT47A1 | 0 | 3 | 87 | identical |

No copy is supported. My expectation that CT47A1 would be `not_carried` was wrong: three reads fit it together with the
other copies. The counts say what the label cannot: A1 and A7 are lacked by nearly all reads, A3-A6 cannot be told apart.
A second read sequence (about 20 reads) mismatches every reference copy at least once (not followed up).

Real data, described:
- HG002 on CHM13 against the truth by place (row 1785): supported 262 expressed / 173 silent = **0.60**; not_carried 1 / 2;
  expressed loci called not_carried 1 of 506. The test reads the reference copies' bases; in another individual a read can
  carry a reference copy's bases and come from elsewhere.
- Labels: A119b 3,555 supported, 62 not_carried, 3,232 identical, 3,964 unconfirmed (276 s on 72 threads); HG002 1,120 /
  17 / 1,191 / 1,361 (122 s).

Deviations: the first job's label step failed on the tie table's new fifth column (one-line read fix; labels recomputed on
the job's stage outputs), and the binomial overflowed at thousands of reads (now in logs; planted labels byte-identical on
three sets checked). The rule did not change.

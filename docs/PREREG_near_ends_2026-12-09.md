# PREREG row 2263: intron ends held by two bases (`graph_compare.py --near-ends`, opt-in) (2026-12-09)

## Current state
Registered after the code and its self-test, before the flag ran on any family graph. Outcome: see the end of this file.

## Why
Row 2260's addendum: of 27,347 junction pairs that a direct alignment lays on each other and the graph does not give
one junction, 27,327 differ at the base where an exon ends; in 0.88 the next bases into the exons are joined.
User 2026-12-09: "yes lets implement the repair".

## The rule (docstring of `bench/pan_graph/graph_compare.py`)
With `--near-ends` (implies `--by-position`) an intron end is held by the exon's end base and the next base into the
exon. Two ends sharing either base are one end (joined through a third copy included). An end is carried to copy B
wherever B passes either base, at the matching position; the carrying rule of row 2261 is otherwise unchanged.

## Data
Row 2249's graphs and scorer; `pos` = the `--by-position` arm of row 2261. Four confirmation families judged for N2
and N3, all eleven graphs for N1. All seen: a pass makes a candidate.

## Claims
- N0 (gate): `--by-position` without `--near-ends` gives row 2261's `g2g.tsv` / `g2s.tsv` byte for byte.
- N1: pairs of introns that one alignment record lays on each other (row 2260's definition, 262,344 pairs) are one
  junction in >= 0.97, pooled (0.896 with one base per end).
- N2: silent copies against the hidden models: precision >= `pos` - 0.02 (0.748) and recall >= `pos` (0.326).
- N3: the nearest spliced copy uses a share of the carried junctions >= `pos` - 0.02 (0.822).

## Predictions (mine)
N0 holds. N1 holds, about 0.985. N2 holds: precision about equal, recall 0.33-0.34. N3 holds and rises (0.84-0.87),
since junctions that differed at one base now count as used.

## Described, no bar
Seven development families; pairs of introns of two copies given one junction that no alignment record lays on each
other (`graph_pairs` of row 2260), which shows how much the rule joins beyond direct alignment.

## Outcome
First run 2026-12-09 (job 4591383; `r2263_near_ends/score.{pos,near}.*.txt`, `pairs.tsv`), the rule as registered:
- N0 HOLDS (eleven families byte-identical to row 2261).
- N1 HOLDS: 262,334 of 262,344 direct pairs are one junction (1.0000; 0.8958 with one base per end). Pairs of introns
  given one junction: 301,593 v 262,952, so 39,259 pairs are joined that no single alignment record lays on each other.
- N2 FAILS: precision 0.750 v 0.748, recall 0.309 v 0.326 (prediction wrong).
- N3 HOLDS: 0.816 v 0.822 (I predicted a rise; it fell; carried 5,083 v 5,397).
- Cause looked at on TBC1D3 and NPIP (description): of the junctions `pos` carried and `near` did not, about half have
  two places one base apart for one end on the target copy (the end base says p, the next base says p - 1: an
  insertion or deletion beside the exon's end); the rest have far places (an end now holds the end bases of several
  copies, and a folded target passes one of them elsewhere).

### Amendment 1 (registered before its run; post hoc on seen families, so a pass is weaker than a first pass)
Carrying only: an end is carried where the target passes one of its END bases; the next bases are used only when it
passes none. Which introns are one junction (N1) is untouched. Same bars N2, N3 against `pos`. Prediction: N2 holds
narrowly (recall 0.33-0.34, precision about 0.74), N3 holds.

## Outcome of Amendment 1
Run 2026-12-09 (job 4591436; `r2263_near_ends/score.near2.{conf,dev}.txt`).

| four confirmation families | node (row 2249) | by position (row 2261) | near ends, as registered | near ends, Amendment 1 |
|---|---|---|---|---|
| nearest copy uses / carried | 4,421 / 5,382 (0.821) | 4,434 / 5,397 (0.822) | 4,149 / 5,083 (0.816) | 4,416 / 5,384 (0.820) |
| silent copies v hidden models, precision | 0.741 | 0.748 | 0.750 | 0.754 |
| the same, recall | 0.312 | 0.326 | 0.309 | 0.334 |
| whole chains carried / equal to a hidden chain | 62 / 8 | 46 / 8 | 42 / 4 | 48 / 9 |

- N2 HOLDS under Amendment 1 (precision 0.754, recall 0.334); N3 HOLDS (0.820). Predictions right this time.
- Seven development families (description): 0.765 nearest-copy use, silent copies 0.810 / 0.533 (by position 0.771,
  0.811 / 0.530); TBC1D3 recall 0.643 v 0.683, XAGE 0.328 v 0.230.
- Reading: with two bases per end every junction pair of direct alignment is one junction (1.0000 v 0.8958), which
  is what the repair was for. What is carried to other copies gains under one point of recall; the nearest-copy share
  does not rise (my first prediction), because a junction whose end base was missing on the other copy was not
  counted as carried before either. The code holds Amendment 1's rule. Opt-in; default unchanged; all families seen
  and the amendment was written after a first look.

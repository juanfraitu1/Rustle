# PREREG row 2265: near ends without joining through a third copy (`graph_compare.py --near-direct`, opt-in) (2026-12-09)

## Current state
Registered after the code and its self-test, before the flag ran on any family graph except the two debug graphs
(XAGE, CT47A, where it adds no pair). Outcome: see the end of this file.

## Why
Row 2264, part B and its addendum: of the junction pairs joined beyond direct alignment, those the graph already
joins with one base per end are the same site in 0.720, those joined only by `--near-ends` in 0.302 (TBC1D3 2 of
104). `--near-ends` makes classes of ends, so two introns become one junction through a third copy. User 2026-12-09
(question dialog): test near ends without third-copy joining on a fresh unseen panel.

## The rule (docstring of `bench/pan_graph/graph_compare.py`)
`--near-direct` (implies `--by-position`): an intron end is held by the exon's end base and the next base inward, as
with `--near-ends`; two introns are one junction only when at each end they themselves share one of the two bases. A
junction is carried by its own two bases, the end base first. `--near-ends` and every other mode are unchanged.

## Data
Fresh panel, fixed by row 2264's rule: the 20 families left in the same pool after its panel, in md5 order: AMY,
PRR20, ANKRD20A, POTE, FRG2, GAGE, TSPY, LILR, CTAGE, UGT2B, DEFB, TP53TG3, CSAG, PSG, ZNF705, CDY, MAGEA, SPANX, DAZ,
USP17L. No splice graph of them was built before. Graphs, hidden models and scorer as rows 2249 / 2264. Arms `old`,
`node`, `pos`, `near`, `direct`. At least 10 graphs must build; a graph that does not build is reported.

## Claims (panel pooled; for `--near-direct`)
- F1: `node` is byte-identical to row 2249's tool on every graph.
- F2: every distinct intron of `tx.gtf` is a junction of its copy.
- F3: junction pairs that one alignment record lays on each other are one junction in >= 0.97.
- F4: silent copies against the hidden models: precision >= `node` - 0.02 and recall >= `node`.
- F5: the rule's own additions (pairs it makes one junction that one base per end does not and that no alignment
  record lays on each other) pass row 2264's local-alignment test in >= 0.90 of a sample of 3,000 (seed 2265), with
  the gates direct pairs >= 0.95 and swapped pairs <= 0.05. With fewer than 100 such pairs on the panel F5 is "not
  judgeable" and the count is given.
The same for `--near-ends` beside it, and F5 on the eleven seen graphs (design data) and on row 2264's panel:
description. The 0.72 of the graph's own joins is a property of the graph, outside this rule.

## Predictions (mine)
F1, F2 hold. F3 holds (0.99, a little under `--near-ends`). F4 holds. F5 uncertain: the additions will be few; I
lean to a pass at 0.85-0.95 and would not be surprised by a narrow fail.

## Outcome

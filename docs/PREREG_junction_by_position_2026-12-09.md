# PREREG row 2261: a junction by its position on the copy's path (`graph_compare.py --by-position`, opt-in) (2026-12-09)

## Current state
Registered after the code and its self-test, before the flag ran on any family graph. Outcome: see the end of this file.

## Why
Row 2260: where a copy passes one graph base more than once, a junction held as a pair of nodes is merged with another
intron of its copy or lost (466 of 10,799; first written 392 of 9,799, a summing slip), and no seqwish setting repairs it. User 2026-12-09: "lets define a junction by
its position on the copy's path, lets use it as a different strategy under a flag".

## The strategy (in the docstring of `bench/pan_graph/graph_compare.py`)
A copy's junctions = the introns of its transcripts in `tx.gtf`, at their own positions. Shared between two copies =
same two graph bases at the intron's ends, same direction. Carried to copy B at the positions where B passes those
bases: once each = one intron; n times each in alternating order = n introns (tandem units); otherwise not carried.
Without the flag nothing changes.

## Data
The graphs of row 2249 as they are: judged on its four confirmation families (NPIP, GOLGA8, GOLGA6L, JMJD7-PLA2G4B;
hidden RefSeq models of silent copies in `truth.gtf`), described on its seven development families. All eleven were
seen; a pass makes the flag a candidate, the default is the user's call. Scorer: row 2249's `score.py`, unchanged.

## Claims (four confirmation families pooled; `node` = today's rule rerun beside it)
- Q0 (gate): without the flag `g2g.tsv` and `g2s.tsv` are byte-identical to row 2249's.
- Q1: by position every intron of `tx.gtf` is a junction of its copy (own junctions = distinct introns per copy).
- Q2: the nearest spliced copy uses a share of the carried junctions not below `node` - 0.02 (`node` 0.821).
- Q3: silent copies against the hidden models: recall above `node` (0.312) and precision not below `node` - 0.02 (0.741).

## Predictions (mine)
Q0, Q1 hold. Q2 holds (about equal). Q3 holds narrowly: recall 0.32-0.36, precision 0.72-0.75; the gain is small
because most hidden junctions are missed for lack of a spliced relative, not for folding.

## Described, no bar
The seven development families; junctions carried to several places; whole chains; `maj_` columns.

## Outcome
Run 2026-12-09 (job 4591355; `r2261_junction_by_position/score.{node,pos}.{conf,dev}.txt`).

| four confirmation families | node (today) | by position |
|---|---|---|
| own junctions of spliced copies | 5,964 | 8,130 |
| copies counted as spliced | 552 | 573 |
| nearest copy uses / carried | 4,421 / 5,382 (0.821) | 4,434 / 5,397 (0.822) |
| silent copies v hidden models, precision | 0.741 | 0.748 |
| the same, recall | 0.312 | 0.326 |
| whole chains carried / equal to a hidden chain | 62 / 8 | 46 / 8 |

- Q0 HOLDS (all eleven families byte-identical without the flag).
- Q1 HOLDS: 8,130 = the distinct introns of `tx.gtf` (row 2260's count). The node rule sees 5,964 of them as a copy's
  own junctions; 21 copies whose every junction it loses are spliced copies by position.
- Q2 HOLDS: 0.822 v 0.821.
- Q3 HOLDS: recall 0.326 v 0.312, precision 0.748 v 0.741. The silent sets differ (240 v 257 copies with a hidden
  model, because 21 copies moved to spliced), so the two lines are not on identical copies.
- Described, seven development families: own junctions 2,669 v 2,387; nearest-copy use 0.771 v 0.770; silent copies
  unchanged (0.811 / 0.530) except SPATA31; CT47A 13 v 11 carried.
- Not counted: how many junctions were carried to several places.
- Reading: by position a copy keeps all its own junctions (the node rule hid 1 in 4 in the large families); what is
  carried between copies barely moves. Predictions right. Opt-in; no driver switch yet; default unchanged.

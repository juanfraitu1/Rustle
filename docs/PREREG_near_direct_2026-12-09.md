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
Run 2026-12-09 (job 4591629; workspace `r2265_near_direct`: `score.{old,node,pos,near,direct}.panel.txt`,
`own.panel.tsv`, `extra.{panel,seen,panel1}.txt`). All 20 graphs built.

| fresh panel, 20 families, pooled | node | by position | near ends | near direct |
|---|---|---|---|---|
| own junctions of spliced copies | 2,989 | 4,000 | 4,000 | 4,000 |
| nearest copy uses / carried | 0.805 | 0.808 | 0.803 | 0.802 |
| silent copies v hidden models, precision | 0.734 | 0.734 | 0.736 | 0.733 |
| the same, recall | 0.453 | 0.477 | 0.498 | 0.490 |
| direct junction pairs given one junction | | 0.943 | 0.997 | 0.978 |
| own additions that are the same site | | | 1,696 / 1,839 (0.922) | 1,495 / 1,631 (0.917) |

- F1 HOLDS (20 of 20). F2 HOLDS (4,002 of 4,002). F3 HOLDS (0.978). F4 HOLDS (0.733 / 0.490 against 0.734 / 0.453).
- F5 HOLDS as registered: gates 0.992 and 0.0007; own additions 1,495 of 1,631 (0.917). It is carried by one family:
  DAZ 1,326 of 1,332 (a gene built of repeated exons, where the test cannot tell units apart); the other four
  families give 169 of 299 (0.565; ANKRD20A 21 of 116, POTE 127 of 154, LILR 7 of 15, UGT2B 14 of 14).
- Design data (the eleven seen graphs): own additions of near direct 883 of 3,000 (0.294), of near ends 817 of 3,000
  (0.272). The variant does NOT repair what row 2264 found: my reading "joined through a third copy" was wrong; two
  introns that themselves share only the next base are mostly not the same site there (TBC1D3 6 of 380,
  JMJD7-PLA2G4B 16 of 202, GOLGA6L 599 of 1,955). Row 2264's panel: 0.977 (ANKRD36, NBPF: repeated exons again).
- Reading: by position is the rule to recommend. It keeps every junction of a copy, raises recall on hidden models on
  two unseen panels (0.437 to 0.448; 0.453 to 0.477) at equal precision, and adds no joining of its own. Two bases per
  end recover the pairs that differ at the end base (0.94-0.95 to 0.98-1.00 of direct pairs) and add recall (0.490 /
  0.498), but what they join beyond direct alignment is the same site only in repeat-built families by a test that
  cannot judge those; outside them 0.3-0.6. Both two-base flags stay opt-in and are not recommended for sharing
  statements. No default changes; do not tune further on these 47 families.

## After the run: user decisions 2026-12-09
**DEFAULT 2026-12-09 (user):** junctions are held by position. `graph_compare.py` (g2g, g2s, stage, so the opt-in `graphcmp` stage too) and the `junctions.tsv` of `gene_graph.py` use it without a flag; `--node-pairs` / `PAN_JUNCTIONS=node` give the node rule back, the node table is still written as `junctions.node.tsv`. `--near-ends` / `PAN_JUNCTIONS=near` stay opt-in; `--near-direct` is removed (no better than `--near-ends`). `gene_graph.py`'s summary has a new last column `folded` (share of the loci's bases on a node the same locus passes more than once). Checked: both self-tests; on AMY, DAZ, POTE, GAGE the default equals the stored `--by-position` output and `--node-pairs` / `--near-ends` their stored outputs byte for byte; `folded` equals `graph_information.py` on five families. Consequence: `family_splicing.py` now reads the position table, so row 2087's lineage figure is 0.622 by default (0.639 with `PAN_JUNCTIONS=node`).

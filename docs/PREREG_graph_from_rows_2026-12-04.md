# PREREG row 2130: one variation graph per family, built from the counted rows of the copy table (2026-12-04)

Step 5 and criterion 4 of the goal the user set on 2026-12-04. Written while the judged run of row 2124 was still
queued: no table of that run and no graph had been seen. Workspace `r2130_graph_from_rows`;
`blocks_units.py famgraph SPECIES.tsv AGE ROWS.tsv OUT_DIR FAMILY` on row 2124's `final_FAMILY/rows.tsv`.

## What is built (fixed here)
One sequence per counted row (kind `member` or `whole`) of the six genomes, on the row's strand, widened to the span
of the members at the row; the annotated transcripts of those members as paths. Graph by `gene_graph.build` as in
rows 2087 / 2107 (minimap2 asm20 pair by pair, seqwish, `vg rna`). Flagged fusion partners are not members.
A family is a **recent expansion** when at least half of its copies with a class are `specific` (row 2082's classes).

## Families
Judged: CTAGE, SPDYE, FAM90A, ANKRD20A (the unseen families of row 2124; no graph of them exists). Description:
MAPKBP1, SPTBN5, CT47A, TBC1D3 (designed-on for the table; MAPKBP1 has a unit graph of ratio 1.10 in row 2108).

## Claims (four judged families)
- **V1:** in every family at least 0.99 of the members' annotated transcripts are paths of the graph.
- **V2:** for every judged family that is a recent expansion, graph size <= 1.5 x the longest row.
Predicted: V1 holds. V2 FAILS: a family across six genomes holds subfamilies and flanks that do not align at asm20,
so the graph is several copies long; the 1.5 of rows 2107 / 2108 was for single duplication units. If no judged
family is a recent expansion, V2 is not judgeable.

## Limits stated beforehand
Assembled transcripts are not added as paths (annotated members only), so unannotated `whole` rows enter as sequence
without a transcript. Graph size counts the spliced graph of `vg rna`. A family whose table has more than 400
counted rows is not built (pairwise alignment grows with the square); it is then reported as not built.

## Result (2026-12-05, built on the login node, `r2130_graph_from_rows/g_FAMILY/`)
Counting fix after the first print: a member lying in two rows had its transcripts counted twice (ANKRD20A "151 of
110"). The count is now per distinct member transcript, recounted from the same graphs (`graph.json`, `tx_distinct`).

| family | recent expansion | counted rows | members with a row | member transcripts as paths | graph / longest row |
|---|---|---|---|---|---|
| CTAGE | no (5 of 66 specific) | 72 | 67 of 67 | 264 of 264 | 1.29 |
| FAM90A | yes (173 of 181) | 145 | 204 of 204 | 214 of 214 | 1.01 |
| ANKRD20A | yes (39 of 74) | 145 | 92 of 93 | 109 of 110 (0.991) | 3.41 |
| SPDYE | yes (67 of 108) | 187 | 150 of 151 | 277 of 283 (0.979) | 2.65 |
| MAPKBP1 (description) | | 30 | 29 of 30 | 68 of 70 | 1.37 |
| SPTBN5 (description) | | 35 | 36 of 36 | 41 of 41 | 1.16 |
| CT47A (description) | | 45 | 25 of 25 | 32 of 32 | 0.21 |
| TBC1D3 (description) | | 107 | 88 of 88 | 299 of 299 | 3.26 |

- **V1 FAILS** (predicted to hold): SPDYE 0.979; the other three are at or above 0.99. All six missing
  transcripts belong to one orangutan member (LOC129051005) that no row of any kind holds; the one missing in
  ANKRD20A is likewise a member without a row (ANKRD20A11P). So V1 fails through reach, not through the graph.
- **V2 FAILS** (as predicted): FAM90A 1.01, but ANKRD20A 3.41 and SPDYE 2.65.

**Reading.** The rows do build a graph that carries the members' transcripts (1,304 of 1,313 over the eight
families). Graph size stays near one copy where the family is one duplication unit (FAM90A, SPTBN5, MAPKBP1,
CTAGE) and is about three copies long where the rows hold subfamilies or different flanks (ANKRD20A, SPDYE,
TBC1D3). CT47A's graph is smaller than its longest row because tandem units inside a row fold onto each other, so
the ratio is not a clean measure for joined rows.
Not checked: why ANKRD20A and SPDYE are three copies long (subfamilies or flanks); assembled transcripts as paths;
graphs for the unannotated `whole` rows judged on their own.

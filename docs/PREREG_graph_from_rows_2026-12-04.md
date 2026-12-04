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

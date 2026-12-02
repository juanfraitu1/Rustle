# PREREG: the exon graph of a family judged per gene, relatives counted as members (register 2025, 2026-12-01)

## Current state
Registered before any result. `bench/o2_truth/graph_recruit.py genes`, workspace `r2025_graph_genes`.
RUN 2026-12-01 (job 4528219): N and F fail; NPIP cohesion holds on three samples, separation on HG002 only. Result in the register row; `r2025_graph_genes/{a1,hg,wtc1}.txt`, `posthoc_outsiders.txt` (after the result).

## Question (user, after row 2024)
Row 2024's exon graph, judged per gene from the start and with the family's annotated relatives counted as members, as a
registered test that NPIP (and each mainstay) is a gene family by its graph.

## Method
- Graph and score as row 2024 (exons only, seed = the stage's family, line 0.30). A gene's score = its best locus.
- named = gene named by the family's pattern. relative = a gene that `chm13.related.relations.tsv` lists with a named gene
  (any relation but readthrough) or that has a named gene's `related_group`. outsider = any other annotated gene.
  The relatives come from the annotation table as it is, not from the names seen in rows 2023 / 2024.
- Samples: A119b and HG002 (their scores were seen in row 2024: per-gene NPIP counts 19 of 19 with 9 outsiders, 11 of 12
  with 0, under the narrow truth) and WTC11 r1 (`r2015_editing_fold_v2/wtc1/g`), not used for any graph before.
  Families with fewer than 3 named genes assembled are not judged.

## Claims
- K1 cohesion: >= 0.80 of named genes are on the graph. K2 separation: >= 0.80 of annotated genes on the graph are named or
  relatives. Judged per family and sample.
- N (the headline): NPIP meets K1 and K2 on all three samples.
- F: on A119b at least 9 of the 13 families meet both.

## Predictions
K1 holds for NPIP everywhere. K2 for NPIP holds on HG002 and FAILS on A119b (about 0.7: SMG1 pseudogene exons and
clone-named genes are not listed relatives), so N fails. WTC11 judges NPIP and perhaps TBC1D3 only. F: 8 or 9, uncertain;
GOLGA6L and SPATA31 fail K1.

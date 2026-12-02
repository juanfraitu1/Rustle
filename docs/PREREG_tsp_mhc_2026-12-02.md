# PREREG r2065: MHC sites of row 2064 with a global window aligner (2026-12-02)

User: "lets run the next step" (after row 2064: 76 of 78 human-Pan MHC sites never reached the tree test because their
chimp / bonobo +-300 bp windows did not align with minimap2 asm20).

## Input and rule
Row 2064's windows (`r2064_tsp_trees/{q,t}.fa`, `sites_tree.tsv`), the eight cross-genus pairs. Each window of X2, Y1, Y2
aligned to X1's with Biopython 1.88 `PairwiseAligner` (global, end gaps free, match 2 / mismatch -3 / open -5 / extend -2,
both strands, best score). Aligned = >= 0.90 of X1's window covered AND identity >= 0.75 for all three. Tree test and PASS
unchanged (allele >= 1 AND species == 0). `bench/ape_tsp/tsp_trees.py realign`, workspace `r2065_tsp_mhc`.

## Bars (order fixed)
- A0 (reach): >= 0.80 of the 78 human-PTR + human-PPA MHC sites align. If not: stop, MHC stays untested.
- A1 (consistency): on human-Pan sites row 2064 tested with asm20, the verdict (PASS / fail) agrees on >= 0.90.
- G1 (control, re-asked): >= 0.50 of the aligned human-Pan MHC sites PASS.
Reported: class I (HLA-A, -B, -C) vs class II separately; human-Pan non-MHC sites that row 2064 could not align; Pongo pairs.

## Prediction
A0 and A1 hold. G1 is a coin toss overall, split by class: class II (DQA1, DQB1, DRB1) mostly PASS, class I mostly fail,
because human and chimp class I alleles mostly group by species (fast lineage turnover) while class II lineages are
shared. A non-MHC gene passing among the newly aligned sites would surprise me.

## Current state (2026-12-02)
Pre-registered. Seen before the run: a code check on the first 15 PTR-PPA windows (a within-genus pair, not judged here).

Read (job 4534051; `r2065_tsp_mhc/realign.tsv`). A0 HOLDS (66 of 69, 0.957), A1 HOLDS (57 of 57), G1 FAILS (0 of 66: each MHC window has at least one species column). My class II prediction was wrong. Post hoc only: allele columns outnumber species columns by > 2x (and >= 3) at HLA-B human-chimp, HLA-DQA1 / -DQB1 human-bonobo and human-Bornean orangutan; outside MHC only a paralog (PSG9) and repeats the filter missed (AHNAK2, KRTAP10). The strict rule is too strict for MHC windows; any looser rule must be checked on data it was not fitted on.

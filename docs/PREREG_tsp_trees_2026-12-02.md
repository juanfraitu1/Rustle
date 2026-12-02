# PREREG r2064: repeat filter and local gene trees for the shared sites of row 2060 (2026-12-02)

User: "Let's do the next step" (after row 2060: MHC found; the excess outside MHC sits in repeated coding blocks).

## Input
Row 2060's 5,082 shared sites (`r2060_ape_tsp/out/shared_sites.tsv`, all ten species pairs), its CDS alignments and the ten
haplotype genomes. `bench/ape_tsp/tsp_trees.py`, workspace `r2064_tsp_trees`.

## Rule (fixed here)
- Repeat filter: drop a site when any 20-mer of the human CDS covering it occurs more than once in that CDS.
- Tree test: +-300 bp genomic window around the site on each of the four haplotypes (X1 X2 Y1 Y2), X2 / Y1 / Y2 aligned to
  X1 (minimap2 asm20, >= 0.90 of the window). Columns other than the site that split 2:2 support grouping by species, by
  allele, or the third grouping (noise baseline). PASS = allele >= 1 AND species == 0.

## Bars (order fixed)
- F0 (filter does its job): drops >= 0.80 of the sites in MUC4, C17orf97, MUC2, MUC21, DSPP, AHNAK2 AND <= 0.20 of the
  MHC sites (HLA-A, -B, -C, -DRB1, -DQA1, -DQB1, -DPA1, -DPB1).
- G1 (control): >= 0.50 of the tested MHC sites in human-PTR and human-PPA together PASS.
- G2 (signal): >= 1 non-MHC gene with a PASS site in human-PTR or human-PPA. Each such gene is named; total allele
  columns of those sites are compared with the third-grouping columns (if allele <= other the pass is noise-level).
Reported only: every pair (within-genus pairs pass through incomplete lineage sorting, not selection), Pongo pairs.

## Prediction
F0 holds. G1 holds (~0.6-0.8; MHC alleles are old and divergent). G2: 0-3 non-MHC genes, most passes resting on a single
allele column, at or near the noise level; OAS1 is the one I would bet on, at even odds.

## Current state (2026-12-02)
Pre-registered. Seen before the job: a dry run on the first 15 PTR-PPA sites (a reported-only pair) to check the code.

Read (job 4534024, 4 min; `r2064_tsp_trees/summary.txt`, `sites_tree.tsv`). F0 HOLDS (0.917 of repeat-gene sites dropped, no MHC site). G1 FAILS as registered, but on the method: 76 of 78 human-Pan MHC sites have no window alignment (divergent MHC windows defeat minimap2 asm20 at 600 bp; one HLA-C site checked by eye in `win.paf`). G2 FAILS: no non-MHC human-Pan site passes; human-chimp sites show 98 species columns and 0 allele columns. The test works where windows align: Sumatran-Bornean orangutan 1,556 of 3,003 sites pass. My prediction (G1 holds) was wrong for a technical reason.

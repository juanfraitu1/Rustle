# PREREG row 2145: are the "real paralogue" false pairs real by alignment? (2026-12-05)

User /goal, step 2. In `docs/partner_genes/no_true_pairs_classed_2026-12-05.tsv` I classed 62 pairs as real
paralogues and 6 as unnamed copies FROM NAMES and two truth columns. This row checks them with sequence. Written
before any alignment of these pairs. Workspace `r2145_truth_level_alignments`; tool
`bench/o2_truth/pair_alignments.py`.

## Method (frozen)
For each gene of the table: the spliced sequence of its ANNOTATED exons (CHM13 annotation of the scorer, not the
assembly). All sequences against all, `minimap2 -c -x asm20 -N 500 -p 0.05` (the scorer's own setting for
non-coding pairs). A pair HOLDS when some record covers >= 0.50 of the shorter sequence; its identity is reported.
A gene name with several annotated ids: the pair holds if any id pair does.

## Claims
- **V1:** of the 62 pairs classed real paralogues (44 named family + 18 KRAB zinc fingers), >= 0.85 hold.
  Predicted: holds; misses among old families (OR, TMEM14, H4C are short or diverged).
- **V2:** of the 6 unnamed copies, >= 4 hold. Predicted: holds.
- **V3 (control):** of the 31 pairs classed unrelated (24 of the nine-gene cluster + 7), <= 0.20 hold.
  Predicted: holds.
Headline = V1 and V3. Described: the 10 segment-sharing pairs and the 2 pseudoautosomal pairs; identity per class.

## Limits stated beforehand
asm20 finds little under about 0.75 identity, so an old real paralogue can fail for age, not for being wrong; the
bar leaves room for that. Coverage of the shorter sequence lets a short gene inside a long one hold. This checks my
classes, not the family stage: the stage joined these loci by its own alignment of the assembled loci.

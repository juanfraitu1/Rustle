# PREREG row 2141: does the hierarchy's fusion label explain the stage's false pairs? (2026-12-05)

Applies `docs/NESTING_FAMILY_SD_DUPLICON.md` to the open finding of `docs/GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md`:
the stage's false pairs sit on one partner gene per family (PKD1 in NPIP, USP6 in TBC1D3), and three member filters
by share failed. In the duplicon model such a gene is a **fusion locus**: a member whose exons lie on duplicons owned
by two families (`fusion_kind` = `fusion` or `foreign_only` of `mcl_families --emit-hierarchy`; no threshold).
Written before any table of this row exists. Workspace `r2141_fusion_label_false_pairs`. Uses row 2140's hierarchy
tables; not runnable if row 2140 is not.

**A LABEL, not a filter:** no member is removed, the family tables are untouched. Near a closed class, said openly:
rows 2023 - 2030 closed fusion labels from base share on a variation graph. This label has another source (DupMasker
ownership) and no bar to tune; if it fails, fusion labels on members are closed in both forms.

## Samples
A119b, HG002, WTC11 r1 (row 2140's tables) and WTC11 r2, r3 (hierarchy run the same way on the stage runs of rows
2104, 2016). The label has no parameter, so all five are judged; a claim holds when it holds on at least four.

## Claims (`pairscore.py` default level; pairs of the stage's families between protein-coding genes)
- **L1:** >= 0.50 of the false pairs involve a labelled member. Predicted: holds (today: 0.67 - 0.86 involve the
  single worst gene of their family).
- **L2:** <= 0.25 of the true pairs involve a labelled member. Predicted: FAILS (stored table: 475 of 1,709 members
  are labelled, many inside real families such as NPIP itself).
- **L3:** precision over the pairs with NO labelled member >= the stage's + 0.04. Predicted: uncertain, holds on three.
Headline = L1 and L2. Described: `fusion` and `foreign_only` separately; the named partner genes (PKD1, USP6, GCC2,
NOTCH2, MTPAP) and whether each is labelled.

## What a result means
Headline holds: the partner-gene false pairs can be REPORTED apart (a second precision figure and a column in the
family table); whether that becomes a default column is the user's call. Headline fails on L2: the label marks
real members as often as partners, and is only a description of mosaic genes.

## Limits stated beforehand
Human only (DupMasker). Three of five samples were read by name in the false-pair description. The truth sets aside
same-symbol pairs; unjudged pairs are not counted.

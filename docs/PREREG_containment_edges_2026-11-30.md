# PREREG r2009: a directed containment edge for unspliced loci, beside the junction-spanning edge (2026-11-30)

## Current state
Registered before scoring (the alignments of row 2008 are reused, `r2008_retro_edges/*.paf`). Row 2008: the junction rule
reaches 0.38 of A119b's related single-exon / spliced pairs (today 0.04); 45 of the 173 it misses align to the related
spliced locus without spanning a junction, 118 do not align at all.

## Rule C (containment, directed)
Unspliced locus U -> spliced locus S when one alignment covers >= 0.70 of U at identity >= 0.80, U does not overlap S's
span, and < 0.50 of the aligned part of U is interspersed repeat (`chm13v2.0.fa.repeats.bed`). One edge per U (most
matching bases). Same graph as row 2008: U is a leaf, no family merges. Arms: R (row 2008, J = 2), C, R+C (R's edge when
it exists, else C's).

## Judge (changed, said before the run)
As row 2008, and a second precision that sets aside attachments whose U sits on a pseudogene with no parent in the truth
(row 2008 post hoc: those are 63-71% of the "unrelated"). Both are printed; the bars use the SECOND.
- D1: R+C precision >= 0.80 on A119b, WTC11 r1, r2.
- D2: R+C reach >= 0.50 on A119b.
- D3 (the repeat filter matters): C without the filter is >= 0.05 less precise than with it on A119b.
- Prediction: D1 FAILS on A119b (C adds repeat-free but unrelated fragments), D2 FAILS (0.45-0.50), D3 holds.

## Result
See register row 2009 and `docs/UNSPLICED_MEMBERS_2026-11-30.md`.

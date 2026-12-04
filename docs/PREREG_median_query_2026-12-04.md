# PREREG row 2113: the copy table with the typical copy as query (2026-12-04)

Follow-up of row 2112 (user: "ok lets test the example with TBC1D3"), where the longest-frame query picked the
fusion gene USP6 and the test said nothing about TBC1D3. Written before any alignment of this row.
Workspace `r2113_median_query`; `blocks_units.py unitrows ... FAMILY@median`.

## Change
Query = in each genome, the annotated family member with the MEDIAN number of exon bases (upper median, ties by
name): the typical copy, not the longest. Everything else as row 2112 (rules frozen from row 2110; gap-compressed
identity between rows).

## Families
- **TBC1D3: description only.** Row 2112's failure was seen before this rule was chosen.
- **NPIP and SPATA31: judged**, pooled. Neither has been aligned to a genome for rows; members and classes from row
  2082 (`r2087_pan_family_splicing/age`).

## Claims (NPIP + SPATA31 pooled)
- **M1:** >= 0.90 of the annotated members lie at least half inside a row. (0.90, not 0.95: every such family holds
  a few long relatives or fragments.) Predicted: FAILS, 0.75-0.90; NPIP members differ much in length.
- **M2:** at most 0.10 of rows hold two annotated members that do not overlap each other. Predicted: holds.
- **M3:** identity to the nearest row is higher for `specific` than `shared` rows, AUC >= 0.70, >= 10 rows per
  class. Predicted: holds for the pool (per gene in row 2107: NPIP 0.75, SPATA31 0.60).
Description: per family and species rows against annotated members, rows without an annotated gene, the second
annotation for human and gorilla, frames, transcripts; the same for TBC1D3.

## Limits stated beforehand
No copy-level truth beyond two annotations. The median rule was chosen after one failure on TBC1D3. A one-gene query
does not see the duplicated segment around the gene. Classes without a tree; one tissue.

## Result
Pending.

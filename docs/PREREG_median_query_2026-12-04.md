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

## Result (job 4546159, 12 min; `r2113_median_query/rows_{TBC1D3,NPIP,SPATA31}/rows.tsv`)
- **M1 FAILS: 97 of 225 (0.431, bar 0.90)**: NPIP 86 of 152, SPATA31 11 of 73. I predicted a failure at 0.75-0.90;
  it is far lower. One typical copy finds its own subfamily only: the SPATA31E1-like query finds 13 rows, none of
  the SPATA31A / C / D members; the NPIP query misses the other NPIP branch and the PKD1P fusions. These families are
  old and diverged, not one recently copied sequence.
- **M2 HOLDS:** 1 of 160 rows holds two separate annotated members.
- **M3 HOLDS:** identity to the nearest row, `specific` against `shared`, AUC 0.883 (61 and 12 rows; NPIP 0.895,
  SPATA31 0.950 on 4 and 5 rows).
- **TBC1D3 (description):** the median member is a real TBC1D3 copy in every genome (11 kb). Rows: human 11, gorilla
  11, chimpanzee 5, bonobo 6, orangutans 20 and 26; 57 of 89 annotated members in a row (the rest: USP6-like members
  and others not looked at). Rows with no annotated gene: human 2 (both a gene in CHM13 GENCODE, both with
  transcripts), bonobo 1, orangutans 7 and 14 (19 of 21 with >= 0.9 of the exons, all 21 with assembled transcripts).
  Age: AUC 0.937 on 29 `specific` and 22 `shared` rows (per gene on the stage's loci, row 2107: 0.59).
- NPIP rows with no annotated gene: bonobo 27 of 61, chimpanzee 6 of 24, human 3 (all three a gene in GENCODE).

**Reading.** Two things separate. (1) Age per row works once rows come from the genome and identity ignores gap
length: 0.88-0.94 in three families, against 0.59-0.75 per gene. (2) One query sequence is enough for a recent
expansion (the two units of row 2110, the TBC1D3 core) and not for an old family with subfamilies; there the
queries must be all member loci (row 2103's locus arm, 289 of 295 members) or one per subfamily, with the same row
rule on top. The unannotated orangutan TBC1D3 rows and bonobo NPIP rows are candidates, checked against no second
annotation.
Not done: rows from all member loci; why 32 TBC1D3 members are outside rows beyond USP6; the candidates.

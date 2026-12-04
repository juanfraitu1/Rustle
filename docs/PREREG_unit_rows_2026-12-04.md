# PREREG row 2110: the copy x gene table of a duplication unit, rows built from the genome (2026-12-04)

User, 2026-12-04, to the three steps proposed after row 2108: "ok, lets carry out the 3 steps you suggested".
Written before any alignment of this row. A report on top of annotations and existing runs; nothing feeds the
family definition. Workspace `r2110_unit_rows`; `bench/pan_graph/blocks_units.py unitrows` (self-test passes).

## The table
One table per unit. A ROW is one copy of the unit in one genome, annotated or not; a COLUMN is one gene of the unit
(a family); a CELL says how much of the gene is there, whether it is annotated, its reading frame, its transcripts;
age belongs to the row.
1. **Rows.** The human unit (anchor gene plus its partner genes, as row 2108) is aligned to each of the six genomes
   (`minimap2 -x asm20 -c -N 500 -p 0.1`, row 2103's locus arm). Alignments of >= 1,000 bases are walked along each
   contig and strand; a new row starts when the next alignment begins > 50 kb after the row or when more than half
   of its part of the human unit is already in the row (a second copy). A row is kept when it holds >= half of the
   human exon bases of at least one gene of the unit.
2. **Cells.** Per gene: share of the human exon bases in the row; the place of the gene in the row (alignment
   coordinates carried over linearly); annotated genes with >= half of their exon bases there; the longest reading
   frame of their transcripts over the human one; assembled transcripts (testis runs of row 2087) lying >= half
   inside the place.
3. **Age.** Rows of one genome are aligned to each other (`minimap2 -x asm20 -c -N 50`; identity = matches / aligned
   columns over alignments >= 1,000 bases, pairs with >= 5,000 aligned columns). Per row: identity to the ancestral
   row (the one holding the annotated gene with the anchor's own symbol) and to its nearest other row.
Units: MAPKBP1 + SPTBN5 + JMJD7-PLA2G4B; LRPAP1 + DOK7 + HGFAC.

## Claims
- **R1 (annotated copies are rows):** of the annotated anchor members of both units in six species (30 + 23 in row
  2108), >= 0.95 lie at least half inside a row. Predicted: holds.
- **R2 (the unannotated copy is a row):** the bonobo place `NC_073262.2:15313562-15329908` of row 2103 lies in a row
  of the MAPKBP1 unit. Predicted: holds.
- **R3 (Yoo's copies, gene by gene):** of the gene rows of Yoo 2025 Supplementary Table VIII.38 (chimpanzee, bonobo,
  gorilla MAPKBP1 unit; gorilla LRPAP1 unit), >= 0.90 are matched: same chromosome, overlap >= half of the shorter
  of Yoo's interval and the place of that gene in one of our rows (a Yoo row without a gene name: the row itself).
  Predicted: holds; the short solitary LRPAP1 fragments are the doubt.
- **R4 (age per row):** identity to the ancestral row is higher for rows whose annotated anchor member is classed
  `specific` than `shared` (row 2082's classes), both units pooled: AUC > 0.687 (the per-gene value of row 2107),
  read only with >= 10 rows in each class. Predicted: FAILS or is not readable (the gorilla copies are all
  `specific` and old; the test is then gorilla against Pan).
Description: rows beyond the annotation and beyond Yoo, per species; cells per species (present, frame, transcripts)
against row 2108's table; Yoo's `***` marks against the exon share; identity to the nearest row.

## Seen before this was written
Yoo's table was opened today to extract it: its gene-row counts per block (chimpanzee 10 / 12 / 12, bonobo 3 / 7 / 4
plus 3 unnamed, gorilla 9 / 9 / 9; gorilla LRPAP1 10 / 8 / 8), and that three of its Pan coordinates equal ours
(coordinate systems agree). The ten gorilla LRPAP1 loci were matched to annotation loci in October (vault note).
Row 2108's annotation tables. No alignment of a unit to a genome has been looked at.

## Limits stated beforehand
Two units, both with a clean human copy as the query; a unit without one (NPIP, GOLGA8) is not covered. Linear
carry-over of coordinates is approximate inside long indels. A repeat inside the unit can stretch a row. Frames only
for annotated genes. Transcripts by overlap, one tissue. Yoo's catalogue comes from annotation plus read bundles, so
a row beyond Yoo is not thereby wrong.

## Result (job 4546056, 23 min; `r2110_unit_rows/rows_MAPKBP1/rows.tsv`, `rows_LRPAP1/rows.tsv`)
- **R1 FAILS pooled: 45 of 53 (0.849, bar 0.95)**; I predicted it would hold. MAPKBP1 30 of 30. LRPAP1 15 of 23: five
  of the eight are XRCC2 (one per species), a gene the sequence rule had put in the LRPAP1 family and no copy of the
  unit; three are the gorilla 20 kb solitary LRPAP1 fragments (under half of the exons, dropped by the keep rule).
- **R2 HOLDS:** the bonobo place is a row, `NC_073262.2:15267031-15322731`: MAPKBP1 0.67 of the human exons and
  unannotated, 3 assembled transcripts; SPTBN5 0.65 (LOC117978423); JMJD7-PLA2G4B complete (two annotated genes, 6
  transcripts). The place of row 2103 was the MAPKBP1 end of a whole, partly annotated unit copy.
- **R3 HOLDS: 100 of 104 of Yoo's gene rows matched (0.962)**: MAPKBP1 unit 76 of 78 (chimpanzee 33 of 34, bonobo
  17 of 17, gorilla 26 of 27), gorilla LRPAP1 unit 24 of 26 (the two missed are the solitary fragments).
- **R4 NOT READABLE** (as predicted): 8 `shared` rows with an identity to the ancestral row, 10 needed. The measure
  is also poor as defined: matches / aligned columns counts long gaps, and the gorilla ancestral row is stretched to
  218 kb, giving 0.42-0.45 for seven of its eight copies. Identity to the nearest row (description) separates the
  classes with AUC 0.770 (20 `specific`, 10 `shared`).
- Correction after the job: the row-against-row alignment ran with minimap2's default `-p 0.8`, which against the
  self hit drops diverged pairs (no identity to the ancestral row at all for gorilla LRPAP1). Recomputed with
  `-p 0.1`; the first outputs are kept in `rows_*/p08/`. R1-R3 do not depend on it; the R4 numbers above are the
  recomputed ones (first run: 6 / 5 rows, AUC 0.600, also not readable).

Rows against Yoo and against the annotation tables of row 2108:
- Gorilla MAPKBP1 unit: 9 rows = Yoo's 9 (the 10 annotated anchors fall in 9 rows). Frames >= 0.7: MAPKBP1 7,
  JMJD7-PLA2G4B 5, SPTBN5 2; transcripts on 3, 9, 7.
- Chimpanzee 13 rows (MAPKBP1 present in 11, annotated in 10; one row beyond Yoo); bonobo 10 rows (MAPKBP1 present in
  7, annotated in 6; Yoo list 3 MAPKBP1 and 7 JMJD7-PLA2G4B). JMJD7-PLA2G4B is in every row of both, with
  transcripts in 12 of 13 and 10 of 10.
- Gorilla LRPAP1 unit: 8 whole rows (ancestral + 7), all three genes in each = Yoo's 8 with DOK7 and HGFAC; row
  2108's "5 of 14 with both neighbours" was a limit of annotated membership, not of the genome. One of the eight has
  no annotated LRPAP1. Frames >= 0.7: LRPAP1 6, DOK7 2, HGFAC 3.
- Yoo's `***` cells have a median exon share of 1.00, the unmarked ones 0.94 (MAPKBP1 unit).

**What it gives.** Rows from the genome reproduce Yoo's copy catalogue gene by gene from one human sequence and the
genomes alone, add the unannotated cells (bonobo MAPKBP1, one chimpanzee MAPKBP1, one gorilla LRPAP1), and correct
the annotation table of the second unit. Not solved: fragments under half a gene are not rows; age per row needs a
gap-free identity and more rows than two units give.
Not done: a gap-free identity (mismatches over aligned bases), lowering the keep rule for fragments (not on these
units: seen), a third unit as an unseen check, the chimpanzee row beyond Yoo and the chimpanzee row at 0.57.

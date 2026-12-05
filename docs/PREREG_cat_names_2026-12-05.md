# Pre-registration: CAT gene names on candidate rows (row 2152, 2026-12-05)

Goal of 2026-12-04, criterion 2. Row 2151 used CAT exon lines without names and failed as a measure. The original
CAT downloads carry the source gene name (`genomes/{PTR,PPA,PPY,PAB}/dl/cat.bed`, `r1735_ggo_cat/dl/cat.bed`, column
13, contigs through `map.tsv`). With names an independent annotation can say whether a row is the family.

## Measure (`bench/pan_graph/cat_names.py`)
Per row of the five non-human genomes: silent (no CAT model overlaps the place), family (a CAT model there has a
name matching the family's name expression), other (models, none matching). Name expressions: `names.tsv` of row
2147; the seed expressions for the row 2150 families. Tables: the seventeen `own_*` of rows 2147 and 2150, nothing
rerun. Only the first two lines of one bed file and the count of two names in it (REXO1L 0, XKRY 0 in chimpanzee)
were seen before registration.

## Claims
- **N1 (the measure works):** of member rows where CAT is not silent, >= 0.80 are called family.
- **N2 (criterion 2 with evidence):** of candidate rows, >= 0.80 are resolved by CAT: called family (a copy the
  count misses, to be counted) or other (rightly not counted).
Reported: the same without REXO1L; candidates called family per family; whole rows.

Predicted: N1 holds. N2 FAILS, because CAT has no REXO1L name in chimpanzee and 1,668 of 1,886 candidates are
REXO1L; without REXO1L I expect about half resolved, mostly as family.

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

## Result (2026-12-05, `r2152_cat_names/result.txt`)
| Claim | Measured | Outcome |
|---|---|---|
| N1 member rows where CAT speaks, called family >= 0.80 | 148 of 260 (0.569); CAT silent on 241 of 501 member rows | FAILS |
| N2 candidate rows resolved by CAT >= 0.80 | 92 of 1,886 (0.049): family 4, other 88, silent 1,794 | FAILS |

Without REXO1L: candidates resolved 80 of 218 (0.367): family 4, other 76. Predictions: N1 wrong (said it holds);
N2 right; "about half, mostly family" without REXO1L wrong (a third, almost all other).

Where N1 fails, by family (member rows called family / other / silent): GOLGA2P 0 / 9 / 14, FRG1 4 / 28 / 52,
NOMO 6 / 18 / 0, PKD1P 5 / 34 / 4, TPTE 7 / 16 / 30, OTOA 5 / 7 / 1, REXO1L 0 / 0 / 121, XKRY 0 / 0 / 8.
Where it works: SMN 11 / 0 / 0, CTAG 12 / 0 / 0, C4 19 / 0 / 0, F8A 15 / 0 / 0, H2AB 15 / 0 / 0, DMRTC1 10 / 0 / 0,
RHOXF2 11 / 0 / 0, OR4F 23 / 0 / 10, ARHGAP11 5 / 0 / 1. None of the families where it works has candidates except
ARHGAP11 (candidates: family 2, other 4, silent 9).

Reading, not a claim: the names CAT puts on candidate rows are other genes (GOLGA8 on GOLGA2P candidates, NPIP on
PKD1P candidates, ULK4 on ARHGAP11), and in the same families CAT also puts other names on the annotated members.
So the candidates sit in families whose member lists an independent annotation does not confirm either; the
evidence problem is the member list of these families, not only their unannotated rows. The measure has no strand
or coverage condition, so "other" includes neighbours and host models.

Not checked: a stricter overlap rule; why NOMO, OTOA members carry other CAT names (clone-style names such as
AC138969.1 suggest unnamed lifted models).

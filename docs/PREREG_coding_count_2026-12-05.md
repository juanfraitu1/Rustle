# Pre-registration: the count of protein-coding copies against the published X counts (row 2158, 2026-12-05)

Follows row 2157 (`PREREG_makova_counts_2026-12-05.md`). The copy-by-copy look on the Y showed that 99 of the 117
counted Y rows without a published copy hold a gene the genome's own annotation calls a pseudogene; of the counted
rows with a protein-coding gene, 218 of 236 lie on a published copy. The published counts are of genes with a
protein, so the like-for-like count of ours is: counted rows holding a gene of biotype protein_coding.

## Method
Same 23 X families and tables as row 2157 (nothing rebuilt), `makova_counts.py ... SPECIES.tsv X`. Designed on the
Y (table S45, copy places). Judged on the X counts (table S37).
**Not a clean test:** the X counts were already compared with our plain row counts in row 2157, cell by cell. The
restriction to protein-coding genes was derived from the Y only and is fixed here before it is applied to the X.

## Claims, over the X cells where either count is above zero
- **K1:** our protein-coding count is not below the published count in at least 0.90 of cells.
- **K2:** within max(1, 0.25 x published) in at least 0.80 of cells.
- **K3:** Spearman at least 0.80.

Predicted: K1 fails (the restriction can only lower our counts, and SPANX, GAGE, TMSB15, CXorf51 were already
short); K2 near 0.75, fails; K3 holds.

## Result (2026-12-05, `r2157_makova_counts/result_coding_X.txt`)
All three fail on the X, two of them narrowly. 138 cells.
- **K1 fails:** not below the published count in 95 of 138 (0.688; plain row count 98 of 138).
- **K2 fails:** close in 106 of 138 (0.768; plain 101 of 138, 0.732).
- **K3 fails:** Spearman 0.798 (plain 0.771).
Predictions: K1 and K2 as predicted; K3 predicted to hold, misses by 0.002.
The restriction helps a little (CT45A, CSAG, SSX closer) and cannot help the four families that carry the failure:
SPANX (3 against 33 in bonobo), GAGE (5 against 26 in human), TMSB15 (2 against 4 or 5) and CXorf51 (no ape row).
Without these four: close in 101 of 114 cells (0.886), not below in 93 of 114 (0.816).
On the Y (design data, `result_coding_Y.txt`): close 28 of 38 (0.737, was 0.47), Spearman 0.926; CDY and DAZ now
match (CDY orangutans 14 and 23 against 13 and 23).
Reading: a protein-coding copy count is the right like-for-like figure against published counts and belongs beside
the row count, but it does not close criterion 3. What remains is missing copies, not surplus ones: arrays whose
copies are candidates or joined (SPANX, GAGE), and families without a named member in the other apes (BPY2, CXorf51).

## Look: can identity pick the real copies among candidate rows? (2026-12-05, Y, unregistered; `y_places.txt`)
No. Of 147 candidate rows on the five ape Y, 15 lie on a published copy. Identity to the query separates them weakly
(AUC 0.748): at identity >= 0.95, 11 of the 15 pass and so do 32 of the 132 others (HSFY 11, TSPY 10, CDY 6, RBMY 5).
The BPY2 candidates of the African apes are whole rows at 0.97 identity over an unnamed gene (chimpanzee: an
uncharacterized lncRNA); the orangutan BPY2 candidates (0.83, not published) fall below. This agrees with row 2146:
"shown by sequence" is weak evidence. No candidate rule is proposed from this.

## Correction (2026-12-05, rerun tables of row 2157)
Same job-script fault as row 2157. On the rerun tables: X K1 99 of 138 (0.717), K2 103 of 138 (0.746), K3 0.776;
all fail. Y protein-coding count: not below 24 of 38, close 29 of 38 (0.763), Spearman 0.927. The identity look
among Y candidates is unchanged (AUC 0.748). By the user's word of 2026-12-05 `famrows` prints the protein-coding
count beside the copy count; it is a second column, not the copy count.

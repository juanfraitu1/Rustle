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

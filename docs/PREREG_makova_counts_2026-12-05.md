# Pre-registration: copy tables against published copy counts of ape X and Y gene families (row 2157, 2026-12-05)

Goal of 2026-12-04, criterion 3. Table VIII.38 of Yoo is design data; Yoo's sheets 35 / 40 are not a per-copy truth
(row 2156). A truth no copy-table rule has seen: Makova et al. 2024 (Nature, ape sex chromosomes), tables S36 (Y
multicopy gene families) and S37 (X), copy counts per species on the same T2T assemblies. Downloaded 2026-12-05 to
workspace `makova_2024_supp/` (publisher's supplementary file 4).

**What the truth is.** Counts of gene copies grouped by protein similarity from the NCBI annotation (Y ampliconic
families curated by hand, some checked by droplet PCR). It is a count per family and species, not a list of places,
and it counts genes with a protein. Our rows also hold pseudogene copies, so our count can be higher.
Table S45 lists places of Y copies, but on version 1 of the sequences (ours are version 2); not used.

## Method (`bench/pan_graph/makova_counts.py`)
- 31 families (`r2157_makova_counts/panel.tsv`): 8 on Y, 23 on X; published names mapped by hand before any count of
  ours was made. Five more had no stored seed expression and were left out (CXorf49, FAM236, H2BW, ETD, CTAG); MAGE
  left out (the published group spans several of our families).
- Tables built now under `@clean@units@own@host@mutual` with the second annotation and the name expression.
- Our count = counted rows (member + whole) on the X (or Y) of the species. Six species.
- **The families are not unseen:** most had tables under earlier forms (rows 2087 to 2155), and three (TEX28, FAM156,
  TMSB15) under this form. The truth is unseen: no count of ours was ever compared with it.

## Claims, over cells (family x species) where either count is above zero
- **C1:** our count is not below the published count in at least 0.90 of cells.
- **C2:** our count is within max(1, 0.25 x published) of the published count in at least 0.80 of cells.
- **C3:** Spearman correlation of the two counts over cells at least 0.80.

Predicted: C1 fails narrowly on Y (VCY reach was 2 of 13 in row 2153; TSPY arrays may join); C2 fails (pseudogene
copies and tandem arrays); C3 holds.

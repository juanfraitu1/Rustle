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

## Result (2026-12-05, job 4550665, `r2157_makova_counts/result.txt`)
C1 and C2 fail; C3 sits on the bar. 176 cells.
- **C1 fails:** our count is not below the published count in 128 of 176 cells (0.727).
- **C2 fails:** within max(1, 0.25 x published) in 119 of 176 (0.676).
- **C3:** Spearman 0.800, exactly the bar.
Predictions: C1 fails by more than "narrowly"; C2 and C3 as predicted.

Where it agrees: 13 of 31 families are close in every species (VCX, RHOXF2, HSFX, TCP11X, TEX28, FAM156, F8A,
DMRTC1, NUDT10, SPACA5, CENPVL exact or one off; DAZ exact but for one orangutan; TSPY 4 of 6).
Where it is short, three causes:
1. **No member outside human, so the ape copies are candidates.** BPY2: published 2, 2, 3, 2 (bonobo, chimpanzee,
   human, gorilla); ours 0, 0, 3, 0, with exactly two candidate rows in each of the three apes. CXorf51: no ape row
   of any kind (2 human members only).
2. **Copies listed as candidates in arrays.** SPANX bonobo: 3 counted + 28 candidates against 33 published. GAGE
   human: 5 counted + 16 candidates against 26.
3. **Reach.** VCY: 2 of 14 members reached (as in row 2153); chimpanzee and bonobo copies are fragments.
Where it is over: pseudogene copies and long arrays (CDY orangutans 28 and 38 against 13 and 23; RBMY chimpanzee 19
against 8; CT47A gorilla 18 against 11). The published counts are of genes with a protein.

Post-hoc, counting candidates too (`result_with_candidates.txt`): C1 149 of 178 (0.837), C2 116 of 178 (0.652),
Spearman 0.755. It repairs BPY2 in the African apes, SPANX and CT47A human, and breaks others (BPY2 orangutans 9 and
10 against 0; CDY 51 and 64; XAGE 7 against 2). So candidate rows are a mix of true copies and other sequence:
neither counting all of them nor none of them matches the published counts.

Reading for the goal: on this truth the row count of the form of row 2155 cannot be read as the copy count for
ampliconic X and Y families (0.68 of cells close). Criterion 3 fails here; and the candidate rule (ruling 2,
"listed, not counted") hides real copies in the families where the other apes have no named member.

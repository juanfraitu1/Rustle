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

## Unregistered look: the published Y copy places (table S45), copy by copy (2026-12-05)
S45 lists 261 Y copies of the ampliconic families in five apes, on version 1 of the Y sequences. I downloaded those
(NCBI, `makova_2024_supp/y_v1/`), aligned each to our version 2 (minimap2 asm5 with base-level detail; one block end
to end in four species, four blocks in gorilla) and translated every copy's ends through the alignment
(`r2157_makova_counts/y_places.py`, output `y_places.txt`). All ends translated. Families seen before; not a test.
- **Published copies on a counted row: 224 of 241** with a table (0.929); on a candidate row 15, on a fragment 8,
  **no row 14** (RBMY 8, VCY 4, HSFY 2). 20 copies belong to families without a table (KRT18, GLUD1, FRG1 and others).
  Per family: CDY 47 of 47, DAZ 26 of 26, TSPY 96 of 101, RBMY 47 of 61, HSFY 8 of 14; BPY2 0 of 6 (all six on
  candidate rows), PRY 0 of 2 (fragments), VCY 0 of 4 (no row).
- **Our counted rows on the five Y that hold no published copy: 117 of 343 (0.341).** Above the 0.20 bar used for Yoo.
- **Candidate rows on a published copy: 15 of 147 (0.102).** On the Y, nine candidates in ten are not a copy the
  paper lists; the exceptions are concentrated in BPY2, HSFY and TSPY.
Reading: per copy, the table finds the published Y copies where the family has members in the apes (0.93) and
fails where it has none (BPY2, PRY, VCY); it also counts many rows the paper does not list. Whether those extra
rows are pseudogene copies the paper leaves out or not copies at all is not known.

## Correction (2026-12-05, rerun `r2157_makova_counts/fix_*`, job 4552442)
The first run lost the backslashes of the name expressions (panel read without `read -r`), so confirmed `whole`
rows were labelled `candidate` and not counted. Rerun: C1 135 of 176 (0.767), C2 118 of 176 (0.670), C3 0.787.
All three fail; C3, which held at 0.800, now falls just short. Counted `whole` rows raise some cells towards the
published count (human: GAGE 5 -> 21 of 26, CT47A 4 -> 9 of 9; chimpanzee: SPANX 3 -> 8 of 11) and push others past
it (human RBMY 10 -> 17 of 6, TSPY 46 -> 50 of 44; XAGE in several species). Most of the change is in human, where
the second annotation (GENCODE) confirms rows. The Y copy-by-copy look is unchanged on the rerun tables (no confirmed whole rows on the
five ape Y): 224 of 241 on a counted row, 15 candidate, 8 fragment, 14 no row.

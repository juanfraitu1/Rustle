# Pre-registration, row 2160: short genes get rows; candidates counted by identity (2026-12-05)

Goal of 2026-12-04, criterion 3. Written before either part was run. Workspace `r2160_short_queries`.

## What prompted it
Row 2157 (corrected): CXorf51 has no row of any kind in the five apes, although the two human genes (639 and 641
bases) align there in full at 0.99 identity (2 to 3 places per genome, as published). Cause: `rows_of` drops every
alignment under 1,000 columns (`MINALN`), so a gene shorter than that can never give a row outside its own genome.
Separately, published copies sit among candidate rows where the apes have no annotated member (BPY2: 2 candidates
in each African ape, 2 published; SPANX in bonobo: 27 candidates, 33 published).

## Part A: floor relative to the query (code change, a fault repair)
`rows_of`: an alignment is kept when its columns reach min(1,000, 0.8 x query length). Queries of 1,250 bases or
more are untouched by construction.
Families: CXorf51, VCY, H3C (short genes, tables exist from rows 2155 / 2157) and MT1, PF4, BEX (short rows).
- A1. CXorf51: rows of any kind >= the published count in at least 4 of 5 ape cells (published 3, 2, 2, 1, 1).
- A2. Reach is not lower in any of the six families, and rows holding two non-overlapping members stay at most
  0.01 pooled.
- A3. A family without short queries is unchanged (TEX28: same rows).
Predicted: A1 holds, the new CXorf51 rows are candidates (no ape gene carries the name), so its count stays 0;
A2 and A3 hold; H3C gains rows in the apes.

## Part B: a candidate counted by identity (scoring only, no switch yet)
Count = member + whole + candidate rows whose `query_identity` is at least 0.95. The threshold comes from the Y look
of row 2158 (BPY2 African apes 0.97, orangutan 0.83) and was fixed before any candidate identity on the X was seen.
Scored on the 23 X families of row 2157 against table S37 (CXorf51 from Part A); the Y is design data here.
- B1. our count not below the published count in >= 0.90 of cells;
- B2. within max(1, 0.25 x published) in >= 0.80 of cells;
- B3. Spearman >= 0.80;
- B4. B2's share is not below the plain count's share on the same cells (the rule must not buy reach with surplus).
Predicted: B1 rises but stays under 0.90 (GAGE and TMSB15 are short without candidates); B2 about 0.75, fails;
B4 holds narrowly. If B4 fails the rule is closed; if B1 to B3 fail but B4 holds it stays a listed option for the user.

## Result (2026-12-05, job 4552858, `r2160_short_queries/t_*`, `score_b.sh`)
**Part A: all three claims hold; the floor repair stays in `rows_of`.**
- A1 holds. CXorf51 rows in the apes: bonobo 3, chimpanzee 2, gorilla 2, orangutans 1 and 1, equal to the published
  count in all five cells. My prediction was wrong on the kind: the ape annotations name a gene there, so the rows
  are confirmed `whole` rows and are counted (identity 0.95 to 0.99).
- A2 holds. Reach before -> after: H3C 0 -> 3 of 4, VCY 2 -> 13 of 14, CXorf51 0 of 2 (human-only genes, no other
  genome can reach them), MT1 4 of 10, PF4 16 of 17, BEX 30 of 30 unchanged. Rows holding two members: 0 of 176.
  So the zero reach of H3C in row 2155 was this fault, not "human-only members" as I wrote there.
- A3 holds. TEX28: identical rows.
- Side effect: more listed rows that are not counted (VCY fragments 4 -> 40 and 6 candidates; H3C 14 candidates).
- Not rerun: the other tables of rows 2155 / 2157. Only families with genes under 1,250 bases can change.

**Part B: B1 to B3 fail, B4 holds; not adopted, a listed option.** 23 X families, 138 cells.

| count | not below (0.90) | close (0.80) | Spearman (0.80) |
|---|---|---|---|
| member + whole (with the Part A table of CXorf51) | 109 (0.790) | 103 (0.746) | 0.757 |
| + candidates at identity >= 0.95 | 114 (0.826) | 103 (0.746) | 0.766 |

Five more cells reach the published count and none is lost, but the bars stay out of reach: the bonobo SPANX
candidates (27, published 33) are mostly under 0.95, and GAGE and TMSB15 are short without any candidate.
The with-candidates score was printed once before the CXorf51 table existed (0.783 / 0.717 / 0.752); the rule was
registered before that and was not changed.

## All tables rerun with the new floor (2026-12-05, jobs 4552954 / 4552955, `r2155_like_copy/fl_*`, `flg_*`, `r2157_makova_counts/fl_*`)
- 42 unseen families of row 2155: reach 908 of 991 (0.916; was 902), two-member rows 1 of 3,564, left out 27,
  set aside 66 of 1,057; whole rows 39 (was 36), candidates 1,632 (was 1,613). Every member transcript in every graph;
  graph sizes of the recent expansions unchanged (1.02 to 1.47, CGB 1.59).
- Makova X / Y counts (row 2157): 140 of 176 not below (0.795; was 0.767), 121 close (0.688; was 0.670), Spearman
  0.794 (was 0.787). Protein-coding X: 104 of 138 (0.754), 106 (0.768), 0.790. Protein-coding Y: 24 of 38, 29 of 38,
  0.927. All three bars still fail.
These are the current figures for the default.

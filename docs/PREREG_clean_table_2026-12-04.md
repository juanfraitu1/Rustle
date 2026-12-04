# PREREG row 2124: the copy table as a copy count (partners flagged, row kinds, keeping rule by spacing, Yoo) (2026-12-04)

Steps 1-4 of the goal the user set on 2026-12-04 ("one copy table whose rows are the family's copies in each genome
and nothing else, so that the row count can be read as a copy count"). Written before any run of the new code.
Workspace `r2124_clean_table`; `blocks_units.py famrows ... FAMILY@clean@auto`, `surplus`, `yoo`.
Flag versus remove (step 1) was left to the user in the goal text with flagging recommended; flagging is used: it
deletes nothing and `copy_age.py` is not touched.

## Rules (all fixed here)
1. **Fusion partners (`@clean`).** From the member rule's own files (`seeds.fa`, `hits.paf`): a seed base is *core*
   when at least half of the other seeds align over it; a member is flagged as a partner when every alignment that
   made it a member lies less than half on core seed bases. Needs >= 3 seeds; seeds are never flagged. Flagged
   members are not queries and not counted as members.
2. **Row kinds.** Each row is, in this order: `member` (a member with >= half of its exon bases at the place),
   `partner` (a flagged gene there), `piece` (touches exons of a member, under half), `whole` (>= 0.9 of the query's
   exon bases), `fragment` (the rest). **Copy count = member + whole.**
3. **Keeping rule by spacing (`@auto`).** If at least half of the members have another member starting within 10 kb
   on the same contig, the rule of row 2114 is used (tight tandem units); else the longer-row rule of row 2121.
4. A whole row is *confirmed* when a gene at its place carries the family name, in the genome's own annotation or,
   for human rows with no gene, in CHM13 GENCODE; an annotation *can speak* for rows with a gene and for human rows.

## Families
- **Judged, pooled: CTAGE, SPDYE, FAM90A, ANKRD20A** (never aligned or looked at; seeds human `^CTAGE[0-9]`,
  `^SPDYE[0-9]`, `^FAM90A[0-9]`, `^ANKRD20A`; names `CTAGE|cTAGE family`, `SPDYE|speedy`, `FAM90A|sequence similarity 90`,
  `ANKRD20A|ankyrin repeat domain[- ](containing protein )?20`). Four tables each: rule of row 2114, default (grow),
  `@clean`, `@clean@auto`.
- **Yoo's per-copy table (VIII.38):** member-query tables (`@clean@auto`) of MAPKBP1, JMJD7-PLA2G4B, SPTBN5, LRPAP1,
  DOK7, HGFAC. These genes were scored in row 2110 with unit queries (100 of 104); the member-query table was not.
- Description: the sixteen earlier families under `@clean@auto`.

## Claims
- **G1 (unseen):** >= 0.90 of the (unflagged) members lie in a row built without their own genome.
- **G2 (unseen):** of whole rows without a member where an annotation can speak, >= 0.80 are confirmed; needs >= 10.
- **G2b (unseen, the goal's wording):** of all rows without a member, >= 0.80 are set aside (piece, fragment,
  partner) or confirmed.
- **G3 (unseen):** with `@auto`, at most 0.05 of rows hold two separate members, and members reached are no more
  than 0.01 below the default.
- **Y1:** >= 0.90 of Yoo's gene rows are matched by a counted row (member or whole) of that gene's table (half of
  the shorter interval, the row's place).
- **Y2:** at most 0.20 of our counted rows in the genomes and genes Yoo lists have no Yoo row.
Predicted: G1, G2b, G3, Y1 hold; G2 FAILS (0.5-0.7: annotation names are uneven, I overrated them twice); Y2 holds.

## Limits stated beforehand
G2b counts setting aside as success, so it can pass while G2 fails; both are reported. "Whole" is 0.9 of the exons
of ONE query, not of a consensus. The partner rule cannot flag a partner that at least half of the seeds carry
(RANBP2 in RGPD). The spacing rule was read from CT47A, USP17L and GAGE. The Yoo genes are designed-on for the row
rule (row 2110). Nothing here feeds the family definition.

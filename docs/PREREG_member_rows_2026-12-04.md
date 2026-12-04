# PREREG row 2114: the copy table with every annotated member as query (2026-12-04)

Follow-up of row 2113 (user: "lets do the next step"), where one typical copy found only its own subfamily in NPIP
and SPATA31. Written before any alignment of this row. Workspace `r2114_member_rows`;
`blocks_units.py famrows SPECIES.tsv AGE OUT_DIR FAMILY [TAG=GFF,...]`.

## Change
Queries = the gene span of EVERY annotated member of the family, from all six genomes, in one file. Each query is
aligned to each genome and cut into candidate rows by the frozen rule of row 2110 (`-x asm20 -c -N 500 -p 0.1`,
alignments >= 1,000 bases, 50 kb, half of the query's exon bases). New, fixed here: candidates of all queries are
taken in order of exon bases explained (share x exon bases of the query); a candidate is dropped when it overlaps a
row already kept by at least half of the shorter of the two. Row strand = the strand of the gene at that place.
Identity between rows as row 2112 (gap-compressed, pairs >= 5,000 columns).

## Families
- **Judged, pooled: GOLGA8, GOLGA6L, CT47A, XAGE.** None has been aligned to a genome for rows (GOLGA8 and GOLGA6L
  appear in row 2108 only as annotated genes near each other).
- **Description only: NPIP, SPATA31, TBC1D3.** Their failure in row 2113 is the reason for this rule.

## Claims (four judged families pooled)
- **L1 (leave the own genome out):** rows of genome t built from the members of the OTHER five genomes only hold
  >= 0.90 of t's annotated members (member at least half inside a row). With the own members as queries the number
  is 1 by construction, so it is not a claim. Predicted: holds, about 0.93.
- **L2:** at most 0.10 of the rows hold two annotated members that do not overlap each other. Predicted: holds,
  with GOLGA6L the worst.
- **L3:** of the human and gorilla rows with no annotated gene at the place, at least half have a gene of the second
  annotation there (CHM13 GENCODE, gorilla CAT); needs >= 10 such rows, else not judgeable. Predicted: holds.
- **L4:** identity to the nearest row is higher for `specific` than `shared` rows, AUC >= 0.70, >= 10 rows per
  class. Predicted: holds, about 0.80.
Description: rows per family and species, rows without an annotated gene, with assembled transcripts; L1, L2, L4 per
family; all of it for the three described families.

## Limits stated beforehand
No copy-level truth beyond two annotations; "a gene of the second annotation there" is any gene, not this family.
L1 tests reach across genomes, not correctness of unannotated rows. A gene annotated across two copies makes one
long row. No reading frames in this table. Classes from row 2082's transcript-sequence rule, not a tree; one tissue.
Nothing here feeds the family definition.

## Result (job 4548224, 35 min; `r2114_member_rows/rows_FAMILY/rows.tsv`, logs `FAMILY.log`)
Judged pool (GOLGA8, GOLGA6L, CT47A, XAGE):
- **L1 HOLDS: 440 of 470 (0.936, bar 0.90; predicted 0.93).** GOLGA8 172 of 186, GOLGA6L 226 of 240, CT47A 23 of 25,
  XAGE 19 of 19.
- **L2 HOLDS: 34 of 975 rows (0.035).** GOLGA8 14 of 306, GOLGA6L 17 of 562, CT47A 3 of 50, XAGE 0 of 57.
- **L3 HOLDS as registered (37 of 58, 0.64), but it is two answers:** human 36 of 40 rows without an annotated gene
  have a GENCODE gene there; gorilla 1 of 18 have a CAT gene. Read: the human rows are real genes RefSeq lacks; the
  gorilla rows are not confirmed by anything.
- **L4 HOLDS narrowly: AUC 0.708** (255 `specific`, 182 `shared` rows; predicted 0.80). GOLGA8 0.732, GOLGA6L 0.693,
  CT47A and XAGE too few `shared` rows.
Caveat found after the run: GOLGA8 and GOLGA6L share 96 member genes (the sequence rule puts them in both), so the
pool counts those twice; each family alone passes L1 and L2.

Described (rule chosen because of them): L1 NPIP 132 of 152 (0.868, under the bar; the misses are the PKD1P fusions
and single-genome genes), SPATA31 71 of 73, TBC1D3 84 of 89; with one typical query (row 2113) these were 86, 11
and 57. L2 3 of 496, 0, 0. Age AUC NPIP 0.848, SPATA31 0.934, TBC1D3 0.733 (row 2113's core-only table: 0.937; the
wider table adds old relatives on both sides).

Rows against members: about twice as many rows as annotated members in every family (GOLGA6L 562 rows, 240
members; NPIP 496, 152). The surplus is rows on another annotated gene (relatives the family rule left out, or
overlapping genes) and rows with no annotated gene: NPIP bonobo 98 (26 with transcripts), human 30 (28 a GENCODE
gene), orangutans 24 and 26. Few of the unannotated rows hold >= 0.9 of a query's exons, so most are partial copies.

**Reading.** Members of all genomes as queries give a table that reaches a genome's members without its own
annotation (0.87-1.00 per family), keeps tandem copies apart, and carries age per row above the bar. The one-query
form of row 2113 stays the better choice for a recent expansion (TBC1D3 core: age 0.94 against 0.73). What the table
cannot say is which surplus rows are copies of the family: no truth for them outside human.
Not done: the surplus rows (class by share, relatives against partial copies); reading frames; the regression check
covers `unitrows` on TBC1D3 only.

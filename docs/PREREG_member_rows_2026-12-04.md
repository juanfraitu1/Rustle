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

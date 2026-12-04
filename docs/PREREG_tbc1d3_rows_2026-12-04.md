# PREREG row 2112: the copy table for TBC1D3, a family without one clean human copy (2026-12-04)

User, 2026-12-04, to the proposed generalisation of row 2110: "ok lets test the example with TBC1D3". Written before
any alignment of this row. A report; nothing feeds the family definition. Workspace `r2112_tbc1d3_rows`;
`bench/pan_graph/blocks_units.py unitrows ... TBC1D3@own` (self-test passes).

## What changes against row 2110
- **Query.** Not the human unit: in each of the six genomes, the genome's OWN most complete annotated TBC1D3-family
  member (longest reading frame; ties by name), its locus only (one gene, no partners). Everything else is frozen
  from row 2110: `minimap2 -x asm20 -c -N 500 -p 0.1`, alignments >= 1,000 bases, a new row after 50 kb or when more
  than half of the alignment's part of the query is already in the row, a row kept at >= half of the query's exon
  bases, cells as before (frames relative to the query copy).
- **Identity between rows** is gap-compressed (1 - `de`, weighted by aligned columns; pairs >= 5,000 columns, rows
  aligned to each other with `-p 0.1`), after row 2110 showed that matches / columns is spoiled by long gaps.
Members and classes: row 2082's TBC1D3 family (83 annotated members: human 12, gorilla 14, chimpanzee 7, bonobo 10,
orangutans 23 and 23; classes `specific` 37, `shared` 42).

## Claims
- **T1 (annotated members are rows):** >= 0.95 of the 83 members lie at least half inside a row. Predicted: FAILS
  narrowly (0.85-0.95): the family holds USP6-like members, of which only the TBC1D3-derived part can align.
- **T2 (tandem copies are separate rows):** at most 0.10 of the rows hold two annotated members that do not overlap
  each other. Predicted: holds.
- **T3 (age per row):** identity to the nearest other row of the genome is higher for rows classed `specific` than
  `shared`: AUC >= 0.70, read only with >= 10 rows per class (per gene on the stage's loci, row 2107: 0.59).
  Predicted: holds narrowly, 0.70-0.80.
Description: rows per species against annotated members; rows with no annotated gene on the TBC1D3 place, their
exon share and transcripts, and for human and gorilla whether the second annotation (CHM13 GENCODE genes; gorilla
CAT) has a gene there; frames and transcripts per species.

## Seen before this was written
Row 2082's member and class counts (above); that Yoo's Tables VIII.35 and VIII.40 hold only 17 TBC1D3 rows each (not
a copy catalogue, so not used as truth); row 2103's and row 2087's TBC1D3 results. No alignment of a TBC1D3 locus
to a genome with these settings has been looked at for rows.

## Limits stated beforehand
No copy-level truth beyond two annotations; published TBC1D3 copy numbers (Guitart 2024) are per haplotype of other
individuals and are not compared. One family. Classes come from transcript sequence, no tree. A query of one gene
does not see the larger duplicated segment around it.

## Result
Pending.

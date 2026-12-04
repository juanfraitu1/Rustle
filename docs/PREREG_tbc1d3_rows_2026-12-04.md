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

## Result (job 4546118, 12 min; `r2112_tbc1d3_rows/rows_TBC1D3/rows.tsv`)
The query rule failed, so the row says little about TBC1D3 itself.
- **T1 FAILS: 17 of 89 (0.191, bar 0.95).** (The family has 89 annotated members, not 83 as written above.) "Longest
  reading frame" picked **USP6** or its orthologue in every genome (1,085-1,437 aa, loci of 46-77 kb): the fusion
  gene of which only one part is TBC1D3-derived. The rows are therefore the USP6-like copies (human 1, gorilla 3,
  chimpanzee 2, bonobo 2, orangutans 8 and 10); a TBC1D3 copy holds under half of USP6's exons and is dropped by the
  keep rule. I predicted a narrow failure because of USP6-like members; the culprit was right, the size and the
  mechanism (the query, not the members) were not.
- **T2 holds trivially** (0 of 26 rows with two separate members); **T3 not readable** (3 `specific` rows).
- No row without an annotated gene in human or gorilla.

**Lesson.** "Most complete copy" is the wrong query for a family that holds a fusion or a longer relative; the
typical copy is wanted. Follow-up registered as row 2113 (median member as query; TBC1D3 there is description only,
because this result was seen first).

# PREREG row 2147: unconfirmed whole rows are candidates, not copies; Yoo with human seeds; size bar on five recent expansions (2026-12-05)

Goal of 2026-12-04, after row 2146. Workspace `r2147_candidate_rows`. Written before any table or graph of the
families below exists. Their member lists and age classes were read first, because the age class is the inclusion
rule for the size claim.

## Why (row 2146 and the goal check)
(1) "Shown by sequence" is weak; names confirm 0.72 and 0.54 of the rows without a member on the last two panels,
RNA fewer. A stronger test was tried and dropped before this registration: the best-fitting annotated gene of the
other genomes per row was a family member for only 11 of 20 known member rows in CSAG (an overlapping long
non-coding gene wins), so it cannot tell copies from non-copies.
(2) The extra rows against Yoo's table come from JMJD7-PLA2G4B, the one family whose members were seeded from 19
gorilla genes by description. (3) The size bar was judged on one family.

## Rules (fixed here)
- **Candidate rows:** a whole row without a member is counted only when a gene with the family name lies on it
  (own annotation on the row's strand, or the second human annotation). Otherwise its kind is `candidate`: listed,
  not counted, not in the graph. The family name is a regular expression given with the family, like the seed
  expression. So by construction every row without a member is set aside, name-confirmed or removed from the count;
  this is not a claim. What is reported is how many candidates there are, and how many carry an assembled transcript.
- **Yoo genes with human seeds:** MAPKBP1, JMJD7-PLA2G4B (JMJD7, PLA2G4B, JMJD7-PLA2G4B), SPTBN5, LRPAP1, DOK7, HGFAC
  seeded by human symbol like every family since row 2124.
- Table form `FAMILY@clean@units@own` as in row 2146; graph size per connected part; strict recent expansion =
  at least 0.80 of the classed copies specific.

## Families (none used for any rule)
From 56 candidate families with at least three human seeds, the five strict recent expansions by age class:
GOLGA2P (9 of 11), OTOA (9 of 11), REXO1L (78 of 79), ARHGAP11 (3 of 3), SMN (4 of 4); and seven others for the
remaining claims: FRG1, TPTE, NOMO, PKD1P, OR4F, CTAG, C4.

## Claims
- **Z1:** members reached without their own genome >= 0.90 (pooled, twelve families).
- **Z2:** rows with two members <= 0.05 (pooled).
- **Z4:** in every family with a graph >= 0.99 of member transcripts are paths; gene models over several copies
  <= 0.05 of members pooled.
- **Z5:** in each of the five strict recent expansions every graph part of three or more rows is <= 1.5 x its
  longest row.
- **Z6:** Yoo's table against the six human-seeded tables: gene rows matched by a counted row >= 0.90; counted rows
  in Yoo's genomes and genes without a Yoo row <= 0.20. No gene left out.
Predicted: Z1, Z2, Z4 hold; Z5 holds in at least four of five and so FAILS as written if one breaks (ARHGAP11 and
SMN have few copies and long genes); Z6: the extra-row half holds, the matched half is uncertain because Yoo's
unannotated copies now become candidates.

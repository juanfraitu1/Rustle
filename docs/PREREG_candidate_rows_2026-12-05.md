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

## Result (2026-12-05, job 4550001, workspace `r2147_candidate_rows/`)
| Claim | Measured | Outcome |
|---|---|---|
| Z1 reach without the own genome | 498 of 534 (0.933); lowest ARHGAP11 7 of 11, FRG1 89 of 103 | holds |
| Z2 rows with two members | 0 of 3,164 | holds |
| Z4 member transcripts as graph paths | 1.000 in all twelve graphs (945 of 945); gene models over several copies 5 of 534 | holds |
| Z5 graph part <= 1.5 x longest row, five strict recent expansions | OTOA 1.19, REXO1L 1.37, SMN 1.05 and 1.03 pass; GOLGA2P 2.48, ARHGAP11 1.59 fail | FAILS (3 of 5) |
| Z6 Yoo, human seeds, six genes | matched by a counted row 95 of 101 (0.941; by a row of any kind 100); counted rows without a Yoo row 29 of 139 (0.209) | matched half holds, extra-row half FAILS (bar 0.20) |

Predictions: Z1, Z2, Z4 right. Z5 wrong (predicted at least four of five; three pass). Z6: extra-row half predicted
to hold and fails by one row; the matched half, called uncertain, holds.

Candidate rule (not a claim, true by construction): whole rows without a member are 1,941; 85 carry a gene with the
family name and are counted, 1,856 are candidates (1,669 of them REXO1L), 120 of the candidates carry an assembled
transcript (GOLGA2P 82, PKD1P 20, FRG1 8, TPTE 6, NOMO 3, OR4F 1). Copy count pooled 647 (562 member rows + 85).

Not designed on, seen after the run:
- The two size failures have mixed member lists, not a folded graph. ARHGAP11 members include the neighbouring
  antisense genes ARHGAP11A-DT and ARHGAP11B-DT. GOLGA2P gene models run from 0.7 kb to 120 kb. The bar "1.5 x the
  longest copy" assumes members are the same unit.
- The 29 Yoo extras are annotated members of the human-seeded lists (SPTBN5 12, JMJD7-PLA2G4B 7, MAPKBP1 6,
  LRPAP1 4), not unannotated rows. JMJD7-PLA2G4B has 57 members with human seeds (358 with gorilla seeds, row 2146).
- Five of the six unmatched Yoo rows have a row of ours of another kind (three candidate, two fragment).
- REXO1L: no row of any kind carries a testis transcript; its 1,669 candidates are unchecked.

Not checked: whether candidates are family copies; other non-strict graphs over 1.5 (FRG1 2.21, PKD1P 1.74) are
outside Z5; the name expressions are hand-written per family.

## Two design looks after the result (2026-12-05, seen families only, NOT registered, no code kept)
Both were tried to repair what failed above and both were dropped before any registration.
- **Host gene models** (for the size bar). The two oversized graphs come from members whose gene model is mostly
  not family sequence: the read-through ARHGAP11A-SCG5 (82 kb, 57 kb private in the graph) and in GOLGA2P a 120 kb
  and a 71 kb model (107 kb and 59 kb private). Flag tried: a member whose span aligned to the seeds' spans covers
  under half of its length. On 40 seen tables it flags 807 of 2,362 members (PRR20 106 of 113, CDY 73 of 94), so
  it cannot separate host models from old or short members. Script `r2147_candidate_rows/host.py`.
  An antisense-only flag (member transcript aligns to the seeds only on the opposite strand) flags 173 of 7,160
  members over 116 families but does not touch these two graphs (`flags.py`, `flags.txt`).
- **Best gene of the other five genomes** (for the candidates). For each row, transcripts of all genes of the other
  genomes aligned to the row (minimap2 splice, sense only); the row is called family when a member matches within
  0.9 of the best other gene on the stretch the member covers. Member rows, which should all be called family:
  NPIP 88 of 137, DEFB 14 of 31, LILR 60 of 64, CSAG 18 of 20, CCL3L 18 of 21, pooled 198 of 273 (0.73). Too
  insensitive to judge candidates; the misses are neighbours inside long rows and same-family genes that are not in
  the member list. Outputs in `r2147_candidate_rows/design_best_gene/`.

What this leaves open, as decisions and not as further rules:
1. whether a gene model that hosts a family piece is a copy (it sets both the count and the size bar);
2. whether candidates stay "listed, not counted" without independent evidence;
3. whether the 29 annotated members without a Yoo row count against the table or against Yoo's list.

## The 29 Yoo extra rows, examined (2026-12-05, after the user's rulings; the Yoo genes are design data from here on)
User rulings of 2026-12-05: a host gene model is not a copy; candidates listed and not counted are acceptable; the
Yoo extras may be examined; all families stay in scope and need a member definition supported by the literature or
by similarity / coverage.

All 29 are annotated RefSeq genes in the member lists:
- **4 are a scoring defect, not extras.** Yoo's bonobo block has three rows with coordinates and a blank gene cell
  (chr6 4,839,969-4,858,669; chr10 5,442,837-5,462,869; chr12 14,663,149-14,681,454). Our scorer skipped them.
  They coincide with four of our JMJD7-PLA2G4B rows. With `yoo YOO.tsv@blank` (a blank row counts as a copy of one of
  its block's genes): matched 98 of 104 (0.942), extra rows 25 of 139 (0.180, inside the bar of 0.20). This is a
  correction made after seeing the result, so it is reported next to the registered 29 of 139, not instead of it.
  Not checked: whether the cells are blank in Yoo's original spreadsheet or were lost in our copy of the table.
- **13 are family-named genes beside a Yoo row of another gene of the same unit, or in a unit Yoo does not list.**
  Bonobo: MAPKBP1-like (3) and SPTBN5-like (6) genes next to places where Yoo lists only JMJD7-PLA2G4B. Chimpanzee:
  a whole unit on chr18 (MAPKBP1-like, JMJD7-like, SPTBN5-like) with no Yoo row on that chromosome, and one
  MAPKBP1-like gene on chrX 29 kb from Yoo's own MAPKBP1 row.
- **2 are gorilla genes named for JMJD7** within 3 kb of a Yoo row.
- **10 are gorilla "uncharacterized LOC" genes** in the member lists (LRPAP1 4, SPTBN5 5 of 1.8-3.0 kb, MAPKBP1 1).
  These are the member-definition problem: they join the list by similarity to a member, with no name support.

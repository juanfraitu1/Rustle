# PREREG row 2146: whole rows shown by sequence, own rows from the annotated spans, graph size per connected part (2026-12-05)

Goal of 2026-12-04, after row 2134. Workspace `r2146_shown_by_sequence`. Written before any table or graph of the
eleven families below exists.

## Why (row 2134)
(1) 127 of 143 whole rows without a member could not be confirmed: no annotation speaks where a copy is
unannotated, and only 11 carry an assembled transcript. (2) Two 791-base CDY members got no row, being under the
1,000-base alignment floor. (3) PRR20's graph is 2.05 x its longest row because it has two unconnected parts.

## Rules (designed on the 21 families of rows 2124, 2132, 2134; fixed here)
- **Own rows from the annotated spans** (`@own`): a member's row is its annotated span, not an alignment.
- **Shown by sequence:** each row keeps the identity of its query at the place (matches / alignment columns,
  column `query_identity`). The family's bar is the 5th percentile of that identity over the members reached from
  another genome (the leave-own-out rows). A whole row at or above the bar is as close to its query as annotated
  members of other genomes are to theirs, and counts as shown.
  **This is weak evidence and of the same kind as the row rule itself**: on the designed-on families it passes 217 of
  240 whole rows (14 families run) and also most fragments. It says "a full-length sequence copy", not "a gene". Name and RNA support
  are reported next to it, not folded in.
- **Graph size per connected part:** parts of the graph that share no node are measured separately, each against
  its own longest row; parts under three rows are not judged.
On the designed-on families: every member has a row (transcripts complete in 13 of 14 graphs, MAGEA 264 of 265);
all parts within 1.5 in the strict recent expansions VCX, RBMY, CDY, TP53TG3, PRR20, TSPY.

## Families (none used for any rule; seeds by human symbol)
DEFB (DEFB4, DEFB103-109), CCL3L (CCL3L / CCL4L), CSAG, PAGE, NXF (NXF2-5), OPN1 (OPN1LW / MW), NOTCH2NL, FRG2,
ZNF705, UGT2B, LILR (LILRA / LILRB). Tables `FAMILY@clean@units@own`; surplus report; graph from the counted rows.

## Claims (pooled over the eleven families unless stated)
- **X1:** members reached without their own genome >= 0.90.
- **X2:** rows with two members <= 0.05.
- **X3:** rows without a member that are set aside (piece, fragment, partner) or shown (family name, or by
  sequence) >= 0.80. Reported beside it: the same with names only, and whole rows with an assembled transcript.
- **X4:** in every family with a graph >= 0.99 of member transcripts are paths; gene models over several copies
  <= 0.05 of members pooled.
- **X5:** in every strict recent expansion (>= 0.80 of classed copies specific) every graph part of three or more
  rows is <= 1.5 x its longest row. Judged only if such a family exists.
Predicted: X1, X2, X3, X4 hold; names alone stay under 0.80; X5 holds if judged.

## Limits
No graph above 400 counted rows. The six Yoo genes are re-scored with this table as description.

## Result (job 4549953, `r2146_shown_by_sequence/`)

| family | members | reached | rows | two members | whole rows: name / sequence / transcript | transcripts as paths | graph parts within 1.5 |
|---|---|---|---|---|---|---|---|
| DEFB | 31 | 18 | 137 | 0 | 104: 62 / 94 / 3 | 32 of 32 | 5 of 6 |
| CCL3L | 21 | 19 | 35 | 0 | 9: 6 / 9 / 2 | 60 of 60 | 0 of 1 (1.53) |
| CSAG | 21 | 21 | 48 | 0 | 8: 2 / 7 / 6 | 37 of 37 | 1 of 1 |
| PAGE | 21 | 21 | 79 | 0 | 17: 7 / 17 / 8 | 59 of 59 | 3 of 3 |
| NXF | 30 | 28 | 30 | 0 | 0 | 80 of 80 | 0 of 1 (2.04) |
| OPN1 | 13 | 13 | 13 | 0 | 0 | 13 of 13 | 1 of 1 |
| NOTCH2NL | 16 | 10 | 83 | 0 | 19: 3 / 19 / 17 | 53 of 53 | 1 of 1 (1.43) |
| FRG2 | 65 | 64 | 130 | 0 | 13: 3 / 13 / 2 | 95 of 95 | 0 of 1 (2.73) |
| ZNF705 | 50 | 43 | 52 | 0 | 2: 0 / 2 / 1 | 127 of 127 | 0 of 1 (1.90) |
| UGT2B | 66 | 61 | 79 | 0 | 4: 2 / 4 / 1 | 138 of 138 | 0 of 1 (3.20) |
| LILR | 57 (15 flagged) | 57 | 87 | 0 | 6: 1 / 6 / 0 | 295 of 295 | 0 of 1 (1.70) |

- **X1 HOLDS:** 355 of 391 (0.908), close to the bar; DEFB (18 of 31) and NOTCH2NL (10 of 16) are low.
- **X2 HOLDS:** 0 of 773.
- **X3 HOLDS:** 342 of 342. Names only: 246 of 342 (0.719), under 0.80 as predicted. The sequence test passed 171 of
  182 whole rows, and a name covered the other 11: as registered it is weak and of the same kind as the row rule.
  Assembled transcripts lie on 40 of 182 whole rows (member rows 148 of 431).
- **X4 HOLDS:** 989 of 989 member transcripts are graph paths; gene models over several copies 4 of 391 (all UGT2B).
- **X5 HOLDS**, on one family: NOTCH2NL is the only strict recent expansion (10 of 12 classed copies specific); its
  graph is one part of 1.43 x its longest row. Families that are not recent expansions run from 1.1 to 3.2.
- Yoo with this table (description): 100 of 101 gene rows matched by a counted row. Counted rows without a Yoo row:
  295 of 410; 277 are JMJD7-PLA2G4B, whose 358 members (19 gorilla seeds) are mostly another family (161 "FLJ"
  and 103 uncharacterised genes across the genome); now that every member has its own row they are all counted.
  Without that gene 18 of 133 (0.135).

**State of the goal after this row.** On families used for no rule: reach holds (four panels, 0.91 to 0.97); rows
with two members are gone; every member transcript is in the graph; the one strict recent expansion is within 1.5.
Two things rest on a reading the user has to accept or reject: (a) "shown" by sequence for whole rows (names alone
give 0.72 here and 0.54 in row 2134); (b) the size bar judged on a single family in this panel (five of six strict
recent expansions over rows 2134 and 2146 with the per-part reading on seen data, one unseen). One thing fails:
the extra rows against Yoo for JMJD7-PLA2G4B, a member-list problem of row 2082's rule on that gene.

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

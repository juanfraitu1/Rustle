# PREREG row 2134: a genome's own members keep their own places; gene models over several copies are not copies (2026-12-05)

Goal of 2026-12-04, after row 2132. Workspace `r2134_own_places` (2133 was taken by another session). Written
before any table or graph of the ten families below exists.

## Why
Row 2132: rows still hold two members (56 of 899) because a long gene model from any genome, used as a query,
explains the most exon bases and takes a place where that genome's own annotation already shows separate copies.
The graph bars failed for the same reason, and because a model over several copies has transcripts that cannot lie
in a row of one copy.

## Rules (designed on the eleven families of rows 2124 and 2132, fixed here)
- **`@own`** (final table only): in each genome the members' own places are kept first and are never replaced;
  rows from other queries are added where they do not overlap them. An own member whose place holds two or more
  other own members side by side is a **gene model over several copies**: it gets no row.
- **Gene models over several copies** (those, plus the ones `@units` finds) stay members for the reach claim, are
  listed in `claims.json`, and are left out of the member set of the graph. Their number is reported.
- Reach (U1) stays leave-own-out: rows built without the genome's own queries, all members counted.
On the designed-on families (`@clean@units@own`): rows with two members 2 of 2,169 over ten families (SSX, SPANX,
FOXD4, TRIM49, PSG, MAGEA, TSPY, FAM90A, CT47A, USP17L); graphs TSPY 1.25, FAM90A 0.99, SPANX 1.38, PSG 1.35,
FOXD4 1.34, SSX 3.39; member transcripts complete in all six once the models are left out (1 or 2 per family).

## Families (none used for any rule; seeds by human symbol)
CT45A, VCX (VCX / VCY), RBMY, DAZ, CDY, AMY (AMY1 / AMY2), TP53TG3, PRR20, FAM72, HSFX (HSFX / HSFY).
Tables `FAMILY@clean@units@own`; surplus report; graph from the counted rows.

## Claims (pooled over the ten families unless stated)
- **W1:** members reached without their own genome >= 0.90.
- **W2:** rows with two members <= 0.05.
- **W3:** rows without a member set aside or confirmed >= 0.80 (line G2b).
- **W4:** in every family with a graph, >= 0.99 of the transcripts of the members (gene models over several copies
  left out) are paths; and those models are <= 0.05 of all members pooled.
- **W5:** every strict recent expansion (>= 0.80 of classed copies specific) has graph size <= 1.5 x its longest row;
  at least one such family must exist for the claim to be judged.
Predicted: W1, W2, W3, W4 hold; W5 holds if judged (the Y-chromosome families are the likely recent expansions, and
palindrome arms may break it).

## Limits
No graph above 400 counted rows. Yoo's table is re-scored on the six Yoo genes with the new table as description
only (those genes were seen in row 2124).

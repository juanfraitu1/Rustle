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

## Result (job 4549586, `r2134_own_places/`)

| family | members | reached | rows | two members | whole rows (named / can speak) | transcripts as paths | strict recent | graph / longest row |
|---|---|---|---|---|---|---|---|---|
| CT45A | 37 | 35 | 43 | 0 | 2 (1 / 2) | 93 of 93 | no | 1.97 |
| VCX | 54 | 49 | 68 | 0 | 0 | 60 of 60 | yes | 1.14 |
| RBMY | 97 | 88 | 178 | 2 | 9 (7 / 8) | 260 of 260 | yes | 1.05 |
| DAZ | 40 | 39 | 47 | 0 | 0 | 69 of 69 | no | 0.81 |
| CDY | 94 | 91 | 153 | 0 | 58 (4 / 6) | 99 of 101 | yes | 1.23 |
| AMY | 30 | 30 | 33 | 3 | 1 (0 / 1) | 62 of 62 | no | 1.16 |
| TP53TG3 | 20 | 17 | 47 | 0 | 3 (1 / 1) | 60 of 60 | yes | 1.19 |
| PRR20 | 113 | 113 | 147 | 0 | 31 (1 / 1) | 113 of 113 | yes | 2.05 |
| FAM72 | 8 | 8 | 9 | 0 | 1 (1 / 1) | 55 of 55 | no | 1.05 |
| HSFX | 60 | 53 | 109 | 0 | 38 (1 / 29) | 126 of 126 | no | 2.62 |

- **W1 HOLDS:** 523 of 553 (0.946). **W2 HOLDS:** 5 of 834 (0.006).
- **W3 FAILS** (predicted to hold): 146 of 273 (0.535). There are 143 whole rows without a member and a name confirms
  16; for 94 no annotation can speak at all (orangutan CDY 54, PRR20 30). An assembled transcript lies on 11 of 143
  whole rows, against 245 of 561 member rows: these are unannotated, mostly unexpressed sequence copies.
- **W4 FAILS** (predicted to hold): CDY 0.980. Its two missing members are 791 bases long, under the 1,000-base
  alignment floor of the row rule, so even their own query makes no row. Models over several copies: 4 of 553.
- **W5 FAILS** (predicted to hold): four of five strict recent expansions are within 1.5; PRR20 is 2.05. Its graph has
  two unconnected parts: the expansion (138 rows, longest 3.1 kb) and a single-copy relative found once in each
  genome (6 rows, 4.3 kb).
- Yoo with this table (description; genes seen in row 2124, rule not designed on them): 98 of 101 gene rows matched
  by a counted row, 23 of 137 counted rows without a Yoo row (0.168; was 142 of 248).

**Reading.** Own places first ends the joined rows (0.006) at no cost in reach. What is left: (1) a whole row can
rarely be confirmed by a name or by RNA, because it is exactly the kind of copy an annotation omits; (2) short
members need their row from the annotation, not from an alignment; (3) the size bar must be read per connected
part of the graph, or an old relative in the member list counts against the expansion.

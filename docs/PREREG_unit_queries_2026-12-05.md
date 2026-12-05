# PREREG row 2132: gene models over several units are not queries; the whole chain on seven new families (2026-12-05)

Goal of 2026-12-04, after rows 2124 and 2130. Workspace `r2132_unit_queries`. Written before any table or graph of
the seven families below exists.

## Why
Row 2124: in FAM90A one annotated member is a 27 kb gene model over three or four 7.6 kb units; as a query it comes
first and joins tandem copies under every keeping rule (84 of 153 rows). Row 2130: the 1.5 bar was tested on
families I called recent expansions at "half of the classed copies specific", which let in ANKRD20A (0.53) and
SPDYE (0.62); their graphs are three copies long because most graph bases are used by under a tenth of the rows.

## Rules (designed on seen families, fixed here)
- **`@units`:** member spans are aligned to each other (minimap2 asm20, `-N 500 -p 0.1`). A member is a multi-unit
  model when at least half of the other members that align to it by half of their own length do so at two or more
  places side by side. Such a member stays a member (it must still be reached) but is not a query.
  Designed on FAM90A, CT47A, GAGE, USP17L (flags 1, 2, 2, 2 members; none in CTAGE, GOLGA8, PRAMEF; 7 in SPDYE, 2 in
  NPIP, 1 in NBPF). On the designed-on families with the default keeping rule: rows with two members FAM90A 67 of
  152 -> 3 of 262, CT47A 3 of 34, USP17L 0 of 855, GAGE 4 of 88; reach unchanged.
- **Gene test on the row's strand (`surplus`, line G2s):** a gene on the other strand cannot speak for a whole row.
  On the four families of row 2124: 14 of 37 (was 14 of 48).
- **Recent expansion, strict:** at least 0.80 of the classed copies are `specific`.

## Families (none used for any rule; seeds by human symbol)
SSX, SPANX, FOXD4, TRIM49 (TRIM43 / 48 / 49 / 51 / 64), PSG, MAGEA, TSPY. Members by row 2082's rule.
Tables: `FAMILY` (default) and `FAMILY@clean@units`; graph from the counted rows of the second.

## Claims (pooled over the seven families, `@clean@units`, unless stated)
- **U1:** members reached without their own genome >= 0.90.
- **U2:** rows with two members <= 0.05, and not above the default table's share.
- **U3:** rows without a member set aside or confirmed >= 0.80 (line G2b).
- **U3s:** whole rows without a member, where a gene on the row's strand can speak, carry the family name >= 0.80.
- **U4:** in every family at least 0.99 of the members' transcripts are paths of the graph.
- **U5:** every strict recent expansion has graph size <= 1.5 x its longest row. Not judgeable if there is none.
Predicted: U1, U2, U3 hold; U3s FAILS (names confirmed 0.38 on the seen families); U4 FAILS in at least one family
(one unreached member with several transcripts is enough); U5 holds.

## Limits
A family with more than 400 counted rows gets no graph (reported as not built). TSPY sits on the Y chromosome;
genomes without a Y contribute no rows. Class labels come from row 2082 and are not re-derived.

## Result (job 4549399; graphs rebuilt on the login node after a crash in the print line, `r2132_unit_queries/`)

| family | members | reached | rows | two members (default -> @units) | whole rows named / can speak | transcripts as paths | graph / longest row |
|---|---|---|---|---|---|---|---|
| SSX | 81 | 77 | 121 | 8 -> 3 | 11 / 13 | 284 of 289 | 1.59 |
| SPANX | 35 | 32 | 101 | 2 -> 0 | 40 / 40 | 39 of 40 | 1.38 |
| FOXD4 | 41 | 39 | 73 | 0 -> 0 | 0 / 0 | 63 of 63 | 1.58 |
| TRIM49 | 184 | 180 | 182 | 21 -> 21 | 6 / 10 | 243 of 243 | 2.44 |
| PSG | 70 | 68 | 69 | 22 -> 19 | 0 / 0 | 187 of 187 | 0.45 |
| MAGEA | 98 | 92 | 103 | 12 -> 12 | 10 / 14 | 266 of 266 | 3.86 |
| TSPY | 183 | 181 | 250 | 1 -> 1 | 6 / 7 | 345 of 345 | 1.75 |

- **U1 HOLDS:** 669 of 692 (0.967). No fusion partner flagged in any of the seven.
- **U2 FAILS** (predicted to hold): 56 of 899 (0.062); the default has 66 of 900. `@units` took four models out
  (PSG 2, SPANX 1, SSX 1). Of the remaining joined rows, 41 of 55 looked at come from a query more than twice as
  long as the members in the row: a gene model over neighbouring genes (TRIM49 over TRIM49B + TRIM64C on opposite
  strands; an orangutan PSG model of 106 kb over PSG6 + PSG7). The rule misses them because a short member aligns
  to the long model in pieces, none covering half of it.
- **U3 HOLDS:** 215 of 251 (0.857). **U3s HOLDS** (predicted to fail): 72 of 84 (0.857); without the strand rule 73
  of 84. Names confirm here where they did not in row 2124 (14 of 48): SPANX alone is 40 of 40.
- **U4 FAILS** (as predicted): SPANX 0.975, SSX 0.983; all missing transcripts belong to members without a row.
- **U5 FAILS** (predicted to hold): TSPY is the only strict recent expansion (92 of 102 classed copies specific);
  graph 68 kb against a longest row of 39 kb, 1.75.

**Reading.** Reach, the set-aside share and, on this panel, name confirmation hold. Two things do not: rows joined
by long gene models, and the graph bars. Both trace to the same cause: the final table lets a query from another
genome decide the row at a place where the genome's own annotation already says where the copies are.
Next (row 2133): in the final table a genome's own members keep their own places first; the reach claim stays
leave-own-out.

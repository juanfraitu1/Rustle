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

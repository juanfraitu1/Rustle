# Pre-registration: a member needs a like copy (row 2155, 2026-12-05)

Goal of 2026-12-04, user rulings of 2026-12-05 (see `PREREG_member_support_2026-12-05.md`). Row 2153's member rule
(support against the human seeds) set aside 0.27 of the members and removed copies Yoo lists; it was not adopted.

## Form under test: `famrows FAMILY@clean@units@own@host@mutual SECOND NAME_REGEX`
- `@mutual` (new). A gene of the member list stays a member when it is a seed (the human gene carries the family
  name: support from the literature), OR its gene span and another member's span cover at least half of each other
  in the same direction of the two genes (support from similarity and coverage: it has a like copy). Otherwise it is
  set aside like a fusion partner: not a query, its row has kind `partner`, not counted, not in the graph.
- `@host` (row 2150) and candidates (row 2147) unchanged.
Why members against members and not against seeds: the copies of a segmental duplication are often partial copies
of the ancestral gene (Yoo's MAPKBP1, SPTBN5, DOK7), so they cover each other but not the human gene.

## Designed on (seen)
Eighteen families (row 2147 panel and the Yoo genes): 44 of 696 members set aside by the prototype (GOLGA2P's 120 kb
model, MLLT10P1, CENPJ, unnamed short gorilla genes). Yoo with the form and `@blank`: matched 97 of 104 (0.933),
extra rows 22 of 135 (0.163). GOLGA2P reach 19 of 21. Graphs of the design families not rebuilt.

## Judged on (member lists and age classes seen, no table, no graph)
- Strict recent expansions (at least 0.80 of dated copies lineage-specific) of the fourth scan of 69 families
  (`r2147_candidate_rows/age13/`): MAGED4, TMEM185. Only two; the scan found no more.
- Mostly recent (0.60 to 0.80), reported without a bar: GGTLC, FAM156, H3C, RASA4, PGA.
- General panel: the 35 families of the third scan with 10 to 60 members whose tables were never built (`age12/`).
List in `r2155_like_copy/panel.tsv`. Name expressions: seed expressions with word boundaries.

## Claims (pooled over the 42 families unless said)
- **M1:** members reached without their own genome >= 0.90.
- **M2:** rows holding two members <= 0.05.
- **M3:** in every graph (at most 400 counted rows) >= 0.99 of the transcripts of the graph's members are paths.
- **M4:** members left out of the graph (hosts + gene models over several copies) <= 0.05.
- **M5:** in MAGED4 and TMEM185 every graph part of three or more rows is <= 1.5 x its longest row.
- **M6:** members set aside by `@mutual` <= 0.15 of the listed members.

Predicted: M1, M2, M4, M6 hold. M3 uncertain (one graph missing one member broke it in row 2153). M5 holds for
both, but two families are a thin test of the size bar.

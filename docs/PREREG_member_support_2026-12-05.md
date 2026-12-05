# Pre-registration: members need support; host gene models are not copies (row 2153, 2026-12-05)

Goal of 2026-12-04. User rulings of 2026-12-05: (1) a gene model that hosts a family piece is not a copy; (2) candidate
rows listed and not counted are acceptable; (3) the Yoo extras may be examined; (4) all families are in scope, and a
member must be supported by the literature or by similarity / coverage.

## Form under test: `famrows FAMILY@clean@units@own@host@support SECOND NAME_REGEX`
- `@support` (new, ruling 4). A gene of the member list is a member when it is a seed (the human gene carries the
  family name), OR its own symbol or description carries the family name, OR its transcript and a seed's transcript
  cover at least half of each other in the same direction. Otherwise it is set aside like a fusion partner: not a
  query, its row has kind `partner`, not counted, not in the graph.
- `@host` (row 2150, ruling 1). A member touched but not reached by the rows built without its own genome gets no
  row of its own and is left out of the graph's member set.
- Candidates (row 2147, ruling 2): a whole row without a named gene is listed, not counted.

## Designed on (seen)
Eighteen families of rows 2147 and the Yoo genes: 109 of 710 members lose support (read-through ARHGAP11A-SCG5,
CENPJ, MLLT10P1, unnamed short gorilla genes). Mutual cover alone drops named ape genes (gorilla DOK7), hence the
name clause. ARHGAP11 graph 1.43. GOLGA2P gets worse (15 of 31 set aside, reach 10 of 16, graph 1.95).

## Judged on (member lists and age classes seen, no table, no graph)
- Strict recent expansions (at least 0.80 of dated copies lineage-specific) of the third scan of 57 families
  (`r2147_candidate_rows/age12/`): CGB, DDX11L, FAM41, RSPH10B, TEX28, ABCC6P (2 dated copies only).
- General panel: the 29 families of the second scan with 10 to 60 members that are not strict recent expansions
  (`age11/`; list in `r2153_member_support/panel.tsv`).
Name expressions: the seed expressions with word boundaries in place of the anchors.

## Claims (pooled over the 35 families unless said)
- **S1:** supported members reached without their own genome >= 0.90.
- **S2:** rows holding two members <= 0.05.
- **S3:** in every graph (families with at most 400 counted rows) >= 0.99 of the transcripts of the graph's members are paths.
- **S4:** supported members left out of the graph (hosts + gene models over several copies) <= 0.05.
- **S5:** in each of the six strict recent expansions every graph part of three or more rows is <= 1.5 x its longest row.
Reported without a bar: members set aside by `@support` (share and examples), candidates, hosts; the Yoo score with
the same form and `@blank` (design data since ruling 3, so not a claim).

Predicted: S2, S3 hold. S1 uncertain: setting members aside removes queries, and on GOLGA2P that cut reach. S4
uncertain. S5 holds in at least five of six, so as written it is uncertain; CGB (76 members, LHB / CGB cluster) is
the likeliest to break.

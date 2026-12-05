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

## Result (2026-12-05, job 4550354, workspace `r2153_member_support/`)
| Claim | Measured | Outcome |
|---|---|---|
| S1 supported members reached without their own genome | 452 of 497 (0.909); VCY 2 of 13, FAM41 0 of 3, EIF3C 0 of 2 | holds, narrowly |
| S2 rows with two members | 0 of 1,663 | holds |
| S3 member transcripts as paths, every graph | 34 of 35 graphs at 1.000; APOBEC3 76 of 77 (0.987, one member without a row) | FAILS (one graph) |
| S4 supported members left out of the graph | 24 of 497 (0.048), all 24 are host gene models | holds, narrowly |
| S5 graph part <= 1.5 x longest row, six strict recent expansions | DDX11L 1.06, RSPH10B 1.10, TEX28 1.12, ABCC6P 1.02 pass; CGB 1.99, FAM41 1.54 fail | FAILS (4 of 6) |

Predictions: S2 right; S3 wrong; S1 and S4, called uncertain, hold; S5 wrong (said at least five of six; CGB did
break as flagged, FAM41 was not expected).

**The support rule sets aside too much.** 186 of 683 listed members lose support (0.27; 0.15 on the design
families): FAM41 23 of 26, ANKRD30B 32 of 43, TRIM73 10 of 13, EIF3C 8 of 10. FAM41 is left with 3 members and its
graph (three rows, 1.54) is no longer the family.

**Yoo (design data, `@blank`): the rule removes copies Yoo lists.** Matched 92 of 104 (0.885, under the 0.90 bar;
98 of 104 without `@support`); six of the misses are rows the rule turned into `partner` (gorilla DOK7 four,
chimpanzee SPTBN5 two). Extra rows fall to 15 of 123 (0.122). So `@support` buys fewer extra rows at the price of
losing published copies: the mutual half cover of transcripts fails for real copies whose gene model is short or
split, and the name clause does not rescue them because RefSeq calls them LOC genes.

Other families over 1.5 outside S5 (not strict recent expansions): APOBEC3 2.35, CYP2D 2.18, TRIM43 1.77,
ANKRD30B 1.77, FAM27 1.76. Candidates 569 (FAM27 439). Hosts 24 (CGB 6).

Reading: `@host` behaves (24 hosts, 0.048, reach and transcripts intact). `@support` in this form is not a sensible
member definition: it is not adopted and stays an opt-in switch. Size bar over all unseen strict recent expansions,
any form: 13 of 17 (fails GOLGA2P, ARHGAP11, CGB, FAM41).
Not checked: why CGB is 1.99 (LHB / CGB genes of different length in one part is the guess); the one APOBEC3
member without a row; why VCY is reached 2 of 13.

## Correction (2026-12-05)
The job script of this row read the panel without `read -r`; the name expressions lost their backslashes and matched
nothing, so every `whole` row was labelled `candidate`. Candidate and counted-row figures here are off by the
confirmed whole rows; reach, two-member rows, left-out and set-aside figures are unaffected. Not rerun (rule not adopted).

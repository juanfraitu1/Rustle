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

## Result (2026-12-05, job 4550549, `r2155_like_copy/run.4550549.out`)
All six claims hold on the 42 unseen families.
- **M1 holds:** 902 of 991 members reached without their own genome (0.910).
- **M2 holds:** 1 of 3,539 rows holds two members (KIR).
- **M3 holds:** 2,701 of 2,701 member transcripts are paths; no graph below 0.99.
- **M4 holds:** 27 of 991 members left out of the graph (0.027; 26 host models).
- **M5 holds:** MAGED4 1.02; TMEM185 1.04 and 1.26. The five mostly recent families are within 1.5 too (1.12 to 1.23).
- **M6 holds:** 66 of 1,057 listed members have no like copy (0.062).
Predictions: all as predicted; M3 was the uncertain one.

Limits, read before quoting:
- The size bar was tested on two strict recent expansions only. With rows 2147, 2150, 2153: 15 of 19, and the four
  failures (GOLGA2P, ARHGAP11, CGB, FAM41) were run without `@mutual`; on GOLGA2P and ARHGAP11 the switch is design data.
- Reach is zero in H3C (0 of 4) and FAM197Y (0 of 45) and low in MT1 (4 of 10), FAM66 (12 of 17); the pooled figure hides it.
- General families (no bar) reach 2.96 x the longest row (ZNF595, AKR1C 2.82, BEX 2.48): old families do not fold.
- Candidate rows are many where the family is a repeat-like pseudogene: PGM5P 1,270, FAM66 142. Listed, not counted (ruling 2).
- UGT1A: `@clean` sets aside 29 of 35 listed members and six rows remain. Not examined.
- Not the default; the switch stays opt-in until the user rules.

## Follow-up, not registered (2026-12-05, job 4550610, `r2155_like_copy/again.4550610.out`)
The six strict recent expansions of row 2153 and APOBEC3, same form. These families had been seen under the form of
row 2153, never under `@mutual`; the switch was not changed after the look.
- Size: DDX11L 1.07, FAM41 1.33 (was 1.54), RSPH10B 1.10, TEX28 1.15, ABCC6P 1.03 hold; **CGB 1.59 fails** (was 1.99).
  Five of six.
- Reach: 132 of 143 over the six. FAM41 keeps 21 of 24 members (row 2153's rule kept 3).
- Transcripts: all graphs complete, APOBEC3 94 of 94 (was 76 of 77). APOBEC3 graph 2.72 x (old family, no bar).
Strict recent expansions under this form so far: 7 of 8 within 1.5 (two registered, six follow-up). CGB not examined:
the family holds two gene kinds (CGB and LHB), which may be why it does not fold.

## Design families under the form (2026-12-05, job 4550642, `r2153_member_support/seen_g_*`; design data, not a test)
ARHGAP11 1.43 (was 1.59), 29 of 29 transcripts. GOLGA2P 1.68 (was 2.48), 28 of 28 transcripts: still above the bar.
With CGB (1.59) that makes two recent expansions the form does not bring under 1.5.

## Correction (2026-12-05, rerun `r2155_like_copy/fix_*`, job 4552443)
The job scripts of this row read the panel without `read -r`, so the name expressions lost their backslashes
(`\bCGB\d` arrived as `bCGBd`) and matched nothing: every `whole` row was labelled `candidate`. Rerun with the
expressions intact and no switches (the new default, below).
- Unchanged: M1 902 of 991 (0.910), M2 1 of 3,539, M3 all member transcripts, M4 27 of 991, M6 66 of 1,057.
- Changed: 36 of the 1,649 rows first labelled `candidate` are confirmed `whole` rows and are counted (1,613 remain).
- Graph sizes with those rows in: MAGED4 1.02, TMEM185 1.04 / 1.26, DDX11L 1.05 (was 1.07), RSPH10B 1.10,
  TEX28 1.14, ABCC6P 1.04, FAM41 1.47 (was 1.33), CGB 1.59 (as before). The design families ARHGAP11 and GOLGA2P
  were not rerun.

## User rulings (2026-12-05)
1. Candidate rows stay listed, not counted.
2. The form `@clean@units@own@host@mutual` is the default of `famrows`; `FAMILY@plain` gives the old behaviour.
3. CGB and GOLGA2P are accepted as named exceptions to the size bar.
4. Fusion partners stay flagged; a protein-coding count is printed beside the copy count.

## Scope of the job-script fault (checked 2026-12-05)
The name expressions of the design families and the Yoo genes (`r2147_candidate_rows/names.tsv`: `GOLGA2|golgin A2`,
`ARHGAP11|Rho GTPase...`, `MAPKBP1|...`) hold no backslash, so their tables were built with intact expressions.
These figures therefore stand as first reported and need no rerun: Yoo's table VIII.38 under the form (now the
default), 97 of 104 rows matched (0.933) and 22 of 135 extra (0.163); ARHGAP11 1.43; GOLGA2P 1.68.

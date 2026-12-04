# PREREG row 2116: rows kept on the exons a member shares with its subfamily (2026-12-04)

Follow-up of row 2115 (user: "yes, lets perfom the fix for the surplus rows"): half of row 2114's rows hold no
member, because a gene-span query carries the foreign half of fusion genes and neighbouring duplicated sequence.
Written before any alignment of this row. Workspace `r2116_core_exons`; `blocks_units.py famrows ... FAMILY@core`.

## Change (one rule, fixed here)
- The queries (gene spans of all members of six genomes) are aligned to each other (`-x asm20 -c -N 500 -p 0.1`,
  alignments >= 1,000 bases). Two members are linked when the exon bases they share are >= half of the exon bases of
  the one with fewer. **Subfamily** = members connected by links.
- **Core exons** of a member = its exon bases covered by alignments to at least half of the other members of its
  subfamily. A member alone in its subfamily, or with no core base, keeps all its exons.
- A candidate row is kept at >= half of the query's CORE exon bases, and candidates are ordered by core exon bases
  explained. Everything else as row 2114 (the annotated genes of a row are still looked up on the place of all the
  query's exons).

## Families
- **Judged, pooled: POTE and RGPD**, never aligned or looked at here; both hold fusion genes (POTE-actin; RGPD =
  RANBP2 + GCC2). Members by row 2082's rule (`copy_age.py`, seeds human `^POTE[A-Z][0-9]*P?$`, `^RGPD[0-9]+$`), run
  for this row. Each is run with the plain rule of row 2114 and with core exons.
- **Description only:** the seven families of rows 2114 / 2115, on which the rule was designed.

## Claims (POTE + RGPD pooled; rows counted once as in row 2115)
- **F1:** with core exons, rows without a member are at most half as many as with the plain rule. Predicted: holds.
- **F2:** with core exons, >= 0.90 of members lie in a row built without their own genome (row 2114's L1).
  Predicted: holds, a little under the plain rule.
- **F3:** with core exons, at least half of the remaining rows on another gene carry the family name
  (`POTE|POTE ankyrin domain`; `RGPD|RANBP2[- ]like and GRIP domain`). Predicted: holds, about 0.6; I was wrong on
  this kind of claim in row 2115.
Description: for all nine families, plain against core: rows, with a member, other gene, no gene, family names,
members reached, rows with two members, age AUC; how many members have a core smaller than their exons.

## Limits stated beforehand
The rule was designed on seven families after seeing their surplus; two unseen families are a small test. Core
exons need other members: a fusion that most of a subfamily shares stays core. A family name is homology-based
naming, not copy-level truth. Nothing here feeds the family definition.

## Result (job 4548437, 39 min; `r2116_core_exons/{plain,core}_FAMILY/rows.tsv`, `surplus_unseen.log`, `surplus_seven.log`)
Members by row 2082's rule: POTE 159, RGPD 67. Judged pool, rows counted once:

| | rows | with a member | other gene | no gene |
|---|---|---|---|---|
| plain | 499 | 225 | 134 | 140 |
| core exons | 507 | 226 | 131 | 150 |

- **F1 FAILS:** 281 rows without a member with core exons, 274 plain. No reduction; I predicted at most half.
- **F2 HOLDS:** 211 of 226 members in a row built without their own genome (0.934; plain 212). Tandem separation
  and age stay above their bars (POTE age AUC 0.835, RGPD 0.716; plain 0.859, 0.825).
- **F3 FAILS:** 2 of 131 other-gene rows carry the family name (0.015; predicted 0.6). Human no-gene rows: all 43 are
  a GENCODE gene, 3 with the family name.

**Why.** The foreign sequence is inside the member list, where the row rule cannot reach it. Row 2082's member rule
(transcript against seed transcripts) took 16 actin genes (ACTB, ACTA1, ACTG1 of the six genomes) into POTE through
the POTE-actin transcripts, and RANBP2 into RGPD. POTE then falls into 14 subfamilies whose exons are almost all
core (570,649 of 602,018 bases), and 85 of its other-gene rows are unnamed pseudogenes; in RGPD the GCC2 part is
shared by nearly every member, so it is core (the limit stated beforehand). The rule only acts where a minority of
a subfamily carries the foreign part.

**The seven designed-on families (description).** Unchanged within a few rows, except NPIP: its core is 327,906 of
828,318 exon bases. There the other-gene rows fall from 143 to 84 and the human no-gene rows that are an NPIP gene
in GENCODE rise from 13 to 26 of 30, but the members reached without the own genome fall from 132 to 109 of 152 and
the rows grow from 496 to 607 (bonobo no-gene rows 98 to 206). Pooled over the seven: family name on other-gene
rows 74 of 248 (plain 82 of 307), human no-gene rows named 50 of 76 (plain 37 of 77).

**Reading.** Core exons are not the fix and are not adopted; `@core` stays an opt-in switch. The surplus rows have
two sources that this row separates: (1) fusion partners and parent genes that the transcript-based member rule
already counts as members (actin in POTE, RANBP2 in RGPD, PKD1P-NPIP, USP6): a property of the member list;
(2) relatives the annotation names differently or not at all. What the table supports as it stands: rows with a
member (reach, tandem separation, age), and whole no-gene rows with transcripts as candidates.
Not done: cleaning the member list (a member must share exons with the seeds' own subfamily, or fusions are
flagged): that touches how members are defined and is the user's decision; why NPIP loses members under core exons.

## Addendum, description (user: "lets check for why NPIP loses and whether the unnamed POTE pseudogenes are actin or ankyrin")
`r2116_core_exons/why2.py`, `why2.log`; no claim, no new alignment.
- **NPIP, the 23 members lost under core exons: all 23 through the order in which rows are kept, none through the
  core itself.** For each, a candidate row that passes the core rule holds the member; the rows kept at that place
  are shorter ones. Ordering by core exon bases explained puts candidates from short queries on a par with long
  ones (a member's core is a median 0.49 of its exons), and a short row kept first drops the long one that overlaps
  it. No member is reached "only by exons outside the core".
- **POTE, the 118 other-gene rows of the plain table: 87 are actin** (query = an actin member, gene at the place =
  an actin gene or actin pseudogene by its description), 5 are ankyrin-repeat genes (ANKRD18B and alike), 1 POTEA,
  25 carry no informative description (uncharacterized LOC, one snoRNA).
- **Correction to the result above:** the POTE member list holds 85 actin genes of 159 members (by description:
  ACTB, ACTA1, ACTG1 and "actin-like" LOC genes), not 16; 66 are POTE / ankyrin, 8 other.
Reading: more than half of what row 2082's rule calls POTE is the actin family, reached through the POTE-actin
transcripts; the POTE surplus is the actin pseudogenes. For NPIP the core idea is not what loses members: the
keeping order is.

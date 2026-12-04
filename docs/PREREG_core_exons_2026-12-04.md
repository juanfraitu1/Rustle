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

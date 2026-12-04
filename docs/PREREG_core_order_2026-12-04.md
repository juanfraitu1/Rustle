# PREREG row 2118: core exons with the rows kept in the plain order (2026-12-04)

Follow-up of row 2116's addendum (user: "can we try the different order?"): under core exons all 23 lost NPIP members
were lost because candidate rows were kept in order of CORE exon bases explained, which puts short queries level
with long ones. Written before any alignment or re-ordering of this row. Workspace `r2118_core_order`;
`blocks_units.py famrows ... FAMILY@corelong`.

## Change (one rule, fixed here)
A candidate row is still kept only at >= half of the query's core exon bases (row 2116). The ORDER in which
candidates are kept is the one of row 2114: by all exon bases of the query explained (share of all exons x all exon
bases). Nothing else changes.

## Families
- **Judged, pooled: NBPF and NUTM2**, never aligned or looked at here (members by row 2082's rule, seeds human
  `^NBPF[0-9]+P?$`, `^NUTM2[A-G]$`, run for this row). Each with three rules: plain (row 2114), core (row 2116),
  core in the plain order.
- **NPIP: one claim, marked as designed-on** (the mechanism was seen in the addendum, the numbers under the new
  order were not).
- Description only: the other eight families.

## Claims
- **O1 (NBPF + NUTM2):** with core exons in the plain order, >= 0.90 of members lie in a row built without their
  own genome, and no more than 0.02 below the plain rule. Predicted: holds.
- **O2 (NBPF + NUTM2):** rows without a member are not more than with the plain rule. Predicted: holds, about equal
  (few members of these families should carry a foreign part).
- **O3 (NPIP, designed-on):** members reached without their own genome >= 129 of 152 (plain 132, core 109), AND at
  least 20 of the human no-gene rows are an NPIP gene in GENCODE (plain 13 of 30, core 26 of 30). Predicted: holds.
Description: all eleven families under the three rules: rows, with a member, other gene, no gene, family names,
rows with two members, age AUC.

## Limits stated beforehand
O3 is on the family the order was chosen for. NBPF genes are long with repeated domains inside; the frozen row rule
may cut them badly under every rule alike. POTE and RGPD cannot improve (row 2116: their foreign part is in the
member list). Family names are homology-based naming. Nothing here feeds the family definition.

## Result (job 4548551, 53 min; `r2118_core_order/{plain,core,long}_FAMILY/rows.tsv`, `surplus_*.log`)
Members by row 2082's rule: NBPF 122, NUTM2 58.

| NBPF + NUTM2 | members reached (of 180) | rows | with a member | without a member |
|---|---|---|---|---|
| plain (row 2114) | 140 (0.778) | 342 | 165 | 177 |
| core, core order (row 2116) | 148 (0.822) | 320 | 163 | 157 |
| core, plain order (this row) | 144 (0.800) | 335 | 167 | 168 |

- **O1 FAILS on the bar:** 0.800, bar 0.90. It is not below the plain rule (the second half of the claim holds), but
  the reach is under 0.90 with every rule: NBPF 89 / 97 / 93 of 122, NUTM2 51 of 58 with all three. The limit stated
  beforehand (long NBPF genes with repeated domains) is the likely cause for NBPF; NUTM2 not examined.
- **O2 HOLDS:** 168 rows without a member against 177 plain.
- **O3 FAILS as written.** NPIP reaches 132 of 152 members (plain 132, core order 109): the loss is repaired. But
  only 14 human rows are left without a gene, so the bar of 20 named rows cannot be met; all 14 are an NPIP gene in
  GENCODE (plain 13 of 30, core order 26 of 30). I set the bar as a count where a share was meant.
- NPIP otherwise: rows 518 (plain 496, core order 607), with a member 134 (128, 110), other gene 90 with 27 named
  (plain 143 with 24), no gene 294, of which bonobo 172 (109 whole, 26 with transcripts; plain 98) and chimpanzee 59.
- The other eight families: members reached equal to the plain rule in every one (GOLGA8 172, GOLGA6L 226, CT47A 23,
  XAGE 19, SPATA31 71, TBC1D3 84, POTE 149, RGPD 63). Seven families pooled: family name on other-gene rows 84 of
  253 (plain 82 of 307), human no-gene rows named 38 of 60 (plain 37 of 77). POTE + RGPD unchanged (2 of 135).

**Reading.** Keeping candidates in the plain order repairs what core exons lost and is nowhere worse than the plain
rule on eleven families; it changes one family clearly (NPIP: a third fewer rows on other genes, every human no-gene
row a true NPIP gene) and NBPF slightly. It does not make the surplus a copy count: NPIP still has 294 no-gene rows,
most in bonobo and chimpanzee, with nothing to check them against. Not made the default; that is the user's call.
Not done: why NBPF and NUTM2 are under 0.90 with every rule; the bonobo NPIP rows.

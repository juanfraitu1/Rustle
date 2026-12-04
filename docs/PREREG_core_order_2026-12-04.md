# PREREG row 2117: core exons with the rows kept in the plain order (2026-12-04)

Follow-up of row 2116's addendum (user: "can we try the different order?"): under core exons all 23 lost NPIP members
were lost because candidate rows were kept in order of CORE exon bases explained, which puts short queries level
with long ones. Written before any alignment or re-ordering of this row. Workspace `r2117_core_order`;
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

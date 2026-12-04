# PREREG row 2122: two bounded forms of "a longer row takes the place" (2026-12-04)

Follow-up of row 2121 (user: "I think reach matters the most, but lets test the middle option and see which one
does better"). Row 2121's rule (`@grow`) raised reach above 0.90 in thirteen families but joined tandem copies in
CT47A (14 of 32 rows) and PRAMEF (14 of 340). Written before any run of the two new forms. Workspace
`r2122_keep_cap`; `blocks_units.py famrows ... FAMILY@growcap | FAMILY@growtwo`.

## What was looked at before writing (stated, since it shaped the second form)
The joined rows of row 2121 in CT47A and PRAMEF. PRAMEF: rows of 40-50 kb made by queries of 7 kb (hits chained
across gaps). CT47A: the query is itself a gene model over two copies (6.9 kb, copies are 3.3 kb), so a cap at the
query's own span cannot stop it; there the longer candidate arrives when only one of the two single copies has
been kept, takes its place, and the second copy is then dropped as a piece of it.

## The two forms (fixed here; plain exons, order of row 2114)
- **cap** (the middle option as offered): a longer candidate takes the place of the one kept row it overlaps only
  if it is no longer than 1.5 x the gene span of its own query.
- **two-pass:** the rows of the old rule (row 2114) are computed first; a longer candidate takes the place of the
  one kept row it overlaps only if it overlaps (half of the shorter) at most ONE row of that old set. So it can
  never cover two copies that the old rule kept apart, whatever the order.

## Families
- **Judged, pooled: GAGE, USP17L, PMS2**, never aligned or looked at here (seeds human `^GAGE[0-9]`, `^USP17L`,
  `^PMS2(P[0-9]+|CL)?$`; members by row 2082's rule): two tight tandem arrays and one long gene with partial copies.
  Four rules each: old, grow, cap, two-pass.
- Designed-on, one claim: CT47A and NBPF + NUTM2. Description: the other eleven families.

## Claims, for each of the two forms
- **C1 (unseen):** members reached without their own genome >= 0.90 and no more than 0.01 below `@grow`.
- **C2 (unseen):** the share of rows holding two separate members is no more than 0.01 above the old rule's.
- **C3 (designed-on):** CT47A has at most 5 rows with two members, AND NBPF + NUTM2 reach >= 160 of 180.
Predicted: two-pass holds all three; cap holds C1 and fails C3 on CT47A (and may fail C2).

## Which one "does better" (decided here)
A form that holds C1-C3 beats one that does not. If both hold: the higher number of members reached over all
sixteen families; a tie goes to fewer rows with two members. If neither holds, `@grow` stays the reach rule, since
the user ranks reach first.

## Limits stated beforehand
Two-pass inherits every case where the old rule already joined two copies. Rows with two members are seen only
where both copies are annotated. Three unseen families; nothing here feeds the family definition.

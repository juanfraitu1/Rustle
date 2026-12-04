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

## Result (job 4548772, 19 min; `r2122_keep_cap/{old,grow,cap,two}_FAMILY/rows.tsv`, `summary.py`)
Members by row 2082's rule: GAGE 57, USP17L 170, PMS2 73.

Unseen pool (members reached of 300 / rows with two members of rows):

| family | old | grow | cap | two-pass |
|---|---|---|---|---|
| GAGE | 55 / 4 of 89 | 55 / 4 of 88 | 55 / 4 of 88 | 55 / 4 of 89 |
| USP17L | 170 / 0 of 861 | 170 / 123 of 855 | 170 / 123 of 860 | 170 / 120 of 861 |
| PMS2 | 58 / 0 of 255 | 63 / 3 of 230 | 63 / 3 of 231 | 59 / 0 of 263 |
| pooled | 283 (0.943) / 0.003 | 288 (0.960) / 0.111 | 288 (0.960) / 0.110 | 284 (0.947) / 0.102 |

- **cap: C1 HOLDS** (0.960, equal to grow); **C2 FAILS** (0.110 against 0.003); **C3 FAILS** (CT47A 14 of 32 rows
  with two members; NBPF + NUTM2 166). As predicted for C3.
- **two-pass: C1 FAILS** by 0.003 (0.947, 0.013 under grow); **C2 FAILS** (0.102); **C3 FAILS** on reach (CT47A 5 of
  50, within the bar, but NBPF + NUTM2 155 of 180, bar 160). I predicted it would hold all three.
- **Winner by the rule fixed beforehand: neither form holds C1-C3, so `@grow` stays the reach rule.**

What the run shows beyond the claims:
- C2 fails for every growing rule, `@grow` included, through one family. USP17L is a single-exon gene of 1.6 kb in
  a 4.7 kb tandem unit; the old rule gives one short row per gene (0 joined), every growing rule lets a candidate
  that straddles two units take a place (120-123 joined rows of about 860). All 170 members are reached under every
  rule, so growth buys nothing there. Two-pass does not stop it because a straddling candidate overlaps only one
  old row by half.
- Sixteen families pooled, members reached of 1,855 / rows with two members: old 1,712 / 56 of 4,205; grow 1,778 /
  213 of 4,025; cap 1,777 / 201 of 4,036; two-pass 1,762 / 182 of 4,303.
- cap differs from grow in one family only: PRAMEF, joined rows 14 to 3 and members 315 to 313. It does nothing
  for CT47A (the query itself spans two copies) or USP17L.
- two-pass repairs CT47A (14 to 5) and PRAMEF (14 to 6) and gives back NBPF's gain in part (112 to 101).
- Age per row stays low in NPIP under both forms (0.51, 0.49; old rule 0.85) and falls in GOLGA6L.

**Reading.** Reach and tandem separation trade against each other and neither bounded form removes the trade: the
reach gain comes from long rows, and long rows join neighbours where the repeat unit is short (CT47A, USP17L). With
reach ranked first by the user, `@grow` is the rule; its price is joined rows in tight arrays (USP17L 14% of rows,
CT47A 14 of 32) and a weaker age signal. A table that needs both would have to pick the rule per family by unit
length (gene span against the distance between neighbouring copies), which is not tested.
Not done: making `@grow` the default of `famrows` (awaits the user's word); the per-family choice.

## Decision (user, 2026-12-04: "ok lets do grow as the default rules")
`famrows` now keeps rows by the rule of row 2121 by default (a longer candidate takes the place of the one kept row
it overlaps). `FAMILY@nogrow` gives the rule of row 2114; `@growcap` and `@growtwo` stay as switches. Checked on
CT47A with the stored alignments: the default reproduces row 2121's table and `@nogrow` row 2114's, byte for byte.
Known price, accepted with the decision: joined rows where the repeat unit is short (USP17L about 14% of rows,
CT47A 14 of 32) and a weaker age-per-row signal (NPIP 0.85 to 0.60). Tables of rows 2114-2118 were made with the
old rule and are not regenerated. Core exons remain opt-in (`@core`, `@corelong`).

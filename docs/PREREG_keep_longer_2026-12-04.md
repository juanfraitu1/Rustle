# PREREG row 2121: a short row cannot displace a longer one (2026-12-04)

Follow-up of row 2118's addendum (user: "lets do the first"): 30 of 40 unreached NBPF / NUTM2 members have a
candidate row that holds them and lose it in the keeping step, where a candidate is dropped when it overlaps a kept
row by half of the SHORTER of the two. Written before any run of the new rule. Workspace `r2121_keep_longer`;
`blocks_units.py famrows ... FAMILY@grow`.

## Change (one rule, fixed here)
Candidates are still taken in order of exon bases explained (row 2114). For a candidate c, O = the kept rows it
overlaps by half of the shorter:
- O empty: c is kept (as before).
- **c is longer than the single kept row in O: c takes that row's place** (new).
- otherwise c is dropped: it is the shorter one, or it overlaps two or more kept rows and would join copies.
Exons: the plain rule of row 2114 (all exons). Core exons are a separate switch and are only described here.

## Families
- **Judged, pooled: ANKRD36 and PRAMEF**, never aligned or looked at here (seeds human `^ANKRD36`, `^PRAMEF[0-9]`;
  members by row 2082's rule, run for this row): one family of long genes, one of compact genes in tandem.
- **NBPF + NUTM2: one claim, marked as designed-on** (the mechanism was seen, the numbers under the new rule not).
- Description: the other nine families; NPIP also with core exons in the plain order plus the new rule.

## Claims
- **K1 (ANKRD36 + PRAMEF):** with the new rule, members reached without their own genome are >= 0.90 and not fewer
  than with the old rule. Predicted: holds.
- **K2 (ANKRD36 + PRAMEF):** at most 0.10 of rows hold two members that do not overlap each other, with the new
  rule. Predicted: holds; this is where the rule could do harm (PRAMEF).
- **K3 (NBPF + NUTM2, designed-on):** members reached rise from 140 to >= 160 of 180. Predicted: holds.
Description, all thirteen families, old against new: members reached, rows, rows with two members, rows without a
member, age AUC.

## Limits stated beforehand
A longer row that takes the place of a shorter one can later swallow a neighbouring copy that comes after it in the
order; K2 sees that only where the neighbour is annotated. K3 is on the families the rule was read from. Nothing
here feeds the family definition.

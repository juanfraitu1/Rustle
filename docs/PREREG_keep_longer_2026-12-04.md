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

## Result (job 4548666, 18 min; `r2121_keep_longer/{old,grow}_FAMILY/rows.tsv`, `growcore_NPIP/`, `surplus_unseen.log`)
Members by row 2082's rule: ANKRD36 45, PRAMEF 320.
- **K1 HOLDS:** 358 of 365 members reached without their own genome (0.981); old rule 350 (0.959). ANKRD36 43 of 45
  with both, PRAMEF 307 to 315 of 320.
- **K2 HOLDS:** 16 of 400 rows hold two separate members (0.040); old rule 5 of 409 (0.012). PRAMEF 3 to 14.
- **K3 HOLDS:** NBPF + NUTM2 166 of 180 (NBPF 89 to 112 of 122, NUTM2 51 to 54 of 58); old rule 140.
All three as predicted.

Description, old rule to new (plain exons):

| family | members reached | rows | rows with two members | age AUC |
|---|---|---|---|---|
| GOLGA8 | 172 to 181 of 186 | 306 to 293 | 14 to 14 | 0.732 to 0.711 |
| GOLGA6L | 226 to 227 of 240 | 562 to 548 | 17 to 19 | 0.693 to 0.621 |
| CT47A | 23 to 23 of 25 | 50 to 32 | **3 to 14** | too few rows |
| XAGE | 19 to 19 of 19 | 57 to 57 | 0 to 0 | - |
| NPIP | 132 to 141 of 152 | 496 to 508 | 3 to 5 | **0.848 to 0.595** |
| SPATA31 | 71 to 70 of 73 | 93 to 92 | 0 to 0 | 0.934 to 0.887 |
| TBC1D3 | 84 to 86 of 89 | 186 to 182 | 0 to 1 | 0.733 to 0.774 |
| POTE | 149 to 156 of 159 | 393 to 397 | 0 to 0 | 0.859 to 0.842 |
| RGPD | 63 to 63 of 67 | 106 to 97 | 4 to 4 | 0.825 to 0.785 |
| NBPF | 89 to 112 of 122 | 266 to 181 | 3 to 7 | 0.812 to 0.732 |
| NUTM2 | 51 to 54 of 58 | 76 to 65 | 3 to 3 | 0.848 to 0.871 |
| PRAMEF | 307 to 315 of 320 | 346 to 340 | 3 to 14 | 0.959 to 0.966 |
| ANKRD36 | 43 to 43 of 45 | 63 to 60 | 2 to 2 | 4 `specific` rows |

NPIP with core exons in the plain order plus the new rule: 139 of 152 reached, 408 rows, 7 with two members, age
AUC 0.704.

**Reading.** The rule does what it was made for: reach rises in ten of thirteen families and passes 0.90 in every
one. It has two costs the registered claims did not bar. (1) In a tight tandem array it joins copies: CT47A (copies
of about 5 kb side by side) goes from 3 to 14 rows with two members, of 32; this is the limit stated beforehand. (2)
Longer rows blur the age signal: nearest-row identity separates `specific` from `shared` worse in NPIP (0.85 to
0.60), GOLGA6L and SPATA31, because a longer row carries flanking sequence that is not the copy. Not made the
default: which of reach, tandem separation and age matters most is the user's call.
Not done: a cap that stops a replacing row from growing past the query's own gene span; why SPATA31 loses a member.

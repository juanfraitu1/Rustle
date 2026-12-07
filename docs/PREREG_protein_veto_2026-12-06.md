# Pre-registration, row 2168: the protein tier as a veto inside the stage's families (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

Goal of 2026-12-05, the half still open after rows 2163 to 2167: fewer false members in the stage's (multi-copy)
family without losing members. Written before the run. Workspace `r2168_protein_veto`;
`bench/denovo_eval/protein_tier.py` (new output `OUT.veto.copies.tsv`); proteins and protein families of rows 2164,
2165, 2167 (components, coverage 0.35).

## Rule
Inside one stage family, take the loci that carry a protein. The protein family holding most of them is the
family's own. A locus whose protein lies in ANOTHER protein family leaves the stage family (loci leaving for the
same protein family stay together). Loci without a protein, and families where fewer than two loci carry one, are
untouched. So DNA alignment proposes the family and the proteins can only remove a member, never add one.
This is not one of the closed levers: it is no gate or edge relaxation, no identity or share threshold, no other
clustering; the only numbers are those of Yoo's rule, already fixed.

## What I have seen (disclosure)
The table "both" of rows 2164 / 2165 (loci in one stage family AND one protein family; it drops every locus without
a protein, so it is a different table): on A119b its pairs unrelated by any source were 17 of 974 against 111 of
1,633 for the stage. That is the hint behind this row. The veto table itself has not been computed.

## Claims (five human samples: A119b, HG002, WTC11 r1 to r3; `pairscore.py`, the usual simiiform level; a claim holds on at least 4 of 5)
- P1 precision rises by at least 0.03.
- P2 recall falls by at most 0.01.
- P3 the share of predicted pairs related by no source (false minus related, over predicted) falls to at most 0.75
  of the stage's.
Reported: the ape level; gorillas OR6737 and KB3781; loci removed per sample; the same with MCL protein families.

## Predicted
P2 holds. P3 holds. P1 fails narrowly: few loci carry a protein (a fifth to a third), so the veto can touch only a
minority of pairs; I expect +0.01 to +0.03.

## Reading
P1 to P3 hold: the veto is proposed to the user as the stage's opt-in second step where proteins exist (it needs the
`proteins` stage, so it is annotation-assisted). P2 fails: the veto removes real members and is not used. P1 fails
with P2 and P3 holding: correct but too small to matter; recorded, not proposed.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): P1 FAILS (2 of 5; before FAILS, 2 of 5); P2 FAILS (0 of 5; before FAILS, 0 of 5); P3 HOLDS (5 of 5; before HOLDS, 5 of 5). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| P1 | simiiform precision, stage -> rule, >= +0.03 | A119b | 0.848 -> 0.871 | 0.848 -> 0.870 | fails |
| P1 | simiiform precision, stage -> rule, >= +0.03 | HG002 | 0.749 -> 0.760 | 0.749 -> 0.755 | fails |
| P1 | simiiform precision, stage -> rule, >= +0.03 | WTC11 r1 | 0.734 -> 0.809 | 0.734 -> 0.798 | holds |
| P1 | simiiform precision, stage -> rule, >= +0.03 | WTC11 r2 | 0.713 -> 0.791 | 0.713 -> 0.763 | holds |
| P1 | simiiform precision, stage -> rule, >= +0.03 | WTC11 r3 | 0.743 -> 0.768 | 0.743 -> 0.770 | fails |
| P1 | simiiform precision, stage -> rule, >= +0.03 | **VERDICT (needs 4 of 5)** | 2 of 5 | 2 of 5 | **FAILS** |
| P2 | simiiform recall, stage -> rule, falls <= 0.01 | A119b | 0.763 -> 0.720 | 0.763 -> 0.706 | fails |
| P2 | simiiform recall, stage -> rule, falls <= 0.01 | HG002 | 0.425 -> 0.355 | 0.425 -> 0.346 | fails |
| P2 | simiiform recall, stage -> rule, falls <= 0.01 | WTC11 r1 | 0.453 -> 0.354 | 0.453 -> 0.307 | fails |
| P2 | simiiform recall, stage -> rule, falls <= 0.01 | WTC11 r2 | 0.496 -> 0.432 | 0.496 -> 0.321 | fails |
| P2 | simiiform recall, stage -> rule, falls <= 0.01 | WTC11 r3 | 0.494 -> 0.408 | 0.494 -> 0.370 | fails |
| P2 | simiiform recall, stage -> rule, falls <= 0.01 | **VERDICT (needs 4 of 5)** | 0 of 5 | 0 of 5 | **FAILS** |
| P3 | share of pairs related by no source <= 0.75 of the stage | A119b | 0.068 -> 0.044 | 0.068 -> 0.044 | holds |
| P3 | share of pairs related by no source <= 0.75 of the stage | HG002 | 0.091 -> 0.065 | 0.091 -> 0.066 | holds |
| P3 | share of pairs related by no source <= 0.75 of the stage | WTC11 r1 | 0.095 -> 0.000 | 0.095 -> 0.000 | holds |
| P3 | share of pairs related by no source <= 0.75 of the stage | WTC11 r2 | 0.123 -> 0.033 | 0.123 -> 0.025 | holds |
| P3 | share of pairs related by no source <= 0.75 of the stage | WTC11 r3 | 0.062 -> 0.024 | 0.062 -> 0.026 | holds |
| P3 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 4 of 5)** | 5 of 5 | 5 of 5 | **HOLDS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553314, `r2168_protein_veto/*.{sim,ape}.txt`, `*.tier.log`)
Stage -> veto, simiiform level (A119b, HG002, WTC11 r1, r2, r3):

| claim | A119b | HG002 | r1 | r2 | r3 | result |
|---|---|---|---|---|---|---|
| P1 precision (+0.03) | 0.848 -> 0.871 | 0.749 -> 0.760 | 0.734 -> 0.809 | 0.713 -> 0.791 | 0.743 -> 0.768 | FAILS, 2 of 5 |
| P2 recall (-0.01 at most) | 0.763 -> 0.720 | 0.425 -> 0.355 | 0.453 -> 0.354 | 0.496 -> 0.432 | 0.494 -> 0.408 | FAILS, 0 of 5 |
| P3 pairs related by no source (to 0.75) | 0.068 -> 0.044 | 0.091 -> 0.065 | 0.095 -> 0.000 | 0.123 -> 0.033 | 0.062 -> 0.024 | HOLDS, 5 of 5 |

Loci leaving their family: 177 of 4,341 (A119b), 67 of 1,047, 69 of 823, 70 of 714, 35 of 530.
Registered reading: **the veto removes real members and is not used.** It does remove the unrelated pairs (P3 on all
five), but for every unrelated pair it drops about one true pair or more (A119b: 131 pairs fewer, 77 of them true):
two real copies often carry proteins that do not link, because an assembled transcript gives a partial or wrongly
framed protein. My prediction on P2 was wrong. Gorillas: no gain (precision 0.276 -> 0.262, 0.281 -> 0.282; recall
down 0.06 to 0.09). MCL protein families give the same picture.

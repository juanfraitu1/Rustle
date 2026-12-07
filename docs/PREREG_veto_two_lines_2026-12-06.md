# Pre-registration, row 2170: a member leaves only when protein AND DNA identity both say so (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

User, 2026-12-06: keep trying on false pairs. Written before the run. Workspace `r2170_veto_two_lines`;
`bench/denovo_eval/veto_two_lines.py`; tables of rows 2163 (identity groups at 0.97) and 2168 (veto).

## Why this is a different rule and not a variant
Rows 2168 / 2169 lost true pairs dated to the apes (A119b ape-level recall 0.897 -> 0.855): recent copies whose
proteins do not link, which is what a pseudogenised or truncated copy looks like. Row 2163 showed that locus DNA
identity of 0.97 holds recent copies together with precision 0.79 to 0.90. So the two lines err on different pairs.
Rule: a locus flagged by the veto of row 2168 leaves its stage family ONLY IF it is not in one 0.97-identity group
(row 2163) with a locus that stays. Both numbers are the ones already registered (Yoo's rule; 0.97); nothing new.

## Limits known beforehand
All samples seen under rows 2163 and 2168; the rule is built from two results. Weaker evidence, to be stated.

## Claims (five human samples, simiiform level, at least 4 of 5; against the stage)
- T1 recall falls by at most 0.01.
- T2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- T3 precision rises by at least 0.02.
Reported: ape level; gorillas; loci leaving against row 2168.

## Predicted
T1 fails narrowly (loss 0.01 to 0.03: the simiiform-age pairs are not protected by 0.97). T2 holds. T3 fails.

## Reading
T1 and T2 hold: proposed to the user as an opt-in strict table (seen-data caveat), T3 saying how much it buys.
T1 fails: protein evidence cannot remove members from the stage's families at this recall, with or without DNA
identity as a guard; I stop offering removal rules and say so.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): T1 FAILS (0 of 5; before FAILS, 2 of 5); T2 HOLDS (5 of 5; before HOLDS, 5 of 5); T3 HOLDS (4 of 5; before HOLDS, 5 of 5). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| T1 | simiiform recall, stage -> strict, falls <= 0.01 | A119b | 0.763 -> 0.750 | 0.763 -> 0.732 | fails |
| T1 | simiiform recall, stage -> strict, falls <= 0.01 | HG002 | 0.425 -> 0.423 | 0.425 -> 0.414 | fails |
| T1 | simiiform recall, stage -> strict, falls <= 0.01 | WTC11 r1 | 0.453 -> 0.444 | 0.453 -> 0.435 | fails |
| T1 | simiiform recall, stage -> strict, falls <= 0.01 | WTC11 r2 | 0.496 -> 0.475 | 0.496 -> 0.471 | fails |
| T1 | simiiform recall, stage -> strict, falls <= 0.01 | WTC11 r3 | 0.494 -> 0.481 | 0.494 -> 0.481 | fails |
| T1 | simiiform recall, stage -> strict, falls <= 0.01 | **VERDICT (needs 4 of 5)** | 2 of 5 | 0 of 5 | **FAILS** |
| T2 | share of pairs related by no source <= 0.75 of the stage | A119b | 0.068 -> 0.045 | 0.068 -> 0.046 | holds |
| T2 | share of pairs related by no source <= 0.75 of the stage | HG002 | 0.091 -> 0.064 | 0.091 -> 0.065 | holds |
| T2 | share of pairs related by no source <= 0.75 of the stage | WTC11 r1 | 0.095 -> 0.011 | 0.095 -> 0.012 | holds |
| T2 | share of pairs related by no source <= 0.75 of the stage | WTC11 r2 | 0.123 -> 0.053 | 0.123 -> 0.053 | holds |
| T2 | share of pairs related by no source <= 0.75 of the stage | WTC11 r3 | 0.062 -> 0.025 | 0.062 -> 0.026 | holds |
| T2 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 4 of 5)** | 5 of 5 | 5 of 5 | **HOLDS** |
| T3 | simiiform precision, stage -> strict, >= +0.02 | A119b | 0.848 -> 0.870 | 0.848 -> 0.869 | holds |
| T3 | simiiform precision, stage -> strict, >= +0.02 | HG002 | 0.749 -> 0.770 | 0.749 -> 0.766 | fails |
| T3 | simiiform precision, stage -> strict, >= +0.02 | WTC11 r1 | 0.734 -> 0.812 | 0.734 -> 0.809 | holds |
| T3 | simiiform precision, stage -> strict, >= +0.02 | WTC11 r2 | 0.713 -> 0.778 | 0.713 -> 0.772 | holds |
| T3 | simiiform precision, stage -> strict, >= +0.02 | WTC11 r3 | 0.743 -> 0.772 | 0.743 -> 0.779 | holds |
| T3 | simiiform precision, stage -> strict, >= +0.02 | **VERDICT (needs 4 of 5)** | 5 of 5 | 4 of 5 | **HOLDS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553339, `r2170_veto_two_lines/*.{sim,ape}.txt`)
Stage -> two-line rule, simiiform level (A119b, HG002, WTC11 r1, r2, r3):

| claim | A119b | HG002 | r1 | r2 | r3 | result |
|---|---|---|---|---|---|---|
| T1 recall (-0.01 at most) | 0.763 -> 0.750 | 0.425 -> 0.423 | 0.453 -> 0.444 | 0.496 -> 0.475 | 0.494 -> 0.481 | FAILS, 2 of 5 (losses 0.013, 0.002, 0.009, 0.021, 0.013) |
| T2 pairs related by no source (to 0.75) | 0.068 -> 0.045 | 0.091 -> 0.064 | 0.095 -> 0.011 | 0.123 -> 0.053 | 0.062 -> 0.025 | HOLDS, 5 of 5 |
| T3 precision (+0.02) | 0.848 -> 0.870 | 0.749 -> 0.770 | 0.734 -> 0.812 | 0.713 -> 0.778 | 0.743 -> 0.772 | HOLDS, 5 of 5 |

Ape level (reported): recall 0.897 -> 0.896, 0.568 -> 0.568, 0.677 -> 0.677, 0.677 -> 0.677, 0.749 -> 0.743;
precision 0.694 -> 0.724, 0.601 -> 0.621, 0.568 -> 0.642, 0.538 -> 0.614, 0.595 -> 0.629.
Loci leaving: 71 of 4,341 (A119b; 177 flagged), 30, 43, 29, 41. Gorillas: no gain (OR6737 precision 0.276 -> 0.258,
recall 0.520 -> 0.464; KB3781 unchanged).

As predicted, **T1 fails narrowly** and by the registered reading the rule is not proposed and I stop offering removal
rules. What the row shows all the same: the identity guard returns nearly all the true pairs the veto lost (the loss
that remains, 0.002 to 0.021, is pairs of simiiform age), the multi-copy tier at the ape level loses nothing, and the
unrelated pairs fall on all five. Seen samples; the gorillas do not follow. Whether a loss of 0.01 to 0.02 at the
simiiform level is acceptable for an opt-in strict table is the user's call.

## User ruling (2026-12-06, question dialog)
**Kept as an opt-in strict table** beside the stage's family; no default changes; the false-pair half of the goal of
2026-12-05 closes here. To be stated with it: the recall bar failed narrowly (loss 0.002 to 0.021 at the simiiform
level, none at the ape level), the samples were seen, the gorillas show no gain, and it needs the `proteins` stage
(annotation-assisted frames).
How to make it (three steps on the outputs of the stages `families` and `proteins`):
1. `bench/denovo_eval/family_tiers.py X.fam.copies.tsv X.fam.loci.gated.paf,X.famreps.fam.loci.gated.paf 0.97 TIER.copies.tsv`
2. `bench/denovo_eval/protein_tier.py PROT.gtf PROT_FAMILIES.all.tsv X.fam.copies.tsv OUT` (writes `OUT.veto.copies.tsv`)
3. `bench/denovo_eval/veto_two_lines.py X.fam.copies.tsv OUT.veto.copies.tsv TIER.copies.tsv STRICT.copies.tsv`

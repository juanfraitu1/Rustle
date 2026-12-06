# Pre-registration, row 2170: a member leaves only when protein AND DNA identity both say so (2026-12-06)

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

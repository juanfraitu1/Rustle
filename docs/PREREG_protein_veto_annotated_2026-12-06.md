# Pre-registration, row 2169: the protein veto only where the frame is annotated (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

User, 2026-12-06 (question dialog, after row 2168): keep trying on false pairs, with the veto restricted to proteins
whose frame is carried over from the annotation. Written before the run. Workspace `r2169_veto_annotated`;
`protein_tier.py` with `PT_VETO_SOURCE=annotated`.

## Rule
Row 2168's veto, counting only loci whose protein has frame source `annotated` (the frame of an overlapping
annotated gene; not `sibling`, not `open_frame`). Row 2168 lost true pairs, and its stated cause was partial or
wrongly framed proteins; this arm removes the two weaker frame sources. Nothing else changes.

## Limits known beforehand
All five human samples were seen under row 2168, so this is a rule chosen after a result and scored on seen data:
weaker evidence, to be said with any figure. The gorillas were also seen. No unseen sample exists on this line.

## Claims (as row 2168; five human samples, simiiform level, at least 4 of 5)
- Q1 precision rises by at least 0.03.
- Q2 recall falls by at most 0.01.
- Q3 the share of pairs related by no source falls to at most 0.75 of the stage's.

## Predicted
Q2 fails again, by less (0.02 to 0.05): a real copy can sit under a different annotated gene of another protein
family only rarely, but annotated genes of one Compara family do fall under the 50 % identity of Yoo's rule.
Q3 holds on fewer samples. Q1 fails.

## Reading
Q1 to Q3 hold: proposed to the user as an opt-in strict table, with the seen-data caveat. Q2 fails: the loss is not a
matter of bad frames; real paralogues of one stage family differ by more than Yoo's protein rule allows, and the
protein veto is closed in every form.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): Q1 FAILS (2 of 5; before FAILS, 2 of 5); Q2 FAILS (0 of 5; before FAILS, 0 of 5); Q3 HOLDS (4 of 5; before HOLDS, 4 of 5). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| Q1 | simiiform precision, stage -> rule, >= +0.03 | A119b | 0.848 -> 0.861 | 0.848 -> 0.860 | fails |
| Q1 | simiiform precision, stage -> rule, >= +0.03 | HG002 | 0.749 -> 0.768 | 0.749 -> 0.767 | fails |
| Q1 | simiiform precision, stage -> rule, >= +0.03 | WTC11 r1 | 0.734 -> 0.767 | 0.734 -> 0.778 | holds |
| Q1 | simiiform precision, stage -> rule, >= +0.03 | WTC11 r2 | 0.713 -> 0.776 | 0.713 -> 0.744 | holds |
| Q1 | simiiform precision, stage -> rule, >= +0.03 | WTC11 r3 | 0.743 -> 0.749 | 0.743 -> 0.767 | fails |
| Q1 | simiiform precision, stage -> rule, >= +0.03 | **VERDICT (needs 4 of 5)** | 2 of 5 | 2 of 5 | **FAILS** |
| Q2 | simiiform recall, stage -> rule, falls <= 0.01 | A119b | 0.763 -> 0.727 | 0.763 -> 0.713 | fails |
| Q2 | simiiform recall, stage -> rule, falls <= 0.01 | HG002 | 0.425 -> 0.395 | 0.425 -> 0.393 | fails |
| Q2 | simiiform recall, stage -> rule, falls <= 0.01 | WTC11 r1 | 0.453 -> 0.357 | 0.453 -> 0.348 | fails |
| Q2 | simiiform recall, stage -> rule, falls <= 0.01 | WTC11 r2 | 0.496 -> 0.432 | 0.496 -> 0.354 | fails |
| Q2 | simiiform recall, stage -> rule, falls <= 0.01 | WTC11 r3 | 0.494 -> 0.415 | 0.494 -> 0.418 | fails |
| Q2 | simiiform recall, stage -> rule, falls <= 0.01 | **VERDICT (needs 4 of 5)** | 0 of 5 | 0 of 5 | **FAILS** |
| Q3 | share of pairs related by no source <= 0.75 of the stage | A119b | 0.068 -> 0.055 | 0.068 -> 0.055 | fails |
| Q3 | share of pairs related by no source <= 0.75 of the stage | HG002 | 0.091 -> 0.064 | 0.091 -> 0.064 | holds |
| Q3 | share of pairs related by no source <= 0.75 of the stage | WTC11 r1 | 0.095 -> 0.040 | 0.095 -> 0.035 | holds |
| Q3 | share of pairs related by no source <= 0.75 of the stage | WTC11 r2 | 0.123 -> 0.051 | 0.123 -> 0.053 | holds |
| Q3 | share of pairs related by no source <= 0.75 of the stage | WTC11 r3 | 0.062 -> 0.040 | 0.062 -> 0.041 | holds |
| Q3 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 4 of 5)** | 4 of 5 | 4 of 5 | **HOLDS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553338, `r2169_veto_annotated/*.{sim,ape}.txt`)
Stage -> veto on annotated frames, simiiform level (A119b, HG002, WTC11 r1, r2, r3):

| claim | A119b | HG002 | r1 | r2 | r3 | result |
|---|---|---|---|---|---|---|
| Q1 precision (+0.03) | 0.848 -> 0.861 | 0.749 -> 0.768 | 0.734 -> 0.767 | 0.713 -> 0.776 | 0.743 -> 0.749 | FAILS, 2 of 5 |
| Q2 recall (-0.01 at most) | 0.763 -> 0.727 | 0.425 -> 0.395 | 0.453 -> 0.357 | 0.496 -> 0.432 | 0.494 -> 0.415 | FAILS, 0 of 5 |
| Q3 pairs related by no source (to 0.75) | 0.068 -> 0.055 | 0.091 -> 0.064 | 0.095 -> 0.040 | 0.123 -> 0.051 | 0.062 -> 0.040 | HOLDS, 4 of 5 |

Fewer loci leave (38 of 4,341 on A119b against 177) and recall falls almost as much as in row 2168. Registered
reading: **the loss is not a matter of bad frames.** Real paralogues of one stage family, each under its own
annotated gene, differ by more than Yoo's protein rule allows. **The protein veto is closed in every form.**
Gorillas: no gain (0.276 -> 0.268, 0.281 -> 0.279).

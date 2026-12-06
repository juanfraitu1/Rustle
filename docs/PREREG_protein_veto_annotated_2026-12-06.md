# Pre-registration, row 2169: the protein veto only where the frame is annotated (2026-12-06)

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

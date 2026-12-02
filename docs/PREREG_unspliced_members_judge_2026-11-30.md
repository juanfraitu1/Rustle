# PREREG r2013: is the unspliced-member default justified? A sequence judge, an unused sample, gorilla (2026-11-30)

## Current state
Registered before any run. `RUSTLE_UNSPLICED_MEMBERS` became a default the same day on evidence that failed its bars
(rows 2008 / 2009); the user asked whether that is enough and to run the two checks I named.

## Judge (needs no table of pseudogene parents, so it works in any species with an annotation)
For every unspliced locus U the shipped tool (`tools/unspliced_members.py`) joins to a spliced locus S:
- gS = the annotated gene with most exon overlap with S (none = unjudged).
- U's sequence aligned (`minimap2 -x asm20 -c -N 50`) to every SPLICED annotated transcript that does not overlap U; a gene's
  score = most matching bases over its transcripts; B = the best gene.
- RIGHT when gS = B, or gS scores >= 0.98 of B (a tie between near-identical genes); WRONG otherwise. Strict (gS = B) is
  also printed. `retro`: U's alignment to B spans >= 2 of that transcript's junctions (the rule's own signal, re-found on
  the annotation).
Script `bench/o2_truth/retro_judge.py`, workspace `r2013_unspliced_members_judge`.

## Samples
Used for the rule: A119b, WTC11 r1, r2 (CHM13, `chm13.related.gtf`). NOT used: HG002 on its own paternal genome and
annotation (`r1931_hg002_sequences/hg/g`), gorilla OR6737 testis and KB3781 fibroblast (RefSeq).

## Claims
- E1 (the post hoc exclusion of row 2008 was fair): of the attachments whose U sits on a pseudogene with no parent in the
  truth (A119b, WTC11 r1, r2), >= 0.80 are RIGHT.
- E2 (holds on unused data): RIGHT >= 0.80 of judged attachments on HG002, OR6737 and KB3781, each.
- E3 (moving is safe): of the loci MOVED out of a stage family, >= 0.80 RIGHT, pooled over the six samples.
- Default stays only if E1, E2 and E3 all hold; else it goes back to opt-in (user's decision).
- Prediction: E1 holds (about 0.9); E2 holds on HG002 and KB3781, OR6737 between 0.75 and 0.85; E3 holds.

## Result
See register row 2013 and `docs/UNSPLICED_MEMBERS_2026-11-30.md`.

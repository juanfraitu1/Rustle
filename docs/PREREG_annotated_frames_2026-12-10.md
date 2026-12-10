# Rows 2301 / 2302: annotated proteins against open frames of 100 amino acids, a parallel analysis

Registered 2026-12-10, before any run (user 2026-12-10: "a parallel analysis based on the annotation, or the
annotation plus TransDecoder for their proteins"; this is the annotation version, agreed first). A measure with one
set of bars and one decision rule. The pipeline is run as committed (snapshot of HEAD in the workspace); no script
of the protein tier is edited, no default changed. Helper `bench/denovo_eval/annotated_frames.py` (self-test).

## Why
Of the 815 truth pairs still unbridged at level A (row 2300), 567 trace to the frame call and not to divergence: a
protein under 100 amino acids (367), a frame taken from a neighbour (128), a frame inside repeats (72). Level A and
the thirteen samples were run with open frames alone. The pipeline already has an annotated route (`proteins
--gff`: ORFanage carries the annotated coding sequence of an overlapping gene onto each transcript, at any length);
how much it buys at today's link rule (similar positions 50, MCL 2.0, score floor 80) has not been measured.

## Arms, fixed
- iso: `proteins` without `--gff` (today's default without an annotation: longest open frame of every transcript,
  100 amino acids or more). Rerun now with the same code, so the comparison is like for like.
- ann+open (the candidate): `proteins --gff` with `RUSTLE_PROTEINS_OPEN_ALL=1`: the annotated frame where a gene is
  annotated, otherwise the family's sibling frame, otherwise the open frame, for every transcript. Only the source
  of the frame changes.
- ann (description): `proteins --gff` as the driver runs it by default (no open frame outside families).
Annotation: RefSeq on CHM13 (`annot_dl/refseq.gff3.gz`, a Liftoff product). Stage tables, link rule, clustering,
repeat filter and scorer as today.

## Development (row 2301), stated as such: level A of row 2284
Per arm, two tiers together: truth pairs found (of 5,412; within primates and before), unrelated false pairs (row
2290's count), largest family, protein units under 100 amino acids, truth pairs gained and lost against iso and the
gained ones by row 2284's cause. Level A is built from the same RefSeq models, so this is a ceiling for the frame call.

## Samples (row 2302): the six human samples on CHM13 of row 2240 (a1, hg, HSA, wtc1, wtc2, wtc3)
Bars for ann+open against iso, two tiers together:
- P1: recall higher by 0.010 on at least four of the six and lower on none.
- P2: unrelated false pairs <= 1.10 x on every sample.
- P3: largest family <= 1.10 x on every sample.
All hold: annotated frames are a measured gain where an annotation exists; making `RUSTLE_PROTEINS_OPEN_ALL=1` the
default with `--gff` is the user's call. P2 or P3 fails: reported as a recall-for-precision trade, nothing proposed.
Gorilla and mouse are not run here (other annotations; a later row if the human result is worth it).

## Decision rule for the TransDecoder version
Worth its own row (install + run on assembled transcripts) if ann+open finds at least 100 truth pairs more than iso
at level A with unrelated false pairs within 1.10 x. Otherwise the frame call is not where the gap closes, and
TransDecoder is not installed.

## My predictions
Level A: ann+open finds 100-250 more truth pairs than iso (most from the short-protein and neighbour causes), loses
under 20, largest family within 1.10 x, unrelated within 1.02 x; the rule says YES. Samples: P1 HOLDS on four or
five, P2 HOLDS, P3 HOLDS. The iso arm reproduces row 2240's union tables on the samples.

## Cost
Estimate 1.5 node-hours (21 runs of the protein stage, three at a time); stop and report at 4.

## Limits known before the run
The truth (Ensembl paralogues on CAT / Liftoff genes) and the annotation share gene models, so annotated frames
are favoured on purpose: this is what perfect frames would buy, not a method for a genome without an annotation.
ORFanage carries a frame only onto transcripts that overlap the annotated gene.

## Outcome

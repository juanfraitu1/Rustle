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
Run 2026-12-10 (workspaces `r2301_annotated_frames`, `r2302_annotated_frames_samples`; about 2 node-hours).

### Current state
**Registered candidate (ann+open): P1 FAILS, P2 HOLDS, P3 HOLDS.** The failure is not the frames. With `--gff` the
driver falls back to blastp and the link rule from before 2026-12-09 (50 % identical positions, connected
components), so the registered arms changed the frames AND the link rule; the pre-registration did not state this.
POST HOC arms with today's link rule (`PF_ALIGN=sw`) hold all three bars:

| candidate | P1 recall | P2 unrelated | P3 largest family |
|---|---|---|---|
| ann+open, registered (old link rule) | +0.010 on 1 of 6, lower on 2: FAILS | HOLDS | HOLDS |
| ann, registered (description) | on 0 of 6, lower on 5: FAILS | HOLDS | HOLDS |
| ann+open, today's link rule (post hoc `annsw`) | on 5 of 6, lower on 0: HOLDS | HOLDS | HOLDS |
| NCBI's own annotation, today's link rule (post hoc `ncbi`) | on 6 of 6, lower on 0: HOLDS | HOLDS | HOLDS |

Level A (5,412 truth pairs):
| arm | pairs found | unrelated pairs | largest family | units under 100 aa | gained / lost v open frames |
|---|---|---|---|---|---|
| open frames (today) | 4,587 | 75,657 | 506 | 0 | |
| ann | 4,491 | 33,949 | 453 | 572 | 132 / 228 |
| ann+open | 4,508 | 35,407 | 473 | 572 | 132 / 211 |
| ann+open, today's rule (post hoc) | 4,712 | 76,603 | 514 | 572 | 134 / 9 |
| NCBI annotation, today's rule (post hoc) | 4,718 | 76,339 | 516 | 608 | 135 / 4 |

Post hoc gain by row 2284's cause: no open frame of 100 amino acids 121, a neighbour's protein 10-11, frame in
repeats 2, cover 1. That is a third of the 367 short-protein misses.

Six human samples, recall open frames > candidate (unrelated pairs):
| sample | ann+open registered | ann+open today's rule | NCBI today's rule |
|---|---|---|---|
| HSA | 0.868 > 0.824 (20,347 > 4,665) | 0.877 (22,032) | 0.885 (21,703) |
| a1 | 0.856 > 0.813 (22,770 > 3,532) | 0.868 (18,205) | 0.876 (18,144) |
| hg | 0.809 > 0.829 (7,144 > 1,507) | 0.841 (7,716) | 0.841 (7,693) |
| wtc1 | 0.826 > 0.828 (10,248 > 618) | 0.857 (8,656) | 0.857 (8,655) |
| wtc2 | 0.816 > 0.824 (9,025 > 840) | 0.855 (7,906) | 0.855 (7,907) |
| wtc3 | 0.817 > 0.825 (8,290 > 614) | 0.855 (8,241) | 0.855 (8,240) |
Largest family post hoc: within 795 > 795, 619 > 576, 483 > 492, 437 > 436, 386 > 387 / 382, 429 > 432 / 428.

### Why the registered arm loses pairs (user question 2026-12-10)
All 211 pairs lost at level A break at the link, none at the frame (`r2301_annotated_frames/lost.py`, no self-test):
under 50 % identical positions 112 (TAS2R 24, SIGLEC 13, PAGE 10), no alignment reported by blastp 98 (GAGE 44,
PAGE 36, KRTAP5, PRR4 with PRB: proteins near 117 amino acids under its e-value cut), cover under 35 % 1. The same
proteins link under today's rule (similar positions, exact alignment). The low unrelated counts of the registered
arms (a tenth to a half of today's) are that older, stricter rule, at the price of recall.

### Other findings
- First run invalid and set aside (`run1_head_invalid`): `git archive HEAD` gave a `protein_families.py` without the
  repeat filter (another session's uncommitted lines). Rerun from the working copy; at level A the open-frame arm
  then reproduces the stored table exactly.
- On the samples the open-frame arm does NOT reproduce row 2240's stored tables byte for byte (a1: 2,180 v 2,177
  truth pairs found); cause not traced (the stored tables are a day older).
- `annot_dl/refseq.gff3.gz` is an older RefSeq than level A's models; NCBI's own file adds a little on HSA and a1
  (+0.008) and nothing elsewhere.

### In plain words
Annotated reading frames help: they give the short proteins a frame, and the gene family then finds 0.01 to 0.04
more of the related pairs on every sample without growing. But only when the proteins are linked by today's rule;
the driver's `--gff` path still uses the older rule, which loses more than the frames gain.

### TransDecoder decision rule
Registered arm: 79 pairs BELOW open frames at level A, so by the rule as registered: no TransDecoder row. Post hoc
arms: +125 / +131 with unrelated at 1.01 x, which would meet it. Mine: the gain is annotated proteins under 100 amino
acids; TransDecoder predicts frames from the transcripts, as the open-frame arm already does, so it is unlikely to
give that gain. The user's call.

### Predictions
Level A +100-250 pairs, loses < 20: WRONG for the registered arm (132 / 211), right post hoc (134 / 9). P1-P3 hold:
WRONG for the registered arm (P1 fails), right post hoc. Open-frame arm reproduces row 2240: WRONG on the samples.

### Recommendation
1. Not a default as registered. 2. The post hoc result is a candidate, not a finding: one registered confirmation
on samples it has not seen (gorilla and mouse with their own annotations, same bars) before anything is said of it.
3. If that holds, the change would be in the driver: with `--gff`, link by today's rule. That is the user's call.
No default changed.

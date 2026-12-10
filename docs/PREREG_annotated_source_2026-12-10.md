# PREREG row 2279: a silent copy's introns from another copy's curated RefSeq model (annotated source) against the graph and the isoform routes of rows 2277 / 2278 (2026-12-10)

## Current state
Registered after the code and its self-test (`bench/pan_graph/annotated_source.py --selftest`, synthetic family) and
before any real family was placed or scored. Nothing below "Outcome" is filled in yet.
What I had seen before this file: the outcome of row 2277 (its doc), the counts of row 2278's panel (115 + 77 silent
copies from the genome) and one sentence of row 2278's uncommitted register outcome ("every route is much weaker on
really unexpressed copies than on hidden transcripts"). No annotated-source number exists anywhere.

## Why
Rows 2277 / 2278: protein re-splicing from one source copy is more precise than carrying junctions through the family
graph and finds fewer introns (0.789 / 0.440 against 0.617 / 0.601 on 342 HG002 copies). Its source was the source
copy's ASSEMBLED isoforms and their longest open reading frames. User goal 2026-12-10: is the lost recall a limit of
that source (incomplete isoforms, open frames) or of the route (what a protein or a transcript of another copy can
place)? Test: the same routes fed from the source copy's curated RefSeq model. A failed bar is reported as failed; no
rule is changed after looking. Row 2277's files are read, not edited.

## Targets (fixed)
- HG002, row 2277's family folders (`r2277_protein_resplice/hg`, 154 families, read-only): the 342 copies with their
  own transcripts hidden and the 13 silent copies, selected exactly as `silent_copies.py score` does (a copy with a
  curated truth and another spliced copy beside it).
- HG002, row 2278's folders (`r2278_silent_genome/hg`, complete: 46 of 46 families built, job 4592751 ended without
  a failure): the silent copies found in the genome (locus names `G*`, 115 in the panel). Only that class is read
  from those folders; read as a test only with 50 targets or more, as row 2278 fixed.
- WTC11 (`r2277_protein_resplice/wtc1`, `r2278_silent_genome/wtc1`): description.

## The rule (fixed; `bench/pan_graph/annotated_source.py`)
ONE source copy per target, among the OTHER copies of the family folder that carry a curated model with an intron
(NM_ / NR_ of the annotation overlapping the locus on its strand, exons cut to the locus window), expressed or not:
- (a) the one sharing most graph bases with the target (`Graph.share`, ties by name, as `Graph.nearest`);
- (b) no graph: the one with the highest locus-to-locus DNA identity (`silent_copies.identities`, as row 2277).
A target with no such copy gets no intron and stays in the count. Two routes from the source onto the target's bare
sequence, the target's own model never read:
- annotated DNA: every curated transcript of the source with two exons or more, its spliced sequence,
  `minimap2 -c -x splice --secondary=no` (the call and the parser of `resplice.py`);
- annotated protein: for every NM_ model of the source, the translation of its coding segments (frame from the
  annotation's phase, up to the first stop, no length minimum), `miniprot` with default settings (parser of
  `resplice.py`).
Beside them, unchanged and with their own source (row 2277: the graph's nearest spliced copy): junctions carried
through the graph by position (`graph`), the source's assembled isoforms by spliced DNA alignment (`iso_dna`) and by
their longest open reading frame through miniprot (`iso_protein`); read from row 2277's tables, recomputed by none.
Description only: Liftoff (1.6.x of the `bench` environment, default settings), reference = the source copy's locus
with its curated models, target = the target's sequence, from sources (a) and (b).

## Two truths
- Curated: the target's curated introns (`truth.introns.tsv` of row 2277). NOT blind for an annotated source:
  (i) the models of a family's paralogs are curated alike, so the source's model and the target's truth share their
  origin; (ii) the annotation on CHM13 is RefSeq placed by Liftoff, and 777 of its 83,269 curated transcripts are
  extra copies that Liftoff placed from another copy's model, which is the annotated DNA route itself. Targets whose
  window holds such an extra copy are stated apart.
- Assembled (hidden-transcript copies only): the introns of the target's own assembled transcripts. Blind to the
  annotation; not complete (what the sample expresses) and not free of assembly errors; it favours the graph and the
  isoform routes, whose source is the same assembly.

## Bars (registered before the run)
On the 342 hidden-transcript copies of HG002, curated truth, source (a), against the graph as in row 2277 on the same
targets (0.617 / 0.601; my script must reproduce it):
- A1, annotated DNA: precision >= the graph's + 0.05 and recall >= the graph's - 0.02.
- A2, annotated protein: the same bar.
- B1, B2: the same two with source (b), stated separately.
The same four comparisons are printed on the assembled truth and read beside the verdict: a bar that holds on the
curated truth and fails on the assembled one is reported as "holds against the curated truth only, which an annotated
source shares". The 13 silent copies and the genome copies of row 2278 are scored and stated beside (the genome
copies as a test of the same bar if 50 or more have a source pool, else description). Liftoff: no bar.

## Description (no bar)
- Recall of every route (graph, isoform DNA, isoform protein, annotated DNA, annotated protein) on curated truth
  introns inside the coding span of one of the target's NM_ models against untranslated ones (the target's model is
  used for this class only, by no method).
- Of the curated truth introns the isoform-protein route misses, the share the annotated protein places; the same
  for those the graph carries and the isoform-protein route misses; isoform DNA against annotated DNA.
- Splits: targets with / without an annotated source; annotated source (a) = row 2277's source copy or another copy
  (same copy = the source material alone differs); source-target identity (row 2277's bins); protein-coding against
  non-coding target model; targets with an extra-copy model.
- WTC11, the same tables.

## Predictions (mine, to be checked)
- A1 HOLDS on the curated truth: precision 0.78-0.88 (+0.15 to +0.25 over the graph), recall 0.62-0.72. On the
  assembled truth it FAILS on recall (the graph carries the source's assembled junctions, many of them unannotated).
- A2 FAILS on recall: precision 0.85-0.92, recall 0.48-0.56 (needed 0.581). It places 0.75-0.85 of the coding
  truth introns and under 0.05 of the untranslated ones; of the introns the isoform-protein route misses it places
  0.20-0.35.
- So the limit is both: the source for the coding part (curated proteins place clearly more coding introns than
  open frames of assembled isoforms), the route for the rest (no protein reaches untranslated and non-coding introns;
  a curated transcript does).
- B1 / B2: the same verdicts as A1 / A2; source (a) = source (b) for at least 0.7 of the targets.
- Liftoff: within 0.03 of annotated DNA in precision and recall.
- Genome copies of row 2278: annotated DNA above the graph in both precision and recall.

## Not done by this row
No default changed, no driver switch or stage, nothing wired into `all`. One new bench script.

## Outcome

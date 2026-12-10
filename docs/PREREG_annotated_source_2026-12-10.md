# PREREG row 2279: a silent copy's introns from another copy's curated RefSeq model (annotated source) against the graph and the isoform routes of rows 2277 / 2278 (2026-12-10)

## Current state
RUN 2026-12-10 (job 4592772). A1 and B1 (annotated DNA) HOLD against the curated truth only, which an annotated source
shares; on the target's own assembled introns they FAIL, and on WTC11 they fail on precision. A2 and B2 (annotated
protein) FAIL on recall and find FEWER introns than the isoforms' open frames. The recall gap of rows 2277 / 2278 is a
limit of the route, not of the source. The annotated DNA route is Liftoff from a paralog and no better than it.
Nothing built, no mode proposed. Recommendation at the end. The text below "Outcome" was written after the run; the
rest is as registered (the original "Current state" paragraph is kept under SUPERSEDED at the end).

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
Run 2026-12-10 (job 4592772, under 5 min on one node; workspace `r2279_annotated_source`: `score.hg.txt`,
`score.wtc1.txt`, `score.g_hg.txt`, `score.g_wtc1.txt`, `log/place.*`, `posthoc.protein_source.txt`; script snapshot
in `snap/` at commit 841227b3). Checks: my script reproduces row 2277's graph, isoform-DNA and
isoform-protein numbers exactly (0.617 / 0.601, 0.531 / 0.623, 0.789 / 0.440); the curated introns it reads from the
annotation equal `truth.introns.tsv` in 358 of 358 loci; no Liftoff run failed.

### HG002, 342 copies with hidden transcripts (precision / recall)
| route | curated truth (2,869 introns) | assembled truth (3,574 introns) |
|---|---|---|
| carried through the graph (row 2277) | 0.617 / 0.601 | 0.732 / 0.572 |
| isoform DNA (row 2277) | 0.531 / 0.623 | 0.623 / 0.586 |
| isoform protein (row 2277) | 0.789 / 0.440 | 0.829 / 0.371 |
| annotated DNA, source (a) | 0.730 / 0.640 | 0.693 / 0.489 |
| annotated protein, source (a) | 0.855 / 0.372 | 0.814 / 0.284 |
| annotated DNA, source (b) | 0.725 / 0.616 | 0.688 / 0.469 |
| annotated protein, source (b) | 0.851 / 0.350 | 0.813 / 0.268 |
| Liftoff, source (a) | 0.767 / 0.645 | 0.727 / 0.491 |

312 of the 342 targets have an annotated source (the 30 without one place nothing and stay in the count); it is the
same copy as row 2277's source for 293; source (a) = source (b) for 262.

- A1 (annotated DNA, source a): precision +0.113, recall +0.039 against the graph: HOLDS on the curated truth. On
  the assembled truth -0.039 / -0.084: FAILS. Verdict as registered: holds against the curated truth only, which an
  annotated source shares.
- A2 (annotated protein, source a): +0.238 / -0.229: FAILS on recall (assembled truth: +0.082 / -0.288).
- B1: +0.108 / +0.015, holds on the curated truth only (assembled -0.044 / -0.103). B2: +0.234 / -0.251, FAILS.
- How much of A1 is the shared origin of truth and source: for the 35 targets whose curated model is an extra copy
  that Liftoff placed from another copy, annotated DNA scores 0.920 / 0.942 (graph 0.614 / 0.802); for the other 307
  it is 0.704 / 0.606 against 0.618 / 0.578 (+0.086 / +0.028, the bar still holds there).
- 13 silent copies (83 introns): annotated DNA 0.922 / 0.711 against the graph's 0.786 / 0.663; annotated protein
  0.944 / 0.205.

### Copies the sample does not express (row 2278's genome copies; curated truth only)
| route | HG002, 115 copies, 417 introns | WTC11, 77 copies, 423 introns |
|---|---|---|
| carried through the graph | 0.322 / 0.261 | 0.399 / 0.329 |
| isoform DNA | 0.311 / 0.326 | 0.368 / 0.369 |
| isoform protein | 0.468 / 0.175 | 0.491 / 0.194 |
| annotated DNA, source (a) | 0.560 / 0.333 | 0.569 / 0.428 |
| annotated DNA, source (b) | 0.590 / 0.434 | 0.565 / 0.513 |
| annotated protein, source (a) | 0.577 / 0.036 | 0.667 / 0.038 |
| Liftoff, source (a) / (b) | 0.618 / 0.338, 0.621 / 0.448 | 0.580 / 0.428, 0.593 / 0.527 |

- Read as a test (115 targets): annotated DNA holds the bar (+0.238 / +0.072; source b +0.267 / +0.173), annotated
  protein fails it (+0.254 / -0.225). All 115 have an annotated source; for 53 it is a copy without a spliced
  transcript, which no isoform route can use. There is no assembled truth here, so the caveat on the curated truth
  applies in full. 50 of the 115 have no DNA alignment to source (a) and get nothing.

### WTC11 (description), 202 copies with hidden transcripts
Annotated DNA (a) 0.712 / 0.662 against the graph's 0.743 / 0.599: precision -0.031, recall +0.063, the bar FAILS
on precision. Annotated protein 0.844 / 0.386 (+0.102 / -0.213). Assembled truth: annotated DNA 0.662 / 0.640
against 0.791 / 0.662. So A1's hold on HG002 does not repeat on the second sample.

### Coding against untranslated curated introns (HG002 hidden; recall)
| route | inside a coding span (1,746) | untranslated (1,123) |
|---|---|---|
| graph | 0.622 | 0.568 |
| isoform DNA | 0.649 | 0.581 |
| isoform protein | 0.557 | 0.258 |
| annotated DNA (a) | 0.663 | 0.606 |
| annotated protein (a) | 0.521 | 0.140 |
| Liftoff (a) | 0.666 | 0.612 |

- Of the 1,606 curated introns the isoform-protein route misses, the annotated protein places 100 (0.062). Of the
  511 the graph carries and the isoform-protein route misses: 15 (0.029). Of the 1,082 the isoform-DNA route
  misses, annotated DNA places 225 (0.208); of the 1,145 the graph misses, 294 (0.257).
- Same source copy, only the material differs (293 targets): DNA route 0.547 / 0.651 from assembled isoforms,
  0.737 / 0.684 from curated transcripts; protein route 0.802 / 0.465 from open frames, 0.856 / 0.398 from curated
  proteins.
- By identity (annotated DNA a): 0.98 and over 0.872 / 0.817 (graph 0.670 / 0.710); 0.95-0.98 0.720 / 0.634;
  0.90-0.95 0.711 / 0.653; under 0.90 0.550 / 0.523. By target model: protein-coding 0.763 / 0.633 (graph 0.722 /
  0.585), non-coding 0.661 / 0.659 (graph 0.464 / 0.640). Annotated protein: protein-coding 0.894 / 0.455,
  non-coding 0.659 / 0.166.
- Liftoff against annotated DNA (same source): +0.037 precision, +0.005 recall on hidden copies; the two are the
  same operation and Liftoff is slightly the better one.

### Post hoc (after the tables were read; `posthoc.protein_source.txt`)
Why the curated protein finds fewer introns than open frames of assembled isoforms: 180 of the 312 annotated
sources have an NM_ model at all, while 282 of the 342 row-2277 sources have an isoform with an open frame of 100
residues (78 same-copy sources have such a frame and no NM_ model: transcribed pseudogenes and NR_ genes). None of
the 809 curated proteins was cut short by a stop (0 under 0.9 of the coding length), so the translation rule is not
the cause.

### Predictions against the outcome
- A1 holds on the curated truth and fails on the assembled one: right. Precision 0.730 (predicted 0.78-0.88: too
  high), recall 0.640 (in range).
- A2 fails on recall: right; recall 0.372 (predicted 0.48-0.56: too high). "It places 0.75-0.85 of the coding
  introns": WRONG, 0.521, below the isoform-protein route (0.557). "Under 0.05 of the untranslated": 0.140. "Of the
  introns the isoform-protein route misses it places 0.20-0.35": WRONG, 0.062.
- "The limit is both, the source for the coding part": WRONG. Curated proteins place no more coding introns.
- Source (a) = source (b) for at least 0.7: right (262 of 312). Liftoff within 0.03 of annotated DNA: precision is
  0.037 higher. Genome copies, annotated DNA above the graph on both: right.

### In plain words
- Is the limit of re-splicing the source or the route? The route. Fed with curated proteins in place of open frames
  of assembled isoforms, the protein route finds fewer introns, not more (0.372 against 0.440), also among coding
  introns (0.521 against 0.557). A protein of another copy places about half of a copy's coding introns and almost
  none of the untranslated ones, which are four in ten of the truth. For the DNA route the source changes
  precision (0.55 to 0.74 from the same copy) and hardly recall (0.65 to 0.68): about a third of a copy's curated
  introns is placed from one other copy by no route and no source tried here, graph included.
- What would an annotation-guided mode be worth against the annotation-free one? On expressed copies: +0.11
  precision and +0.04 recall when judged by the annotation it comes from, and worse than the graph when judged by
  what the sample's own reads assemble (-0.04 / -0.08); on the second sample it is not more precise even by the
  curated truth. On copies the sample does not express it is clearly better by the curated truth (0.56 / 0.33,
  with the most identical source 0.59 / 0.43, against 0.32 / 0.26), because an annotated copy exists where no
  expressed one does. In every table it is what Liftoff already gives (0.77 / 0.65; 0.62 / 0.45): the mode would be
  Liftoff from a paralog under another name.

### Recommendation (for the user to decide)
- Protein re-splicing stays closed (rows 2277 / 2278); a curated protein as its source is closed with it.
- No annotation-guided mode: nothing is built or wired. Where a curated annotation of the family exists and
  introns are wanted on copies the sample does not express, Liftoff from the family's most identical annotated copy
  is the reference to compare against (0.62 / 0.45 on HG002's genome copies), not a Rustle result.
- Open and untested: on unexpressed copies the most identical source (b) beat the graph's nearest (a) in recall
  (0.434 against 0.333 on HG002, 0.513 against 0.428 on WTC11); on expressed copies (a) was slightly ahead. Seen
  after the run; it would need its own registered test.

### SUPERSEDED "Current state" (as registered, kept)
Registered after the code and its self-test (`bench/pan_graph/annotated_source.py --selftest`, synthetic family) and
before any real family was placed or scored. Nothing below "Outcome" is filled in yet.
What I had seen before this file: the outcome of row 2277 (its doc), the counts of row 2278's panel (115 + 77 silent
copies from the genome) and one sentence of row 2278's uncommitted register outcome ("every route is much weaker on
really unexpressed copies than on hidden transcripts"). No annotated-source number exists anywhere.


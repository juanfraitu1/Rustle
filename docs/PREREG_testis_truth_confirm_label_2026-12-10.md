# PREREG rows 2282 / 2283: silent copies judged by a tissue that expresses them; agreement between routes as a label on carried junctions (2026-12-10)

## Current state
RUN 2026-12-10 (job 4592824). T1 FAILS: junctions carried through the graph to copies HG002 does not express are in
testis A119b's transcripts 0.345 of the time (bar 0.60; a perfect copy of HG002's own introns would reach 0.72).
L1 FAILS (+0.020 precision, bar +0.10), L2 HOLDS: the label is true to its direction and useless in size, because the
isoform DNA route confirms 96% of the carried junctions. Nothing built; the label is closed. Recommendation and three
sentences for the advisor page at the end. Text below "Outcome" was written after the run; the rest is as
registered (the original "Current state" is kept under SUPERSEDED at the end).

## Why
Row 2278: on copies a cell line does not express, a junction carried through the family graph is in the curated
model 0.395 of the time; most of these loci carry one non-coding curated transcript, so the number is a lower bound.
Row 2277 left one use of re-splicing open: as a confirming label on carried junctions. User goal 2026-12-10: judge
silent copies by a sample that expresses them, and test the label. A failed bar is reported as failed; no rule is
changed after looking.

## Row 2282: testis truth for silent copies
Targets (fixed; `testis_truth.py places`). The alignments row 2278 made (`r2278_silent_genome/{hg,wtc1}/loci.genome.paf`:
every locus of the 154 / 91 families of row 2277's panels against CHM13) and the conditions of
`silent_copies.py genome` in its order, with one replaced: a place is a target when one alignment covers half of the
locus aligned, it overlaps no locus of the cell line's whole copy table on its strand, it is at most 100 kb, no
spliced transcript of the cell line lies in its window, a spliced transcript of testis A119b
(`r2104_family_transfer/a1/x.final.gtf`) lies inside its window (in place of "it carries a curated intron"; a curated
model is not required), and it has no gene or place of `seen.txt`. Truth = the introns of A119b's transcripts inside
the window. The truth is blind to the annotation and to the cell line; it is one tissue of another individual.
- HG002: 83 targets in 36 families, 297 testis introns; 36 targets also carry a curated intron. (Reasons: 759
  alignments are loci of the copy table, 24 have a spliced HG002 transcript, 515 have no spliced A119b transcript,
  16 are in `seen.txt`.) 68 of the 83 lie in the 24 families that are also in row 2278's panel; stated apart.
  83 >= 50: read as a test.
- WTC11: 93 targets in 35 families, 378 testis introns; 37 with a curated intron. Stated separately.
Sources = the cell line's expressed copies; graph, source and routes exactly as row 2277 (`silent_copies.py build`
unchanged on the new panel; source = the graph's nearest spliced copy). Targets without a spliced copy beside them
are left out, as row 2277.

Ceiling, stated first (`testis_truth.py ceiling`; expressed loci of row 2277's panels): the share of the cell line's
own introns that A119b also has in the same window.

| | expressed loci | cell-line introns | also in A119b | share | of A119b's introns, the cell line has |
|---|---|---|---|---|---|
| HG002, all expressed loci | 412 | 3,926 | 2,594 | 0.661 | 0.793 |
| HG002, loci where A119b has a spliced transcript | 326 | 3,599 | 2,594 | 0.721 | 0.793 |
| WTC11, all expressed loci | 235 | 1,849 | 1,478 | 0.799 | 0.721 |
| WTC11, loci where A119b has a spliced transcript | 192 | 1,723 | 1,478 | 0.858 | 0.721 |

So a perfect copy of a cell line's own introns would score 0.72 (HG002) and 0.86 (WTC11) in precision against this
truth, and 0.79 / 0.72 in recall.

Bar T1 (registered before the run): on HG002's 83 targets, junctions carried through the graph reach precision
>= 0.60 against the testis truth. Stated, no bar: recall; the isoform DNA and protein routes; the curated truth on
the targets that have one; the union of the two truths; targets in / outside the families of row 2278's panel;
targets with / without a curated model; WTC11.

## Row 2283: `confirmed` / `alone` on carried junctions
Label (fixed; `testis_truth.py arms`): a junction carried through the graph from the source (the graph's nearest
spliced copy) to a target is `confirmed` when the isoform DNA route or the isoform protein route FROM THE SAME SOURCE
(row 2277's `resplice.tsv.gz`) places the same intron (both ends equal), else `alone`.
Bars, on the 342 hidden-transcript copies of HG002 (row 2277's folders, read-only), assembled truth (the introns of
the target's own transcripts, which no arm reads):
- L1: precision of `confirmed` >= the graph's + 0.10, and `confirmed` holds >= 0.60 of the graph's correct junctions.
- L2: precision of `alone` <= the graph's - 0.15.
Stated: the same on the curated truth and on the union; on the targets of row 2282 (testis truth); on WTC11;
confirmed by DNA against by protein against by both.
Description: union and intersection of the graph and the isoform DNA route (precision / recall); the `confirmed`
junctions outside the assembled truth are written in the order of a hash of family, target and position, and the
first twenty are read by hand (place, canonical ends, in the curated model, distance to the nearest assembled
intron, and whether A119b and the other cell line have that intron there).
Consequence, fixed now: only if L1 and L2 both hold on HG002 AND on WTC11's hidden-transcript copies,
`graph_compare.py g2s --confirm` is built (opt-in, unset byte-identical, self-test). Otherwise nothing is built and
the label is closed in the register.

## Predictions (mine, to be checked)
- T1 FAILS: 0.42-0.55 against the testis truth (above 0.395 against curated, below the bar). Recall 0.30-0.45.
  Against the union of truths 0.50-0.62. Targets with a curated model score higher than those without. The isoform
  protein route is the most precise (0.60-0.75) on a small count.
- L1 FAILS narrowly on precision: `confirmed` holds 0.85 or more of the correct junctions, and its precision is
  +0.05 to +0.09 over the graph's 0.732. L2 HOLDS: `alone` 0.35-0.55. So the label sorts in the right direction and
  misses the registered size; nothing is built.
- Confirmation is nearly all by the DNA route; the protein route adds under 0.05 of the confirmed junctions.
- Of the twenty wrong `confirmed` junctions, most are real introns the target's assembly lacks (in the curated
  model, or in A119b / the other cell line), not artefacts.

## Not done by these rows
No default, driver switch or stage. One new bench script; `silent_copies.py`, `graph_compare.py`, `resplice.py` are
imported unchanged.

## Outcome
Run 2026-12-10 (job 4592824, 72 s on one node; workspaces `r2282_testis_truth` (`places.*.txt`, `ceiling.*.txt`,
`score.hg.txt`, `score.wtc1.txt`) and `r2283_confirm_label` (`label.*.txt`, `wrong.*.tsv`, `twenty.hg.txt`); script
snapshot at commit 72f06d86). No build failed. `label` reproduces row 2277's numbers on the 342 copies (graph
0.617 / 0.601 curated, 0.732 / 0.572 assembled).

### Row 2282: copies the cell line does not express, judged by testis A119b (precision / recall)
Ceiling first (table above): a perfect copy of the cell line's own introns would score 0.721 / 0.793 on HG002 and
0.858 / 0.721 on WTC11.

| HG002 | targets | truth introns | carried through the graph | isoform DNA | isoform protein |
|---|---|---|---|---|---|
| testis truth, all targets | 83 | 297 | 0.345 / 0.269 (80 of 232) | 0.278 / 0.293 | 0.321 / 0.121 |
| ... in the families of row 2278's panel | 68 | 273 | 0.346 / 0.293 | 0.282 / 0.319 | 0.321 / 0.132 |
| ... outside them | 15 | 24 | 0 of 1 | 0 of 4 | none placed |
| ... targets with a curated intron | 36 | 202 | 0.428 / 0.337 | 0.360 / 0.356 | 0.375 / 0.149 |
| ... targets without a curated model | 47 | 95 | 0.164 / 0.126 (12 of 73) | 0.133 / 0.158 | 0.188 / 0.063 |
| curated truth (targets that have one) | 36 | 174 | 0.396 / 0.362 | 0.360 / 0.414 | 0.487 / 0.224 |
| testis or curated (the same 36) | 36 | 272 | 0.497 / 0.290 | 0.440 / 0.324 | 0.525 / 0.154 |

| WTC11 (description) | targets | truth introns | carried through the graph | isoform DNA | isoform protein |
|---|---|---|---|---|---|
| testis truth, all targets | 93 | 378 | 0.336 / 0.307 | 0.289 / 0.320 | 0.324 / 0.124 |
| ... targets with / without a curated model | 37 / 56 | 243 / 135 | 0.413 / 0.379, 0.197 / 0.178 | | |
| curated truth | 37 | 256 | 0.417 / 0.363 | 0.371 / 0.387 | 0.391 / 0.141 |
| testis or curated | 37 | 371 | 0.507 / 0.305 | 0.449 / 0.323 | 0.489 / 0.121 |

- T1 FAILS: 0.345 against the testis truth on HG002's 83 targets (bar 0.60), 0.346 on the 68 targets in row 2278's
  families, so both readings of "the families of row 2278" give the same verdict. WTC11: 0.336.
- The blind truth does not lift row 2278's number. On the 36 targets that have both truths the graph scores 0.428
  against the testis and 0.396 against the curated model; against either one 0.497. Half of the junctions carried to
  a copy the cell line does not express are in neither the curated model nor the tissue that expresses the copy.
- Against the ceiling: 0.345 of 0.721 on HG002, 0.336 of 0.858 on WTC11. The gap is not the tissue difference.
- Places without a curated model are where it is worst: 0.164 (HG002), 0.197 (WTC11). These are places testis
  transcribes and nobody curated; what the family's expressed copies splice says little about them.
- No route is better: isoform DNA is below the graph in precision with slightly more recall, isoform protein is not
  more precise here (0.321) and finds less than half as much.
- Predicted: T1 fails (right), 0.42-0.55 (WRONG, 0.345); recall 0.30-0.45 (0.269, below); union 0.50-0.62 (0.497,
  just below); curated targets score higher (right); "the protein route is the most precise, 0.60-0.75": WRONG.

### Row 2283: `confirmed` / `alone` (342 hidden-transcript copies of HG002; precision, share of the graph's correct junctions)
| | assembled truth | curated truth | WTC11, 202 copies, assembled truth |
|---|---|---|---|
| carried through the graph | 0.732 (2,045 of 2,794) | 0.617 | 0.791 (1,146 of 1,449) |
| `confirmed` (DNA or protein route agrees) | 0.752, holds 0.985 (2,015 of 2,679) | 0.639, holds 0.994 | 0.809, holds 0.995 |
| `alone` | 0.261 (30 of 115) | 0.096 | 0.150 (6 of 40) |
| confirmed by the DNA route | 0.754, holds 0.983 | 0.641 | 0.810, holds 0.991 |
| confirmed by the protein route | 0.877, holds 0.622 (1,273 of 1,452) | 0.835, holds 0.704 | 0.906, holds 0.665 |
| graph and isoform DNA (intersection) | 0.754 / recall 0.563 | 0.641 / 0.596 | 0.810 / 0.656 |
| graph or isoform DNA (union) | 0.610 / recall 0.596 | 0.516 / 0.628 | 0.691 / 0.690 |

- L1 FAILS: `confirmed` is +0.020 over the graph (bar +0.10) while holding 0.985 of its correct junctions. On WTC11
  +0.018. On the curated truth +0.022. On the targets of row 2282 (testis truth) +0.024 (HG002), +0.019 (WTC11).
- L2 HOLDS: `alone` is 0.261 (-0.471; bar -0.15), on WTC11 0.150, on row 2282's targets 0 of 15.
- Why the label has no size: the isoform DNA route places 2,668 of the 2,794 carried junctions (0.955). The two
  routes read the same isoforms of the same source copy, so their agreement says the alignment is unambiguous, not
  that the target uses the junction. `alone` is a real warning (three in four are wrong) on 4% of the junctions.
- Union and intersection: adding the isoform DNA route to the graph adds 699 introns of which 85 are right
  (precision of the union 0.610, recall +0.024); the intersection is the `confirmed by DNA` line.
- Consequence (criterion 7): L1 fails on HG002 and on WTC11. `graph_compare.py g2s --confirm` is NOT built; the
  label is closed in the register.
- Predicted: L1 fails on precision (right; +0.05 to +0.09 predicted, +0.020 found, so "narrowly" was WRONG), holds
  0.85 or more (right); L2 holds (right; `alone` 0.35-0.55 predicted, 0.261 found); protein adds under 0.05 of the
  confirmed junctions (right: 11 of 2,679).

### Twenty wrong `confirmed` junctions, read (`twenty.hg.txt`; hash order of `wrong.hg.tsv`, 664 in all)
Each was put beside the target's own assembled transcripts.
- 10 share one end with an intron of the target: the source uses another donor or acceptor there (MCL332 L1, MCL26
  L1 and L4, MCL286 L1, MCL14 L6, MCL336 L1, MCL204 L2, MCL285 L1, MCL71 L4, MCL145 L1). Two of them are in A119b at
  that place (MCL14 L6, MCL285 L1).
- 4 pair two ends the target does use, in another combination, i.e. an exon the source skips or keeps and the target
  does not (MCL25 L5 and L7, MCL114 L2, MCL26 L4).
- 3 lie inside the target's transcribed span and share no end (MCL217 L3 twice, MCL35 L1); 1 lies inside one exon
  that the target's only transcript reads through (MCL71 L5; A119b splices it).
- 2 lie outside what the target transcribes (MCL336 L1, in the curated model and in A119b; MCL275 L1).
- 19 of the 20 have canonical ends; 4 are seen in A119b, 1 in the curated model, none in WTC11.
Over all 664: one end shared 344, both ends in another pairing 128, inside the span with no end shared 133, read
through 38, outside the span 21; 137 (0.21) are an intron in A119b, WTC11 or the curated model at that place.
So the wrong `confirmed` junctions are mostly not alignment errors and mostly not gaps in the truth: seven in ten
are the source copy's alternative splicing at sites the target also uses, carried to a copy that is not seen to
splice that way. My prediction ("most are real introns the target's assembly lacks") was WRONG: one in five.

### Seen after the run (not a registered result)
Confirmation by the protein route alone would have met L1 on both samples (HG002 0.877, +0.145, holding 0.622;
WTC11 0.906, +0.115, holding 0.665), and its complement would have met L2 by under 0.01 (0.575 against 0.582;
0.632 against 0.641). It was not the registered label, the margins are thin, and on the copies the label is meant
for (row 2282's targets, testis truth) it gives +0.076 and +0.034, under the bar. It is a lead, not a result.

### Three sentences for the advisor page (not put there; the page is another session's)
1. Judged by a tissue that expresses them, junctions carried through the family graph to copies a cell line does
   not express are right about one time in three (0.35 on HG002, 0.34 on WTC11), where a perfect copy of the cell
   line's own introns would be right 0.72 and 0.86 of the time.
2. On expressed copies with their transcripts hidden the same junctions are right 0.73 of the time, so hidden
   transcripts overstate what the graph does for a silent copy by a factor of two.
3. Agreement with a second route from the same source copy does not sort right from wrong (it confirms 96% of the
   carried junctions), because the errors are the source copy's own alternative splicing, not misplacement.

### Recommendation (for the user to decide)
- Report silent-copy results on copies the sample does not express, with a second tissue as the truth and its
  ceiling beside it; `testis_truth.py places / ceiling / score` does this from the folders of rows 2277 / 2278.
- Do not present carried junctions on unexpressed copies as predictions of their splicing. What can be said: they
  are the family's splicing at the same positions; a third to a half are seen in a tissue or a curated model.
- The `confirmed` / `alone` label is closed. `alone` (4% of carried junctions, one in four right) could be dropped
  from a carried set at almost no cost in recall; that is a filter, not the label, and was not tested as one.
- Open, each needing its own registered test on fresh families: confirmation by the protein route only (above);
  a label from the TARGET side (the carried junction's ends are splice sites the target's sequence keeps, or the
  site is used by a third copy) instead of a second reading of the same source.

### SUPERSEDED "Current state" (as registered, kept)
Registered after the code and its self-test (`bench/pan_graph/testis_truth.py --selftest`), after the target selection
and after the ceiling (both use assemblies only, no method). No target family was built and no label was computed
before this file. Nothing below "Outcome" is filled in yet.
What I had seen: rows 2277 / 2278 / 2279 with all their tables, among them the graph and the isoform routes on the
342 hidden-transcript copies against both truths (graph 0.732 / 0.572 assembled, isoform DNA 0.623 / 0.586, isoform
protein 0.829 / 0.371). Not seen: any overlap between the routes, any number against the testis sample.


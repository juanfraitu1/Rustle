# PREREG rows 2282 / 2283: silent copies judged by a tissue that expresses them; agreement between routes as a label on carried junctions (2026-12-10)

## Current state
Registered after the code and its self-test (`bench/pan_graph/testis_truth.py --selftest`), after the target selection
and after the ceiling (both use assemblies only, no method). No target family was built and no label was computed
before this file. Nothing below "Outcome" is filled in yet.
What I had seen: rows 2277 / 2278 / 2279 with all their tables, among them the graph and the isoform routes on the
342 hidden-transcript copies against both truths (graph 0.732 / 0.572 assembled, isoform DNA 0.623 / 0.586, isoform
protein 0.829 / 0.371). Not seen: any overlap between the routes, any number against the testis sample.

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

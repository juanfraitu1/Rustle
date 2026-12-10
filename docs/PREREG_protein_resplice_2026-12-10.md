# PREREG row 2277: protein re-splicing from one source copy against carrying through the graph, on fresh families; what the older-relatives graph gives (2026-12-10)

## Current state
Registered after the code and its self-tests and after the panel selection (counts below). No family of the panel was
built or scored and the junction-use measure was not read on any graph with links before this file. RUN 2026-12-10:
P1 and P2 FAIL on recall (protein re-splicing is more precise, finds fewer introns), on every dataset; nothing built,
route CLOSED. O1 HOLDS (0.922). Recommendation at the end.

## Why
Row 2275: for copies without transcripts, the registered re-splice rule failed on precision, but read afterwards with
the graph's nearest copy as the source, the protein route alone gave 0.854 / 0.439 against 0.739 / 0.438 for junctions
carried through the graph. That was found after the run and on families used before. User goal 2026-12-10: test this
one lead on data never used for it, and state what the older-relatives graph is good for. A failed bar is reported as
failed; no rule is changed after looking.

## The rule (fixed; `bench/pan_graph/silent_copies.py`, `resplice.py`)
A target copy's introns = those placed by miniprot 0.18 (default settings) from the proteins (longest open reading
frame, ATG to stop, >= 100 residues) of the isoforms of ONE source copy. The source, two ways:
- (a) the graph's nearest copy: the other spliced copy sharing most graph bases (as row 2249);
- (b) no graph: the other spliced copy with the highest identity in the locus-to-locus DNA alignment (per pair the
  plus-strand minimap2 record with most matching bases; identity = matching bases / alignment length).
Only the target's sequence is used. Beside them: junctions carried through the graph by position from source (a), and
the spliced DNA alignment (minimap2 -x splice) of the same source's isoforms.

## Data, selected before any run
HG002 (Kinnex, CHM13), the pipeline's own multi-copy family table (`r2104_family_transfer/hg/x.fam.copies.tsv`, 370
families) and final assembly. A locus = a row of the table, its span +- 2 kb, with the assembled transcripts inside
it. Truth = introns of curated RefSeq transcripts (NM_ / NR_) on its strand inside that window, never given to a
method. Left out: families with a gene or a place of any graph built before (the 47 six-ape families, the panels of
rows 2270-2275), families of one or over 40 loci, with a locus over 100 kb, or with no locus that has both a truth and
another spliced copy. Taken: 154 families, 435 loci.
- Silent loci (no assembled transcript with an intron) with a truth: 13. The family table of a sample lists
  transcribed loci, so true silent copies are few; far below the 300 of the goal.
- Fill-in, as the goal provides: expressed copies with their own transcripts hidden (no method reads them; the
  graph's source is always another copy): 345 loci with a truth (198 protein-coding, 147 with only NR_ models).
Second sample, stated separately: WTC11 r1, same selection: 91 families, 203 hidden-transcript loci with a truth, 2
silent. 187 of its 248 gene names are also on the HG002 panel: a second assembly of mostly the same genes, not new genes.
Six-ape families never put in a graph (PRAMEF, FAM90A, FAM72, NOTCH2NL, OPN1), built as in rows 2264 / 2265 with
hidden RefSeq models: description.

## Bars
- P1, rule (a), HG002 hidden-transcript copies (the 345): precision >= the graph's (carried by position) + 0.05 and
  recall >= the graph's - 0.02. The 13 silent copies are scored and stated beside it; they are too few to carry a bar.
- P2, rule (b): the same bar, stated separately.
Stated, no bar: canonical share; the DNA route from the same source; both rules split by source-target identity
(under 0.90, 0.90-0.95, 0.95-0.98, 0.98 and over, no alignment) and by protein-coding against non-coding hidden
model; WTC11; the five six-ape families.
If P1 holds: `graph_compare.py g2s --protein` writes these introns beside the carried ones (opt-in, unset
byte-identical, self-test). If P1 fails: nothing is built and the re-splice route is closed in the register.

## Older relatives: do they use the junctions the graph carries to them?
The A119b and HG002 graphs of row 2275 built with selective links (`PAN_CODON_LINKS=unaligned`; 24 graphs).
`sample_graphs.py use`: per spliced locus its nearest locus = the other spliced locus sharing most graph bases; of the
locus's junctions, those carried to the nearest (by position) and those the nearest uses.
- O1: protein-tier-only loci (the older relatives; 209 + 212), both samples pooled: used / carried >= 0.60.
Stated: junctions carried at all; the same for multi-copy (stage) loci and control loci; coding (the intron lies
inside the locus's longest open reading frame) against non-coding junctions; the DNA graph and all links beside it.
Reference: 0.82 for copies of a multi-copy family (row 2249), 0.83 for single-copy orthologs (row 2270).

## Loose ends of row 2275 (description)
(i) The HG002 locus named PRKRIP1 that shares a junction with four zinc-finger genes: is the name or the join wrong.
(ii) The re-splice score by an isoform's shortest exon within isoforms of equal intron count (row 2275 tables).

## Predictions (mine)
- P1 FAILS on recall: precision rises by 0.08-0.15, but 147 of the 345 targets have only non-coding models, their
  sources seldom have an open reading frame of 100 residues, and untranslated introns are out of reach; recall falls
  by 0.05-0.15. Within protein-coding targets I expect both parts to hold. P2: the same verdict; source (b) equals
  source (a) for at least 0.7 of the targets.
- O1 holds at 0.75-0.90, on few junctions: under 0.25 of an older relative's junctions are carried at all, nearly all
  of them coding. Control loci: next to nothing carried.
- (i) the name is wrong: the locus holds a zinc-finger transcript beside PRKRIP1. (ii) the shortest-exon effect
  stays within equal intron count, weaker.

## Outcome
Run 2026-12-10 (job 4592725, 6 min on one node; workspace `r2277_protein_resplice`: `score.hg.txt`, `score.wtc1.txt`,
`score.apes.txt`, `use.*.txt`, `ends.txt`, `exon_split.txt`).

### Protein re-splicing against carrying through the graph (precision / recall, canonical share)
| targets | carried through the graph | protein, source (a) | protein, source (b) | DNA route, source (a) |
|---|---|---|---|---|
| HG002, transcripts hidden: 342 loci, 151 families, 2,869 curated introns | 0.617 / 0.601 (0.974) | 0.789 / 0.440 (0.986) | 0.797 / 0.406 (0.986) | 0.531 / 0.623 (0.909) |
| HG002, silent: 13 loci, 83 introns | 0.786 / 0.663 | 0.980 / 0.590 | 1.000 / 0.434 | 0.738 / 0.711 |
| WTC11, transcripts hidden: 202 loci, 90 families, 1,797 introns | 0.743 / 0.599 | 0.851 / 0.432 | 0.858 / 0.425 | 0.663 / 0.622 |
| five unused six-ape families, silent: 499 copies, 1,306 introns | 0.757 / 0.417 | 0.788 / 0.316 | 0.886 / 0.328 | 0.624 / 0.438 |
| five unused six-ape families, transcripts hidden: 58 copies, 354 introns | 0.648 / 0.390 | 0.876 / 0.319 | 0.849 / 0.223 | 0.584 / 0.384 |

- P1 FAILS: on the 342 hidden-transcript copies of HG002 precision is +0.172 over the graph (bar +0.05 holds) and
  recall -0.161 (bar -0.02 fails). On the 13 silent copies +0.194 / -0.072. P2 FAILS the same way (+0.180 / -0.195).
  Three of the 345 selected loci had no other spliced copy and were left out. Source (a) = source (b) for 277 of 342.
- The same on WTC11 (+0.108 / -0.166) and on the five six-ape families never used (+0.032 / -0.100 on 499 silent
  copies). The equal recall read off after row 2275 (0.854 / 0.439 v 0.739 / 0.438) does not repeat on any fresh set.
- Predicted: P1 fails on recall (right), precision +0.08-0.15 (it is +0.17), recall -0.05 to -0.15 (it is -0.16);
  "within protein-coding targets both parts hold" was WRONG (below).

### Where it fails (HG002, hidden-transcript copies; precision / recall)
| | carried through the graph | protein, source (a) | protein, source (b) |
|---|---|---|---|
| hidden model protein-coding (196 loci, 2,042 introns) | 0.722 / 0.585 | 0.851 / 0.487 | 0.854 / 0.461 |
| hidden model non-coding (146 loci, 827 introns) | 0.464 / 0.640 | 0.622 / 0.324 | 0.621 / 0.270 |
| source-target identity 0.98 and over (136 loci) | 0.670 / 0.710 | 0.870 / 0.535 | 0.885 / 0.461 |
| 0.95-0.98 (63) | 0.599 / 0.600 | 0.777 / 0.418 | 0.757 / 0.382 |
| 0.90-0.95 (41) | 0.506 / 0.549 | 0.711 / 0.352 | 0.671 / 0.360 |
| under 0.90 (100) | 0.575 / 0.464 | 0.680 / 0.347 | 0.715 / 0.350 |

- Protein re-splicing loses recall in every cell: by half for non-coding models (the source has no long open reading
  frame, and untranslated introns are out of reach), by 0.10 for protein-coding models. Its precision is highest for
  protein-coding targets (0.851; WTC11 0.921) and for sources at 0.98 identity and over (0.870; WTC11 0.958).
- What it can be trusted for: an intron it places on a protein-coding copy from a near-identical source is right
  about 0.87-0.96 of the time against 0.67-0.82 for a carried junction. What it cannot do: find the untranslated and
  non-coding introns, which are 0.3 of the truth here.
- Six-ape families, corrected label (ape model ids start `rna-XM_`; first table kept as `score.apes.first.txt`):
  protein-coding silent copies 0.836 / 0.323 v graph 0.806 / 0.438.

### Criterion 5
P1 fails: `graph_compare.py g2s --protein` is NOT built. Protein re-splicing as the route to silent copies is CLOSED:
it does not replace carrying through the graph. `resplice.py` and `silent_copies.py` stay as bench tools.

### Older relatives: use of the junctions carried to them (selective-link graphs of row 2275, both samples)
| loci | with a neighbour | junctions | carried to the nearest | used by it | used / carried |
|---|---|---|---|---|---|
| protein-tier-only (older relatives), selective links | 318 of 421 | 3,568 | 807 | 744 | 0.922 |
| ... coding junctions | | 3,018 | 789 | 730 | 0.925 |
| ... non-coding junctions | | 550 | 18 | 14 | 0.778 |
| the same loci in the DNA graph | 170 | 2,031 | 74 | 57 | 0.770 |
| multi-copy (stage) loci | 86 | 904 | 804 | 789 | 0.981 |
| control loci | 208 of 507 | 2,685 | 26 | 26 | 1.000 |

- O1 HOLDS: 0.922 (A119b 0.939, HG002 0.905; predicted 0.75-0.90). All links (`=1`) give 805 of 870 (0.925).
- Carried at all: 807 of 3,568 junctions (0.226; predicted under 0.25), nearly all coding. For the 240 loci whose
  nearest locus is of their pipeline family, 807 of 2,645 (0.305); the 78 whose nearest is outside it carry none.
- Looked for the favourable explanation (`ends.txt`, post hoc): "carried" needs a gap between the two flanking bases
  on the relative, and in a graph joined through coding bases a gap is nearly always an intron, so 0.92 is high
  partly by construction. The fuller count for those 2,645 junctions: carried 807 (744 used); both ends found on the
  relative side by side, i.e. the relative has no intron there, 80; one end found 728; neither end 1,006. Where both
  ends are found (911), 0.82 are an intron the relative uses and 0.09 a place where it has none.
- The 26 carried junctions of control loci are pairs of table loci on one gene (as PRIMA1 in row 2274).
- What the graph is good for: it shows which introns a gene shares with an older relative, at the base, for about
  three in ten of its junctions (coding only), and those are real shared introns. It does not transfer the rest:
  seqwish joins identical bases only, and two thirds of the junctions have an end the relative does not share.

### Loose ends of row 2275
(i) The name is wrong, the join is not. The locus (chr7:103,681,183-103,715,073, plus strand) is the transcribed
pseudogene LOC100289561 with its curated read-through to PRKRIP1 (NR_038967); my naming takes the curated
protein-coding gene with the most exon overlap, and the assembled transcript's last exon reaches PRKRIP1's first.
Its open reading frame aligns to the zinc-finger genes of its pipeline family under the protein rule. The four
"unrelated" pairs of row 2275 are a naming artefact (my prediction was right in kind: a zinc-finger-like transcript
beside PRKRIP1).
(ii) Shortest exon within equal intron count (dna route, introns placed per own intron):

| introns of the isoform | shortest exon < 20 | 20-49 | 50-99 | >= 100 |
|---|---|---|---|---|
| 1 | 0.032 | 0.602 | 0.525 | 0.753 |
| 2-3 | 0.352 | 0.440 | 0.644 | 0.498 |
| 4-7 | 0.433 | 0.447 | 0.596 | 0.406 |
| 8-15 | 0.234 | 0.358 | 0.387 | 0.370 |
| 16 and more | 0.057 | 0.213 | 0.229 | |

SUPERSEDED reading of the binned table above (kept): "An exon under 20 bases lowers the share at every intron count,
most for isoforms of one intron and of sixteen or more; above 20 bases exon length has no steady effect."

CORRECTED with isoforms of exactly equal exon count (`exon_exact.txt`, same tables; cells with under 100 isoform x
target pairs are not read; each cell = share of pairs that align / introns placed per own intron):

| exons of the isoform | shortest exon < 20 | 20-49 | 50-99 | >= 100 |
|---|---|---|---|---|
| 2 |  | 0.490 / 0.602 | 0.564 / 0.525 | 0.589 / 0.753 |
| 3 |  | 0.556 / 0.540 | 0.646 / 0.519 | 0.597 / 0.559 |
| 4 | 0.573 / 0.352 | 0.482 / 0.390 | 0.787 / 0.704 | 0.456 / 0.418 |
| 5 |  | 0.575 / 0.431 | 0.804 / 0.719 | 0.551 / 0.390 |
| 6 |  | 0.694 / 0.471 | 0.847 / 0.790 | 0.634 / 0.515 |
| 7 |  | 0.753 / 0.484 | 0.633 / 0.546 | 0.794 / 0.573 |
| 8 | 0.800 / 0.543 | 0.747 / 0.423 | 0.504 / 0.404 | 0.224 / 0.172 |
| 9 |  | 0.660 / 0.422 | 0.660 / 0.483 | 0.328 / 0.256 |
| 10 |  | 0.640 / 0.339 | 0.704 / 0.470 | 0.302 / 0.256 |
| 11 |  | 0.681 / 0.336 | 0.821 / 0.550 | 1.000 / 0.916 |
| 12 | 0.676 / 0.158 | 0.595 / 0.274 | 0.750 / 0.505 |  |
| 13 | 0.692 / 0.170 | 0.649 / 0.233 | 0.616 / 0.346 |  |
| 14 | 0.760 / 0.308 | 0.645 / 0.375 | 0.469 / 0.218 |  |
| 15 |  | 0.690 / 0.389 | 0.505 / 0.191 |  |
| 16 |  | 0.669 / 0.391 | 0.563 / 0.226 |  |
| 17 |  | 0.521 / 0.247 | 0.576 / 0.265 |  |
| 18 |  | 0.528 / 0.257 | 0.630 / 0.317 |  |
| 19 | 0.127 / 0.070 | 0.533 / 0.295 | 0.615 / 0.263 |  |
| 20 |  | 0.481 / 0.240 | 0.624 / 0.248 |  |
| 21 | 0.113 / 0.026 | 0.534 / 0.240 | 0.748 / 0.256 |  |
| 22 |  | 0.731 / 0.307 | 0.619 / 0.197 |  |
| 23 |  | 0.602 / 0.208 | 0.605 / 0.208 |  |
| 24 | 0.110 / 0.027 | 0.551 / 0.087 | 0.615 / 0.173 |  |

- The bin under 20 bases can be read at eight exon counts (4, 8, 12, 13, 14, 19, 21, 24). It has the lowest share of
  introns placed in six of them (0.352 at 4 exons; 0.158, 0.170 at 12, 13; 0.070, 0.026, 0.027 at 19, 21, 24, where
  only about 0.11-0.13 of such isoforms align at all). It is the highest at 8 exons (0.543) and in the middle at 14.
  So: a very short exon usually lowers re-splicing at equal exon count, strongly in long isoforms; it is not a rule
  at every exon count, and the binned table overstated it.
- Between 20-49 and 50-99 bases there is no steady order (50-99 is higher at 4-13 exons except 8, lower at 14-16).
- Exon count acts on its own: no cell reaches 0.40 of the introns placed from 14 exons on, whatever the exons.
- Precision of the placed introns against the hidden models is no lower in the bin under 20 bases (0.51-0.73) than
  in the others (0.43-0.80 for 20-99 bases): what is lost is introns placed, not their correctness.

### Recommendation (for the user to decide)
- Protein re-splicing for silent copies: closed as a replacement of the graph. One use is left open and untested:
  as a confirming label on carried junctions (a carried junction that the protein route also places).
- Selective links (`PAN_CODON_LINKS=unaligned`): keep as the opt-in for graphs of a gene family's older relatives.
  Their product is shared intron positions between a gene and its older relatives (three in ten junctions, 0.92
  used). Not for multi-copy family graphs, not a default. `=1` gives the same answer (0.925) and could be retired.

## Addition, row 2278: the same rule on copies the sample does not express (registered 2026-12-10, before its run)
Registered after the outcome above was read, before any of what follows was built or scored. Workspace
`r2278_silent_genome`.

Why. The goal defines a silent copy as a family locus without an assembled spliced transcript that carries a curated
model. A sample's family table lists transcribed loci only, so the fresh HG002 families hold 13 of them, and P1 was
judged on expressed copies with their transcripts hidden (the goal's fill-in). Whether the result is the same on
copies that are really unexpressed is not shown by 13 loci. The unexpressed copies exist in the genome; this
addition finds them and scores the unchanged rules on them.

Fixed before the run.
- Families: the 154 of the HG002 panel of row 2277 (`r2277_protein_resplice/hg/panel.tsv`), no other.
- Silent copies from the genome (`silent_copies.py genome`): every locus of a family (its window, on its strand) is
  aligned to CHM13 (`minimap2 -x asm20 -N 100 -p 0.3`). A place is taken when one alignment covers at least half of
  the locus aligned, it overlaps no locus of HG002's whole copy table on its strand, no assembled transcript with an
  intron lies in its window, it is at most 100 kb, it carries a curated RefSeq intron (the truth), and it has no gene
  or region of `seen.txt`. Overlapping places of one family are one locus. A family with more than 40 loci in all is
  left out.
- Rules (a) and (b), the graph arm, the DNA route, miniprot defaults, the scoring: exactly those of row 2277
  (`silent_copies.py build` and `score`, unchanged; sources are the family's spliced copies with all their
  transcripts, the graph is built on the family's loci plus the silent copies).
- S1, rule (a), on these silent copies of HG002: precision >= the graph's + 0.05 and recall >= the graph's - 0.02.
  S2, rule (b): the same, stated separately. Read as a test only with 50 targets or more; fewer = description.
- Stated: number of places by reason for leaving them out, canonical share, the DNA route, the split by identity and
  by protein-coding model, the same on WTC11's panel (description).
- Consequence, fixed now: P1 keeps its verdict (failed on the copies it was registered for). If S1 holds, the goal's
  criterion 5 applies to it (`g2s --protein` is built, opt-in) and the closure of row 2277 is withdrawn, kept as
  superseded. If S1 fails, the closure stands on the goal's own definition.

Predicted (stated to be checked): 100-300 silent copies with a truth, most of them protein-coding genes the sample
does not express; the graph's recall is lower than on hidden-transcript copies (0.35-0.55) because unexpressed
copies are further from the expressed ones; protein re-splicing is again more precise (+0.10 or more) and finds
fewer introns (recall -0.05 to -0.15); S1 and S2 fail on recall.

### Outcome of row 2278
Run 2026-12-10 (job 4592751, 9 min on one node; `r2278_silent_genome/genome.*.txt`, `score.hg.txt`, `score.wtc1.txt`).

Places found for the 154 HG002 families: 1,397 alignments covering half a locus; 759 are loci of the copy table, 473
carry no curated intron, 24 have a spliced transcript, 26 are in `seen.txt`; 115 silent copies in 46 families are
left (WTC11: 77 in 29 families). The score table pools them with the 9 silent loci those families already had in
the table: 124 targets, 476 curated introns (the 13 table loci alone gave the same direction in row 2277).

| copies the sample does not express (precision / recall, canonical) | carried through the graph | protein, source (a) | protein, source (b) | DNA route, source (a) |
|---|---|---|---|---|
| HG002: 124 loci, 46 families, 476 introns | 0.395 / 0.330 (0.917) | 0.574 / 0.237 (0.939) | 0.595 / 0.197 (0.937) | 0.371 / 0.391 (0.920) |
| ... protein-coding model (23 loci, 104 introns) | 0.634 / 0.433 | 0.775 / 0.298 | 0.783 / 0.346 | |
| ... non-coding model (101 loci, 372 introns) | 0.344 / 0.301 | 0.522 / 0.220 | 0.518 / 0.156 | |
| ... source at 0.98 identity and over (19 loci) | 0.611 / 0.611 | 0.814 / 0.389 | 0.783 / 0.360 | |
| ... 0.95-0.98 (28) | 0.563 / 0.445 | 0.795 / 0.282 | 0.794 / 0.235 | |
| ... 0.90-0.95 (10) | 0.306 / 0.431 | 0.528 / 0.373 | 0.365 / 0.219 | |
| ... under 0.90 (18) | 0.209 / 0.320 | 0.354 / 0.289 | 0.533 / 0.160 | |
| WTC11 (description): 78 loci, 29 families, 426 introns | 0.399 / 0.326 | 0.494 / 0.195 | 0.565 / 0.195 | 0.369 / 0.369 |

- S1 FAILS: precision +0.178 over the graph, recall -0.092 (bar -0.02). S2 FAILS: +0.199 / -0.132. The same on WTC11
  (+0.095 / -0.131). The closure of row 2277 stands on the goal's own definition of a silent copy.
- For 49 of the 124 targets the graph has no nearest copy (42 have no DNA alignment to any spliced copy of their
  family in the graph's own all-against-all): nothing is placed there by any route, and their 128 introns count
  against the recall of every arm alike. Among the 75 with a source the gap is the same (0.451 v 0.325).
- New and not predicted in size: on copies that are really unexpressed every route is much weaker than on expressed
  copies with hidden transcripts. A junction carried through the graph is in the curated model 0.395 of the time
  (0.617 on hidden-transcript copies; 0.757 on the six-ape silent copies). Four in five of these loci carry only a
  non-coding curated model (pseudogenes and non-coding relatives), where the graph is right 0.344 of the time; on
  the 23 protein-coding ones 0.634. Looked for the favourable explanation: a curated non-coding model is often one
  transcript, so a carried junction that is real but uncurated counts as wrong here; the number is a lower bound on
  precision, not a measure of it. Hidden-transcript copies overstate what either route does for silent copies.
- Predicted: 100-300 silent copies (115, right); most of them protein-coding (WRONG: 20 of 115); graph recall
  0.35-0.55 (0.330, just under); protein +0.10 or more in precision and -0.05 to -0.15 in recall (right: +0.178,
  -0.092); S1 and S2 fail on recall (right).
- Recommendation unchanged. Added: a result on silent copies should be reported on copies the sample does not
  express (`silent_copies.py genome`), not only on hidden transcripts.

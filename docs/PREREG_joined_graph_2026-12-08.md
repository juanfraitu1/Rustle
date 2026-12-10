# Row 2226: one joined variation graph per gene family, both tiers read from it (2026-12-08)

User, 2026-12-08, after rows 2223 and 2225 (the matrices improve neither tier): "Build the joined graph". Named as
untested in row 2200: "one joined graph with the DNA family graphs".

## What this can and cannot show
It does NOT raise recall or precision: the members are the ones the two tiers already give (user ruling 2026-12-06).
It asks whether ONE variation graph, built with the BLOSUM62 alignments beside the DNA ones, holds both definitions,
so that gene family and multi-copy family are read from the graph alone.

## The object (`bench/pan_graph/joined_graph.py`, self-test passes)
Members of a gene family = the stage's copies and the protein units outside any stage locus, joined as
`protein_tier.py` joins them. Per family of 2-80 members every member's locus is one path of one seqwish graph built
from (a) minimap2 asm20 between every two loci and (b) for every two members whose proteins pass the family rule,
their exact BLOSUM62 alignment written codon by codon at the coding bases' places in the loci. seqwish merges only
identical bases: a differing aligned codon stays a bubble. `links.tsv` keeps each protein link with its score.
Read from `graph.gfa` alone, per two members: bases on nodes both paths visit, and that over the shorter path.
- gene family = members tied by >= 30 shared bases (components);
- multi-copy family = members tied by a shared share >= CUT (components).

## Inputs
WTC11 r2 (the cut is set here: best agreement with the stage, Youden) and r3 (judged); gorilla OR6737 description.
Isoform-only protein layer on the fixed units (`r2199_singleton_units/T.o.pf.*`, `r2195_isoform_protein_layer/T.o.gtf`),
stage tables `r2104_family_transfer/T/x.fam.copies.tsv`.

## Claims
- **J1: every gene family of 2-80 members builds and loads in vg, within 1 h 30 per sample (72 cores).**
- **J2 (gene family from the graph): >= 0.95 of the member pairs of one graph are tied, both replicates.**
- **J3 (multi-copy family from the graph), on r3 with the cut from r2: >= 0.90 of the graph's pairs are stage pairs
  and >= 0.90 of the stage's pairs are graph pairs, AND at the ape level pair precision and recall are each >= the
  stage's - 0.02** (`pairscore.py`, as row 2223's claim D, which failed at 0.363 / 0.467 on the protein graph).
Description: old-pair and wide recall of the gene table beside the union table.

## Verdict rule
J1-J3 hold -> the joined graph is a candidate representation of the two-tier definition (opt-in product; the user's
call). J2 or J3 fails -> the tiers stay two tables; say what breaks.

## My predictions
J1 holds. J2 fails narrowly (members whose coding sequence leaves their locus, or with no identical run of codon
bases, stay apart). J3 holds on both parts.

## Limits
Families over 80 members get no graph (four per sample; their pairs are missing from the graph tables). The cut is
fitted to the stage, so J3's first half tests whether a graph share reproduces the stage, not whether the stage is
right; the second half is against the truth. Seen samples. Introns of old relatives can share repeats (minimap2
hits), which adds shared bases unrelated to the family.

## Outcome (run 2026-12-08; jobs 4576728-4576730, 4576735; about 5 node-minutes)
**J1 HOLDS, J2 HOLDS, J3 FAILS. The joined graph holds the gene family; the multi-copy family is not readable from
it by a shared-base cut. The tiers stay two tables; nothing is wired.** Predictions: J1 right, J2 wrong (I expected a
narrow failure), J3 wrong (I expected it to hold).

| | WTC11 r2 | WTC11 r3 | gorilla OR6737 |
|---|---|---|---|
| J1: graphs built and loaded in vg (wall) | 1,397 of 1,397 (42 s) | 1,534 of 1,534 (45 s) | 1,849 of 1,849 (67 s) |
| families over 80 members, no graph | 4 | 3 | 2 |
| J2: member pairs of one graph tied by >= 30 shared bases | 4,034 of 4,075 = 0.990 | 4,674 of 4,699 = 0.995 | 0.999 |
| J3: cut (share of the shorter locus) | 0.25 (set here) | 0.25 | 0.25 |
| J3: graph pairs that are stage pairs / stage pairs in the graph | 0.458 / 0.991 | **0.538 / 0.972** | 0.521 / 0.971 |
| J3: ape-level precision / recall, stage | 0.538 / 0.677 | 0.595 / 0.749 | 0.162 / 0.882 |
| J3: ape-level precision / recall, graph cut | 0.258 / 0.800 | **0.298 / 0.784** | 0.106 / 0.914 |

- J3 fails on precision: the graph cut finds more recent truth pairs than the stage (131 v 125 hits on r3) but its
  pairs are half as precise. No cut repairs it (description, r2 / r3): at 0.5 the two agreements are 0.70 / 0.96 and
  0.70 / 0.93; at 0.7, 0.74 / 0.88 and 0.73 / 0.82; at 0.9, 0.83 / 0.71 and 0.85 / 0.66. Members the stage does not
  pair share >= 0.9 of the shorter locus in 60 / 66 pairs and 0.25-0.9 in 267 / 264 pairs: short or intron-poor loci
  whose coding sequence is most of the locus are tied by their codons as tightly as recent copies are by DNA.
- Description, the gene table against the union table: wide recall 0.338 v 0.798 (r2), 0.319 v 0.782 (r3); old-pair
  recall 0.132 v 0.746, 0.133 v 0.738. The loss is the families over 80 members, which get no graph: they hold most
  of the old truth pairs (the union table has 50,434 / 67,537 pairs, the graphs 3,406 / 3,779). Inside the graphed
  families the gene family is whole (J2). So the joined graph is a representation of the families of 2-80 members
  only, as built here.
What exists: `joined_graph.py build` gives, per gene family, one graph valid in vg with every member's locus as a
path, recent copies merged by DNA and old relatives tied at identical aligned codon bases, and `links.tsv` with the
BLOSUM62 score of every protein link; about a minute per sample.
Not done: the families over 80 members (66,000 pairwise alignments for the largest; not attempted); a tier reading
that uses the kind of alignment (DNA v codon) instead of a share, which would return the stage by construction;
transcripts as paths (`vg rna`); a sample not seen before.

## Amendment 1 (2026-12-08, AFTER J3 failed; registered before its run)
J3 failed because a shared-base share mixes two kinds of link. The graph is built from two alignment sets that are
kept in `loci.paf`; the multi-copy family is now read from the DNA links alone:
- **J3' : members tied when the matching bases of their DNA alignments (minimap2 lines) are >= CUT of the shorter
  locus (components; cut set on WTC11 r2, judged on r3): >= 0.90 of these pairs are stage pairs and >= 0.90 of the
  stage's pairs are among them, AND ape-level precision and recall each >= the stage's - 0.02.**
  This is not the stage by construction: the stage pairs transcripts (minimap2 + MCL + its gates); this pairs loci.
- **J1' : the families over 80 members build too** (one all-against-all minimap2 run per family instead of a run
  per pair, since the largest would need 66,000 runs), within 1 h 30 per sample; the gene table then has wide recall
  >= the union table's - 0.02 on both replicates.
Predictions: J3' agreement holds, precision against the truth holds; J1' fails on time or memory for the largest.

## Outcome of Amendment 1 (run 2026-12-08; jobs 4576749-4576752)
**J3' FAILS. J1': the large families build (100-180 s per sample), the recall bar holds on r3 and fails on r2.**
Predictions: J3' wrong (I expected it to hold), J1' wrong the other way (I expected the build to fail).

| | WTC11 r2 (cut set: 0.26) | WTC11 r3 (judged) | gorilla |
|---|---|---|---|
| J3', families of 2-80: graph pairs in the stage / stage pairs in the graph | 0.666 / 0.991 | 0.675 / 0.972 | 0.551 / 0.995 |
| J3', all families: the same | 0.665 / 0.993 | **0.388 / 0.999** | 0.335 / 0.993 |
| ape-level precision / recall, stage | 0.538 / 0.677 | 0.595 / 0.749 | 0.162 / 0.882 |
| ape-level precision / recall, DNA links, all families | 0.280 / 0.806 | **0.180 / 0.802** | 0.061 / 0.934 |
| J1': families over 80 members built (members) | 4 (86, 103, 240, 318) | 3 (154, 341, 361) | 2 (182, 409) |
| member pairs of one graph tied, all families | 0.781 | 0.819 | 0.794 |
| wide recall, union table / gene table from the graphs | 0.798 / 0.760 | 0.782 / 0.773 | 0.715 / 0.713 |
| old-pair recall, union / graphs | 0.746 / 0.725 | 0.738 / 0.736 | 0.621 / 0.618 |
| pairs, union / graphs (wide precision) | 50,434 / 33,542 (0.009 / 0.013) | 67,537 / 44,475 (0.008 / 0.012) | 77,307 / 57,802 (0.008 / 0.011) |

- Multi-copy family: also from the DNA links alone the graph pairs twice to three times as many members as the
  stage, with a little more recall (0.80 v 0.75 on r3) and a third of the precision. Loci that align as DNA over a
  quarter of the shorter one include older duplicates (337 of the 612 false pairs on r3 are related at an older
  level). The stage's transcript-level rule with its gates is the sharper definition; the graph does not replace it.
- Gene family: with the large families in, the gene table read from the graphs alone has nearly the union table's
  recall (wide -0.038 on r2, -0.009 on r3, -0.002 gorilla) with a third fewer pairs: inside the large families a
  fifth of the member pairs are not tied (no identical run of aligned codon bases, or chained only through a third
  member in the union table).
Standing result of row 2226: the BLOSUM62 alignments DO extend the variation graph to the gene family (one valid
graph per family, old relatives tied at aligned codons, recall within 0.01-0.04 of the union table). The multi-copy
family is not a cut of that graph; it stays the stage's table. The graph can carry the stage's families as a label
on its paths, which is a representation, not a definition.

## Amendment 2 (2026-12-08, AFTER J3 and J3' failed; registered before its run; the last reading tried)
The stage pairs TRANSCRIPTS; J3 and J3' paired whole loci, introns included. The graph-side equivalent: each member's
exons laid on its path, and per two members the exonic bases their DNA links tie, times the alignment's identity,
over the shorter member's exonic length.
- **J3'' : members tied when that share is >= CUT (components; cut set on WTC11 r2 against the stage, judged on r3,
  all families): >= 0.90 of these pairs are stage pairs and >= 0.90 of the stage's pairs are among them, AND
  ape-level precision and recall each >= the stage's - 0.02.**
Prediction: closer than J3' (agreement about 0.8), still under the bars.
This is the third reading fitted on the same two replicates; a pass would need an unseen sample before any use.

## Outcome of Amendment 2 (run 2026-12-08, job 4576756)
**J3'' FAILS, further from the bars than J3'.** Prediction (closer, still under) wrong on "closer".
The best-agreement cut on r2 is 0.008 (any exonic DNA link): on r3 0.310 of the graph's pairs are stage pairs
(all stage pairs found), ape-level precision / recall 0.100 / 0.826 against the stage's 0.595 / 0.749; gorilla
0.069 / 0.947 against 0.162 / 0.882. Higher cuts trade recall for precision without reaching the stage on either
(description, r2 / r3): at 0.9 the agreement is 0.866 / 0.702 and 0.709 / 0.591, ape-level 0.341 / 0.561 and
0.252 / 0.437.
Three readings of the multi-copy family from the joined graph (shared bases, DNA links, exonic DNA links) all fail
the same way: the graph ties more members than the stage pairs, and the extra pairs are mostly older relatives.
**Closed: the multi-copy family is not a cut of the joined graph.** The stage keeps its members by its own gates and
clusters them (MCL); neither step is a property of two paths in a graph.

## Amendment 3 (2026-12-08, description after all verdicts; job 4576762): the same tables at the scorer's default level
The claims were judged at the ape level (Homo sapiens to Hominoidea). The standing rule scores family tables at the
default level (simiiformes: also Catarrhini and Simiiformes pairs). Precision / recall there, and of the false pairs
how many are related genes by another source:

| table | WTC11 r2 | false pairs related, r2 | WTC11 r3 | false pairs related, r3 |
|---|---|---|---|---|
| stage | 0.713 / 0.496 | 32 of 56 | 0.743 / 0.494 | 41 of 54 |
| shared bases >= 0.25 (J3, families of 2-80) | 0.322 / 0.554 | 302 of 326 | 0.370 / 0.516 | 248 of 277 |
| DNA links >= 0.26 (J3') | 0.424 / 0.675 | 176 of 257 | 0.310 / 0.731 | 240 of 515 |
| exonic DNA links >= 0.5 | 0.330 / 0.729 | 375 of 415 | 0.278 / 0.772 | 531 of 634 |
| exonic DNA links >= 0.7 | 0.463 / 0.604 | 189 of 196 | 0.358 / 0.592 | 319 of 336 |
| exonic DNA links >= 0.8 | 0.467 / 0.479 | 147 of 153 | 0.408 / 0.500 | 223 of 229 |
| exonic DNA links >= 0.9 | 0.482 / 0.439 | 128 of 132 | 0.414 / 0.380 | 167 of 170 |

The verdicts do not change: at the stage's recall (about 0.49) the graph reading has 0.47 / 0.41 precision against
0.71 / 0.74. What the level shows: the graph reaches 0.60-0.87 recall where the stage has 0.49, and at cuts >= 0.7
nearly all of its false pairs are related genes (0.95-0.98; the stage's 0.57-0.76), only 11-40 of them dated older
by Compara. They are members whose exons are >= 0.7 alike as DNA but that the truth does not pair at this level
(not looked at one by one; candidates: families kept alike by gene conversion, copies the truth cannot name).
So the exonic reading is a looser multi-copy family (alike copies, whatever their date), not the stage's.

## Amendment 4 (2026-12-08, description; jobs 4576764, 4576765): what the false pairs of the exonic reading are
At the default level, exonic DNA links >= 0.8: 206 of 229 false pairs on r3 and 139 of 153 on r2 are zinc-finger
genes of one cluster (ZNF626, ZNF85, ZNF714, ZNF708, ZNF43, ZNF91, ...), chained into one group; 6 pairs per sample
are unrelated genes (the stage: 13 of its 54 on r3). Compara dates these zinc-finger pairs inconsistently (Primates,
Boreoeutheria, Bilateria) and lists most not at all. Precision / recall with that family apart:

| table | zinc fingers r2 | all other families r2 | zinc fingers r3 | all other families r3 |
|---|---|---|---|---|
| stage | 0.684 / 0.137 | 0.716 / 0.681 | 0.650 / 0.111 | 0.753 / 0.719 |
| exonic DNA links >= 0.7 | 0.163 / 0.347 | 0.840 / 0.735 | 0.177 / 0.538 | 0.743 / 0.623 |
| exonic DNA links >= 0.8 | 0.178 / 0.316 | 0.881 / 0.562 | 0.189 / 0.410 | 0.827 / 0.553 |
| exonic DNA links >= 0.9 | 0.183 / 0.295 | 0.931 / 0.514 | 0.222 / 0.393 | 0.892 / 0.372 |
| DNA links over the locus >= 0.26 | 0.281 / 0.358 | 0.477 / 0.838 | 0.342 / 0.590 | 0.298 / 0.814 |

Outside the zinc fingers the exonic reading is in the stage's range (better on both on r2 at 0.7; 0.01 less precise
and 0.10 less recall on r3). Found after the verdicts on seen samples, with the family set apart after seeing it:
not a result. Row 2227 tests it on unseen samples with the cut fixed.

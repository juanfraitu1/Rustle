# PREREG row 2120: the reading frame of a copy from a pairwise alignment, not the folded graph (2026-12-04)

Row 2117 (`docs/PREREG_codon_frame_2026-12-04.md`) failed as not runnable: the graph folds the repeats of GOLGA8,
GOLGA6L, NPIP. User: "lets check the pairwise alignment version and if GOLGA8 and GOLGA6L fold as badly".
Written before any call on the three families exists. Workspace `r2120_codon_pairwise`;
`bench/pan_graph/codon_graph.py --pairwise` at the commit of this document.

## The fold (description, measured before this row; graphs of row 2117)
Most visits of one node by one path, median over the paths / maximum / paths above 100 visits:
NPIP 222 / 4,524 / 148 of 152; GOLGA8 135 / 360 / 114 of 186; GOLGA6L 305 / 1,716 / 227 of 240;
TBC1D3 (seen, ran in 40 s) 36 / 104 / 1 of 89. All three fold; GOLGA8 least, GOLGA6L like NPIP.

## Rule (frozen)
Row 2117's rule with one change: the positions a member shares with its reference come from one alignment of the
reference's locus to the member's locus (`minimap2 -c --cs -x asm20 --secondary=no`, hits on the gene's strand,
exact-match runs, kept where the reference is coding) instead of the shared graph nodes. Reference choice, chain,
T, classes and the call thresholds (0.90 reached, 0.05 out of phase, stop not before 0.95; under 0.50 = not
comparable) are unchanged. The graph only supplies the locus sequences.

## Seen (not evidence)
Set on the seven families of step 0. A first version (the reference's coding sequence alone, `-x splice`) was
dropped after looking: it slid exon ends by a base or two and read 31 graph-intact copies as broken. The frozen
version against the graph mode: same call for 286 of 293 members (5 broken -> intact, 1 intact -> broken, 1 intact
-> not comparable); coding 180 intact / 18 broken, pseudogene 7 / 27, low quality 14 / 33. 30 s per family.

## Truth and claims: those of row 2117, unchanged
Human members of GOLGA8, GOLGA6L, NPIP pooled, RefSeq label (`codon_graph.py score HSA`); counted before any run:
coding 21 + 28 + 21, pseudogene 6 + 3 + 5.
- **H1:** of the comparable protein-coding members, at least 0.80 are `intact`. Predicted: FAILS, 0.60 to 0.80
  (repeat-length differences inside coding exons that are not a multiple of three; an aligner places a repeat
  indel where it likes).
- **H2:** of the comparable pseudogene members, at least 0.70 are `broken`; needs at least 10 comparable, else not
  readable. Predicted: holds if readable.
- **H3:** at most 0.20 of the coding and pseudogene members are `not_comparable`. Predicted: holds.
Description, not judged: each family alone; the five ape species; lncRNA members; nonsense per copy and missense /
synonymous by label; the run time.

## Cost
One job, the three families side by side, limit 30 min (expected under 10). Reaching the limit = FAILS as not
runnable.

## Limits stated beforehand
Those of row 2117 (guided by an annotation; one reference per member; no splice-site check; 14 pseudogenes at
most, one species). New: in a tandem array the aligner may pair the reference with the neighbouring copy's
sequence inside the padded locus (CT47A: two members lost coverage this way on the seen set).

## Result (2026-12-04, job 4548634, 67 s): H1 FAILS, H2 FAILS, H3 holds
Human members, each once (54 coding, 14 pseudogene after the members shared by GOLGA8 and GOLGA6L count once):
- **H1 FAILS as predicted:** 37 intact / 15 broken of 52 comparable coding members = 0.71 (bar 0.80; predicted
  0.60 to 0.80). By family: GOLGA8 19 / 2, GOLGA6L 9 / 3, NPIP 9 / 10. NPIP carries the failure.
- **H2 FAILS, prediction wrong:** 6 broken / 8 intact of 14 comparable pseudogenes = 0.43 broken (bar 0.70; I
  predicted it would hold). All 14 were comparable, so the claim is readable.
- **H3 holds as predicted:** 2 of 68 not comparable (0.03).

Description. The 8 intact pseudogenes: GOLGA6FP, GOLGA8CP, GOLGA8DP, GOLGA8EP, PKD1P1, PKD1P3-NPIPA1,
PKD1P4-NPIPA8, PKD1P5-LOC105376752, each with the full frame of its nearest coding member open (coverage 0.98 to
1.00, no shifted base, no early stop; three of the four PKD1P ones at distance 0.000 to 0.001 from NPIPA). The
genome sequence there keeps the frame; the label rests on something else (transcribed pseudogene, fusion with
PKD1P), which a frame read cannot see. The 15 broken coding members: 8 without any frameshift, coverage 0.74 to
0.95 of the reference (a shorter repeat run, under the 0.90 bar); 7 with 250 to 1,900 bases out of phase, NPIPB
mostly (pairs of frameshifts around the repeat). Not checked one by one against the annotated proteins.
Five apes pooled: coding 233 intact / 57 broken (0.80), pseudogene 11 / 30 (0.73 broken), low quality 5 / 27;
all lncRNA members not comparable. Nonsense per copy: human coding 0.02, human pseudogene 0.29, ape coding 0.05,
ape pseudogene 0.54. Missense / synonymous 2.4 to 3.2 in every class (no separation).

Reading: the pairwise version runs (a minute against more than 90) and reaches nearly every copy, but the frozen
call does not recover the human labels in these families: repeat-length differences read as broken coding
copies, and more than half of the curated pseudogenes have an open frame. Not a per-copy label to adopt as is.

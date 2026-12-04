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

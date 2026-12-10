# PREREG row 2277: protein re-splicing from one source copy against carrying through the graph, on fresh families; what the older-relatives graph gives (2026-12-10)

## Current state
Registered after the code and its self-tests and after the panel selection (counts below). No family of the panel was
built or scored and the junction-use measure was not read on any graph with links before this file. Outcome: see the
end of this file.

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

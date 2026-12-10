# PREREG row 2275: selective codon links, and re-splicing isoforms on silent copies without the graph (2026-12-10)

## Current state
Registered after the code and its self-tests and after the selection of the second sample's panel. No graph was
built with the new switch value and no re-splice table was made on the families before this file. Outcome: see the
end of this file.

## Why
Row 2274 left two ends open. (1) Codon links join a gene family's older relatives on a real sample (4 to 100 of 209)
but halve the junctions carried on the multi-copy family graphs, because the protein and the DNA alignment of the same
two copies disagree by a few bases. (2) For copies without transcripts, a protein aligned to the bare locus placed the
introns exactly while the graph carried one of two (globins, step 0). User goal 2026-12-10: can the links be made
harmless on the multi-copy family graphs, and is re-splicing a copy's isoforms on another locus a better route to
silent copies than the graph. A bar that fails is reported as failed; no rule is changed after looking.

## Part 1: the selective rule (fixed)
`PAN_CODON_LINKS=unaligned` (`gene_graph.build`, opt-in): a pair of loci gets codon links only when `loci.paf` (the DNA
alignments, minimap2 asm20) holds no record between the two; the rest of the rule is row 2274's (open reading frames,
score floor 80). Unset and `=1` are unchanged.
- U0: six families rebuilt (the first six of row 2265's panel), unset and `=1`, give g2g / g2s tables byte-identical
  to row 2274's `dna` and `links` arms.

## Part 2: no harm on the 47 six-ape family graphs
Rebuilt with `=unaligned`, against row 2274's DNA graphs, junctions by position, scorer of row 2249.
- U1: silent copies (40 families with hidden RefSeq models): precision >= DNA graph - 0.02 and recall >= DNA graph.
- U2: nearest copy uses / carried (47 pooled) >= DNA graph - 0.02.
- U3: folded share (47 pooled over bases) <= DNA graph + 0.02.
Stated: links written (pairs), families that carry fewer junctions than the DNA graph.

## Part 3: gain kept on A119b's own gene families
Row 2274's panel (60 families + controls, 12 graphs, 502 loci) built with `=unaligned`, beside its `dna` and `links` arms.
- G1: named pairs sharing a junction in one HGNC group >= 0.90. G2: unrelated pairs sharing a junction <= 0.001.
- G3: protein-tier-only relatives sharing a junction with a member of their pipeline family >= 90 (`=1` reaches 100).

## Part 4: a second human sample
HG002 (Kinnex, CHM13; never used for a graph): the pipeline's gene-family table `r2240_score_floor/hg.sim80.union` and
final assembly `r2104_family_transfer/hg/x.final.gtf`; the same selection (`sample_graphs.py panel`), no family with a
gene name or a locus of the A119b panel or of any graph seen before: 60 families, 256 member loci (212
protein-tier-only) + 256 controls, 12 graphs, no gene name in common with the A119b panel. Three arms: no links,
`=1`, `=unaligned`.
- H1 (`=1`) and H2 (`=unaligned`): named pairs sharing a junction in one HGNC group >= 0.90 and unrelated pairs
  sharing a junction <= 0.001. Stated: relatives that gain a shared junction, per arm.

## Part 5: re-splicing as a table (`bench/pan_graph/resplice.py`)
Per family: every isoform (a transcript with an intron) of every spliced copy against the bare locus sequence of every
copy without a spliced transcript, by `minimap2 -c -x splice --secondary=no` (route dna) and by its longest open
reading frame (>= 100 residues) with miniprot 0.18, default settings (route protein). One row per isoform x target x
route with the introns placed. Nothing of the target but its sequence is used.
Rule for a target's introns, fixed here: ONE source copy per target = the spliced copy whose best isoform has the most
matching bases by dna (by protein when no isoform aligns as dna; ties by name); the introns are those placed by that
copy's isoforms, by dna, by protein, by both together.
- R1: both routes together, 40 families with hidden RefSeq models pooled over their silent copies: recall > 0.553
  and precision >= 0.72. Reference points on the same copies: graph by position 0.739 / 0.438, dna route from the
  graph's nearest copy 0.667 / 0.553 (row 2274, `score.dna.truth.txt`).
Stated, no bar: each route alone; what the protein route adds to the dna route; canonical introns; every source copy
together; introns placed from two or more source copies; per isoform x target split by isoform length and by its
shortest exon (share that aligns, introns placed per own intron, share of placed introns in the hidden models).

## Predictions (mine)
- U0 holds. U1-U3 hold: in a multi-copy family nearly every pair has a DNA record, so few links are written (under
  2 % of the 44,768 of `=1`) and at most three families carry fewer junctions.
- G1, G2 hold. G3 FAILS, 40-75 of 100: loci of 5-100 kb carry Alu and other repeats, minimap2 asm20 aligns those
  between related and unrelated loci alike, and the rule then withholds the links.
- H1 holds (about 0.95, unrelated 0); H2 holds; relatives gaining a junction: 80-120 of 212 with `=1`, fewer with
  `=unaligned`.
- R1: recall holds (0.56-0.62), precision FAILS (0.64-0.69): choosing the source by alignment is close to the
  graph's nearest copy, and the protein route can only add introns. The protein route adds under 0.02 recall here,
  because silent copies of these families are recent and already align as DNA. Canonical >= 0.95.
- Short isoforms: the dna route places fewer of an isoform's introns when its shortest exon is under 20 bases.

## Outcome

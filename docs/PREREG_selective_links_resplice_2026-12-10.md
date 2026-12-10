# PREREG row 2275: selective codon links, and re-splicing isoforms on silent copies without the graph (2026-12-10)

## Current state
Registered after the code and its self-tests and after the selection of the second sample's panel. No graph was
built with the new switch value and no re-splice table was made on the families before this file. RUN 2026-12-10:
selective links keep the gain and remove most of the harm, but U1 (recall) FAILS; H1 / H2 FAIL on the HGNC-group
measure; the re-splice table is sound, R1 FAILS on precision. Recommendation at the end; nothing is a default.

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
Run 2026-12-10 (job 4592537, 23 min on one node; workspace `r2275_selective_links_resplice`: `score.{dna,unaligned}.*.txt`,
`fold.tsv`, `sample.a1.txt`, `sample.hg.txt`, `resplice.txt`, `posthoc.txt`, tables `rs/FAMILY/resplice.tsv.gz`).

### Parts 1-2: the 47 six-ape family graphs
| pooled | DNA graph | all links (`=1`, row 2274) | selective (`=unaligned`) |
|---|---|---|---|
| protein links (pairs of loci) | 0 | 44,768 | 2,626 |
| nearest copy: junctions used / carried (47) | 12,535 / 15,423 (0.813) | 5,960 / 7,657 (0.778) | 11,967 / 14,740 (0.812) |
| silent copies (40 families): precision | 0.739 | 0.716 | 0.733 |
| silent copies: recall | 0.438 | 0.270 | 0.398 |
| folded share | 0.2444 | 0.2557 | 0.2455 |
| families that carry fewer junctions than the DNA graph | | 32 | 7 |

- U0 HOLDS: unset and `=1` byte-identical to row 2274 on all six families.
- U1 FAILS on recall: precision 0.733 (bar >= 0.719 holds), recall 0.398 against 0.438 (bar: not below).
- U2 HOLDS (0.812 v 0.813). U3 HOLDS (+0.001).
- My prediction (all hold, under 2 % of the links, at most three families) was wrong: 2,626 links (5.9 %), seven
  families carry fewer junctions (GOLGA6L 1,852 to 1,407, TRIM49 242 to 178, SPDYE 349 to 286, LILR 107 to 51,
  NBPF, POTE, CTAGE by 7-28), none more. Two copies without a direct DNA record are still aligned to a third copy
  as DNA; the protein link between them then disagrees with that path the same way.

### Part 3: A119b's own gene families (12 graphs, 502 loci)
| | DNA graph | all links | selective |
|---|---|---|---|
| protein links | 0 | 215 | 150 |
| named pairs sharing a junction in one HGNC group | 15 of 19 | 107 of 111 | 106 of 110 (0.964) |
| unrelated pairs sharing a junction | 0 of 7,111 | 0 of 7,111 | 0 of 7,111 |
| protein-tier-only relatives sharing a junction with their family (of 209) | 4 | 100 | 98 |

- G1 HOLDS (0.964). G2 HOLDS. G3 HOLDS (98 >= 90). My prediction that G3 fails (40-75) was wrong: 150 of the 215
  linked pairs have no DNA record, and the 65 withheld cost two relatives.

### Part 4: HG002's own gene families (60 fresh families + controls, 12 graphs, 512 loci)
| | DNA graph | all links | selective |
|---|---|---|---|
| protein links | 0 | 233 | 106 |
| named pairs sharing a junction in one HGNC group | 27 of 45 (0.600) | 109 of 135 (0.807) | 105 of 131 (0.802) |
| ... in one group, or same name stem, or Ensembl paralogs | 45 of 45 | 131 of 135 (0.970) | 127 of 131 (0.969) |
| unrelated pairs sharing a junction | 0 of 8,343 | 4 of 8,343 (0.0005) | 4 of 8,343 (0.0005) |
| protein-tier-only relatives sharing a junction with their family (of 212) | 12 | 117 | 112 |

- H1 FAILS and H2 FAILS on the group bar (0.807 and 0.802, bar 0.90); both hold the unrelated bar (0.0005 <= 0.001).
  Relatives that gain a junction: 105 with `=1`, 100 with `=unaligned`; none loses one, no pair is lost.
- What the pairs outside one group are: 18 are LRRC37A / A2 / A3 / B loci, paralogs HGNC does not group and the DNA
  graph already joins (the DNA graph alone scores 0.600 on this measure); 4 are paralog pairs added by the links
  (AZIN1-ODC1, AZIN2-ODC1, LMAN2-LMAN2L, PABIR2-PABIR3); 4 are one locus named PRKRIP1 by exon overlap (chr7, a
  five-exon assembled transcript with a 1.4 kb last exon) sharing one junction with four zinc-finger genes of its
  pipeline family. Whether that name or that join is wrong is unchecked. My prediction (about 0.95, unrelated 0) was
  wrong on both counts.

### Parts 5-7: re-splicing as a table (47 tables; scored on the 40 families with hidden models)
The table is sound: read with the graph's nearest copy as the source it reproduces the `--direct` arm of row 2274
(4,193 introns in the hidden models, recall 0.553, precision 0.671 v 0.667).

| registered rule: one source copy per target, chosen by matching bases (1,418 targets, 7,638 hidden introns) | in the hidden models / placed | precision | recall |
|---|---|---|---|
| dna | 4,527 / 9,014 | 0.502 | 0.593 |
| protein | 3,588 / 4,704 | 0.763 | 0.470 |
| both together (R1) | 4,801 / 9,756 | 0.492 | 0.629 |
| every source copy, dna + protein | 6,379 / 62,083 | 0.103 | 0.835 |
| placed from two or more source copies | 6,097 / 28,693 | 0.212 | 0.798 |

- R1 FAILS: recall 0.629 holds (> 0.553), precision 0.492 fails (bar 0.72; I predicted 0.64-0.69). The source rule
  is the cause: "most matching bases" prefers the copy with the longest isoforms, which place many introns the
  hidden models lack. Reference points: graph by position 0.739 / 0.438, dna route from the graph's nearest copy
  0.667 / 0.553.
- The protein route adds 742 introns to the dna route, 274 of them in the hidden models (+0.036 recall; I predicted
  under 0.02). Canonical: 8,589 of 9,756 (0.880; I predicted >= 0.95).
- Every source together reaches 0.835 of the hidden introns: the introns are reachable by re-splicing, the open
  problem is which source to believe.
- POST HOC, not a registered result (`posthoc.txt`): with the graph's nearest copy as the source the protein route
  alone gives 3,327 / 3,895 = precision 0.854 at recall 0.439, canonical 0.993, against the graph's 0.739 / 0.438 on
  the same 1,392 copies; dna 0.671 / 0.553; both 0.661 / 0.566. A candidate for a fresh registered test, no more.
- Short isoforms (per isoform x target, every source copy; dna route): introns placed per own intron fall with the
  isoform's shortest exon: 0.514 (>= 100 bases), 0.417 (50-99), 0.291 (20-49), 0.131 (under 20; and only 0.45 of
  such isoforms align at all). By isoform length: 0.534 under 500 bases, 0.45-0.46 at 500-1,999, 0.325 at
  2,000-3,999, 0.273 from 4,000. The protein route shows the same order (0.066 under 20 bases). Short isoforms as
  such are not the problem; isoforms with an exon under 20 bases are, and long many-exon isoforms place fewer of
  their introns. Not separated: short exons and many exons go together.

### Recommendation (for the user to decide)
(a) The switch. If a value is offered, offer `PAN_CODON_LINKS=unaligned`: it keeps the gain on a gene family's
    older relatives (98 of 100 on A119b, 112 of 117 on HG002) and cuts the loss on multi-copy family graphs from
    half the carried junctions to 4 %. It still fails the silent-copy recall bar there, so it stays an option for
    graphs of older relatives and is still not for the multi-copy family graphs. `=1` adds two to five relatives
    over it and could be retired; that is your call. No default.
(b) The re-splice table. Not a product as registered: the source rule fails on precision. Keep `resplice.py` as a
    bench tool. The one lead is post hoc (protein route from the nearest copy: 0.854 / 0.439 against the graph's
    0.739 / 0.438); it needs a registered test on families not used here before anything is built on it.

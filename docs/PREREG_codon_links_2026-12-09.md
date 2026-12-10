# PREREG row 2273: protein alignments (BLOSUM62) as input of the locus graphs (`graph_names.py build --codon-links`, opt-in) (2026-12-09)

## Current state
Registered after the code, its self-tests and one look at the design data (the globin graph: 16 hemoglobin pairs
share a junction against 2 on the DNA graph, all 11 that spliced alignment joins among them, no unrelated pair),
before it ran on any other graph. Outcome: see the end of this file.

## Why
Rows 2270-2272: what the DNA graph joins is right, but it joins about a third of the pairs spliced alignment of
transcripts joins (25 of 73), and no aligner setting or junction rule on the stored alignments changes that: the
missed pairs have no locus-to-locus alignment. User 2026-12-09: "how could we use the blosum matrices to feed the
graph builder", then "lets do it". Row 2226 (`joined_graph.py`) already feeds seqwish with protein alignments written
codon by codon for the gene-family graphs; here the same input is given to the graphs whose junctions are compared.

## Method (docstring of `bench/pan_graph/graph_names.py`)
`build --codon-links`: besides the minimap2 asm20 alignments, `gene_graph.build` gets, for every two genes of the batch
whose longest proteins pass the family rule (Smith-Waterman, BLOSUM62, 11 / 1; identical residues >= 0.5 of the
aligned ones, aligned residues >= 0.35 of the shorter protein), the alignment written base by base at the codons'
places in the two loci. seqwish merges identical bases only, as before. Junctions by position (the default).

## Data
The 32 mixed graphs of rows 2270 and 2272 (160 HGNC groups, 843 member genes + 842 controls, human loci), rebuilt with
codon links (`r2273_codon_links/panel.tsv`, batches `p1_*`, `p2_*`). Their pair tables on the DNA graph are known;
this builder was not run on them. Globin batch = design data, outside the claims.

## Claims (joined graph, junctions by position, against the DNA graph)
- J1: all 32 graphs build.
- J2: pairs that share a junction are in one HGNC group >= 0.90; unrelated pairs sharing a junction <= 0.001.
- J3: of the 73 pairs spliced alignment joins, the joined graph joins >= 0.50 (DNA graph 25, 0.34).
- J4: none of the 25 pairs the DNA graph joins is lost.
- J5: the nearest locus (most junctions in common) is in the same group >= 0.90.
- J6: the pooled folded share is not above the DNA graphs' + 0.02.
Description: pairs joined beyond spliced alignment; the pair's aligned columns as the rule (`coldirect_shared`) and
`--by-column`; number of protein links, and of links between unrelated genes. Not tested here: the family graphs of
the pipeline (they keep their builder), reads, silent copies. The DNA same-site test of row 2264 is not used: old
relatives are under 0.7 DNA identity at a true shared site.

## Predictions (mine)
J1, J4, J5, J6 hold. J2 holds at 0.95 or more (a few pairs across groups that are real paralogs are possible). J3
holds at 0.6-0.8; the pairs still missed are those under 50 % protein identity and junctions outside the coding part.

## Outcome with the score floor (2026-12-10, current)
The rule now has the protein stage's score floor (alignment score >= 80, `codon_links(..., floor=80)`), added after
the first run below showed three links between unrelated short proteins. Rerun of the same 32 graphs (job 4592265,
workspace `r2273_codon_links/floor`): every number of the table below is unchanged (270 pairs sharing a junction, 270
in one HGNC group, 0 of 39,876 unrelated, 70 of the 73 spliced-alignment pairs, none lost, nearest 292 of 292, folded
0.0034 v 0.0032); protein links written 297 instead of 300, all 297 between genes of one group. J1-J6 hold as before.
Continued on real assemblies in row 2274 (`PREREG_codon_links_real_2026-12-10.md`).

## SUPERSEDED: outcome of the first run (no score floor; kept)
Run 2026-12-09 / 10 (job 4592208, 13 min; workspace `r2273_codon_links`: `names.txt`, `compare.txt`, `pairs.tsv`).

| 32 mixed graphs, 1,633 loci, 2,166 same-group pairs, 39,876 unrelated pairs | DNA graph | graph with codon links | spliced alignment of transcripts |
|---|---|---|---|
| pairs sharing a junction | 25 | 270 | 73 |
| of them in one HGNC group | 25 | 270 | 73 |
| unrelated pairs sharing a junction | 0 | 0 | 0 |
| of the 73 pairs spliced alignment joins | 25 | 70 | 73 |
| loci with a nearest locus / nearest in the same group | 27 / 27 | 292 / 292 | 93 / 93 |
| folded share, mean over graphs | 0.0032 | 0.0034 | |

- J1 HOLDS (32 of 32 build). J2 HOLDS (270 of 270 in one group; 0 of 39,876 unrelated). J3 HOLDS (70 of 73, 0.959;
  my prediction 0.6-0.8 was too low). J4 HOLDS (0 lost). J5 HOLDS (292 of 292). J6 HOLDS (0.0034 v 0.0032).
- The graph now reaches 200 pairs beyond spliced alignment, all in one group; 91 of the 160 groups have a joined pair.
  Recall of same-group pairs 0.125 (HGNC groups hold complexes and families under 50 % identity; description).
- Where the validity comes from (looked for the favourable explanation): 300 protein links were written; 297 are
  same-group pairs, so most of J2 is the protein rule's doing, not the graph's. The junction condition adds the rest:
  the 3 links between unrelated genes (TOMM7-TTYH2, SLC25A33-TOMM7, C1orf210-MAP3K6: proteins of 55-110 residues,
  alignment scores 22-42; my rule has no score floor, the pipeline's protein stage has 80) share no junction. 42
  linked same-group pairs share none either (intron positions or boundary bases differ, e.g. OPRD1-OPRK1,
  GNAI-GNAZ). 15 pairs share a junction without a link of their own (through a third gene's codons or the DNA
  alignments, e.g. BMX-ITK), all in one group.
- Depth of the sharing: in a joined pair the other locus uses a median 0.50 of a locus' junctions (quartiles 0.33 /
  0.62); 25 pairs share exactly one.
- Missed of the 73: GNAI2-GNAZ (linked, no shared junction), PLXNA1-PLXNB1, PLXNB1-PLXNB2 (under 50 % identity).
- Other rules on the joined graph (description): the pair's aligned columns 272 pairs (71 of 73), `--by-column` 288
  (71 of 73), all in one group, no unrelated pair.
- Protein intron positions, same group, not joined, score >= 80 now 0.377 (the pairs with coincident introns moved
  into the graph); unrelated 0.025.
- Standing: PASS, a candidate. Protein alignments written codon by codon make the locus graph reach the older
  relatives (identity >= 50 %) with no unrelated pair and no extra folding. Limits: nothing under 50 % protein
  identity (alpha v beta globin stay apart), no help outside the coding part, noncoding copies get nothing; add the
  score floor 80 before any wider use. NOT tested: the pipeline's family graphs (their builder is unchanged), silent
  copies, reads. Not a default; the user's decision.

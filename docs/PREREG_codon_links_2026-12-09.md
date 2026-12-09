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

## Outcome

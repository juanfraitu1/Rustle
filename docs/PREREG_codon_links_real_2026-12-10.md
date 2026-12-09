# PREREG row 2274: do protein alignments (codon links) belong in the pipeline's family graphs? (2026-12-10)

## Current state
Registered after the code and its self-tests, the panel selection of part C, and one look at the design data (the
globin graph: proteins from open reading frames give the same 16 pairs as annotated coding sequences). No family
graph and no graph of part C was built with links before this file. Outcome: see the end of this file.

## Why
Row 2273: fed with BLOSUM62 protein alignments written codon by codon, the locus graph joins 270 same-group pairs (DNA
graph 25) and no unrelated pair, on curated human gene models with annotated coding sequences. User goal 2026-12-10:
decide whether this belongs in the pipeline's family graphs, with evidence from real assemblies; a bar that fails is
reported as failed; no rule is changed after looking.

## The rule
`bench/pan_graph/graph_names.py`: a protein per locus = the longest open reading frame (ATG to stop, >= 100 residues,
the pipeline's minimum) over the transcripts given; two loci are linked when their proteins align (Smith-Waterman,
BLOSUM62, 11 / 1) with score >= 80 (the protein stage's floor, added after row 2273's first run), identical residues
>= 0.5 of the aligned ones and aligned residues >= 0.35 of the shorter protein; the alignment is written base by base
at the codons' places as extra records for seqwish. `gene_graph.build` does this when `PAN_CODON_LINKS=1` (opt-in;
unset = as before). Loci without transcripts get no protein and no link. Junctions by position (the default).

## Part A: no annotation needed (goal criterion 2)
The 32 mixed graphs of row 2273 (160 HGNC groups + controls), proteins from the open reading frames of the curated
mRNAs (`build --orf-links`) against the annotated coding sequences with the score floor (`--codon-links`, rerun).
- A1: the open-reading-frame route joins >= 0.95 of the pairs the annotated route joins.
- A2: its joined pairs are in one HGNC group >= 0.90; A3: unrelated pairs joined <= 0.001.

## Part B: no harm on the family graphs (criterion 3)
The 47 six-ape family graphs of rows 2260-2265 rebuilt with `PAN_CODON_LINKS=1` (proteins from the assembled testis
transcripts), against the stored builds, junctions by position, scorer of row 2249. Hidden RefSeq models exist for 40
of the 47 (the 36 panel families + NPIP, GOLGA8, GOLGA6L, JMJD7-PLA2G4B).
- B1: unset, six families rebuilt (the first six of row 2265's panel) give byte-identical g2g / g2s tables.
- B2: silent copies, 40 families pooled: precision >= DNA graph - 0.02 and recall >= DNA graph.
- B3: nearest copy uses / carried, 47 pooled: >= DNA graph - 0.02.
- B4: folded share, 47 pooled over bases: <= DNA graph + 0.02.
This is a no-harm check: a silent copy has no transcript, so no protein and no link; taking its protein from the
annotation would feed the hidden models into the graph. Linked pairs and junction pairs added: description.

## Part C: gain on real data (criterion 4)
Human testis A119b, the pipeline's own gene-family table at today's defaults (`r2240_score_floor/a1.sim80.union`,
multi-copy family or protein family) and its final assembly (`r2104_family_transfer/a1/x.final.gtf`).
`bench/pan_graph/sample_graphs.py`: 60 families (md5 order of the member list) with 3-12 eligible units, at least one
outside every multi-copy locus, no gene of the graphs seen before: 251 member loci (209 protein-tier-only, 42 on a
multi-copy locus) + 251 matched control loci from families of one; twelve mixed graphs, built with and without
links, names and family membership not given to the build. Names (curated protein-coding gene with the most exon
overlap; 425 of 502 loci have one) are the truth only.
- C1: with links, pairs sharing a junction whose two loci have names are in one HGNC group >= 0.90.
- C2: unrelated pairs sharing a junction <= 0.001.
- C3 (stated, no bar): protein-tier-only relatives that gain a shared junction with a member of their pipeline family.
Pairs lost against the DNA graph, pairs with a control locus: description.

## Predictions (mine)
A1 holds at about 0.97 (proteins under 100 residues are dropped), A2, A3 hold. B1 holds. B2, B3 hold with changes
under 0.01. B4 uncertain: open reading frames inside transposable elements of assembled transcripts can link unrelated
places of a family's loci; I expect a rise under 0.02 but would not be surprised by more in one or two families. C1
holds at about 0.95; C2 holds; C3: 80-130 of the 209 gain one.

## Part D: silent older copies, step 0 only (criterion 5)
Can a protein be aligned to a locus without transcripts and give codon links with the right introns (HBB's protein
on HBD's bare locus)? Feasibility and one worked example; nothing built beyond that.

## Outcome

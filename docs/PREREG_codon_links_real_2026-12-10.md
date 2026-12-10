# PREREG row 2274: do protein alignments (codon links) belong in the pipeline's family graphs? (2026-12-10)

## Current state
Registered after the code and its self-tests, the panel selection of part C, and one look at the design data (the
globin graph: proteins from open reading frames give the same 16 pairs as annotated coding sequences). No family
graph and no graph of part C was built with links before this file. RUN 2026-12-10: A holds, B FAILS (two of
four bars), C holds, D feasible. Recommendation: opt-in, not a default, not for the multi-copy family graphs.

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
Run 2026-12-10 (job 4592293, 39 min on one node; workspace `r2274_codon_links_real`: `orf.txt`, `cmp_orf.txt`,
`score.{dna,links}.{truth,all}.txt`, `fold.tsv`, `sample.txt`, `step0_bare/bare.txt`).

### Part A: proteins from open reading frames (160-group panel, 32 graphs)
| | annotated coding sequence (floor 80) | open reading frames of the transcripts |
|---|---|---|
| protein links written | 297 | 289 |
| pairs sharing a junction | 270 | 263 |
| of them in one HGNC group | 270 | 263 |
| unrelated pairs sharing a junction | 0 of 39,876 | 0 of 39,876 |
| of the 73 pairs spliced alignment joins | 70 | 70 |

- A1 HOLDS: 263 of 270 (0.974; predicted about 0.97). The seven missing pairs have a protein under 100 residues
  (e.g. TMEM14A-TMEM14C, PDE6G-PDE6H, MAFG-MAFK). A2 HOLDS (263 of 263). A3 HOLDS (0 of 39,876).

### Part B: the 47 six-ape family graphs (no-harm check)
| pooled | DNA graph | with codon links |
|---|---|---|
| protein links (pairs of loci) | 0 | 44,768 |
| nearest copy: junctions used / carried (47 families) | 12,535 / 15,423 (0.813) | 5,960 / 7,657 (0.778) |
| silent copies against hidden RefSeq models (40 families): precision | 0.739 | 0.716 |
| silent copies: recall | 0.438 | 0.270 |
| silent copies with any carried junction (of 1,392) | 1,037 | 926 |
| folded share (92.6 Mb of loci) | 0.2444 | 0.2557 |

- B1 HOLDS: unset, the six rebuilt families give byte-identical g2g / g2s tables.
- B2 FAILS: precision -0.023 (bar -0.02), recall -0.168 (bar: not below).
- B3 FAILS: 0.778 v 0.813 (bar -0.02); the junctions carried to the nearest copy halve (15,423 to 7,657).
- B4 HOLDS pooled (+0.011); four families rise by more than 0.02 (GOLGA8, GOLGA6L, TBC1D3, LILR).
- My prediction (B2, B3 hold with changes under 0.01) was wrong. 32 of the 47 families carry fewer junctions, 15 the
  same, none more (largest losses GOLGA8 2,037 to 391, GOLGA6L 1,852 to 303, TBC1D3 1,396 to 570, NBPF 761 to 135).
- Cause (LILR, SSX, ANKRD20A, every lost case): the target copy now passes the graph base of the junction's end more
  than once, so the position rule cannot place the junction. The protein alignment and the DNA alignment of the same
  two copies disagree by one to three bases at gaps, or by one repeated domain (hundreds of bases), and seqwish joins
  both. In a multi-copy family every pair is already aligned as DNA, so the links add conflicts and no new pair.

### Part C: the sample's own gene families (human testis A119b, 60 families + controls, 12 graphs, 502 loci)
| | DNA graph | with codon links |
|---|---|---|
| pairs sharing a junction | 73 | 166 |
| of them with two names: in one HGNC group | 15 of 19 | 107 of 111 (0.964) |
| unrelated pairs sharing a junction | 0 of 7,111 | 0 of 7,111 |
| pairs of one pipeline family sharing a junction (of 496) | 72 | 165 |
| protein-tier-only relatives sharing a junction with a member of their family (of 209) | 4 | 100 |
| families with a joined pair (of 60) | | 42 |
| folded share, mean over graphs | 0.0028 | 0.0030 |

- C1 HOLDS (0.964; predicted about 0.95). The four pairs outside one group are all ROPN1-ROPN1B (paralogs that HGNC
  does not group; already joined by the DNA graph). C2 HOLDS (0 of 7,111). C3: 96 relatives gain a shared junction
  (predicted 80-130), none loses one; no pair is lost. Examples: alcohol dehydrogenases, cyclophilins, CLK kinases,
  EHD1-4, mitochondrial carriers, HSP70s, fringe genes.
- One joined pair with a control locus, in both arms: two loci of the table on one gene (PRIMA1), not a false join.
- Limits: the pair-level measure (a junction in common) does not see the loss part B measures junction by junction;
  77 of the 502 loci have no curated name and take no part in C1 / C2; one sample.

### Part D: a protein on a locus without transcripts (step 0, design data: the 13 globin loci)
miniprot 0.18 (installed for this, `~/.pixi/bin/miniprot`), the protein of one locus (open reading frame of its
transcripts) against another locus as bare sequence, default settings (`step0_bare/bare.py`).
- Feasible for close relatives: 29 of the 156 ordered pairs give an alignment (within the alpha and within the beta
  cluster; none between the clusters or to MB / CYGB / NGB); 52 of the 55 introns placed are the target's annotated
  coding introns; 26 of 29 pairs have every intron right (the three others are onto HBM: one intron placed, not at
  either of the two of HBM's open reading frame).
- Worked example: HBB's protein places both introns of HBD exactly (2142-2270, 2493-3391 on the locus). Written as
  codon links into a graph of HBB (with transcripts) and HBD (none), the position rule carries the second intron to
  HBD and not the first (DNA graph: neither): at the first, the base after the intron differs (AGG v AGA) and seqwish
  joins identical bases only.
- Read: the introns come from the protein aligner, exactly; the graph adds nothing to them and loses one. For silent
  older copies the direct product (introns from the protein alignment) is the better route. Nothing built.

### Recommendation (for the user to decide)
- Keep codon links OPT-IN (`PAN_CODON_LINKS=1`); not a default.
- Do not use them in the multi-copy family graphs (stages `famrows` / `graphcmp`, row 2087 graphs): they halve the
  junctions carried there.
- Their use is a graph of a gene family's protein-tier relatives (loci the DNA graph leaves apart): 4 to 100 of 209
  relatives share a junction with their family, names hold, no unrelated pair.
- Untested ideas that need a word first: links only between pairs the DNA alignment leaves unaligned (would remove
  the cause found in part B); introns for silent copies straight from the protein-on-locus alignment (part D).

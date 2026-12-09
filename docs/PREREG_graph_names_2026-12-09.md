# PREREG row 2270: do graphs of loci recover gene names? (`bench/pan_graph/graph_names.py`) (2026-12-09)

## Current state
Registered after the tool, its self-test and the panel selection (no graph built, no pair looked at). Outcome: see the
end of this file.

## Why
User 2026-12-09: "what else can we do to affirm that we can model copies as loci and compare them as comparing graphs,
for example take a globin and find another globin and show that their graphs are similar because their names are also
similar"; then "can we do all 4" (names from graphs, the globins as the worked example, a calibration on single-copy
genes, a negative control). Rows 2260-2265 showed what a family graph keeps; this row asks whether comparing loci as
graphs says something true about genes whose relation is known from outside.

## Data and method (docstring of the tool)
- Truth from outside the method: HGNC gene groups (`hgnc_complete_set.txt`). "Same" = two genes share a group. HGNC
  groups also hold functional groups (complexes), so RECALL against them is a description, never a bar. "Unrelated" =
  no shared group, different name stem, not an Ensembl paralog pair.
- Panel (`r2270_graph_names/panel.tsv`, fixed before any graph): 40 groups with 3-12 eligible members in md5 order of
  the group id, no gene of the 47 graphs seen in rows 2260-2265; 232 member genes, one matched control gene each (232);
  eight batches of five groups + controls, each batch ONE graph of human loci (CHM13, curated RefSeq mRNAs as
  transcripts), names not used. Eligible gene: protein-coding, one contig and strand, span <= 100 kb, >= 2 introns.
- Batch `globin` (chosen example, outside the panel claims): the ten hemoglobin subunit genes, MB, NGB, CYGB + controls.
- A pair is JOINED by the graph when one locus uses at least one junction of the other (junctions by position, the
  default of row 2269). Control: the same from direct spliced alignment of one locus' transcripts to the other locus.
- Protein level: longest coding sequences aligned (Smith-Waterman, BLOSUM62); an intron of a coincides when b has an
  intron of the same phase within one codon of the aligned residue.
- Calibration: the 232 control genes as ortholog groups of six apes (`gene_graph.py`, the assembled testis transcripts
  of row 2087 as evidence, the same evidence as the copies' 0.816), nearest-species use of carried junctions.

## Claims
Panel (under 20 joined pairs or 20 loci with a nearest = "not judgeable", count given):
- N1: of the loci with a nearest locus in the graph (most junctions in common), the nearest is in the same group >= 0.90.
- N2: of the pairs the graph joins, the two genes share a group >= 0.90.
- N3: the graph's share of N2 is not below direct alignment's - 0.02 (recall of both: description).
- N4: unrelated pairs joined by the graph <= 0.001. (Unrelated pairs sharing graph bases at all: description.)
- P1: same-group pairs NOT joined by the graph whose proteins align with score >= 80: introns coincident / introns
  inside the alignment >= 0.50; unrelated pairs <= 0.10.
Globins:
- G1: the DNA graph joins no alpha-like (HBA1, HBA2, HBZ, HBM, HBQ1) with a beta-like gene (HBB, HBD, HBG1, HBG2, HBE1).
- G2: in every pair of the ten hemoglobin subunit genes, every intron inside the protein alignment coincides.
Calibration:
- C1: single-copy orthologs: the nearest species uses >= 0.866 of the carried junctions (the copies' 0.816 + 0.05).

## Predictions (mine)
N1, N2 hold on few pairs (the groups are mostly old families; I expect 20-60 joined pairs, recall 0.05-0.15, and a
real chance of "not judgeable"). N3 holds; direct alignment joins more pairs. N4 holds with 0 joined; 0.3-0.7 of
unrelated pairs share some graph base (repeats in introns), almost none over 0.05. P1: related 0.6-0.8, unrelated
about 0.03. G1 holds; the DNA graph joins HBA1-HBA2, HBG1-HBG2, HBB-HBD and little else. G2 holds. C1 holds at about 0.92.

## Outcome

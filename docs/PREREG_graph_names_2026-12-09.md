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
Run 2026-12-09 (jobs 4591945 + 4591993; the first job's builds stopped at the protein step on a Python without
parasail, a job fault, rerun unchanged). Workspace `r2270_graph_names`: `score.txt`, `pairs.tsv`, `orth.txt`.

| panel: 438 loci, 650 same-group pairs, 11,414 unrelated pairs | DNA graph | direct spliced alignment |
|---|---|---|
| pairs joined (a junction in common) | 1 | 9 |
| of them in one HGNC group | 1 | 9 |
| unrelated pairs joined | 0 | 0 |
| loci with a nearest locus / nearest in the same group | 2 / 2 | 14 / 14 |

- N1, N2, N3: NOT JUDGEABLE (1 joined pair; the bar needs 20). The one pair, ANG - RNASE4, is two genes that share a
  first exon at one locus, not two copies. My prediction of 20-60 joined pairs was wrong: hash-chosen HGNC groups are
  old families and complexes, and the graph's aligner (minimap2 asm20) joins none of them.
- N4 HOLDS: 0 of 11,414 unrelated pairs share a junction. 1,282 (0.112) share some graph base (repeats), 22 (0.002)
  more than 0.05 of their bases: bases are shared through repeats, junctions never.
- P1 HOLDS: same-group pairs the DNA graph does not join, protein score >= 80 (268 pairs): 2,044 of 3,284 introns
  inside the alignment coincide (0.622); unrelated pairs 374 of 17,558 (0.021). Same group but score < 80 (381 pairs,
  mostly complexes): 0.042, as unrelated.
- G1 HOLDS, G2 HOLDS: no alpha-beta pair is joined in DNA; in all 90 ordered pairs of the ten hemoglobin genes both
  introns coincide in the protein alignment, and MB and CYGB keep both against every hemoglobin gene (NGB 1-2 of 2-3).
  The DNA graph joins only HBA1-HBA2 and HBG1-HBG2. HBB-HBD is NOT joined by the graph (0.09 of bases shared, no
  junction), my prediction was wrong; direct spliced alignment joins it and 11 pairs in all (HBB with HBD / HBE1 /
  HBG1 / HBG2, HBZ with HBA1 / HBA2), all globins. Unrelated pairs of the globin batch by protein: 38 of 202 (0.188),
  above the panel's 0.021 (short proteins, few introns; outside the claims).
- C1 FAILS: 191 ortholog groups with two or more spliced species (21 of 232 genes skipped: symbol not on one contig
  and strand in all six), nearest species uses 8,472 of 10,241 carried junctions (0.827; bar 0.866, my prediction
  0.92). Post hoc split, description: where the other species shows about as many junctions 0.908, more 0.937, fewer
  (< 0.8 x) 0.559; 0.985 of a species' junctions are carried to the nearest species. So the sites are there and the
  shortfall is which isoforms each testis sample shows; the copies' 0.816 is not below what orthologs give with this
  evidence.
- Reading. (1) What the graph joins is right: no unrelated pair in 11,671, every joined pair in one group. (2) The DNA
  graph compares RECENT copies only; it is less sensitive than spliced alignment of transcripts (1 v 9, 2 v 11 pairs)
  because asm20 does not align short exons at 90-93% identity (HBB-HBD). (3) Older relatives are comparable at the
  protein level: intron positions coincide 0.62 v 0.02. (4) "Splice alike" figures are bounded by the evidence at
  about 0.83-0.91 even for orthologs. Not tried: a more sensitive aligner for the graph (an option for the user;
  rows 2260 / 2221 closed seqwish and abPOA settings, not the minimap2 preset).

## Follow-up, step 0 (row 2271, 2026-12-09; user: "lets try a more sensitive setting for the graphs"): CLOSED before a test
Design data only (the globin graph of this row), workspace `r2271_graph_aligner/step0`; a trial switch for minimap2
options in `gene_graph.build` was added for it and removed again.

| minimap2 options after `-x asm20` | hemoglobin pairs sharing a junction | unrelated pairs sharing bases (of 257) | over 0.05 of bases | folded |
|---|---|---|---|---|
| none (today) | HBA1-HBA2, HBG1-HBG2 | 0 | 0 | 0.003 |
| `-s 50` | the same two | 123 | 57 | 0.083 |
| `-k 15 -s 50` | the same two | 163 | 56 | 0.097 |
| `-k 13 -w 7 -s 40` | the same two | 163 | 1 | 0.105 |
| `-k 11 -w 5 -s 30` | + HBB-HBD | 163 | 1 | 0.119 |

- Looser settings add repeat-driven sharing between unrelated genes and folding, and no junction (one pair at the
  loosest). `--near-ends` changes nothing here.
- Cause, read on HBB-HBD: exon 1, intron 1 and exon 2 ARE aligned already with asm20, and both donors of HBB lie on
  HBD's donors. The acceptor of intron 1 does not, because the first bases of exon 2 differ (HBB `GCTGCT`, HBD
  `ATTACT`): seqwish joins only IDENTICAL aligned bases, so an aligned but substituted boundary base is not one graph
  base, and one base inward differs too. Exon 3 is not reached by any setting but the loosest.
- So this is not an aligner setting. The graph keeps identical bases; aligned columns with a substitution are in
  `loci.paf` beside it, not in the graph (row 2260's "boundary-base substitutions", more frequent the older the copy).
  A junction rule for older copies would have to carry positions through the alignment columns, which is what direct
  alignment does. Not built; the user's decision.

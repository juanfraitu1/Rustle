# Pre-registration, row 2249: one copy's splice graph laid on another copy of its family (2026-12-09)

User goal of 2026-12-09: "polish the machinery in the pipeline to be able to compare graphs to graphs and graphs to
sequences ... use any of the apes' annotations ... prove that loci that belong to the same family have similar graphs
(probably similar isoforms in different loci); or ... find other nonexpressed family members".
Workspace `r2249_graph_compare`. Written before any number below was computed.

## What exists and what is new
- Exists: `bench/pan_graph/gene_graph.py` (`build`: each copy's locus a path of one seqwish graph, its assembled
  transcripts as paths), `family_splicing.py` (row 2087: `similarity` of two copies, lineage question, seven families).
- Closed, not redone here: aligning reads or the genome to a graph (rows 1649, 1945, 2103, 2198, 2200), graph as
  family boundary (2036, 2037, 2226), abPOA (2221). The graph stays a coordinate system; nothing is aligned to it.
- New: `bench/pan_graph/graph_compare.py`, one tool on any `gene_graph.build` directory:
  - `g2g`: every ordered pair of spliced copies: junctions and whole intron chains of A whose sites B has, and how
    many of those B uses.
  - `g2s`: A's junctions and chains written in B's own coordinates through the shared nodes (graph to sequence, no
    aligner), for every copy B, spliced or not; splice motif read from B's sequence; a GTF of the carried models.
- Nearest copy = the spliced copy sharing the largest share of graph bases with B (shared node bases / shorter
  locus). Taken from the graph itself so the tool needs no other table.

## Data
Development (graphs exist, families seen in row 2087, these measures never computed): CT47A, XAGE, LRPAP1, MAPKBP1,
SPTBN5, SPATA31, TBC1D3; six apes, testis; copies = RefSeq genes found by sequence (row 2082).
Confirmation (no graph was ever built; the splicing test was never run on them): NPIP, GOLGA8, GOLGA6L,
JMJD7-PLA2G4B (152 - 358 copies). One Slurm job, 1 h 30 limit; a family not built in time = not runnable, reported so.
Evidence = each sample's assembled transcripts (`evidence.gtf`). Hidden truth for `g2s` = the species' own RefSeq
exon structure at the copy (only the gene's extent is used to place the locus).

## Claims (confirmation set decides; development numbers are reported beside it)
A spliced copy = at least one assembled junction. A silent copy = none.
- **S1, same family, similar graphs.** Pooled over spliced copies: of the junctions a copy uses whose site its nearest
  spliced copy has, the nearest copy uses >= 0.60. Also >= 0.50 in at least 3 of the 4 confirmation families.
- **S2, similarity follows sequence.** The share of S1 is higher towards the nearest spliced copy than the mean
  towards the family's other spliced copies in more copies than the reverse (two-sided sign test, p < 0.05, pooled).
- **T1, graph to sequence on silent copies.** Silent copies with a spliced RefSeq model: junctions carried from the
  nearest spliced copy have precision >= 0.60 and recall >= 0.50 against the RefSeq junctions of that copy (pooled,
  exact coordinates).
- **T2, the graph against plain alignment.** Same copies, the nearest copy's transcripts aligned to the silent locus
  with `minimap2 -x splice`: the graph arm is within 0.02 of it on precision and on recall (not worse).
- Description only: whole intron chains (carried chain equals a RefSeq chain), the majority rule (a junction used by
  at least half of the spliced copies that have its site), canonical motif share of carried junctions, the same
  numbers on spliced copies against their own assembled junctions.

## My predictions
S1 holds (about 0.7). S2 holds. T1: precision holds, recall is the weak one (testis shows part of a gene's isoforms).
T2: a tie; the graph adds convenience (one coordinate system, no aligner run per pair), not accuracy, as in row 2103.

## Limits stated now
- RefSeq models of silent ape copies are partly built from similarity to other copies; agreement with them is
  not independent proof that the copy is spliced that way. CAT models are projected from human and are not used.
- "Silent" = no assembled transcript whole inside the locus in one testis sample.
- Copies come from the annotation; an unannotated copy is not in the test. The copy table's candidate rows are a
  later step and only if T1 holds.
- Junctions whose node occurs twice on a locus path (tandem repeat inside a gene) are not carried; counted.

## Result (2026-12-09; jobs 4581501 development, 4581504 confirmation, 22 min, all four families built)
Tables: `r2249_graph_compare/score.{dev,conf}.txt`; per family `{dev,conf}/FAMILY/{g2g.tsv,g2s.tsv,g2s.gtf}`.

| | development, 7 families | confirmation, 4 unseen families |
|---|---|---|
| spliced / silent copies (silent with a spliced RefSeq model) | 194 / 101 (98) | 552 / 384 (257) |
| S1: nearest spliced copy uses the junction | 1766 / 2294 = 0.770 | 4421 / 5382 = **0.821** (NPIP 0.761, GOLGA8 0.854, GOLGA6L 0.832, JMJD7-PLA2G4B 0.767) |
| S2: higher to the nearest / lower / equal | 137 / 34 / 15 | **409 / 76 / 2**, p = 3e-56 |
| T1 graph: precision / recall on silent copies | 0.811 / 0.530 | **0.741 / 0.312** |
| T2 plain spliced alignment: precision / recall | 0.793 / 0.554 | **0.530 / 0.528** |
| majority rule (description) | 0.911 / 0.547 | 0.778 / 0.346 |
| carried junctions with a GT/GC..AG motif | 1053 / 1066 | 649 / 656 |
| carried chains equal to a RefSeq chain / carried / RefSeq chains | 14 / 95 / 126 | 8 / 62 / 446 |
| spliced copies against their own junctions, graph: precision / recall | 0.769 / 0.750 | 0.818 / 0.743 |
| same, plain alignment | 0.679 / 0.749 | 0.584 / 0.758 |

- **S1 HOLDS** (0.821, bar 0.60; all four families above 0.50). **S2 HOLDS.** Copies of one family splice alike, and
  the nearer the copy the more alike.
- **T1 FAILS on recall** (0.312, bar 0.50); precision holds (0.741). Only 92 of the 257 silent copies with a model
  receive any junction: the nearest spliced copy often lacks the site nodes (JMJD7-PLA2G4B: recall 0.115 on 155
  copies).
- **T2 FAILS** as registered (recall 0.216 below plain alignment). The two arms differ in kind, which I did not
  predict: the graph arm is more precise (+0.21), plain alignment reaches more junctions. My prediction "a tie" was
  wrong on the unseen families; it was about right on the development set.
- Whole chains almost never equal a RefSeq chain (8 of 62 carried): the junction is the unit that carries, not the
  isoform.

Not checked: whether the RefSeq models of silent copies are right (see limits); other tissues; why the nearest
copy lacks the sites in JMJD7-PLA2G4B (a multi-gene unit: the nearest spliced copy may be another gene of the unit);
carrying from several copies at once beyond the majority rule; unannotated copies.

## In the pipeline (2026-12-09, description; no claim)
- `graph_compare.py stage PREFIX.fam GENOME ASSEMBLY.gtf OUT_DIR [--extra LOCI.tsv]`: both comparisons on every
  family of a `families` output, no annotation. Driver: opt-in stage `graphcmp` (named only, never part of `all`) ->
  `PREFIX.fam.graphcmp/{FAMILY/{graph.gfa,g2g.tsv,g2s.tsv,g2s.genome.gtf},summary.tsv}`. Test
  `graphcmp_needs_the_copies_table_and_an_assembly`; whole `cargo test` + pytest clean (job 4581653).
- `gene_graph.build` aligns the locus pairs in a thread pool (same PAF order); `gene_graph.frame` split out of `locus`.
- Six testis runs of row 2087, every stage family of 2 - 200 copies (job 4581646, 57 min in all; `stage/TAG/`).
  Copies here are assembled loci, so "silent" = a copy whose transcripts have no intron:

| sample | family graphs | spliced copies | nearest copy uses / carried | silent copies receiving junctions |
|---|---|---|---|---|
| human A119b | 1155 (2 above 200 copies, skipped) | 2849 | 8441 / 11387 = 0.741 | 453 of 1094 |
| gorilla | 467 | 1297 | 6240 / 7577 = 0.824 | 64 of 92 |
| chimpanzee | 384 | 1109 | 4086 / 5039 = 0.811 | 79 of 121 |
| bonobo | 387 | 1221 | 5638 / 6561 = 0.859 | 68 of 124 |
| Sumatran orangutan | 720 (1 skipped) | 2100 | 6950 / 8926 = 0.779 | 358 of 879 |
| Bornean orangutan | 607 | 1673 | 4844 / 6347 = 0.763 | 245 of 765 |

  The share of row S1 is 0.74 - 0.86 on stage families of every sample, with no annotation involved.
- Not done: the junctions carried to these silent copies were not judged (no hidden truth was set for stage
  families); `--extra` ran in no test beyond the option being read; families above 200 copies.

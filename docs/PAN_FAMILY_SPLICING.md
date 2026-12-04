# Family copies across six apes: copy ages and splicing by lineage

## Current state
(2026-12-04) Row 2103 (the family graph aligned back to the genome against single sequences,
`PREREG_graph_places_2026-12-04.md`) was run: the graph finds no member that single
sequences miss (found of 295 hidden members: isoforms 280, loci 289, graph 262; 0 found by the graph alone).

(2026-12-03) PARKED by the user after rows 2082 and 2087. A panel result, not a genome-wide one. Scripts, both
pre-registrations and this file are uncommitted.

**Question.** For the known multi-copy families: when did each copy arise on the ape tree, does it have a transcript,
and does a copy splice like its counterpart in another species (its lineage) or like the other copies of that species?
This is the pan-transcriptome reading of the family work: the same families, copy by copy, in six apes, on one
variation graph per family. The graph is a coordinate system; no read is aligned to it.

**Data.** Human A119b (CHM13), gorilla OR6737, chimpanzee, bonobo, Sumatran and Bornean orangutan; testis, one
individual each (human has 8-20 x the reads of the others). RefSeq annotations (human: the Liftoff projection).
Six uniform pipeline runs (assemble + families + o2, no SEDEF BED): workspace `r2087_pan_family_splicing/TAG/g.*`;
`evidence.gtf` = `g.o2.gtf` without the transcripts labelled `homology_only`.

## What was built (`bench/pan_graph/`, each with `--selftest`)
| script | does |
|---|---|
| `copy_age.py` | members of a family in six annotations BY SEQUENCE (ape copies are `LOC` genes: symbols find nothing); class of each copy from its nearest copy in its own and in every other species: `single`, `specific` (younger than every split), `shared` (older than the split from the species listed), `unresolved`; assembled transcripts per copy |
| `family_splicing.py` | one graph per family (`gene_graph.build`): every copy's locus a path, its evidence transcripts paths on it, a junction = a graph edge; junction similarity of two copies over the junctions whose site both have |
| `lineage_junctions.py` | lineages by reciprocal nearest copies; the junctions a lineage uses in >= 2 species where another spliced copy of the same species has the site unused, with intron coordinates |

## Results
**Row 2082, copy ages** (`docs/PREREG_copy_age_2026-12-03.md`; 11 families + 6 single-copy controls).
- First run FAILED the control gate (4 of 6): one multiple alignment of the longest transcripts mixes isoforms.
  Amendment 1 (pairwise distance): controls 5 of 6 follow the species tree, the four known gorilla expansions are
  `specific` in gorilla (4 of 4).
- Human copies `specific`: TBC1D3 9 of 12, NPIP 24 of 27, GOLGA8 28 of 33 (the last two against my prediction).
  Unresolved 15% of 1,223 multi-copy members.
- MAPKBP1, SPTBN5 and JMJD7-PLA2G4B (Yoo 2025's gorilla expansions) are multi-copy in chimpanzee and bonobo too.

**Row 2087, splicing by lineage** (`docs/PREREG_pan_family_splicing_2026-12-03.md`; seven families of <= 100 copies:
CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3).
- Graph gate: 2,536 of 2,638 used junctions (0.961) have their site on the same nodes in the nearest spliced copy.
- P1 HOLDS: a copy is more similar in splicing to its nearest copy in another species than to that species' other
  copies in 424 of 664 comparisons with a difference (0.639; 58 equal). TBC1D3 232 / 146, SPATA31 141 / 63,
  SPTBN5 24 / 4, MAPKBP1 18 / 15, CT47A 8 / 8, LRPAP1 1 / 4. Post hoc, one vote per copy: 111 / 36.
- Transcript at `specific` copies 0.78, at `shared` + `single` 0.87 (seven human mainstays).
- Junction list (`graphs/lineage_junctions.tsv`): TBC1D3 55 of 221 junctions (26 beyond an orangutan pair),
  SPATA31 17 of 80 (9). Candidates to show after a look in a browser: the main TBC1D3 lineage in six species
  (human chr17:38911551-38912978), the SPATA31C1 lineage in five (human chr9:100068714-100073253), USP6 in six
  (human chr17:5023460-5023736).

## What may and may not be said
- "On a panel of seven families": two families (TBC1D3, SPATA31) give 582 of the 664 comparisons.
- The sequence-defined TBC1D3 family contains USP6 (one copy per species). Without USP6 the TBC1D3 share is 0.61.
- `specific` is a different age in each species (orangutan: younger than the Sumatran - Bornean split); do not
  compare shares of `specific` between species. Two orangutans satisfy ">= 2 species" trivially.
- Nearest copy = ortholog, no reconciliation; gene conversion makes old copies look young (unchecked).
- Junction use is binary, one individual and one tissue per species; annotated copies only.
- CT47A's graph is smaller than one locus: tandem units inside a locus fold onto each other.
- Intron coordinates of the list are not checked by eye.

## Rerun
Workspace `r2087_pan_family_splicing`: `labels.sbatch TAG` (human 2 h 20, others 20-33 min), then `splicing.sbatch`
(copy ages 3 min, seven graphs 12 min), then
`lineage_junctions.py species.tsv age graphs TBC1D3,SPATA31 > graphs/lineage_junctions.tsv`.
A new family list: edit `families.tsv` (family, seed species, regex on symbol or description).

## When resumed
1. Two examples in IGV with the reads of two species each (visualization-workflow).
2. The four big families (NPIP, GOLGA8, GOLGA6L, JMJD7-PLA2G4B): the pairwise step of the graph is quadratic.
3. Gene conversion check and a real reconciliation before a branch is quoted for a copy; copies the annotation
   lacks (seeds aligned to the genomes).

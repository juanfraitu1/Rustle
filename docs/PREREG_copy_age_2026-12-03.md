# PREREG row 2082: age of every family copy on the ape tree, and its transcript (2026-12-03)

User, 2026-12-03: "what could help us further the objectives but also include a bit more pan-transcriptomic analysis
... use them with a speciation model?" -> agreed plan: date every family copy on the ape tree, then ask whether
expression follows the species or the copy. Written before any result of the panel was seen.

## What is run
`bench/pan_graph/copy_age.py` (self-test passes; snapshot in the workspace `r2082_copy_age/snap/`), six apes
(HSA CHM13, GGO, PTR, PPA, PPY, PAB; genomes, RefSeq annotations and testis assemblies of `pan_graph_2026-11-26/species.asm.tsv`).
- Members by sequence, not by name: the longest transcript of every annotated gene aligned to the seed transcripts
  (minimap2 asm20), member = one alignment >= 0.5 of the shorter sequence and >= 500 bases.
- Distance = differences / shared columns of one mafft alignment of the members (>= 300 columns).
- Class per copy: `single`; `specific` (its nearest same-species copy is nearer than the nearest copy of every other
  species by >= 2 differences); `shared` (a copy of another species is nearer by >= 2 differences); `unresolved`.
- `asm_tx`: assembled transcripts sharing an intron with the annotated gene (primary alignments; not proof that the
  copy is expressed).

Panel (17, `r2082_copy_age/families.tsv`): the seven human mainstays (NPIP, TBC1D3, GOLGA8, GOLGA6L, CT47A, XAGE,
SPATA31; seeds = human genes), the four gorilla mainstays of Yoo 2025 (LRPAP1, MAPKBP1, JMJD7-PLA2G4B, SPTBN5; seeds =
gorilla genes), six single-copy controls (BRCA2, TP53, CFTR, FOXP2, MLH1, SOX9).

## Gates (the construction)
- G0: every family has >= 1 seed and the job ends within 1 h 30.
- C1 (single-copy controls): in >= 5 of 6 control genes every species has exactly one member, human's nearest
  other-species copy is chimpanzee or bonobo, and Sumatran orangutan's is Bornean orangutan.
- C2 (known gorilla expansions): in >= 3 of 4 gorilla mainstays gorilla has more members than human and at least half
  of gorilla's members are `specific`.
If C1 or C2 fails the classes are not read as ages; the failure is reported with its cause.

## Description (no pass / fail)
- D1: copies per family, species and class. Predicted: TBC1D3 human copies mostly `specific`; NPIP and GOLGA8 mostly
  `shared` or `unresolved` in human, chimpanzee, bonobo and gorilla; >= 20% of all multi-copy members `unresolved`.
- D2: share of copies with `asm_tx` >= 1 by class, pooled over the eleven families. Predicted: `specific` copies
  have a transcript less often than `shared` + `single` ones, by >= 10 points.

## Limits stated beforehand
Nearest-neighbour rule on transcript sequence: no tree, no reconciliation; gene conversion makes old copies look
young. Annotated genes only (a copy the annotation lacks is not seen); the human annotation is a Liftoff projection.
One individual and one tissue per species; `asm_tx` comes from primary alignments, so among near-identical copies it
is subject to the aligner's tie-breaking (the `o2` labels exist for human and gorilla only and are not used here).
A hand-picked panel: nothing here is a genome-wide statement.

## Result of the first run (job 4537544, `out/`, 55 min)
C1 FAILS: 4 of 6 controls. BRCA2 and MLH1 fail on the orangutan side (Sumatran - Bornean BRCA2 distance 0.134):
the longest transcripts are different isoforms and one multiple alignment puts unrelated parts in one column.
C2 holds in 4 of 4, but under a distance C1 shows to be wrong, so no class of this run is read as an age.

## Amendment 1 (2026-12-03, written after the first run, before the second)
Only the distance changes: gap-compressed divergence (`de`) of the longest pairwise alignment of two members
(minimap2 asm20, >= 300 matching columns) in place of the multiple alignment. Members, classes, gates C1 / C2 and
descriptions D1 / D2 are unchanged. Seen before writing this: the pairwise distances of BRCA2, MLH1 and FOXP2 only
(controls). Second run in `out2/`.

## Result of the second run (Amendment 1; job 4537589, `out2/`, 3 min)
- G0 holds. C1 PASSES, 5 of 6 (TP53: human's nearest is gorilla, 0.0058 against 0.0060 / 0.0062). C2 PASSES, 4 of 4
  (gorilla `specific`: LRPAP1 12 of 14, MAPKBP1 9 of 10, JMJD7-PLA2G4B 122 of 153, SPTBN5 8 of 10; human 1, 1, 11, 1).
- D1: TBC1D3 human 9 of 12 `specific` (as predicted). NPIP human 24 of 27 and GOLGA8 human 28 of 33 `specific`
  (prediction WRONG: mostly shared / unresolved expected). `unresolved` 188 of 1,223 multi-copy members = 15%
  (prediction WRONG: >= 20%). Not predicted: MAPKBP1, SPTBN5 and JMJD7-PLA2G4B are multi-copy in chimpanzee and bonobo
  too (11 / 6, 13 / 10, 102 / 84 members), single or few in human and the orangutans.
- D2: transcript at `specific` copies 347 of 667 (0.52), at `shared` + `single` 245 of 376 (0.65): the predicted
  13-point gap is there over the eleven families, but it comes from the four gorilla mainstays (their African-ape
  copies are mostly silent: SPTBN5 0 of 30 multi-copy members). On the seven human mainstays 310 of 401 (0.77) against
  225 of 280 (0.80): no difference.
- Reading limit found: `specific` is not one age. For an orangutan it means younger than the Sumatran - Bornean
  split, for human younger than the human - Pan split, so shares of `specific` are not comparable between species.

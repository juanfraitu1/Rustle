# How gene families, segmental duplications and duplicons fit together (2026-12-05)

User /goal: "determine how to fit nicely the definitions of gene families, segmental duplications and individual
duplicons as graphs or other nesting units". This document is the determination. It builds on the terminology note
of 2026-10-07 and the opt-in hierarchy of 2026-10-09 (`mcl_families --emit-hierarchy`, `src/family_hierarchy.rs`;
archive `docs/archive/2026-11/LEDGER_O1.md:2850`, `LEDGER_GENERAL.md:432`) and on the unit graph + copy table of
rows 2107 - 2130. New here: one description run on the stored hierarchy table (section 2). Nothing was changed in
any stage.

## 1. Answer
**They do not nest as a tree, and no choice of thresholds makes them.** Families live on the GENE axis, SDs and
duplicons on the SEQUENCE axis; the two axes cross. What fits all three is **one graph of duplicon nodes on which
every other object is a path or a set of paths**, with a table (copies x genes) as its flat view.

| object | axis | in the graph | in the table | kind |
|---|---|---|---|---|
| **duplicon** | sequence | a NODE (one ancestral piece of sequence) | a column atom | partition of duplicated sequence |
| **SD block** (a place) | sequence | a WALK through nodes at one genome place | a ROW | places; SD pair = two walks sharing a run |
| **member locus** (a gene copy) | gene | the part of a walk under its exons = its duplicon string | a CELL (row x gene) | |
| **gene family** | gene | a SET of member walks that share at least half of their exon nodes | a COLUMN (one gene of the unit) | PARTITION of loci (the stage decides it) |
| **unit** | both | a run of nodes that recurs across places and carries members of >= 2 families | the column SET of one table | cover |
| **expansion** | both | the places carrying one unit (one maximal signature), labelled by lineage | a row CLADE | cover; needs an outgroup |
| **fusion locus** | gene | a member walk through nodes owned by two families | a cell spanning two columns | relation between two families |
| **superfamily** | gene | connected component of the family graph before MCL | several columns | partition above the family |

Rules that hold:
- Only two relations are strict nestings: member ⊂ family ⊂ superfamily (by construction) and duplicon ⊂ SD block
  (a block is made of duplicons). Everything else is an INCIDENCE (many to many) and must be stored as one.
- The family stays a partition and is decided on the gene axis (shared exons). SD, duplicon, unit and expansion
  ANNOTATE it and never decide membership (rows 676, 677, 817, 818, 997: every attempt failed).
- The link between the axes is one small relation: member x duplicon (which nodes lie under which exons). Units,
  expansions and fusion loci are all read from it.

## 2. Why not a tree: measured (description; `bench/pan_graph/nesting_check.py` on
`docs/hierarchy_results/ours.hierarchy.members.tsv`: CHM13 v1.0, 1,709 members, 380 families, DupMasker + SEDEF)
| if the levels nested, then ... | measured |
|---|---|
| a gene would be one duplicon, or a duplicon one gene | 855 of 1,709 members carry two or more duplicons (median 2, up to 21); 25 carry none |
| a duplicon would stay inside one family | of 800 duplicons carried by >= 2 members, 313 (39%) are in two or more families |
| a family would sit in one SD block | 47 of 380 families do; 181 sit in two blocks, 152 in three or more |
| an SD block would hold one family | 130 of 322 blocks do; 192 hold two or more (132 hold three or more) |
| "shares a duplicon" would define the family | direct sharing covers 0.909 of family pairs but only 0.758 of sharing pairs are one family (0.834 one superfamily); chained, the components reach 140 members and 0.332 |
| co-duplicated genes would be rare | 196 pairs of families occur together in >= 3 SD blocks (118 families); 1,189 pairs in >= 2 |
| a member would belong to one expansion | 112 members are shared fragments of several; 319 fusion loci, 156 foreign-only members |

Already known and consistent (2026-10-09): SEDEF pairs chain 93.5% of members into one component, and direct
member-to-member SD links still chain 89.6%: "the SD" cannot be a container. Soto's families sit at the expansion
level (215 of 400 identical to one expansion), inside our families for 78%, inside superfamilies for 87%.
Rows 739 / 740: nested duplicon levels are real (DAZ: 2 copies share 69.7 kb, 4 share 61.3 kb) and "the largest
level that still carries the transcribed exons" selects the family there once fragments are grown to whole loci.

## 3. What each object is built from today
| object | built by | output | status |
|---|---|---|---|
| family, superfamily | `families` stage (minimap2 of locus spans, exon sharing, MCL) | `PREFIX.fam.copies.tsv`, `.fam.clusters.tsv` | default |
| SD block, SD pair | SEDEF track, or driver stage `sd` (sedef-rs) | BED | external track is the source; own SDs not adopted (V1) |
| duplicon | DupMasker (human only) | BED | own duplicon units not adopted (rows 1263, 1280) |
| member x duplicon, expansion, fusion locus | `mcl_families --emit-hierarchy` | `.hierarchy.{members,nodes,edges}.tsv` | opt-in, annotation only |
| unit graph, copy x gene table | `bench/pan_graph/blocks_units.py` (`unitrows`, `famrows`) | per-unit graph and table | kept by the user 2026-12-04; `famrows` default keeping rule of row 2121 |

The two December products are the graph and the table of section 1 for one unit at a time, with rows taken from
the genome (so unannotated copies are rows too). The October hierarchy is the same incidence genome-wide, with
duplicons from DupMasker instead of from the unit's own alignment.

## 4. What is NOT settled
- **No duplicon source outside human.** Both own-duplicon attempts failed their bars; for apes the node set of the
  graph exists only per unit (the unit graph's own nodes), not genome-wide.
- **The unit has no genome-wide caller that passed.** Row 2107's unit rule works on annotated members (row 2108:
  12 of 12 published calls) and is not judgeable on stage families. The 196 recurring family pairs above are a
  count from SD blocks, not validated units.
- **The duplicon-node graph has not been built as one object.** Section 1 is a data model backed by the incidence
  tables; whether one genome-wide graph is buildable at a usable size is untested (rows 2117, 2130: family graphs
  fold repeats and fail the size bars for old families).
- Section 2 is CHM13 v1.0 with annotation members, not the current stage on reads, and one genome.

## 5. What may be said
"A gene family is a partition of gene copies decided on exons. Segmental duplications and duplicons describe the
sequence those copies sit in. The two do not nest: half of the genes span several duplicons, 39% of shared
duplicons cross family boundaries, and 60% of SD blocks hold more than one family. We therefore keep the family as
the object and attach SD block, duplicon, unit and expansion to it as incidences; drawn as a graph, duplicons are
the nodes and copies, genes and units are paths through them."

## 6. Do not redo
SD or duplicon structure deciding family membership (676, 677, 817, 818, 997); SD pair components or SD complexes
as a container (trivial: 93.5%, 89.6%); own duplicon units from self-alignment (1263) or sedef-rs (1280); a yes / no
"in a block" label (2107 part 1); block identity as age (2107 part 4).

## 7. Tested on the current stage (rows 2140, 2141; 2026-12-05)
- **Row 2140, headline FAILS on size, direction holds.** With the hierarchy run on today's family runs (families
  byte-identical): spliced members with >= 2 duplicons 0.439 / 0.513 / 0.373 (A119b, HG002, WTC11 r1); shared
  duplicons crossing families 0.404 / 0.331 / 0.197; SD blocks with >= 2 families 0.431 / 0.365 / 0.217; duplicon-
  sharing pairs in one family 0.642 / 0.814 / 0.696. The crossings are on every sample; their size shrinks with the
  number of expressed families. Section 2 stands for the genome and for deep samples, not as a per-sample constant.
- **Row 2141, headline FAILS.** The hierarchy's fusion label does not mark the partner genes behind the stage's
  false pairs (PKD1, USP6, GCC2, MTPAP unlabelled); it marks 5 - 55% of false pairs and 13 - 21% of true ones.
- Consequence for section 1: the model is a way to STORE the three objects together; it is not, with DupMasker
  nodes, a way to find partner genes. No driver stage is proposed.
- Track note: DupMasker in CHM13 v1.1 coordinates (Zenodo 5501711), usable on v2.0 for chr1 - 22 and X; now at
  `r2140_nesting_on_stage/track/`.


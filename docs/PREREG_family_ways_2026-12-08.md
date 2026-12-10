# PREREG row 2228: ways of building gene families from one assembly, side by side (2026-12-08)

User goal 2026-12-08: compare (1) all-by-all minimap2, (2) all-by-all minimap2 + seqwish variation graph, (3) every isoform
of every locus against the longest isoform only, (4) every isoform against the exon union ("exon sum"); present in an
artifact. Written before any number. No default changed. Script `bench/denovo_eval/family_ways.py`, workspace
`r2228_family_ways`. Cost: two jobs, about 6 node-hours.

**Input.** The assemblies of row 2104 (`r2104_family_transfer/{a1,hg}/x.families.gtf`: A119b testis, the sample the family
rule was developed on, and HG002), reused; their own default result is the reference line (A119b 0.848 / 0.763, HG002
0.749 / 0.425). **Judge** for every arm: `pairscore.py --wide-level eutheria` (pair precision / recall against Compara
paralog pairs among expressed protein-coding genes), with the SAME expressed universe (the source GTF) in every arm.

**Block S: what represents a locus, inside the default stage** (genomic locus spans, minimap2 asm20 all-by-all, exon-share
edge 0.5, MCL 2.0, SD damping; `rustle_pipeline.sh families` on a rewritten GTF):
- `default` = row 2104's run (most-read transcript, plus the extra representatives of row 1662);
- `most` = the same without the extra representatives (`RUSTLE_FAMREPS=0`);
- `long` = only the longest isoform of each locus; `union` = one transcript made of the exon union;
- `all` = every isoform as its own locus, families then joined per gene (A119b only; it may not finish in its 4 h).

**Block C: pairwise alignments against the graph, on spliced sequences** (so the sequence IS the representation):
sequences `most`, `long`, `union`, `all`; `minimap2 -c -x asm20 -X -N 2000` all-by-all; the SAME alignments go to
`seqwish -k 19`. ONE linking rule for both: two genes are linked when the bases they share are >= 0.5 of the shorter and
>= 100. `pairs` = bases of the shorter sequence under alignment records of identity >= 0.7, best isoform pair; `graph` =
bases on graph nodes both genes walk, over the smaller gene's bases in the graph (a gene = every node any of its
isoforms walks). Families = MCL 2.0 inside each connected component (headline) and the plain components.
The graph differs from the pairs in two ways only: it needs exact 19-base matches, and it is transitive (A and B share a
node when both align to C at the same bases). Block C's rule is not the default stage's rule; its numbers are compared
with each other, not with block S.

**Predictions (no bars; this is a description).**
- P1 block S: `long`, `union` and `most` within 0.03 of each other in precision and recall on both samples (one
  representative per locus, the same spans aligned); `all` has higher recall and lower precision than `most`.
- P2 block C: for one sequence set, `graph` and `pairs` families agree closely: precision and recall within 0.03 on both.
- P3 block C: `all` isoforms has the highest recall and `union` the lowest precision (the union joins exons no single
  isoform joins, so a shared domain weighs less... or more: stated as unsure).
- P4: plain components are worse in precision than MCL by at least 0.10 in every arm (chaining).
Also reported: run time and peak memory per arm, families, largest family, genes in families.

## AMENDMENT 1 (2026-12-08, POST HOC: written after HG002's block C and block S scores, before A119b's block C)
Block C's rule (>= 0.5 of the shorter, >= 100 bases) links 70,000-99,000 gene pairs on HG002 and gives precision 0.04-0.12,
so pairs and graph are compared far from any usable setting. Added, from the SAME alignments and graphs (only the `fam`
step runs again): a stricter rule, shared bases >= 0.8 of the shorter and >= 300 (`FW_SHARE=0.8 FW_MINBP=300`), one
setting, chosen without looking at its result. Prediction: precision rises in both methods, the graph stays below the
pairs in recall. Cost: under 0.2 node-hours.

## AMENDMENT 2 (2026-12-08, user: "lets do that"; written before its numbers): the default stage without MCL
Block C showed plain connected groups far below MCL in precision (0.002-0.26 v 0.04-0.49). The default stage was never run
without MCL. Arm: stage as `most` (most-read transcript, `RUSTLE_FAMREPS=0`), with `mcl_families --dump-graph` (the graph
handed to MCL, after every gate and the SD damping); families = connected groups of that graph (`S.most.cc`) against the
stage's own MCL clusters (`S.most.mcl`), both written as locus representatives by the same converter
(`r2228_family_ways/nomcl.py`), same judge. `S.most.mcl` may differ slightly from `S.most` (the copy table goes through
unit steps the cluster table does not). Prediction: connected groups lose precision on both samples, but by less than in
block C (the stage's gates already remove most chaining links): a drop between 0.05 and 0.30, recall up by under 0.05.
Cost: about 0.3 node-hours.

**Result of amendment 2 (job 4577542, 568 s).** Check: the copy table is byte-equal to `S.most`, and `S.most.mcl` scores
exactly as `S.most` on both samples, so the converter is sound. Pair precision / recall:

| sample | MCL clusters | connected groups | graph | largest group |
|---|---|---|---|---|
| A119b | 0.870 / 0.718 (1,498 pairs) | 0.178 / 0.801 (8,178 pairs) | 21,234 loci, 111,768 edges; MCL keeps 4,163 loci in 1,022 families | 1,444 v 221 |
| HG002 | 0.727 / 0.355 (209 pairs) | 0.072 / 0.593 (3,505 pairs) | 15,615 loci, 55,687 edges; MCL keeps 1,475 loci in 370 families | 507 v 218 |

Prediction FAILS: the precision drop is 0.69 and 0.66 (predicted 0.05-0.30), recall rises 0.08 and 0.24 (predicted under
0.05). MCL is needed in the default stage more than in block C: it both cuts chained groups and leaves most weakly linked
loci out of any family (the exact-MCL pair rule included). Not tested: any other clustering method, any other inflation.

## AMENDMENT 3 (2026-12-08, user: "can we test other clustering and inflation?"; written before its numbers)
Earlier work: row 1586 (2026-11-07, step 0 on the graph of that date): the MCL inflation sweep 1.2-4.0 is one smooth
precision / recall curve, connected groups are the recall ceiling, Louvain lies below the curve; row 851: Louvain worse.
Redone here on TODAY's graphs, with methods row 1586 did not have. Graphs (both samples): the stage's pre-MCL graph
(`S.nomcl/graph.tsv`), and block C's `most` graphs (pairs and seqwish, rule 0.5 / 100, weight = share). Methods
(`r2228_family_ways/clu.py`, networkx 3.7 + scipy): MCL at inflation 1.2, 1.4, 1.6, 2.0, 2.8, 4.0, 6.0; connected groups
of edges with weight >= 0, 0.3, 0.5, 0.7, 0.9; average linkage (UPGMA, missing edge = distance 1) cut at weight 0.3, 0.5,
0.7; Louvain and Leiden at resolution 1 and 50 (seed 1); label propagation (seed 1). Same judge. No setting is tuned
after the look. Check: `K.stage.mcl2.0` must reproduce `S.most` (1,498 / 209 pairs called).
Predictions: (a) inflation moves each graph along one smooth curve, precision rising and recall falling with inflation;
(b) no other method lies above the MCL curve of its graph by more than 0.03 precision at equal recall (linear
interpolation between MCL points) on both samples; (c) on the stage graph nothing beats MCL 2.0 on BOTH precision and
recall on both samples. Cost: about 0.5 node-hours.

**Result of amendment 3 (jobs 4577716, 4577888, 4577907).**
CHECK FAILED, then explained: `clu.py`'s MCL at 2.0 on the stage graph gives 1,538 / 253 pairs (0.864 / 0.732 and
0.617 / 0.364), not the stage's 1,498 / 209. Adding the stage's pair rule changed nothing. Cause: `bench/lib.py: mcl` is a
different MCL implementation from the stage's (register 917, deliberately not identical); on HG002 it keeps 6,399 loci in
1,716 families against the stage's 1,475 in 370. The helper sweep on the stage graph is therefore NOT reported as the
stage's curve; the stage was rerun at each inflation instead (`RUSTLE_INFLATION`, dirs `S.I*`). Every "MCL" number of
block C in this row is the helper's.

Stage graph, pair precision / recall (pairs called):

| way | A119b | HG002 |
|---|---|---|
| stage MCL 1.2 | 0.622 / 0.760 (2,221) | 0.276 / 0.570 (884) |
| stage MCL 1.4 | 0.815 / 0.746 (1,662) | 0.586 / 0.421 (307) |
| stage MCL 1.6 | 0.857 / 0.742 (1,573) | 0.667 / 0.402 (258) |
| stage MCL 2.0 (shipped) | 0.870 / 0.718 (1,498) | 0.727 / 0.355 (209) |
| stage MCL 2.8 | 0.879 / 0.670 (1,384) | 0.749 / 0.320 (183) |
| stage MCL 4.0 | 0.903 / 0.650 (1,308) | 0.770 / 0.290 (161) |
| stage MCL 6.0 | 0.885 / 0.438 (899) | 0.780 / 0.273 (150) |
| connected groups, every link | 0.178 / 0.801 (8,178) | 0.072 / 0.593 (3,505) |
| connected groups, links >= 0.3 | 0.872 / 0.741 (1,542) | 0.734 / 0.414 (241) |
| connected groups, links >= 0.5 | 0.882 / 0.737 (1,519) | 0.736 / 0.411 (239) |
| connected groups, links >= 0.7 | 0.888 / 0.726 (1,485) | 0.749 / 0.404 (231) |
| connected groups, links >= 0.9 | 0.938 / 0.553 (1,071) | 0.797 / 0.294 (158) |
| average linkage 0.3 / 0.5 / 0.7 | 0.915 / 0.664, 0.923 / 0.598, 0.929 / 0.568 | 0.735 / 0.311, 0.764 / 0.294, 0.788 / 0.269 |
| Louvain 1 / 50 | 0.360 / 0.801, 0.542 / 0.789 | 0.077 / 0.593, 0.214 / 0.582 |
| label propagation | 0.722 / 0.746 | 0.316 / 0.428 |

Predictions: (a) HOLDS (one curve; precision dips once, A119b 4.0 -> 6.0). (b) FAILS: connected groups over links >= 0.3
lie about 0.12 precision above the stage's MCL curve at equal recall on HG002 (0.015 on A119b); in block C, Louvain at
resolution 50 lies 0.13-0.35 above the helper's MCL curve on all four graphs. (c) FAILS: floors 0.3, 0.5 and 0.7 beat
the shipped MCL 2.0 on precision AND recall on both samples. Reading: with SD damping (links outside SEDEF pairs x 0.25)
the weight floor removes the damped links in one step; the stage's MCL does that less cleanly. NOT a proposal: unplanned
finding, two samples, A119b is the development sample; a fresh-sample test would have to be registered first. Leiden
(networkx 3.7) returned no families: untested. Block C tables: outputs `clu.4577716.out` (arms `K.pairs.*`, `K.graph.*`).

## RESULT (2026-12-09). Jobs 4576869 (A119b, cancelled after its first graph), 4576870 (HG002), 4577434 (rest of A119b), 4577435 (strict rule); about 7 node-hours with the amendments (estimate 6). Page: https://claude.ai/artifact/MbXwBPTrtQsSUXKgAibcXQ (builder `r2228_family_ways/page.py` + `notes.py`).
Pair precision / recall. NOT FINISHED: A119b seqwish graphs for `union` and `all` (3.5 h cap each; the two finished
A119b graphs took 6,486 and 5,940 s against 127-385 s on HG002). `S.all` was run on A119b only.

**Block S (inside the default stage).**
| locus stands as | A119b | HG002 |
|---|---|---|
| default | 0.848 / 0.763 | 0.749 / 0.425 |
| most | 0.870 / 0.718 | 0.727 / 0.355 |
| long | 0.885 / 0.657 | 0.693 / 0.306 |
| union | 0.883 / 0.651 | 0.731 / 0.374 |
| all | 0.650 / 0.759 (3,922 s, 116 GB; `most` 851 s, 23 GB) | not run |

**Block C, helper MCL (`bench/lib.py: mcl`, NOT the stage's MCL, see amendment 3), rule 0.5 / 100: pairs v graph.**
| set | A119b pairs | A119b graph | HG002 pairs | HG002 graph |
|---|---|---|---|---|
| most | 0.426 / 0.655 | 0.487 / 0.567 | 0.117 / 0.453 | 0.068 / 0.283 |
| long | 0.287 / 0.535 | 0.427 / 0.519 | 0.083 / 0.425 | 0.053 / 0.243 |
| union | 0.265 / 0.577 | not finished | 0.074 / 0.551 | 0.052 / 0.357 |
| all | 0.211 / 0.840 | not finished | 0.044 / 0.759 | 0.055 / 0.376 |
Connected groups: precision 0.002-0.026 (pairs), 0.011-0.262 (graph).

**Amendment 1, rule 0.8 / 300 (post hoc).**
| set | A119b pairs | A119b graph | HG002 pairs | HG002 graph |
|---|---|---|---|---|
| most | 0.646 / 0.437 | 0.736 / 0.329 | 0.178 / 0.252 | 0.242 / 0.180 |
| long | 0.527 / 0.371 | 0.608 / 0.309 | 0.142 / 0.238 | 0.106 / 0.152 |
| union | 0.532 / 0.438 | not finished | 0.142 / 0.343 | 0.113 / 0.252 |
| all | 0.449 / 0.731 | not finished | 0.132 / 0.589 | 0.103 / 0.238 |
Its prediction HOLDS (precision up in both methods, graph below pairs in recall in every arm).

**Predictions.** P1 FAILS (recall differs by up to 0.07 between `most`, `long`, `union`; `all` v `most` on A119b as
predicted). P2 FAILS (graph recall below pairs by 0.17-0.38 on HG002, 0.02-0.09 on A119b; graph precision higher on
A119b, lower on HG002). P3 holds in part (every isoform has the highest recall everywhere; the union does not have the
lowest precision). P4 FAILS AS WORDED (direction holds everywhere; on HG002 MCL precision is under 0.12, so a 0.10 gap
is impossible there).
**Reading.** No alternative is near the default stage. Longest isoform loses recall against every other choice; the
exon union sits between it and every isoform (in the HG002 graph within 0.02 of every isoform); the seqwish graph
loses recall against the pairs it is built from and costs 30 x the alignment time on A119b. Follow-up: row 2238.

# PREREG row 2221: can partial order alignment (abPOA) replace minimap2 + seqwish as the builder of the family graphs (2026-12-08)

User goal, 2026-12-08 (the advisor dislikes steps in vain; minimap2 + seqwish is two steps, abPOA is one exact
alignment step). Written before any family was run. Seen so far: the single pair NPIPA7 / NPIPA8 (human, annotated
isoforms), where both builders give 18,870 matching bases, the same 17 substitution sites, the same 9 length
differences and the same junction counts (8 / 2 / 1); that pair is the reason for the row, not evidence for it.

## What is run (workspace `r2221_poa_graph_builder`, script `bench/pan_graph/poa_graph.py`, self-test passes)
Input per family: the member loci and evidence transcripts of an existing six-ape family graph (`loci.fa`, `tx.gtf` of
`gene_graph.build`), unchanged. Both builders start from these two files, in one job, one after the other:
- **seqwish** = `gene_graph.build` as it is (minimap2 asm20 pair by pair, seqwish, `vg rna`).
- **abPOA** = `pyabpoa.msa_aligner()` at its defaults (global mode, adaptive band), members in the order of `loci.fa`;
  the alignment is written as a graph (node = one base in one column, then `vg mod -u`), one path per member, and
  handed to the SAME code of `gene_graph.build` from `vg rna` on (the minimap2 and seqwish calls are replaced, nothing
  else).
Each builder gets 1 h 30 of wall time per family; a builder that does not finish has FAILED that family.

Step 0 (description, not judged; script faults may be fixed on it, bars may not): NPIP (152 members, 4.4 Mb).
Panel (judged; none looked at for this question): CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3 (graphs of
row 2087), GOLGA8, GOLGA6L (graphs of row 2117). 19 to 240 members, 0.19 to 5.2 Mb.

## One table per family
1. Runs: wall seconds and peak memory of each builder.
2. Content, per pair of members and builder: matching bases (bases on a node both paths visit once), substitution
   sites (stretches of equal length between two neighbouring shared nodes, counted per base and keyed by the two
   members' positions), length differences; share of the substitution sites of either builder that both have.
3. Splicing, per pair and builder: junctions used in both, used in one with the site in both, left out; splicing
   similarity (`family_splicing.similarity`).
4. Repeats: nodes one path visits twice (folds) and the bases on them, per builder; readable sites =
   `psv_colors.py sites` on each graph.
5. Order: members with a reverse-strand alignment to another member (`loci.paf` of the seqwish build); a member is
   NOT PLACED by abPOA when the bases it shares with any other member are fewer than half of those it shares in the
   seqwish graph.

## Claims and bars (X and Y were left open by the user; these are my proposal, fixed here)
- **A.** abPOA builds every family of the panel within the limit.
- **B.** Pooled over the panel, in >= 0.95 of the member pairs that share sequence in the seqwish graph and have a
  substitution site in either graph, the two builders share >= 0.95 of the sites.
- **C.** Pooled over the panel, in >= 0.95 of the pairs whose splicing similarity is defined in both graphs, the two
  similarities differ by <= 0.02.
- **D.** In >= 0.75 of the panel families whose seqwish graph has a fold, abPOA gives more readable sites.
  Fewer than three folded families = D not judged.
Also reported, no bar: wall ratio abPOA / seqwish (the working rule's cost bar is 2 x), members not placed, pairs
abPOA aligns that the seqwish graph does not (a global alignment joins members minimap2 leaves apart).

## Verdict rule
- A, B and C hold -> abPOA is a candidate replacement (the default is the user's call).
- A holds and B or C fails -> keep both at most (abPOA opt-in), with the families and pairs where they differ.
- A fails -> keep minimap2 + seqwish.

## My prediction
A holds on the small families and FAILS on GOLGA6L or GOLGA8 (time). B FAILS: members of unequal length and old
members give the global alignment gaps in other places than minimap2's local chains. C FAILS for the same reason.
D holds (a partial order graph cannot fold). Expected verdict: keep minimap2 + seqwish for six-ape families, abPOA
at most as an option for small recent families.

## Amendment 1 (2026-12-08, user: "register the PSI-BLAST-like idea as part of the goal"; written while the NPIP job ran, no output read)
PSI-BLAST's idea carried to the DNA family graph: align outside sequences to the family model, take in those that
fit, repeat with the grown model. Two earlier rows are close and both failed: row 2103 (a seqwish family graph aligned
back to the genome with GraphAligner, one round, found no member that single sequences miss) and row 2198 (outside
proteins against a protein family graph: no old pair gained, related share down). New here: the abPOA graph, the
repeated rounds, and hidden members with decoys so that drift is measured. Run only on the families whose abPOA
graph built (claim A); NPIP is step 0 for this part too.

Per family (`poa_graph.py recruit`):
- HIDDEN = every fourth member in the order of the sha1 of its name; KEPT = the rest. DECOYS = as many members of the
  other panel families, by the same order.
- Model = abPOA graph of KEPT. A candidate (hidden or decoy) is aligned to the model in abPOA's local mode and is
  RECRUITED when >= 0.50 of its bases land on a base a model member has in that column (0.80 also reported).
  Recruited candidates are added to the model; rounds repeat on the rest until a round adds nothing, at most three.
  If local mode cannot add to an existing alignment in pyabpoa, global mode is used and said so.
- Baseline without a graph: a candidate is FOUND when one minimap2 asm20 alignment to ONE kept member has matching
  bases >= 0.50 of the candidate.

Claims, pooled over the panel families that built:
- **E1.** Round 1 recruits >= 0.05 more of the hidden members than the baseline finds.
- **E2.** Rounds 2 and 3 recruit >= 0.02 more of the hidden members than round 1.
- **E3.** Decoys recruited in any round <= 0.01.
E1 and E3 hold -> recruiting with the graph is a candidate step for lost members; E2 says whether repeating is worth it.
E3 fails -> the model drifts, not usable. E1 fails -> no gain over single sequences, as rows 2103 and 2198.
Limit of the design, stated now: hidden members are annotated members; a member the annotation lacks is not tested.

Implementation note (before any output; from a made-up family only): adding to an existing alignment works in local mode
(`incr_fn`), so the model of KEPT is itself built in local mode; in global mode a random decoy scores 0.68, which is why
local mode is the registered one.

My prediction: E1 FAILS (recent members are found by a single sequence anyway; old ones fit neither), E2 FAILS,
E3 holds in local mode.

## Amendment 2 (2026-12-08, after step 0 on NPIP, before any panel family was run)
Step 0: the seqwish graph of NPIP built in 1,493 s at 0.8 GB. abPOA at its defaults stopped after 242 s when it asked
for 512 GB (peak 112 GB before that) on a 250 GB node: NOT BUILT. No comparison table for NPIP at defaults.
abPOA's own answer to long sequences is its seeding switch (`abpoa -S`: minimizer anchors, partial order alignment in
the windows between them; k 19, w 10, window 500, all defaults). The python binding does not have it, so the command
line tool 1.5.7 is used for this arm (workspace `r2221_poa_graph_builder/tools/abpoa`).
- Arms on the panel: `poa` (registered defaults) and `poa_seed` (`abpoa -S -r 1`, global mode), each against seqwish,
  one family per node so that the memory limit is the node (250 GB), 1 h 30 per builder as before.
- Claim A is judged on `poa` as registered. A', B', C', D' are the same claims and bars for `poa_seed`.
- Verdict rule added: A fails and A', B', C' hold -> seeded abPOA is the candidate, with the plain statement that the
  anchoring is a minimizer heuristic inside the one tool (it is then no longer "one exact alignment").
- Recruiting (Amendment 1) uses the python binding in local mode at defaults; where the model of KEPT does not build,
  the family has no recruiting result and is counted as such.
Prediction for the added arm: A' holds, B' and C' fail more narrowly than I predicted for B and C.

## Amendment 3 (2026-12-08, AFTER the panel was seen: a fault in my site count, bars unchanged)
Every member of the six families that built has folded nodes in the seqwish graph. `pair_sites` read a folded stretch
between two shared nodes as substitutions (CT47A: 275,040 "sites" on 592,592 matching bases). The comparison was run
again with such stretches left out (`subc`, `lenc`, `B2_*`; graphs unchanged, job 4566544). Both figures are given;
the registered one is the verdict of B, the other is post hoc.

## Outcome (run 2026-12-08; jobs 4566005, 4566148, 4566192-4566201, 4566544; about 9 node-hours)
**Verdict by the registered rule: A fails -> keep minimap2 + seqwish.** No default changes.

Step 0, NPIP (152 members): seqwish built in 1,493 s at 0.8 GB; abPOA at defaults asked for 512 GB and stopped
(peak 112 GB), with seeding it asked for 1 TB (peak 167 GB). No comparison table.

Panel, both abPOA arms (`poa` = registered defaults, `poa_seed` = Amendment 2):
- **A FAILS, A' FAILS:** 6 of 9 families build (CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31; 19-73 members);
  TBC1D3 (89), GOLGA8 (186), GOLGA6L (240) stop on memory in both arms. Where it builds, abPOA takes 4-69 GB against
  0.1-0.2 GB and 0.3-4 x the wall time of seqwish (seeded 0.3-2.7 x).
- **B FAILS, B' FAILS:** 5 of 2,922 pairs share >= 0.95 of substitution sites (0.002). Post hoc, folded stretches
  left out: 51 of 2,922 (0.017) and 72 of 2,915 (0.025); of the sites of either graph both have 0.136 / 0.167.
  abPOA's graphs hold many more length differences (SPATA31: 2.99 M against 8.7 K) and 1,458 / 1,455 pairs that only
  abPOA aligns (1,451 in SPATA31): the global alignment runs through sequence minimap2 leaves apart.
  Description, post hoc: also among the 134 pairs under 0.5 % divergence only 7 / 6 agree.
- **C FAILS, C' FAILS:** splicing similarity within 0.02 in 1,461 of 1,895 pairs (0.771) and 1,465 of 1,874 (0.782).
  Near agreement only on SPTBN5 (351 of 354) and XAGE (33 of 33).
- **D FAILS, D' FAILS:** all six built families fold in the seqwish graph (1.8-121 kb of folded bases); the abPOA graph
  has no fold, but more readable sites in only 3 of 6 (CT47A, MAPKBP1, SPTBN5), fewer in XAGE, LRPAP1, SPATA31.
- Order: no member falls under the "not placed" rule in either arm; 0 to 66 members per family have a reverse-strand
  alignment to another member (MAPKBP1 30 of 30, SPATA31 66 of 73), which a partial order graph cannot hold.
- **E1 FAILS, E2 FAILS, E3 holds** (Amendment 1), on two families only: CT47A and XAGE, 11 of 12 hidden members by
  one alignment and 11 of 12 by the model in round 1, none in later rounds, 0 of 12 decoys. LRPAP1, MAPKBP1, SPTBN5,
  SPATA31 hit the 1 h 30 limit of the recruiting step (local mode fills the whole table); TBC1D3, GOLGA8, GOLGA6L and
  NPIP stop on memory. Recruiting with the graph: no gain over one alignment where it could be run, not runnable
  elsewhere, as rows 2103 and 2198.

Predictions: A, B, C, E1, E2, E3 as predicted (A' I predicted to hold: wrong); D predicted to hold: wrong.
Not done: a guide-tree order (`abpoa -p`), other band settings, a human-only graph per family (the single pair
NPIPA7 / NPIPA8 agreed on every count; nothing between two members and a six-ape family was run). Not checked by
hand: one six-ape pair read base by base in both graphs.

## Amendment 4 (2026-12-08, after the outcome above; fills the tables, changes no verdict)
NPIP, TBC1D3, GOLGA8 and GOLGA6L have no comparison columns because abPOA did not build on a 250 GB node. Two runs:
- Both abPOA arms again for these four families on a 2 TB node (partition `spr2tb`, 1 h 30 per builder as before),
  into `fam2tb/` and `cmp2tb/`. Claim A stays judged on the registered 250 GB runs; a graph that builds here gives
  the family its comparison table, labelled "2 TB node", and is not pooled into B, C, D.
- The seqwish side alone for the four families (`cmp_solo/`: matching bases, sites, junctions, folds, readable sites,
  members with a reverse-strand alignment), so that items 2-5 have the seqwish row and the order count whether or not
  abPOA builds.
- Recruiting again for LRPAP1, MAPKBP1, SPTBN5, SPATA31, where the model built but no candidate finished within
  1 h 30 (72 candidates at once on 250 GB): a 1 TB node, 24 at once, limit 4 h, into `rec1tb/`. Reported as "outside
  the registered limit"; E1-E3 are given with and without these families.
Prediction: abPOA builds TBC1D3 on 2 TB, not the three larger ones; where it builds, B and C fail as on the panel.

Per-family tables (`/anvme/workspace/v138da13-rustle/r2221_poa_graph_builder/judge.md`, from `poa_graph.py judge`):

### CT47A

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 17.2 | 0.11 | 592,592 | 275,040 | 19,131 | 765 |  | 100 / 352 / 0 |  | 25 | 91 |  |
| poa | yes | 11.5 | 6.94 | 1,561,143 | 148,783 | 148,783 | 84,101 | 0 of 294 / 0 of 294 | 67 / 261 / 277 | 170 of 189 | 0 | 1030 | 0 |
| poa_seed | yes | 9.7 | 6.94 | 625,651 | 39,333 | 39,333 | 13,377 | 0 of 294 / 0 of 288 | 44 / 74 / 510 | 57 of 63 | 0 | 1561 | 0 |

Recruiting: 7 hidden, 7 decoys; hidden found by one alignment 6, by the model in round 1 6, later rounds 0; decoys 0 / 0 / 0.

### XAGE

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 11.1 | 0.13 | 558,439 | 45,369 | 37,848 | 1,804 |  | 31 / 68 / 320 |  | 19 | 1280 |  |
| poa | yes | 7.0 | 4.22 | 1,179,049 | 187,745 | 187,745 | 73,825 | 0 of 171 / 11 of 171 | 36 / 267 / 111 | 33 of 33 | 0 | 1076 | 0 |
| poa_seed | yes | 7.0 | 4.36 | 1,147,592 | 202,819 | 202,819 | 104,478 | 0 of 171 / 14 of 171 | 31 / 218 / 170 | 31 of 31 | 0 | 953 | 0 |

Recruiting: 5 hidden, 5 decoys; hidden found by one alignment 5, by the model in round 1 5, later rounds 0; decoys 0 / 0 / 0.

### LRPAP1

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 20.1 | 0.19 | 2,866,771 | 100,476 | 61,863 | 3,626 |  | 375 / 603 / 1287 |  | 21 | 3192 |  |
| poa | yes | 84.0 | 69.39 | 2,472,878 | 305,876 | 305,876 | 284,510 | 5 of 217 / 12 of 217 | 186 / 334 / 1934 | 54 of 75 | 0 | 3002 | 0 |
| poa_seed | yes | 53.9 | 69.39 | 2,992,232 | 338,947 | 338,947 | 263,004 | 5 of 217 / 15 of 217 | 219 / 483 / 1719 | 69 of 92 | 0 | 3075 | 0 |

Recruiting: no result (memory or the 1 h 30 limit).

### MAPKBP1

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 28.1 | 0.15 | 6,658,871 | 209,789 | 102,423 | 2,460 |  | 1061 / 4094 / 2107 |  | 30 | 3166 |  |
| poa | yes | 76.8 | 64.63 | 6,834,748 | 498,498 | 498,498 | 416,769 | 0 of 435 / 4 of 435 | 978 / 3515 / 2852 | 261 of 322 | 0 | 4091 | 0 |
| poa_seed | yes | 41.8 | 64.63 | 6,976,052 | 247,891 | 247,891 | 129,353 | 0 of 435 / 31 of 435 | 1054 / 4047 / 2168 | 300 of 330 | 0 | 5078 | 0 |

Recruiting: no result (memory or the 1 h 30 limit).

### SPTBN5

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 62.9 | 0.24 | 15,367,905 | 554,353 | 276,220 | 12,038 |  | 1180 / 7795 / 1010 |  | 36 | 3405 |  |
| poa | yes | 58.5 | 60.89 | 15,949,381 | 416,657 | 416,657 | 143,518 | 0 of 628 / 21 of 628 | 1180 / 7678 / 1127 | 351 of 354 | 0 | 3652 | 0 |
| poa_seed | yes | 20.1 | 60.89 | 15,991,317 | 384,486 | 384,486 | 118,401 | 0 of 628 / 11 of 627 | 1180 / 7760 / 1045 | 361 of 366 | 0 | 3682 | 0 |

Recruiting: no result (memory or the 1 h 30 limit).

### SPATA31

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 89.5 | 0.19 | 8,098,029 | 877,102 | 401,011 | 8,739 |  | 1549 / 5463 / 11959 |  | 73 | 3815 |  |
| poa | yes | 79.9 | 51.41 | 15,003,699 | 3,376,454 | 3,376,454 | 2,985,218 | 0 of 1177 / 3 of 1177 | 885 / 4380 / 14730 | 592 of 922 | 0 | 1901 | 0 |
| poa_seed | yes | 60.2 | 52.59 | 15,262,833 | 3,155,565 | 3,155,565 | 2,681,013 | 0 of 1177 / 1 of 1177 | 1284 / 6277 / 12035 | 647 of 992 | 0 | 2398 | 0 |

Recruiting: no result (memory or the 1 h 30 limit).

### TBC1D3

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 308.9 | 0.54 | | | | | | | | | | | |
| poa | NO (-9) | 279.2 | 242.68 | | | | | | | | | | | |
| poa_seed | NO (1) | 73.5 | 242.68 | | | | | | | | | | | |

Recruiting: no result (memory or the 1 h 30 limit).

### GOLGA8

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 2307.8 | 1.46 | | | | | | | | | | | |
| poa | NO (1) | 17.9 | 32.63 | | | | | | | | | | | |
| poa_seed | NO (1) | 148.6 | 128.07 | | | | | | | | | | | |

Recruiting: no result (memory or the 1 h 30 limit).

### GOLGA6L

| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | yes | 2913.7 | 1.32 | | | | | | | | | | | |
| poa | NO (1) | 319.9 | 183.36 | | | | | | | | | | | |
| poa_seed | NO (1) | 380.5 | 229.69 | | | | | | | | | | | |

Recruiting: no result (memory or the 1 h 30 limit).

### Claims (panel)

- A (poa): built 6 of 9 = 0.667 families -> FAILS
- B: 5 of 2922 = 0.002 pairs (bar 0.95) -> FAILS
  B with folded stretches left out (Amendment 3, after the panel was seen): 51 of 2922 = 0.017 pairs; sites both graphs have 698496 of 5134013 = 0.136 of the sites of either
- C: 1461 of 1895 = 0.771 pairs (bar 0.95) -> FAILS
- D: more readable sites in 3 of 6 folded families that built (CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31) -> FAILS
  members not placed 0; pairs only poa aligns 1458
- A' (poa_seed): built 6 of 9 = 0.667 families -> FAILS
- B': 5 of 2922 = 0.002 pairs (bar 0.95) -> FAILS
  B' with folded stretches left out (Amendment 3, after the panel was seen): 72 of 2915 = 0.025 pairs; sites both graphs have 751987 of 4515550 = 0.167 of the sites of either
- C': 1465 of 1874 = 0.782 pairs (bar 0.95) -> FAILS
- D': more readable sites in 3 of 6 folded families that built (CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31) -> FAILS
  members not placed 0; pairs only poa_seed aligns 1455
- E1: round 1 11 v baseline 11 of 12 hidden in 2 families, difference +0.000 (bar +0.05) -> FAILS
- E2: later rounds 0 of 12 = 0.000 (bar 0.02) -> FAILS
- E3: decoys recruited 0 of 12 = 0.000 (bar 0.01) -> HOLDS

## Outcome of Amendment 4 (run 2026-12-08; jobs 4566576-4566580, 4566582-4566585; no verdict changes)
On a 2 TB node, with the registered 1 h 30 per builder: **NPIP builds in both arms** (780 GB peak; 3,723 s at
defaults, 1,136 s seeded, against 1,493 s at 0.8 GB for seqwish), **TBC1D3 builds in both** (332 GB), **GOLGA8
only with seeding** (626 GB; at defaults it asks for 2 TB), **GOLGA6L in neither** (asks for 2 TB). My prediction
(only TBC1D3) was wrong for NPIP and GOLGA8. Where it builds, the content and splicing disagree more than on the
panel: no pair shares >= 0.95 of substitution sites in any of the five graphs (0 of 3,915 to 0 of 17,160, both
counts), and splicing similarity is within 0.02 in 0.67 / 0.65 of pairs (NPIP), 0.46 / 0.39 (TBC1D3), 0.25 (GOLGA8).
The abPOA graphs have no fold (seqwish: every member, 0.26-1.2 Mb of folded bases) and more readable sites in all
five (e.g. NPIP 6,860 / 19,785 against 5,003), but 4-7 x more nodes, 35-700 x more length differences and 1.7-2.8 x
more junctions left out. Order: the registered rule marks 0 members in the default arm and 2 (NPIP), 4 (TBC1D3),
2 (GOLGA8) in the seeded arm; 88-240 of the members of each family have a reverse-strand alignment to another.
Peak memory is the largest process so far in the job, so "<=" marks a seeded figure that may be lower.
GOLGA6L: seqwish row only; its abPOA columns stay empty because no abPOA graph exists on the largest node we have.

Recruiting outside the registered limit (1 TB node, 24 candidates at once): LRPAP1 6 hidden members by one alignment
/ 6 by the model, MAPKBP1 8 / 7, SPTBN5 9 / 9, no later-round member, no decoy. With CT47A and XAGE: **34 of 35 by
one alignment, 33 of 35 by the model, later rounds 0, decoys 0 of 35**; E1 and E2 fail, E3 holds, as before.
SPATA31 (73 members): no result, the recruiting step hit the 4 h limit (job 4566585; the model built in minutes, no candidate round finished); TBC1D3, GOLGA8, GOLGA6L, NPIP not run
(the model there needs the 2 TB node and the graphs above already disagree).

Tables (`/anvme/workspace/v138da13-rustle/r2221_poa_graph_builder/judge_2tb.md`):

### NPIP (152 members, 11,476 pairs; 152 members have a reverse-strand alignment to another member)

| builder | node | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members (bases) | readable sites | members not placed | pairs only this builder aligns |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | 250 GB | yes | 1493.2 | 0.78 | 112,666,101 | 31,610,670 | 2,013,191 | 19,780 |  | 17,628 / 50,047 / 59,959 |  | 152 (1,213,768) | 5,003 |  |  |
| poa | 250 GB | NO, memory | 242.4 | 111.96 | | | | | | | | | | | |
| poa | 2 TB | yes | 3723.2 | 780.34 | 135,130,965 | 15,530,951 | 15,530,951 | 13,987,210 | 0 of 11,413 / 0 of 11,413 | 10,049 / 33,817 / 99,048 | 5,608 of 8,314 | 0 (0) | 6,860 | 0 | 63 (seqwish only: 0) |
| poa_seed | 250 GB | NO, memory | 466.8 | 166.77 | | | | | | | | | | | |
| poa_seed | 2 TB | yes | 1136.1 | <= 780.34 | 92,849,079 | 9,565,916 | 9,565,916 | 7,705,659 | 0 of 11,364 / 0 of 11,352 | 8,508 / 26,960 / 108,987 | 4,082 of 6,305 | 0 (0) | 19,785 | 2 | 59 (seqwish only: 419) |

### TBC1D3 (89 members, 3,916 pairs; 88 members have a reverse-strand alignment to another member)

| builder | node | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members (bases) | readable sites | members not placed | pairs only this builder aligns |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | 250 GB | yes | 308.9 | 0.54 | 44,574,941 | 8,546,022 | 2,274,301 | 37,504 |  | 31,113 / 37,733 / 39,609 |  | 89 (261,596) | 4,432 |  |  |
| poa | 250 GB | NO, memory | 279.2 | 242.68 | | | | | | | | | | | |
| poa | 2 TB | yes | 1552.7 | 332.29 | 43,878,332 | 5,041,423 | 5,041,423 | 3,530,510 | 0 of 3,915 / 0 of 3,915 | 22,198 / 25,294 / 71,110 | 1,698 of 3,692 | 0 (0) | 8,600 | 0 | 1 (seqwish only: 0) |
| poa_seed | 250 GB | NO, memory | 73.5 | 242.68 | | | | | | | | | | | |
| poa_seed | 2 TB | yes | 333.7 | <= 332.29 | 18,467,172 | 1,963,526 | 1,963,526 | 1,277,617 | 0 of 3,899 / 0 of 3,898 | 8,573 / 11,030 / 112,624 | 738 of 1,896 | 0 (0) | 14,632 | 4 | 1 (seqwish only: 340) |

### GOLGA8 (186 members, 17,205 pairs; 186 members have a reverse-strand alignment to another member)

| builder | node | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members (bases) | readable sites | members not placed | pairs only this builder aligns |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | 250 GB | yes | 2307.8 | 1.46 | 119,346,797 | 58,284,576 | 7,473,813 | 134,135 |  | 115,517 / 149,752 / 181,244 |  | 186 (973,510) | 12,352 |  |  |
| poa | 250 GB | NO, memory | 17.9 | 32.63 | | | | | | | | | | | |
| poa | 2 TB | NO, asked for 2 TB | 3533.8 | 571.19 | | | | | | | | | | | |
| poa_seed | 250 GB | NO, memory | 148.6 | 128.07 | | | | | | | | | | | |
| poa_seed | 2 TB | yes | 1778.0 | 626.14 | 88,515,033 | 15,519,500 | 15,519,500 | 12,716,015 | 0 of 17,160 / 0 of 17,159 | 32,885 / 51,869 / 476,581 | 2,873 of 11,374 | 0 (0) | 17,810 | 2 | 39 (seqwish only: 44) |

### GOLGA6L (240 members, 28,680 pairs; 240 members have a reverse-strand alignment to another member)

| builder | node | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members (bases) | readable sites | members not placed | pairs only this builder aligns |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seqwish | 250 GB | yes | 2913.7 | 1.32 | 116,662,844 | 51,367,121 | 8,414,452 | 196,456 |  | 69,530 / 122,604 / 418,291 |  | 240 (1,103,647) | 15,181 |  |  |
| poa | 250 GB | NO, memory | 319.9 | 183.36 | | | | | | | | | | | |
| poa | 2 TB | NO, asked for 2 TB | 2094.8 | 560.14 | | | | | | | | | | | |
| poa_seed | 250 GB | NO, memory | 380.5 | 229.69 | | | | | | | | | | | |
| poa_seed | 2 TB | NO, asked for 2 TB | 1384.6 | <= 560.14 | | | | | | | | | | | |

## Amendment 5 (2026-12-08, after Amendment 4; last attempts to fill empty cells, no verdict changes)
- GOLGA6L has no abPOA graph on any node. abPOA's table is graph size x sequence length inside each window between
  seed anchors (my reading of its behaviour), so two settings that may shrink it, seeded arm, 2 TB node, 1 h 30:
  `-p` (guide-tree order) and `-k 13 -w 5` (denser anchors). A graph that builds fills GOLGA6L's table, labelled with
  the setting. These settings are NOT rerun on the other families and judge no claim. Prediction: neither builds.
- Recruiting: SPATA31 once more with a 20 h limit (1 TB node); TBC1D3 on a 2 TB node, 4 candidates at once, 6 h.
  NPIP, GOLGA8, GOLGA6L are not attempted: their global graphs already need 0.6-2 TB and the model is a local-mode
  (full table) build. Prediction: neither finishes.

## Closed by the user (2026-12-08)
"lets abandon this approach, I think only minimap and seqwish make sense." Amendment 5 jobs (4575086-4575089) were
cancelled before any result; GOLGA6L keeps no abPOA columns, recruiting stays at five families. Builder = minimap2 +
seqwish; abPOA is not an option.

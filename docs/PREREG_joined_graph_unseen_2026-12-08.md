# Row 2227: the joined graph on unseen samples, cut fixed (2026-12-08)

Follows row 2226 (`docs/PREREG_joined_graph_2026-12-08.md`). There, on two seen replicates, the multi-copy family
read from the joined graph failed its registered bars; a description afterwards showed the loss is one zinc-finger
cluster the truth dates inconsistently, and that outside it the exonic reading is in the stage's range. That was
found after the fact. This row fixes everything first.

## Fixed before the run
- Builder and readings: `bench/pan_graph/joined_graph.py` as snapshotted (all family sizes; one all-against-all
  minimap2 run above 80 members).
- Multi-copy family = members tied by exonic DNA links >= **0.7** (`JG_MEASURE=exon`, components). Gene family =
  members tied by >= 30 shared bases.
- Samples (human, not used for the joined graph): A119b (`a1`), HG002 (`hg`), WTC11 r1 (`wtc1`); isoform-only
  protein layer of row 2201 (`r2201_protein_tier_fixed/T.o.*`), stage tables `r2104_family_transfer/T/x.*`.
- Score: `pairscore.py` at its default level, per-family readout; "zinc fingers" = truth or false pairs whose
  family key contains ZNF; "other" = all the rest.
- Limit 1 h 30 per sample (72 cores); a sample that does not finish counts against every claim.

## Claims
- **K1 (multi-copy family, families other than the zinc fingers): precision >= the stage's - 0.03 AND recall >= the
  stage's - 0.03, in at least 2 of 3 samples.**
- **K2 (gene family): wide recall (eutheria) of the gene table read from the graphs >= the union table's - 0.04, in
  at least 2 of 3 samples.**
Description: the zinc fingers; the whole table; cuts 0.8 and 0.9.

## Verdict rule
K1 and K2 hold -> the joined graph is a candidate for carrying both tiers, with the zinc-finger cluster stated as
the family where graph and stage disagree and the truth cannot judge (the user's call; nothing changes by itself).
K1 fails -> the multi-copy family stays the stage's table, closed.

## My predictions
K1 fails on recall in two samples (as on WTC11 r3). K2 holds on WTC11 r1; on A119b and HG002 the isoform-only layer
chains thousands of open frames inside LINE-1 copies into one family (row 2201), so the build may not finish.

## Limits
Setting one family apart was decided after seeing it on the seen samples. Same individual as two seen replicates
for WTC11 r1. The truth dates pairs; "alike as DNA" is a different property.

## Outcome (run 2026-12-08, jobs 4576768-4576770)
| sample | build | other families: stage | joined graph, exonic links >= 0.7 | wide recall: union | from the graphs |
|---|---|---|---|---|---|
| WTC11 r1 | 156 s | 0.733 / 0.665 | 0.599 / 0.423 | 0.803 | 0.774 |
| HG002 | 455 s | 0.793 / 0.536 | 0.098 / 0.409 | 0.799 | 0.757 |
| A119b | cut off at 1 h 30 (2,643 of 2,644 families built; the family of 5,167 members stayed in seqwish) | - | - | - | - |

- **K1 FAILS** (0 of 3): precision and recall both under the stage on the two samples that built. Predicted to fail
  on recall only.
- **K2 FAILS** (1 of 3): WTC11 r1 holds (-0.029), HG002 misses by 0.002 (-0.042), A119b did not build.
Cuts 0.8 / 0.9 (description): WTC11 r1 0.679 / 0.381 and 0.873 / 0.320; HG002 0.139 / 0.341 and 0.210 / 0.315.
Zinc fingers: graph 0.148 / 0.312 and 0.023 / 0.408 against the stage's 0.739 / 0.133 and 0.486 / 0.142.
**Closed: the multi-copy family stays the stage's table.** The near-match seen on the two replicates of row 2226 did
not carry to unseen samples. The gene family read from the graphs costs 0.03-0.04 wide recall where the build ends;
the build does not end where the protein layer chains thousands of units into one family (see row 2229, `PF_MAX`).

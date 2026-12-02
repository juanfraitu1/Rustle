# PREREG: intron-inclusive locus coverage as the edge rule of seed-free graph families (register 2067, 2026-12-02)

## Current state
Registered before any result. RUN 2026-12-02 (job 4534071): K1 holds on all four samples, K2 FAILS on all four, K3 holds on three; headline FAILS. SAY: intron-inclusive coverage removes most unrelated pairs (precision to the stage's level or above: A119b 0.92 v stage 0.88, HG002 0.91 v 0.91) but loses a fifth to half of the members; it does not find more members. Stage beside: 0.883 / 0.819, 0.912 / 0.734, 0.675 / 0.384, 0.711 / 0.441. Not a candidate for the stage (coverage gates are a closed class there). `r2067_coverage_families/SAMPLE.{B,G,GA,pairscore}.txt`

## Question (user, 2026-12-02, /goal)
Improve the comparison of assembled (or annotation) loci so that, when their graphs are compared, more family members are
found and fewer unrelated loci are recalled; "some analogue of coverage could help" (row 2037).

## What is known before this row (looked at, so not a result of this row)
- Row 2037: whole-locus coverage WITH INTRONS (aligned span bases / span bases, the lower of the two loci, repeats as N) is
  the best of four coverage analogues; it failed on A119b (AUC same family v older 0.586).
- Diagnosis 2026-12-02 (post hoc, from row 2037's tables): A119b's high-coverage "older" pairs are mostly SAME-SYMBOL pairs
  (TSPY3 x120, TSPY10, TUBB8B, AMY1A, ZBED1), which pairscore sets aside by the standing rule but row 2037 counted. With them
  set aside the AUC same v older is A119b 0.897, HG002 0.927, WTC11 r1 0.850 (identity 0.800 / 0.889 / 0.768). Not
  dilution by long loci (length ratio 1.0 for both classes on A119b).
- Row 2035: seed-free families (connected components of shared-exon edges) chain and lose to the stage: precision / recall
  A119b 0.652 / 0.656, HG002 0.628 / 0.654, WTC11 r1 0.273 / 0.552 (stage 0.883 / 0.819, 0.912 / 0.734, 0.675 / 0.384).

## Arms (`bench/o2_truth/exon_families.py families PREFIX [SPANS.paf GATE [ADD]]`)
- B: row 2035 as is.
- G: a spliced shared-exon edge also needs locus coverage >= 0.30 (fixed a priori: the line of rows 2023-2030; not tuned).
- GA: G plus an edge between any two loci of the spans set with locus coverage >= 0.50 and no exon edge (fixed a priori).
Unspliced edges unchanged in every arm. Spans set = loci in a spliced edge of B (row 2037's `spans`); the add arm therefore
only joins loci already in spliced edges (shortcut, stated).

## Samples
A119b, HG002, WTC11 r1 (rows 2035-2037; their coverage distributions were seen) and WTC11 r3
(`r2016_editing_fold_allreads/wtc3/g`), not used in rows 2035-2037: the held-out sample.

## Scoring
`pairscore.py` default level (simiiformes), same-symbol pairs set aside, precision and recall; members placed = distinct
genes in hit pairs (PAIRSCORE_HITDUMP), quoted next to pair recall. The stage's tables beside them for reference.

## Claims, each sample
- K1 fewer unrelated: G precision >= B precision + 0.10.
- K2 members kept: G recall >= B recall - 0.05.
- K3 more members: GA recall > G recall AND GA precision >= G precision - 0.03.
"Coverage improves the graph comparison" = K1 and K2 on all four samples, the held-out WTC11 r3 included.

## Predictions
K1 holds on all four (the gate breaks the chains of B; WTC11 r1 gains most). K2 fails on A119b (recall about 0.08 lower:
diverged members share exons but not introns). K3: a gain under 0.02 recall where it holds (the add arm only joins loci
already in spliced edges). Every arm stays below the stage on precision; this row does not compete with the stage.

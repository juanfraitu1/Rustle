# How the family stage's graph is cut: MCL inflation, other clustering, a weight floor (2026-12-09)

Rows 2228 (amendments 2 and 3) and 2238. Full tables and predictions: `PREREG_family_ways_2026-12-08.md`,
`PREREG_weight_floor_2026-12-09.md`. Page for reading: https://claude.ai/artifact/MbXwBPTrtQsSUXKgAibcXQ.
No default was changed by any of this.

## In one paragraph

The family stage links loci, then MCL (inflation 2.0) cuts the linked groups into families. We asked whether that cut is
needed, whether another inflation or another method is better, and whether a plain weight floor can replace MCL. Some
cut is needed in every variant: plain connected groups lose precision by a factor of 2 to 20. Inflation moves the stage
along one smooth curve and 2.0 sits on its flat part. Louvain and label propagation are below that curve, average
linkage is near it. A weight floor of 0.3 looked better than MCL on the bare graph of two samples, but inside the full
stage on seven samples it fails its registered bars: it raises precision everywhere and lowers recall on four samples.
Nothing here is a candidate for a new default.

All numbers are pair precision / recall against Ensembl Compara paralog pairs among expressed protein-coding genes
(`pairscore.py --wide-level eutheria`).

## 1. Without any cut (row 2228, amendment 2)

Stage with the most-read transcript and no extra representatives. Connected groups are taken from the graph the stage
hands to MCL (`mcl_families --dump-graph`, written after every gate and after the damping).

| sample | MCL 2.0 | connected groups | loci in the graph | loci MCL keeps in families | largest group |
|---|---|---|---|---|---|
| A119b | 0.870 / 0.718 | 0.178 / 0.801 | 21,234 | 4,163 | 1,444 v 221 |
| HG002 | 0.727 / 0.355 | 0.072 / 0.593 | 15,615 | 1,475 | 507 v 218 |

MCL does two jobs here: it cuts chained groups, and it leaves most weakly linked loci out of any family. On spliced
sequences with a simple share rule (block C of row 2228) connected groups score 0.002 to 0.26 precision.

## 2. Inflation (row 2228, amendment 3)

The stage itself, rerun with `RUSTLE_INFLATION`.

| inflation | A119b | HG002 |
|---|---|---|
| 1.2 | 0.622 / 0.760 | 0.276 / 0.570 |
| 1.4 | 0.815 / 0.746 | 0.586 / 0.421 |
| 1.6 | 0.857 / 0.742 | 0.667 / 0.402 |
| 2.0 (shipped) | 0.870 / 0.718 | 0.727 / 0.355 |
| 2.8 | 0.879 / 0.670 | 0.749 / 0.320 |
| 4.0 | 0.903 / 0.650 | 0.770 / 0.290 |
| 6.0 | 0.885 / 0.438 | 0.780 / 0.273 |

One curve: lower inflation buys recall with precision. Below 1.6 precision falls fast, most on HG002. This agrees with
row 1586 (2026-11-07), which found the same shape on the graph of that date.

## 3. Other clustering methods on the same graph (row 2228, amendment 3)

| method | A119b | HG002 | against the MCL curve |
|---|---|---|---|
| connected groups, links >= 0.3 | 0.872 / 0.741 | 0.734 / 0.414 | above: +0.015 (A119b), +0.12 (HG002) precision at equal recall |
| connected groups, links >= 0.5 | 0.882 / 0.737 | 0.736 / 0.411 | above |
| connected groups, links >= 0.7 | 0.888 / 0.726 | 0.749 / 0.404 | above |
| connected groups, links >= 0.9 | 0.938 / 0.553 | 0.797 / 0.294 | near |
| average linkage (UPGMA), cut 0.3 | 0.915 / 0.664 | 0.735 / 0.311 | near |
| average linkage, cut 0.5 / 0.7 | 0.923 / 0.598, 0.929 / 0.568 | 0.764 / 0.294, 0.788 / 0.269 | near |
| Louvain, resolution 1 / 50 | 0.360 / 0.801, 0.542 / 0.789 | 0.077 / 0.593, 0.214 / 0.582 | far below |
| label propagation | 0.722 / 0.746 | 0.316 / 0.428 | below |

The floor works on this graph because the stage multiplies links outside known segmental duplications by 0.25 (SD
damping) before clustering. Those links fall under 0.3, so a floor removes them in one step.

On the spliced-sequence graphs (most-read transcript; MCL there is the bench helper, see section 5) the order is
different. A floor does little, because every link already passed the share rule. Louvain at resolution 50 keeps the
recall of the connected groups at far higher precision than the helper's MCL at the same recall:

| graph | helper MCL 1.2 | helper MCL 2.0 | Louvain 50 | average linkage 0.3 |
|---|---|---|---|---|
| A119b pairs | 0.164 / 0.686 | 0.426 / 0.655 | 0.397 / 0.683 | 0.637 / 0.544 |
| A119b seqwish | 0.303 / 0.597 | 0.487 / 0.567 | 0.656 / 0.597 | 0.718 / 0.492 |
| HG002 pairs | 0.035 / 0.542 | 0.117 / 0.453 | 0.163 / 0.542 | 0.200 / 0.374 |
| HG002 seqwish | 0.045 / 0.287 | 0.068 / 0.283 | 0.224 / 0.287 | 0.269 / 0.257 |

## 4. The weight floor inside the full stage (row 2238)

One registered setting: floor 0.3 in place of MCL, in the main run and in the extra-representatives side run, everything
else at today's defaults. Bars on the five samples not used above: B1 not lower than MCL in precision or recall on all
five; B2 at least 0.01 more recall on three.

| sample | MCL 2.0 (shipped) | floor 0.3 | change |
|---|---|---|---|
| WTC11 r1 | 0.734 / 0.453 | 0.845 / 0.441 | +0.111 / -0.012 |
| WTC11 r2 | 0.713 / 0.496 | 0.812 / 0.479 | +0.099 / -0.017 |
| WTC11 r3 | 0.743 / 0.494 | 0.818 / 0.497 | +0.075 / +0.003 |
| KB3781 (gorilla) | 0.281 / 0.440 | 0.321 / 0.440 | +0.040 / 0.000 |
| OR6737 (gorilla) | 0.276 / 0.520 | 0.301 / 0.516 | +0.025 / -0.004 |
| A119b (not judged) | 0.848 / 0.763 | 0.852 / 0.736 | +0.004 / -0.027 |
| HG002 (not judged) | 0.749 / 0.425 | 0.753 / 0.498 | +0.004 / +0.073 |

**B1 FAILS, B2 FAILS.** The floor raises precision on all seven samples and lowers recall on four. The gain on both
measures seen on the bare graph (section 3) does not survive the stage's later table steps, even on A119b.

## 5. Two MCL implementations (the trap of this sweep)

`bench/lib.py: mcl` (the `utilities mcl-port` binary) is not the stage's MCL. It was kept deliberately different
(register 917). On the HG002 stage graph at inflation 2.0 the helper keeps 6,399 loci in 1,716 families and scores
0.617 / 0.364; the stage keeps 1,475 in 370 and scores 0.727 / 0.355. Consequences:
- An inflation sweep of the stage must rerun the stage (`RUSTLE_INFLATION`), not the helper on a dumped graph.
- Every "MCL" number of row 2228's spliced-sequence block is the helper's. Those variants might score better with the
  stage's MCL. Not run.

## What may be said

- The family stage needs a cut of its linked groups; without one precision is 0.07 to 0.18.
- MCL at 2.0 sits on the flat part of its own precision / recall curve, on the development sample and on HG002.
- A weight floor is a real alternative on the damped graph: same or higher precision on seven samples. It costs recall
  on four of them, and it failed the bars registered for it.

## Not to say / not checked

- Not "the floor is better than MCL": only on the bare graph of two samples, and not through the full stage.
- Not "Louvain is worse than MCL" in general: it is far below on the stage graph and above the helper's MCL on the
  spliced-sequence graphs.
- Only one floor value (0.3) went through the full stage. Other products built on the clusters were not compared.
- Why the floor's table differs from the graph-level result (up to 0.024) was not looked into; the MCL arm reproduces
  exactly through the same steps.
- Leiden returned no families in networkx 3.7 here: untested. Two-level MCL: see row 1586, not redone.
- The floor leans on the SD damping; a species without a good duplication table was not tried beyond gorilla.

## Do not redo

- Inflation sweep of the stage (rows 1586 and 2228): one curve, twice.
- Louvain / label propagation in place of the stage's MCL (rows 851, 1586, 2228).
- Floor 0.3 as a like-for-like replacement of MCL under "not lower on either measure" (row 2238).

Open, and the user's call: whether a precision gain of about 0.1 on WTC11 for under 0.02 recall is wanted. That would be
a new question with its own bars.

## Mistakes worth remembering

- I assumed the bench MCL helper was the stage's MCL and swept it; the registered check (reproduce the stage at 2.0)
  caught it. My first guess at the cause (the two-node pair rule) was wrong.
- I told the user "MCL is vital in every variant" from a comparison with plain connected groups only. The floor result
  corrected that to "a cut is vital".
- Of the six predictions registered for this sweep, four failed (the size of the drop without MCL, nothing above the
  MCL curve, nothing beating MCL 2.0 on both measures, a recall gain from the floor on WTC11), one held (inflation is one
  curve) and one held for the wrong reason (the floor's first bar fails, but on recall, not on gorilla precision).

## Where things are

- Scripts (workspace `r2228_family_ways`): `nomcl.py` (graph and clusters to scored tables), `clu.py` (methods),
  `nomcl.sbatch`, `clu.sbatch`, `clu2.sbatch`, `infl.sbatch`; outputs `nomcl.*.out`, `clu.*.out`, `infl.*.out`; stage
  runs per inflation in `{a1,hg}/S.I*`, dumped graphs in `{a1,hg}/S.nomcl/graph.tsv`.
- Floor (workspace `r2238_weight_floor`): `weight_floor.patch` (51 lines, `mcl_families --weight-floor F`), private
  source copy `code/`, its build `target/`, `run.sbatch`, output `run.4578255.out`, runs in `<sample>/{M,F}`.
  The flag is NOT in the shared source or the driver.
- Page builder: `r2228_family_ways/page.py` + `notes.py`.
- Cost: about 1.4 node-hours for the sweep (amendments 2 and 3) and 0.9 for row 2238.

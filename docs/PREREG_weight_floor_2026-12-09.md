# PREREG row 2238: a weight floor in place of MCL in the default family stage (2026-12-09)

User 2026-12-09 ("yes lets test that floor"), after row 2228 amendment 3: on the stage graph of A119b and HG002
(most-read transcript, no extra representatives) connected groups of the links with weight >= 0.3 scored above the
stage's MCL 2.0 on precision and recall. That was unplanned and without the extra representatives. Written before any
number of this row. No default is changed; the shared source is not touched.

**One setting:** floor 0.3, chosen here, not tuned. **Arms** on row 2104's seven assemblies
(`r2104_family_transfer/*/x.families.gtf`), `rustle_pipeline.sh families` at today's defaults (extra representatives ON,
SD damping, exon-share edge): M = MCL 2.0 as shipped; F = the same with `mcl_families --weight-floor 0.3` in the main run
and in the extra-representatives side run. The flag exists only in a private copy of the source
(`r2238_weight_floor/code`, patch `weight_floor.patch`, 51 lines); both arms use that one build.
**Judge:** `pairscore.py --wide-level eutheria` (`--species gorilla` for OR6737 and KB3781), precision and recall.

**Checks before reading the bars:** arm M on A119b / HG002 = row 2104 (0.848 / 0.763, 0.749 / 0.425); arm F's table
before the extra representatives (`fam.base.copies`) on A119b / HG002 = row 2228's 0.872 / 0.741 and 0.734 / 0.414
within 0.005 (same graph, same rule; the table goes through the unit steps).

**Bars, judged on the five samples row 2228 did not use (WTC11 r1-r3, OR6737, KB3781):**
- B1: F is not lower than M in precision and not lower in recall on all five.
- B2: F is higher in recall by >= 0.01 on at least three of the five.
Both hold = the floor is a candidate for the user to rule on. A119b and HG002 are reported, not judged.
**Prediction:** B1 fails. WTC11 r1-r3 hold (human, like HG002); at least one gorilla sample loses precision (weaker
segmental duplication table, so fewer links are damped under the floor). B2 holds on the WTC11 samples only.
Also reported: families, largest family, stage exit codes. Cost: about 1.5 node-hours (build included).

## RESULT (2026-12-09, job 4578255, 3,301 s = 0.9 node-hours; build 175 s, all 14 stage runs exit 0)
Pair precision / recall, full default stage (extra representatives on):

| sample | MCL 2.0 (shipped) | floor 0.3 | change | pairs called | families |
|---|---|---|---|---|---|
| WTC11 r1 | 0.734 / 0.453 | 0.845 / 0.441 | +0.111 / -0.012 | 199 -> 168 | 166 -> 147 |
| WTC11 r2 | 0.713 / 0.496 | 0.812 / 0.479 | +0.099 / -0.017 | 195 -> 165 | 167 -> 145 |
| WTC11 r3 | 0.743 / 0.494 | 0.818 / 0.497 | +0.075 / +0.003 | 210 -> 192 | 194 -> 166 |
| KB3781 | 0.281 / 0.440 | 0.321 / 0.440 | +0.040 / 0.000 | 338 -> 296 | 185 -> 173 |
| OR6737 | 0.276 / 0.520 | 0.301 / 0.516 | +0.025 / -0.004 | 829 -> 755 | 340 -> 320 |
| A119b (not judged) | 0.848 / 0.763 | 0.852 / 0.736 | +0.004 / -0.027 | 1,633 -> 1,569 | 1,022 -> 819 |
| HG002 (not judged) | 0.749 / 0.425 | 0.753 / 0.498 | +0.004 / +0.073 | 243 -> 283 | 370 -> 321 |

**B1 FAILS** (recall lower on WTC11 r1, r2 and OR6737). **B2 FAILS** (no sample gains 0.01 recall among the five).
The floor is NOT a candidate by the registered bars. Prediction: B1 fails as predicted, for the wrong reason (the gorilla
samples gain precision; the loss is small recall on WTC11 and OR6737).
What the floor does: precision is higher on all seven samples (+0.004 to +0.111), recall is lower on four, equal on
one, higher on two (HG002 +0.073). Largest family unchanged or smaller (A119b 221 = 221).
**Checks.** Arm M reproduces row 2104 on all seven samples (exactly). Check 2 FAILS: arm F's table before the extra
representatives scores 0.877 / 0.718 on A119b and 0.758 / 0.409 on HG002, against the graph-level 0.872 / 0.741 and
0.734 / 0.414 of row 2228 (off by up to 0.024). The MCL arm goes through the same table steps unchanged, so those steps
(folding within clusters, units) treat floor families differently; not looked into. Row 2228's "floor beats MCL on both
measures" therefore does not hold inside the full stage even on A119b (recall -0.027).
Not done: no other floor value (0.3 was the one registered setting); other products built on the clusters not compared.
The flag stays in the private copy (`r2238_weight_floor/weight_floor.patch`); nothing in the shared source or driver.

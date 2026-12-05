# PREREG row 2138: how sure is a copy label? Resampling the reads behind the o2 labels

Written 2026-12-05 before any fresh seed was planted. Workspace `r2138_bootstrap_labels`. User request after the
literature comparison of 2026-12-05 (Terminus / mmcollapse, Salmon's bootstrap: uncertainty of an abundance from
resampled reads, and grouping what the reads cannot separate).

## What is tested
`bench/o2_families/em_filter.py --bootstrap N` (opt-in; with it off every output is byte-identical, checked on two sets).
The EM of the labels is repeated N = 100 times on resampled read counts (Poisson around each observed count, cold
start). Arm `all`: every count resampled. Arm `tied`: only the tied reads, placed reads fixed. Per locus:
`p_keep` / `p_keep_tied` = share of repeats in which the locus keeps >= `--min-em` (1) reads.
Rule under test, FROZEN on development data: a transcript keeps `expressed` / `shared` only when its locus has
`p_keep_tied` >= 0.90; otherwise it counts as `homology_only`.

## Development (seen, not evidence)
Seeds 2002, 2003 (row 1994's sets, `union` arm), 3 and 60 reads per copy, scenarios E (all expressed) and S (half silent),
today's code. Called units (a unit with a transcript labelled expressed or shared), expressed / silent:
- 3 reads: today 314 / 9; rule 235 / 0.
- 60 reads: today 319 / 12; rule 319 / 11.
The threshold 0.90 and the arm were chosen on these sets (lowest threshold with no silent unit at 3 reads).

## Test
Fresh seeds 2138, 2139, 2140; 3, 10 and 60 reads per copy (10 is a depth never looked at); scenarios E and S; ragged ends;
`plant.py` + `units.py` + minimap2 + `rustle_pipeline.sh all` exactly as row 1994's job; scorer
`bench/o2_families/boot_score.py`. Counts pooled over the three seeds, per depth.

| bar | holds when (at EVERY depth) |
|---|---|
| U1 false calls | called silent units (S sets) under the rule <= half of today's |
| U2 cost | called expressed units (E and S sets) under the rule >= 0.95 of today's |
| U3 signal | AUC of the unit's `p_keep_tied` between called expressed and called silent units (S sets) >= 0.75 |

Candidate for a label rule only if U1 and U2 hold. U3 alone = the number is informative as a column, not as a rule.

## Prediction (mine)
U1 holds at 3 reads and fails at 60. U2 fails at 3 reads (about a quarter of the expressed units lost) and holds at 60.
U3 holds at 3 reads, fails at 60. So: not a candidate. Reason seen in development: at low depth a real copy with one or
two reads is as unstable as a false one, and at high depth the false calls are stable (the reads fit both copies equally
in every resample).

## Described, no bar
- Arm `all` at 0.90 and 0.95 beside the rule.
- Groups (loci sharing tied reads whose counts move against each other, r <= -0.5): number and size, planted and real.
- Real samples, no truth: OR6737 and HG002 (run dirs `r2003_msgap5_pool/{or,hg}.A0`): labels that would change under the
  rule, by reads placed; run time. Sample = reference on planted sets: no private variants, no missing copies.

## Result (2026-12-05, job 4549679)
Called units, pooled over seeds 2138-2140 (expressed = E and S sets, silent = S sets):

| reads per copy | expressed today -> rule | silent today -> rule | AUC | U1 | U2 | U3 |
|---|---|---|---|---|---|---|
| 3 | 474 -> 364 (0.77) | 8 -> 2 | 0.785 | holds | FAILS | holds |
| 10 | 482 -> 480 | 11 -> 11 | 0.601 | FAILS | holds | FAILS |
| 60 | 477 -> 476 | 12 -> 10 | 0.580 | FAILS | holds | FAILS |

**Not a candidate for a label rule.** Every prediction held.

Described:
- Arm `all` (every count resampled) at 3 reads: expressed 0.69 kept at 0.90 and 0.39 at 0.95, AUC 0.67; nearly the same as the rule at 10 and 60 reads.
- Groups on planted sets: 0 to 5 per set.
- OR6737: 245 of 20,211 labelled loci would lose the label (179 of 498 loci under 2 reads, 57 of 2,116 at 2-5, 9 above); 16 groups, all pairs. 100 repeats 25 s.
- HG002: 345 of 39,419 (163 of 437 under 2 reads, 104 of 2,429 at 2-5; 71 of 137 `shared` loci at 5 reads or more); 29 groups, largest 31 loci. 100 repeats 1,432 s against 439 s for the labels alone.
- With the option on, `em.tsv` and the GTF are byte-identical to off, on both samples.
- The label EM stops at its 5,000-round limit on both real samples (warning printed, also without the option).

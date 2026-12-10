# PREREG: which decisions of the assembler are the biggest, on today's defaults (row 2222, 2026-12-08)

User question (2026-12-08, for the advisor): which decision or set of decisions makes Rustle good against the other assemblers; ablate
more levers, in the form "junction clustering gives x, then junction replacement gives y, then the start / end rules give z".
The earlier ablations (rows 1793, 1811) are on the defaults of 18 / 19 Nov; six defaults changed since. Written before any arm ran.

Workspace `r2222_decision_ablation` (`arms.sbatch`, `score.py`). Stage `assemble` at today's defaults on one driver snapshot, 36 threads.

**Data** (`r1880_ranked_vs_rivals/sets.tsv`): fly, mouse, zebrafish simulated; mouse ES, mouse heart (real, mouse chromosomes);
gorilla OR6737 (a tuning sample, for reference). All seen before: this row measures, it changes no default.

**One decision off per arm** (14): `floor1` two-read floor; `dup0` every read counted; `gate_off` strict junction gate (majority instead);
`snap_off` junction snap = clustering of nearby junctions; `jratio0` junction replacement at 20 x; `frac0` isoform fraction 0.02;
`share0` spliced share 0.05; `ism0` sub-chain collapse 0.3; `ret0` retained-intron filter; `tss_off` read-proven start rescue;
`trunc5_off` 5' truncation rule; `sub_off` sub-chain drop of `final.gtf`; `cs_off` chain score filter; `ext_on` transfrag extension
(the decision is "off", so the arm switches it on).

**Ladder** (8 arms, each adds a group to the one before; L0 = all fourteen at "no rule"): L1 + two-read floor and every read counted;
L2 + junction gate; L3 + junction snap; L4 + junction replacement; L5 + isoform fraction and spliced share; L6 + sub-chain collapse and
retained-intron filter; L7 + start rescue and 5' truncation rule; base = L7 + the two final layers. Extension stays off throughout.
The order is the order the pipeline applies the rules, fixed now; a ladder's steps depend on the order.

**Measure.** Distinct multi-exon intron chains of `PREFIX.final.gtf` (curve.load, as row 1880): reported, correct, precision. Per
decision: precision it adds (base minus the arm), wrong chains it removes (net), correct chains lost and gained counted separately.
Start and end rules change transcript ends, which intron chains do not see; they are measured here only by the chains they remove or
add. Their effect on ends is not part of this row.

**Reading, fixed now.** Size of a decision on a dataset = net wrong chains it removes. Rank per dataset; "biggest" overall = lowest
median rank over the five non-primate datasets. A decision **pays** when it adds precision and costs at most 5% of the arm's correct
chains (10% for `floor1`, `dup0`, `frac0`, `cs_off`), as row 1793.

**Prediction (mine).** P1 the three biggest are, in some order, `dup0`, `frac0`, `ism0`. P2 `snap_off` is in the top three on the
three simulated sets and outside it on the two real mouse libraries. P3 `tss_off` and `trunc5_off` each change precision by under
0.005 on every dataset. P4 `ext_on`: extension lowers precision on all five non-primate datasets.

**Limits.** One-off arms do not show interactions; the ladder shows one order only. On real libraries "wrong" = unannotated. The
simulated reads lack retained introns and have fewer truncated reads than real ones (rows 1793, 2220), so `ret0` and `cs_off` are
judged on the real libraries. Every dataset has been used before for diagnosis.

## Result (2026-12-08, jobs 4566296-4566301, all 138 assemblies exit 0; `score.SET.txt`)

**Deviation, found after the run.** `RUSTLE_FINAL_SUBCHAIN=off` writes no `PREFIX.final.gtf` (as `layers_off` in row 1811). So `sub_off`
cannot be scored, and the ladder arms L0-L7 (final layers off) are read from `PREFIX.gtf`. The last ladder steps are therefore
L6 -> `cs_off` (`final.gtf` without the chain score = sub-chain drop + 5' truncation rule) -> base. L7 = L6 on every dataset (the start
rescue changes no chain). 13 decisions are ranked, not 14.

One decision off, `final.gtf`: precision the decision adds / net wrong chains it removes / share of the arm's correct chains it costs.

| decision | fly sim | mouse sim | zebrafish sim | mouse ES | mouse heart | OR6737 | median rank |
|---|---|---|---|---|---|---|---|
| isoform fraction (frac0) | +0.005 / 49 / 4.6% | +0.008 / 286 / 7.8% | +0.005 / 94 / 2.1% | +0.123 / 20,819 / 6.6% | +0.040 / 1,658 / 1.7% | +0.082 / 18,035 / 7.7% | 2 |
| every read counted (dup0) | +0.005 / 45 / 3.2% | +0.010 / 343 / 6.8% | +0.016 / 252 / 1.5% | +0.039 / 5,312 / 3.3% | +0.019 / 794 / 1.2% | +0.036 / 7,407 / 4.8% | 3 |
| two-read floor (floor1) | +0.002 / 27 / 5.2% | +0.007 / 233 / 6.1% | +0.009 / 219 / 6.9% | +0.089 / 13,451 / 5.0% | +0.170 / 10,177 / **10.9%** | +0.147 / 38,870 / **10.7%** | 4 |
| junction gate (gate_off) | +0.010 / 71 / 0.3% | +0.005 / 130 / 0.6% | +0.020 / 310 / 1.0% | +0.017 / 1,789 / 0.1% | +0.018 / 644 / 0.2% | +0.011 / 1,575 / 0.1% | 4 |
| no extension (ext_on) | +0.004 / 25 / -0.1% | +0.023 / 595 / -1.8% | +0.029 / 403 / -1.7% | +0.002 / 202 / -0.2% | +0.001 / 58 / 0.2% | **-0.004** / 15 / 1.9% | 5 |
| junction replacement (jratio0) | +0.002 / 13 / 0.4% | +0.001 / 17 / 0.6% | +0.004 / 52 / 0.1% | +0.013 / 1,403 / 0.3% | +0.008 / 302 / 0.2% | +0.004 / 773 / 0.5% | 6 |
| retained-intron filter (ret0) | +0.000 / 1 / 0.2% | +0.000 / 26 / 2.5% | +0.001 / 12 / 0.3% | +0.024 / 2,946 / 1.3% | +0.005 / 212 / 0.4% | +0.012 / 1,868 / 0.4% | 7 |
| junction snap (snap_off) | +0.001 / 5 / 0.0% | +0.002 / 42 / 0.1% | +0.004 / 63 / 0.0% | +0.001 / 80 / 0.1% | +0.001 / 30 / 0.0% | +0.000 / 33 / 0.0% | 7 |
| chain score (cs_off) | +0.000 / 3 / 0.1% | +0.001 / 24 / 0.6% | +0.002 / 34 / 0.5% | +0.006 / 866 / 0.8% | +0.004 / 173 / 0.4% | +0.016 / 2,416 / 0.2% | 8 |
| spliced share (share0) | +0.001 / 4 / 0.4% | +0.001 / 17 / 0.5% | +0.000 / 9 / 0.3% | +0.004 / 484 / 0.2% | +0.001 / 54 / 0.1% | +0.002 / 287 / 0.2% | 10 |
| sub-chain collapse (ism0) | +0.000 / 1 / 0.2% | -0.000 / 10 / 2.0% | -0.000 / -1 / 0.3% | +0.004 / 806 / 1.6% | +0.003 / 155 / 0.7% | +0.010 / 1,395 / 0.1% | 11 |
| 5' truncation rule (trunc5_off) | 0 | +0.000 / 4 / 0.1% | +0.000 / 5 / 0.0% | +0.001 / 187 / 0.2% | +0.002 / 59 / 0.1% | +0.005 / 655 / 0.1% | 11 |
| start rescue (tss_off) | no chain changes on any dataset | | | | | | 13 |

Ladder, precision (correct chains): 

| step | fly sim | mouse sim | zebrafish sim | mouse ES | mouse heart | OR6737 |
|---|---|---|---|---|---|---|
| L0 no rule | 0.400 (8,165) | 0.457 (38,386) | 0.370 (14,621) | 0.077 (26,179) | 0.194 (17,219) | 0.106 (31,421) |
| L1 + two reads, every read counted | 0.754 (7,386) | 0.624 (33,305) | 0.553 (13,196) | 0.131 (22,831) | 0.372 (14,270) | 0.171 (27,270) |
| L2 + junction gate | 0.825 (7,360) | 0.715 (33,078) | 0.667 (13,046) | 0.142 (22,753) | 0.394 (14,230) | 0.177 (27,204) |
| L3 + junction snap | 0.879 (7,357) | 0.827 (33,076) | 0.744 (13,044) | 0.146 (22,750) | 0.400 (14,228) | 0.179 (27,204) |
| L4 + junction replacement | 0.887 (7,290) | 0.845 (32,752) | 0.755 (13,001) | 0.159 (22,625) | 0.417 (14,188) | 0.182 (27,055) |
| L5 + isoform fraction, spliced share | 0.899 (6,871) | 0.874 (28,080) | 0.769 (12,566) | 0.283 (19,217) | 0.487 (13,668) | 0.248 (24,723) |
| L6 + sub-chain collapse, retained intron | 0.943 (6,791) | 0.930 (25,461) | 0.842 (12,287) | 0.389 (17,303) | 0.580 (13,051) | 0.356 (24,411) |
| + sub-chain drop, 5' truncation (`cs_off`) | 0.974 (6,771) | 0.973 (25,292) | 0.913 (12,207) | 0.404 (17,234) | 0.608 (12,995) | 0.404 (24,364) |
| + chain score = base | 0.975 (6,762) | 0.974 (25,141) | 0.915 (12,147) | 0.411 (17,092) | 0.612 (12,949) | 0.420 (24,311) |

- **Biggest by the registered rule:** isoform fraction, every read counted, then the two-read floor and the junction gate (tied).
- **P1 FAILS:** two of my three (`dup0`, `frac0`) are in the top three; sub-chain collapse is not (median rank 11; switched off alone it removes at most 806 wrong chains).
- **P2 FAILS:** the junction snap is rank 7 / 6 / 6 on the simulated sets, not top three (it is last on the real libraries, as predicted).
- **P3 HOLDS:** start rescue no change; 5' truncation rule at most +0.002 on the five (+0.0045 on OR6737).
- **P4 HOLDS:** extension lowers precision on all five non-primate datasets (0.001 to 0.029) and loses correct chains on the simulated sets (mouse 461, zebrafish 214); on OR6737 it raises precision by 0.004 and adds 462 net correct chains.
- **Pays:** every decision but the two-read floor on heart and OR6737 (cost 10.9% / 10.7% against the 10% bar) and sub-chain collapse on mouse and zebrafish simulated (no precision added).
- **Interaction, the main finding beside the ranking:** the junction rules are large in the ladder and small one at a time (snap on mouse simulated: 0.715 -> 0.827 as third step, +0.002 switched off alone), and sub-chain collapse + retained-intron filter the same (+0.04 to +0.11 as a ladder step). Later rules remove most of the same wrong chains; the rules are redundant, so neither view alone gives "the size" of a rule.
- Checks: `ret0` reproduces row 2220's R0 exactly on all four shared datasets; base reproduces its R10.
- Not measured: start / end rules on transcript ends (CAGE, polyA sites); the sub-chain drop alone; any other ladder order; the same ablation in other tools.

# PREREG: the protein tier after the unit fix, every claim of rows 2164-2176 judged again (register 2201, 2026-12-07)

## Current state
Registered before any rerun table was made. Workspace `r2201_protein_tier_fixed`. Not run.

## Why (user /goal, 2026-12-07)
Row 2199: `protein_families.py` gave no unit to a gene with one coding transcript (bug since 56cf8e72, fixed in
14512486). Every protein-tier number of rows 2164-2176 and 2195-2198 was computed without those genes. This row reruns
them with the fixed script and judges each claim again, with its original bar. No default is changed here.

## What is rerun
Inputs unchanged (same assemblies, same stage families, same proteins, same truth); only `protein_families.py` and
what follows it are run again. Old tables are scored again in the same calls, so old and new come from one scorer.
Samples: human A119b (a1), HG002 (hg), WTC11 r1-r3 (wtc1-3) and gorillas OR6737 (or), KB3781 (kb) of row 2104; human and
gorilla testis of row 2087 (HSA, GGO); mouse adrenal, cortex, heart (row 2174) and testis (row 2176).
Arms per sample:
- B' = annotated frames + blastp (rows 2164 / 2165): protein, union, both, veto tables.
- cover 0.50 / 0.80 (row 2166) and MCL (row 2167) on B''s new blastp table.
- veto (2168), veto with annotated frames only (2169), two-line rule = strict table (2170, 2171, 2174, 2176; identity
  groups unchanged), veto AND own exon share (2175; share tables of row 2175 unchanged).
- N' = open frames of family transcripts, no annotation, blastp (row 2173; a1, hg, wtc1).
- O' = the isoform-only default (open frame of every transcript, exact Smith-Waterman), protein, union, strict tables.
  wtc2, wtc3, or exist from row 2199 and are reused; the others are new.
- On wtc2 / wtc3 / or, from O' (rows 2195 / 2196, settings unchanged): O30 (identity 30 %), OS (positives as agreement),
  D62 / D45 / DP (decoy floor, identity 30 %; BLOSUM62, BLOSUM45, PAM250). The decoy floor keeps its known flaw.

## Claims
The claims of rows 2164 (G1-G3), 2165 (K1-K4), 2166 (V1-V4), 2167 (M1-M4), 2168 (P1-P3), 2169 (Q1-Q3), 2170 (T1-T3),
2171 (F1-F4), 2173 (N1-N3), 2174 (U1-U4), 2175 (X1-X4), 2176 (S1-S4), 2195 (E3), 2196 (R1, R2), word for word and bar
for bar as in their documents, on the samples they named, with the new tables in place of the old. A claim "changes"
when its verdict (holds / fails) differs from the recorded one. Reported beside them: O' on every sample (old-pair
recall, related share, strict-table counts) against B'.

## Readings fixed in advance
- A verdict that changes is listed for the user with both numbers; the ruling made on it is marked "to decide".
- Verdicts that stay: the ruling stands; the documents get the new numbers.
- The two-tier adoption (user 2026-12-06) rested on G1 and K1-K4; if K3 now holds on both replicates, the one failed
  claim of row 2165 is gone and the adoption stands on all four.

## My prediction
- 2164 G1 holds on 3 of 3 (was 2 of 3), G2 still fails, G3 rises but stays under 0.80.
- 2165 K3 now HOLDS on both (0.757 / 0.747 against 0.053 / 0.041, known from row 2199): a change. K1, K2 hold; K4 holds.
- 2166, 2167: same verdicts (the big family is larger, not split).
- 2168 / 2169 veto: more loci have a protein in a family, so the veto flags MORE loci; recall falls further; P2 / Q2
  still fail. 2170 two-line rule: T1 fails on more samples than before (was 2 of 5 holding), T2 / T3 hold.
  2171: F1 may fail. 2173: N1 at risk. Mouse 2174 / 2176: recall claims at risk (U1, U4, S1, S4), gain claims still fail.
  2175: all still fail.
- E3, R1, R2 fail again (only 42 of 378 missed old pairs on WTC11 r2 are under 50 % identity).
I am least sure about the veto family of rules: the direction depends on whether the new units join their stage
partners' protein families or sit alone.

## Cost
One job on one node, about 1.5 hours (ten blastp runs of 12-20 thousand proteins, thirteen samples side by side):
about 1.5 node-hours. A second small job for the stage test and the blastp fallback end to end: under 0.2 node-hours.

## Result (2026-12-07, jobs 4557634, 4557853, 4557635, 4557852; workspace `r2201_protein_tier_fixed`)
Every arm ran on all thirteen samples except MCL, which ran on A119b, WTC11 r2 / r3 (follow-up job), human testis and gorilla
testis only (my snapshot lacked `mcl_port.py`; the other samples' MCL arm was report-only). "Before" is the pre-fix table
rescored in the same call; all 46 rescored "before" verdicts equal the verdicts recorded in the register. Per-sample
numbers of every claim: `judge.tsv` in the workspace (script `judge.py`, written before any result).

### Old against new, every claim
| row | claim | bar | before the fix | after the fix | verdict before | verdict after | changed |
|---|---|---|---|---|---|---|---|
| 2164 | G1 | old-pair recall, stage -> protein families, >= +0.30 | 2 of 3 | 3 of 3 | HOLDS | HOLDS |  |
| 2164 | G2 | precision_wide of the protein families >= 0.80 | 0 of 3 | 0 of 3 | FAILS | FAILS |  |
| 2164 | G3 | stage's ape-dated hit pairs also in one protein family >= 0.80 | 0 of 3 | 1 of 3 | FAILS | FAILS |  |
| 2165 | K1 | related share of protein-family pairs >= 0.95 | 2 of 2 | 2 of 2 | HOLDS | HOLDS |  |
| 2165 | K2 | wide recall, stage -> either tier, >= +0.20 | 2 of 2 | 2 of 2 | HOLDS | HOLDS |  |
| 2165 | K3 | old-pair recall, stage -> protein families, >= +0.30 | 1 of 2 | 2 of 2 | FAILS | HOLDS | **CHANGED** |
| 2165 | K4 | ape recall, protein families -> stage, stage >= +0.20 | 2 of 2 | 0 of 2 | HOLDS | FAILS | **CHANGED** |
| 2166 | V1 | largest family at cover 0.50 <= half of that at 0.35 | 0 of 2 | 0 of 2 | FAILS | FAILS |  |
| 2166 | V2 | old-pair recall at 0.50 >= 0.80 of that at 0.35 | 2 of 2 | 2 of 2 | HOLDS | HOLDS |  |
| 2166 | V3 | predicted pairs at 0.50 <= half | 0 of 2 | 0 of 2 | FAILS | FAILS |  |
| 2166 | V4 | related share at 0.50 >= 0.95 | 2 of 2 | 2 of 2 | HOLDS | HOLDS |  |
| 2167 | M1 | largest family with MCL <= half of components | 0 of 2 | 0 of 2 | FAILS | FAILS |  |
| 2167 | M2 | old-pair recall with MCL >= 0.80 of components | 2 of 2 | 2 of 2 | HOLDS | HOLDS |  |
| 2167 | M3 | predicted pairs with MCL <= half | 0 of 2 | 0 of 2 | FAILS | FAILS |  |
| 2167 | M4 | Eutheria-level precision with MCL >= twice | 0 of 2 | 0 of 2 | FAILS | FAILS |  |
| 2168 | P1 | simiiform precision, stage -> rule, >= +0.03 | 2 of 5 | 2 of 5 | FAILS | FAILS |  |
| 2168 | P2 | simiiform recall, stage -> rule, falls <= 0.01 | 0 of 5 | 0 of 5 | FAILS | FAILS |  |
| 2168 | P3 | share of pairs related by no source <= 0.75 of the stage | 5 of 5 | 5 of 5 | HOLDS | HOLDS |  |
| 2169 | Q1 | simiiform precision, stage -> rule, >= +0.03 | 2 of 5 | 2 of 5 | FAILS | FAILS |  |
| 2169 | Q2 | simiiform recall, stage -> rule, falls <= 0.01 | 0 of 5 | 0 of 5 | FAILS | FAILS |  |
| 2169 | Q3 | share of pairs related by no source <= 0.75 of the stage | 4 of 5 | 4 of 5 | HOLDS | HOLDS |  |
| 2170 | T1 | simiiform recall, stage -> strict, falls <= 0.01 | 2 of 5 | 0 of 5 | FAILS | FAILS |  |
| 2170 | T2 | share of pairs related by no source <= 0.75 of the stage | 5 of 5 | 5 of 5 | HOLDS | HOLDS |  |
| 2170 | T3 | simiiform precision, stage -> strict, >= +0.02 | 5 of 5 | 4 of 5 | HOLDS | HOLDS |  |
| 2173 | N1 | simiiform recall, stage -> strict, falls <= 0.02 | 3 of 3 | 1 of 3 | HOLDS | FAILS | **CHANGED** |
| 2173 | N2 | share of pairs related by no source <= 0.75 of the stage | 2 of 3 | 3 of 3 | HOLDS | HOLDS |  |
| 2173 | N3 | simiiform precision, stage -> strict, >= +0.02 | 2 of 3 | 3 of 3 | HOLDS | HOLDS |  |
| 2171 | F1 | simiiform recall, stage -> strict, falls <= 0.02 | 1 of 1 | 0 of 1 | HOLDS | FAILS | **CHANGED** |
| 2171 | F2 | share of pairs related by no source <= 0.75 of the stage | 1 of 1 | 1 of 1 | HOLDS | HOLDS |  |
| 2171 | F3 | simiiform precision, stage -> strict, >= +0.02 | 0 of 1 | 0 of 1 | FAILS | FAILS |  |
| 2171 | F4 | ape recall, stage -> strict, falls <= 0.01 | 1 of 1 | 0 of 1 | HOLDS | FAILS | **CHANGED** |
| 2174 | U1 | rodent recall, stage -> strict, falls <= 0.02 | 3 of 3 | 3 of 3 | HOLDS | HOLDS |  |
| 2174 | U2 | share of pairs related by no source <= 0.75 of the stage | 0 of 3 | 0 of 3 | FAILS | FAILS |  |
| 2174 | U3 | rodent precision, stage -> strict, >= +0.02 | 0 of 3 | 0 of 3 | FAILS | FAILS |  |
| 2174 | U4 | mouse-level recall, stage -> strict, falls <= 0.01 | 2 of 3 | 1 of 3 | HOLDS | FAILS | **CHANGED** |
| 2175 | X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | 4 of 6 | 3 of 6 | FAILS | FAILS |  |
| 2175 | X2 | share of pairs related by no source <= 0.75 of the stage | 3 of 6 | 3 of 6 | FAILS | FAILS |  |
| 2175 | X3 | simiiform precision, stage -> rule, >= +0.02 | 2 of 6 | 3 of 6 | FAILS | FAILS |  |
| 2175 | X4 | other species: recall falls <= 0.01 at both levels | 5 of 6 | 5 of 6 | FAILS | FAILS |  |
| 2176 | S1 | rodent recall, stage -> strict, falls <= 0.02 | 1 of 1 | 1 of 1 | HOLDS | HOLDS |  |
| 2176 | S2 | share of pairs related by no source <= 0.75 of the stage | 0 of 1 | 0 of 1 | FAILS | FAILS |  |
| 2176 | S3 | rodent precision, stage -> strict, >= +0.02 | 0 of 1 | 0 of 1 | FAILS | FAILS |  |
| 2176 | S4 | mouse-level recall, stage -> strict, falls <= 0.01 | 1 of 1 | 1 of 1 | HOLDS | HOLDS |  |
| 2195 | E3 | identity 30 %: old-pair recall >= +0.10, related share >= 0.95 | 0 of 2 | 0 of 2 | FAILS | FAILS |  |
| 2196 | R1 | positives as agreement: old-pair recall >= +0.05, related share >= 0.95 | 0 of 2 | 0 of 2 | FAILS | FAILS |  |
| 2196 | R2 | BLOSUM45 or PAM250 against BLOSUM62 (decoy floor): old-pair recall >= +0.03, related share not > 0.01 lower | 0 of 2 | 0 of 2 | FAILS | FAILS |  |

Six rulings change: K3 (now holds), K4, N1, F1, F4, U4 (now fail). My predictions: K3 holds (right), the veto flags more
loci (right, about twice as many), T1 fails on more samples (right, 0 of 5), E3 / R1 / R2 fail again (right). Not
predicted: K4, and the size of the isoform-only families on deep samples (below).

### The gene-family tier
| sample | arm | old-pair recall before | after | related share before | after | wide recall, either tier, before | after | largest family before | after |
|---|---|---|---|---|---|---|---|---|---|
| A119b | annotated + blastp | 0.415 | 0.555 | 0.995 | 0.991 | 0.738 | 0.806 | 372 | 406 |
| A119b | isoform-only | 0.413 | 0.532 | 0.956 | 0.371 | 0.733 | 0.804 | 383 | 3972 |
| HG002 | annotated + blastp | 0.613 | 0.721 | 0.998 | 0.997 | 0.705 | 0.795 | 349 | 366 |
| HG002 | isoform-only | 0.593 | 0.710 | 0.920 | 0.363 | 0.692 | 0.799 | 350 | 1530 |
| WTC11 r1 | annotated + blastp | 0.336 | 0.764 | 0.996 | 0.997 | 0.549 | 0.828 | 271 | 359 |
| WTC11 r1 | isoform-only | 0.305 | 0.726 | 0.997 | 0.963 | 0.525 | 0.803 | 269 | 367 |
| WTC11 r2 | annotated + blastp | 0.243 | 0.757 | 0.987 | 0.991 | 0.476 | 0.828 | 190 | 312 |
| WTC11 r2 | isoform-only | 0.198 | 0.709 | 0.997 | 0.980 | 0.434 | 0.798 | 188 | 314 |
| WTC11 r3 | annotated + blastp | 0.406 | 0.747 | 0.997 | 0.997 | 0.579 | 0.811 | 270 | 357 |
| WTC11 r3 | isoform-only | 0.359 | 0.702 | 0.995 | 0.973 | 0.547 | 0.782 | 266 | 361 |
| gorilla KB3781 | annotated + blastp | 0.491 | 0.844 | 0.993 | 0.982 | 0.608 | 0.858 | 328 | 373 |
| gorilla KB3781 | isoform-only | 0.480 | 0.798 | 0.986 | 0.898 | 0.580 | 0.829 | 324 | 371 |
| human testis | annotated + blastp | 0.400 | 0.527 | 0.995 | 0.987 | 0.768 | 0.817 | 372 | 407 |
| human testis | isoform-only | 0.401 | 0.510 | 0.959 | 0.362 | 0.766 | 0.816 | 384 | 4180 |
| gorilla testis | annotated + blastp | 0.353 | 0.584 | 0.993 | 0.982 | 0.733 | 0.848 | 339 | 387 |
| gorilla testis | isoform-only | 0.330 | 0.546 | 0.987 | 0.927 | 0.716 | 0.832 | 337 | 389 |
| mouse adrenal | annotated + blastp | 0.140 | 0.675 | 0.386 | 0.357 | 0.485 | 0.910 | 104 | 244 |
| mouse adrenal | isoform-only | 0.072 | 0.644 | 0.417 | 0.349 | 0.456 | 0.884 | 85 | 249 |
| mouse cortex | annotated + blastp | 0.179 | 0.731 | 0.363 | 0.348 | 0.599 | 0.955 | 153 | 283 |
| mouse cortex | isoform-only | 0.159 | 0.738 | 0.365 | 0.340 | 0.573 | 0.907 | 145 | 292 |
| mouse heart | annotated + blastp | 0.138 | 0.650 | 0.337 | 0.335 | 0.444 | 0.884 | 99 | 251 |
| mouse heart | isoform-only | 0.122 | 0.684 | 0.341 | 0.323 | 0.338 | 0.827 | 95 | 262 |
| mouse testis | annotated + blastp | 0.336 | 0.610 | 0.918 | 0.695 | 0.655 | 0.696 | 166 | 276 |
| mouse testis | isoform-only | 0.283 | 0.528 | 0.962 | 0.787 | 0.653 | 0.683 | 170 | 375 |
| gorilla OR6737 | annotated + blastp | 0.385 | 0.633 | 0.994 | 0.979 | 0.573 | 0.750 | 345 | 396 |
| gorilla OR6737 | isoform-only | 0.359 | 0.570 | 0.988 | 0.932 | 0.540 | 0.715 | 341 | 389 |

Old-pair recall of the protein tier is 0.53-0.84 on human and gorilla with annotated frames (0.24-0.61 before). The
isoform-only layer is 0.02-0.06 below it on recall. NEW FINDING: on the three deepest samples (A119b, HG002, human testis)
the isoform-only layer builds one family of 1,530-4,180 units and its related share falls to 0.36. The proteins in it are
open frames inside LINE-1 repeat copies carried by transcripts (read by eye on A119b: the L1 ORF2 sequence
`...QDIGMGKDFMSKTPKAMATKAKIDKWDLIKLKSF...` in unrelated genes). Rows 2195 / 2196 used WTC11 r2 / r3 and one gorilla, where
this does not happen (largest 314-389, related share 0.93-0.98). With family transcripts only (`RUSTLE_PROTEINS_OPEN_ALL=0`)
the largest family is 221 / 217 / 87 and the related share 0.987 / 0.994 / 0.998 on A119b / HG002 / WTC11 r1, but the
old-pair recall is 0.209 / 0.123 / 0.043. Mouse related shares (0.32-0.36 on the three tissues) were as low before the fix.

### The strict family table (flagged by the veto / leaving)
| sample | stage loci | flagged / leaving, annotated + blastp, before | after | isoform-only (all open frames), after | family transcripts only (row 2173), before | after |
|---|---|---|---|---|---|---|
| A119b | 4341 | 177 / 71 | 436 / 169 | 385 / 145 | 157 / 59 | 415 / 152 |
| HG002 | 1506 | 74 / 30 | 138 / 51 | 128 / 48 | 63 / 25 | 131 / 48 |
| WTC11 r1 | 714 | 70 / 43 | 128 / 86 | 125 / 85 | 56 / 37 | 126 / 86 |
| WTC11 r2 | 750 | 46 / 29 | 106 / 62 | 100 / 59 | - | - |
| WTC11 r3 | 823 | 69 / 41 | 138 / 84 | 134 / 86 | - | - |
| gorilla KB3781 | 530 | 35 / 14 | 64 / 23 | 59 / 18 | - | - |
| human testis | 5473 | 165 / 72 | 399 / 167 | 338 / 136 | - | - |
| gorilla testis | 1496 | 111 / 46 | 211 / 99 | 174 / 81 | - | - |
| mouse adrenal | 398 | 14 / 3 | 52 / 13 | 30 / 8 | - | - |
| mouse cortex | 316 | 17 / 3 | 48 / 13 | 41 / 10 | - | - |
| mouse heart | 274 | 9 / 1 | 27 / 9 | 14 / 7 | - | - |
| mouse testis | 1317 | 11 / 3 | 75 / 23 | 32 / 10 | - | - |
| gorilla OR6737 | 1047 | 67 / 22 | 122 / 46 | 113 / 45 | - | - |
The last two columns are the arm of row 2173 (open frames of family transcripts only), which that row ran on A119b, HG002 and WTC11 r1 only; "-" = the arm was never part of the row for that sample. The isoform-only "before" counts are in the result of amendment 2 below.

The veto flags about twice as many loci on human and gorilla and three to seven times as many on mouse; about twice as
many leave. The table costs more recall than recorded: T1 0 of 5 (was 2 of 5), N1, F1, F4 and U4 now fail.

### Looser arms on the fixed units (part 3)
E3 (30 % identity): old-pair recall 0.709 -> 0.833 and 0.702 -> 0.856, related share 0.980 -> 0.099 and 0.973 -> 0.089: FAILS.
R1 (positives as agreement): recall 0.709 -> 0.828 and 0.702 -> 0.835, related share 0.293 and 0.394: FAILS.
R2 (BLOSUM45 / PAM250 against BLOSUM62, decoy floor): recall +0.000 / +0.000 on r2, -0.002 / +0.014 on r3: FAILS.
All three as before; on the fixed units the looser arms do raise recall by 0.12-0.15, at a related share nobody can use.

### Stage test and blastp fallback (part 4)
`tests/pipeline_driver_dispatch.rs::proteins_without_an_annotation_takes_every_open_frame_and_the_exact_alignment`: passes
(28 of 28 in the file; the first run failed on a fault of the test's stub interpreter, not of the pipeline). `PF_ALIGN=blastp`
end to end on WTC11 r2 without `--gff`: exit 0 in 180 s; strict table loci 750, flagged 98, leaving 54 (exact alignment
99 / 58); 59,032 of 59,479 unit pairs of the exact run are in the blastp run (0.992; 0.965 of blastp's).

### For the user to decide (no default was changed)
1. K4 fails: the stage's edge in ape-dated recall over the protein tier is +0.14 / +0.16, not >= +0.20. The protein tier is
   not only the old tier; it also holds most recent pairs. The two tiers stay complementary (K1-K3 hold).
2. The strict table costs more than recorded (N1, F1, F4, U4 fail; T1 0 of 5). It is opt-in; the earlier "harmless" is withdrawn.
3. The isoform-only default (user 2026-12-07) makes one repeat-driven family on deep samples. Options: keep; family
   transcripts only when no annotation is given; or test a repeat filter on the open frames (not built, not tested).
Cost: main job 1.6 node-hours (estimate 1.5), follow-ups about 0.15.

## Amendment 1 (2026-12-07, written before the job below was read): the pair ages of row 2125
Row 2125's family comparison and pair ages (`docs/PREREG_rule_ages_2026-12-04.md`) were made with the same unit code.
The measure is repeated unchanged (script `r2125_rule_ages/snap/rule_ages_v2.py`, same inputs, same seed) on the fixed
families (`HSA.b.pf.no_open.tsv` of this row). Claims A1, A2, A3 as registered there. Predicted: verdicts unchanged
(A1 holds, A2 fails, A3 holds). Cost: one job of about a minute, under 0.05 node-hours.

### Result of amendment 1 (job 4557860, 44 s): the pair ages of row 2125 on the fixed families
| group | pairs (was) | aligned at all (was) | at 0.90 or more (was) |
|---|---|---|---|
| both rules | 1,031 (715) | 0.952 (0.959) | 0.694 (0.681) |
| protein only | 5,043 (3,553) | 0.089 (0.065) | 0.053 (0.039) |
| RNA only, two proteins that do not link | 282 (195) | 0.571 (0.549) | 0.394 (0.431) |
| RNA only, a locus without a protein | 2,568 (2,926) | 0.738 (0.742) | 0.591 (0.588) |

A1 holds (0.053, bar <= 0.25; 0.911 of the protein-only pairs do not align at all, was 0.935). A2 FAILS (0.694, bar >= 0.75).
A3 holds (0.886 of the protein-less RNA-family loci overlap no annotated protein-coding gene, was 0.83). All three verdicts
as recorded, as predicted.
The family comparison of row 2125 on the fixed units is in `docs/PREREG_rule_ages_2026-12-04.md` (protein families outside the RNA families 1,740 / 1,595, were 1,412 / 1,035).

### Which pairs the strict table removes (description, job 4557863; redo of `docs/partner_genes/STRICT_REMOVED_PAIRS_2026-12-06.md`)
Removed / present in the stage, per sample (unrelated; true), strict table on the fixed units: A119b 41 / 111; 56 / 1,385.
HG002 7 / 22; 5 / 182. WTC11 r1 17 / 19; 6 / 146. r2 15 / 24; 7 / 139. r3 8 / 13; 4 / 156. Testis 42 / 113; 61 / 1,722.
Distinct removed pairs 153: 73 unrelated, 7 related at an older level, 73 true (before the fix 105: 72, 6, 27). The
unrelated pairs removed are the same ones (MTPAP and AC005154.5 leaving GOLGA; the mixed family of RPL39L, OR52A1, TRDN,
HHLA1, TFPI on WTC11). The true pairs removed rise from 27 to 73: GOLGA2 still leaves in five of six samples, and two new
genes leave on the two testis-rich samples, GAGE10 and PAGE1, each taking 35 true pairs per sample. So on the fixed units
the rule removes as many true pairs as unrelated ones. Table: `strict_removed_pairs_fixed_units_2026-12-07.tsv`
(workspace `r2201_protein_tier_fixed/removed`). Not redone: the trace of why GOLGA2 leaves and PKD1 / NOTCH2NL stay.

### Search for pre-fix citations (2026-12-07)
Every file under `docs/` (archive excluded), the pipeline header and the memory directory was searched for rows 2164-2176, 2123 / 2125 counts and the protein tier. Corrected beyond the rows above: `PREREG_rule_ages_2026-12-04.md`, `PREREG_transcript_proteins_2026-12-04.md`, `PROTEIN_AND_RNA_FAMILIES.md`, `ADVISOR_QUESTIONS.md` N24, `partner_genes/STRICT_REMOVED_PAIRS_2026-12-06.md`, register rows 2123 / 2125. The published advisor page (artifact 5398f805, private to the user) is corrected too: figure, comparison table and the first three test rows on the fixed units, with a dated note; the earlier version stays in its history.

## Amendment 2 (2026-12-07, written before the job below was read): a "before" for the isoform-only arm
The isoform-only arm (every open frame + exact alignment) existed before the fix only on WTC11 r2 / r3 and gorilla OR6737,
so the table above has no "before" for the other ten samples. It is made now with the pre-fix script
(`r2195_isoform_protein_layer/snap/protein_families.py`) on the same open-frame proteins (`$t.o.*` of this row): tier,
strict table and scores as for the other arms, tables `$t.ob.*`. No claim is judged on it. Predicted: old-pair recall
0.2-0.4 lower than after the fix, as on the three samples that had both. Cost: about 0.6 node-hours.

### Result of amendment 2 (job 4557890, 0.26 node-hours): the isoform-only arm before the fix
The ten "before" cells of the isoform-only rows in the tier table above are now filled (pre-fix script on the same
open-frame proteins; WTC11 r2 / r3 and OR6737 had them from rows 2195 / 2199). Old-pair recall rises by 0.11-0.57 with
the fix (predicted 0.2-0.4: right on four samples, smaller on A119b, HG002 and human testis, larger on the mouse tissues).
The repeat-driven family is NEW with the fix: before it the largest isoform-only family on A119b / HG002 / human testis
was 383 / 350 / 384 units and the related share 0.956 / 0.920 / 0.959; after it 3,972 / 1,530 / 4,180 and 0.37 / 0.36 /
0.36. Loci with a single coding transcript had no unit before, and those are the ones whose only frame lies in a LINE-1
copy. Strict table of the isoform-only arm, flagged by the veto / leaving, before -> after:
| sample | before the fix | after the fix |
|---|---|---|
| A119b | 165 / 65 | 385 / 145 |
| HG002 | 65 / 25 | 128 / 48 |
| WTC11 r1 | 60 / 41 | 125 / 85 |
| gorilla KB3781 | 30 / 8 | 59 / 18 |
| human testis | 152 / 67 | 338 / 136 |
| gorilla testis | 96 / 40 | 174 / 81 |
| mouse adrenal | 7 / 1 | 30 / 8 |
| mouse cortex | 15 / 4 | 41 / 10 |
| mouse heart | 4 / 1 | 14 / 7 |
| mouse testis | 5 / 1 | 32 / 10 |
| WTC11 r2 | 42 / 26 | 100 / 59 |
| WTC11 r3 | 66 / 40 | 134 / 86 |
| gorilla OR6737 | 56 / 20 | 113 / 45 |

## Amendment 3 (2026-12-07, written before the job below was read): the hand reading redrawn, the last strict cells
The forty hand-read families of row 2125 (`sample.py`, seed 0) were drawn on the first units. They are redrawn with the
same script and seed on the fixed families (`HSA.b.pf.no_open.tsv`, `HSA.b.pf.blastp.tsv`) and read the same way (names,
protein lengths, blastp hits). Description, no bar. Predicted: no protein-only family is one gene with itself; most are
old paralogs; most unlinked RNA families hold a truncated copy. The same job builds the pre-fix isoform-only strict table
of WTC11 r2 / r3 and OR6737 from row 2195's veto tables. Cost: under 0.05 node-hours.

### Result of amendment 3 (job 4557938)
The pre-fix isoform-only strict tables of WTC11 r2 / r3 and OR6737 (from row 2195's veto tables) are added to the table of amendment 2: 42 / 26, 66 / 40, 56 / 20. Their pre-fix largest families (188, 266, 341) are from row 2195's own tier logs.
Forty families redrawn on the fixed units (row 2201, amendment 3; `sample.py`, seed 0, `r2201_protein_tier_fixed/sample/sample.txt`;
names, protein lengths, blastp hits), read 2026-12-07:
- 20 protein-only families: 20 real old paralog pairs or triplets (PXDN / PXDNL, HSPH1 / HSPA4 / HSPA4L, PHB1 / PHB2,
  EAF1 / EAF2, SMARCD1 / 2 / 3, INTS6 / INTS6L, ADGRL1 / 2 / 3, LNX1 / LNX2, U2AF1 / U2AF1L4, CD151 / TSPAN11, GCA / SRI,
  LRP5 / LRP6, MACF1 / DST, TBC1D15 / TBC1D17, KCTD2 / 5 / 17, EIF1 / EIF1B, ABCD1 / ABCD2, S100A2 / A4 / A6, ZCCHC12 /
  ZCCHC18, CACNA2D3 / CACNA2D4; 50 to 92 % protein identity). None is one gene with itself. In one (CACNA2D4) the gene
  lies under two units that share no coding base; they do not link to each other, both link to CACNA2D3.
- 20 RNA families whose proteins do not link: 12 hold a truncated copy whose protein matches at 76 to 98 % identity but
  covers under 35 % of the longer protein (8 named pseudogenes: CD177P1, PMS2CL, SUZ12P1, AMZ2P1, PARGP1, ANAPC1P2,
  RABGEF1P2, the GLUD1 pseudogene; also PRDM7 against PRDM9), 7 show no protein similarity (DND1P1, a 30 aa and a 36 aa
  protein, DISP1 with RAB40A, TOGARAM1 with ERVW-1: unrelated genes or a link outside the coding sequence), 1 is a real
  paralog pair under the 50 % identity floor (BEX2 / BEX4, 38 %).
Before the fix (first units): 12 real and 8 one gene with itself; 14 truncated and 6 without similarity. Predicted for
the redraw: no gene with itself, mostly old paralogs, mostly truncated copies: right.

### Fresh pre-fix rerun of the isoform-only arm on WTC11 r2 / r3 and OR6737 (job 4557943, 0.15 node-hours)
The "before" of these three samples had been taken from row 2195's tables. It is now rerun with the pre-fix script as on
the other ten samples (`before/{wtc2,wtc3,or}.ob.*`). The families are the same partition as row 2195's (6,407 / 7,599 /
8,856 families, identical member sets; only the family labels differ). Old-pair recall 0.198 / 0.359 / 0.359, related
share 0.997 / 0.995 / 0.988, largest family 188 / 266 / 341, strict table 42 / 26, 66 / 40, 56 / 20: every value equals
the one already in the tables above.

### Second search for pre-fix citations (2026-12-07)
Every pre-fix value of `judge.tsv` and `tier.tsv` that differs from its post-fix value (plus the family counts of row
2125 and the old strict counts; 91 patterns) was searched in `docs/` (archive excluded), `tools/`, `bench/`, `src/`,
`tests/`, the memory directory and `RUNS_INDEX.md`. 32 files hold such a value beside this topic's words; 22 carry the
row 2201 correction; the other 10 (`LEDGER_O1.md`, `seeded_family_definition.md`, `DATA.md`, the pipeline, five bench
notes, `src/family.rs`) share a number by chance: no line there has a pre-fix value of this line of work (the one line
in `LEDGER_O1.md` is register 1457's own "protein rule"). The sixteen documents whose result sections keep pre-fix
numbers as the record of what was run now open with a read-first notice that points to the correction.

### Third pass over the citations (2026-12-07)
- The live documents now state only fixed-unit numbers: `PROTEIN_AND_RNA_FAMILIES.md` (section 3 rewritten), the advisor
  note N24, the advisor page and its local source `bench/pan_graph/protein_rna_page.html` (found on this pass; it was not
  in the earlier searches, which skipped `.html`), and the memory entries.
- The sixteen records (thirteen pre-registrations of 2026-12-06, the two of 2026-12-04, the removed-pairs description)
  now put "Result on the fixed units" first; the pre-fix result text follows under a heading that begins SUPERSEDED.
  The sixteen register rows open with a SUPERSEDED IN PART flag and end with the correction.
- `docs/archive/` searched with the same patterns: two lines of 2026-09 share a number, neither is about this work.
- Left on purpose: the pre-fix numbers inside sections marked SUPERSEDED and in the "before" columns of this document.
  They are the record of what was run and the old-versus-new table itself; deleting them is the user's decision.
  USER RULING 2026-12-07 (question dialog): KEEP them, marked SUPERSEDED; nothing is deleted. The published advisor
  page was checked after its edits (markup balanced, the four bars sum to 100, no pre-fix value left).

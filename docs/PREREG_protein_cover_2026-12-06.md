# Pre-registration, row 2166: coverage in the protein tier, so that proteins sharing only a domain are not one family (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

Goal of 2026-12-05; user, 2026-12-06: "we should somehow include coverage so domain sharers don't inflate the
counts". Written before any coverage arm was computed and before the result of row 2165 was read.
Workspace `r2166_protein_cover`; `bench/pan_graph/protein_families.py` with `PF_COVER` (default 0.35 = Yoo's rule).

## The rule today and the arms
An edge of the protein tier is a blastp hit of at least 50 % identity whose alignment covers at least 0.35 of the
LONGER protein (so of both). At 0.35 two proteins that share one domain are joined, and single linkage chains them:
row 2164 had one family of 372 zinc-finger units making 69,000 of 69,731 pairs.
Arms, same blastp tables, only the coverage floor changes:
- **0.50 (headline):** the alignment covers at least half of both proteins. Half is the floor this project already
  uses for two things being "the same" (exon share of the stage's edge, mutual half cover of copy-table members).
- 0.80 (reported): near full length.
Not tuned: both values are fixed here; no other value is tried.
Known limit, stated beforehand: one alignment segment per pair (the best), so a pair whose similarity is spread
over several segments is under-covered.

## Claims (WTC11 r2 and r3, the samples of row 2165; a claim holds when it holds on both)
- V1 (less chaining). The largest protein family at 0.50 has at most half the units it has at 0.35.
- V2 (the relatives stay). Recall of pairs dated Simiiformes to Eutheria at 0.50 is at least 0.80 of the recall at
  0.35.
- V3 (fewer inflated pairs). The number of predicted gene pairs at 0.50 is at most half the number at 0.35.
- V4 (still relatives). At least 0.95 of the pairs at 0.50 are related by a truth source (as K1 of row 2165).
Reported: the same on A119b, HG002, WTC11 r1 (seen at 0.35 in row 2164) and gorilla OR6737; arm 0.80; precision at
the Eutheria level; wide recall of "either tier" with the stage.

## Predicted
V2 and V4 hold. V1 and V3 fail: zinc-finger proteins are alike over most of their length (a KRAB box and a run of
fingers), so half coverage will not separate them; I expect the largest family to stay above half its size.

## Reading
V1 to V4 hold: 0.50 replaces 0.35 in the protein tier, proposed to the user with row 2165. V2 fails: coverage costs
the old relatives the tier exists for, and stays opt-in. V1 / V3 fail with V2 holding: coverage is harmless but does
not cure the chaining; the cure must be the clustering (families built by something other than single linkage).

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): V1 FAILS (0 of 2; before FAILS, 0 of 2); V2 HOLDS (2 of 2; before HOLDS, 2 of 2); V3 FAILS (0 of 2; before FAILS, 0 of 2); V4 HOLDS (2 of 2; before HOLDS, 2 of 2). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| V1 | largest family at cover 0.50 <= half of that at 0.35 | WTC11 r2 | 190 -> 177 | 312 -> 291 | fails |
| V1 | largest family at cover 0.50 <= half of that at 0.35 | WTC11 r3 | 270 -> 252 | 357 -> 330 | fails |
| V1 | largest family at cover 0.50 <= half of that at 0.35 | **VERDICT (needs 2 of 2)** | 0 of 2 | 0 of 2 | **FAILS** |
| V2 | old-pair recall at 0.50 >= 0.80 of that at 0.35 | WTC11 r2 | 0.243 -> 0.241 | 0.757 -> 0.738 | holds |
| V2 | old-pair recall at 0.50 >= 0.80 of that at 0.35 | WTC11 r3 | 0.406 -> 0.370 | 0.747 -> 0.691 | holds |
| V2 | old-pair recall at 0.50 >= 0.80 of that at 0.35 | **VERDICT (needs 2 of 2)** | 2 of 2 | 2 of 2 | **HOLDS** |
| V3 | predicted pairs at 0.50 <= half | WTC11 r2 | 18959 -> 16655 | 51589 -> 45189 | fails |
| V3 | predicted pairs at 0.50 <= half | WTC11 r3 | 37251 -> 32687 | 65901 -> 56981 | fails |
| V3 | predicted pairs at 0.50 <= half | **VERDICT (needs 2 of 2)** | 0 of 2 | 0 of 2 | **FAILS** |
| V4 | related share at 0.50 >= 0.95 | WTC11 r2 | 0.997 | 0.998 | holds |
| V4 | related share at 0.50 >= 0.95 | WTC11 r3 | 0.998 | 0.998 | holds |
| V4 | related share at 0.50 >= 0.95 | **VERDICT (needs 2 of 2)** | 2 of 2 | 2 of 2 | **HOLDS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553272, `r2166_protein_cover/*.{old,wide,ape}.txt`, `*.tier.log`)

| claim (0.35 -> 0.50) | WTC11 r2 | WTC11 r3 | result |
|---|---|---|---|
| V1 largest protein family, units (bar: at most half) | 190 -> 177 | 270 -> 252 | FAILS |
| V2 recall of pairs dated Simiiformes to Eutheria (bar: 0.80 of before) | 0.243 -> 0.241 | 0.406 -> 0.370 | HOLDS |
| V3 predicted gene pairs (bar: at most half) | 18,959 -> 16,655 | 37,251 -> 32,687 | FAILS |
| V4 pairs related by a truth source (bar 0.95) | 0.997 | 0.998 | HOLDS |

As predicted: **half coverage is harmless and does not cure the chaining.** Registered reading: the cure must be the
clustering. `PF_COVER` stays opt-in, default 0.35.

Reported, arm 0.80 (near full length), 0.35 -> 0.80:

| sample | largest family | predicted pairs | old-pair recall | wide recall | precision (Eutheria truth) |
|---|---|---|---|---|---|
| A119b | 372 -> 222 | 69,731 -> 26,804 | 0.415 -> 0.326 | 0.563 -> 0.390 | 0.021 -> 0.037 |
| HG002 | 349 -> 198 | 61,633 -> 20,453 | 0.613 -> 0.545 | 0.556 -> 0.446 | 0.007 -> 0.017 |
| WTC11 r1 | 271 -> 132 | 37,730 -> 9,926 | 0.336 -> 0.264 | 0.351 -> 0.268 | 0.006 -> 0.017 |
| WTC11 r2 | 190 -> 81 | 18,959 -> 4,101 | 0.243 -> 0.177 | 0.245 -> 0.179 | 0.007 -> 0.025 |
| WTC11 r3 | 270 -> 144 | 37,251 -> 11,466 | 0.406 -> 0.339 | 0.373 -> 0.301 | 0.007 -> 0.017 |
| gorilla OR6737 | 345 -> 220 | 55,910 -> 22,606 | 0.385 -> 0.343 | 0.386 -> 0.325 | 0.006 -> 0.012 |

Even at 0.80 a family of 81 to 222 units remains: zinc-finger proteins align over nearly their whole length, so they
are not domain sharers in the coverage sense, and coverage alone cannot split them. 0.80 costs a fifth to a quarter
of the wide recall for a pair count cut to a third.

Correction to row 2165: its text gave the largest family on WTC11 r2 / r3 as 339 to 345 units; those were the
gorilla's lines of the log. The right figures are 190 (r2) and 270 (r3). No claim depended on it.

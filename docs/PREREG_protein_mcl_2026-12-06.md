# Pre-registration, row 2167: the protein tier clustered by MCL instead of single linkage (2026-12-06)

Goal of 2026-12-05; follows row 2166 (coverage does not cure the chaining; registered reading: the cure must be the
clustering). Written before the run. Workspace `r2167_protein_mcl`; `protein_families.py` with `PF_CLUSTER=mcl`
(default unchanged: components).

## Arm
Same blastp tables and the same edge rule (50 % identity, 0.35 of the longer protein). Families = MCL on the unit
graph, edge weight = identity x share of the longer protein covered (best hit of the pair), inflation 2.0: the
clustering and the inflation of the stage (`bench/mcl_port.py`), nothing tuned, no second inflation tried.

## Claims (WTC11 r2 and r3, against the components of row 2165; a claim holds when it holds on both)
- M1 the largest family has at most half the units.
- M2 recall of pairs dated Simiiformes to Eutheria is at least 0.80 of the components'.
- M3 predicted gene pairs are at most half.
- M4 precision against the Eutheria-level truth is at least twice the components'.
Reported: the same on A119b, HG002, WTC11 r1, gorilla OR6737 and gorilla KB3781 (not yet used on the protein tier);
wide recall of either tier with the stage; related share.

## Predicted
M2 holds. M1, M3, M4 fail: the zinc-finger genes form a dense graph (they align over nearly full length, row 2166),
and MCL keeps dense graphs whole.

## Reading
M1 to M4 hold: MCL replaces components in the protein tier and the two tiers go to the user. M1 / M3 fail: the large
family is one densely related family by every measure available here (coverage, clustering, HGNC group), the low
precision is the truth's level and not chaining, and the protein tier is reported as it is with that stated.
M2 fails: MCL cuts real old relatives and is not used.

Disclosure, before the commit: the smoke test of the switch (does it run, is the default partition unchanged) printed
one figure of the arm, the largest family on WTC11 r2 (167 units against 190). Claims, bars and prediction above were
written before it and are unchanged.

## Result (2026-12-06, job 4553294, `r2167_protein_mcl/*.{old,wide,ape}.txt`, `*.mcl.tier.log`)

| claim (components -> MCL) | WTC11 r2 | WTC11 r3 | result |
|---|---|---|---|
| M1 largest family, units (bar: at most half) | 190 -> 167 | 270 -> 242 | FAILS |
| M2 old-pair recall (bar: 0.80 of before) | 0.243 -> 0.214 | 0.406 -> 0.343 | HOLDS |
| M3 predicted pairs (bar: at most half) | 18,959 -> 14,906 | 37,251 -> 30,144 | FAILS |
| M4 precision against the Eutheria truth (bar: twice) | 0.007 -> 0.009 | 0.007 -> 0.007 | FAILS |

As predicted. Reported, largest family components -> MCL: A119b 372 -> 332, HG002 349 -> 319, WTC11 r1 271 -> 243,
gorilla OR6737 345 -> 313, gorilla KB3781 (new on this tier) 328 -> 304. KB3781, components: old-pair recall
0.028 (stage) -> 0.491, wide recall 0.203 -> 0.608 with either tier, related share 0.993.

Registered reading: **the large family is one densely related family by every measure available here** (coverage up
to 0.80, MCL, one HGNC group); the tier's low precision against the Eutheria-level truth is the level of that truth,
not chaining. MCL is not adopted (`PF_CLUSTER` stays opt-in); the protein tier is reported with components and this
limit stated. Its pair count is dominated by that one family and should not be read as a count of duplications.

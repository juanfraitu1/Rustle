# PREREG row 2140: do the crossings of family, SD block and duplicon hold on the current stage? (2026-12-05)

User: "can we preregister tests or modules that apply these findings?" (after `docs/NESTING_FAMILY_SD_DUPLICON.md`).
That document's numbers come from one stored table (CHM13 v1.0, annotation members). This row repeats them on what
the pipeline produces today. Written before any hierarchy table of this row exists. Workspace
`r2140_nesting_on_stage`.

## Run (frozen)
For A119b, HG002, WTC11 r1 (the family runs of rows 1920, 1931, 2015): `mcl_families --emit-hierarchy` on the
stage's own inputs and parameters (`PREFIX.fam.params.tsv`), with `--hierarchy-sd ~/data/chm13/chm13v2.0.fa.sedef.bed`
and `--hierarchy-duplicons` = the public DupMasker track of T2T-CHM13 v2.0 (to be fetched; not on this cluster).
Check first: `fam.clusters.tsv` byte-identical with and without the flag (else stop: not the same families).
Then `bench/pan_graph/nesting_check.py` on each `.hierarchy.members.tsv`, unchanged.
**If the DupMasker v2.0 track cannot be obtained, the row is NOT RUNNABLE.** The sedef-rs duplicons (`--sd-cache`)
are not a substitute (row 1280: not adopted).

## Claims (each must hold on all three samples)
- **N1 a gene is a path of duplicons:** >= 0.40 of members with >= 2 exons carry >= 2 duplicons. Stored table: 0.50
  of all members. Predicted: holds.
- **N2 duplicons cross families:** of duplicons carried by >= 2 members, >= 0.25 are in >= 2 families. Stored: 0.39.
  Predicted: holds.
- **N3 SD blocks hold several families:** of SD blocks with a member, >= 0.40 hold >= 2 families. Stored: 0.60.
  Predicted: uncertain; fails on WTC11 r1 (few expressed families, 132).
- **N4 sharing a duplicon is not the family:** of member pairs that directly share a duplicon, <= 0.85 are in one
  family. Stored: 0.758. Predicted: holds.
Headline = N1 and N2 and N4 (the statement "the levels do not nest"); N3 reported beside.

## If the headline holds (module candidate, the user's call; not part of this row)
An opt-in driver stage `hierarchy` (the flag behind `rustle_pipeline.sh`, tracks as arguments, tables beside the
family tables), with `nesting_check.py` as its summary. Human only until a duplicon source exists for apes.

## Limits stated beforehand
Human, three samples already used for other rules (no rule is tuned here: the claims are fixed counts). Members are
expressed loci, so families and blocks without expression are absent. DupMasker and SEDEF are external tracks.

## Result (2026-12-05): N4 holds; N1, N2 FAIL on WTC11 r1 (I predicted both to hold: wrong); N3 FAILS on two; headline FAILS
Track: no DupMasker file in v2.0 coordinates is public where I looked (T2T annotation bucket, UCSC hs1). Used
`chm13_v1.1_plus38Y.duplicons.bed` of Zenodo record 5501711 (Vollger 2022; md5 7ff7c8a3ded2fbcc12d19dd04ee903ac),
chrY and chrM dropped: v2.0 is v1.1 plus a new Y, so chr1 - 22 and X share coordinates (every interval lies inside
the v2.0 chromosome lengths; the identity of the two releases there is taken from the T2T release notes, not
checked base by base). A deviation from "the v2.0 track", decided before any table existed. Check passed:
`clusters.tsv` byte-identical to the stage's on all three (and on WTC11 r2, r3 for row 2141).

| claim | A119b | HG002 | WTC11 r1 |
|---|---|---|---|
| members / families | 6,101 / 1,320 | 2,173 / (stage's) | 499 / 139 |
| N1 spliced members with >= 2 duplicons (>= 0.40) | 1,891 of 4,311 = 0.439 | 731 of 1,424 = 0.513 | 182 of 488 = **0.373** |
| N2 shared duplicons in >= 2 families (>= 0.25) | 533 of 1,319 = 0.404 | 190 of 574 = 0.331 | 47 of 239 = **0.197** |
| N3 SD blocks with >= 2 families (>= 0.40) | 377 of 875 = 0.431 | 163 of 447 = **0.365** | 50 of 230 = **0.217** |
| N4 duplicon-sharing pairs in one family (<= 0.85) | 0.642 | 0.814 | 0.696 |

Reading: every crossing is there on every sample, but its size follows how many families a sample expresses. On the
two large samples the stored table's picture repeats (N1, N2, N4 hold); on the small one (139 families) a third of
spliced members span two duplicons and a fifth of shared duplicons cross families. "The levels do not nest" stands
as a statement about the genome (stored table) and about deep samples; the registered sizes do not hold on a
shallow sample. New: on reads, direct duplicon sharing covers only 0.51 / 0.81 / 0.06 of family pairs (stored table
0.91): expressed families are often joined without a shared DupMasker duplicon (2,052 of 6,101 A119b members carry none).
Module: the headline failed, so no `hierarchy` driver stage is proposed from this row.

# PREREG: are row 1823's "new copy" molecules the individual's own sequence or read error? (register 2050, 2026-12-01; test E of `CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`)

## Current state
Registered before any result. RUN 2026-12-01 (job 4532092): E1 FAILS, prediction wrong: own 0.094 of 404 NEW v 0.246 of 280 CONTROL. `r2050_new_copy_check/result.txt`. All four quarters (job 4532648, `q4/result.txt`): own 0.103 of 807 v 0.251 of 549, same verdict.

## Question (user, 2026-12-01)
copy_phasing (Strainy port) sent 807 clear-lead HG002 molecules of reference copies to new copies (row 1823). Real alleles /
copy differences of HG002, or clusters of read errors?

## Method
Row 1823's pooled run (`goal_multicopy_dev/cc_all`: `run.o2.tsv`, `truth.tsv`, `tie_split.tsv`). Only the two quarters whose
BAMs are on Fritz (`r1796_famwise_origin/hg_seen`, `hg_held`; the other two are on PSU only) -> about half the 807.
Population: truth kind 'one', clear lead on ms. NEW = assigned new:N; CONTROL = the same families' other such molecules.
Each read: CHM13 primary NM against the best NM on HG002 v1.1 mat / pat (splice:hq --eqx). own = hap NM <= CHM13 NM - 2.
Script `bench/o2_truth/new_copy_check.py`.

## Claims
- E1 the new copies are mostly the individual's own sequence: own share of NEW >= 0.50 AND >= 2 x the CONTROL's.

## Prediction
E1 HOLDS on the first half (row 2010 follow-up: most false calls are second-haplotype alleles); the 2 x margin is uncertain
because control reads of the same copies carry the same alleles. If NEW is no more 'own' than CONTROL, the new-copy call
is not about the read's sequence. Low confidence.

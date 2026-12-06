# Pre-registration, row 2185: o2's families run reusing the alignments of the families stage (2026-12-06)

Speed goal of 2026-12-06 (`docs/PERFORMANCE.md`). Written before the switch was built or run. Workspace `r2178_pipeline_speed`.
(Rows 2177 to 2184 belong to another session's working copy; this row takes 2185.)

## What
Stage o2's multi-copy step runs families on PREFIX.gtf + the floor-1 candidates: an all-vs-all of 30 k loci on mouse testis
(about 100 s), of which 17,291 are byte for byte the loci the families stage already aligned (checked: every main locus is
in the union with the same name and sequence; no result of the variant was looked at).
Opt-in `RUSTLE_O2_REUSE=1`: for that run minimap2 is called through `tools/mm2_reuse.sh`, which aligns only the loci the
families stage did not have (as queries, against all loci of the union, both directions allowed, then one record set per
pair as `-X` would give), and adds the families stage's records of the pairs it did have. `mcl_families` itself is unchanged.
Not identical by construction: a record depends on the index it was made with, and a pair may be aligned in the other
direction.

## Samples
Mouse testis (ENCFF211PZS) and human WTC11 r2, the two samples of the speed work; default run against the switch, same node.

## Claims (each holds or fails; both samples)
- U1 the rescued loci (`PREFIX.multicopy.tsv`, gene ids): Jaccard with the default's set >= 0.99.
- U2 `PREFIX.o2.gtf` transcripts: Jaccard of transcript ids with the default >= 0.99, and the o2_status labels of the shared
  ones agree on >= 0.99.
- U3 wall of the o2 stage falls by at least 0.20.

## Predicted
U3 holds (queries 0.42 of the loci). U1 and U2: I expect 0.99 or more, not 1.0.

## Reading
All hold: the switch stays as an opt-in and goes to the user for the default. U1 or U2 fails: the records differ enough to
change the product; closed. U3 fails: not worth a second code path; removed.

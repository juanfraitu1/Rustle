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

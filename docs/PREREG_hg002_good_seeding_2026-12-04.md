# PREREG row 2114: does the old seeding bring back HG002's earlier family figure? (2026-12-04)

User, after rows 2105 / 2109 ("lets check HG002 with the old seeding and why A119b loses precision so quickly").
Workspace `r2114_hg002_good_seeding`.

## Known before this run (from files, no new run)
- The earlier HG002 table (`r1931_hg002_sequences/hg/g.fam.copies.tsv`, 2026-11-23) rescored with today's
  scorer still gives 0.912 / 0.734 (694 true pairs, 67 false); row 2104's table gives 0.749 / 0.425 (182, 61).
  So the scorer and the truth did not change: the run did.
- 528 true pairs are in the earlier table and not in today's, 16 the other way. By gene name: USP17L 486,
  TBC1D3 25, NPIPB 6, others 11. The HG002 difference is one tandem array (USP17L, chromosome 4).
- The earlier run: `assemble --seed-pool good` + `families`, with `RUSTLE_ONEREAD_TIER=0 RUSTLE_EARLYENDS=0
  RUSTLE_CAPSTARTS=0` and the code of 2026-11-23. Same edge rule (exon share 0.5), same SD table.

## What runs
`all --seed-pool good --to families` on HG002 (CHM13) at today's HEAD, scored as rows 2104 / 2105. One job.

## Bar (fixed before the count)
- **G1:** precision and recall each within 0.02 of 0.912 / 0.734.
- If G1 fails: report how many USP17L pairs come back; the three switches above and the code changes since
  2026-11-23 are then the suspects, not tested here.

## Prediction
G1 holds (moderate confidence: on A119b the same switch returned the testis arrays).

## Cost
About 1 to 1.5 node-hours.

## Current state
Registered; job submitted 2026-12-04. No count of the new run yet.

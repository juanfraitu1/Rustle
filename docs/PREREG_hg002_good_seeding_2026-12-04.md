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
Run 2026-12-04 (job 4548222, 1 h 44 min = 1.7 node-hours).

**G1 FAILS (predicted to hold: wrong).** HG002 with `all --seed-pool good` at HEAD: 0.770 / 0.457
(204 true pairs, 61 false), against 0.749 / 0.425 with `own` and 0.912 / 0.734 in the earlier run.
USP17L pairs that come back: 0 of 486.

Where they are lost (member funnel of the new run): of the 34 USP17L genes of the earlier table, 3 have
primary reads and all are `no_model`; the others have secondary records only. Members with secondary records
only that get a model: 10 of 410 in this run. So the array's copies are not assembled; the family stage never sees them.

A difference found in the settings, NOT tested: the `assemble` child of `all --seed-pool good` now seeds at
AS >= 0.99 x best (`x.assemble.seed_env`); the earlier run seeded at 0.98 (cutoff changed 2026-12-01). The
A119b run of row 2105 also ran at 0.99 and got its testis arrays back, so 0.99 is not enough to explain HG002
by itself; the other suspects are the three switches of the earlier run (`RUSTLE_ONEREAD_TIER=0`,
`RUSTLE_EARLYENDS=0`, `RUSTLE_CAPSTARTS=0`) and the code since 2026-11-23.
Consequence for row 2105: "`good` seeding" there means pool good at cutoff 0.99, not the 0.98 of the headline runs.

## After the fact (2026-12-04; user: "lets check where is USP17L lost")
- Lost at the ASSEMBLY. Transcripts in the array (chr4 9.12 - 9.39 Mb): earlier run 47 (two exons, 2 - 3 reads
  each, 37 copies in one family); this row's run 2 (long, across the array), none in a family.
- Reads: 26 primary alignments in the region; 32 reads carry >= 10 records there (about 50 each). Their 1,592
  records by score against the read's best: 290 at >= 0.99, 557 between 0.98 and 0.99, 745 below 0.98.
- Confirmed by a run (job 4548526, `chr4.sbatch`, `assemble --seed-pool good --contig chr4` at HEAD, nothing
  else changed; 1.4 node-hours, I had said well under one): cutoff 0.99 -> 2 transcripts in the array,
  cutoff 0.98 -> 47. **The cutoff of 2026-12-01 is the cause; the three switches are not needed to explain it.**
- Reading: the 486 USP17L pairs of the earlier figure rest on about 26 molecules placed at 37 copies. They are
  true pairs by the truth set, but most of those copies have no read of their own.
The family figure at 0.98 / 0.97 / 0.95 whole-genome: row 2119.

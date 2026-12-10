# PREREG row 2258: the orphaned stratum of O3 on real reads, and recall of `flag` and `candidates` (2026-12-09)

User 2026-12-09 ("lets try 1 and 2" of the audit of parked and untried approaches): the one O3 blocker never attempted.
`THESIS_OBJECTIVES.md` (STATUS 2026-12-08): the ORPHANED stratum has no figure on real reads, its detector `candidates` is
opt-in and was not rerun, recall of the default stage `flag` is not measured. No default changes; nothing is committed.

## Step 0 (existing files of row 2219, before this text; job 4590528, `r2258_o3_orphaned/step0.tsv`)
Fate of each removed copy's reads on the reduced reference (KB3781, parts 0-2 of `hide_real.py`, 98 copies with >= 10
reads). No detector output was read.
- Unmapped share per copy: median 0.000, 90th percentile 0.018, largest 0.240. ORPHANED as defined in row 2219 amendment 1
  (>= half of the reads unmapped) = 0 of 98, and no copy is near it.
- Reads whose primary covers under half of the read: >= 0.25 of the reads in 8 copies. With unmapped reads added, six copies
  have >= 0.5 of their reads without a place for most of their length (0.76-1.00; the next copy has 0.27):
  MCL67, MCL29, MCL34, MCL80, MCL58, MCL62. Called STRANDED below. The cut 0.5 was set after seeing this gap.
- So a removed family copy's reads are placed at a sister copy, whole (92 copies) or in part (6); the August simulation's
  orphaned class (0.927 of reads unmapped) does not occur among family copies on real reads.

## Run (fixed before any detector number)
Per part of row 2219 (`B.0-2`: `ref.fa` with the copies set to N, `masked.bam` = the regions' reads with the removed
copies' reads realigned to it, `sub.gtf`), today's binaries, no setting changed:
- `flag`: `missing_copy_flag --bam masked.bam --fasta ref.fa --loci sub.gtf` (scan, then align + verdict on a splice
  index of `ref.fa`), as the driver's stage calls it.
- `candidates`: `candidate_copies` at the driver's defaults on `masked.bam`, the copy table and sequences of the KB3781
  run of row 2219 with the removed copies taken out.
- Beside them, from row 2219's files: rule L (`calls.N.tsv`).
A removed copy (>= 10 reads) is FOUND by `flag` when a locus with verdict `reference_absent_candidate` holds >= 10 of its
reads as primaries; by `candidates` when a flagged candidate's clusters hold >= 10 of its reads; by rule L as in row 2219
amendment 1 (>= 10 reads in a call). Nothing-removed side: loci of `sub.gtf` with no primary of a moved read (`flag`),
families without a removed copy (`candidates`).

## Bars (mine; the user asked for the run, not for these numbers)
- F1: `flag` finds >= 0.30 of the 98 removed copies.
- F2: `flag` marks <= 0.05 of the loci where nothing was removed (row 2219 A2 on the whole sample: 0.016 / 0.005).
- C1: `candidates` finds >= 0.30 of the 98.
- C2: `candidates` flags a candidate in <= 0.10 of the families where nothing was removed.
- Stranded copies (6): found by each of the three, reported as counts; too few for a bar.
- Wall limit 1 h 30 for the three parts on one node; a part that does not end is a FAIL of its detector.

## Prediction
F1 fails (about 0.2: the stage reads a locus's own mixture, and half of the removed copies are under 0.015 from the sister
that takes their reads); F2 holds. C1 holds (0.3-0.5); C2 FAILS (its no-deletion control failed in October, Amendment 14).
Stranded copies: `candidates` finds most (its nets take poorly placed reads), `flag` and rule L few.
Limits known beforehand: one gorilla, hand-removed copies, the reads outside the regions are not in `masked.bam` (the
attribution pass of `candidates` sees only the regions' reads); "nothing removed" calls may be real differences between
the haplotypes, so F2 and C2 are upper bounds of the false-call rate.

Workspace `r2258_o3_orphaned` (`prep.py`, `score.py`, `run.sbatch`).

## RESULT (2026-12-09, job 4590595, 2,018 s on one node; `r2258_o3_orphaned/copies.tsv`): F1 FAILS, F2 HOLDS, C1 HOLDS, C2 FAILS
All four predictions hold.

| removed copies found | all 98 | absorbed 92 | stranded 6 |
|---|---|---|---|
| `flag` (default stage) | 27 = 0.276 (bar 0.30: FAILS) | 27 = 0.293 | 0 |
| `candidates` (opt-in) | 75 = 0.765 (bar 0.30: HOLDS) | 69 = 0.750 | 6 |
| rule L (row 2219) | 43 = 0.439 | 42 | 1 |
| any of the three | 81 | 75 | 6 |

Where nothing was removed: `flag` marks 19 of 1,332 loci = 0.014 (bar 0.05: HOLDS); `candidates` flags a candidate in 160 of
455 families = 0.352 (bar 0.10: FAILS; 418 flagged candidates in the three parts).

- The orphaned stratum of the August simulation does not occur among family copies on real reads (0 of 98, step 0). Its
  nearest real class, the six stranded copies, is found by `candidates` (6 of 6) and by almost nothing else.
- `flag` is specific and finds about a quarter of removed copies; `candidates` finds three quarters and flags a third of
  the families where nothing was removed. Neither is a call that is probably a copy: "detects, not specific" stands.
- Limits: one gorilla, hand-removed copies; the nothing-removed calls may be real haplotype differences (upper bounds);
  `candidates` saw only the regions' reads; a part took 28-30 min of `candidates` for 185 families.
- Not changed: no default, no stage, `THESIS_OBJECTIVES.md` (the status page's wording is the user's).

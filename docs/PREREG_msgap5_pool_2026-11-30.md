# PREREG row 2003: the seeding pool at an `ms` lead of 5

2026-11-30. Workspace `r2003_msgap5_pool`. Written before any arm was run.

## Why

Row 2002: by the primary's lead on `ms`, reads at 0 and at 1-5 behave like ties (primary right 0.49 and 0.84, 99% and 90%
fit several copies), 6-10 is decided when it can be judged (0.97). Pools cut at 0 (row 1951) and at 10 (rows 1942 / 1942b)
were each a trade against today's pool (AS >= 0.98 x best). The cut at 5 is untested. User: try it, and exact ties must
always be accepted.

## Arms

`pool_bam.py --rule` + `--seed-pool all`, then families, multi-copy stage, labels (helper `arm` of row 1942):
A0 `as:0.98` (today's pool, the control), M0 `msgap:0`, **M5 `msgap:5`**, M2 `msgap:10`. All four are run again here with one
snapshot of today's driver, tools and binaries (the cached arms of rows 1942 / 1951 predate several default changes).
Exact ties: every `msgap` rule keeps a secondary whose `ms` equals the read's best; checked on the planted sets
(`tiecheck.py`: exact-tie secondaries in the input = in the pool). The same count is printed for A0, which has no such
guarantee.

## Data (all used before; said)

Planted: seeds 1951-1953, scenarios E and S of row 1942. Real: OR6737, KB3781 (gorilla), A119b, HG002 (human), whole samples
(run times of row 1951 with 64 threads: 28-95 min per arm; here four arms share a node, expected 1-4 h).

## Claims (M5 against A0)

- **P1** planted: isoform precision higher in >= 5 of 6 sets with exact isoforms and expressed copies found not lower.
  Prediction: holds.
- **P2** real: annotated family copies not lower on all four samples. Prediction: FAILS (HG002 at least).
- **P3** real: junction precision not lower on all four. Prediction: holds.
- **P4** M5 keeps at least M0's annotated copies on every real sample. Prediction: holds.

M5 is a candidate for the pool only if P1-P3 hold; the default stays the user's call either way. If P2 fails it is the
third trade on the same line and the pool question is closed.

## Limits

Planted reads equal the reference; real samples judged by annotated copies and junction precision (no truth of
expression); the snapshot of the driver is the working copy of 2026-11-30 (it carries another session's uncommitted edits);
exact-tie check on planted sets only.

## Current state

Registered, not run.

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

Run. Outputs `r2003_msgap5_pool/s195*.txt` (planted), `real.r2003_*.out` (real), arms in `NAME.{A0,M0,M5,M2}/`.

## Outcome

Planted (three seeds; copies found, exact isoforms, units and labels are identical for the four pools in all six sets):

| pool | isoform precision, all expressed | isoform precision, half silent | false copies, half silent |
|---|---|---|---|
| A0 today (AS 0.98) | 0.639 / 0.645 / 0.644 | 0.432 / 0.433 / 0.421 | 48 / 42 / 45 |
| M0 `ms` lead 0 | 0.744 / 0.717 / 0.746 | 0.505 / 0.488 / 0.492 | 34 / 33 / 33 |
| M5 `ms` lead <= 5 | 0.685 / 0.692 / 0.706 | 0.463 / 0.430 / 0.427 | 45 / 38 / 43 |
| M2 `ms` lead <= 10 | 0.664 / 0.676 / 0.679 | 0.445 / 0.409 / 0.413 | 46 / 42 / 43 |

Real (annotated family copies / junction precision / rescued loci):

| sample | A0 | M0 | M5 | M2 |
|---|---|---|---|---|
| OR6737 | 37 / 0.67 / 1,680 | 35 / 0.70 / 961 | 36 / 0.70 / 1,147 | 37 / 0.70 / 1,303 |
| KB3781 | 28 / 0.63 / 514 | 28 / 0.63 / 286 | 29 / 0.68 / 324 | 29 / 0.68 / 375 |
| A119b | 127 / 0.49 / 4,398 | 123 / 0.54 / 2,340 | 127 / 0.52 / 2,891 | 127 / 0.51 / 3,402 |
| HG002 | 37 / 0.45 / 1,584 | 31 / 0.46 / 787 | 33 / 0.47 / 999 | 34 / 0.47 / 1,209 |

- **P1 HOLDS** (5 of 6 sets). **P2 FAILS** (OR6737 36 v 37, HG002 33 v 37). **P3 HOLDS**. **P4 HOLDS**. All as predicted.
- Exact ties: every `msgap` pool keeps all exact `ms`-tie secondaries (six planted sets, counted). Today's AS pool leaves out
  66-156 of 7,038-13,795 (about 1%). Adding the ones lost to intron cost was row 1953 (harmless, nothing gained, not adopted).
- M5 lies between M0 and M2 on every measure: no boundary effect at 5. Third trade on this line; the pool stays AS 0.98.
- Deviation: HG002's four arms on one node ran out of memory in `pool_bam` (job 4524320, 10 h, nothing produced); rerun one
  arm per node.

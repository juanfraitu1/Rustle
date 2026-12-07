# PREREG row 2204: ms as the metric for multimappers, and whether an ms difference lets PSVs assign (2026-12-07)

User goal of 2026-12-07: consolidate the decisions about which multimappers to use; the user's reading is that `ms` is
the better metric, that reads whose alignments tie exactly on `ms` are unresolvable and should all seed and assemble
(a read tied among three members may mean all three produce the isoform), and asks whether any `ms` difference means the
read can be assigned by paralog-specific variants (PSVs). AS stays selectable as a fallback.
Consolidated record (written with this row): `docs/MULTIMAPPER_SELECTION.md`. Workspace `r2204_ms_metric`.

Prior rows this stands on (not re-argued here): 1942, 1951, 1953, 1958, 2003, 2043, 2143 (pools on ms), 1984 (own-evidence
seeding, today's default), 1786, 1954, 2002 (primary against the truth by lead), 2044 (undecidable reads identical over
the read), 2074, 2075, 2111, 2133 (PSV labels and calls).

## Part A: the seeding metric of the main assembly

Arms, all on today's code (one snapshot), stage `assemble` with the pool as a filtered BAM where the driver has no name
for it; every arm keeps every primary:
- T  today: `own:as:0.99:1:0` (a secondary seeds at AS >= 0.99 x best, where a primary is placed, with introns a primary shows)
- U  T plus EVERY secondary that ties exactly on `ms` with the read's best (`ownties:as:0.99:1:0`, new rule): the user's
     statement added to today's rule
- M  the same gates on `ms`: `own:ms:0.99:1:0`
- X  exact `ms` ties only, no gate: `msgap:0` (arm M0 of rows 1951 / 2003 / 2143, rerun on this snapshot)
Data: planted seeds 1951-1953, scenarios E and S (seen; the sets of rows 1942 / 2003 / 2143); gorilla OR6737 and KB3781,
human WTC11 r1 against RefSeq chains (seen, as row 2143). Measures as row 2143: planted copies found, false copies,
isoform recall and precision (`score.py`, `units_score.py`); real: exact chains and precision (`chainscore.py`).
Claims for an arm against T:
- A1 planted, over the six sets: copies found not lower in any set, isoform recall not lower by more than 0.01 in any set
- A2 planted: isoform precision not lower by more than 0.01 on average
- A3 real: at least 0.999 of T's exact chains kept on each of the three samples
- A4 real: precision not lower by more than 0.001 on each
An arm that holds A1-A4 is a CANDIDATE for `--seed-metric ms`; the default is the user's call. Whatever the outcome the
driver gets the switch (`--seed-metric as|ms`, `RUSTLE_SEED_METRIC`), `as` = today's behaviour byte for byte.
Predictions (mine): U holds A1, A3 and fails A2 or A4 narrowly (row 2143: exact ties seeding anywhere add chains that are
24-27% exact); M holds all four or loses a few exact chains (the AS pool and the ms band differ almost only where a
spliced and an intronless alignment compete, row 1953); X fails A2 (planted precision) and A3.

## Part B: does an ms difference mean PSVs can assign the read

Data: the truth reads of row 1785 (HG002 on CHM13, KB3781 on its own assembly; origin by the individual's own
haplotypes) and their name-grouped `--eqx` alignments (`r1776_hg002_room/mm.sel.bam`, `r1775_eichler_baseline/mm.sel.bam`).
Per read: P = the primary, R = the other alignment with the highest `ms` (the first on equal `ms`); lead = ms(P) - ms(R);
votes = read positions that are `=` at one place and `X` at the other (`psv_labels.votes`): v_P, v_R. PSV call = the
place with more votes (none on equal). Truth for the pair from `origin_loci`: only P fits, only R fits, both fit, neither.
Tables by lead (below a rival, 0, 1-5, 6-10, > 10) and by vote margin (0, 1, 2, >= 3), weighted to the sample as row 2002.
Claims:
- B1 exact ties are unresolvable: at lead 0, v_P = v_R in >= 0.95 of reads and, of judged pairs, both fit or the call is none in >= 0.90
- B2 an ms difference is a sequence difference: at lead >= 1 and <= 10, >= 0.90 of reads carry at least one vote
- B3 PSVs assign: at lead 1-10 the PSV call is at the only fitting place in >= 0.95 of the pairs where exactly one of P, R fits
- B4 and it is assignable at all: at lead 1-10, exactly one of P, R fits in >= 0.50 of judged pairs
- B5 from which margin: the smallest vote margin m with the call right in >= 0.99 of one-fits pairs and both-fit <= 0.10 (reported, no bar)
Predictions (mine): B1 holds; B2 fails or holds narrowly (indels and alignment extent also move ms); B3 fails at lead 1-5
and holds at 6-10 (row 2002: primary right 0.84 and 0.97); B4 FAILS (row 2002: several copies of the individual fit
0.90 at 1-5 and 0.65 at 6-10: the reference's difference is often not a difference in the individual); B5 m >= 3.
Limits stated before the run: both truth samples are SEEN for lead tables (row 2002); the vote columns are new. One
reference per sample; a PSV here is a difference between two places of the reference inside the read, not a site shown
fixed across haplotypes (row 2111) and not confirmed by a second read.

## Amendment 1 (2026-12-07, registered before its run; parts A and B of the first run: B read, A still running)

User, on reading part B (at an ms lead of 1-10 both places fit the individual's copies in 0.64-0.99 of judged pairs):
should leads of one or two sites be treated as unresolvable too and all seed and assemble?
Arm V = T plus every secondary within 10 `ms` of the read's best, no gate (`ownties:as:0.99:1:0:10`). Same data, same
claims A1-A4 against T, same snapshot of the driver and binaries; only `pool_bam.py` is newer (the rule's GAP field).
Prediction (mine): V fails A2 and A4 (row 2043: additions of the near-tie band are 15-18% correct against 29% at exact
ties; row 2143: the gated near ties are already in T), holds A1 and A3.

## Amendment 2 (2026-12-07, registered before its run; arms T, U, M, X, V read)

Seen: M (the gates on ms) holds A1-A4; U (today's AS rule plus every exact ms tie) fails A2 by 0.003; X and V fail A2.
The user's proposal in its ms form was not among the arms: W = M plus every exact ms tie, no gate
(`ownties:ms:0.99:1:0`). Same data, claims, snapshot; judged against T, and reported against M.
Prediction (mine): W behaves like U: A1, A3, A4 hold, A2 fails or holds within 0.005 of the bar.

# PREREG: Strainy vs our port on EVERY HG002 truth family with reads from >= 2 copies (register 2055, 2026-12-01)

## Current state
Registered before any result. AMENDED before any result of this row was seen (PSU connection opened by the user): the scored run uses ALL FOUR HG002 quarters (`hg_seen`, `hg_held`, `r1820_undecidable_copies/judge`, `r1821_resolution_call/judge`, the last two copied from PSU, sizes checked), workspace `r2055_strainy_wide/q4`; the two-quarter run (job 4532295) is reported beside it. Row 2051 (3 scorable families) is development: the same rule, procedure and deviations are reused unchanged.

## Question (user, 2026-12-01: option 3 after rows 2049-2051)
Row 2051 could score only 3 of 15 families. Widen to every family that can be scored.

## Method
As row 2051 (`strainy_vs_port.py`, its three deviations: `--unitig-split-length 0`, half the reads reverse-complemented,
port re-run with `--dump`), with `SVP_WIDE=1`: every family of row 1823's truth set whose truth-decided reads (two Fritz
quarters) have origins on >= 2 of its copies with >= 5 reads each, <= 5,000 net reads; no hash cap. The two PSU quarters are
not included (connection needs the user's MFA). Families with the 3 of row 2051 are included and reported apart.

## Claim
- W1 median ARI Strainy >= port + 0.10 over the scored families (>= 20 shared decided reads, >= 2 origin copies).
Described: per-family ARI difference, oracle fixes, the families new to this row.

## Prediction
W1 FAILS (row 2051: 0.425 v 0.797).

## Current state (2026-12-02)
W1 FAILS as predicted. Four quarters (scored): 16 families, median ARI Strainy 0.447 v port 0.876; port better in 11,
Strainy in 4 (F60, F318 where the port is ~0 or negative; F217; F171), tie 1; oracle fixes 1 v 0 of 2 wrong primaries.
Two quarters: 23 families, 0.462 v 0.719, oracle 3 v 4 of 6.

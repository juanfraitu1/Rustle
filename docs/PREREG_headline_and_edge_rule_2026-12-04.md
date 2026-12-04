# PREREG row 2105: why the family headline dropped, and what dropping the exon-sharing rule costs (2026-12-04)

Follows row 2104 (`docs/PREREG_family_transfer_2026-12-04.md`). User: "lets figure out what is wrong with the
headlines, also we might need to drop the exon sharing rule". Registered before any run of this row. No default
changes with this row: a default is the user's call.

## Part A: the headline
Row 2104 gave A119b 0.848 / 0.763 where the headline says 0.902 / 0.808 and the run row 2067 scored on 2026-12-02
(`r1920_mono_from_primaries/real_a1`, made 2026-11-23) gives 0.883 / 0.819. Found in the records, before any run:
that run was assembled with `--seed-pool good`; since 2026-11-27 `all` seeds the main assembly from the `own` pool
(row 1984, a precision rule for the assembly; cutoff 0.99 since 2026-12-01). Row 2104's run has 64,061 loci and 1,023
families against 70,255 and 1,321. Row 1984 itself recorded fewer silent copies and a lower thin-copy recall.

Test: `all --seed-pool good --to families` at HEAD on A119b and WTC11 r1, scored as row 2104.
- **A1.** A119b returns to within 0.02 of 0.883 / 0.819 (both numbers).
- **A2.** On both samples recall is higher with `good` than with `own` (row 2104) by at least 0.03.
Holds = the seeding pool is the cause. A1 fails = something else changed too, and the row says how much is left.
Prediction: both hold.

## Part B: the edge rule
Row 2104: the exon-sharing gate drops about 10% of the truth pairs on A119b and 24-37% elsewhere, and the pairs it
drops are older relatives. History that goes with the question: exon sharing replaced the coverage rule after rows
1591 and 1593 (HG002 held out: precision +0.37 at equal recall on edges, families 0.703 / 0.355 against 0.719 / 0.321).

Arms, the `families` stage rerun on row 2104's seven assemblies (copies of the run directories; nothing of row 2104
is rewritten), SEDEF BED as there:
- **S** = row 2104 (share >= 0.5, inflation 2.0), not rerun.
- **C** = `RUSTLE_FAMILY_EDGE_RULE=coverage` (the rule before 2026-11-09: coverage 0.60, inflation 2.8).
- **N** = no edge rule: `RUSTLE_MIN_EXON_SHARE=0.0`, coverage gate off, inflation 2.0.

Claim per arm, on the six samples other than A119b, 5 of 6:
- **B1 (C), B2 (N).** recall >= S + 0.03 and precision_wide >= S - 0.02.
An arm that holds is a CANDIDATE to replace the rule (to be confirmed, then the user's call). An arm that fails is
reported with its trade (true pairs gained per false pair added).
Prediction: both fail on precision; N gains recall on every sample, C on few.

## Limits
Same samples as row 2104 (no sample is unseen); gorilla on the protein-hit truth; one run per arm; N is a relaxation
of a gate (a class closed on A119b and HG002 before), run here because the user asks what dropping the rule costs.

## Current state
Registered; jobs submitted 2026-12-04. No count yet.

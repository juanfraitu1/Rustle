# PREREG row 2092: the two opt-in switches through the driver on deep real samples (2026-12-03; goal step 2)

Registered before any run. Goal `docs/GOAL_assignment_method_2026-12-03.md`, step 2. Workspace `~/ws/r2092_switches_real`.
So far `RUSTLE_O2_PSV=1` and `RUSTLE_O2_READ_CLASS=1` went through the driver on planted sets only; on HG002 the tools were
called directly. A stage is not verified until it has run on the deepest sample.

## Change made first (a defect, not a rule)
Both tools now refuse an alignment file whose CIGARs carry `M` and no `=` / `X` (first 2,000 mapped records), with a
message and a non-zero exit, and write nothing. Before, such a file would have given `identical` / `shared` everywhere.

## Checks
- W0 (refusal): a planted set mapped WITHOUT `--eqx`: both tools exit non-zero with the message and write no output; the
  stage `o2` with both switches on still finishes (it reports the two failures and leaves the report without the columns).
- W1 (HG002 on CHM13, row 1931's prefix; gorilla KB3781, row 1994's prefix): stage `o2` through the driver with both
  switches on exits 0; `PREFIX.o2.psv.tsv`, `PREFIX.o2.read_class.tsv.gz`, `PREFIX.o2.read_class.loci.tsv` exist and are not
  empty; the report carries psv_label, reads_shared, reads_contested, in_array.
- W2 (nothing else moves): on the same copy of the prefix, the stage with both switches off and then on: the on-run's
  copies and families tables without the new columns, and its GTF, are byte-identical to the off-run's.
- Reported: wall time and peak memory of the stage off and on; the label and class counts.

## Prediction
W0, W1, W2 hold. The switches add under 10 minutes on HG002.

## Reading
All hold -> the switches are verified on real samples and stay opt-in (default = the user's call, not taken here).
A failure is a defect of the tool: fixed, said, re-run.

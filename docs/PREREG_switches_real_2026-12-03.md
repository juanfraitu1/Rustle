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

## Current state (2026-12-03): W0, W1, W2 HOLD on both samples
- W0 HOLDS: on a planted set mapped without `--eqx`, `read_class.py` and `psv_labels.py` each exit 1 with the message and
  write nothing. The stage `o2` on that file exits 0 and writes its report without the new columns. (On that file the
  stage stops earlier than my tools: its tie table refuses a score table made for another BAM. So the stage-level part of
  W0 shows that the stage degrades cleanly, not that it reached the two tools.)
- Gorilla KB3781: W1 HOLDS (stage exit 0; `x.o2.psv.tsv` 938 loci: supported 259, identical 77, unconfirmed 602;
  `x.o2.read_class.tsv.gz` 44,113 reads at two or more loci: shared 16,299, contested 20,135, both 2,183; report columns
  present). W2 HOLDS (copies, families and GTF byte-identical to the off run without the new columns).
  Stage wall time: off 633 s, on 183 s (the on run reuses the off run's caches, so the difference is not the cost of the
  switches; from the log the read classes took about 12 s). Peak memory not measured.
- A mistake of mine in the first gorilla job: it passed the human segmental-duplication file, which the families step
  refuses for gorilla contigs, so the stage fell back before reaching the switches in both runs. Job corrected (no such
  file, as in the stored run) and re-run; the first logs are kept in `first/`.
- HG002 on CHM13: W1 HOLDS (stage exit 0; `g.o2.psv.tsv` 3,839 loci: supported 798, identical 301, unconfirmed 2,740;
  `g.o2.read_class.tsv.gz` 176,554 reads at two or more loci: shared 61,033, contested 88,267, both 22,444; report columns
  present). W2 HOLDS (byte-identical to the off run without the new columns). Inside the stage the sequence label took
  2 min 47 s and the read classes 1 min 20 s; the stage itself 2 h 4 min in each run (it repeats the low-coverage assembly).
  Peak memory not measured: the node statistics report 0.
Prediction right (all hold; the switches add about 4 minutes on HG002). The switches stay opt-in; whether either becomes
a default is the user's call and is not taken here.

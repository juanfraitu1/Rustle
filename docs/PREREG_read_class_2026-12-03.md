# PREREG row 2091: read classes and family columns as opt-in outputs of `o2` (2026-12-03)

Registered before any result. User: "yes lets add them to o2". `tools/read_class.py` (self-test passes; added to
`tools/test_selftests.py`), `tools/o2_family_report.py --read-class`, driver switch `RUSTLE_O2_READ_CLASS=1` (off by
default). Checks: `bench/o2_truth/read_class_check.py`. Workspace `~/ws/r2091_read_class`.

## What is added (only with the switch on)
- `PREFIX.o2.read_class.tsv.gz`: every read with a near-tied alignment (within 10 `ms` of its primary) at another locus:
  `shared` (that alignment has the primary's shape: the CIGAR in read orientation, intron lengths dropped: no base, indel
  or intron position differs) or `contested` (a near-tied place that differs). Reads not listed are clear.
- `PREFIX.o2.read_class.loci.tsv` and report columns per copy `reads_shared`, `reads_contested`, `in_array` (another copy of
  the family within 2 Mb on the contig), per family their sums and `copies_in_arrays`.
- The "family flag" is these columns, computed from the run itself. The list of families that failed on HG002
  (rows 2085 / 2086) is documentation, not code: it belongs to one individual and to human gene names.

## Checks
- V0: with the switch off the stage's outputs are byte-identical to a stored run; with it on, only the new files and
  columns are added; the whole `cargo test` passes.
- V1 (planted, truth known): the eight planted sets of row 1994 (3 and 60 reads per copy; scenarios E, S). Reads of copies
  that have an identical twin (unit of >= 2 copies) are `shared` in >= 0.80; reads of copies without a twin in <= 0.05.
- V2 (does the family column mean something on real reads): HG002's pipeline run on CHM13 (row 2074's rerun of the
  labels). Per annotation family the contested share of the reads at its loci. It separates the families that are under
  98% on at least half of the eight human references (row 2086) from those never under 98%: rank AUC >= 0.75
  (>= 8 families in each class, else too few).

## Prediction
V0 holds. V1 holds. V2 holds narrowly (AUC about 0.8).

## Reading
V0 and V1 hold -> the outputs are what they say and stay as an opt-in switch (default = the user's call). V2 holds -> the
contested share can be described as a warning for a family; V2 fails -> the columns are reported as counts only, with no
claim that they predict where a reference fails.

## First run (2026-12-03, job 4537991): V0 HOLDS, V2 HOLDS, V1 FAILS
- V0: off = the stored run (copies, families, GTF byte-identical); on = off plus the three columns; `cargo test` 1,591 pass.
- V2: rank AUC 0.910 (16 failing families against 109 never failing; median contested share 0.054 against 0.000).
- V1 FAILS: reads of copies with an identical twin: shared 0.033, contested 0.967 (bar: shared >= 0.80); reads without a
  twin: shared 0.048, contested 0.448, clear 0.504.
Why V1 fails: the planted families are dense with near-identical copies, so a read of an identical twin nearly always has
ANOTHER locus within 10 `ms` that differs. My class rule gave `contested` to every read with a different locus, which hid
that it is shared with its twin; the twin was listed in `identical_loci`, but the class and `reads_shared` under-reported
sharing. The bar was right to fail.

## Change after V1 (stated as after the fact)
- Classes: `shared` (identical loci only), `contested` (different loci only), `shared_contested` (both).
- `reads_shared` = reads with an identical locus; `reads_contested` = reads with a different locus (a read may be in both).
- V1b, set now, after seeing V1: reads of copies with an identical twin have an identical place listed in >= 0.80. The
  figure for reads without a twin is reported without a bar (a read cut short can fit two copies without a difference).
- V0 and V2 are run again on the changed tool. V1 as registered is printed again and is expected to fail still.

## Current state (2026-12-03, job 4538003, the changed tool)
- V0 HOLDS again (byte-identical with the switch off; on = off plus the three columns). The driver is unchanged since the
  1,591-test pass; the tool's self-test passes.
- V1b HOLDS narrowly: reads of copies with an identical twin have an identical place listed in 0.819 (5,879 of 7,182);
  reads without a twin in 0.141. V1 as registered still FAILS (0.033), as expected.
- V2 HOLDS: rank AUC 0.910.
- HG002 pipeline run: 172,940 reads at two or more loci: shared 60,917, contested 84,947, shared_contested 22,314.
- Planted: half of the reads of copies without a twin are clear; none of the reads of twins are.
Reading: the outputs stay as an opt-in switch. The contested share of a family can be described as a warning (V2). The
sharing figure rests on a bar set after the first one failed, and holds by 2 points: say so when quoting it.

# Pre-registration, row 2173: the strict family step without an annotation (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

User, 2026-12-06 (question dialog): make the strict step the default and not only when `--gff` is given. In the
driver `--gff` is an INPUT: a reference annotation (it does not set the output format). The `proteins` stage uses it
to carry reading frames over from annotated genes; without it every protein would be the longest open frame of an
assembled family transcript. Whether the strict step still works then has not been measured. Written before the
tables were made. Workspace `r2173_strict_no_annotation`.

## Material
The first run of row 2164 (kept in `r2164_protein_gene_family/nocds/`) was given an annotation without coding
lines, so all its proteins are open frames of family transcripts: exactly the case without an annotation, on A119b,
HG002 and WTC11 r1. Its strict tables have never been made or scored. Rule and scripts frozen as in row 2170.

## Claims (three samples, stage -> strict table from open frames only, simiiform level; at least 2 of 3)
- N1 recall falls by at most 0.02.
- N2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- N3 precision rises by at least 0.02.
Reported: ape level; loci leaving; the annotated version of row 2170 beside it.

## Predicted
N1 holds (the identity guard protects recent copies whatever the frame). N2 fails or holds weakly: an open frame of
a fusion partner's transcript is still a different protein, but fewer loci get a usable protein. N3 fails.

## Reading
N1 to N3 hold: the strict step can be a default of the `proteins` stage without `--gff`, and the user's wish is
supported. N1 fails: without an annotation the step removes real members; it must not run without `--gff`.
N1 holds, N2 or N3 fails: harmless but weak without an annotation; the user decides whether "default" should mean
"always" or "whenever an annotation is given".

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): N1 FAILS (1 of 3; before HOLDS, 3 of 3); N2 HOLDS (3 of 3; before HOLDS, 2 of 3); N3 HOLDS (3 of 3; before HOLDS, 2 of 3). RULING CHANGED: N1 (awaits the user). Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| N1 | simiiform recall, stage -> strict, falls <= 0.02 | A119b | 0.763 -> 0.749 | 0.763 -> 0.734 | fails |
| N1 | simiiform recall, stage -> strict, falls <= 0.02 | HG002 | 0.425 -> 0.425 | 0.425 -> 0.416 | holds |
| N1 | simiiform recall, stage -> strict, falls <= 0.02 | WTC11 r1 | 0.453 -> 0.444 | 0.453 -> 0.429 | fails |
| N1 | simiiform recall, stage -> strict, falls <= 0.02 | **VERDICT (needs 2 of 3)** | 3 of 3 | 1 of 3 | **FAILS** (was HOLDS) |
| N2 | share of pairs related by no source <= 0.75 of the stage | A119b | 0.068 -> 0.056 | 0.068 -> 0.046 | holds |
| N2 | share of pairs related by no source <= 0.75 of the stage | HG002 | 0.091 -> 0.064 | 0.091 -> 0.065 | holds |
| N2 | share of pairs related by no source <= 0.75 of the stage | WTC11 r1 | 0.095 -> 0.017 | 0.095 -> 0.012 | holds |
| N2 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 2 of 3)** | 2 of 3 | 3 of 3 | **HOLDS** |
| N3 | simiiform precision, stage -> strict, >= +0.02 | A119b | 0.848 -> 0.860 | 0.848 -> 0.870 | holds |
| N3 | simiiform precision, stage -> strict, >= +0.02 | HG002 | 0.749 -> 0.771 | 0.749 -> 0.771 | holds |
| N3 | simiiform precision, stage -> strict, >= +0.02 | WTC11 r1 | 0.734 -> 0.808 | 0.734 -> 0.807 | holds |
| N3 | simiiform precision, stage -> strict, >= +0.02 | **VERDICT (needs 2 of 3)** | 2 of 3 | 3 of 3 | **HOLDS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553366, `r2173_strict_no_annotation/*.{sim,ape}.txt`)
Stage -> strict table from open frames only (in brackets: with the annotation, row 2170):

| claim | A119b | HG002 | WTC11 r1 | result |
|---|---|---|---|---|
| N1 recall (-0.02 at most) | 0.763 -> 0.749 (0.750) | 0.425 -> 0.425 (0.423) | 0.453 -> 0.444 (0.444) | HOLDS, 3 of 3 |
| N2 unrelated share (to 0.75) | 0.068 -> 0.056 (0.045) | 0.091 -> 0.064 (0.064) | 0.095 -> 0.017 (0.011) | HOLDS, 2 of 3 |
| N3 precision (+0.02) | 0.848 -> 0.860 (0.870) | 0.749 -> 0.771 (0.770) | 0.734 -> 0.808 (0.812) | HOLDS, 2 of 3 |

Ape level: recall 0.897 -> 0.896, 0.568 -> 0.568, 0.677 -> 0.677. Loci leaving: 59, 25, 37 (annotated: 71, 30, 43).
Registered reading: **the strict step works without an annotation**, a little weaker on A119b (the one sample that
misses N2 and N3). My prediction (weak without annotation) was wrong on two samples. Seen samples.
Consequence, by the user's word of 2026-12-06 ("make it default and not only when --gff is given"): the strict step
runs in `all`, with or without `--gff`; see the driver.

## Default since 2026-12-06 (user: "make it default and not only when --gff is given")
- `tools/rustle_pipeline.sh all` runs the `proteins` stage as its last side product and writes
  `PREFIX.fam.strict.copies.tsv` (multi-copy gene family); `RUSTLE_STRICT_FAMILIES=0` turns it off. A missing tool
  (gffread, blastp; with `--gff` also orfanage, miniprot) is reported and is not a failure.
- `proteins` no longer needs `--gff` (an input annotation, not an output format). Without it every frame is an open
  frame of a family transcript: the strict table holds (this row), the gene-family tier
  (`PREFIX.proteins.pf.union.copies.tsv`) does not reach beyond the stage's families and should be read only with `--gff`.
- `PREFIX.fam.copies.tsv` and every other product are unchanged.
Checks (job 4553367): the stage without `--gff` through the driver on the WTC11 r2 run: 195 -> 172 pairs, precision
0.713 -> 0.773, recall 0.496 -> 0.475 (with the annotation 171, 0.778, 0.475); tool self-test; driver test suites
`pipeline_driver_dispatch` (27) and `pipeline_driver_units` (7) pass. Not run: `all` from reads to the strict table
in one go on a new sample.

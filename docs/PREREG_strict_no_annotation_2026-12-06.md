# Pre-registration, row 2173: the strict family step without an annotation (2026-12-06)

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

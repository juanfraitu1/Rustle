# PREREG: every member of a family, expressed or not, by aligning its isoforms back to the genome (register 2038, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528623; places re-derived once after a defect: merged by exon blocks, not spans; `first_run/` keeps the first tables): F2 holds on four samples, F1 on three (WTC11 r1 7 of 16). `r2038_family_places/SAMPLE.NAME.{txt,places.tsv}`. `bench/o2_truth/family_places.py`, workspace `r2038_family_places`.

## Question (user, 2026-12-01)
How to find all members of a multi-copy family, expressed or not: in the secondary alignments, or by aligning back to the
genome? Secondaries as a member list are closed (rows 1915, 1955, 1981: reach depends on depth, precision 0.27-0.72). Here:
the family's own assembled isoforms aligned spliced to the genome, every good placement kept.

## Method
- Members of a family in a sample = the loci row 2030 labelled MEMBER (`r2030_exon_labels/SAMPLE/NAME.labels.tsv`).
- Every isoform of those loci, aligned to CHM13 with minimap2 `-x splice:hq -N 500 -p 0.5 --secondary=yes`.
- PLACE = alignments covering >= half of an isoform, merged when they overlap; SPLICED (>= 2 exon blocks) or INTRONLESS.
  EXPRESSED when an assembled locus of the sample overlaps its blocks, else SILENT.
- Judge: the annotated gene under the place: named (the family pattern), relative, readthrough partner, outsider (row 2029).
- NPIP on HG002 and WTC11 r1, r2, r3, where only part of the annotated NPIP genes is expressed: the others are the known
  silent members. A119b (most are expressed) and TBC1D3 / GOLGA8 are reported.

## Claims (NPIP; each of the four samples)
- F1 silent members are found: >= 0.80 of the annotated NPIP genes without a member locus in the sample have a place.
- F2 silent places are family: >= 0.80 of the silent places on an annotated gene are named, relatives or readthrough partners.

## Predictions
F1 holds (copies of this family are close; expected 0.9 or more). F2 fails on some samples (about 0.7): the members'
readthrough isoforms carry PKD1 / SMG1 pseudogene exons and place there too.

## Reported
Spliced against intronless places; places on nothing annotated; the outsiders by name.

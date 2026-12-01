# PREREG row 2019: the placed-sequence step as a tool, judged on HG002 against its own haplotypes

2026-11-30. Workspace `r2019_placed_hg002`. Tool `tools/placed_sequences.py`. Written before any HG002 run of this line.

## What is judged

Row 2018 (gorilla KB3781, copies removed by hand): with its sequence placed a removed copy's reads are assignable, and the
share of the locus's other reads the contig takes (`pull`) separates removed copies from the rest (AUC 0.887). The user
asked for the step in the pipeline. Built first as a tool with no truth input:

- `calls`: row 2010's cluster rule (merged sequences, >= 20 reads, >= 1 linked substitution per kb, group with >= 20
  primaries). Check before this registration: on part 1 of row 2004 it gives all 57 calls of row 2010 and one more.
- `reps` + re-alignment + `table`: one contig per cluster, `pull`, and `call`: `apart` (pull < 0.01; threshold fixed on
  KB3781's three parts: 41 of 47 removed copies, 24 of 103 others), `pulls_locus`, or `alone` (fewer than 20 other reads at
  the locus: every read differs from the reference, an ordinary difference between two genomes when the individual is not
  the reference; added before any HG002 run, not judged).

## Data

HG002 on CHM13 (never used for this line; used for many other rows), run of row 1931, family loci and their reads.
Truth = row 2010's classifier, unchanged: the cluster's reads on HG002's maternal and paternal assemblies; `allele of the
locus` (the differences vanish on a haplotype, the reads land where the locus's plain reads land), `separate place` (they
vanish, the reads land apart: a copy CHM13 lacks or holds differently), `in neither haplotype`, `no plain reads`.

## Claims (contigs that are not `alone`)

- **H1**: a low `pull` separates `separate place` from `allele of the locus`, AUC >= 0.75. Prediction: holds.
- **H2**: of the `apart` contigs judged (separate place + allele), >= 50% are `separate place`. Prediction: FAILS
  (alleles outnumber copies; on KB3781 a quarter of the null clusters were `apart`).
- **H3**: of the `pulls_locus` contigs judged, >= 80% are `allele of the locus`. Prediction: holds.
- Readable only with >= 10 clusters in each of the two classes; otherwise the row says so and stops.

Wired into the driver as an opt-in stage only if H1 and H3 hold; what `apart` may be called follows H2.

## Limits

One human individual; the truth is the classifier's (its `separate place` was 1 of 61 null clusters on KB3781: rare);
family loci only; the detector is serial (run time is part of the result: bar 6 h for the whole job, more = not usable as
a stage as it is); the contig is one read.

## Current state

Run (job 4527123, 2 h 45). Outputs `r2019_placed_hg002/{calls.tsv,hg.placed.tsv,hg.placed.reads.tsv.gz,classes.tsv}`.

## Outcome

**Not readable by the registered rule.** 92 clusters called at 86 loci; the truth names 4 `separate place` and 10 `allele of
the locus` (bar: 10 of each); 40 are `in neither haplotype`, 38 `no plain reads`.

| call | allele of the locus | in neither haplotype | no plain reads | separate place |
|---|---|---|---|---|
| alone (6) | 0 | 1 | 5 | 0 |
| apart (39) | 4 | 20 | 14 | 1 |
| pulls_locus (47) | 6 | 19 | 19 | 3 |

For the record on the 14 judged clusters: AUC 0.425; `apart` 1 of 5 separate; `pulls_locus` 6 of 9 alleles. H1-H3 not judged.

Run time: within the bar (reads of the family regions 69 min; detector 43 min for 4.29 M reads at 3,667 loci; the rest 53 min).

Seen in the run, not a registered claim: **placing does not carry over to HG002.** Of 7,054 cluster reads 2,080 have their
primary on their contig (0.29); for `apart` contigs 193 of 1,960, and 5 of 39 hold half of their reads. Removed copies on
KB3781: 0.77-0.84. An `apart` call here is mostly a contig nothing aligns to, its own cluster included. Not looked at: why.
Candidates (untested): the contig is one read of median length, so half of the cluster's reads are longer and are clipped
on it; these clusters differ from their locus by a few sites, where the removed copies differed by many.

The tool is committed and callable; it is NOT wired into the driver.

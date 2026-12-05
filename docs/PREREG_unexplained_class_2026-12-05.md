# PREREG row 2154: which read class do the reads of a removed copy get?

Written 2026-12-05 before any count. User goal of the day: improve the assignment of multimapping reads to copies,
with O3 seen as a case of the same step ("assigning and clustering: when a variant cannot be explained by what is in
the genome, it may be something the genome lacks").

## Current state
RUN 2026-12-05 (jobs 4550522 / 4550523, 10 and 8 minutes on one node each). ALL FOUR CLAIMS HOLD on both parts.
The tie classes do not see the reads of a copy the reference lacks: 96-97% of them have no near-tied alignment at all.
The join is built as registered, opt-in: `read_class.py --placed`, column `placed_sequence`, report column `reads_on_placed`.

## Result

| claim | part c0 | part c1 | bar | outcome |
|---|---|---|---|---|
| U1 removed copies' reads on a family locus that are CLEAR | 377,273 of 391,502 = 0.964 | 259,924 of 267,112 = 0.973 | >= 0.5 | holds |
| U2 their tied share against the other reads' | 0.036 v 0.0063 = 5.8 x | 0.027 v 0.0074 = 3.6 x | >= 3 x | holds |
| U3 removed copies (>= 20 landed reads) with a clear majority | 52 of 63 | 57 of 63 | >= 0.5 | holds |
| U4 their reads in a called cluster that are CLEAR | 3,808 of 6,291 = 0.605 | 7,954 of 8,548 = 0.931 | >= 0.5 | holds |

My prediction (all four hold, clear 0.6-0.8) was right in direction and too low: clear is 0.96-0.97.

- **May be said:** a read of a copy the reference lacks looks, by its alignments, like an ordinary uniquely placed read
  of the copy that absorbs it. Shared / contested cannot show it. What shows it is the reads' own recurring
  differences (stage `placed`). So O3 is a case of assignment only in the sense of the user's sentence: assign first,
  then cluster what the place does not explain. It is not a case of the tie classes.
- **May not be said:** that the mark `placed_sequence` is a missing copy (a copy OR an allele: rows 2010, 2083); that the
  tied-reads-only sequence test (`RUSTLE_O2_SEQUENCES`) searches for missing copies (it reads about 3% of these reads).
- **Seen after the run, not registered:** a contested read of a removed copy is in a called cluster far more often
  than a clear one (c0 2,482 of 11,726 = 21% v 1.0%; c1 594 of 6,995 = 8.5% v 3.1%); only 1.6-3.2% of a removed copy's
  landed reads are in a called cluster before the sequence is placed (row 2083: 0.925 move once it is); in c0 25,191
  of 434,409 reads of removed copies no longer align at all (c1 1,103), in c0 17,716 and in c1 38,341 land outside
  every family locus. The U2 denominator is approximate as registered.
- **The join on a sample without truth** (gorilla OR6737, placed tables of 2026-12-03): 3,314 reads on a placed sequence,
  3,073 clear and 241 tied; by call: pulls_locus 2,975, alone 304, apart 35. With the switch off both tables and the
  family report equal the committed tools byte for byte (`r2154_unexplained_class/or.*.out`).
- Files: workspace `r2154_unexplained_class/` (`cP.score.txt`, `cP.copies.tsv` per removed copy, `cP.read_class.tsv.gz`,
  `cP.ties.tsv.gz`, `score.py`, `run.sbatch`, `or/`).

## Why
The pipeline gives a read of a multi-copy family one of three classes from its near-tied alignments (`tools/read_class.py`,
rows 2090 / 2091): clear, shared, contested. Sequences that recur in the reads and match no copy are found by another,
separate stage (`placed`, rows 2018-2083) from the reads' own differences, and nothing joins the two. If the user's
reading is right, a read of a copy the reference lacks is one more outcome of assignment. What is not known: do the
tie classes already see those reads (they would be `contested` at the locus that absorbs them), or are they `clear`
there, so that only their sequence gives them away?

## Data (no new alignment)
Row 2083's two removal parts, HG002 Kinnex on CHM13 with 80 CHM13 copies set to N per part:
workspace `r2083_foreign_removal/c0` and `c1` (`masked.bam` + its score table, `sub.gtf`, `calls.tsv`,
`moved.orig.bam`, `ref.fa.hidden.tsv`). Both parts were seen for placement (row 2083); neither was ever classed.
A removed copy's read = primary on the full reference with at least half its bases in the copy's span
(`place_reassign.owner`, as rows 2004-2083).

## Procedure
`tools/tie_table.py` and `tools/read_class.py`, unchanged, on `sub.gtf` and `masked.bam`. Per removed copy's read: the
locus of its primary on the reduced reference (the tie table's rule), its class (listed = shared / contested /
shared_contested; not listed with its primary on a family locus = clear), and whether it is in a called cluster of
`calls.tsv`. Scorer: workspace `r2154_unexplained_class/score.py`.

## Claims (each on both parts)
- U1. Of the removed copies' reads whose primary lands on a family locus, at least half are CLEAR.
- U2. Their tied share (shared + contested + shared_contested) is at least 3 times that of the other reads at family loci.
- U3. Of the removed copies with at least 20 landed reads, at least half have a clear majority.
- U4. Of the removed copies' reads that sit in a called cluster, at least half are CLEAR.

My prediction: all four hold (clear share 0.6-0.8; enrichment well above 3).

## What follows from the outcome
- U1 and U4 hold: the tie classes do not see the missing-copy case. The unexplained sequence is reported beside the
  class as its own mark (a column, never a class that takes precedence: row 2091's first version hid sharing that way),
  and the tied-reads-only sequence test (`RUSTLE_O2_SEQUENCES`) cannot serve as the search for missing copies.
- U1 fails (most are tied): `contested` is where missing-copy reads sit; the search could be limited to loci with
  contested reads, and a contested read in a recurrent cluster is the case to look at next.
- Either way the join itself is a report (opt-in), not a claim about placement. No default changes.

## Limits known beforehand
One individual; the removed copies are far more frequent than missing copies in a real sample; a removal is a copy set
to N, not a collapse; the background rate is approximate (reads placed alone at family loci + reads the tie table lists).

## After the run (2026-12-05, same day; no claim attached)
- Through the driver on a private copy of the OR6737 run (`r2154_unexplained_class/e2e/`, job 4550553): stage `placed`
  266 s, then stage `o2` with `RUSTLE_O2_READ_CLASS=1` 1,020 s; the read classes took the placed tables by themselves:
  3,314 reads on a placed sequence (3,073 clear, 241 tied), `reads_on_placed` in `g.o2.copies.tsv` sums to 3,314.
- The detector (`locus_sequences.py`) now gives a read to its locus by the tie table's rule (`eq_classes.pick_locus`:
  the locus holding all the read's introns first, then exon bases); `RUSTLE_LOCUS_BY_JUNCTIONS=0` is the rule rows
  1983-2083 were measured with. OR6737: 5 of 868 groups change, the 37 calls are the same.
- Whole `cargo test` 1,594 passed, Python self-tests 33 passed (the detector's self-test is now among them).
- Clean-up the user asked for the same day (outputs unchanged on OR6737: detector, sequence test, stage `placed`;
  `r2154_unexplained_class/ident2.*.out`): `recurrence_test.py` lost `--cluster cc` and `--qual` (rows 1932 / 1933, not
  adopted; 494 -> 365 lines; its cache no longer stores base qualities, 12.5 -> 2.5 MB, older caches are still read);
  `correlation_clusters` lives in `bench/o2_truth/family_correction.py`, its one user (row 2040); one reader of locus
  spans (`read_class.loci_of`) for `psv_labels.py` and `place_reassign.py`.
- Speed, measured after the commit (jobs 4550587 / 4550589): stage `placed` on OR6737 with the tools of d41bf304 v
  caad01a3, two runs each: 271 / 262 s v 262 / 261 s, largest process 92.2 / 90.0 GB v 89.6 / 91.2 GB; same table.
  NO speed-up and no memory gain at the level of the stage: the clean-up made the code smaller, not faster. The
  sequence test collects in 47 s v 50 s (one run each). Which step holds 90 GB was not looked at.
  Whole `cargo test` on caad01a3: 1,594 passed, 0 failed; self-tests 33 passed.
- Speed-up that held (2026-12-05, jobs 4552578 / 4552579; outputs byte-identical: detector table, dump and editing
  table, sequence-test table, editing and skipped tables): the detector of stage `placed` (`locus_sequences.py`) takes
  49-54 s instead of 89-98 s on OR6737 (two runs each) and 708 s instead of 1,098 s on HG002 part c1 (one run each).
  Two changes: `recurrence_test.decide` keeps, between the rounds of its merge loop, the sites two candidates differ at
  and each test's result until one of the two read lists grows (a merge only adds reads to its host); the detector
  reads the BAM only where the loci have exons, not whole contigs. The tied-reads sequence test is unchanged in time
  (38-41 s; 181 v 185 s). The whole-genome realignment of the stage stays (row 2159).
- Stage `placed` end to end through the driver on OR6737 (job 4552735), tools of d41bf304 (before the day) v 2a63c4f0,
  two runs each: 271 / 267 s v 223 / 223 s (0.83). Table, sequences, calls and reads table identical; the detector
  table differs only by the locus rule of this day (5 of 868 groups, above). Whole `cargo test` on 2a63c4f0:
  1,594 passed, 0 failed; self-tests 33 passed.
- DEFAULT CHANGED 2026-12-05 (user, AskUserQuestion "Read classes on by default"): stage `o2` writes the read classes
  with `RUSTLE_O2_READ_CLASS` unset; `=0` is off. Stage `placed` stays opt-in; when it has run on the prefix the mark
  `placed_sequence` / `reads_on_placed` appears by default. Check on OR6737 (job 4552859, three copies of the run,
  22 threads each): unset = `=1` on every `o2` product; `=0` writes no read-class file, the same `g.o2.gtf`, and a
  copies table whose columns equal the default run's (which adds reads_shared, reads_contested, in_array,
  reads_on_placed). Whole `cargo test` 1,594 passed, self-tests 33 passed. A BAM without `=` / `X` in its CIGARs gets
  the message "the read classes FAILED" and no such columns; the stage does not fail.

## What the mark does to assignment, on the truth (post hoc, 2026-12-05; counts of rows 2083 and 2154, no new run)
A read of a removed copy that lands on another family locus is a WRONG assignment the pipeline cannot see: the primary
is kept and 96-97% of them are CLEAR. Before the mark none of them is flagged. With stage `placed` + the read classes:

| | part c0 | part c1 |
|---|---|---|
| wrongly assigned reads (removed copies' reads on a family locus) | 391,502 | 267,112 |
| of those, marked as on a sequence the reference lacks | 41,804 = 0.107 | 230,057 = 0.861 |
| at the loci of removed copies: other reads marked with them | 117 of 25,867 = 0.005 | 77 of 23,113 = 0.003 |
| share of the marked reads there that are a removed copy's | 41,804 of 41,921 = 0.997 | 230,057 of 230,134 = 0.9997 |

- **May be said:** where the truth is known, a marked read is a read that does not belong to the copy it is assigned
  to (0.997 / 0.9997), and the mark finds 11% (c0) to 86% (c1) of such reads; before, 0%.
- **May not be said:** that the mark moves a read to a better copy (it does not: no re-placement, every form of that
  is closed); that the mark is precise at loci WITHOUT a removed copy: there 10-12% of the locus's reads are marked
  (312,106 and 189,768 reads), and whether those are alleles of this individual or errors is not known from this truth.
- Recall depends on the copy getting a cluster of its own: 30 / 31 of 80 removed copies do. The low c0 figure is mostly
  copies with no called cluster.

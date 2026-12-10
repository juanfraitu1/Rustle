# PREREG (2026-12-09): the whole-locus family graph with an edge for every junction

Register row 2266. User, 2026-12-09: "can we test a graph with an edge for every unannotated junction?". Follows row 2259
(`docs/PREREG_graph_whole_locus_2026-12-09.md`), closed as not better than columns; its rule allowed no further arm, so
this is a new row at the user's request, written before any number of the new graph exists.

## Why
Row 2259 post hoc: 0.83 of the bases the graph reported although they equal the reference inside an exon sat on the
read's own locus, 0.97 of those reads used a splice junction the graph has no edge for, and so did 0.73 of the other
reads looked at. The graph had edges only between neighbouring merged exons.

## The one change
`psv_colors.py novel --whole 2000 --junctions 2`: besides row 2259's graph, an edge for
- every intron of every transcript of the GTF (annotated in the sense of the assembled GTF the detector uses), and
- every intron that at least 2 primaries of the group show in the linear BAM, in the GTF or not (the unannotated ones),
when both ends lie inside a locus of the group (flanks included). Each is a short path of 20 bases before and 20 after
the intron, tied exactly to the whole locus. I read the user's "unannotated" as: also the junctions no transcript of
the GTF has; the GTF's own are included because the graph lacked most of those too. Minimum of 2 reads fixed here.
Everything else is row 2259's code and settings. The junctions come from the same linear alignments the column form
reads, so no information is added that the column form lacks.

## Data, arms, rule
- Gorilla KB3781, row 2004's removal: part 0 chooses the rule by row 2251's registered criterion (unchanged: grid K in
  1, 2, 3, 5, 8 per kb, M in 5, 10, 20, 30 reads; most positive groups among rules with <= 0.041 null; else lowest
  null share; ties larger M, then K). Parts 1 + 2 judged. They have now been seen under two graph forms.
- UNSEEN: HG002 on its paternal assembly, row 2194's removal, PART 1 (part 0 was used by row 2259), the same subset
  rule: every positive group and the null groups whose md5 of the name ends in hex 0. Column form there as run (whole
  part): positive 47 of 97, null 213 of 9,393. Real share = positive called / (positive called + null share x 9,393).
  The column form is recounted on the subset.

## Bars
Gorilla parts 1 + 2 pooled:
- J1. Positive groups called >= 0.45 (column 0.390; whole-locus graph 0.366).
- J2. Null groups called <= 0.041 (column 0.041; whole-locus graph 0.032).
- J3. Called groups that are positive >= 0.30 (column 0.296; whole-locus graph 0.337).
- J4 (mechanism). Reference-sequence clusters among the null calling clusters <= 0.15 (whole-locus graph 23 of 51).
Human part 1, unseen:
- J5. Real share above the column form's on the same subset AND positive groups called >= the column form's - 0.05.
Verdict: better than columns only if J2, J3 and J5 all hold. Otherwise not better; the graph form of this detection
is then closed for good, with no junction, path or rule variant after it.

## Predictions (before any number)
- J1 FAILS, about 0.37 (no new copy is found by adding junctions).
- J2 HOLDS, about 0.025.
- J3 HOLDS, about 0.38.
- J4 FAILS, about 0.25 (half of the reference-sequence clusters go; reads on another locus and one-read junctions stay).
- J5 FAILS narrowly: real share about equal to the column form's (0.15 to 0.18), a coin flip.
Predicted verdict: NOT better than columns.

## Limits known beforehand
- Gorilla parts are not unseen. One unseen human part, on a subset (null share from about 580 groups).
- A junction seen by one read is not an edge. Junctions of reads from a removed copy, misplaced on another copy, become
  edges like any other.
- Compute: part 0 about 0.45, parts 1 + 2 about 1.0, human about 1.3 node-hours; limit 4. Panel first.
- A pass makes an opt-in tool and a candidate, not a default.

## Deviation, written before any result (2026-12-09, 23:00)

The development part (job 4591703) was stopped by its 90-minute time limit before it wrote any dump or score, so no number
has been seen. Cause: the junction paths cut the graph into many small nodes (deepest group: 1,818 paths against 4 in row
2259), so each alignment line names about sixteen times as many nodes (alignment file 2.75 GB against 0.17 GB) and reading
it in Python took 42 minutes for that one group. Alignments per read stay at 1.0. Nothing in the method, the criterion or
the bars changes. The run resumes from the graphs and alignments already written (17 graphs that were being written when
the job stopped are set aside as `graph.gfa.killed` and rebuilt). The compute limit of 4 node-hours cannot hold: 1.5 are
spent, and the estimate is now about 1 more for part 0, 3 for parts 1 + 2 and 2 for the human part. New limit: 8 node-hours.

## Outcome: NOT RUN (2026-12-09)

Cancelled by the user after the deviation above (job 4591997 cancelled about 18 minutes into the resumed part 0). No dump,
no score and no bar was computed, on any part: J1 to J5 are untested, and the predictions stay unchecked. This is not a
negative result for junction edges. What is known: the 16-group panel built every graph and gave about one alignment per
read; the tool is too slow on deep groups (one group of 480,000 reads: 42 minutes to read its alignments), and the whole
test was estimated at about 8 node-hours against the registered 4. The switch `--whole FLANK --junctions MIN` stays in
`psv_colors.py novel`, opt-in and unjudged. Files: workspace `r2266_graph_junctions` (part 0 is partial).

## Resumed at the user's request (2026-12-10), written before any result

The "NOT RUN" outcome above is superseded: the user asked to run the test after all. Still no dump, score or bar has been
seen. One change to the tool, speed only: the alignment reading of `psv_colors.py novel` walks the nodes directly and a
deep group's reads are read on every thread. Checked on one group of 93,040 reads (`DN_NC_073233.2_69813838_4`): dump and
candidate lines byte-identical to the frozen version, on one thread and on eight; 81 s became 48 s on one thread and 9 s
on eight. Self-test passes. The snapshot is frozen again (old script and checksums kept beside it as `*.before_speed.*`).
Method, criterion, bars and predictions are unchanged. Part 0 resumes from the graphs and alignments already written.
Compute: about 1.8 node-hours spent; limit stays 8.

## Part 0 and the rule (2026-12-10, before the judged parts)

Job 4595595, 2,098 s: 966 groups, all with a graph, 2,611,328 of 2,611,359 reads aligned, 0.993 of their bases on the graph;
10,008 cells tested, 163 skipped. Positive (of 44) / null (of 777) groups called on part 0:

| per kb \ reads | 5 | 10 | 20 | 30 |
|---|---|---|---|---|
| 1 | 38 / 386 | 37 / 339 | 34 / 265 | 32 / 214 |
| 2 | 37 / 259 | 36 / 216 | 33 / 169 | 31 / 128 |
| 3 | 34 / 186 | 33 / 156 | 30 / 122 | 28 / 94 |
| 5 | 30 / 116 | 29 / 94 | 27 / 78 | 26 / 59 |
| 8 | 27 / 76 | 26 / 59 | 24 / 47 | 24 / 34 |

No rule stays under 0.041 of the null groups (31 of 777). By the registered criterion the rule is the lowest null share:
**K = 8, M = 30** (24 of 44 positive, 34 of 777 = 0.044 null; whole-locus graph at the same rule 24 and 41). Frozen for
gorilla parts 1 + 2 and the human part.

## Outcome (2026-12-10): NOT BETTER THAN COLUMNS, graph form of this detection CLOSED for good

Jobs 4596005 (gorilla parts 1 + 2, 7,365 s) and 4596006 (human part 1, subset of 97 positive and 579 null groups,
2,674 s), rule K = 8, M = 30. The human job's log headings say "whole-locus graph"; it ran with `--junctions 2`.

| bar | value | ruling | predicted |
|---|---|---|---|
| J1 positive groups called >= 0.45 | 26 of 82 = 0.317 (part 1: 10 of 43, part 2: 16 of 39) | FAILS | fails (about 0.37) |
| J2 null groups called <= 0.041 | 62 of 1,843 = 0.034 | HOLDS | holds (about 0.025) |
| J3 real share >= 0.30 | 26 of 88 = 0.295 | FAILS | holds (about 0.38): WRONG |
| J4 reference-sequence clusters among null calling clusters <= 0.15 | 8 of 55 = 0.145 | HOLDS | fails (about 0.25): WRONG |
| J5 unseen human part: real share above the column form's and recall within 0.05 | graph 36 of 97 positive, 15 of 579 null, real share 0.129; column 47 of 97, 14 of 579, 0.171; recall 0.371 v 0.485 | FAILS, both halves | fails narrowly: fails clearly |

J2 holds, J3 and J5 fail: not better than columns. As registered, the graph form of this detection is closed for good,
with no junction, path or rule variant after it.

What the junction edges did, against the whole-locus graph of row 2259 at the same rule on the same parts: the false
calls made of the reference's own sequence fell as intended (23 of 51 null calling clusters became 8 of 55), but the
null groups called did not fall (59 became 62) and four real ones were lost (30 became 26 of 82). So reference sequence
the graph lacked was not what kept the null rate up; other false clusters took its place. On the unseen human part the
graph form again calls fewer real groups than the column form at about the same number of false ones.

IsoCon's test again rejects few sequences that are in neither haplotype: 88 of 868 (0.10), 29 of 387 (0.07) of those
not editing-like, against 274 of 5,213 (0.05) of those in the DNA.

Checks: the speed change gives byte-identical dump and candidate lines on 14 groups of part 0 (one thread and many);
whole `cargo test` and the Python tests pass (job 4595725). Compute: about 5.8 node-hours with the stopped and cancelled
runs and the check job (limit 8, first registered 4).

Not checked: the human result rests on a subset (null rate from 579 groups); the single deepest group was not compared
between the old and the new reading; the post hoc place and junction analyses of row 2259 were not repeated here.

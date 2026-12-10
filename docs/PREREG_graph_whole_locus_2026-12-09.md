# PREREG (2026-12-09): sequences the reference lacks, read on a family graph whose paths are WHOLE LOCI

Register row 2259 (the workspace is named `r2258_graph_whole`: another session took 2258 while this was being written; the frozen snapshot differs from the repo file only in that number in comments). User, 2026-12-09: "lets try the approach of a graph whose paths are whole loci". Follows row 2251
(`docs/PREREG_graph_novel_2026-12-09.md`), whose stop rule closed that row; this is a new row, written before any number
of the new graph exists.

## Why
Row 2251's graph gave each locus one path of its exons joined. Post hoc, 39 of the 72 judged null groups it called were
called only through clusters whose bases are the reference's own sequence outside the annotated exons (reads running
past the exons). The graph had no path for that sequence. A post hoc recount without those clusters gave null 0.023,
positive 0.305, real share 0.37; that recount is not a result. This row builds the graph that holds the sequence and
tests it.

## The one change
`psv_colors.py novel --whole FLANK`: per locus of a group the graph holds
- the WHOLE locus as a path: first exon start - FLANK to last exon end + FLANK on the reduced reference (N left out);
- the joined exons of row 2251 as a second path, tied base for base to their places in the whole locus (exact
  alignment lines written by the tool), so the junction between neighbouring exons is an edge;
- the copies lined up exactly as in row 2251: minimap2 all against all on the JOINED exons, best record per pair.
  Introns and flanks are not aligned between loci (no repeat tangles).
A read's place is the whole-locus path it covers most; its exon chain is read on that path. Everything after the graph
(GraphAligner, unmatched bases, IsoCon's test per place and exon chain, the dump, `linked_divergence.py`) is row
2251's code unchanged. FLANK = 2000, fixed here. Without `--whole` the tool is row 2251's (its self-test must still pass).

## Data, truth, arms
- Gorilla KB3781, row 2004's removal (parts 0, 1, 2), as rows 2010 and 2251. Arms on the same reads: column form (row
  2010 as run), exon graph (row 2251 as run), whole-locus graph (new).
- UNSEEN for any graph form: HG002 on its own paternal assembly, row 2194's removal, part 0. Column form there (rule L
  as run): positive 43 of 95, null 226 of 9,662, real share 43 of 269 = 0.160. That part has 11,634 groups and 16.6
  million reads (about 4 node-hours whole). Run on a subset fixed here: every positive group and the null groups whose
  md5 of the group name ends in hex digit 0 (about one in sixteen). Null share is read on that subset; the real share
  is positive called / (positive called + null share x 9,662). The column form is recounted on the same subset.

## Rule
Chosen on gorilla part 0 by row 2251's registered criterion, unchanged: over K in 1, 2, 3, 5, 8 per kb and M in 5, 10,
20, 30 reads, the rule that calls the most positive groups among those calling <= 0.041 of the null groups; ties larger
M, then larger K; if none stays under 0.041, the lowest null share. Written into this file before parts 1, 2 and the
human part are run. The same rule on the human part, nothing retuned.

## Bars
Gorilla, parts 1 and 2 pooled (row 2251's bars, unchanged):
- W1. Positive groups called >= 0.45 (column 0.390, exon graph 0.378).
- W2. Null groups called <= 0.041 (column 0.041, exon graph 0.044).
- W3. Called groups that are positive >= 0.30 (column 0.296, exon graph 0.274).
- W4 (mechanism). Of the judged calling clusters in null groups, those that are reference sequence at the read's own
  primary place (`posthoc/refmatch.py`, as run for row 2251: 41 of 75 = 0.55) <= 0.15.
Human, unseen (subset above):
- W5. Real share above the column form's on the same subset, AND positive groups called >= the column form's - 0.05.

Verdict: the whole-locus graph is BETTER than columns only if W2, W3 and W5 all hold. W1 is reported; a pass of W1 is
not expected. Anything else: not better, row closed, no further graph arm.

## Predictions (written before any number)
- W1 FAILS, about 0.33 (the fix removes false calls, it finds no new copy; some positive groups were called through
  reference-sequence clusters only).
- W2 HOLDS, about 0.03.
- W3 HOLDS narrowly, about 0.33; a coin flip, because the rule is chosen again on part 0 and was unstable in row 2251.
- W4 HOLDS, about 0.10 (what remains: reads on another copy's path).
- W5: real share higher (0.20 to 0.25) but recall lower than the column form's by more than 0.05: FAILS.
So the predicted verdict is NOT better than columns.

## Limits known beforehand
- Gorilla parts 1 and 2 are not unseen: the change was motivated by what row 2251 showed on them. They test whether the
  fix does what the recount said; the human part is the unseen test.
- Skipped exons and junctions inside a merged exon are not edges of the graph (as in row 2251); such reads come as two
  alignments.
- Flanks of neighbouring loci can hold the same genome bases twice, as separate paths.
- Same individual as the reference in both samples: the null holds second-haplotype alleles and no private copy.
- Compute: gorilla about 1.5 node-hours, human subset about 1; limit 4 node-hours in all. Panel first (a few groups).
- A pass makes an opt-in tool and a candidate, not a default.

## Part 0 (development) and the rule, written before parts 1, 2 and the human part were run
Job 4590651, 25 minutes: 966 groups, every one with a graph; all 2,611,359 reads aligned, 0.989 of their bases on the
graph (exon graph 0.976); 10,588 cells tested, 165 skipped. Panel before it: 16 groups, all built.
Positive (of 44) / null (of 777) groups called on part 0:

| reads \ per kb | 1 | 2 | 3 | 5 | 8 |
|---|---|---|---|---|---|
| 5 | 40 / 399 | 39 / 258 | 36 / 196 | 33 / 142 | 28 / 99 |
| 10 | 39 / 342 | 38 / 211 | 35 / 150 | 31 / 107 | 26 / 72 |
| 20 | 35 / 268 | 34 / 161 | 31 / 114 | 29 / 80 | 24 / 56 |
| 30 | 33 / 221 | 32 / 128 | 29 / 88 | 28 / 63 | 24 / 41 |

No rule stays under 0.041 of the null groups (31 of 777). By the registered criterion the rule is the lowest null
share: **K = 8, M = 30** (24 of 44 positive, 41 of 777 = 0.053 null; exon graph at the same rule 23 and 42). Frozen for
parts 1, 2 and the human part. Note written now: on part 0 the whole loci did not lower the null calls, so W2 and W3
look less likely than predicted; the predictions above stay as written.

## Outcome (jobs 4591214 gorilla parts 1 + 2, 4591215 human subset; `frozen.md5` verified by both; 2.65 node-hours with part 0)

| bar | whole-locus graph, frozen rule (8 per kb, 30 reads) | exon graph (row 2251) | column form | verdict | predicted |
|---|---|---|---|---|---|
| W1 positive groups called >= 0.45 | 30 of 82 = 0.366 (11 of 43, 19 of 39) | 0.378 | 0.390 | FAILS | fails, 0.33: right |
| W2 null groups called <= 0.041 | 59 of 1,843 = 0.032 | 0.044 | 0.041 | HOLDS | holds, 0.03: right |
| W3 called groups that are positive >= 0.30 | 30 of 89 = 0.337 | 0.274 | 0.296 | HOLDS | holds narrowly, 0.33: right |
| W4 reference-sequence clusters among null calling clusters <= 0.15 | 23 of 51 = 0.45 | 0.55 | - | FAILS | holds, 0.10: WRONG |
| W5 human, unseen: real share above the column form's, recall >= column - 0.05 | real share 0.094 (40 of 95 positive, 23 of 576 null = 0.040); recall 0.421 | - | real share 0.155 (43 of 95, 14 of 576 = 0.024); recall 0.453 | FAILS on the real share | fails on recall with a higher real share: WRONG way round |

**Verdict: NOT better than columns** (W2 and W3 hold, W5 fails). Row closed, no further graph arm.

Reading.
- On the gorilla the whole loci did what the recount said: a quarter fewer null calls than the exon graph (59 v 82),
  the same positives (30 v 31), real share 0.34 against the column form's 0.30. But these parts motivated the change.
- On the unseen human part the whole-locus graph calls MORE null groups than the column form (0.040 v 0.024) and
  slightly fewer positives (40 v 43); real share 0.09 v 0.16. The gorilla gain does not carry over.
- W4: the sites that equal the reference OUTSIDE the exons fell from 2,223 to 666, as intended. The ones that equal the
  reference INSIDE an exon did not (2,178 to 2,067): the read lies on another copy's path in the graph than where
  minimap2 places it (CORRECTED post hoc, section 3 below: 0.83 are on the same locus; the likely cause is junctions the
  graph has no edge for). That second cause is not a missing path and the whole loci do not touch it.
- Graph coverage: 0.994 of read bases on the gorilla graphs (exon graph 0.98), 0.957 on the human subset.
- IsoCon's test against the DNA truth is unchanged (rejects 0.16 of sequences with no base in either haplotype).
- Row 2010's rule (1, 20) on this dump: gorilla 58 of 82 positive, 558 of 1,843 null; human 68 of 95, 162 of 576.
Not done: the human calls against the haplotypes; W4's check on the human part; why read placement on the graph
differs from minimap2's (aligner or the lined-up copies).

## Post hoc: the items left unchecked (user 2026-12-09: "lets check for the not checked items")
No bar, nothing above changes. Workspace `r2258_graph_whole/posthoc/` (`human_truth.sbatch` job 4591637, `placement.py`,
`test.sbatch` job 4591638; about 0.15 node-hours).

**1. The human calls against HG002's haplotypes.** 23 null and 40 positive groups called.
- Sites: 17 of the 23 null groups and 37 of the 40 positive groups hold a calling cluster with all or most sites in the
  DNA. The null calls are real sequence, not errors.
- Place (`null_calls.py`): of 44 calling clusters in positive groups 23 are "separate place", of 26 in null groups 1.
  As in row 2010 this class marks the removed copies, and it needs the haplotype assemblies.
- IsoCon's test: rejects 46 of 260 = 0.18 of the candidates with no base in either haplotype (gorilla 0.16).

**2. W4 on the human part.** 14 of the 26 null calling clusters are reference sequence at the read's own place (0.54;
gorilla 0.45); 12 of the 23 null groups are called only through such clusters, 8 hold a cluster that differs from the
reference, 3 unjudged. The column form calls 14 null groups on the subset, 3 of them among the graph's 23.

**3. Why the graph reports bases that equal the reference inside an exon** (gorilla parts 1 + 2, representative reads
of called groups). Not the choice between copies, as written in the Outcome: that reading was WRONG.
- 18,985 of 22,902 such read-by-site observations (0.83) are on the SAME locus in the graph and in the linear
  alignment; 3,904 on another locus of the group; 13 on no locus of the group.
- Same locus: 1,207 of the 1,239 reads concerned (0.97) carry a splice junction the graph has no edge for (the graph
  has edges only between neighbouring merged exons: no skipped exon, no junction inside a merged exon). But 781 of the
  1,069 other representative reads (0.73) carry one too, so this is the likely cause, not a shown one. 4,944 of the
  observations lie within 30 read bases of such a junction, 10,782 farther than 30 bases from any junction.
- Another locus (169 reads): for 105 the linear alignment matches at least 10 bases more than the graph alignment
  (the graph alignment is worse although the locus is in the graph), 28 within 10 bases (a near tie), 36 better on the graph.
So the remaining false calls of the graph form come mostly from how spliced reads are laid on a graph that lacks most
of their junctions (0.73 of reads use one it has no edge for), not from the lining-up of copies.

**4. Tests after the `--whole` change.** Whole `cargo test --release --no-fail-fast`: exit 0, no failed suite; pytest
exit 0; the tool's self-test passes.

Standing: the verdict (not better than columns, closed). A graph with an edge for every junction seen in the GTF is
untested; it is not run here because the row's verdict rule allows no further graph arm.


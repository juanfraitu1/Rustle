# Pre-registration, row 2251: sequences the reference lacks, and errors apart from variation, read on the family graph (2026-12-09)

User /goal of 2026-12-09: move the detection of sequences the reference lacks, and the separation of variation from
errors, onto the family variation graph, and settle whether the graph form is better than the column form.
Workspace `r2251_graph_novel`. Written before any number of the graph form on any part was computed, except the smoke
run named below.

## What exists and what is new
- Column form (rows 1983, 2004, 2010; not rerun): reads on the linear reduced reference, IsoCon's test per locus and
  isoform (`locus_sequences.py`), sequences of a locus sharing half of their linked sites merged, a group called when a
  merged cluster has >= 20 reads and >= 1 linked substitution per kb (`linked_divergence.py --merged --rule 1,20,0`).
- Graph tools that exist: `psv_colors.py sites / calls` (row 2133: PSVs as substitution bubbles; a read is given the
  allele node its alignment walks, its own base is never read).
- New: `psv_colors.py novel` and `branches`, `novel_truth.py`; `linked_divergence.py` reads a `span` column when a dump
  has one (two-line change, column dumps unchanged).

## The graph form (frozen: `r2251_graph_novel/frozen.md5`)
Per group of the detector (the same groups as the column form, from the same `masked.con.tsv`):
1. Each locus of the group = its exons merged and joined in transcript order, taken from the reduced reference (N left
   out), one path. minimap2 asm20 between the loci, best record per ordered pair, seqwish (`psv_colors.build`).
2. The group's primary reads on the graph by GraphAligner (`-x vg`), every piece of a read that does not overlap a
   better piece. Nothing from the linear alignment is used except which reads belong to the group.
3. A read base that differs from its node: at a PSV bubble (substitution bubble, ultrabubble of `vg snarls`, no folded
   node: the defaults of row 2133) it is compared with the other alleles; equal to one of them = another copy's base,
   not reported. Every other mismatch is an UNMATCHED base. Off a bubble every copy carries the node's base, so a
   mismatch there is unmatched too. Indels under 20 bases are kept for the test; longer deletions are left uncovered.
4. IsoCon's test (`recurrence_test.decide`, alpha 0.01, ratio 5, 1,000 patterns: the column form's values) per place
   (the path a read covers most) and exon chain, on graph coordinates; the alleles of a bubble share one coordinate.
5. Sequences of >= 3 reads -> `dump.tsv` in the column form's format; `linked_divergence.py --merged` merges them over
   the whole group graph and applies the rule. Per kb = per kb of the median aligned length of the sequence's reads
   (the column form divides by the genomic span of the sites it covers; the two are not the same number).
6. `branches`: every calling cluster as node:offset:base with its reads.

A design fact known before any run: 71 of the 124 removed copies sit in families of two copies. Their graph has one
path left and no PSV bubble, so a form that reads bubbles only cannot call them. The primary form therefore reads
every position (step 3); the bubble-only form (`dump.bubbles.tsv`: the same sequences, linked sites counted at PSV
bubbles only) is reported beside it as the literal reading of "at every PSV bubble" and decides nothing.

Smoke run (seven development groups of part 0, to see the tool run; no group was scored): 51 cells tested, none
skipped, every read aligned, 1 s.

## Data
Row 2004's removal on gorilla KB3781 (its own reference, one expressed copy per family set to N, parts by
`hide_real.py --seed 2004`). Part 0 = development (as in row 2010); parts 1 and 2 pooled = judged. Groups as there:
positive = >= 10 primaries of removed copies, null = none and >= 20 primaries.

## The rule
Row 2010 chose its rule on part 0 from a grid. The graph form does the same, by a criterion fixed here: on part 0, over
K in 1, 2, 3, 5, 8 linked substitutions per kb and M in 5, 10, 20, 30 reads (the grid `--merged` prints), the rule that
calls the most positive groups among those calling <= 0.041 of the null groups; ties: larger M, then larger K. If no
rule stays under 0.041, the one with the lowest null share. The chosen rule is written into this file before parts 1
and 2 are run. Row 2010's own rule (1, 20) on the graph dump is reported beside it.

## Bars (the user's, parts 1 and 2 pooled)
- G1: positive groups called >= 0.45 (column form 32 of 82 = 0.39).
- G2: null groups called <= 0.041 (column form 76 of 1,843).
- G3: called groups that are positive >= 0.30. The goal text gives the column form as 0.17; that figure is row 2194's
  (human). On this data the column form has 32 of 108 = 0.296. The bar stays 0.30 as set.
- G4: candidates of the test (every distinct sequence before the test, >= 3 reads, >= 1 substitution) are judged
  against KB3781's maternal and paternal assemblies (`novel_truth.py`: a substitution is in the DNA when most of the
  candidate's representative reads match there in their primary alignment to either haplotype). Class `none` = no
  substitution of the candidate is in the DNA: neither a copy nor an allele. The test rejects >= 0.80 of them.
  Groups on the mitochondrial contig are left out (the haplotype assemblies do not hold it); up to 20,000 candidates
  in md5 order. Reported beside it: `none` without the candidates whose substitutions are all G or C (RNA editing
  leaves those and is not an error), and how many `dna` candidates the test keeps.
- G5: the same tool and rule on HG002 on CHM13 (the inputs of row 2019: `det.tsv`, `sub.gtf`, `full.bam`), nothing
  changed: groups called by each form, groups called by both, and the class of the graph form's candidates against
  HG002's own haplotypes. There is no removed copy there, so G5 has no bar.
- Stop rule (the user's): if G3 fails, FAIL with no further arm.

Description only: the bubble-only form; share of read bases aligned to the graph; cells skipped over 1,000 patterns;
null calls by number of primaries; calling clusters as branches.

## Predicted
G1 fails (about 0.38: the ceiling is the same reads). G2 holds near its bar. G3 fails, between 0.25 and 0.30: the false
calls of the column form are the second haplotype's alleles, which no copy's node carries either. G4 fails (about
0.7: recurring bases that are not in the DNA include RNA editing, which the test keeps). The bubble-only form calls
under a third of the positive groups.

## Limits known before looking
The limits of rows 2004 and 2010 (same individual as the reference, an N block is not a collapse, one tissue). Joined
exons hide alternative splice sites inside an exon; a read is cut where it skips an exon. Reads that reach beyond the
group's exons are read only where they align. Graph coordinates of an indel depend on the walk's direction.
Cost: about 1.5 node-hours for part 0, 3 for parts 1 and 2 with the truth alignments, 2 for HG002.

## Amendment 1 (2026-12-09, before any number): memory
The first part 0 job was killed for memory after 29 minutes with nothing scored: one group holds 480,000 reads, and
`decide` builds its table of every read against every site before its own 1,000-pattern guard skips the cell.
`novel` now counts the distinct sets of recurring variants in a cell first; over 1,000 means over 1,000 patterns, so
the cell is skipped as `decide` would have skipped it. Same outcome by construction; `frozen.md5` renewed.

## Amendment 2 (2026-12-09): part 0 (development) and the rule, written before parts 1 and 2 were run
Job 4583917, 22 minutes: 966 groups, every one with a graph; 2,611,299 of 2,611,359 reads aligned, 0.976 of their bases
on the graph; 11,706 cells tested, 163 skipped over 1,000 patterns. Part 0 has 44 positive and 777 null groups
(row 2010's column form there: 23 and 30 called).

Positive / null groups called on part 0, every position (the primary form):

| reads >= | K = 1 | 2 | 3 | 5 | 8 |
|---|---|---|---|---|---|
| 5 | 40 / 418 | 39 / 303 | 34 / 240 | 33 / 179 | 29 / 143 |
| 10 | 37 / 351 | 37 / 237 | 32 / 176 | 31 / 123 | 27 / 92 |
| 20 | 34 / 254 | 34 / 161 | 30 / 114 | 29 / 71 | 24 / 54 |
| 30 | 31 / 210 | 31 / 126 | 27 / 90 | 27 / 57 | 23 / 42 |

No rule stays under 0.041 of the null groups (31 of 777). By the registered criterion the rule is the one with the
lowest null share: **K = 8, M = 30** (23 of 44 positive, 42 of 777 = 0.054 null). It is frozen for parts 1 and 2.

Bubble-only form on part 0: at most 6 of 44 positive groups (K = 1, 5 to 10 reads) and no null group under any rule.
It stays description; it is reported on parts 1 and 2 at K = 1, M = 10 (the same criterion applied to its own grid:
most positive groups, ties to the larger M).

## Outcome (parts 1 and 2 pooled, job 4584071; HG002 job 4584074; `frozen.md5` verified by both)

| bar | graph form, frozen rule (8 per kb, 30 reads) | column form (row 2010) | verdict | predicted |
|---|---|---|---|---|
| G1 positive groups called >= 0.45 | 31 of 82 = 0.378 (7 of 43, 24 of 39) | 32 of 82 = 0.390 | FAILS | fail, about 0.38: right |
| G2 null groups called <= 0.041 | 82 of 1,843 = 0.044 (by primaries 13 / 590, 34 / 619, 35 / 634) | 76 of 1,843 = 0.041 | FAILS | hold near the bar: wrong |
| G3 called groups that are positive >= 0.30 | 31 of 113 = 0.274 | 32 of 108 = 0.296 | FAILS | fail, 0.25 to 0.30: right |
| G4 the test rejects >= 0.80 of candidates with no base in the DNA | 67 of 402 = 0.167 | not measured | FAILS | fail, about 0.7: right on the verdict, far off on the size |

By the stop rule (G3 fails) the row is a FAIL and no further arm is run.

Beside it, as registered:
- Row 2010's own rule (1 per kb, 20 reads) on the graph dump: positive 57 of 82 (0.695), null 581 of 1,843 (0.315); of
  its calls 0.089 are positive. Per kb of read length the rule is far looser than per kb of genomic span.
- Bubble-only form (1 per kb, 10 reads): positive 4 of 82, null 2 of 1,843. Almost nothing is called, in either class.
- G4 detail: 8,587 candidates judged. All substitutions in the DNA: 7,787, the test keeps 7,402 (0.951). None in the
  DNA: 402, kept 335; without the editing-like ones 168, rejected 29 (0.173). Mixed 378, unjudged 20.
- The graph: every group got one (1,100 and 1,082); 0.982 of the bases of aligned reads lie on it; cells skipped over
  1,000 patterns 215 of 14,872 and 162 of 12,571. Calling clusters as branches: 53 and 68 (`part.N/branches.tsv`).
- G5, HG002 on CHM13, nothing changed: 1,252 groups, 0.932 of read bases on the graph. Groups called: graph form 111,
  column form 71, both 20; bubble-only 10. Candidates against HG002's own haplotypes: none in the DNA 322, rejected
  57 (0.177); without the editing-like ones 106, rejected 26 (0.245); all in the DNA 5,522, kept 5,181 (0.938).

Reading.
- The detection can be run on the family graph: every read aligns, the test and the linked-site rule work on graph
  coordinates, and each call comes out as a branch (node, offset, base, reads). As a detector it is not better than
  the column form on any bar: the same recall, slightly more groups called where nothing was removed, a slightly lower
  share of real calls. The allele-against-copy limit is the same on the graph.
- The frozen rule is unstable between parts (7 of 43, then 24 of 39 positive groups): a threshold of 8 per kb sits
  inside the range of the removed copies' own divergence. That is a weakness of this row's rule choice, not a finding
  about graphs.
- Reading only PSV bubbles finds almost nothing, because most removed copies leave a graph with one path, and where
  bubbles exist a removed copy seldom carries a base that none of the other copies has there.
- IsoCon's test does not separate errors from variation by the DNA truth: it keeps five in six of the recurring
  sequences that have no base in either haplotype, on both samples. Most of those are not editing-like. What they are
  (recurring sequencing errors, alignment at the ends of joined exons, RNA changes) was not looked at.
- On HG002 the two forms call mostly different groups (20 shared of 71 and 111). Followed up below (post hoc).
Not done: a per-part or per-family rule. (The null calls against the haplotypes: done below, post hoc.)

## Post hoc: the three items left unchecked (user 2026-12-09: "lets check for the 'not checked' items")

Not an arm and not a bar; nothing above changes. Scripts and outputs: workspace `r2251_graph_novel/posthoc/`
(`sites.py`, `refmatch.py`, `place.sbatch`, `refmatch.sbatch`, `test.sbatch`; jobs 4590039, 4590047, 4590111, about 0.4
node-hours). Each calling cluster of the graph form was judged three ways: its sites against the two haplotypes (the
alignments of this row), its reads against the haplotypes by place (`null_calls.py` of row 2010), and its sites against
the LINEAR reference where the read's own primary alignment lies.

**1. What the graph form's null calls are.** 82 null groups called = 72 judged + 10 mitochondrial (5 per part; the
haplotype assemblies lack that contig).

| calling clusters in null groups (parts 1 + 2) | clusters |
|---|---|
| reference sequence the graph does not hold: more than half of the sites are the reference's own base at the read's primary place | 41 |
| allele of the locus (fits a haplotype where the plain reads land) | 14 |
| differences stay on both haplotypes | 10 |
| fits a haplotype, no plain read to compare | 4 |
| unjudged | 6 |
| separate place | 0 |

39 of the 72 judged null groups are called ONLY through reference-sequence clusters. Their sites lie outside every
exon of the GTF (parts 1 + 2: 2,223 of 4,401 reference-matching sites of called groups; HG002 5,764 of 7,811) and are in
the individual's DNA: reads that run past the annotated exons (retained intron, longer end, unannotated exon). The
graph of this row is built from exons joined, so it has no path for that sequence and reports it as unmatched; the
column form reads the genome and sees no difference. A second, smaller part matches the reference INSIDE an exon
(2,178 sites): the read sits on another copy's path where seqwish did not line the copies up in a bubble.
In positive groups 8 of 34 clusters are reference sequence too; 11 are "separate place", the class of a real removed
copy (null: 0).

**2. Why the two forms disagree on HG002** (71 column, 111 graph, 20 both).
- Column only, 51 groups: 44 are called on the graph dump at the column form's own rule (1 per kb, 20 reads); they fall
  under the graph rule's 8 per kb (median of their best cluster 2.4 per kb). A difference of rule, not of form.
- Graph only, 91 groups: 54 are called only through reference-sequence clusters (see 1), 30 hold a cluster that
  differs from the reference, 7 unjudged.
- At one rule (1, 20) the graph form calls 505 of 1,252 groups against the column form's 71.
- The 4 column clusters of class "separate place" (row 2019) are all in groups both forms call.

**3. What the recurring sequences are that are not in the DNA** (G4). Of 2,844 such sites on KB3781, 2,241 are plain
mismatches against both haplotypes inside the read, 423 are clipped there, 180 inserted; 454 lie within 100 bases of a
read end; 12 lie in a one-base run. So they are not poly-A tails, not homopolymer slips and mostly not read ends. What
makes a base recur in reads and be absent from both assemblies (RNA change other than A>G, a recurring sequencing
error, a place the assemblies lack) is still not known.

**4. Tests.** Whole `cargo test --release --no-fail-fast` on the working tree: every suite passes (0 failed); pytest
over `tools`, `bench/famwise_eval`, `bench/seed_pool` passes; the self-tests of the five scripts of this row pass.

**What follows, and what does not.** The verdict stands as registered: the graph form AS BUILT is not better. But about
half of its false calls come from one build choice (paths = exons joined), not from reading on a graph. Counting only
groups that keep a call without reference-sequence clusters gives null 43 of 1,843 = 0.023 (mitochondrial left in),
positive 25 of 82 = 0.305, real share 25 of 68 = 0.37. That count is NOT a result: the filter was chosen after the
numbers were seen, it uses the linear alignment, and it also removes 6 positive groups; recall stays under the column
form's 0.39 either way. A graph whose paths are whole loci (as the family graphs of row 2087 are) would test it
properly; that is a new pre-registered row and the user's call, since the stop rule of this row forbids a further arm.


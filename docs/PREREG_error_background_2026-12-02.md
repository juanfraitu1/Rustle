# PREREG r2071, step 0: would a family-wide error background remove the sequence test's false sequences? (2026-12-02)

User: "yes lets test the idea of the family-wide error background" (after the question whether we can correct errors or
cluster by them, read as the advisor's "borrowing information across the family"). Rows 2069 / 2070 are taken; this is 2071.

## Idea
The sequence test (IsoCon's logic, N3) calls a variant real when enough reads carry it, given each read's own error rate.
A systematic error (same wrong base or insertion at the same spot, e.g. in homopolymers) recurs across reads and can pass.
Background from the family: at a variant site, the reads of the same tied group whose sequence does NOT carry that variant
show how often it appears by error there. If those reads carry it too, the site is error-like.

## Step 0 (this row; no change to the test)
`bench/o2_truth/error_background_step0.py`, workspace `r2071_error_background`, on row 1931's HG002 run
(`r1931_hg002_sequences/hg`: CHM13-aligned Kinnex, `g.o2.sequences.tsv`, reads re-aligned to HG002 mat / pat).
- Verdict per non-reference sequence (>= 3 reads), logic copied unchanged from row 1931's `explain.py`: in the DNA at
  the best haplotype hit (confirmed) / one lower place / partly / nowhere (false).
- Each variant site (substitution or insertion; the test calls no deletions): background reads = reads of the same group's
  other sequences that do not list the site; ERROR-LIKE = >= 2 of them carry the same variant and they are >= 0.02 of the
  background reads spanning the site. A sequence is ERROR-EXPLAINED when every site is error-like.

## Gate and decision (fixed here)
- S0: the copied logic reproduces row 1931's counts (459 best / 58 one lower / 74 partly / 98 nowhere); else not read.
- E1: error-explained >= 0.10 of the 98 false sequences AND <= 0.05 of the 459 confirmed ones -> GO: build the background
  into the test as its own pre-registered row. Otherwise CLOSED: recurring errors are not why the test makes false
  sequences on HG002.
- Described: error-like sites per verdict class.

## Prediction
CLOSED. The false sequences are more likely alleles missing from the assembly, mixed (chimeric) read groups, or
RNA-level changes (editing) than recurrent errors: HiFi errors are mostly homopolymer deletions, which the test does not
call. Error-explained under 0.10 of the 98.

## Caveats
HG002 only (KB3781, 0.44 nowhere, not run). The background uses reads already in sequences of the group (reads in no
sequence are not seen). The 0.02 / 2-read threshold is chosen here, untuned. A shared real variant that the test failed to
list in a sibling sequence also looks error-like (this biases toward GO, and the confirmed-side bar guards it).

## Run note (before any result was seen)
First run (job 4534107) hit its 1:30 wall and wrote nothing: the script printed only at the end. Implementation changed, method unchanged:
sequences spread over 8 workers, and each sequence's background reads are read once for all of its sites rather than once per site.
Thresholds, verdict logic and gates are as registered. Rerun with a 4 h wall.

## Current state (2026-12-02, job 4534378)
S0 HOLDS: 459 / 58 / 74 / 98, row 1931 reproduced.
E1 CLOSED, as predicted.

| row 1931 verdict | error-explained sequences | error-like sites |
|---|---|---|
| best hit (confirmed) | 103 of 459 (0.224) | 2973 of 6097 |
| one lower | 20 of 58 | 278 of 573 |
| partly | 18 of 74 | 183 of 460 |
| nowhere (false) | 16 of 98 (0.163) | 229 of 618 |

The background marks confirmed sequences more often than false ones. In a tied group, a real allele site of one copy also
appears at a few percent in the other copies' reads, just as an error site does, so "seen elsewhere in the family" does not
separate errors from real variants. A family-wide error background is not a filter for the sequence test. Line closed.
Output: `~/ws/r2071_error_background/result.txt` (per-sequence table plus summary).

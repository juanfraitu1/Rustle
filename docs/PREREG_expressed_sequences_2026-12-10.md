# PREREG row 2306: what is expressed in a group of copies, without naming the copy (2026-12-10)

Registered before the sequence test was run on today's HG002 run. Tool `bench/o2_families/expressed.py` (new,
self-test passes) on the table of `recurrence_test.py` (IsoCon's test ported, row 1926, opt-in `RUSTLE_O2_SEQUENCES=1`).
Workspace `~/ws/r2306_expressed_sequences`. User 2026-12-10, after rows 2304 / 2305: implement the two places where
IsoCon-style clustering still fits (the advisor's method), "at least it would help define better what is expressed".

## Current state
RUN 2026-12-10 (job 4595287, 737 s). A HOLDS, B1 FAILS, B2 FAILS on one of its two measures. The per-group statement is sound on the whole run but reaches one in nine of the `unknown` reads and is weaker there: NOT a candidate product; `expressed.py` stays a tool. See "Outcome".

## Why
Rows 2304 / 2305: half of HG002's tied reads sit where no reference difference lies inside the read and the copies of
the individual cannot be matched to single reference copies (class `unknown`). There "which copy" has no answer;
"how many different sequences are expressed" has one. The sequence test exists and was checked once on HG002 (rows
1931 / 1933, defaults of 2026-11-23: non-reference sequences in the DNA 0.735, nowhere 0.151; count equal to the
haplotypes' at 0.85 of loci x isoforms). Missing: (1) a statement per group of copies; (2) whether it describes the
`unknown` reads and holds there.

Seen: rows 1931 / 1933 (the figures above), rows 2304 / 2305 in full. Not seen: any sequence table of the row 2219 run,
any join with the classes of row 2305.

## The statement, fixed here
Per group of tied copies (the test's group): copies C = its loci; sequences S = the distinct sequences the test keeps
in the isoform that shows the most; reference / non-reference among them.
- `at_most_copies`: S <= C. - `alleles_suffice`: C < S <= 2 C. - `more_than_two_per_copy`: S > 2 C.
The statement never names a copy.

## Run
The sequence test, unchanged, on the row 2219 run of HG002 (today's defaults; table written to this row's folder),
`--editing 2` and the tie table as the stage passes them. Reads of kept sequences aligned to HG002 maternal and
paternal as in row 1931; lookup `r1931_hg002_sequences/explain.py` and count check `r1928_real_haplotypes/hap_score.py`,
both unchanged, on all groups and on the groups that hold `unknown` reads of row 2305 (U + S, 7,852 reads).

## Bars (mine)
- **A, the definition on today's run (a repetition of rows 1931 / 1933):** non-reference sequences found nowhere on
  either haplotype <= 0.20; count equal to the haplotypes' >= 0.80 of loci x isoforms.
- **B1, reach:** `unknown` reads of row 2305 that are on a kept sequence >= 0.60.
- **B2, validity where it is needed:** on the groups holding `unknown` reads, the two measures of A at the same bars
  (judged with >= 50 non-reference sequences and >= 50 loci x isoforms; else NOT JUDGED).
- Reported: the three statements over all groups and over the `unknown` groups; sequences against copies there.
If A and B2 hold: the per-group table becomes a candidate product of the opt-in (`PREFIX.o2.expressed.tsv`); wiring and
any default are the user's call. If B1 fails, the table describes only part of those reads: say which part.

## Predictions (mine)
A holds (about 0.15 and 0.85, as before). B1 FAILS (0.3-0.5: the test reads exact ties with >= 2 reads per sequence;
the `unknown` class also holds reads tied within 10). B2: nowhere <= 0.20 fails narrowly on these groups (arrays:
0.2-0.3), count holds. Most groups `at_most_copies`; `more_than_two_per_copy` under 0.05 of groups.

## Limits
One individual. The lookup's truth is the two assemblies (arrays are where assemblies are weakest). A sequence is
defined inside one isoform; S is the largest isoform's count, a lower bound when isoforms carry different copies.
Rows 1983 / 2004 / 2194 stand: more sequences than copies is NOT a detector of a missing copy (not specific), and this
row does not reopen that; the third statement is a description, not a call.

## Correction (2026-12-10, tool fault, statements only)
`expressed.py` grouped a group's sequences by isoform index alone; the index belongs to the locus the reads are read
at. Fixed (key = locus read at x isoform), tables recomputed. No bar is touched (the bars use the lookup and count
scripts of rows 1931 / 1928 and the read reach, all unchanged; the subset of `unknown` groups is byte-identical).
Corrected: all 226 groups `at_most_copies` 216, `alleles_suffice` 7, `more_than_two_per_copy` 3; **328** sequences on
1,565 copies; 154 groups show a non-reference sequence in their largest cell. The 14 groups holding `unknown` reads:
13 / 0 / 1; 24 sequences on 197 copies. SUPERSEDED figures below: 215 / 8 / 3, 463 sequences, 156 groups, 43 sequences.
Where the unreached `unknown` reads are: `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`, "Open items, checked", item 3.

## Outcome (2026-12-10; the statement counts are SUPERSEDED by the correction above)
Sequence test on the row 2219 run: 350 groups, 1,435 sequences kept (63 s). 226 groups have a kept sequence.

| bar | result | | 
|---|---|---|
| A nowhere on either haplotype <= 0.20 | 65 of 464 = 0.140 (in the DNA at the best hit 312, one lower place 28, partly 59) | HOLDS |
| A count equal to the haplotypes' >= 0.80 | 472 of 549 = 0.860 (over 61, under 16); purity 625 of 684 | HOLDS |
| B1 `unknown` reads on a kept sequence >= 0.60 | 862 of 7,852 = 0.110 | FAILS |
| B2 nowhere <= 0.20, groups holding `unknown` reads | 33 of 125 = 0.264 (best hit 62, lower 6, partly 24) | FAILS |
| B2 count >= 0.80, same groups | 129 of 143 = 0.902; purity 145 of 156 | HOLDS |

Statements: all 226 groups: `at_most_copies` 215, `alleles_suffice` 8, `more_than_two_per_copy` 3; 463 sequences on
1,565 copies; 156 groups show a non-reference sequence. The 14 groups holding `unknown` reads: 13 / 0 / 1; 43
sequences on 197 copies.

Predictions: A as predicted (0.140, 0.860). B1 fails as predicted but lower than my 0.3-0.5. B2 as predicted (nowhere
0.264 inside my 0.2-0.3, count holds). Statements as predicted (3 of 226 = 0.013 over two per copy).

## Reading
On the whole run the count of expressed sequences per group is as good as on 2026-11-23 (0.86 of the non-reference
sequences are at least partly in the individual's DNA, the count matches the haplotypes' at 0.86 of loci x isoforms).
Groups express far fewer sequences than they have copies (463 on 1,565): the statement that can be made is "at most S
of the C copies' sequences are expressed", in 215 of 226 groups.
It does not answer the arrays of row 2305: only 0.11 of the `unknown` reads are on a kept sequence (14 groups), and
there one non-reference sequence in four is found on neither haplotype. Not examined: where the other 0.89 of those
reads are (near ties that are not exact, ambiguous patterns, single reads), and whether the 33 unexplained sequences
are assembly gaps in arrays or artefacts.

Living document for rows 2304, 2305, 2306, 2311: `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`.

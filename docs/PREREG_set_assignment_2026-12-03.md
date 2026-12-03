# PREREG row 2094: a read gets the set of places it cannot tell apart (2026-12-03)

Registered before any count. `bench/o2_truth/own_genome_sim.py setthird / setother` with `OGS_RULES=2` (self-test passes).
Workspace `~/ws/r2094_set_assignment`. No new mapping: reads, alignments, copy models and truth of rows 2085 and 2086.

## Question (user, 2026-12-03)
"What do we need to claim that we can assign reads to copies; the bar is at least slightly better than minimap2."
Ten rows tried to choose ONE place better than minimap2's primary and none won (1412, 1648, 1777, 1783, 1922, 1923, 2046,
2047, 2089, 2090). The claim tested here is another one: a read is given one place when it has a clear lead, and the set
of places it cannot tell apart when it has none; the true place is in that set more often than under the primary, and
nearly every read still gets one place.

## The set
The primary, and every record of the read within 10 `ms` of the read's best record (the band of the tie table of stage
`o2`). A place = the family copy under the record, or (contig, start) when the record is on no copy model.
Reported beside it, same counts: bands 0, 20, 50, and every record minimap2 reported.

## Truth and classes
Those of row 2085 (rules 2), unchanged: a read's possible origin copies from its two own haplotypes, right = the place
the counterpart table names (array level inside arrays). A read is RIGHT under a set when any member is RIGHT.
ABSENT, off-a-copy and UNDEFINED reads keep their class (a set cannot repair them); denominators as row 2085.

## Gate
S0: on HG002 on CHM13 the primary reproduces row 2085 D1 (RIGHT 124,828, WRONG 597).

## Bars, per reference, band 10
- C1 (containment): of the reads whose primary is at a WRONG place, at least one third have the right place in the set.
  (The set holds the primary, so it can never be worse; one third is what makes it worth a claim.)
- C2 (sharpness): at least 0.98 of the scored reads get one place.
- C3 (against "minimap2 with all its secondaries"): wrong primaries repaired per read given a set are at least twice
  those of the set of all records.

Development (seen: row 2088 gives C1 = 359 of 597 here): HG002 on CHM13. Reported, no verdict.
Confirmation, human: HG002 reads on the eight haplotypes of row 2086. Each of C1, C2, C3 holds on at least 6 of 8.
Confirmation, apes: gorilla KB3781 and chimpanzee AG18354, reads with a clear origin on the other haplotype of the same
individual (`setother`; the classes of row 2085 D3 / C1). C1 and C2 hold on both.
Reported: HG002 on its other haplotype.

The claim may be made when the human and the ape confirmation both hold. If C1 holds and C2 fails, the claim is made
with the measured share of reads given one place, not as "nearly every read".

## Prediction
C1 holds on all eight humans (0.45-0.65) and both apes. C3 holds everywhere. C2 is the uncertain one: families in
arrays have many near-tied copies; I expect 0.96-0.99 and a failure on at least one reference; the 6-of-8 bar holds narrowly.

## Limits
- The set is made of minimap2's own records: the result says what the primary hides, not that another aligner is beaten.
  The "all records" arm depends on the mapping options (`-N 20 -p 0.5`; CHM13's file was made with more secondaries).
- Inside arrays the truth is at array level: two copies of one array count as two places in C2 and as one in C1.
- The apes are scored on the other haplotype of the same individual and on clear-origin reads only (about half the reads).
- The reads are those that touch a family copy; shares are of those, not of a whole sample.
- Sets of places per read, not counts per copy: what a downstream count does with a set is not tested here.

## Current state (2026-12-03, job 4544914, 99 s)
S0 HOLDS (124,828 / 597).

| reference | primary right | right place in the set | wrong primaries repaired | reads given one place | mean places of the others | C1 | C2 | C3 |
|---|---|---|---|---|---|---|---|---|
| DEV HG002 on CHM13 | 0.9946 | 0.9974 | 357 of 597 (0.598) | 0.9536 | 2.09 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG00438.maternal | 0.9722 | 0.9823 | 1227 of 1362 (0.901) | 0.9594 | 2.56 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG00438.paternal | 0.9812 | 0.9939 | 1577 of 2116 (0.745) | 0.9338 | 2.32 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG01891.maternal | 0.9907 | 0.9945 | 467 of 895 (0.522) | 0.9619 | 2.36 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG01891.paternal | 0.9853 | 0.9866 | 161 of 311 (0.518) | 0.9697 | 2.26 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG02257.maternal | 0.9815 | 0.9911 | 1183 of 1988 (0.595) | 0.9259 | 2.39 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG02257.paternal | 0.9872 | 0.9928 | 692 of 1287 (0.538) | 0.9370 | 2.37 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG03516.maternal | 0.9890 | 0.9941 | 561 of 909 (0.617) | 0.9387 | 2.47 | HOLDS | FAILS | HOLDS |
| HUMAN HG002 on HG03516.paternal | 0.9799 | 0.9830 | 377 of 2240 (0.168) | 0.9531 | 2.47 | FAILS | FAILS | HOLDS |
| APE KB3781 other haplotype | 0.9902 | 0.9938 | 246 of 667 (0.369) | 0.9817 | 2.07 | HOLDS | HOLDS | HOLDS |
| APE AG18354 other haplotype | 0.9951 | 0.9958 | 79 of 512 (0.154) | 0.9903 | 2.27 | FAILS | HOLDS | HOLDS |
| REPORTED HG002 other haplotype | 0.9941 | 0.9963 | 109 of 279 (0.391) | 0.9540 | 2.15 | HOLDS | FAILS | HOLDS |

**NOT CONFIRMED as registered.**
- Human confirmation FAILS on C2: C1 holds on 7 of 8 (0.52-0.90; HG03516 paternal 0.17), C3 on 8 of 8, C2 on 0 of 8
  (0.926-0.970 of the reads get one place, bar 0.98). I predicted C2 "narrowly holds on 6 of 8": wrong.
- Ape confirmation FAILS on C1: gorilla KB3781 holds all three (0.369, 0.982); chimpanzee AG18354 repairs only 79 of
  512 wrong primaries (0.154). I predicted C1 on both apes: wrong.
- My estimate to the user before the row ("about 0.9% of the reads get a set", from row 2088) was wrong by five times:
  4.6% on CHM13. Row 2088 counted only wrong-place family alignments; a set also holds near-tied records at the right
  place (other copies of the same array) and on no copy model.

What the numbers do show (by the clause registered above: C1 holds, C2 fails -> the measured share is stated):
on nine of ten references the set of band 10 holds the right place for 0.52-0.90 of the reads the primary places
wrongly (human) while 3-7% of the reads get about 2.3 places instead of one; against minimap2 with all its
secondaries it repairs 2-16 x more per read given a set. Band 0 (exact ties only) on CHM13: 191 of 597 repaired with
2.8% of the reads given a set.

Not looked at (would be post hoc): how many sets lie inside one array (one place at the truth's level), and why
HG03516 paternal and the chimpanzee repair so little (their wrong primaries are mostly more than 10 `ms` from the
right place, or the right place has no record).
Files: workspace `r2094_set_assignment/` (one `.txt` per reference with every band, the scorer's snapshot).

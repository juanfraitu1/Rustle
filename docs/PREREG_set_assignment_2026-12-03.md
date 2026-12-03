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

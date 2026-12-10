# Pre-registration: second design for the partial reads (row 2322)

## Current state
RUN 2026-12-10. Bars 1, 2a, 2b, 5 HOLD; bar 3 FAILS again (HG002 0.790, gorilla 0.880). NOT a candidate for the count; last design. See "Outcome".

Row 2318 allowed one design; its bar 3 failed. Asked how to end the goal, the user chose "Allow a second design"
(2026-12-10): join rows with the same alleles inside a cell of partial reads. This design was chosen AFTER seeing
row 2318's numbers (33 of 419 such cells on HG002 hold two rows with the same alleles, 56 surplus rows); that is on
the record, and the gorilla and mouse were seen too. Nothing else changes.

## Design: `recurrence_test.py --partial-reads joined`
As `--partial-reads` of row 2318 (now `plain`), and: after the test and the editing fold, the sequences of one cell of
partial reads that carry exactly the same alleles become one sequence, before the rule "a row needs >= 2 partial
reads". Sequences with equal alleles cannot disagree at a site both cover. Rows of full isoforms are untouched.

## Bars (those of row 2318, same readings)
1. Reach of the 7,852 `unknown` reads >= 0.40.
2. Non-reference sequences on neither haplotype <= 0.20: (a) all groups, (b) groups holding `unknown` reads.
3. Share of cells whose count equals the haplotypes': HG002 >= 0.860, gorilla >= 0.913 (all cells of the new table).
   Also reported, no bar: the cells of partial reads alone (row 2318: 282 of 412).
5. Cost <= 900 s.
Bar 4 (the lookup) was settled in row 2318 and is not rerun. Mouse once, no bar.

## Predictions
1 holds (0.41-0.43: joined rows reach two reads more often). 2a, 2b hold. 3 FAILS on both (HG002 about 0.80,
gorilla about 0.88): the 56 surplus rows are a small part of the 173 cells over. 5 holds.

## Stop rule
This is the last design. Whatever bar 3 gives is recorded; no third design without a new word from the user.

## Outcome (2026-12-10, job 4595830, 23 min)
| bar | row 2318 (plain) | joined | |
|---|---|---|---|
| 1 reach of the 7,852 `unknown` reads >= 0.40 | 3,191 = 0.406 | 3,195 = 0.407 | HOLDS |
| 2a on neither haplotype <= 0.20, all groups | 107 of 1,046 | 107 of 1,033 = 0.104 | HOLDS |
| 2b the same, groups holding `unknown` reads | 44 of 308 | 44 of 304 = 0.145 | HOLDS |
| 3 count agreement share, HG002 >= 0.860 | 754 of 961 = 0.785 | 761 of 963 = 0.790 (over 168, under 34) | FAILS |
| 3 the same, gorilla >= 0.913 | 153 of 175 = 0.874 | 154 of 175 = 0.880 (over 21) | FAILS |
| 5 cost <= 900 s | 91 s | 30 s + 63 s = 93 s | HOLDS |

Joining removes 71 of 2,620 rows on HG002, 4 of 379 on the gorilla, none on the mouse (67 of 279 groups with a
non-reference sequence, unchanged). Cells of partial reads alone on HG002: 289 of 414 agree (was 282 of 412), over
107; one real sequence each 636 of 810 = 0.785.
**Verdict: bar 3 fails again; rows with the same alleles were a small part of the over-count.** `--partial-reads`
(either mode) is NOT a candidate for the count. This was the last design.
Predictions: 3 right (expected about 0.80 and 0.88), 2a, 2b, 5 right; 1 holds as predicted but at 0.407, just under
the 0.41-0.43 I expected.
Not examined: what the remaining 107 over-counted cells of partial reads hold.

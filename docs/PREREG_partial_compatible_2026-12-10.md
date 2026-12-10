# Pre-registration: third design for the partial reads (row 2324)

## Current state
RUN 2026-12-10. Bar 1 FAILS (reach 0.351), bar 3 FAILS (HG002 0.813, gorilla 0.880); 2a, 2b, 5 hold. "Sequence test for the arrays" is CLOSED by the goal's stop rule. See "Outcome".

Rows 2318 and 2322 failed bar 3. Asked again, the user chose "Allow a third design" (2026-12-10). This design is
chosen AFTER two outcomes and after the description below, on the same samples; a pass here is weaker evidence than
a first-design pass and would need an unseen sample before anything is offered as more than a switch.

## Seen before the design (HG002, table of row 2322, description)
Rows from partial reads: 1,144 of 1,735 row pairs inside a cell are the same copy and the same haplotype split in two
(539 two alleles of one copy, 52 different copies). Rebuilt from the read cache, pairs of rows with >= 3 partial reads
in one cell: 2,306; they differ at a site both cover 1,341; share no site 703; agree at every shared site 262. So 0.42
of the pairs are kept apart by coverage only; the rest differ at a covered site and are NOT addressed by this design.

## Design: `recurrence_test.py --partial-reads compatible`
As `joined`, and then, inside a cell of partial reads: two sequences are compatible when they agree at every site
both cover (sharing no site counts as compatible). From the least supported up, a sequence whose compatible partners
are all compatible with each other joins the best supported of them, when that one has at least as many reads;
repeated until nothing changes. A sequence left
with partners that disagree among themselves is ambiguous and set aside (the rule the test already has for a nested
pattern with several hosts). Rows of full isoforms are untouched.

## Bars (those of rows 2318 / 2322, same readings)
1. Reach of the 7,852 `unknown` reads >= 0.40.
2. Non-reference sequences on neither haplotype <= 0.20: (a) all groups, (b) groups holding `unknown` reads.
3. Share of cells whose count equals the haplotypes': HG002 >= 0.860, gorilla >= 0.913.
5. Cost <= 900 s.
Mouse once, no bar.

## Predictions
3 FAILS on HG002 (about 0.82: under half of the split pairs are addressed) and on the gorilla (about 0.89). 1 is at
risk: setting ambiguous sequences aside loses reads, 0.38-0.41. 2 and 5 hold.

## Stop rule
Recorded whatever it gives. No fourth design on these samples: three looks at the same data are the limit I put on
this (mine); a further one needs an unseen sample.

Before any run: the first self-test of the code failed (a sequence fitting two disagreeing ones absorbed one of them);
the "at least as many reads" clause above is the fix. Job 4596078 was submitted by mistake after that failed
self-test and cancelled before it started the test; no number was seen.

## Outcome (2026-12-10, job 4596079, 20 min)
| bar | plain (2318) | joined (2322) | compatible | |
|---|---|---|---|---|
| 1 reach of the 7,852 `unknown` reads >= 0.40 | 0.406 | 0.407 | 2,755 = 0.351 | FAILS |
| 2a on neither haplotype <= 0.20, all groups | 0.102 | 0.104 | 103 of 863 = 0.119 | HOLDS |
| 2b the same, groups holding `unknown` reads | 0.143 | 0.145 | 45 of 241 = 0.187 | HOLDS |
| 3 count agreement share, HG002 >= 0.860 | 0.785 | 0.790 | 772 of 949 = 0.813 (over 139, under 38) | FAILS |
| 3 the same, gorilla >= 0.913 | 0.874 | 0.880 | 154 of 175 = 0.880 | FAILS |
| 5 cost <= 900 s | 91 s | 93 s | 29 s + 63 s = 92 s | HOLDS |

Rows: HG002 2,257 (822 from partial reads; joined had 1,114), gorilla 374, mouse 557 (67 of 279 groups with a
non-reference sequence, unchanged). Cells of partial reads alone on HG002: 300 of 400 agree, over 78 (was 107); one
real sequence each 500 of 581 = 0.861 (was 0.785).
**Verdict.** The rule does what it was built for (purer rows, fewer cells over) but pays with reach: bar 1 now fails
and bar 3 still fails. By the goal's stop rule a failure of bar 1 CLOSES "sequence test for the arrays". No design
meets reach and count agreement together: the two trade against each other.
Predictions: 3 right (0.813 v about 0.82; gorilla 0.880 v about 0.89); 1 fails as feared but lower than my 0.38-0.41;
2, 5 right.

# Pre-registration: a sequence test that reaches the array reads (row 2318)

## Current state
RUN 2026-12-10. Bars 1, 2a, 2b, 4 (validity), 5 HOLD; bar 3 FAILS on both samples; sequences without a substitution fail 0.20 pooled. `--partial-reads` is NOT a candidate for the count. See "Outcome".

User goal of 2026-12-10 ("sequence test that reaches the array reads (HG002 first)"). The bars are the goal's; the
user left them as I proposed them, so they are mine. No default is touched.

## Design, part 1: `recurrence_test.py --partial-reads` (opt-in; written before any run)
Today a read whose intron chain is a piece of several isoforms takes part in no test. With the switch, the reads
set aside are grouped by their intron chain. For each such chain: the span its reads cover at the locus is taken;
the reads of every isoform the chain fits are cut to that span and tested with them (the same `decide`, the same
editing fold). A sequence of the result is a row when it holds >= 2 of the PARTIAL reads; the row lists the partial
reads only (the isoforms' reads lend the test power, they already have their own rows). Rows carry isoform `P<n>`.
Reads without an intron fit every spliced isoform and form one such chain per locus.

## Design, part 2: lookup for any allele (`~/ws/r2318_partial_reads/lookup2.py`)
A read shows an allele on a haplotype hit when, around the allele's read position q: the three read bases q-1..q+1
are matches, and no insertion or deletion lies within W = 5 + (length of the genome's run of one base at the allele)
read bases either side, all inside the aligned part. Mismatches further than one base away are allowed (this is what
made the 21-base window of row 2313 too strict). Classes per sequence as in row 1931.

## Bars
1. **Reach:** of the 7,852 `unknown` reads of row 2305 (HG002), on a row of the new table >= 0.40 (today 862 = 0.110).
2. **Validity:** non-reference sequences (>= 3 reads, with a substitution) on neither haplotype <= 0.20 by the lookup
   of row 1931, on the new table: (a) all groups, (b) groups holding `unknown` reads (today 0.140, 0.264).
3. **No harm:** share of cells whose count equals the haplotypes' (`hap_score.py`) on the new table >= today's:
   HG002 472 of 549 = 0.860, gorilla 116 of 127 = 0.913. My reading of "not lower than today": the share, since the
   new table has more cells.
4. **Lookup:** on HG002's substitution sequences (today's table) the class by the new lookup equals the class by the
   site alone in >= 0.85. Only then: sequences without a substitution, HG002 and gorilla pooled, on neither
   haplotype <= 0.20.
5. **Cost:** the test from the read cache with the switch, plus the 63 s the collection took in row 2306, <= 20 % of
   the HG002 pipeline wall of row 2219 (assemble + families + o2 = 4,503 s, so 900 s).
Mouse testis once at the end (groups with a non-reference sequence, today 64 of 275), no bar.

## Predictions
1 FAILS (0.30-0.40: the ceiling is about 0.51, and a row needs two partial reads with one pattern). 2a holds, 2b
FAILS. 3 holds. 4 validity holds (about 0.90), sequences without a substitution fail 0.20. 5 holds.

## Stop rule
One design per part, as written above; no tuning after the numbers are seen. If 1 or 2 fails: recorded, "sequence
test for the arrays" closed, no second design. A pass = opt-in candidate for the user.

## Outcome (2026-12-10, job 4595565, 24 min)
| bar | result | |
|---|---|---|
| 1 reach of the 7,852 `unknown` reads >= 0.40 | 3,191 = 0.406 (was 862 = 0.110); 3,340 are near ties outside the test, 1,316 still on no row | HOLDS |
| 2a on neither haplotype <= 0.20, all groups | 107 of 1,046 = 0.102 | HOLDS |
| 2b the same, groups holding `unknown` reads | 44 of 308 = 0.143 | HOLDS |
| 3 count agreement share, HG002 >= 0.860 | 754 of 961 = 0.785 (over 173, under 34) | FAILS |
| 3 the same, gorilla >= 0.913 | 153 of 175 = 0.874 (over 22, under 0) | FAILS |
| 4 lookup validity >= 0.85 | 430 of 464 = 0.927 (gorilla 68 of 70) | HOLDS |
| 4 sequences without a substitution on neither haplotype <= 0.20 | HG002 8 of 41 = 0.195, gorilla 9 of 14 = 0.643; pooled 17 of 55 = 0.309 | FAILS |
| 5 cost <= 900 s | 28 s from the cache + 63 s collection = 91 s | HOLDS |

Tables: HG002 2,620 rows (1,185 from partial reads), gorilla 379 (109), mouse 557 (48). The rows from partial reads
alone on HG002: on neither haplotype 42 of 582 = 0.072; count agreement 282 of 412 = 0.684 (over 112); one real
sequence each 665 of 860 = 0.773 (the old rows: 625 of 684). Mouse, no bar: groups with a non-reference sequence 67
of 279 = 0.240 (was 64 of 275).

**Verdict.** The switch reaches the array reads and what it reports is in the DNA, but it over-counts: a cell of
partial reads shows more sequences than the haplotypes hold in 112 of 412 cells, and a quarter of its sequences mix
reads of two real sequences. Bar 3 fails on both samples, so `--partial-reads` is NOT an opt-in candidate for the
count. By the stop rule bars 1 and 2 hold, so "sequence test for the arrays" is not closed by this row; no second
design was tried. The new lookup is valid; sequences without a substitution are in the DNA on HG002 and mostly not
on the gorilla.
Predictions: 1 wrong (expected 0.30-0.40), 2a right, 2b wrong (expected to fail), 3 wrong (expected to hold), 4 right
on both halves, 5 right.
Not examined: why the partial cells over-count (reads cut to a span put sequences of several isoforms and copies in
one cell; not checked).

## After the outcome (2026-12-10, description, no bar, nothing changed)
- **The existing rows are untouched by the switch.** The rows that do not come from partial reads are identical to
  today's table (HG002 1,435 rows, gorilla 270; group, locus, isoform, alleles and reads all equal), and their count
  agreement is exactly today's: 472 of 549 and 116 of 127. So bar 3 has two readings: the goal's words ("not lower
  than today (472 of 549) ... (116 of 127)") hold for the cells that existed; the reading I registered before the
  run (share over ALL cells of the new table) fails, 0.785 and 0.874. I keep the registered reading as the verdict;
  which one counts is the user's call.
- **One cause of the over-count is visible:** in 33 of 419 cells of partial reads on HG002 (2 of 55 on the gorilla)
  two rows carry the same alleles (56 surplus rows; 4 on the gorilla). Reads cut to a span cover different sites, and
  the test keeps a pattern as its own sequence when no other pattern contains it. Joining such rows would be a
  second design; not done (stop rule).
- Sequences without a substitution: 0.195 on HG002 alone is under the bar; the pooled failure comes from the gorilla
  (9 of 14), whose substitution sequences fail the same bar at the two X loci.

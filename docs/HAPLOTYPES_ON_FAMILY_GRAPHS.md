# Haplotypes on the family variation graphs, and what they do for assignment and expression

## Current state (2026-12-10, register rows 2304, 2305, 2306, 2311, 2313, 2318, 2322, 2324)

- **Question (advisor, through the user):** the family graphs compare copies with each other, so their bubbles are
  differences between copies (PSVs). How can they also keep haplotypes and errors; are the graphs useful at all; and
  would IsoCon / Strainy-style clustering overcome what they cannot do.
- **A family variation graph carries haplotypes when they are put in as paths** (row 2304). With HG002's maternal and
  paternal loci beside the CHM13 loci, a bubble is a PSV, an allele or mixed from the path names alone; the
  heterozygous sites are the published ones and reads follow the haplotype paths. Errors are never in the graph: they
  stay in the read alignments.
- **It does not help read-to-copy assignment, and cannot** (rows 2304, 2305). Not reading allele sites in the per-copy
  test changes nothing. Of the reads tied on CHM13, 0-4 % are decidable only with haplotype bases; half sit where
  even the individual's own assembly cannot be matched to single reference copies. Haplotype-aware assignment is
  CLOSED (the user's stop rule); no method was designed.
- **IsoCon-style clustering gives a count of expressed sequences per group of copies, not an answer for the arrays**
  (rows 2306, 2311). The count is stable on three samples; what a non-reference sequence is, is not. The existing
  opt-in `RUSTLE_O2_SEQUENCES=1` stays opt-in.
- **No default changed. Nothing is wired.** New tools: `bench/pan_graph/hap_graph.py`, `bench/o2_families/expressed.py`.
- All thresholds in the four rows are mine: the user set the goals without numbers.

## What was built (row 2304)

1. Copies and places: the tables of row 2085 (`hchm / hmat / hpat.copies.tsv`, `hmat2chm / hpat2chm.cp.tsv`).
2. Every copy of a family is cut whole (introns included) from CHM13 and from HG002 maternal and paternal (hg002v1.1).
3. Path names `CHM13#0#PLACE`, `HG002#1#PLACE`, `HG002#2#PLACE`. A haplotype copy takes a place only when its row is
   RIGHT at copy level and no other copy of that haplotype claims the place. Every other haplotype copy stays in the
   graph under its own name and is listed; a place without a haplotype copy is listed as missing. Nothing is forced.
4. Graph: `psv_colors.build` unchanged (minimap2 asm20 all against all, best record per ordered pair, seqwish).
5. Bubble: substitution site of `psv_colors.site_colors` (ultrabubble of `vg snarls`, no folded repeat). Over the
   places: **PSV** = every place has one allele and two places differ; **allelic** = some place has two alleles and the
   one-allele places agree; **mixed** = some place has two alleles and the one-allele places differ.
6. Reads are not aligned to the graph: they are read at the reference path's coordinates from the CHM13 BAM (RNA reads
   are spliced, GraphAligner is not).

Families: 278 candidates outside the 32 of row 2102 (2-30 copies, no copy over 200 kb, a place with both haplotypes),
in hash order. Panel A = first 24; panel B = the 11 with >= 30 carrying reads; extension = the next 24; 24 of the 32
seen families pass the size rule and are reported without bars. 79 graphs in all.

## Evidence

### Row 2304: does the graph carry haplotypes (`docs/PREREG_hap_graph_2026-12-10.md`)

| criterion | panel | result | bar | |
|---|---|---|---|---|
| paths spell their input exactly | A | 206 of 206 | all | HOLDS |
| placed haplotype path nearest to its own copy | A | 104 of 105 = 0.990 | 0.90 | HOLDS |
| heterozygous sites v GIAB v4.2.1, precision | A | 527 of 528 = 0.998 | 0.90 | HOLDS |
| the same, recall | A | 527 of 589 = 0.895 | 0.80 | HOLDS |
| reads with >= 2 heterozygous sites follow one haplotype | A | 1,473 of 1,496 = 0.985 (shuffled 0.360) | 0.90, +0.25 | HOLDS |
| per-copy test, allele sites not read: right / wrong | B | 161 / 23 -> 162 / 22 (184 judged, bar 200) | -20 % wrong or +5 % right | NOT JUDGED |
| the same with the tie-resolved truth of row 2256 (amendment 1, post hoc) | B | 529 / 31 -> 529 / 30 | same | FAILS |

Panel A: 7,887 bubbles = 6,691 PSV, 1,129 allelic, 67 mixed; 110 haplotype copies placed, 26 listed, 30 places
missing a haplotype copy. Weaker where the reads are: on panel B precision 0.886, recall 0.658; on the seen families
the nearest-copy check is 171 of 193 = 0.886 and the per-copy test moves 2,017 / 196 -> 1,964 / 184.
GIAB v4.2.1 is the one truth here that does not come from the HG002 assembly.

### Row 2305: how much could haplotypes help (`docs/PREREG_hap_prize_2026-12-10.md`)

Class of every read the tie table lists at >= 2 loci, all of them places of one family graph:

| set | tied reads | reference bubble inside the read | only the haplotypes differ | undecidable | unknown |
|---|---|---|---|---|---|
| 55 unseen families (the bar) | 2,478 | 0.439 | 0.000 | 0.004 | 0.556 |
| 24 seen families | 13,598 | 0.474 | 0.040 | 0.010 | 0.476 |

- `unknown` = no bubble separates the reference copies inside the read AND a tied place has no haplotype copy placed
  at copy level (arrays: F260, F3, F66). This class was added in the pre-registration.
- Bar: the middle class >= 0.10. FAILS. Of the 538 middle-class reads only 73 carry a base that points to one place
  (9 of 13 judged right).
- Wrong against right carrying reads (204 v 2,505): best haplotype hit on a copy without a copy-level place 0.858 v
  0.544; crosses a mixed bubble 0.632 v 0.337; place nearer to another copy 0.015 v 0.043; none of the three 0.103 v
  0.365. Bar 0.30 at 2 x: NO CAUSE DOMINATES. The frequent causes mark the hard families, not the wrong reads.
- Rows 2044 and 2256 were checked first and do not hold this count (2044: 91 % of the reads undecidable on HG002's
  own haplotypes are identical in both copies over the read).

### Row 2306: sequences per group of copies (`docs/PREREG_expressed_sequences_2026-12-10.md`)

`expressed.py` on the table of the sequence test: copies C, sequences S (in the isoform that shows the most), and
`at_most_copies` (S <= C) / `alleles_suffice` (C < S <= 2 C) / `more_than_two_per_copy`. HG002, row 2219 run.

| bar | result | |
|---|---|---|
| non-reference sequences on neither haplotype <= 0.20 | 65 of 464 = 0.140 | HOLDS |
| count equal to the haplotypes' >= 0.80 | 472 of 549 = 0.860 | HOLDS |
| `unknown` reads of row 2305 on a kept sequence >= 0.60 | 862 of 7,852 = 0.110 | FAILS |
| groups holding them: on neither haplotype <= 0.20 | 33 of 125 = 0.264 | FAILS |
| groups holding them: count equal >= 0.80 | 129 of 143 = 0.902 | HOLDS |

226 groups: 216 / 7 / 3; 328 sequences on 1,565 copies. The statement that can be made is "at most S of the C copies'
sequences are expressed".

### Row 2311: is the sequence count fit to be a default (`docs/PREREG_sequences_default_2026-12-10.md`)

| bar | sample | result | |
|---|---|---|---|
| stage finishes, step <= 20 % of the wall | mouse testis (C57) | 7 s of 468 s; report column present | HOLDS |
| groups with a non-reference sequence <= 0.15 | mouse testis | 64 of 275 = 0.233 (in any cell of the group: 70 = 0.255) | FAILS |
| groups with more sequences than copies <= 0.05 | mouse testis | 4 of 275 = 0.015 | HOLDS |
| non-reference sequences on neither haplotype <= 0.20 | gorilla KB3781 | 31 of 70 = 0.443 | FAILS |
| count equal to the haplotypes' >= 0.80 | gorilla KB3781 | 116 of 127 = 0.913 | HOLDS |

Looked at after the outcome (no bar, post hoc):
- Gorilla: 28 of the 31 sequences on neither haplotype are at two loci of the X chromosome (NC_073247.2 at 11.9 Mb:
  20, plus 4 partly; at 62.2 Mb: 8). Everywhere else 3 of 38 = 0.079. `ADVISOR_QUESTIONS.md` N4 already recorded on
  2026-11-25 that the gorilla's 0.44 sat at two X loci (CD99 in the pseudoautosomal region, where the assemblies hold
  one sequence and the male has two alleles, and X:62.25 Mb). The 62.2 Mb locus matches; whether 11.9 Mb is the CD99
  locus was NOT re-checked here. So the failure is the same two loci as before, not a spread property of the sample.
- Mouse: not a Y-chromosome effect. 124 of the 275 groups are on chrY, 21 of them with a non-reference sequence;
  off chrY 43 of 151 = 0.285. 39 of the 64 groups keep no reference sequence in their largest cell. What they are:
  see "Open items, checked".

## What may be said, and what may not

- Say: a variation graph of a family holds copies, alleles and, through read alignments, errors; with the individual's
  haplotypes as paths its allele sites agree with published calls at 0.998 / 0.895 and reads follow the haplotype
  paths at 0.985.
- Say: this is the best case (the individual's own assembly); a panel without the individual knows less (rows 2033,
  2111).
- Say: for arrays the unit that can be reported is the set of tied copies; "at most S of the C copies' sequences are
  expressed" holds in 216 of 226 groups on HG002.
- Do not say: that the graph, haplotype paths or clustering improve read-to-copy assignment. Rows 2102, 2111, 2133,
  2304 and 2305 say they do not.
- Do not say: that a non-reference sequence of the sequence test is a variant of the individual. On an inbred mouse
  a quarter of the groups show one.
- Do not say: "0.44 of the gorilla's sequences are unexplained" without the two X loci (0.079 elsewhere, post hoc).

## How to run it again

Environment: `PATH=$E/default/bin:$E/graph/bin` with `E=~/.pixi/detached-envs/rustle-7434162673922408322/envs`.
- Row 2304: `~/ws/r2304_hap_graph/run.sbatch`, then `rerun.sbatch` (5 min each). `hap_graph.py panel | build | sites |
  truth | phase | mask | labels | carry`; SPEC = `SAMPLE#HAPLOTYPE=GENOME.fa,COPIES.tsv[,PLACES.cp.tsv]`.
- Row 2305: `~/ws/r2305_hap_prize/run.sbatch` (5 min). `hap_graph.py tied | hits | causes`.
- Row 2306: `~/ws/r2306_expressed_sequences/run.sbatch` (12 min). `expressed.py SEQUENCES.tsv OUT.tsv`.
- Row 2311: `~/ws/r2311_sequences_default/run.sbatch` (8 min).
- Both scripts have `--selftest`.

## Files

| what | where |
|---|---|
| graphs, paths, listing, site tables per family | `~/ws/r2304_hap_graph/g/FAMILY/{graph.gfa,loci.fa,paths.tsv,listing.tsv,sites.tsv,near.tsv}` |
| per-copy test with and without the mask | `~/ws/r2304_hap_graph/{base,mask.B,mask.seen}.*`, `amend1.txt` |
| class of every tied read | `~/ws/r2305_hap_prize/tied.{U,S}.tsv` |
| causes per carrying read, best haplotype hits | `~/ws/r2305_hap_prize/causes.*.tsv`, `hits.tsv` |
| sequences and per-group statement, HG002 | `~/ws/r2306_expressed_sequences/hg.sequences.tsv`, `hg.expressed.tsv` |
| mouse run with the opt-in, gorilla lookup | `~/ws/r2311_sequences_default/mm/x.*`, `kb/result.txt`, `kb/where.tsv` |
| GIAB HG002 v4.2.1 (GRCh38), chain hs1 -> hg38 | `~/ws/giab_hg002_v4.2.1/` |

## Faults and deviations, on the record

- Row 2304, first job: two faults of `hap_graph.py` voided criteria 2-4 (the heterozygous sites were not read from the
  site table; the masked run did not start). Fixed, no rule touched, steps re-run on the same graphs.
- Row 2304, criterion 4: not judged with the registered truth; amendment 1 chose a wider truth after seeing that.
- Row 2305 rewrote the site tables of row 2304 with one more column (`turned`) and `near.tsv`; bubble counts identical.
- Row 2311 was first registered as 2307; another session had taken 2307-2310 minutes earlier. The first job was
  cancelled before any result, the row renumbered.
- Row 2311: the registration said the failing samples would be named in the driver's header. The driver is a shared
  file and was not touched; the note is here and in the pre-registration.
- `expressed.py` counted an isoform across the loci the reads are read at (an isoform index belongs to one locus).
  Found while checking the open items, fixed (self-test extended), the three statement tables recomputed: no verdict
  changes. Before / after: HG002 215 / 8 / 3 and 463 sequences -> 216 / 7 / 3 and 328; mouse 66 of 275 -> 64 of 275;
  gorilla 114 sequences -> 109. The old figures stay in the pre-registrations under SUPERSEDED.
- I told the user on 2026-12-10 that the gorilla's 0.44 "was never resolved". That was wrong: N4 of
  `ADVISOR_QUESTIONS.md` records the two X loci. Corrected the same day.

## Limits

One individual with an assembly (HG002), one tissue each. Substitutions only: indels can separate copies too, so
"a reference bubble inside the read" is a lower bound. The assignment truth comes from the same two assemblies as the
haplotype paths. A third of the haplotype copies have no copy-level place and stay outside the labels. One record per
ordered pair in the graph build: a locus with a large rearrangement is aligned in part. GIAB v4.2.1 leaves out most
segmental duplications (0.88 of panel A is covered, less on the read-rich families).

## Open items, checked (2026-12-10, post hoc, no bar; `~/ws/r2311_sequences_default/posthoc.py`)

1. **The gorilla locus at X:11.9 Mb IS CD99.** RefSeq gene CD99 lies at NC_073247.2:11,949,041-11,999,977; the locus
   read at is `DN_NC_073247.2_11949031_10` (20 sequences on neither haplotype, 4 partly). The second locus is
   LOC101146541 at 62,249,484 (8). Both are the loci N4 named on 2026-11-25. Elsewhere 3 of 38 = 0.079.
2. **What the mouse's non-reference sequences are** (103 sequences in all cells; an inbred animal, so none is an allele):

   | kind | sequences | reads |
   |---|---|---|
   | two or more linked sites | 58 (0.56) | 682 |
   | one homopolymer insertion or deletion, nothing else | 18 (0.17) | 144 |
   | one substitution, not A>G | 16 (0.16) | 288 |
   | one substitution, A>G or T>C (editing-like; the fold needs two) | 6 (0.06) | 109 |
   | another insertion or deletion only | 5 (0.05) | 52 |

   More than half carry linked differences and sit in gene families whose other members are outside the tied group:
   histone H2ac23 (228 and 144 reads), ribosomal-protein and other processed pseudogenes (Gm12033, Rpl39-ps,
   Rpl7a-ps12), Enox1 / Gm10132. They are sequences of a copy that is not one of the group's places (another family
   member, or a copy GRCm39 lacks); without an assembly of the animal the two cannot be told apart. About a sixth
   are single homopolymer indels, the usual sequencing artefact. The haplotypes stage finds two haplotypes in 79 of
   4,403 genes on this animal, so it is inbred as assumed.
3. **Where the array reads are that the test does not reach** (HG002, the 7,852 `unknown` reads of row 2305):

   | where | reads |
   |---|---|
   | on a kept sequence | 862 (0.110) |
   | tied exactly, their loci in a tested group, on no kept sequence | 3,641 (0.464) |
   | tied within 10 but not exactly: outside the test, which reads exact ties | 3,340 (0.425) |
   | tied exactly, no kept sequence in the group | 9 (0.001) |

   So two things keep them out, about equally: the test's scope (exact ties only), and reads that enter a tested
   group but support no kept sequence (the test sets aside a read whose pattern fits several longer sequences, and
   sequences with one read). How the 0.464 splits between those two was not measured.
4. **A default that reports only the count.** Nothing has to be built: the report already takes one column from the
   test, `tied_sequences` (the count per copy and family); the alleles and read names stay in the side table
   `PREFIX.o2.sequences.tsv`. Without `--fasta` the stage says so and skips the step. Switching the opt-in on IS the
   count-only default. For it: the count agrees with the haplotypes' at 0.86 (HG002) and 0.91 (gorilla), almost no
   group exceeds its copies, 7 s on mouse and 63 s on HG002. Against it: the count includes sequences that are not
   in the animal at that place (mouse above), a sixth of them plain homopolymer indels; sequences without a
   substitution were never looked up on a haplotype (41 on HG002, 14 on the gorilla). The decision is the user's.

## Still open

Checked as row 2313 (`docs/PREREG_sequence_followups_2026-12-10.md`, `~/ws/r2313_sequence_followups/checks.py`):
- **A. How the 0.464 splits (row 2313):** intron chain fits several longer chains 3,175 of 3,641 (0.872); in a
  sequence with one read 439 (0.121); variant pattern fits several sequences 24 (0.007). The reads are set aside at
  the split by isoform, before any sequence is compared.
- **B. Folding run-length insertions / deletions (row 2313): NOT a candidate.** It removes 51 of 1,435 sequences on
  HG002 and raises the count agreement a little (472 -> 480 of 549; gorilla 116 -> 117 of 127), but the mouse stays
  at 53 of 275 = 0.193 (bar 0.15), and the premise (such sequences are not in the DNA) is not shown: by the window
  lookup 0.180 are on neither haplotype on HG002, 0.706 on the gorilla (not judged, see C).
- **C. Sequences without a substitution (row 2313): NOT JUDGED.** The window lookup failed its own validity bar
  (same class as the site lookup in 382 of 464 = 0.823, bar 0.85). Unjudged figures, upper bounds: on neither
  haplotype 10 of 41 on HG002, 10 of 14 on the gorilla.

### Row 2318: a sequence test that keeps partial reads (`docs/PREREG_partial_reads_2026-12-10.md`)

`recurrence_test.py --partial-reads` (opt-in): reads whose intron chain fits several isoforms are grouped by chain and
tested on the span they cover with the reads of those isoforms; rows with isoform `P<n>`.

| bar | result | |
|---|---|---|
| `unknown` reads on a row >= 0.40 | 3,191 of 7,852 = 0.406 (was 0.110) | HOLDS |
| on neither haplotype <= 0.20, all groups / array groups | 107 of 1,046 = 0.102 / 44 of 308 = 0.143 | HOLDS |
| count agreement share not lower | HG002 0.860 -> 0.785, gorilla 0.913 -> 0.874 | FAILS |
| new lookup valid >= 0.85 | 430 of 464 = 0.927 | HOLDS |
| sequences without a substitution on neither haplotype <= 0.20 | HG002 8 of 41, gorilla 9 of 14; pooled 0.309 | FAILS |
| cost <= 900 s | 91 s | HOLDS |

It reaches the array reads and its sequences are in the DNA (rows from partial reads: 0.072 on neither haplotype),
but the cells of partial reads over-count (112 of 412) and a quarter of their sequences mix two real ones. Not a
candidate for the count. The lookup for any allele (`~/ws/r2318_partial_reads/lookup2.py`) is valid.

Left open after that:
- The over-count of the cells of partial reads: the existing rows are untouched (their agreement stays 472 of 549
  and 116 of 127); one visible cause is rows with the same alleles in one cell (56 surplus rows in 33 of 419 cells on
  HG002). The user allowed that second design: row 2322 below.
- The gorilla's sequences without a substitution (9 of 14 on neither haplotype).

### Row 2322: second design, rows with the same alleles joined (`docs/PREREG_partial_joined_2026-12-10.md`)

The user lifted the stop rule of row 2318 once. `--partial-reads joined`; the design was chosen after row 2318's
numbers were seen. Reach 0.407, on neither haplotype 0.104 / 0.145, cost 93 s: hold. Count agreement HG002 761 of
963 = 0.790, gorilla 154 of 175 = 0.880: FAILS again (joining removes 71 of 2,620 rows). Last design.
**Closed as:** a sequence test on partial reads reaches 0.41 of the array reads and reports sequences that are in
the DNA (0.07 of its own rows on neither haplotype), but it cannot count them: its cells over-count in 107 of 414.
Usable to say WHICH sequences are expressed in an array, not HOW MANY.

### Row 2324: third design, compatible sequences joined (`docs/PREREG_partial_compatible_2026-12-10.md`)

Allowed by the user after row 2322; chosen after two outcomes and a look at the over-count (1,144 of 1,735 row pairs
in cells of partial reads were one copy and haplotype split in two). `--partial-reads compatible`: sequences that
agree at every site both cover become one row; one that fits several disagreeing ones is set aside.

| | plain (2318) | joined (2322) | compatible (2324) | bar |
|---|---|---|---|---|
| reach of the `unknown` reads | 0.406 | 0.407 | 0.351 | >= 0.40 |
| on neither haplotype, all / array groups | 0.102 / 0.143 | 0.104 / 0.145 | 0.119 / 0.187 | <= 0.20 |
| count agreement, HG002 | 0.785 | 0.790 | 0.813 | >= 0.860 |
| count agreement, gorilla | 0.874 | 0.880 | 0.880 | >= 0.913 |
| partial rows that are one real sequence | 0.773 | 0.785 | 0.861 | none |

**"Sequence test for the arrays" is CLOSED** (the goal's stop rule: reach failed). Reach and count agreement trade
against each other; no design meets both. The switch keeps its three modes in the tool, unwired.

# PREREG row 2305: where can haplotype information help assignment (HG002, the graphs of row 2304) (2026-12-10)

Registered before any class or cause was counted. Tool `bench/pan_graph/hap_graph.py` (`tied`, `hits`, `causes`; self-test
passes), workspace `~/ws/r2305_hap_prize`. User goal of 2026-12-10, follows row 2304.

## Current state
RUN 2026-12-10 (job 4595203, 290 s). Criterion 1 HOLDS, criterion 2 FAILS, criterion 3: no cause dominates. By the stop rule: "too few reads are decidable only with haplotypes"; haplotype-aware assignment is CLOSED, no method is designed; Part 2 stops. See "Outcome".

## Why
Row 2304: the graph with HG002's haplotypes as paths labels bubbles rightly, but leaving allele sites out of the
per-copy test changes nothing. Before any method is designed: how many tied reads could haplotype bases decide at all,
and what are the wrong carrying reads.

Checked first, as the goal asks. Row 2044 holds a neighbouring count, not this one: of 8,417 HG002 reads that are
undecidable on HG002's OWN haplotypes, 91 % have tied copies identical over the read (nothing can place them). Row
2256 resolved 9,255 of 27,291 tied origins of CARRYING reads (reads that already see a reference difference). Neither
counts, among the reads tied on CHM13, those that only haplotype bases could decide. Nothing is reused as a result.

Seen before registering: everything of row 2304 (bubble counts, 534 masked bases on panel B, carrying reads right /
wrong per set). Not seen: any class of a tied read, any haplotype hit of a carrying read, any cause count.

## Inputs (no new graph)
The 79 graphs of row 2304 (`r2304_hap_graph/g`); their site tables are written again with one more column (the
direction of the reference path, needed to compare alleles between two places) and `near.tsv` per family: same graphs,
same bubbles. Tie table, loci and BAM of the row 2219 run of HG002; origin truth: rows 2256, 2252, 1785 in that order
(the order of row 2304's amendment 1). Families: U = the 55 unseen (panels A, B and the extension of row 2304),
S = the 24 seen of row 2102.

## Part 1, fixed here
- Tied read = listed by the tie table at >= 2 loci within 10 ms. ON THE PANEL = every one of its loci overlaps exactly
  one reference copy of the graphs and all are places of one family.
- Per pair of its places and bubble the read's record covers at both places: the bubble separates the REFERENCE when
  the two reference alleles differ; it separates the HAPLOTYPES when they are equal and the allele sets of the two
  places' paths (CHM13, maternal, paternal) differ.
- Class: `today` (a bubble separates the reference), `haplotypes` (none does, one separates the haplotypes),
  `undecidable` (neither), `unknown` (neither, and a tied place has no placed haplotype).
- A `haplotypes` read POINTS to a place when, at its single-base haplotype bubbles, its base is on that place's paths
  at every bubble and off each other tied place's paths at some bubble.

## Part 2, fixed here
Judged baseline carrying reads (row 2304's `base.carry.tsv`) whose carried locus is a place of the graphs, wrong
against right. Three causes:
- **copy without a reference place**: the read's best hits on the two haplotype assemblies (`neutral_truth.hap_hits`;
  longest alignment within 10 %, then fewest differences, ties kept) include no placed copy and include a listed copy
  (ARRAY, UNDEFINED or a place claimed twice) of the built families;
- **crosses a mixed bubble**: its record at the carried locus covers a mixed bubble of that place;
- **place nearer to another copy**: a haplotype path of the carried place is not nearest to its own reference copy
  (criterion 1c of row 2304).

## Criteria and bars (thresholds mine)
1. Every tied read on the panel has exactly one class (the classes sum to the reads), and the unmasked per-copy test
   reproduces row 2219 (compared again from the files).
2. On U, pooled: `haplotypes` >= 0.10 of the tied reads on the panel, and of the pointing reads that the truth judges
   >= 0.80 point to the true place (judged with >= 50; under 50 the second half is NOT JUDGED and the share alone
   decides). Reported: S; per family; the share of tied reads that point at all.
3. On U + S pooled (>= 100 wrong reads or NOT JUDGED): a cause explains the wrong reads when it holds for >= 0.30 of
   them and at >= 2 x its rate among the right ones. Dominant = the largest such cause. Reported: U and S apart; wrong
   reads with none of the three; reads whose best hits are outside every family copy.

Stop rule (the user's): 2 fails = "too few reads are decidable only with haplotypes", haplotype-aware assignment
closed, no method. 2 holds = pre-register a panel-based design without the individual's assembly, nothing before it.
Dominant cause = copies the reference lacks: the wrong reads are an O3 problem. No cause dominates: say so, stop.

## Predictions (mine)
1 holds. 2 FAILS: `haplotypes` 0.02-0.06 of the tied reads (the mask of row 2304 was 534 bases against 3,335 PSV
bubbles on panel B), most tied reads `today`, `undecidable` 0.2-0.4; pointing reads too few to judge. 3: no cause
reaches 0.30; `place nearer to another copy` is the most enriched (about 0.2 of the wrong, 2-3 x the right), the copy
cause about 0.1.

## Limits
Substitution bubbles only (indels can separate copies too: `undecidable` is an upper bound, `today` a lower one). A
read's span is its record at each place, as the tie table gives it. The own assembly is the best case for the
`haplotypes` class; a panel would know less. The truth comes from the same assemblies. ARRAY copies have a reference
array, only no single copy: "no reference place" means no copy-level place. Reads tied across two families or with a
locus outside the graphs are counted, not classed.

## Outcome (2026-12-10)
Site tables written again with the same bubble counts as row 2304; the unmasked per-copy test reproduces row 2219
(56,021 carrying reads). Of 139,517 tied reads, 2,478 are on the 55 unseen families and 13,598 on the 24 seen ones
(1,417 / 1,514 have a locus outside the graphs; none spans two families).

**Part 1**

| set | tied reads | today | haplotypes | undecidable | unknown |
|---|---|---|---|---|---|
| U, 55 unseen (the bar) | 2,478 | 1,089 (0.439) | 0 (0.000) | 11 (0.004) | 1,378 (0.556) |
| S, 24 seen (reported) | 13,598 | 6,447 (0.474) | 538 (0.040) | 139 (0.010) | 6,474 (0.476) |

- Criterion 1 HOLDS: the classes sum to the reads on both sets.
- Criterion 2 FAILS: `haplotypes` is 0.000 of the tied reads on U (bar 0.10) and 0.040 on S. Leaving `unknown` out,
  0 of 1,100 on U and 538 of 7,124 = 0.076 on S: still under the bar. Of the 538 reads only 73 point to one place
  (0.005 of the tied reads); the truth judges 13 of them, 9 right (0.69; too few to judge).
- Per family: the class exists in five seen families only (F3 445, F6 44, F25 26, F286 13, F69 9, F39 1).
- `unknown` is half of the tied reads: no bubble separates the reference copies inside the read and a tied place has
  no haplotype copy placed at copy level (F260 1,306 of 1,376; F3 4,519; F66 1,346). There the individual's assembly
  has copies, but none can be tied to one reference copy, so haplotype bases cannot be attached to a place either.

**Part 2** (U + S pooled, the bar: 204 wrong, 2,505 right judged carrying reads)

| cause | wrong | right | >= 0.30 and >= 2 x |
|---|---|---|---|
| best haplotype hits on a copy without a copy-level reference place | 175 (0.858) | 1,362 (0.544) | no (1.6 x) |
| crosses a mixed bubble | 129 (0.632) | 844 (0.337) | no (1.9 x) |
| place nearer to another copy | 3 (0.015) | 108 (0.043) | no |
| none of the three | 21 (0.103) | 914 (0.365) | |
| best hits outside every family copy | 13 (0.064) | 313 (0.125) | |

Criterion 3: NO CAUSE DOMINATES. Two causes are common among the wrong reads but also among the right ones. On U
alone both pass (14 of 18 against 0.302; 11 of 18 against 0.060), on 18 wrong reads: not the registered set, reported.

Predictions: 1 held. 2 failed as predicted; the share on U (0.000) is below my 0.02-0.06 and `undecidable` is 0.004,
not 0.2-0.4 (I had not foreseen `unknown`). 3 no cause dominates, as predicted, but my guess of which is enriched was
wrong: `place nearer to another copy` is rarer among the wrong reads; the two others are the frequent ones.

## Reading
Reads tied on CHM13 fall into two halves: a reference difference lies inside the read (the per-copy test already reads
it), or the tied places are copies of an array where even the individual's own assembly cannot be matched copy by
copy. The band between them, reads that only haplotype bases could decide, is empty on unseen families and 4 % on seen
ones, and one read in seven of those carries a telling base. No assignment method can be built on that. The wrong
carrying reads sit mostly (0.86) where the read's best haplotype hit is a copy without a copy-level reference place,
but so do half of the right ones: it marks the hard families, not the wrong reads. Not examined: indels; why the two
frequent causes pass on the unseen families (18 wrong reads).

Living document for rows 2304, 2305, 2306, 2311: `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`.

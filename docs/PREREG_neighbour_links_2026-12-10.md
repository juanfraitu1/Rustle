# PREREG row 2292: genomic neighbourhood in place of alignment strength: a relaxed protein rule for loci that lie next to each other (2026-12-10)

## Current state
RUN 2026-12-10, CLOSED: N1 and N4 hold, N2 and N3 fail. Neighbours are linked 12-100 times as often as loci on
different chromosomes under the same rule, so position carries information; but the rule finds 7 of the 249 nearby
missed pairs at level A (1.5 % of the ceiling's gap) and adds up to 1.28 x unrelated pairs on real assemblies. No
default, switch or stage. See Outcome.

## SUPERSEDED current state (as registered)
Registered after the code and its self-test (`bench/pan_graph/neighbour_links.py --selftest`). Before this file the
script ran once on the chr22 plumbing folder of row 2284 (`r2284_ceiling_expression/smoke/A`; exit code and file sizes
read, no count, no score), and `dev` was run with the default's own hit list in both places to check the distance
counts below. No link count and no score exists for any sample or for level A. Nothing below "Outcome" is filled in.

## Seen before this goal (stated as the goal requires)
Of the 825 known pairs missed when every gene is expressed (row 2284, level A), 232 lie within 100 kb of each other
and 343 within 1 Mb; of the 377 missed for a short protein, 129 and 163. Nothing else was read: no alignment of any
of these pairs under a relaxed rule, no neighbour pair on any sample.
My own count, by the definition this row uses (gap between the two genes' spans in the scorer's annotation, the
closest pair of genes when a name occurs twice): 249 within 100 kb (136 short-protein), 349 within 1 Mb (170). The
difference of 17 / 6 pairs is a difference of definition (I do not have the other count's); development is reported
on my 249 and the stated 232 is quoted beside it.

## Why
Row 2284: with every gene expressed the gene-family table still misses 825 of 5,412 known pairs; 377 because a
protein is under 100 amino acids, 119 under the score floor, 53 under 50 % similar positions. Another session tests a
strict rule for short proteins (row 2291). User goal 2026-12-10: test the complement, whether lying next to each other
can stand in for alignment strength. A failed bar is reported as failed; no rule is changed after looking.
That position counts as evidence for a family is a NEW KIND OF RULE in this project: every family rule so far reads
sequence only. Whatever the outcome, the decision is the user's.

## The rule (fixed; `neighbour_links.py link`)
- Locus = the assembly's same-strand transcripts joined through overlapping exons. Its protein = the longest complete
  ATG-to-stop frame among its own transcripts (`transcript_proteins.open_orf`), 50 amino acids or more; a locus
  without one takes no part. Its family = the family of the row of the default gene-family table
  (`PREFIX.proteins.pf.union.copies.tsv`) that shares most exon bases with it on its strand; a locus on no row is a
  family of its own.
- Two loci on one chromosome, at most 100 kb apart (gap between their spans; either strand), not in one family, are
  LINKED when the exact Smith-Waterman alignment of their proteins (parasail, BLOSUM62, gap 11 / 1, as the default
  stage) has similar positions (substitution score above zero) >= 40 % of the alignment length, an alignment length
  >= 0.50 of the longer protein, and a score at or above the floor.
- Floor, set without truth, per sample: every pair of neighbouring loci (within 100 kb, in one family or not) is also
  aligned with the second protein REVERSED; the floor is the lowest score that at most 1 in 1,000 of those pairs
  reaches (`floor_of`).
- A link joins the two loci's families (single linkage; no clustering step). A linked locus that had no row gets one.
  Nothing is removed from the default table: the script only adds links.
The default it relaxes: one protein per unit of 100 amino acids or more, similar positions >= 50 %, cover >= 0.35,
score floor 80, MCL 2.0 (rows 2234-2240).

## Development (stated as such): level A of row 2284
`r2284_ceiling_expression/A` (every curated transcript as the assembly). Stated: how many of the missed pairs within
100 kb (my 249; the goal's 232) are found (`neighbour_links.py dev`, the scorer's hit lists), by cause of the miss;
pairs added; unrelated pairs added. No bar.

## Confirmation: the thirteen samples of row 2240
a1, hg, HSA, wtc1, wtc2, wtc3 (human), GGO, or, kb (gorilla), testis, adrenal, cortex, heart (mouse); default table =
`r2240_score_floor/SAMPLE.sim80.union.copies.tsv`; assembly, scorer flags and genome per sample as rows 2290 / 2291
(`r2291_short_proteins_strict/common.sh`, copied; scorer = that session's snapshot of `pairscore.py` and
`short_proteins.py row`, read-only). Bars, registered before any run:
- N1: pair recall (hit / truth pairs among expressed genes) is lower on no sample and higher by 0.010 or more on at
  least six.
- N2: unrelated false pairs (row 2290's recount: no Ensembl paralogy at any level and no shared HGNC group)
  <= 1.10 x the default's on every sample.
- N3: the largest family (rows of the table) <= 1.10 x the default's on every sample.
- N4: position does the work: the same rule and floor on as many pairs of loci from DIFFERENT chromosomes (not in one
  family, drawn with seed 2292) links at most one tenth as many pairs as the neighbour rule, on every sample (a
  sample with no neighbour link fails it).

## Description (no bar)
The same at 1 Mb (its own floor, scored the same way); level A's found pairs by cause of the miss (short protein,
score floor, similar positions, a neighbour's protein, ...); families gained by name
(`short_proteins.py families`, level A and A119b); links between loci on opposite strands; links with a protein
under 100 amino acids; loci with a protein that had no row; time per sample.

## Consequence (fixed now)
If N1-N4 hold: reported as a candidate for the user, kept as a bench script; no driver switch is added until the
other session's short-protein result (row 2291) is in, and the two are then compared on the same pairs (which pairs
each finds, which both find). If any fails: closed in the register. No default, driver switch or stage either way.

## Predictions (mine, to be checked)
- Level A: 60-110 of my 249 pairs are found (0.25-0.45), most of them short-protein pairs; few of the "neighbour's
  protein" pairs (the two genes are one locus by exon overlap and cannot be linked).
- N4 HOLDS: the control links under 0.03 of what the neighbour rule links (the floor and 40 % over half of the longer
  protein leave little to chance).
- N3 HOLDS on every sample (tandem neighbours of the largest family are already in it).
- N1: holds on the human and gorilla samples, +0.010 to +0.030; mouse smaller. Six or more: HOLDS, low confidence.
- N2 FAILS on at least one sample: single linkage joins whole families, so one wrong link to a large family adds
  hundreds of unrelated pairs at once. So the rule is closed as registered; whether a link without the family join
  would pass is not tested here.
- At 1 Mb: 1.3-2 x the links, a larger share of them unrelated.

## Not done by this row
No default, driver switch or stage. One new bench script; `protein_families.py`, `transcript_proteins.py`,
`silent_copies.py`, `graph_compare.py`, `ceiling.py` are not edited (the open-frame function is imported).

## Outcome
**Run 2026-12-10** (job 4593080, script as registered, commit 1c5e64d5; workspace `r2292_neighbour_links`: `table.tsv`,
`SAMPLE.near.txt`, `SAMPLE.mb.txt`, `dev.txt`, `families.*.txt`). No rule was changed after looking.

Bars on the thirteen samples (100 kb):
- **N1 HOLDS.** Recall is lower on no sample and higher by 0.010 or more on seven (hg +0.014, wtc1 +0.027, wtc2 +0.028,
  wtc3 +0.032, or +0.013, kb +0.021, adrenal +0.034); the other six gain 0.001 to 0.009.
- **N2 FAILS.** Unrelated false pairs exceed 1.10 x the default's on eight samples: a1 1.28, wtc1 1.27, HSA 1.24,
  hg 1.24, kb 1.22, wtc3 1.15, adrenal 1.12, cortex 1.11. Within the bar: wtc2 1.09, testis 1.09, GGO 1.06, heart 1.06,
  or 1.05.
- **N3 FAILS** on one sample: HSA's largest family grows 602 -> 676 rows (1.12 x). The other twelve stay at 1.00-1.09.
- **N4 HOLDS.** The same rule and floor on as many pairs from different chromosomes links 0.01 to 0.08 as many pairs
  as among neighbours on every sample (e.g. a1 31 v 441, HSA 26 v 522, kb 1 v 104).
Two bars fail: **closed** as registered. No driver switch, no default; the script stays as a bench script.

Development, level A (every gene expressed): 82 links; 7 of my 249 missed pairs within 100 kb are found (one of them
was already in the default's hit list), 13 of the 349 within 1 Mb. Hits 4,587 -> 4,599 of 5,412 (recall 0.848 ->
0.850): 12 of the 825 missed pairs, 1.5 % of the ceiling's gap. Pairs added 9,132; unrelated pairs added 1,421
(1.02 x). By cause of the miss (found / missed within 100 kb): short protein 1 / 136, neighbour's protein 0 / 61,
score floor 1 / 13, similar positions 1 / 12, cover 0 / 10, apart after clustering 1 / 10, repeats 3 / 6.

Why so few (seen after the run, not tested): the floor set from reversed neighbours came out at 119-242 on the
samples and 508 at level A, against the default's 80. Some reversed pairs of neighbours score very high (I did not
look at which; repeat-rich proteins are the likely source), so 1 in 1,000 puts the floor above what a pair of short
proteins can reach. On score the registered rule is stricter than the default, not relaxed; it relaxes only the
length (50), similar positions (40 %) and the need for a row.

Description: at 1 Mb (own floor, 87-222 on samples) links rise 2-4 x, the control links 0.04 to 0.22 as many (above
one tenth on a1, HSA, hg, adrenal, cortex, heart, wtc2), unrelated pairs reach 3.4 x (a1) and 4.0 x (HSA) and the
largest family 1.8-1.9 x there; level A at 1 Mb finds 41 of the 249 (32 of the 136 short-protein pairs) for
1.27 x unrelated pairs. Families by name: metallothioneins 0 -> 6 of 6 pairs on a1 at 100 kb, and 4 -> 22 of 45 at
level A only at 1 Mb; LCE, SPRR complete at 1 Mb at level A; DEFB, SPANXN, HMGN unchanged. Opposite strands: 0.19 to
0.37 of links at 100 kb. Links with a protein under 100 amino acids: 0.04 to 0.43. Time 22-86 s per sample at
100 kb, 28-189 s at 1 Mb.

Predictions: N1 holds (right), N2 fails (right), N4 holds (right, but the share is 0.01-0.08, not under 0.03),
N3 holds (wrong, HSA), level A 60-110 found (wrong, 7).

In plain words: yes, lying next to each other tells a weakly similar pair from chance: under the same rule
neighbours are linked 12 to 100 times as often as loci on different chromosomes. But as a family rule it does not
pay: with every gene expressed it closes 1.5 % of the ceiling's gap, and on real assemblies the family join brings up
to 1.28 x the unrelated pairs.

Recommendation: keep it closed. Position as evidence for a family is a new kind of rule and the decision is the
user's; this row gives no reason to take it. Two things were not tested and would be new rows, only if the user wants
them: a floor that is not driven by the highest reversed scores, and a link that does not join the two whole families.
The comparison with row 2291 on the same pairs is not made (this rule finds 1 of the 136 short-protein pairs).

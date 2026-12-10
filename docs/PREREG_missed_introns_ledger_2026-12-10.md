# PREREG rows 2288 / 2289: a ledger of every intron that carrying through the graph does not find, and one fix (carry from every near-identical expressed copy) (2026-12-10)

## Current state
RUN 2026-12-10 (job 4592938). A1 HOLDS on all four sets (no intron is left as "other"). Four in five missed introns
have nothing to carry: no other expressed copy of the family has an intron there (0.82 / 0.79 of the missed on
hidden-transcript copies, 0.84 / 0.88 on unexpressed ones). The fix FAILS F1 and F2: +0.029 / +0.028 recall at
-0.043 / -0.039 precision; nothing built, rule closed. Recommendation and three sentences for the advisor page at
the end. Text below "Outcome" was written after the run; the rest is as registered (the original "Current state" is
kept under SUPERSEDED at the end).

## Why
Rows 2277-2287 measured what carrying through the family graph finds and how far it can be trusted. None says where
the other four in ten (hidden transcripts) to seven in ten (unexpressed copies) introns go. User goal 2026-12-10:
account for every missed intron, and test the one fix the account points at. A failed bar is reported as failed; no
rule is changed after looking.

## Targets and truths (fixed; built folders of rows 2277 / 2282, read-only)
- (a) hidden: HG002's 342 hidden-transcript copies (`r2277_protein_resplice/hg`; a copy with a curated truth, its
  own transcripts and another spliced copy, as rows 2277 / 2283); truth = the introns of its own assembled
  transcripts (3,574). WTC11: the 202 copies of `r2277_protein_resplice/wtc1` (1,731 introns).
- (b) silent: HG002's 83 unexpressed copies (`r2282_testis_truth/hg`), truth = testis A119b's introns (297).
  WTC11: the 93 of `r2282_testis_truth/wtc1` (378).
The script must reproduce the graph's counts on all four (2,045 of 2,794; 1,146 of 1,449; 80 of 232; 116 of 345).

## Row 2288: the ledger (`missed_introns.py target`)
Source = the graph's nearest spliced copy; carried = `Graph.carry_all` of its junctions (row 2277). Every truth
intron that is not carried gets ONE cause, the first that applies, in this order:
1. the target shares no graph base with any other spliced copy (no source copy in its graph);
2. no other spliced copy of the family has an intron that the locus-to-locus alignment maps onto it (nothing to
   carry in this sample);
3. another spliced copy has one, the nearest has none;
4. the nearest has one, and for each such intron an end has no identical base on the target in the graph
   (`Graph.where` of the junction's end is empty);
5. both ends of one are in the graph and the carry rule returns nothing for every such intron;
6. a junction carried from the nearest lies within 10 bases of it at both ends;
7. other.
"Maps onto", fixed: an intron (x, y) of a copy is mapped through one plus-strand record of the family's own
locus-to-locus alignment (`loci.paf`, `minimap2 -c -x asm20`, either direction of the pair): the last exon base and
the first exon base after the intron must lie in aligned columns of the same record; it maps onto a truth intron
when both mapped ends are within 10 bases of it (the tolerance cause 6 names). The alignment is the graph's own
input, so "nothing to carry" means: nothing by the alignment the graph was built from.
- Bar A1: causes 1-6 cover >= 0.95 of the missed introns on each of the four sets.
Stated: the share of each cause per set and sample; the recall no rule could pass from the sample's own expressed
copies = 1 - (causes 1 and 2) / truth introns; per cause, how many the fix finds.

## Row 2289: the fix (registered before the ledger is read)
`fix` = junctions carried from the nearest copy AND from every other spliced copy whose DNA identity to the target
is >= 0.95 (`silent_copies.identities`, as rows 2277 / 2286: per pair the plus-strand record with most matching
bases, matching bases / alignment length). My reading of "from every expressed copy at >= 0.95, not from the
nearest alone": the nearest stays a source whatever its identity. Stated beside, no bar: `only >= 0.95` (the
nearest too must pass the cut) and `every copy` (no cut).
Bars, hidden-transcript copies, assembled truth, against the nearest-copy graph on the same targets:
- F1, HG002: recall >= the graph's + 0.05 at precision >= the graph's - 0.02.
- F2, WTC11: the same.
Stated beside: the unexpressed copies against the testis truth; the fix by number of contributing copies (0, 1, 2,
3 or more copies >= 0.95 beside the nearest); which causes it removes.
Consequence, fixed now: only if F1 and F2 both hold, `graph_compare.py g2s` gets the rule as an opt-in option
(unset byte-identical, self-test). Otherwise nothing is built and the rule is closed in the register.

## Predictions (mine, to be checked)
- A1 HOLDS on the two hidden sets (cause 7 under 0.05) and on the two silent sets.
- Hidden, HG002 (1,529 missed): cause 2 is the largest, 0.45-0.60 of the missed (the target's own isoforms use
  introns no other copy uses in this sample); cause 3 0.10-0.20; cause 4 0.10-0.20; cause 1 under 0.03; causes 5
  and 6 under 0.05 each. Recall no rule could pass: 0.72-0.82.
- Silent, HG002 (217 missed): causes 1 and 2 together 0.65-0.85 of the missed; recall no rule could pass 0.40-0.55.
- F1 FAILS on recall: the fix adds +0.01 to +0.03 recall (cause 3 is small and many of its copies are under 0.95)
  and costs 0.01-0.04 precision (more copies bring more of their own alternative splicing). F2 the same.
  `every copy` adds more recall (+0.03 to +0.06) at a larger cost (-0.05 to -0.10 precision).
- The gain sits in targets with 2 or more copies >= 0.95 beside the nearest.

## Not done by these rows
No default, driver switch or stage. One new bench script; every other script is imported unchanged.

## Outcome
Run 2026-12-10 (job 4592938, 13 s on one node; workspace `r2288_missed_ledger`: `ledger.{hidden,silent}.{hg,wtc1}.txt`,
`missed.*.tsv` (one line per missed intron), `posthoc.cause2.txt`; script snapshot at commit 941e3add). The script
reproduces the graph's counts on all four sets (2,045 of 2,794; 1,146 of 1,449; 80 of 232; 116 of 345).

### Row 2288: the ledger (missed introns; share of the missed)
| cause | HG002 hidden (342 copies) | WTC11 hidden (202) | HG002 unexpressed (83) | WTC11 unexpressed (93) |
|---|---|---|---|---|
| truth introns / carried / missed | 3,574 / 2,045 / 1,529 | 1,731 / 1,146 / 585 | 297 / 80 / 217 | 378 / 116 / 262 |
| 1 no source copy in the graph | 0 | 0 | 0 | 0 |
| 2 no expressed copy has it (nothing to carry) | 1,257 (0.822) | 459 (0.785) | 183 (0.843) | 231 (0.882) |
| 3 another copy has it, the nearest does not | 201 (0.131) | 82 (0.140) | 25 (0.115) | 22 (0.084) |
| 4 an end has no identical base in the graph | 37 (0.024) | 27 (0.046) | 4 (0.018) | 3 (0.011) |
| 5 both ends in the graph, the carry rule rejects it | 0 | 0 | 4 (0.018) | 4 (0.015) |
| 6 carried within 10 bases | 34 (0.022) | 17 (0.029) | 1 | 2 |
| 7 other | 0 | 0 | 0 | 0 |
| causes 1-6 / missed (A1) | 1.000 | 1.000 | 1.000 | 1.000 |
| recall no rule could pass (1 - causes 1, 2) | 0.648 | 0.735 | 0.384 | 0.389 |
| recall of the nearest-copy graph | 0.572 | 0.662 | 0.269 | 0.307 |

- A1 HOLDS on each set (1.000). Stated plainly: with this order, "other" can only hold an intron that the nearest
  copy has, with both ends in the graph, carried more than 10 bases away; there is none. The bar says the ledger is
  complete, not that the causes are deep.
- Cause 2 is the ledger: 0.79-0.88 of the missed introns are introns that no other expressed copy of the family has
  at that place, by the alignment the graph is built from. The graph itself loses little: causes 4-6 (an end not
  identical, the carry rule, a shifted site) are 0.03-0.08 of the missed, 71 + 44 + 9 + 9 introns in all.
- Cause 3 (the choice of ONE nearest copy) is 0.08-0.14 of the missed: 0.056 / 0.047 of the truth on hidden copies.
- Cause 1 is empty by my registered definition (every target shares graph bases with a spliced copy). Checked after
  the run (`posthoc.cause2.txt`): 39 of 78 unexpressed HG002 targets (37 of 88 on WTC11) have no direct alignment
  record to any expressed copy and are joined to the graph through other loci; their introns sit in cause 2 as
  "neither end aligned". Causes 1 and 2 are always read together, so no stated number depends on this.
- What is inside cause 2 (post hoc, description): on HG002's hidden copies, of 1,257 introns, both ends are
  aligned to an expressed copy that has no intron there for 591 (the sequence is there, no other copy is seen to
  splice it), one end for 323, neither end for 343 (no expressed copy has that sequence). WTC11 237 / 99 / 123.
  Unexpressed copies: HG002 77 / 12 / 94, WTC11 122 / 18 / 91, i.e. half are in sequence no expressed copy has.
- The graph against what could be found: it carries 0.572 of 0.648 (0.88) and 0.662 of 0.735 (0.90) on hidden
  copies, 0.269 of 0.384 (0.70) and 0.307 of 0.389 (0.79) on unexpressed copies.

### Row 2289: carrying from every near-identical copy (precision / recall)
| arm | HG002 hidden | WTC11 hidden | HG002 unexpressed (testis) | WTC11 unexpressed (testis) |
|---|---|---|---|---|
| nearest copy (the graph) | 0.732 / 0.572 | 0.791 / 0.662 | 0.345 / 0.269 | 0.336 / 0.307 |
| fix: nearest + every copy >= 0.95 | 0.689 / 0.601 | 0.752 / 0.690 | 0.359 / 0.300 | 0.322 / 0.336 |
| only >= 0.95 (the nearest must pass too) | 0.725 / 0.442 | 0.787 / 0.463 | 0.588 / 0.202 | 0.411 / 0.196 |
| every copy, no cut | 0.610 / 0.632 | 0.705 / 0.711 | 0.243 / 0.347 | 0.277 / 0.365 |

- F1 FAILS: recall +0.029 (bar +0.05), precision -0.043 (bar -0.02). F2 FAILS: +0.028 / -0.039. Unexpressed copies
  beside: +0.030 / +0.014 (HG002), +0.029 / -0.015 (WTC11): the same three points of recall.
- Which causes it removes: half of cause 3 (99 of 201 on HG002, 47 of 82 on WTC11; 8 of 25 and 11 of 22 on
  unexpressed copies) and nothing else (1 + 1 + 3 of causes 2, 4, 6 on HG002). The other half of cause 3 sits on
  copies under 0.95; `every copy` reaches it (recall 0.632 / 0.711) at -0.122 / -0.086 precision.
- By number of copies >= 0.95 beside the nearest (HG002 hidden; graph against fix): none, 249 targets, unchanged;
  one, 35 targets, 0.792 / 0.635 against 0.743 / 0.686; two, 27 targets, 0.817 / 0.764 against 0.717 / 0.821;
  three or more, 31 targets, 0.654 / 0.601 against 0.495 / 0.843. The gain grows with the number of copies and the
  precision falls faster: every added copy brings its own alternative splicing. 249 of 342 targets (152 of 202 on
  WTC11) have no second copy at 0.95, so the fix cannot move them.
- Consequence (criterion 7): F1 and F2 fail. `graph_compare.py g2s` gets NO option; the rule is closed.

### Predictions against the outcome
- A1 holds on all four sets: right. Cause 2 "0.45-0.60 of the missed": WRONG, 0.82. Cause 3 0.10-0.20: right
  (0.131). Cause 4 "0.10-0.20": WRONG, 0.024. Causes 1, 5, 6 small: right.
- "Recall no rule could pass 0.72-0.82 on hidden HG002": WRONG, 0.648 (WTC11 0.735). Unexpressed 0.40-0.55: 0.384,
  just under. Causes 1 and 2 on unexpressed 0.65-0.85: right (0.843).
- F1 and F2 fail on recall, +0.01 to +0.03: right (+0.029, +0.028); precision cost 0.01-0.04: 0.043 and 0.039.
  `every copy` +0.03 to +0.06 recall: +0.060 / +0.049; its precision cost was predicted 0.05-0.10 and is 0.122 on
  HG002. The gain sits in targets with two or more further copies: right in size per target, and one copy helps too.

### In plain words (criterion 8)
- Why are a copy's introns missed? Not because the graph loses them. Of the introns carrying does not find, four in
  five are introns that no other expressed copy of the family is seen to use at that place: about half of those lie
  in sequence the other copies have but do not splice there, the rest in sequence no expressed copy has (or only
  one end of it). About one in eight is used by another expressed copy that is not the nearest. Only 0.03 to 0.08
  (one in thirty to one in thirteen) is lost in the graph itself (an end that is not identical, or a site shifted by a few bases).
- How many could any rule find from the sample's own expressed copies? At most 0.65 (HG002) to 0.74 (WTC11) of the
  introns of an expressed copy with hidden transcripts, and 0.38-0.39 of the introns testis shows on a copy the cell
  line does not express. Carrying from the nearest copy already finds 0.57 / 0.66 and 0.27 / 0.31, that is nine in
  ten and seven to eight in ten of what is there to find. The room left is 0.08 of the truth on hidden copies and
  0.08-0.12 on unexpressed ones, and reaching it costs precision.

### Three sentences for the advisor page (not put there; the page is another session's)
1. Of the introns of a copy that the family graph does not carry over, four in five are introns no other expressed
   copy of the family uses in that sample, so there is nothing to carry; the graph itself loses about one in fifteen.
2. From a sample's own expressed copies no rule can find more than about two thirds of the introns of an expressed
   copy (0.65 and 0.74 on two cell lines) and under four in ten of the introns a silent copy shows in testis; the
   graph finds 0.57 / 0.66 and 0.27 / 0.31 of them.
3. Carrying from every near-identical copy instead of the nearest one adds three points of recall and costs four of
   precision, so the single nearest copy stays the rule.

### Recommendation (for the user to decide)
- Keep carrying from the nearest copy; no option is added. The every-copy fix is closed (rows 2288 / 2289).
- Report carried recall beside its ceiling in the same sample (0.57 of 0.65; 0.27 of 0.38), not against 1: the
  missing part is biology of the sample (introns only this copy uses), not a defect of the graph.
- More introns for a silent copy can only come from outside the sample's expressed copies: another tissue or
  individual that expresses the copy (rows 2282, 2287) or an annotation (row 2279: Liftoff from a paralog). That is
  a choice of input, not of rule.
- Open, small: causes 4-6 are 133 introns over the four sets; `--near-ends` (opt-in since row 2269) addresses
  cause 6 and was not re-tested here.

### SUPERSEDED "Current state" (as registered, kept)
Registered after the code and its self-test (`bench/pan_graph/missed_introns.py --selftest`, synthetic family).
The script has been run on no real family: no ledger count and no number of the fix exists. Nothing below "Outcome"
is filled in yet.
What I had seen: rows 2277-2279, 2282, 2283, 2286, 2287 with all their tables (graph from the nearest copy:
0.732 / 0.572 on HG002's 342 hidden-transcript copies, 0.791 / 0.662 on WTC11's 202, 0.345 / 0.269 and 0.336 / 0.307
on the 83 / 93 unexpressed copies; identity >= 0.95 separates right from wrong carried junctions; row 2278: 49 of
124 unexpressed targets have no nearest copy). Not seen: why any single intron is missed; any junction carried from
a copy other than the nearest, except the count "two copies carry it" of row 2286 on the 83 / 93 targets.


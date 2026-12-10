# PREREG rows 2288 / 2289: a ledger of every intron that carrying through the graph does not find, and one fix (carry from every near-identical expressed copy) (2026-12-10)

## Current state
Registered after the code and its self-test (`bench/pan_graph/missed_introns.py --selftest`, synthetic family).
The script has been run on no real family: no ledger count and no number of the fix exists. Nothing below "Outcome"
is filled in yet.
What I had seen: rows 2277-2279, 2282, 2283, 2286, 2287 with all their tables (graph from the nearest copy:
0.732 / 0.572 on HG002's 342 hidden-transcript copies, 0.791 / 0.662 on WTC11's 202, 0.345 / 0.269 and 0.336 / 0.307
on the 83 / 93 unexpressed copies; identity >= 0.95 separates right from wrong carried junctions; row 2278: 49 of
124 unexpressed targets have no nearest copy). Not seen: why any single intron is missed; any junction carried from
a copy other than the nearest, except the count "two copies carry it" of row 2286 on the 83 / 93 targets.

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

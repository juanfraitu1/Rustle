# PREREG rows 2286 / 2287: when can a junction carried to an unexpressed copy be trusted? One rule from features that need no truth, developed on human, checked on mouse tissues (2026-12-10)

## Current state
Registered after the code and its self-test (`bench/pan_graph/trusted.py --selftest`) and after the mouse target
selection and ceilings (assemblies and genome only). No mouse graph is built and the rule has been computed on no
real family, human or mouse. Nothing below "Outcome" is filled in yet.
What I had seen: rows 2277-2279, 2282, 2283 with all their tables, among them row 2278's identity table on HG002's
genome copies (graph precision 0.611 / 0.563 at identity 0.98+ / 0.95-0.98, 0.306 / 0.209 below) and the canonical
share of carried junctions (0.92). Not seen: the rule, or any of its three conditions, on row 2282's targets.

## Why
Row 2282: a junction carried through the family graph to a copy the sample does not express is right one time in
three; row 2283: agreement with a second route of the same source does not sort them. User goal 2026-12-10: find
out when such a junction can be trusted, with a rule fixed from features that need no truth, and confirm it on
mouse tissues of one strain. A failed bar is reported as failed; no rule is changed after looking.

## The rule (fixed, no fitting; `trusted.py rule / features`)
A junction carried from the source (the graph's nearest spliced copy, as row 2277) to a target is `trusted` when
- (i) the best DNA alignment of source and target has identity >= 0.95 (`silent_copies.identities`: per pair the
  plus-strand minimap2 record with most matching bases; matching bases / alignment length; no alignment = fails);
- (ii) both splice sites on the target are canonical (GT or GC ... AG, `Graph.canonical`);
- (iii) at least two expressed (spliced) copies of the family have a junction that the graph carries to this same
  intron on the target (the source counts as one), OR it is carried from the source's most expressed isoform (the
  source's spliced isoform with the highest `cov` in the sample's final GTF, ties by name).
Every other carried junction is `untrusted`. No truth, annotation or second sample enters the label.
Stated as the goal requires: the cut of (i) was read off row 2278's identity table on human (HG002), so (i) is not
blind on human; (ii) and (iii) were chosen without a table.

## Row 2286: human, DEVELOPMENT (stated as such)
HG002's 83 unexpressed copies of row 2282 (`r2282_testis_truth/hg`, built folders, read-only). Truth = testis A119b's
introns or the curated introns there (a target without a curated model has its testis introns).
- R1: `trusted` precision >= 0.60 while holding >= 0.50 of the graph's correct junctions.
WTC11's 93 targets (`r2282_testis_truth/wtc1`) beside it. Stated: testis truth and curated truth alone.

## Row 2287: mouse, confirmation, blind
Samples: heart, cortex, adrenal (`r2174_strict_mouse/{heart,cortex,adrenal}`), truth sample testis
(`r2176_strict_mouse_testis/testis`), one genome (`genomes/MMU/MMU.fa`). No mouse family has been put in a graph
(no mouse folder among the pan-graph workspaces). Selection as rows 2278 / 2282, without an annotation
(`trusted.py mouse`): families of 2-40 loci on a strand, no locus over 100 kb, one spliced locus or more; every
locus window aligned to the genome (`minimap2 -x asm20 -N 100 -p 0.3`); a place is a target when one alignment
covers half of the locus aligned, it overlaps no locus of the tissue's whole table on its strand, it is at most
100 kb, the tissue has no spliced transcript in its window and testis has one inside it. Truth = the testis introns.
Sources = the tissue's expressed copies; graphs by `silent_copies.py build`, unchanged.

Two family tables, both selected before any graph (jobs 4592881, 4592887):
- Gene families = the two-tier table `x.proteins.pf.union.copies.tsv` (the goal says "gene families"; locus = the
  span of a unit's exons). PRIMARY.
- Multi-copy families = `x.fam.copies.tsv`, the table rows 2277 / 2282 used on human. Stated beside.
Order of events, disclosed: I selected on the multi-copy table first, saw 7 / 8 / 4 targets, then read the goal's
"gene families" as the protein-tier table and selected there. Only counts and ceilings were seen; no graph existed.

| tissue | table | families taken | targets | families with a target | testis introns | ceiling (precision) | ceiling (recall) |
|---|---|---|---|---|---|---|---|
| heart | gene families | 363 | 25 | 24 | 75 | 0.729 | 0.867 |
| cortex | gene families | 491 | 43 | 42 | 134 | 0.686 | 0.858 |
| adrenal | gene families | 425 | 23 | 23 | 56 | 0.757 | 0.883 |
| heart | multi-copy | 80 | 7 | 7 | 39 | 0.851 | 0.849 |
| cortex | multi-copy | 80 | 8 | 6 | 23 | 0.789 | 0.805 |
| adrenal | multi-copy | 115 | 4 | 4 | 7 | 0.884 | 0.879 |

Ceiling (stated first, `testis_truth.ceiling`) = of the tissue's own introns in expressed loci of the taken
families where testis has a spliced transcript, the share testis also has; over all expressed loci it is 0.355 /
0.329 / 0.357 (gene families), because half of these loci are not spliced in testis at all.

Consequence of the counts, fixed now: EVERY tissue has under 50 targets on either table, so by the goal's own rule
the mouse part is DESCRIPTION in all three tissues and cannot confirm anything. The bars are still registered and
their lines printed per tissue, marked as description:
- R2: `trusted` precision >= the tissue's ceiling - 0.15 (gene families: 0.579 / 0.536 / 0.607) while holding
  >= 0.50 of the graph's correct junctions.
- R3: the `untrusted` junctions have precision <= the graph's - 0.10 (fails when there is none).
Also stated: the plain graph against the testis truth per tissue (does row 2282's 0.345 repeat with one genome);
the three tissues added up (91 targets on gene families; the tissues share genes, so this is a description too).
Criterion 7 needs R2 and R3 to HOLD AS TESTS on two of three tissues. That cannot happen with these counts:
`graph_compare.py g2s --trusted` is NOT built whatever the numbers are, and the rule is closed in the register as
"not confirmed" (if R1 fails, as "failed in development"). No further sample is added after looking.

## Description (no bar; human and mouse)
Each condition alone, (iii) split into its two halves, (i) and (iii) without (ii). Of the wrong carried junctions,
those whose two sites are canonical on the target (possible, not used) against a site broken; the same for the wrong
`trusted` ones (all intact by condition (ii), stated as such) and for those passing (i) and (iii).

## Cost
Mouse graphs: 89 gene-family folders (315 loci) + 17 multi-copy folders. Row 2282 built 71 human families in 40 s
on one node. Estimate: under 0.1 node-hour for the mouse graphs, under 0.2 node-hour for the whole job (limit set
to 1 h); the two selection jobs used 0.07 node-hour.

## Predictions (mine, to be checked)
- R1 FAILS: `trusted` precision 0.50-0.62 against testis or curated, holding 0.45-0.65 of the correct junctions;
  the graph on the same truth 0.38-0.44. Condition (i) does most of the work; (ii) removes under 0.10 of the
  junctions; (iii) removes few (most carried junctions are in the top isoform or shared).
- `untrusted` precision on human 0.15-0.30.
- Mouse gene families: few junctions are carried at all (the DNA graph reaches recent copies only, row 2270):
  under 80 over the three tissues together; the plain graph 0.25-0.45 against testis; `trusted` under 30 junctions.
- Wrong carried junctions: over 0.85 have both sites intact on the target (possible, not used).

## Not done by these rows
No default, driver switch or stage. One new bench script; every other script is imported unchanged.

## Outcome

# PREREG rows 2286 / 2287: when can a junction carried to an unexpressed copy be trusted? One rule from features that need no truth, developed on human, checked on mouse tissues (2026-12-10)

## Current state
RUN 2026-12-10 (job 4592899). R1 HOLDS on HG002 (development; `trusted` 0.848 against 0.392 for all carried
junctions, holding 0.615 of the correct ones); on WTC11 beside it the same bar would FAIL (0.647, holding 0.482).
Mouse is description as registered (under 50 targets in every tissue) and nearly empty: 25 carried junctions over
three tissues on the gene-family tables, 23 of them `trusted`, 2 `untrusted`. The rule is NOT confirmed;
`g2s --trusted` is not built; the rule is closed in the register as "holds in development, not confirmed".
Recommendation and three sentences for the advisor page at the end. Text below "Outcome" was written after the run;
the rest is as registered (the original "Current state" is kept under SUPERSEDED at the end).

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
Run 2026-12-10 (job 4592899, 45 s on one node, 0.013 node-hour; estimate was under 0.2). Workspaces
`r2286_trusted_rule` (`score.hg.txt`, `score.wtc1.txt`) and `r2287_trusted_mouse` (`select*.txt`, `score.*.txt`,
family folders); script snapshot at commit 3972c26b. No build failed (106 mouse family folders).

### Row 2286: human, development (precision; share of the graph's correct junctions)
| HG002, 83 targets | testis or curated (R1) | testis | curated (36 targets) |
|---|---|---|---|
| all carried junctions | 0.392 (91 of 232) | 0.345 | 0.396 |
| `trusted` | 0.848 (56 of 66), holds 0.615 | 0.697, holds 0.575 | 0.733, holds 0.698 |
| `untrusted` | 0.211 (35 of 166) | 0.205 | 0.192 |
| (i) identity >= 0.95 alone | 0.728 (59 of 81), holds 0.648 | 0.605 | 0.603 |
| (ii) canonical sites alone | 0.435 (90 of 207), holds 0.989 | 0.386 | 0.437 |
| (iii) two copies or top isoform alone | 0.534 (86 of 161), holds 0.945 | 0.466 | 0.529 |
| ... two copies | 0.507 (74 of 146) | 0.479 | 0.500 |
| ... top isoform | 0.619 (70 of 113) | 0.531 | 0.586 |

| WTC11, 93 targets (beside) | testis or curated | testis | curated (37 targets) |
|---|---|---|---|
| all carried junctions | 0.397 (137 of 345) | 0.336 | 0.417 |
| `trusted` | 0.647 (66 of 102), holds 0.482 | 0.510, holds 0.448 | 0.662, holds 0.570 |
| `untrusted` | 0.292 (71 of 243) | 0.263 | 0.280 |
| (i) alone | 0.607 (68 of 112), holds 0.496 | 0.482 | 0.632 |
| (ii) alone | 0.430, holds 0.993 | 0.367 | 0.455 |
| (iii) alone | 0.453, holds 0.985 | 0.383 | 0.472 |

- R1 HOLDS on HG002: 0.848 (bar 0.60), holding 0.615 (bar 0.50). This is development: cut (i) was read off a table
  of the same individual and largely the same families (row 2278).
- On WTC11, where nothing was read off, the same bar would FAIL: precision 0.647 passes, but `trusted` holds 0.482
  of the correct junctions (bar 0.50). The direction is the same (0.647 against 0.292 untrusted), the size is not.
- What does the work: identity. (i) alone gives 0.728 / 0.607; adding (iii) to it lifts HG002 to 0.848 (15 junctions
  removed, 3 of them right) and WTC11 to 0.647. (ii) removes 25 junctions on HG002, 1 of them right, and nothing
  that (i) and (iii) had kept (`(i) and (iii)` = `trusted` on both samples). The cost of (i) is recall: four in ten
  (HG002) to half (WTC11) of the correct carried junctions sit on copies under 0.95 identity to their source.
- Sites, wrong junctions against testis or curated: of the 141 wrong carried junctions on HG002, 117 (0.83) have
  both sites canonical on the target (possible, not used) and 24 a broken site; WTC11 180 of 208 (0.87). All wrong
  `trusted` junctions are intact by condition (ii) (10 on HG002, 36 on WTC11); `(i) and (iii)` without (ii): the
  same junctions. So a broken site explains one wrong junction in six; the rest could be spliced and are not seen.

### Row 2287: mouse (description in every tissue, as registered)
Ceilings first: gene families 0.729 / 0.686 / 0.757 (heart / cortex / adrenal), multi-copy 0.851 / 0.789 / 0.884.

| tissue, table | targets | testis introns | carried junctions (in truth / placed) | `trusted` | `untrusted` | R2 line | R3 line |
|---|---|---|---|---|---|---|---|
| heart, gene families | 25 | 75 | 8 / 12 (0.667) | 8 / 12 | none | 0.667 >= 0.579, holds 1.00 | no untrusted junction |
| cortex, gene families | 43 | 134 | 10 / 13 (0.769) | 9 / 11 (0.818) | 1 / 2 | 0.818 >= 0.536, holds 0.90 | 0.500 <= 0.669 |
| adrenal, gene families | 23 | 56 | none carried | none | none | nothing to judge | nothing to judge |
| three tissues, gene families | 91 | 265 | 18 / 25 (0.720) | 17 / 23 (0.739) | 1 / 2 | | |
| heart, multi-copy | 7 | 39 | 19 / 23 (0.826) | 19 / 23 | none | 0.826 >= 0.701 | no untrusted junction |
| cortex, multi-copy | 8 | 23 | 12 / 15 (0.800) | 10 / 10 | 2 / 5 | 1.000 >= 0.639 | 0.400 <= 0.700 |
| adrenal, multi-copy | 4 | 7 | 1 / 3 | 1 / 3 | none | 0.333 < 0.734 | no untrusted junction |

- None of these lines is a test: every tissue has under 50 targets, and the junction counts are 0 to 23. As lines
  only: R2 is met in heart and cortex and not in adrenal; R3 only in cortex (on 2 and 5 junctions). The registered
  requirement (R2 and R3 hold as tests on two of three tissues) is NOT met.
- The rule has almost nothing to sort in mouse: 23 of the 25 carried junctions (gene families) are `trusted`,
  because the DNA graph carries a junction only between near-identical copies, which is condition (i) already.
- Does row 2282's 0.345 repeat with one genome? No, on what little there is: carried junctions are in the testis
  truth 0.72 of the time (18 of 25; multi-copy tables 0.78, 32 of 41), at the ceiling (0.69-0.76). But they reach
  18 of 265 testis introns (0.07): on these mouse families the graph carries a junction to 1 unexpressed copy in
  about 10. The human number is low where the mouse graph is silent, so the two are not the same measurement.
- Sites: of the 7 wrong carried junctions (gene families) 6 have both sites intact, 1 a broken site.
- Consequence (criterion 7): R1 holds; R2 and R3 are not shown on any tissue. `graph_compare.py g2s --trusted` is
  NOT built. The rule is closed in the register as "holds in development on HG002, fails the hold on WTC11, not
  confirmed on mouse (too few junctions)".

### Checked after the run: strain and selection (2026-12-10)
- Strain. The goal says "mouse tissues of one strain". Checked on ENCODE after the run: heart (ENCSR938RPH),
  cortex (ENCSR862DMK) and adrenal (ENCSR852HRM) are all B6CASTF1/J (F1 of C57BL/6J x CAST/EiJ, adult, 2 months);
  the testis truth sample (ENCSR001WAO) is C57 (C57BL/6). So the three tissues are one strain, the truth sample is
  NOT that strain: it shares one of their two haplotypes, and it is the strain of the reference genome. "One genome"
  in the sentences above therefore means "truth sample and reference of one strain, tissues half that strain", closer
  than the human set (two individuals on a third individual's genome) but not the same animal or strain. The
  pre-registration did not check this; it was taken from the goal.
- Selection. The goal fixes "selection and counts before any graph is built": that held (jobs 4592881 and 4592887
  ended before commit 3972c26b; the first mouse graph was built by job 4592899 after it). Within that, the family
  table was chosen in two steps (multi-copy, then gene families after 7 / 8 / 4 targets were seen). That second step
  cannot be undone; both selections are scored and tabled above in full, both are under 50 targets in every tissue,
  and both give the same verdict (description, not confirmed), so no result depends on which table is called primary.

### Predictions against the outcome
- "R1 FAILS, precision 0.50-0.62": WRONG, it holds at 0.848 (hold 0.615, inside my 0.45-0.65). Graph on the same
  truth 0.38-0.44: right (0.392). Untrusted 0.15-0.30: right (0.211).
- "(i) does most of the work": right. "(ii) removes under 0.10": 0.108, just over. "(iii) removes few": WRONG, it
  removes 71 of 232 alone; inside (i) it removes 15.
- Mouse: under 80 carried junctions (25, right), `trusted` under 30 (23, right), "plain graph 0.25-0.45": WRONG, 0.72.
- "Over 0.85 of wrong carried junctions have intact sites": 0.83 on HG002, 0.87 on WTC11.

### Three sentences for the advisor page (not put there; the page is another session's)
1. A junction carried to a copy the sample does not express is right four times in five when the copy is at least
   95% identical to its source and the junction is the source's main or a shared one (0.85 on HG002, 0.65 on a
   second cell line), against one in five to three in ten for the rest.
2. This keeps about half of the correct carried junctions (0.62 and 0.48), so it is a way to mark which carried
   junctions to believe, not a way to recover a silent copy's splicing.
3. It could not be confirmed on mouse: with one genome and three tissues the graph carried only 25 junctions to
   91 unexpressed copies (18 right), nearly all already between near-identical copies.

### Recommendation (for the user to decide)
- Nothing is built. The rule stays a bench result (`trusted.py score`) and may be quoted as "in development, on two
  human cell lines: identity >= 0.95 to the source separates carried junctions at 0.6-0.85 from 0.2-0.3".
- If a confidence column is still wanted, the simplest honest one is the source-target identity itself (a number
  `g2s` could print), not a three-part label: conditions (ii) and (iii) add little and were not confirmed.
- A real confirmation needs more unexpressed copies than a mouse tissue's own family tables give (23-43 per
  tissue, 0-13 carried junctions). Candidates, each its own registered test: the human pairs not used here
  (A119b as the unexpressing sample against a cell line), or the six-ape testis runs of row 2087 across species.
- Open: five in six of the wrong carried junctions have intact sites on the target; whether they are unused or
  only unseen in one tissue cannot be told from one truth sample.

### SUPERSEDED "Current state" (as registered, kept)
Registered after the code and its self-test (`bench/pan_graph/trusted.py --selftest`) and after the mouse target
selection and ceilings (assemblies and genome only). No mouse graph is built and the rule has been computed on no
real family, human or mouse. Nothing below "Outcome" is filled in yet.
What I had seen: rows 2277-2279, 2282, 2283 with all their tables, among them row 2278's identity table on HG002's
genome copies (graph precision 0.611 / 0.563 at identity 0.98+ / 0.95-0.98, 0.306 / 0.209 below) and the canonical
share of carried junctions (0.92). Not seen: the rule, or any of its three conditions, on row 2282's targets.


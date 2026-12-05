# PREREG row 2133: PSVs as bubbles of a family's variation graph, coloured by place; reads assigned by the colours they carry (2026-12-05)

Registered before any count. `bench/pan_graph/psv_colors.py` (new), `bench/o2_truth/fixed_sites.py` (switch
`FS_GRAPH=1`, the site rule moved into `fixed_of()` unchanged), workspace `~/ws/r2133_psv_colors`.

## Current state
RUN 2026-12-05 (job 4549574, 269 s on one node). S1 FAILS, S2 FAILS, S3 HOLDS by small margins. See "Outcome".
Amendment V RUN 2026-12-05 (job 4549752, 925 s): on 133 unseen families U1 (empty: no contested read moves), U2, U3 HOLD; V calls 1.59 x the reads of the anchor form at the same number of broken primaries. See "Outcome of amendment V".
Amendment W RUN 2026-12-05 (job 4549950, 6,789 s): vg giraffe as the aligner is WORSE (W1 and W3 FAIL); GraphAligner stays. See "Outcome of amendment W".
Amendment X RUN 2026-12-05 (job 4550086, 267 s): the purity rule makes the calls safe (X1, X2 HOLD) but costs a quarter of them (X3 FAILS) and the contested gains on HG01106 paternal (X4 FAILS). Opt-in `FS_PURE=0.9`. See "Outcome of amendment X".

## Why
User goal of 2026-12-05: "improve the vg machinery to find psvs and use them as colors or bubbles for assigning reads
to copies". On the record: a PSV vote on reference copies is the alignment score (rows 1777, 1783, 2046, closed); fixed
substitutions from 17 haplotypes are a safe read-level namer that does not improve placement (row 2111, amendment F2).
Row 2111 read its sites as columns of ONE anchor copy, and a read through a pairwise alignment to that anchor. The
family graphs of `bench/pan_graph` have so far been coordinates only: no PSV table, no read on them. This row builds
the missing piece and asks one thing: does the graph form find more than the anchor form, and does it assign better?

Seen: every count of row 2111 (anchor arm F, substitutions only: 3,967 fixed sites, 13,463 of 24,005 reads called;
contested CHM13 4 fixed / 0 broken, HG01106 paternal 49 / 0). Not seen: any graph of these families, any bubble, any
graph call.

## The rule, fixed here
- Sequences, places, families, reads, haplotype rule and call rule are row 2111's, unchanged: the spliced sequence of
  every placed copy model of the 17 references; a place = a CHM13 copy; KNOWN with >= 8 haplotypes, CONSTANT when they
  agree, FIXED when two constant places differ; a read's call = the one place that wins against every place it shares
  a fixed site with, with >= 2 supporting sites.
- **Graph.** Per family all copy sequences aligned all against all (`minimap2 -cx asm20 -X`, the best record per
  ordered pair), `seqwish` with its defaults; one path per copy sequence. No anchor.
- **Site = substitution bubble.** Two graph nodes a, b with single nodes between them on the paths (a, x, b); the
  nodes x are the alleles; the bubble counts only when all its alleles have the same length. A path that goes from a
  to b directly or through several nodes carries no allele there (an insertion or deletion is never read: the lesson
  of row 2111's hand check). The colour of an allele = the places whose haplotypes carry it.
- **Reads.** The family pool of row 2102 aligned to the graph with `GraphAligner -x vg`; per read the alignment with
  the most matches; the read carries allele x where its walk goes a, x, b.
- **Arms.** G = the graph calls, scored exactly as row 2111's arm F (read level; `.contested` = reads with a rival
  within 10 ms move, the verdict arm; `.everyread` reported). F = row 2111's cached substitution-only calls, scored in
  the same run.

## Data, truth, bars
Row 2102's: HG002 reads, truth by place, the frozen panel of 32 families, CHM13 and HG01106 paternal.
- **S1 (finds more).** Reads called by G >= 1.10 x F's 13,463 (>= 14,810).
- **S2 (same answer).** Of the reads both call, the same place for >= 0.98.
- **S3 (assigns better).** G.contested has fixed - broken above F.contested on both references (above 4 and above 49)
  with broken <= 2 on each. The harness verdict (HELPS / NO DIFFERENCE / HURTS, row 2102's thresholds) is reported.
"The graph form improves the assignment" = S3. "The graph form is a sound replacement of the anchor form" = S2 and
G.contested not HURTS. Reported, no bar: fixed sites and reads called per family, places that own a fixed site,
the result without F232 (HLA-DRB, not judgeable), runtime.

## Predictions (mine)
S1 fails: reads called within 10% of F (the limit is places known on >= 8 haplotypes, not the anchor). S2 holds.
S3 fails: G.contested NO DIFFERENCE on both references, within 10 reads of F on CHM13 and within 30 on HG01106
paternal. Reason: 91% of undecidable reads are identical to both copies over the read (row 2044); no site list
changes that.

## Limits
Those of row 2111 (one individual's reads; 17 haplotypes of 9 individuals; strict constancy; a third of the copy
models have no place). New here: site counts of the two forms are not comparable one to one (two neighbouring
substitutions give one bubble per neighbour allele); a read base that matches no allele is given to the allele the
aligner chose; `seqwish` closes alignments transitively, so a wrong pairwise alignment can merge bases of two copies.
Graph of spliced copy models, not of genomic loci: a read of another isoform crosses fewer bubbles.

## Cost
One job, 72 cores: all-against-all of at most a few hundred sequences of a few kb per family, GraphAligner on 24,005
reads, the scorer of row 2111 twice. Estimate 0.3 node-hours, limit 1 h.

## Outcome (2026-12-05)
Run exactly as registered; no rule touched. Outputs in `~/ws/r2133_psv_colors` (`sites.txt`, `chm13.txt`,
`hg01106pat.txt`, `graph/F*/`).

| | anchor form (F, row 2111) | graph form (G) |
|---|---|---|
| places known on >= 8 haplotypes (of 208) | 110 | 177 |
| places that own a fixed site | 99 | 116 |
| fixed sites (not comparable one to one) | 3,967 | 4,428 |
| reads aligned / called | 24,005 / 13,463 | 28,044 / 14,298 |
| CHM13, contested: fixed / broken | 4 / 0 | 13 / 2 |
| HG01106 paternal, contested: fixed / broken | 49 / 0 | 54 / 0 |
| CHM13, every read: fixed / broken | 9 / 11 | 46 / 121 |
| HG01106 paternal, every read: fixed / broken | 2,173 / 6 | 2,177 / 106 |

- **S1 FAILS** (as predicted): 14,298 reads called = 1.06 x F, bar 1.10.
- **S2 FAILS** (I predicted it would hold): of 12,868 reads both call, 12,563 get the same place = 0.976, bar 0.98.
- **S3 HOLDS** (I predicted it would fail): fixed - broken 11 against 4 on CHM13 (broken 2) and 54 against 49 on
  HG01106 paternal (broken 0). The margins are 7 and 5 reads of 649 and 2,762 wrong primaries; the harness verdict
  is NO DIFFERENCE for both forms on both references. Without F232 (HLA-DRB): CHM13 7 / 2, HG01106 paternal 12 / 0.
- Reported: on every read the graph form is worse than the anchor form (CHM13 121 broken against 11): F14, a control
  family, 50 right primaries broken on both references; F16 42 and 37; F251 14. Cause not looked at.

Reading, by the registered sentences: "the graph form improves the assignment" holds as written, by a handful of
reads and without changing any verdict. "The graph form is a sound replacement of the anchor form" does NOT hold
(S2). What the graph adds is places: without an anchor 177 of 208 places are known against 110. What it costs is
safety away from contested reads.

Do not say: that PSV colours solve the assignment (13 of 649 wrong primaries fixed); that the graph form is safer.
May say: the family graphs now carry a PSV table and reads can be coloured by it (`psv_colors.py sites / calls`,
also on the ape family graphs: CT47A of row 2130, 45 copies, 866 fixed bubbles, description only).
Open, not run: why F14 / F16 / F251 break on clear reads (candidates named in Limits: transitive closure, a third
base given to the aligner's allele); a rule from that would be designed on seen data.

## Amendment V (2026-12-05, registered before its run): unfolded bubbles that vg calls ultrabubbles; unseen families
Seen for this: the outcome above; per family the number of path steps that revisit a node (F16 230,270 of 481,169,
F251 28,343 of 39,667, F14 9,524 of 82,982; F153 655, F139 1,153) and that two thirds of the F / G disagreements sit
in F16 and F14; the site counts of F14 under the two filters. Not seen: any call or score under either filter; any
family outside the panel.

Cause proposed: a repeat inside a transcript is folded by the graph (one path visits a node several times), and a
bubble there mixes the repeat's units. The rule, fixed here:
- **Unfolded** (`PSV_UNFOLDED=1`): no site whose flank or allele nodes are visited twice by one path.
- **vg's bubble** (`PSV_VG=1`): a site's flank pair must be an ultrabubble of `vg snarls` on the same graph.
- Arm **V** = both (verdict arm). Arm U = unfolded only (reported). Graphs and read alignments are those of the run
  above, unchanged.

Seen panel (designed on it, so not a test of the rule): V1 every read on CHM13: broken <= 21 (F's 11 + 10).
V2 = S2 with V (>= 0.98). V3 = S3 with V.
**Unseen families** (the test): every family outside the 32 with >= 2 CHM13 copies and >= 20 pooled reads, pools made
by row 2102's `prep`, anchor form F (substitutions only) and graph forms G and V computed there for the first time.
- **U1.** V.contested: fixed - broken >= F.contested's on both references, broken <= 2 on each.
- **U2.** V.everyread: broken <= F.everyread's + 10 on each reference.
- **U3.** V calls >= as many reads as F.
"The graph form with vg's bubbles is an improvement over the anchor form" = U1, U2 and U3. Outside the panel CHM13
has 32 reads not right under the primary and HG01106 paternal 1,311, so U1 is judged mostly on the second.

Predictions (mine): V1 and V2 hold; V3 fails (the F16 gains go with the folded sites); U2 and U3 hold; U1 holds with
single-digit differences. Cost: one job, estimate 1 node-hour (the pools need one pass over the read alignments), limit 3 h.

## Outcome of amendment V (2026-12-05)
Run as registered (job 4549752). Outputs: `seen.*.txt`, `unseen.*.txt`, `seen{U,V}/`, `un{F,G,V}/`, pools `fam2/`,
`unseen.list` (133 families, 381 places).

Seen panel (designed on it): V1 FAILS (every read on CHM13: 64 broken, bar 21; G 121, U 65; predicted to hold).
V2 HOLDS (0.982 of 12,703). V3 HOLDS (contested CHM13 11 / 2 against 4 / 0, HG01106 paternal 51 / 0 against 49 / 0;
predicted to fail). Verdict NO DIFFERENCE throughout. The vg filter adds almost nothing to the unfolded rule here
(U: 10 / 2 and 51 / 0; every read 65 broken).

Unseen families (the test):

| 133 families, 381 places | anchor F | graph G (no filter) | graph V |
|---|---|---|---|
| places known on >= 8 haplotypes | 259 | 312 | 298 |
| reads aligned | 91,803 | 103,378 | 103,378 |
| reads called | 38,491 | 61,764 | 61,030 |
| same place as F, of reads both call | | 0.995 | 0.999 |
| CHM13 contested: fixed / broken | 0 / 0 | 0 / 0 | 0 / 0 |
| CHM13 every read: fixed / broken | 0 / 76 | 1 / 233 | 1 / 70 |
| HG01106 paternal every read: fixed / broken | 6 / 75 | 6 / 232 | 6 / 69 |

- **U1 HOLDS, empty**: no form moves a single contested read on either reference (26 and 75 reads not right under
  the primary in these families). It says nothing about assignment.
- **U2 HOLDS**: 70 and 69 broken against F's 76 and 75. Without the filters the graph breaks 233 (F158 alone 142): the
  amendment is what makes the graph form safe.
- **U3 HOLDS**: 61,030 reads called against 38,491 (1.59 x), my prediction held.
By the registered sentence the graph form with vg's bubbles is an improvement over the anchor form: it colours 1.59 x
the reads with the same number of calls against a right primary (about 1 in 900 calls) and 0.999 agreement.

What this is and is not. It IS a better PSV finder and read labeller: more places, more reads, no anchor, as safe.
It is NOT a better placement: where the truth can judge, the primary is already right for the reads a call exists
for, and moving every read to its call hurts in all three forms (HURTS on both references). The calls are a label
beside the primary (use `.contested`, or as agreement evidence), not a replacement of it.
Not looked at: why 70 calls contradict a right primary (F311, F99, F359, F42); V1's 64 on the seen panel (F14 / F16
again?). Seen now: all 165 families with a pool; a further rule needs another reference or sample to be judged.

Default of the tool (2026-12-05, after the unseen result, under the user's goal): `psv_colors.py` and `FS_GRAPH=1` now
apply both filters unless `PSV_UNFOLDED=0` / `PSV_VG=0`; the unfiltered arm G of this row is reproduced with both at 0.
No pipeline default is touched: nothing in `tools/rustle_pipeline.sh` calls this.

## Amendment W (2026-12-05, registered before its run): vg giraffe places the reads
Seen for this: everything above; on ONE family (F14, no truth used) that `vg giraffe -b hifi` aligns 639 of 676 reads,
one alignment per read where GraphAligner often splits, the same allele at 96% of the sites both read, and a
different best-supported copy for 107 of 626 reads. Not seen: any call or score with giraffe. All 165 families have
been scored before with GraphAligner; W was not designed on those scores, but this is no longer an unseen test.

Rule: arm **W** = arm V with the reads placed by `vg autoindex --workflow lr-giraffe` + `vg giraffe -b hifi
--named-coordinates` (defaults) instead of GraphAligner. Same graphs, same sites, same call rule.
- **W1 (safer).** Every read on CHM13: W breaks fewer right primaries than V on the 32 families (V 64) and no more
  than V on the 133 (V 70).
- **W2 (keeps the reads).** Reads called by W >= 0.95 x V's on the 133 families (V 61,030).
- **W3 (contested).** On the 32 families fixed - broken >= V's on both references (9 and 51), broken <= 2.
"giraffe is the better way to place the reads on the graph" = W1, W2 and W3.
Predictions (mine): W1 holds on the 32 (under 40) and on the 133; W2 fails (0.90 - 0.95: giraffe leaves 5% of the
reads unaligned); W3 holds. Cost: about 15 CPU-hours of giraffe, one job, estimate 0.6 node-hours, limit 2 h.

## Outcome of amendment W (2026-12-05)
Run as registered (job 4549950; 6,789 s = 1.9 node-hours, three times my estimate). Outputs `wseen.*.txt`,
`wunseen.*.txt`, `seenW/`, `unW/`. Hand check before it (`moves.{seen,unseen}.tsv`, job 4549944): of the right
primaries V breaks, 70% (32 families) and 87% (133 families) have a best GraphAligner alignment under 0.8 of the
read, against 39% and 61% of the other called reads of the same families; F14's pair chm_00605 -> chm_00606 is 49
of the 64 on the 32 families.

| | V (GraphAligner) | W (vg giraffe) |
|---|---|---|
| 32 families, CHM13 contested: fixed / broken | 11 / 2 | 8 / 4 |
| 32 families, HG01106 paternal contested | 51 / 0 | 48 / 0 |
| 32 families, CHM13 every read: broken | 64 | 84 |
| 133 families, reads called | 61,030 | 63,530 |
| 133 families, CHM13 contested: fixed / broken | 0 / 0 | 0 / 9 |
| 133 families, HG01106 paternal contested | 0 / 0 | 0 / 42 |
| 133 families, CHM13 every read: broken | 70 | 215 |

- **W1 FAILS** (I predicted it would hold): 84 against 64, and 215 against 70 (F351 alone 155).
- **W2 HOLDS** (I predicted it would fail): 63,530 reads called = 1.04 x V.
- **W3 FAILS** (I predicted it would hold): 4 against 9 on CHM13 with 4 broken; 48 against 51.
giraffe is NOT the better way to place these reads: an end-to-end alignment does not remove the wrong calls, it adds
some (HURTS on contested reads of the 133 families). The partial alignments of the hand check are a marker of the
reads that go wrong, not the cause. GraphAligner stays the tool's aligner; `PSV_ALIGNER=giraffe` stays as the
switch that reproduces this arm. Do not re-offer giraffe for this. Not looked at: F351.

## Amendment X (2026-12-05, registered before its run): no call for a read whose PSVs are mixed
Seen for this: everything above, and one hand check (`hand/F14`): the 49 reads V moves from chm_00605 to chm_00606
all carry the same mixture at the 121 fixed sites that tell the two places apart, 605's allele at some sites and
606's at others (246 against 587 votes over the 49 reads, 0.70 for the winner); the anchor form calls 47 of them
605. Reading: HG002's copy at this place is a mosaic of two panel copies (a copy the panel lacks, point 4 of the
user's picture of 2026-12-02), and the call rule forces a winner. Not seen: the winner's share for any other read
or family; any score under the rule.

Rule (`FS_PURE=0.9`): a place is called only if, against every place it is compared with, it holds >= 0.9 of the
sites that tell the two apart (HiFi substitution errors are far under 10% of sites; 0.9 chosen here, no grid).
Arm **X** = arm V with this rule; cached graphs and GraphAligner walks.
- **X1.** 32 families, every read on CHM13: broken <= 21 (the bar V1 failed).
- **X2.** 133 families, every read: broken <= 35 on each reference (half of V's 70 / 69).
- **X3.** Reads called >= 0.90 x V's on the 133 families (>= 54,927).
- **X4.** 32 families contested: fixed - broken >= V's - 2 on both references (>= 7 and >= 49), broken <= 2.
"Mixed PSVs explain the wrong calls and the purity rule makes the calls safe" = X1, X2 and X3. The 133 families were
scored before, but the rule was designed on F14 alone. Predictions (mine): X1 holds (F14's 50 go), X2 fails (the
wrong calls there are spread over many small families, cause unknown), X3 holds, X4 holds.
Cost: one job, estimate 0.3 node-hours, limit 1 h.

## Outcome of amendment X (2026-12-05)
Run as registered (job 4550086). Outputs `xseen.*.txt`, `xunseen.*.txt`, `seenX/`, `unX/`.

| | anchor F | V | X (V + purity 0.9) |
|---|---|---|---|
| 32 families, reads called | 13,463 | 14,028 | 10,462 |
| 32 families, CHM13 every read: fixed / broken | 9 / 11 | 52 / 64 | 50 / 9 |
| 32 families, CHM13 contested: fixed / broken | 4 / 0 | 11 / 2 | 11 / 1 |
| 32 families, HG01106 paternal contested | 49 / 0 | 51 / 0 | 15 / 0 |
| 32 families, HG01106 paternal every read | 2,173 / 6 | 2,175 / 53 | 1,912 / 4 |
| 133 families, reads called | 38,491 | 61,030 | 46,511 |
| 133 families, every read broken (CHM13 / HG01106 pat.) | 76 / 75 | 70 / 69 | 35 / 35 |

- **X1 HOLDS**: 9 broken on the 32 families (bar 21; V 64). With it, moving EVERY read to its call is for the first
  time a net gain on CHM13 (50 fixed, 9 broken, +41 of 649; under the harness's 10% bar, so still NO DIFFERENCE).
- **X2 HOLDS, exactly at the bar** (I predicted it would fail): 35 and 35, bar 35.
- **X3 FAILS** (I predicted it would hold): 46,511 reads called = 0.76 x V, bar 0.90. Still 1.21 x the anchor form.
- **X4 FAILS** (I predicted it would hold): HG01106 paternal contested 15 against 51; CHM13 holds (10 against 9).
By the registered sentence the purity rule does NOT both explain the wrong calls and keep the reads: it removes most
wrong calls (64 to 9, 70 to 35) and a quarter of all calls with them, among them the reads that gave the contested
gains on HG01106 paternal (their PSVs are mixed too; F232 = HLA-DRB was most of those). Mixed PSVs are common, not a
rare mosaic. `FS_PURE` stays an opt-in for the strict label; the default call rule is unchanged.
May say: with the strict rule the graph form calls 1.21 x the reads of the anchor form with half its wrong calls
on the 133 families (35 against 76). Do not say it improves placement on contested reads.
Not looked at: which reads the rule silences (errors, alleles, real mosaics); a share other than 0.9 (none tried).

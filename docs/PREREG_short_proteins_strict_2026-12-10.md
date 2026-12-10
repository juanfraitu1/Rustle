# PREREG rows 2290, 2291: unrelated pairs recounted; proteins of 50-99 amino acids under a stricter rule (2026-12-10)

## Current state
RUN 2026-12-10 (jobs 4593146, 4593147; 1.2 node-hours). Row 2290: the recount equals the scorer's count, level A's
excess is olfactory receptor pairs. Row 2291: S1 HOLDS, S2 FAILS (mouse testis 1.32 x), S3 HOLDS. By the fixed
consequence the rule stays in the bench script (`PF_SHORT_AA`, opt-in), no driver switch, closed in the register.
No default changed. Outcome at the end of this file. The text below is the registration as pushed before the run
(23c4a333).

## Why
Row 2284: of the 825 known pairs the layers miss with every gene expressed, 377 hold a protein under 100 amino acids.
Row 2232: a plain minimum of 50 found some of them and failed on unrelated pairs (pairs 1.22 x on A119b, related
share of the false pairs -0.15). User goal 2026-12-10: let the short proteins in under a stricter rule, judged with a
fair count of unrelated pairs. A failed bar is reported as failed; no rule is changed after looking.

## Row 2290: `unrelated` recounted (measure, no bar; runs first)
Workspace `r2290_unrelated_recount`. Code `bench/denovo_eval/short_proteins.py row` (self-test).
- Recount: a false protein-coding pair is related when its genes are Ensembl paralogs at ANY level, or share an HGNC
  gene group looked up by Ensembl id and by symbol; unrelated otherwise. Read from the scorer's own list of false
  pairs (`PAIRSCORE_FALSEDUMP`), judged again independently.
- Known before the run: the scorer's flag is already "any level, HGNC group by Ensembl id, or same name", so the
  recount can differ only through the lookup by symbol. The measure says by how much.
- On: the default tables of row 2240's thirteen samples (`r2240_score_floor/T.sim80.union.copies.tsv`), and levels A
  and B of row 2284.
- Stated: both counts per sample, the share of the predicted pairs, the pairs of two olfactory receptor genes among
  the unrelated (by name), and how much of level A's excess (0.331 against A119b's 0.131) is left.
- All bars of row 2291 use the recount.

## Row 2291: the rule (fixed)
Workspace `r2291_short_proteins_strict`. Code: `bench/pan_graph/protein_families.py`, opt-in `PF_SHORT_AA=100`
(unset = byte-identical; self-test), with `RUSTLE_PROTEINS_MIN_AA=50` of row 2232 for the open frames.
- An open frame of 50-99 amino acids gets a protein.
- A pair in which either protein is under 100 residues is linked only when similar positions are >= 60 %
  (`PF_SHORT_IDENT`) AND the alignment covers >= 0.70 of the longer protein (`PF_SHORT_COVER`); it is aligned in full
  when its score reaches 0.8 per residue of the shorter protein, never above 80 (`PF_SHORT_SCALE`).
- Pairs of two proteins of 100 or more (similar positions 50, cover 0.35, floor 80), the repeat filter, the
  own-protein rule and MCL 2.0 are unchanged.
- Arms: `default` = the tables of row 2240; `strict` = the rule; `plain` = the minimum of 50 alone on today's
  defaults (description, the form that failed in row 2232 on the defaults of that day).

## Development (stated as such)
Level A of row 2284. Of the 377 known pairs missed for a short protein, how many are found; unrelated pairs added.

## Confirmation: the thirteen samples of row 2240, each against its own default
A119b, HG002, human testis, WTC11 r1 / r2 / r3, gorilla testis, OR6737, KB3781, mouse testis / adrenal / cortex /
heart. None was run with this rule; five were run with the plain minimum in row 2232 (its numbers are quoted above).
- S1: recall (pairs found / truth pairs among expressed genes, unrounded) lower on none and higher by 0.010 or more on
  at least six.
- S2: unrelated false pairs (recount) <= 1.10 x the default's on every sample.
- S3: largest protein family (units) <= 1.10 x the default's on every sample.

## Description
The plain minimum beside it; known pairs found per family (DEFB, SPANXN, metallothioneins, LCE, SPRR, HMGN);
proteins added; time of the protein step.

## Consequence (fixed)
S1-S3 hold: an opt-in driver switch, off by default, `ENV_SWITCHES` regenerated; the default stays the user's call.
Any fails: the rule stays in the bench script and is closed in the register.

## Predictions (mine)
- Row 2290: the recount is within 1 % of the scorer's count everywhere; level A stays near 0.33 by this count, and
  about 0.13 without the pairs of two olfactory receptor genes, which is A119b's level.
- Development: 150-220 of the 377 pairs found (a short protein can only join a partner of similar length);
  unrelated pairs added under 500.
- S1 FAILS on its second part: recall higher by 0.010 on two to four samples (the plain minimum reached it on two
  of five). Lower on none or one (a short frame can chain two units into one).
- S2 FAILS on one to three deep samples, by less than the plain minimum. S3 holds.

## Limits
One threshold set (60 / 0.70 / 0.8), given by the user. Mouse has no HGNC groups: its recount rests on the
paralogue table alone. The default tables rest on assemblies made before the seeding defaults of 2026-12-07 / 12-09.
`transcript_proteins.py` and `protein_families.py` hold other sessions' uncommitted lines (rows 2232, 2240, 2231,
2237, 2281); the run uses a snapshot of the working tree, the commit holds my lines only.

## Cost
One node. Row 2290 under 0.3 node-hours; row 2291 under 3 node-hours (fourteen protein steps of two arms each).
No default is changed.

## Outcome (2026-12-10)

### Row 2290: unrelated recounted
```
sample	predicted	unrel scorer	unrel recount	share	olfactory	share without
a1	127867	16784	16784	0.1313	776	0.1252
hg	96134	7550	7550	0.0785	5	0.0785
HSA	132788	20356	20356	0.1533	821	0.1471
wtc1	93547	10251	10251	0.1096	0	0.1096
wtc2	76533	9034	9034	0.1180	0	0.1180
wtc3	93370	8299	8299	0.0889	0	0.0889
GGO	107500	11682	11680	0.1087	0	0.1087
or	105289	10562	10560	0.1003	0	0.1003
kb	94609	8117	8115	0.0858	0	0.0858
testis	25246	8401	8401	0.3328	0	0.3328
adrenal	55935	36767	36767	0.6573	0	0.6573
cortex	67867	45847	45847	0.6755	0	0.6755
heart	54147	36987	36987	0.6831	0	0.6831
A	228700	75657	75657	0.3308	55499	0.0881
B	195674	50918	50918	0.2602	32590	0.0937
```
- The recount (any level, HGNC group by Ensembl id and by symbol) equals the scorer's count on eleven of thirteen
  samples and on levels A and B; it is 2 pairs lower on each gorilla-reference sample. The count was already fair in
  the sense asked for; the lookup by symbol changes nothing.
- Level A's excess: by the stated definition all of it is left (0.331 against A119b's 0.131). It is made of pairs of
  two olfactory receptor genes: 55,499 of level A's 75,657 unrelated pairs, against 776 of A119b's 16,784. Ensembl
  lists no paralogy between receptors of different families at any level, and HGNC groups them per family. Without
  these pairs level A is at 0.088 of its predicted pairs (0.129 if they also leave the denominator), A119b at 0.125:
  no excess is left. Setting the receptor pairs aside is a description made after looking, not a new definition; the
  bars below use the recount as registered.
- Mouse: 0.33-0.68 of the predicted pairs are unrelated by this count, nearly all pairs of zinc finger genes
  (`Zfp`), with no HGNC groups to relate them. The mouse count is not comparable with the human one.
- My prediction (within 1 %, about 0.13 without receptors) held.

### Row 2291: the rule
Switch unset: byte-identical on mouse testis (family table; alignment table after sorting, it is written in the order
the workers finish).

Development, level A: of the 377 known pairs missed for a short protein the rule finds 72 (plain minimum 92);
unrelated pairs added 23 (plain 171). Recall 0.848 > 0.861 (plain 0.864). Proteins 21,177 > 24,724.

Confirmation:
```
sample	recall default > strict (plain)	found	unrelated default > strict (x; plain x)	largest family default > strict (plain)	proteins default > strict	olfactory among unrelated default / strict
a1	0.855 > 0.860 (0.862)	2177 > 2191 (2196)	16784 > 16905 (1.01; 1.47)	453 > 453 (452)	25796 > 41753	776 / 776
hg	0.809 > 0.811 (0.813)	639 > 641 (642)	7550 > 7563 (1.00; 1.18)	415 > 415 (415)	16597 > 24011	5 / 5
HSA	0.865 > 0.870 (0.872)	2494 > 2506 (2513)	20356 > 20422 (1.00; 1.16)	454 > 454 (454)	25929 > 42319	821 / 821
wtc1	0.843 > 0.865 (0.867)	538 > 552 (553)	10251 > 10255 (1.00; 1.00)	384 > 384 (384)	13484 > 14428	0 / 0
wtc2	0.834 > 0.857 (0.862)	484 > 497 (500)	9034 > 9038 (1.00; 1.00)	338 > 338 (338)	12573 > 13473	0 / 0
wtc3	0.823 > 0.852 (0.855)	545 > 564 (566)	8299 > 8282 (1.00; 1.00)	387 > 387 (387)	13562 > 14691	0 / 0
GGO	0.854 > 0.858 (0.863)	1183 > 1189 (1195)	11680 > 11801 (1.01; 1.05)	428 > 428 (428)	16221 > 18832	0 / 0
or	0.763 > 0.778 (0.779)	657 > 670 (671)	10560 > 10564 (1.00; 1.00)	428 > 428 (428)	15883 > 18114	0 / 0
kb	0.837 > 0.850 (0.852)	401 > 407 (408)	8115 > 8119 (1.00; 1.00)	412 > 412 (412)	13843 > 15884	0 / 0
testis	0.702 > 0.724 (0.727)	8445 > 8714 (8740)	8401 > 11079 (1.32; 1.45)	375 > 374 (385)	9645 > 13015	0 / 0
adrenal	0.889 > 0.890 (0.907)	1508 > 1510 (1539)	36767 > 37032 (1.01; 1.03)	280 > 280 (280)	12152 > 13055	0 / 0
cortex	0.932 > 0.933 (0.950)	1578 > 1579 (1608)	45847 > 45859 (1.00; 1.00)	330 > 330 (330)	12738 > 13532	0 / 0
heart	0.857 > 0.914 (0.916)	1296 > 1383 (1386)	36987 > 37839 (1.02; 1.03)	294 > 295 (295)	11263 > 11970	0 / 0
S1 recall lower on 0, higher by 0.010 or more on 7 of 13 (bar: none lower, six higher): HOLDS
S2 unrelated false pairs above 1.10 x the default's on: testis: FAILS
S3 largest protein family above 1.10 x the default's on: none: HOLDS
```
- S1 HOLDS: recall lower on none, higher by 0.010 or more on seven (WTC11 r1 / r2 / r3, OR6737, KB3781, mouse testis,
  mouse heart).
- S2 FAILS: mouse testis 8,401 > 11,079 unrelated false pairs (1.32 x). The other twelve are at 1.00-1.02 x.
  The 2,679 added pairs are pairs of zinc finger genes and unnamed models (`Zfp` / `Gm`), the class that already
  fills the mouse count (description after the run).
- S3 HOLDS: the largest protein family does not move.
- Against the plain minimum: the rule keeps most of the gain (found pairs within 0-30 of plain) and removes most of
  the unrelated pairs on human (A119b 1.01 against 1.47 x, HG002 1.00 against 1.18, human testis 1.00 against 1.16),
  less on mouse testis (1.32 against 1.45).

Known pairs found per family (found of known among expressed genes; default, rule, plain minimum):
```
run	DEFB	SPANXN	MT	LCE	SPRR	HMGN
a1.default	0 of 15	6 of 10	0 of 6	0 of 0	0 of 0	0 of 1
a1.strict	0 of 15	10 of 10	6 of 6	0 of 0	0 of 0	0 of 1
a1.plain	3 of 15	10 of 10	6 of 6	0 of 0	0 of 0	0 of 1
hg.default	0 of 0	0 of 0	0 of 1	0 of 0	0 of 0	0 of 1
hg.strict	0 of 0	0 of 0	1 of 1	0 of 0	0 of 0	0 of 1
hg.plain	0 of 0	0 of 0	1 of 1	0 of 0	0 of 0	0 of 1
HSA.default	0 of 15	6 of 10	0 of 6	0 of 0	0 of 0	0 of 1
HSA.strict	0 of 15	10 of 10	6 of 6	0 of 0	0 of 0	0 of 1
HSA.plain	3 of 15	10 of 10	6 of 6	0 of 0	0 of 0	0 of 1
wtc1.default	0 of 0	0 of 0	1 of 15	0 of 0	0 of 0	0 of 1
wtc1.strict	0 of 0	0 of 0	15 of 15	0 of 0	0 of 0	0 of 1
wtc1.plain	0 of 0	0 of 0	15 of 15	0 of 0	0 of 0	0 of 1
wtc2.default	0 of 0	0 of 0	2 of 21	0 of 0	0 of 0	0 of 1
wtc2.strict	0 of 0	0 of 0	15 of 21	0 of 0	0 of 0	0 of 1
wtc2.plain	0 of 0	0 of 0	15 of 21	0 of 0	0 of 0	0 of 1
wtc3.default	0 of 0	0 of 0	2 of 21	0 of 0	0 of 0	0 of 1
wtc3.strict	0 of 0	0 of 0	21 of 21	0 of 0	0 of 0	0 of 1
wtc3.plain	0 of 0	0 of 0	21 of 21	0 of 0	0 of 0	0 of 1
GGO.default	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
GGO.strict	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
GGO.plain	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
or.default	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
or.strict	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
or.plain	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
kb.default	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
kb.strict	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
kb.plain	0 of 0	0 of 0	0 of 0	0 of 0	0 of 0	0 of 1
testis.default	1 of 58	0 of 0	0 of 3	0 of 0	0 of 0	0 of 0
testis.strict	3 of 58	0 of 0	1 of 3	0 of 0	0 of 0	0 of 0
testis.plain	3 of 58	0 of 0	1 of 3	0 of 0	0 of 0	0 of 0
adrenal.default	0 of 0	0 of 0	0 of 3	0 of 0	0 of 0	0 of 0
adrenal.strict	0 of 0	0 of 0	1 of 3	0 of 0	0 of 0	0 of 0
adrenal.plain	0 of 0	0 of 0	1 of 3	0 of 0	0 of 0	0 of 0
cortex.default	0 of 0	0 of 0	0 of 3	0 of 0	0 of 0	0 of 0
cortex.strict	0 of 0	0 of 0	1 of 3	0 of 0	0 of 0	0 of 0
cortex.plain	0 of 0	0 of 0	1 of 3	0 of 0	0 of 0	0 of 0
heart.default	0 of 0	0 of 0	0 of 1	0 of 0	0 of 0	0 of 0
heart.strict	0 of 0	0 of 0	0 of 1	0 of 0	0 of 0	0 of 0
heart.plain	0 of 0	0 of 0	0 of 1	0 of 0	0 of 0	0 of 0
A.default	13 of 205	10 of 10	4 of 45	15 of 16	3 of 4	0 of 1
A.strict	15 of 205	10 of 10	29 of 45	16 of 16	4 of 4	0 of 1
A.plain	31 of 205	10 of 10	29 of 45	16 of 16	4 of 4	0 of 1
```
Metallothioneins and SPANXN are recovered in full where expressed; LCE and SPRR complete at level A; DEFB is not
(level A 15 of 205 against 13; plain 31): beta-defensins are 60-70 residues and too diverged for 60 % over 0.70.
HMGN: its one pair is found by no arm.

Proteins added: +900 to +1,100 on cell lines, +2,000 to +2,600 on gorilla samples, +7,400 (HG002) to +16,400 (human
testis); mouse +700 to +3,400. Time of the protein step with the rule: 500-2,150 s per sample at 3-12 threads, all
fourteen in 71 minutes on one node.

Predictions: wrong on S1 (I predicted a fail with two to four samples at +0.010; seven reached it), right that S2
fails but wrong on where (I expected deep human samples; it is mouse testis, the human samples hold), right on S3.
Development: I predicted 150-220 of 377; found 72.

### In plain words
- Can short proteins be let in without the unrelated pairs of row 2232? On human and gorilla, yes: recall rises on
  every sample and unrelated pairs stay within 1 %. On mouse testis, no: a third more unrelated pairs, so the
  registered bar fails and the rule is not offered as a switch.
- The ceiling of 0.85: with the rule it becomes 0.861 (4,659 of 5,412 pairs); the plain minimum would give 0.864.
  Short proteins explain 377 of the 825 missed pairs, but only 72 of them are similar enough to link; the rest are
  short AND diverged.

### Three sentences for the advisor page
With every gene expressed, the family layers find 0.85 of the known gene pairs, and letting proteins of 50-99 amino
acids in under a stricter similarity rule raises this to 0.86. The rule recovers the metallothionein, SPANXN, LCE
and SPRR pairs and adds almost no unrelated pairs on human and gorilla, but on mouse testis it adds a third more
pairs of zinc finger genes, so it failed its registered bar and is not a default or a switch. The unrelated pairs
that looked high at the ceiling are pairs of olfactory receptor genes, which the reference databases do not list as
related across receptor families.

### Recommendation
Keep the default (minimum 100). The rule is closed as registered. If the user wants the short families on human
data, `RUSTLE_PROTEINS_MIN_AA=50 PF_SHORT_AA=100` on the bench script does it; a mouse-safe form would need a new
registration (the lead, untested: the zinc finger pairs), not a change to this one. The scorer's unrelated count
needs no change; olfactory receptor pairs should be named whenever a full-annotation count is quoted.

# PREREG row 2101: a vote across separately mapped references (2026-12-04)

Registered before any count. `bench/o2_truth/own_genome_sim.py panelvote` (self-test passes); workspace
`~/ws/r2101_panel_vote`. Follows row 2100 (the ceiling holds: 36-94% of the wrong primaries are right on most other
references). Idea from the ThesisVault (Guitart 2024, Dishuck 2025: reads mapped separately to many haplotypes).

## The rule, fixed here
Target reference T, panel = the other 16 human references (CHM13 and 15 or 16 HPRC haplotypes; the target's sister
haplotype is in the panel). Nothing of the individual's own genome is used.
1. Place tables between references: the flanks of every copy model of a panel reference are aligned to T
   (`minimap2 -x asm20`), and `counterpart` names the copy or the array on T (the procedure of rows 2085 / 2086).
2. A read's primary on a panel reference, when it lies on a copy model whose place on T is defined, is one vote for
   that place. Places are counted in units built from the panel's tables only (a copy, or a merged array).
3. The read MOVES to the voted place when at least half of the panel votes, one place holds more than 2/3 of the
   votes, and it is not the place of T's primary. Otherwise the primary stays.
Reported arm: more than 1/2 of the votes.

## Scoring
Truth, classes and denominators of row 2085. A moved read is right when its true place (row 2099's units) holds a
copy of the voted place. A moved read whose true place is not single counts as broken if its primary was RIGHT and
as not fixed otherwise. Baseline = the primary (class RIGHT).

## Bars, on the 8 newer references as targets (HG00621, HG01106, HG02148, HG03540)
- W1: fixed >= 2 x broken, and the fixed wrong primaries are >= 0.20 of the wrong primaries, on >= 6 of 8.
- W2: the share of reads placed right rises by >= 0.001 over the primary, on >= 6 of 8.
Both hold -> the first rule that places reads better than minimap2's primary on this truth; a candidate for an opt-in
tool, not a default. CHM13 as a target is run as a development check of the code (reported, no verdict).
Reported: reads where most of the panel says T lacks the copy, by class.

## Prediction
Both HOLD, W1 on 6 of 8 narrowly: the ceiling is high, but the carry-over loses reads (undefined places, arrays, copy
models that differ between assemblies) and I expect about half of the ceiling. Every earlier rule that moved reads
failed; this one uses evidence that is not in the read or in T. HG03540 paternal is the likely failure (row 2100:
325 at risk against 387 recoverable).

## Limits
Needs several assemblies of the same species and their copy models at analysis time. One individual's reads; the
panel and the target were all seen as single references (rows 2086, 2095-2100). Places inside arrays are array-level.
The 2/3 and the half-panel quorum were chosen before any count and are not tuned.

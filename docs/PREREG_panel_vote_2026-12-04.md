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

## Current state (2026-12-04, job 4545441, 48 min)
| target | primary right | wrong primaries | moved | fixed | of the wrong primaries | broken | right after | W1 | W2 |
|---|---|---|---|---|---|---|---|---|---|
| CHM13 (development) | 0.9946 | 597 | 777 | 201 | 187 (0.313) | 467 | 0.9925 (-0.0021) | FAILS | FAILS |
| HG00621.maternal | 0.9896 | 1072 | 155 | 138 | 101 (0.094) | 5 | 0.9907 (+0.0011) | FAILS | HOLDS |
| HG00621.paternal | 0.9875 | 679 | 470 | 355 | 262 (0.386) | 9 | 0.9905 (+0.0030) | HOLDS | HOLDS |
| HG01106.maternal | 0.9918 | 800 | 412 | 369 | 277 (0.346) | 4 | 0.9948 (+0.0029) | HOLDS | HOLDS |
| HG01106.paternal | 0.9644 | 2634 | 2354 | 2339 | 2289 (0.869) | 7 | 0.9848 (+0.0204) | HOLDS | HOLDS |
| HG02148.maternal | 0.9909 | 946 | 426 | 314 | 275 (0.291) | 85 | 0.9928 (+0.0019) | HOLDS | HOLDS |
| HG02148.paternal | 0.9881 | 1292 | 396 | 246 | 222 (0.172) | 58 | 0.9896 (+0.0015) | FAILS | HOLDS |
| HG03540.maternal | 0.9708 | 1948 | 1522 | 1464 | 1401 (0.719) | 1 | 0.9827 (+0.0119) | HOLDS | HOLDS |
| HG03540.paternal | 0.9923 | 732 | 457 | 295 | 189 (0.258) | 152 | 0.9934 (+0.0011) | FAILS | HOLDS |

**W1 FAILS (5 of 8, bar 6; I predicted 6: wrong). W2 HOLDS (8 of 8, as predicted).** Not the registered "both hold".
- On every one of the 8 newer targets the vote places more reads right than the primary: +0.0011 to +0.0204, fixed
  138-2,339 against broken 1-152. It is the first rule in the register that moves reads and gains on every
  confirmation reference.
- W1 fails on three targets for two different reasons: too few of the wrong primaries reached (HG00621 maternal
  0.094, HG02148 paternal 0.172) and too many broken (HG03540 paternal: 295 fixed, 152 broken; row 2100 named it).
- **On CHM13 as the target the vote is HARMFUL**: 201 fixed, 467 broken, 0.9946 -> 0.9925. The panel is 16
  contig-level assemblies; where the target is the more complete genome the others outvote a right primary. The
  gain is the gain of a poorer target pulled towards the consensus, not a gain on the best reference.
- The reported flag "most of the panel says the target lacks the copy" is useless: of 690-2,750 flagged reads per
  target, 91-100% are rightly placed. The carried-over "absent" calls between assemblies are not reliable.
- The vote with more than 1/2 (reported): a little more of both, same picture.
- 71-79% of the reads have at least half of the panel voting.
Scoring leniency to keep with these numbers: a voted place is a copy or a merged array, so inside arrays a "fixed"
read is at the right array, not the right copy (as everywhere on this truth).
Not looked at: why CHM13 loses (which families), the vote without the target's sister haplotype, a quorum or a
margin that would protect a right primary. Each would be a new rule and needs references not seen here.
Files: workspace `r2101_panel_vote/` (`vote.*.txt`, place tables `cp/`, read tables `tab/`, flanks `fl/`).

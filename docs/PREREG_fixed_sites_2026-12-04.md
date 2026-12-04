# PREREG row 2111: fixed copy differences against haplotype differences, from a panel of assemblies, as the namer of reads and clusters (2026-12-04)

Registered before any count. `bench/o2_truth/fixed_sites.py` (new, self-test passes), `bench/o2_truth/three_methods.py`
(arm `fx:` and cluster namer `fixed` added, self-test passes), workspace `~/ws/r2111_fixed_sites`.

## Current state
RUN 2026-12-04 (job 4546093), hand check (job 4546097) and amendment F2 (job 4546104) run the same day. See "Outcome", the hand check and "Outcome of the amendment" at the end.

## Why
Row 2102: clusters of Strainy, our port and IsoCon are good enough, naming the place of a cluster is what fails. A
read cannot tell a difference between copies from a difference between the two haplotypes of one copy; the reads-only
test of that (row 2001) failed. The user asked for a clustering that can tell the two apart. Outside knowledge that
can: the same place seen on many haplotypes (the 17 references and place tables of row 2101).

Seen: rows 2100-2102, 2106 and the place tables' status counts. Not seen: any site count, any call.

## The rule, fixed here
- A place = a CHM13 copy. A copy model of another reference belongs to a place when its row in `NAME.on.CHM13.cp.tsv`
  is RIGHT at copy level. HG002 is in no table.
- Per family: the spliced sequence of every placed copy model and every read of the family pool (row 2102) is aligned
  to the family's longest CHM13 copy (`minimap2 -cx asm20 --cs`). A site = a column of that copy (substitutions and
  deletions; insertions are not read).
- A place is KNOWN at a site with >= 8 haplotypes there and CONSTANT when all of them carry one base. A site is FIXED
  for two places when both are constant and differ. Variable at a known place = a haplotype difference: never used.
- A read's call = the place that has more fixed sites its way than every place it shares a fixed site with, is
  supported at >= 2 sites and is the only such place. Otherwise no call.
- **F** (read level): a read moves to its call only when its primary is on a copy the call beats.
- **C.fixed, I.fixed, S.fixed** (cluster level, the clusters of row 2102): a cluster is named by the copy most of its
  members' calls name (>= 2 calls, more than half); its reads follow.
- `.contested`: only reads with a rival within 10 `ms` move (**verdict arms: F, C.fixed, I.fixed**).
  `.everyread`: reported. S.fixed reported.
- Target HG01106 paternal: places are carried over with `CHM13.on.HG01106.paternal.cp.tsv` (RIGHT, copy level); a call
  on a place the target lacks moves nothing.

## Data, truth, bars
Those of row 2102: HG002 reads, truth by place, the frozen panel of 32 families, CHM13 and HG01106 paternal, scope
panel (n0 649 / 2,762). HELPS: fixed - broken >= 0.10 x n0 and fixed >= 2 x broken; HURTS: net <= -0.10 x n0.
"Telling the two kinds of difference apart solves the naming" = one verdict arm HELPS on both references (three arms,
so one pass by chance is more likely than for one arm; said with the result).
Reported, no bar: per family the sites (variable, fixed, haplotype only, too few haplotypes), reads covering a fixed
site, reads called; per family fixed / broken; the result without F232 (row 2102's follow-up: not judgeable).
If fewer than 20% of the pool reads get a call, the reading is "too few fixed sites", whatever the verdicts.

## Predictions (mine)
Under 40% of the reads get a call; fixed sites are few in the gain families (young copies, polymorphic HLA).
F.contested NO DIFFERENCE on both references (CHM13 net -20 to +40). C.fixed and I.fixed NO DIFFERENCE on both.
`.everyread` worse than `.contested`.

## Limits
One individual's reads; 17 haplotypes of 9 individuals, the target reference among them; a third of the copy models
have no defined place and drop out; strict constancy (one differing haplotype removes a site); >= 8 and >= 2 chosen
before any count, no grid; gene conversion and copy-number differences between haplotypes are not modelled; pools are
by CHM13 primary.

## Outcome (2026-12-04)
A first run (job 4546092) moved no read: the pools name reads `r0`, `r1`, ... and the calls were written under those
names. Fixed in `fixed_sites.py` (translation through `ids.tsv`), no rule touched; that run is in `void_run1/`.

Sites, 32 families: 208 places, 110 known on >= 8 haplotypes; 16,301 variable sites = 7,370 fixed, 5,539 haplotype
only, 3,392 with too few haplotypes. Reads: 24,005 aligned, 15,579 cover a fixed site, **13,954 called (58%)**; 10
families have no fixed site (F93, F233, F267, F328, F114, F31, F384, F90, F289, F216). Not "too few fixed sites".

| verdict arm (panel; n0 649 / 2,762) | CHM13: fixed / broken, net, verdict | HG01106 paternal: fixed / broken, net, verdict | helps on both |
|---|---|---|---|
| F.contested (read level) | 5 / 71, -66, HURTS | 49 / 8, +41, NO DIFFERENCE | no |
| C.fixed.contested (port clusters) | 58 / 308, -250, HURTS | 81 / 339, -258, NO DIFFERENCE | no |
| I.fixed.contested (IsoCon clusters) | 4 / 43, -39, NO DIFFERENCE | 46 / 63, -17, NO DIFFERENCE | no |

**No verdict arm HELPS on either reference. Telling fixed copy differences from haplotype differences with this
panel does not solve the naming.**

Reported, no bar:
- `.everyread`: CHM13 F 10 / 154, S.fixed 23 / 816, C.fixed 90 / 1,043, I.fixed 15 / 315 (all HURTS); HG01106
  paternal F 2,174 / 68, S.fixed 1,769 / 647, C.fixed 2,248 / 651, I.fixed 2,135 / 276 (all HELPS). S.fixed.contested:
  9 / 60 and 15 / 295 (HURTS on HG01106 paternal).
- The HG01106 paternal gain is one family, F232 (HLA-DRB; 16 fixed sites, every read called): F.everyread fixes 2,161
  and breaks 0 there, and on CHM13 fixes 8 and breaks 0. It is the first arm of rows 2102 / 2106 / 2111 whose F232
  moves agree with the truth on both references; row 2102's follow-up declared this family not judgeable, and its
  reads are not contested by `ms`, so it is in no verdict arm. Without F232: F.contested 5 / 71 and 8 / 8,
  F.everyread 2 / 154 and 13 / 68, C.fixed.contested 58 / 308 and 47 / 339, I.fixed.contested 4 / 43 and 10 / 63.
- Outside F232 the calls break reads the primary places right, also in control families: F286 78 broken of 78
  moved, F153 31 of 31 (F.everyread, CHM13). Cause not looked at (candidates: HG002 carries a base the 17 haplotypes
  do not, a wrong place table row, a gene-converted copy).
- Calls on a place HG01106 paternal lacks: 858.

Predictions: under 40% called: WRONG (58%). F.contested NO DIFFERENCE on both: wrong on CHM13 (HURTS, -66 against my
-20 to +40), right on HG01106 paternal. C.fixed NO DIFFERENCE on both: wrong on CHM13 (HURTS). I.fixed: right.
`.everyread` worse than `.contested`: right on CHM13, WRONG on HG01106 paternal (F232).

## Follow-up registered 2026-12-04, before looking: why calls break right primaries (hand check, no bar)
Seen so far, from the copy tables only: F286 is a tandem array on chr7 whose inner copies have ARRAY rows (no copy-level
place), and the table knows 2 of its 4 places; F153 has 5 places, all known. No read looked at.
Every read broken by F.everyread (both references, all panel families; F286 and F153 listed) gets one cause:
- **D, the true place is not in the table**: no origin copy of the read has a copy-level place (RIGHT) that >= 8
  haplotypes carry. The call could only name another place.
- **A, HG002 differs from the panel**: the true place is in the table, and HG002's own copy model there, run through
  the same caller, is called to the place the read was called to.
- **B, the read, not the copy**: the true place is in the table and HG002's own copy is called to its own place or
  gets no call, yet the read is called elsewhere (alignment to the anchor, coverage of the read, isoform).
Prediction: F286 nearly all D. F153 mostly A. Over all families D is the largest class.
What each would mean: D -> the caller must abstain when the family has places it does not know (repairable, testable
on these data); A -> the panel is too small or the site moves between places (not repairable with 17 haplotypes);
B -> the caller itself is at fault.

### Hand check, result (job 4546097; `why.py`, workspace)
Broken by F.everyread: CHM13 154 = **B 115** (HG002's own copy is called to its own place, the read is not), D 39 (all
F286, origin inside the array), A 0. HG01106 paternal 68 = B 68. My prediction (D largest, F153 mostly A) was WRONG.
Cause of B, looked at in F153 and F286: deletion columns. Between chm_00421 and chm_00869 (F153) 44 of 68 fixed sites
are a deletion in one place's copy model; the 31 reads called to chm_00869 vote on substitutions 736 for their own
place and 0 for the other, and on deletions 1,335 for the other. F286: 464 of 500 fixed sites between chm_01137 and
chm_01088 are deletions; 94 reads, substitutions 519 own / 0 other, deletions 7,952 other. A read that lacks a stretch
(another isoform, a shorter read) looks like the place whose model lacks it. The site table is sound for HG002 (A = 0).

## Amendment registered 2026-12-04, before its count: substitutions only (arm F2)
Seen: the hand check above (two families, deletion against substitution votes of the wrongly called reads). Not seen:
any call or score without deletions.
The rule of this row with one change: a deleted column is not read, in copy models and in reads (`FS_SUBS_ONLY=1`).
Everything else, the bars and the panel as registered. Verdict arms F2.contested, C.fixed.contested, I.fixed.contested
with the new calls. Because the hand check showed the calls act on reads that are not contested by `ms`, F2.everyread
is reported next to it with its verdict, and the result without F232.
Prediction: F2.everyread breaks under 30 reads on CHM13 and keeps the F232 gain on HG01106 paternal (HELPS there,
NO DIFFERENCE on CHM13). The contested verdict arms: NO DIFFERENCE on both references. D (39 reads of F286) stays.

### Outcome of the amendment (job 4546104; outputs `subs.*`)
Sites without deletions: 7,643 variable = 3,967 fixed, 2,286 haplotype only, 1,390 thin; 13,463 of 24,005 reads called (56%).

| arm (panel; n0 649 / 2,762) | CHM13: fixed / broken, verdict | HG01106 paternal: fixed / broken, verdict | without F232 |
|---|---|---|---|
| F2.contested (verdict) | 4 / 0, NO DIFFERENCE | 49 / 0, NO DIFFERENCE | 4 / 0 and 8 / 0 |
| C.fixed.contested (verdict) | 58 / 190, HURTS | 79 / 210, NO DIFFERENCE | 58 / 190 and 45 / 210 |
| I.fixed.contested (verdict) | 4 / 8, NO DIFFERENCE | 46 / 24, NO DIFFERENCE | 4 / 8 and 10 / 24 |
| F2.everyread (reported) | 9 / 11, NO DIFFERENCE | 2,173 / 6, HELPS | 1 / 11 and 12 / 6 |

**Still no verdict arm HELPS on either reference.** What changed: the read-level call stopped breaking reads (154 -> 11
on CHM13, 68 -> 6 on HG01106 paternal). What did not: outside F232 it fixes almost nothing (1 and 12 reads); the reads
that carry fixed substitutions are already placed right by the primary. Naming whole clusters by their members' calls
stays harmful (C.fixed 58 / 190; S.fixed.everyread 19 / 775, I.fixed.everyread 12 / 214 on CHM13): a cluster carries
reads of more than one place along. F232 (HLA-DRB): 8 / 0 on CHM13 and 2,161 / 0 on HG01106 paternal, unchanged.
Predictions: F2.everyread under 30 broken on CHM13 and the F232 gain kept: right. Contested arms NO DIFFERENCE on both:
wrong for C.fixed on CHM13 (HURTS).

Reading of the row: with 17 haplotypes the two kinds of difference CAN be told apart (HG002's own copies are all
called to their own place; A = 0), and fixed substitutions are a safe read-level namer. They do not improve placement
where this truth can judge, because the primary is already right there. The one large effect is in HLA-DRB, where the
truth of rows 2085 / 2102 is not reliable.

# PREREG row 2111: fixed copy differences against haplotype differences, from a panel of assemblies, as the namer of reads and clusters (2026-12-04)

Registered before any count. `bench/o2_truth/fixed_sites.py` (new, self-test passes), `bench/o2_truth/three_methods.py`
(arm `fx:` and cluster namer `fixed` added, self-test passes), workspace `~/ws/r2111_fixed_sites`.

## Current state
REGISTERED 2026-12-04, not run.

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

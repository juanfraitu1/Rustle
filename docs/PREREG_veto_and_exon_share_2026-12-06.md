# Pre-registration, row 2175 (exploratory): a member leaves when its protein AND its own exons both say it is a partner (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

User, 2026-12-06 (question dialog, after the mouse result of row 2174): keep trying for a general rule. Written before
any table of this rule was made. Workspace `r2175_veto_and_share`; `bench/denovo_eval/veto_and_share.py`,
`bench/o2_truth/member_share.py` (row 2137 form, cut 0.5), veto tables of rows 2168 / 2171 / 2174.

## What the three species showed
The stage's unrelated pairs are of two kinds. (a) A family gene joined with a fusion partner or neighbour (human:
GOLGA with MTPAP, NPIP with PKD1, NBPF with NOTCH2NL): the partner shares only the fused part. (b) Family members
the truth does not pair (gorilla LOC genes, mouse Gm and zinc-finger genes): they share the whole gene. A general
rule must remove (a) and leave (b) alone. Row 2170's guard (0.97 identity) does not tell them apart: an old real
member (mouse Zfp931, 21 true pairs lost) has no 0.97 tie either.

## Rule
A locus leaves its stage family only when BOTH hold:
1. its protein lies in another protein family than most protein-carrying loci of the family (veto of row 2168);
2. under half of its own exons are aligned to any other member of the family (`member_share.py`, cut 0.5, the
   stage's own bar; a member without any exon alignment is not judged, as in row 2137).
Each line alone is closed (rows 2136 / 2137: exon share alone removes half the judged members and fails recall;
rows 2168 / 2169: the veto alone loses real members). The conjunction is new; no number is new.

## Standing of this row
Exploratory: every sample has been seen under one of the two lines, and no unseen sample exists. Nothing becomes a
default on this row; a rule that passes here still needs a fresh sample before any claim of confirmation.

## Claims
Human (A119b, HG002, WTC11 r1 to r3, testis; stage -> rule, simiiform level; each on at least 5 of 6):
- X1 recall falls by at most 0.01 (the bar row 2170 failed).
- X2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- X3 precision rises by at least 0.02.
Other species (gorilla OR6737, KB3781, testis; mouse adrenal, cortex, heart; all six):
- X4 recall at the young level (ape / mouse) falls by at most 0.01 and at the wider level (simiiform / rodent) by at
  most 0.01: the rule does no harm where there is nothing to remove.

## Predicted
X1 holds (fewer loci leave than under row 2170). X4 holds (Zfp931 shares its exons with its cluster). X2 holds on 4
or 5. X3 fails: the conjunction removes fewer false pairs than row 2170, gain +0.01 to +0.02.

## Reading
X1 to X4 hold: a general candidate; goes to the user with the exploratory standing, to be tested on a fresh sample.
X1 and X4 hold, X2 or X3 fail: safe everywhere but too small a gain; closed as a default, kept as a description of
which false pairs are partners. X1 or X4 fails: even two lines lose real members; I stop on removal rules.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): X1 FAILS (3 of 6; before FAILS, 4 of 6); X2 FAILS (3 of 6; before FAILS, 3 of 6); X3 FAILS (3 of 6; before FAILS, 2 of 6); X4 FAILS (5 of 6; before FAILS, 5 of 6). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | A119b | 0.763 -> 0.751 | 0.763 -> 0.752 | fails |
| X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | HG002 | 0.425 -> 0.407 | 0.425 -> 0.407 | fails |
| X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | WTC11 r1 | 0.453 -> 0.453 | 0.453 -> 0.438 | fails |
| X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | WTC11 r2 | 0.496 -> 0.496 | 0.496 -> 0.493 | holds |
| X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | WTC11 r3 | 0.494 -> 0.487 | 0.494 -> 0.487 | holds |
| X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | human testis | 0.806 -> 0.796 | 0.806 -> 0.796 | holds |
| X1 | simiiform recall, stage -> veto AND exon share, falls <= 0.01 | **VERDICT (needs 5 of 6)** | 4 of 6 | 3 of 6 | **FAILS** |
| X2 | share of pairs related by no source <= 0.75 of the stage | A119b | 0.068 -> 0.057 | 0.068 -> 0.057 | fails |
| X2 | share of pairs related by no source <= 0.75 of the stage | HG002 | 0.091 -> 0.070 | 0.091 -> 0.070 | fails |
| X2 | share of pairs related by no source <= 0.75 of the stage | WTC11 r1 | 0.095 -> 0.062 | 0.095 -> 0.065 | holds |
| X2 | share of pairs related by no source <= 0.75 of the stage | WTC11 r2 | 0.123 -> 0.066 | 0.123 -> 0.050 | holds |
| X2 | share of pairs related by no source <= 0.75 of the stage | WTC11 r3 | 0.062 -> 0.039 | 0.062 -> 0.040 | holds |
| X2 | share of pairs related by no source <= 0.75 of the stage | human testis | 0.057 -> 0.047 | 0.057 -> 0.047 | fails |
| X2 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 5 of 6)** | 3 of 6 | 3 of 6 | **FAILS** |
| X3 | simiiform precision, stage -> rule, >= +0.02 | A119b | 0.848 -> 0.857 | 0.848 -> 0.857 | fails |
| X3 | simiiform precision, stage -> rule, >= +0.02 | HG002 | 0.749 -> 0.760 | 0.749 -> 0.760 | fails |
| X3 | simiiform precision, stage -> rule, >= +0.02 | WTC11 r1 | 0.734 -> 0.760 | 0.734 -> 0.766 | holds |
| X3 | simiiform precision, stage -> rule, >= +0.02 | WTC11 r2 | 0.713 -> 0.760 | 0.713 -> 0.771 | holds |
| X3 | simiiform precision, stage -> rule, >= +0.02 | WTC11 r3 | 0.743 -> 0.759 | 0.743 -> 0.770 | holds |
| X3 | simiiform precision, stage -> rule, >= +0.02 | human testis | 0.873 -> 0.881 | 0.873 -> 0.881 | fails |
| X3 | simiiform precision, stage -> rule, >= +0.02 | **VERDICT (needs 5 of 6)** | 2 of 6 | 3 of 6 | **FAILS** |
| X4 | other species: recall falls <= 0.01 at both levels | gorilla OR6737 | young 0.882 -> 0.862; wider 0.520 -> 0.514 | young 0.882 -> 0.862; wider 0.520 -> 0.509 | fails |
| X4 | other species: recall falls <= 0.01 at both levels | gorilla KB3781 | young 0.852 -> 0.852; wider 0.440 -> 0.440 | young 0.852 -> 0.852; wider 0.440 -> 0.440 | holds |
| X4 | other species: recall falls <= 0.01 at both levels | gorilla testis | young 0.962 -> 0.956; wider 0.777 -> 0.773 | young 0.962 -> 0.956; wider 0.777 -> 0.769 | holds |
| X4 | other species: recall falls <= 0.01 at both levels | mouse adrenal | young 0.617 -> 0.611; wider 0.288 -> 0.286 | young 0.617 -> 0.611; wider 0.288 -> 0.286 | holds |
| X4 | other species: recall falls <= 0.01 at both levels | mouse cortex | young 0.613 -> 0.610; wider 0.263 -> 0.262 | young 0.613 -> 0.610; wider 0.263 -> 0.262 | holds |
| X4 | other species: recall falls <= 0.01 at both levels | mouse heart | young 0.469 -> 0.469; wider 0.217 -> 0.217 | young 0.469 -> 0.469; wider 0.217 -> 0.217 | holds |
| X4 | other species: recall falls <= 0.01 at both levels | **VERDICT (needs 6 of 6)** | 5 of 6 | 5 of 6 | **FAILS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553463; `r2175_veto_and_share/*.{wide,young}.txt`)
Deviation: the first job (4553458) stopped at the exon-alignment step on every sample (the job's script copy lacked
imported modules); no table of the rule was made by it. Rerun unchanged.

Human, stage -> rule, simiiform level (A119b, HG002, WTC11 r1, r2, r3, testis):

| claim | A119b | HG002 | r1 | r2 | r3 | testis | result |
|---|---|---|---|---|---|---|---|
| X1 recall (-0.01 at most) | 0.763 -> 0.751 | 0.425 -> 0.407 | 0.453 -> 0.453 | 0.496 -> 0.496 | 0.494 -> 0.487 | 0.806 -> 0.796 | FAILS, 4 of 6 |
| X2 unrelated share (to 0.75) | 0.068 -> 0.057 | 0.091 -> 0.070 | 0.095 -> 0.062 | 0.123 -> 0.066 | 0.062 -> 0.039 | 0.057 -> 0.047 | FAILS, 3 of 6 |
| X3 precision (+0.02) | 0.848 -> 0.857 | 0.749 -> 0.760 | 0.734 -> 0.760 | 0.713 -> 0.760 | 0.743 -> 0.759 | 0.873 -> 0.881 | FAILS, 2 of 6 |

Other species, X4 (recall, wider level / young level): OR6737 0.520 -> 0.514 / 0.882 -> 0.862; KB3781 unchanged;
gorilla testis 0.777 -> 0.773 / 0.962 -> 0.956; mouse adrenal 0.288 -> 0.286 / 0.617 -> 0.611; cortex 0.263 -> 0.262 /
0.613 -> 0.610; heart unchanged. **FAILS, 5 of 6** (OR6737 young level -0.020).
Loci leaving: 30 of 4,341 (A119b), 12, 17, 12, 17, 28 (testis); gorillas 22, 7, 37; mouse 3, 4, 1.

All four claims fail. Registered reading: **even two independent lines lose real members; I stop on removal rules.**
What the row shows beside that: the conjunction repairs the mouse harm of row 2174 (adrenal young-level recall
0.617 -> 0.611 against 0.580) and loses less than row 2170 everywhere, but it also removes less (unrelated share cut by
a sixth to a half), and on A119b and HG002 the few loci that leave still carry true pairs. My prediction was wrong on
X1 and X4.

## Where the false-pair question ends (rows 2163, 2166 to 2171, 2173 to 2175)
Seven rules, three species, twelve samples. Every rule that removes the stage's unrelated pairs removes true pairs
with them; the best trade found is row 2170 on human (a third of the unrelated pairs for about 0.01 recall), and it
does not carry to mouse or gorilla, where the "unrelated" pairs are mostly members the truth cannot pair.

## User ruling (2026-12-06, after this row): the strict table returns to opt-in
`all` writes the strict family table only with `RUSTLE_STRICT_FAMILIES=1`. The `proteins` stage, when called by
name, still writes it (`RUSTLE_STRICT_FAMILIES=0` skips). The two-tier naming stays adopted. Next: a mouse testis
sample, as a fresh test where tandem families and fusion partners exist.

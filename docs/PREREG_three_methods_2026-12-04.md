# PREREG row 2102: Winnowmap, Strainy-style correlation clustering and IsoCon's clustering as ways to place multi-copy reads (2026-12-04)

Registered before any count. `bench/o2_truth/three_methods.py` (self-test passes), workspace `~/ws/r2102_advisor_three_methods`.

## Current state
RUN 2026-12-04 (jobs 4545481; per-family tables scored again with the same script, `*.fam.txt`). See "Outcome" at the end.

## Why
The advisor holds that (1) correlation clustering as in Strainy, (2) the clustering IsoCon does, or (3) Winnowmap2 in
place of minimap2 would solve the multimapping reads and assign them to copies. The user thinks the method of
`docs/METHOD_read_assignment.md` is the better one and asked for a test that does not start from that answer.

All three were tried before (Winnowmap rows 1782, 1784, 1787, 1938; Strainy and its port rows 1823, 2047, 2051, 2055;
IsoCon-style rows 1932, 2040). The reason to run them again: every one of those rows was judged on a truth that the
hand checks of 2026-12-03 found faulty (rows 2084, 2085: an intronless retrocopy beats the gene on alignment score; a
copy named by sequence instead of by place), or scored cluster purity, not placement. None has been scored on the
truth by place, and the three have never been scored side by side on one set of reads.

## Data and truth
HG002 Kinnex reads of `r1776_hg002_room/hg.sel.fa` (136,074). Truth, classes and scored population of row 2085 D1
(rules 2): origin = the copy on HG002's own haplotypes the read fits best; right = placed at that copy's place on the
reference. Reference 1: CHM13 (125,509 scored, primary right 124,828; 681 not right). Reference 2: HG01106 paternal,
the human assembly on which the primary is weakest (0.9644 in row 2095), so the one with the most room for a gain.
Seen of both: the primary's share right, per family; nothing of any arm below on this truth.

Gate S0: the scorer reproduces 125,509 / 124,828 on CHM13.

## Panel for the clustering arms (frozen here; working rule "panel first")
- Gain families: the 16 with >= 5 reads the primary does not place right on CHM13; they hold 637 of the 681:
  F343, F16, F93, F3, F84, F232, F233, F25, F20, F267, F6, F251, F227, F66, F69, F328.
- Control families: the first 16 in md5 order among families with >= 200 scored reads and < 5 not right (only breaks
  are possible there): F114, F31, F286, F153, F208, F384, F41, F58, F361, F33, F90, F39, F289, F14, F139, F216.
A family's pool = the reads whose minimap2 primary on CHM13 is on a copy of the family (no truth used).
The panel was drawn with the truth in hand (where the primary fails). That favours the arms: 94% of what can be
gained is in it. A tool that does not finish a family in 75 minutes abstains there (its reads keep the primary).

## Arms. Each is a rule: read -> one place on the reference
- **P**, the reference arm: minimap2's primary.
- **W1** Winnowmap 2.03 stock, **W2** Winnowmap with its Winnowmap2 method forced on for spliced reads (the patch of
  row 1784). Same reads, same options as the minimap2 run of that reference. CHM13: the BAMs of rows 1782 / 1784
  (never scored on this truth). HG01106 paternal: mapped new, k = 15 repetitive list from meryl as Winnowmap asks.
  Whole sample.
- Clusterers, per family pool of the panel: **S** Strainy 1.2 itself (reads collapsed onto the copy with most
  primaries, `-m hifi -s phase`, half the reads reverse-complemented as in row 2051), **C** our port of its
  correlation clustering (`copy_phasing --clusterer cc --semi --guard --tie-ms 10`, the merged groups), **I** IsoCon
  0.3.3 (`IsoCon pipeline`, reads of a final candidate = a cluster).
- A cluster becomes a place by **vote**: the copy holding most primaries of the cluster's CLEAR reads (no rival
  alignment within 10 `ms`); a cluster without a clear read: of all its reads. This is the threading idea: reads
  that carry a distinguishing feature name the cluster, the others follow.
  - `vote.contested`: only reads with a rival within 10 `ms` follow their cluster. **This is the verdict arm.**
  - `vote.everyread`: every read follows its cluster. Reported.
  - `consensus.*` (IsoCon only): the place of the candidate's own primary alignment (minimap2). Reported.
  - `oracle.*`: the cluster is named with the truth (the members' primary copy at which most members are right).
    Not a method; the most any naming rule could get from these clusters. Reported.
- **Our method** places no read differently from P (it keeps the primary and labels the read clear / shared /
  contested), so on this measure it equals P by construction. That is not a result of this row. Its set figures
  (rows 2090, 2095, 2099) are quoted beside the table, not re-run.

## Bars (the same for every arm; n0 = reads P does not place right in the scope)
- **HELPS**: fixed - broken >= 0.10 x n0, and fixed >= 2 x broken.
- **HURTS**: fixed - broken <= -0.10 x n0.
- otherwise **NO DIFFERENCE**.
Scope of the verdict: W1, W2 whole sample; S, C, I the panel. "The advisor is right about a method" = HELPS on
CHM13 and HELPS on HG01106 paternal. Reported beside it: per family, the gain and control halves, moved reads.
If an oracle arm does not reach HELPS, no naming of those clusters can.

## Predictions (mine; the bars do not depend on them)
W1 NO DIFFERENCE to HURTS (net -30 to -120 on CHM13), W2 the same. S, C, I `vote.contested`: NO DIFFERENCE (few
reads moved, fixes about equal to breaks). `vote.everyread`: HURTS for S and I. Oracle arms: under the HELPS bar for
S and C; I do not know for IsoCon.

## Limits
One individual's reads. Clustering arms on 32 families, not the sample. One setting per tool, the tool's defaults or
the settings of the earlier rows; no grid. Strainy is built for long genomic reads and is run outside that. The vote
is one naming rule; the oracle arms bound the others. Inside a tandem array right = the right array.

## Outcome (2026-12-04)
S0 HOLDS (125,509 scored, 124,828 right). Tools: IsoCon 32 of 32 families (under 2 min each), Strainy 32 of 32 (no variant
site in 17), port 161 s. Clusters: Strainy 60 (16,565 reads), port 127 (21,829), IsoCon 1,428 candidates (18,589).

| arm (verdict scope) | CHM13: fixed / broken, net, verdict | HG01106 paternal: fixed / broken, net, verdict | better on both |
|---|---|---|---|
| W1 Winnowmap (all; n0 681 / 4,073) | 119 / 2,678, -2,559, HURTS | 2,146 / 400, +1,746, HELPS | no |
| W2 Winnowmap2 method on (all) | 213 / 670, -457, HURTS | 2,314 / 555, +1,759, HELPS | no |
| S Strainy `vote.contested` (panel; n0 649 / 2,762) | 15 / 57, -42, NO DIFFERENCE | 13 / 287, -274, NO DIFFERENCE (0.2 reads short of HURTS) | no |
| C port `vote.contested` (panel) | 68 / 104, -36, NO DIFFERENCE | 100 / 29, +71, NO DIFFERENCE | no |
| I IsoCon `vote.contested` (panel) | 33 / 113, -80, HURTS | 40 / 282, -242, NO DIFFERENCE | no |

No method is better on both references. Our method equals P by construction (not a result).

Reported, no bar:
- **Winnowmap's two verdicts are one family.** F232 (HLA-DRB, 4,931 reads): on CHM13 W1 moves 2,168 reads from the copy at
  HG002's place (chm_01062) to the other copy (chm_01061), breaking 2,164; on HG01106 paternal it moves 2,072 reads the
  other way and fixes 2,050. On both references Winnowmap's primary has the LOWER alignment score (AS 755 v 763; 836 v 852)
  and on HG01106 more differences (NM 61.5 v 55.4); which copy is at the right place differs between the references
  (`f232_look.py`). Without F232, after the fact: W1 106 / 514 (-408, HURTS) and 96 / 198 (-102, NO DIFFERENCE); W2
  200 / 526 (-326, HURTS) and 174 / 483 (-309, HURTS).
- `vote.everyread`: S -291 / -616, C -132 / +48, I -361 / -524. IsoCon `consensus.contested` -11 / -68.
- Oracle naming, contested reads: CHM13 S +72 (105 / 33, HELPS), C +75 (101 / 26, HELPS), I +63 (NO DIFFERENCE);
  HG01106 paternal S -120, C +94, I -23 (all NO DIFFERENCE). Oracle, every read, HG01106 paternal: S +1,354, C +2,287,
  I +1,714: the clusters hold the HLA-DRB reads together, and no truth-free rule names their place.
- IsoCon breaks reads in control families (29 on CHM13, F114 27).

Predictions: W1 / W2 wrong in size and, on HG01106 paternal, in sign (I gave -30 to -120). S and C `vote.contested`
right; I wrong on CHM13 (HURTS). `vote.everyread` HURTS for S and I: right on CHM13. Oracle under the bar for S and C:
WRONG on CHM13 (both pass, by 7 and 10 reads), right on HG01106 paternal.

Reading: grouping reads is not the missing step, naming the group's place is, and the reads do not carry the place
(it is defined by the flanks in the individual's genome). Page: https://claude.ai/artifact/Ne7kkhKm3rD7hGnNsKRqfj
(source workspace `pages/three_methods_2026-12-04/index.html`).

## Follow-up, same day: why Winnowmap's HLA-DRB primary has the lower alignment score (exploration, no bar)
Scripts in the workspace: `f232_why.py`, `f232_span.py`, `f232_own.py`, `f232_local/`. My three guesses (wins on `ms`
inside the other copy; the copy has no chain; older ranking code) were all WRONG.
- Winnowmap's primary is not at the other copy. It is ONE alignment across BOTH copies: 1,451 reads that minimap2 places
  inside chm_01062 get, in Winnowmap, about 616 aligned bases in chm_01061 and 601 in chm_01062, joined by an intron of
  about 63.7 kb. `ms` 922 v 915 (higher), `AS` 780 v 793 (lower: one more intron to pay). The scorer names such an
  alignment by the copy holding most of it, which is the "move" of the outcome table. HG01106 paternal: the same, 2,202
  reads, intron about 41.8 kb.
- On HG002's own maternal haplotype 1,429 of the 1,451 reads lie in one gene without a long intron. The cross-copy
  alignment is the reference lacking that allele as one piece, not a transcript of two genes.
- Cause: the seed window, not the repeat weighting. Winnowmap's `splice:hq` keeps w = 25, minimap2's sets w = 5 (index
  logs). The 1,451 reads against chr6:32.0-32.8 Mb, primaries across both copies: minimap2 4; minimap2 `-w 25` 1,419;
  Winnowmap without `-W` 1,435; Winnowmap with `-W` 1,450; Winnowmap `-w 5` without `-W` 639, with `-W` 93.
- minimap2 itself aligns 3,052 other reads of this family across both copies on CHM13, so the family's score in the
  outcome table (both the 2,164 broken and the 2,050 fixed) measures where a two-copy alignment has its larger half.
  The figures without F232 are the ones to quote.
- Not done: Winnowmap with `-w 5` on the whole sample (the fair test of its weighting alone); it would be a new arm
  and needs its own registration. Limits: reads chosen because Winnowmap crosses, a 0.8 Mb local reference.

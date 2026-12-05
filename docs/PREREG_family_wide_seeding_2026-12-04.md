# PREREG row 2131: should the family stage seed wider than the main assembly? (2026-12-04)

User /goal after rows 2104 - 2119. Workspace `r2131_family_wide_seeding` (scripts `run.sbatch`, `score.sh`,
`label.py`, `leaveout.py`; a snapshot of `tools/` is used because another session edits the driver today).

## Why
The main assembly seeds at 0.99 and stays there (user 2026-12-01). On HG002 an assembly seeded at 0.98 / 0.97
gives the family stage many more true pairs (row 2119), but 819 of 876 are one array (USP17L) carried by about
26 reads. Question: give the family stage the wider loci, keep the main assembly, label what was added.

## Arms
- **today (0.99):** row 2104's runs as they are.
- **w98, w97:** a copy of row 2104's run directory in which only the family stage's input
  (`PREFIX.families.gtf`) is replaced by that of an assembly seeded with pool good at 0.98 / 0.97
  (`all --seed-pool good --seed-as-ratio R --to assemble`; HG002's are row 2119's), then `families --no-resume`.
  `PREFIX.gtf` is not written; the job compares it byte for byte with row 2104's.
- No driver change and no relaxation of row 1991's no-rival rule is needed: the wide loci come from a second
  assembly, not from the one-read side file. Nothing here is a default.

## Label
`PREFIX.fam.copies.labelled.tsv` = the copy table + `primary_reads`, `seed_label`: `main` (overlaps a copy of
today's table, same strand), `wide_no_primary_read` (no primary alignment with >= 50 aligned bases in the
copy's span), `wide_with_primary_read`. Counts per sample are reported.

## Rule (fixed before any count)
Scoring: `pairscore.py` default level, with `--wide-level eutheria` for precision_wide, as rows 2104 - 2119.
- **Choice, on A119b, WTC11 r1, OR6737:** keep the widths with precision_wide >= today - 0.02 on all three;
  take the one with the largest summed recall gain. None kept, or gain <= 0: the row ends, no candidate.
- **Bar H, on the held-out samples at the chosen width:** recall >= today + 0.03 AND precision_wide >= today
  - 0.02 on HG002 AND KB3781 AND at least one of WTC11 r2 / r3.
- **Without the largest family:** for every sample, name the family (pairscore's name key) whose true pairs
  grew most, and give precision / recall of today and of the arm with that family's pairs left out (default
  precision; precision_wide cannot be split by family). H is also read on these figures, same margins,
  reported as H-without; the verdict of the row is H.

Limits said beforehand: HG002 at these widths was already seen in row 2119 (0.732 / 0.785 recall), so it is
not a blind sample here; KB3781 and WTC11 r2 / r3 are. All seven were seen at 0.99.

## Prediction
Choice: both widths kept, 0.97 chosen. H FAILS: HG002 passes (known), WTC11 r2 / r3 gain less than 0.03 recall
(row 2105: the wider pool gained nothing on WTC11 r1); KB3781 unknown. H-without fails on HG002 too.
Most added copies will be `wide_no_primary_read`.

## Cost
Two jobs (one per width), one node each, about 2.5 to 4 h: 5 to 8 node-hours. Cap of the goal: 30.

## Current state
RUN 2026-12-05. **Bar H FAILS; no candidate.** Workspace `r2131_family_wide_seeding`.

### Outcome (2026-12-05)

Checks first. `x.gtf` (the main assembly) is byte-identical to today's in all fourteen runs. Every wide
assembly logged its own cutoff. HG002 reproduces row 2119 exactly (695 / 67 at 0.98, 1058 / 72 at 0.97), and
today's figures reproduce row 2104 on all seven samples. The no-rival rule of row 1991 was not touched, so no
switch was added.

Pair precision / recall / precision_wide (true / false pairs), `pairscore.py`, default level:

| sample | role | today (0.99) | 0.98 | 0.97 |
|---|---|---|---|---|
| A119b | choice | 0.848 / 0.763 / 0.853 (1385 / 248) | 0.884 / 0.818 / 0.888 (1783 / 235) | 0.890 / 0.805 / 0.894 (1763 / 218) |
| WTC11 r1 | choice | 0.734 / 0.453 / 0.764 (146 / 53) | 0.750 / 0.418 / 0.778 (159 / 53) | 0.764 / 0.442 / 0.791 (172 / 53) |
| OR6737 | choice | 0.276 / 0.520 / 0.276 (229 / 600) | 0.365 / 0.764 / 0.365 (816 / 1422) | 0.324 / 0.734 / 0.324 (800 / 1669) |
| HG002 | held out | 0.749 / 0.425 / 0.770 (182 / 61) | 0.912 / 0.732 / 0.919 (695 / 67) | 0.936 / 0.785 / 0.941 (1058 / 72) |
| KB3781 | held out | 0.281 / 0.440 / 0.287 (95 / 243) | 0.217 / 0.452 / 0.221 (112 / 403) | 0.158 / 0.454 / 0.161 (114 / 606) |
| WTC11 r2 | held out | 0.713 / 0.496 / 0.744 (139 / 56) | 0.741 / 0.524 / 0.768 (166 / 58) | 0.748 / 0.501 / 0.774 (169 / 57) |
| WTC11 r3 | held out | 0.743 / 0.494 / 0.767 (156 / 54) | 0.759 / 0.479 / 0.782 (167 / 53) | 0.759 / 0.479 / 0.782 (167 / 53) |

**Choice.** Both widths keep precision_wide within 0.02 of today on the three choice samples. Summed recall
gain: 0.98 = +0.264 (+0.055, -0.035, +0.244), 0.97 = +0.245 (+0.042, -0.011, +0.214). **0.98 is chosen.**

**Bar H at 0.98: FAILS.**
- HG002 passes (recall +0.307, precision_wide +0.149).
- KB3781 fails both parts (recall +0.012; precision_wide -0.066: 160 more false pairs for 17 more true ones).
- WTC11 r2 fails narrowly on recall (+0.028), r3 fails (-0.015). Precision_wide is fine on both.

At 0.97 (not the chosen width, shown for the record) H fails the same way, and KB3781 is worse
(precision_wide -0.126).

**With the largest gained family left out** (precision / recall, today -> arm, the same family removed from both):

| sample | 0.98: family (gained pairs) | today -> 0.98 | 0.97: family (gained pairs) | today -> 0.97 |
|---|---|---|---|---|
| A119b | TSPY (+253) | 0.816 / 0.718 -> 0.841 / 0.758 | TSPY (+253) | 0.816 / 0.718 -> 0.849 / 0.742 |
| WTC11 r1 | NBPF (+7) | 0.725 / 0.465 -> 0.734 / 0.415 | TBC1D (+15) | 0.734 / 0.453 -> 0.748 / 0.420 |
| OR6737 | "LOC" (+573) | 0.285 / 0.328 -> 0.285 / 0.325 | "LOC" (+585) | 0.285 / 0.328 -> 0.206 / 0.220 |
| HG002 | USP17L (+486) | 0.749 / 0.425 -> 0.757 / 0.450 | USP17L (+819) | 0.749 / 0.425 -> 0.768 / 0.482 |
| KB3781 | "LOC" (+10) | 0.264 / 0.275 -> 0.247 / 0.286 | "LOC" (+11) | 0.264 / 0.275 -> 0.229 / 0.288 |
| WTC11 r2 | TBC1D (+15) | 0.713 / 0.496 -> 0.722 / 0.500 | TBC1D (+21) | 0.713 / 0.496 -> 0.722 / 0.468 |
| WTC11 r3 | TBC1D (+10) | 0.743 / 0.494 -> 0.748 / 0.463 | TBC1D (+10) | 0.743 / 0.494 -> 0.748 / 0.463 |

**H-without at 0.98: FAILS on every held-out sample** (HG002 recall +0.025, KB3781 +0.011, WTC11 r2 +0.004,
r3 -0.031). The HG002 pass is the USP17L array. On OR6737 the whole gain is the group of unnamed `LOC` genes.

**Labels** (`x.fam.copies.labelled.tsv`; copies not overlapping one of today's: no primary read / with a primary read):

| sample | 0.98 | 0.97 |
|---|---|---|
| A119b | 623 / 1028 | 718 / 1423 |
| WTC11 r1 | 320 / 152 | 328 / 191 |
| WTC11 r2 | 331 / 164 | 349 / 190 |
| WTC11 r3 | 335 / 134 | 362 / 163 |
| OR6737 | 172 / 163 | 254 / 244 |
| HG002 | 319 / 329 | 440 / 463 |
| KB3781 | 78 / 113 | 122 / 140 |

**My prediction.** H fails on WTC11: right (and on KB3781, which I did not predict). H-without fails on HG002:
right. 0.97 chosen: WRONG, the rule chose 0.98. Most added copies have no primary read: right on WTC11 only;
on A119b, HG002 and KB3781 more of them have one.

**Reading.** A wider family seeding is not a general gain. It recovers single large arrays (USP17L on HG002,
TSPY on A119b); on WTC11 recall does not move, and on the gorilla fibroblast it mostly adds false pairs. No
candidate and no default change. Seeding width for the family stage is a closed class without a new held-out
design.

**Limits.** (1) "LOC" on the gorillas is the name stem of unnamed genes, not one family, so the leave-out
figure there removes many unrelated genes. (2) Recall can fall while true pairs rise (WTC11 r1: 146 -> 159
true, recall 0.453 -> 0.418) because more truth genes count as expressed in the wider table. (3) Why KB3781
gains so many false pairs was not looked at. (4) The first 0.98 job disappeared from the queue after about an
hour with no error in its log (the accounting database was down); it was resubmitted and all of its samples
were rerun. (5) HG002 was not blind (row 2119). Cost: about 3.6 node-hours.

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
Registered; jobs submitted 2026-12-04. No count yet.

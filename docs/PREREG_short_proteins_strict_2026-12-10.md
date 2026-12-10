# PREREG rows 2290, 2291: unrelated pairs recounted; proteins of 50-99 amino acids under a stricter rule (2026-12-10)

## Current state
Registered before any run. Before this file: plumbing runs on mouse testis (exit codes and file sizes read, no
score), and one look at level A's false pairs of row 2284 by gene name (55,499 of its 75,657 unrelated pairs are
pairs of two olfactory receptor genes). No outcome yet.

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

# Rows 2296 / 2297: a translated search as the bridge from the protein tier to loci without a protein of their own

Registered 2026-12-10, before any run. Follows row 2295 (318-448 pairs at level A where one gene has its own protein
and the other none). A bench script (`bench/denovo_eval/protein_bridge.py`); no stage of the pipeline, no default and
no switch is touched. `protein_families.py` and `transcript_proteins.py` are not edited.

## The rule under test, fixed
- Bare locus: a gene of the sample's transcript table with no transcript holding a protein unit (100 amino acids or
  more) and no row in the stage's family table. Loci already in a stage family are left alone (no families merged).
- Search: every unit's protein of the protein tier (row 2240's tables), and each protein reversed as a decoy, aligned
  to the assembled transcripts of the bare loci with miniprot 0.18 (`-S`, no splicing; frameshifts and in-frame
  stops allowed by the aligner), transcript strand only.
- Link: per bare locus the best-scoring protein aligned over COVER of the protein or more, with a score above the
  floor; floor = the best score any reversed protein reaches in that sample under the same cover.
- The bare locus gets one row in the gene family (union table) of that protein's locus. Nothing else changes, so
  recall cannot fall.
- Arms: COVER 0.50 and 0.35 (0.35 is the protein tier's own cover). Candidate, chosen by this rule at level A and
  by nothing else: 0.35 if it joins more truth pairs than 0.50 there and its unrelated false pairs are at most
  1.10 x the two tiers'; otherwise 0.50. The other arm is description.

## Development (row 2296), stated as such
Level A of row 2284, tables of row 2293's default arm. Per arm: truth pairs found, unrelated false pairs (row 2290's
count), largest family, bare loci attached, the floor, and how many of row 2295's target pairs are joined (both lists).

## Confirmation (row 2297): the thirteen samples of row 2240, candidate against the two tiers as they are
Tables: today's stage and union tables of row 2294's default arm.
- B1: recall higher by 0.005 on at least seven samples (lower on none, by construction).
- B2: unrelated false pairs <= 1.10 x the two tiers' on every sample.
- B3: largest family <= 1.10 x on every sample.
- B4 (human samples on CHM13, where row 2021's relation table applies): of the attached genes with a listed parent
  (pseudogene and parent) present in the table, at least 0.70 are in their parent's family, on every sample with 20
  or more such genes; no such sample = FAILS as not measurable.
All four hold: reported as a candidate bench rule; wiring it into the pipeline and any default are the user's call.
B2 or B3 fails: closed as it stands. Only B1 fails: reported as precise but small, user's call.

## My predictions
Level A: cover 0.50 attaches 300-900 bare loci and joins 30-90 truth pairs (+0.006-0.017 recall); under a quarter of
row 2295's target pairs joined; 0.35 joins more and is the candidate. Thirteen samples: B1 FAILS (gain under 0.005 on
most: bare loci of a real sample are mostly non-coding and outside the truth), B2 HOLDS, B3 HOLDS, B4 HOLDS at 0.75-0.90.

## Cost
Estimate 1 node-hour (transcripts of bare loci are a small target); stop and report at 3.

## Limits known before the run
The truth holds protein-coding genes only, so links to pseudogenes count only in B4 and only where a parent is
listed; the floor is one number per sample; a locus whose protein is a neighbour's or lies in repeats has a unit or
no frame and is treated by that state alone.

## Outcome
Run 2026-12-10 (workspaces `r2296_protein_bridge`, `r2297_protein_bridge_confirm`; 0.4 node-hours against an estimate of 1).

### Current state
**Candidate cover 0.35 (by the level A rule). B1 FAILS, B2 HOLDS, B3 HOLDS, B4 HOLDS: precise but small; the user's
call. Not wired into the pipeline, no default changed.**

Development, level A (7,383 bare loci of 28,960; floor 205):
| table | truth pairs found (of 5,412) | unrelated false pairs | largest family | attached | with their listed parent |
|---|---|---|---|---|---|
| two tiers | 4,587 | 75,657 | 506 | | |
| bridge, cover 0.50 | 4,596 | 75,795 | 507 | 111 | 53 of 56 |
| bridge, cover 0.35 | 4,597 | 75,795 | 507 | 136 | 64 of 67 |
Row 2295's target pairs joined at 0.35: truth 7 of 309 (post hoc list 5 of 261), pseudogene 38 of 139 (15 of 57).

Confirmation, thirteen samples, cover 0.35 against the two tiers of row 2240:
| sample | recall | unrelated false pairs | largest family | attached loci | with their listed parent |
|---|---|---|---|---|---|
| a1 | 0.855 > 0.855 | 16,784 > 16,899 | 557 > 566 | 189 | 37 of 38 |
| hg | 0.809 > 0.823 | 7,550 > 7,671 | 488 > 492 | 406 | 24 of 25 |
| HSA | 0.865 > 0.866 | 20,356 > 20,478 | 602 > 636 | 227 | 41 of 43 |
| wtc1 | 0.843 > 0.845 | 10,251 > 10,265 | 441 > 446 | 97 | 17 of 17 |
| wtc2 | 0.834 > 0.869 | 9,034 > 9,159 | 388 > 392 | 117 | 22 of 23 |
| wtc3 | 0.823 > 0.826 | 8,299 > 8,305 | 433 > 437 | 111 | 13 of 13 |
| GGO | 0.854 > 0.855 | 11,680 > 11,777 | 538 > 543 | 228 | not measurable |
| or | 0.763 > 0.764 | 10,560 > 10,623 | 499 > 503 | 171 | not measurable |
| kb | 0.837 > 0.839 | 8,115 > 8,233 | 460 > 464 | 199 | not measurable |
| testis | 0.702 > 0.703 | 8,401 > 8,881 | 658 > 664 | 327 | not measurable |
| adrenal | 0.889 > 0.890 | 36,767 > 37,035 | 390 > 392 | 32 | not measurable |
| cortex | 0.932 > 0.932 | 45,847 > 45,911 | 441 > 444 | 69 | not measurable |
| heart | 0.857 > 0.884 | 36,987 > 37,772 | 402 > 406 | 82 | not measurable |
- B1 (recall +0.005 on seven): on 3 of 13 (hg, wtc2, mouse heart). FAILS.
- B2 (unrelated false pairs <= 1.10 x): largest 1.057 x (mouse testis). HOLDS.
- B3 (largest family <= 1.10 x): largest 1.056 x (HSA). HOLDS.
- B4 (attached genes with a listed parent in the parent's family >= 0.70, samples with 20 or more): 0.974, 0.960,
  0.953, 0.957 (a1, hg, HSA, wtc2); 134 of 139 over the four. HOLDS.
Cover 0.50 (description): the same four verdicts; B4 0.952-1.000.

Read with care:
- The floor is 0 on mouse heart (no reversed protein aligned), so every hit over the cover counts there; that sample
  has one of the three B1 gains and the largest rise in unrelated pairs (+785).
- A single attached locus adds a pair with every member of the family it joins, so the gains on hg, wtc2 and heart
  can come from a few loci; they were not looked at one by one.
- B4 can only be measured where a pseudogene has a listed parent that is expressed (human on CHM13); attached loci
  without a listed parent (most of them) are unjudged.
- The bridge does not reach what row 2295 counted as the larger part of its target: pairs where the "none" gene
  encodes a protein under 100 amino acids (truth target pairs joined: 7 of 309).

### Predictions
Level A: 300-900 loci attached: WRONG (111 / 136); 30-90 truth pairs: WRONG (9 / 10); under a quarter of the target
pairs joined: right; 0.35 the candidate: right. B1 fails: right. B2, B3 hold: right. B4 holds at 0.75-0.90: holds,
higher than predicted (0.95-0.97).

### In plain words
A translated search does bridge the two tiers for the one case neither covers: a transcribed locus without a usable
open frame (a pseudogene) is put in its parent's gene family, correctly in 19 of 20 cases that can be judged, with
no growth of the largest family and at most 6 % more unrelated pairs. It does not raise the recall of coding pairs
(under 0.005 on ten of thirteen samples), because those misses are short proteins, not missing frames.

### Recommendation
Keep `protein_bridge.py` as an opt-in bench tool for placing pseudogenes and other frameless loci in a gene family;
do not make it a default and do not count it toward recall. If it is to be wired into the pipeline, first require a
floor when no reversed protein aligns (heart) and read the attached loci of one sample by hand.

### Wired as an opt-in stage (user, 2026-12-10)
`tools/rustle_pipeline.sh bridge --bam B --fasta G --out PREFIX` (after `families` and `proteins`; never part of
`all`) writes `PREFIX.bridge.copies.tsv` = the gene-family table plus the attached loci, cover 0.35. On level A the
stage's table equals row 2296's. One change against the rule that was tested, NOT confirmed on the samples: when no
reversed protein reaches the cover, the floor is the best reversed score at any cover (mouse heart: floor 0 -> 125,
attached 82 -> 80). No default changed; no other product is written or altered.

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

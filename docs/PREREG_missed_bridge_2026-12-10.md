# Row 2295: is there anything between the nucleotide stage and the protein tier for a bridge to find?

Registered 2026-12-10, before any pair was aligned. A measure with one decision rule; no rule of the pipeline, no
default and no switch is touched. Script `bench/denovo_eval/missed_bridge.py`, workspace `r2295_missed_bridge`.

## Why
Row 2293's development run (level A) shows that a smaller minimap2 seed gains nothing for the stage, and that the
pairs it does gain are already in the protein tier. Before a bridge between the two tiers is designed (for example the
parent's protein aligned to a bare locus with miniprot), the pairs both tiers miss are sorted by what a bridge would
need: nucleotide identity under the stage's reach, and one locus without a usable open frame.

## Data, fixed
Level A of row 2284 (every curated gene expressed, CHM13), today's default tables of row 2293
(`r2293_stage_seed/tab/A.default.{stage,union}.copies.tsv` and the union's hit dump).
- Group "truth": the truth pairs (level eutheria) missed by the two tiers together (825 in row 2284).
- Group "pseudogene": pseudogene and parent pairs of row 2021's relation table with both genes at level A, in no
  common family of either table, and not a truth pair.

## Measure, fixed
- A gene's sequence: its longest curated transcript, taken from a genome with the repeats of
  `genomes/rmsk/hs1.te_simple.bed` hard-masked, so a shared repeat is not an alignment.
- Exact local alignment (Smith-Waterman, EDNAFULL, gap 10 / 1); identity = matches / alignment columns.
- "Above chance": score above the 99th percentile of 1,000 random gene pairs (seed 1) in no truth pair and no relation.
- Identity classes: >= 0.90, 0.80-0.90, 0.70-0.80, 0.60-0.70, < 0.60, no alignment above chance.
- Frame state of a gene, as `ceiling.py causes`: own protein unit (100 amino acids or more) or none (no unit, a
  neighbour's unit, frame inside repeats). Pair classes: both own, one own and one none, neither.

## Decision rule
Bridge target = pairs of either group with one gene holding its own protein and the other none, and identity under
0.80 or no alignment above chance (0.80 is about where the stage stops: 95 % of the pairs nucleotides find on exon
sequences are at 0.78 or above, row 2293).
- 100 target pairs or more: a translated-search test (protein to bare locus) is worth pre-registering; not run here.
- Fewer: a bridge has nothing to find at level A; reported so, and the remaining misses are named by class.
Pairs missed at 0.80 identity or more are not a divergence problem; they are counted and named, not targets.

## My predictions
Target under 100 (rule says NO). Truth group: "neither" and "one none" lead (short proteins, 46 % of the causes in row
2284), most of them with no alignment above chance or under 0.70. Pseudogene group: 200-300 pairs, more than half at
0.80 identity or more (missed for the gates, not for divergence).

## Cost
One core, under half an hour, no node-hours.

## Outcome

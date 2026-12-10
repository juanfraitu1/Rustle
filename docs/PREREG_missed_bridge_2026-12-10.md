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
Run 2026-12-10 (workspace `r2295_missed_bridge`: `table.txt` registered measure, `posthoc.txt`, `*.pairs.tsv`).

### Current state
**Rule: YES, 448 target pairs (100 needed). A translated-search test is worth registering; it was not run here.**
The registered measure has a flaw, found after the run: with gap costs 10 / 1 a local alignment of two long unrelated
transcripts keeps growing, so the chance cut (score 3,397, about 680 matching bases) is set by transcript length and
735 of 825 truth pairs fall under it. The table was therefore repeated POST HOC with gap costs 16 / 4 (chance cut 168);
the rule's answer is the same (318 target pairs). Numbers below: registered measure first, post hoc second.

| group | pairs | at 0.80 identity or more | 0.60-0.80 | under 0.60 | no alignment above chance |
|---|---|---|---|---|---|
| truth pairs missed by both tiers | 825 | 37 / 173 | 32 / 243 | 21 / 64 | 735 / 345 |
| pseudogene and parent in no common family | 353 | 49 / 187 | 49 / 125 | 25 / 17 | 230 / 24 |

Frame state (same in both measures): truth 248 both own protein, 318 one own and one none, 259 neither; pseudogene
170 / 160 / 23. Target (one own, one none, under 0.80 or no alignment): truth 309 / 261, pseudogene 139 / 57.

Read with care:
- "None" in the truth group is mostly a protein under 100 amino acids (row 2284's leading cause), not a broken frame;
  row 2291's relaxed rule for short proteins failed on unrelated pairs in mouse testis. A translated search has to
  beat that, not only find the pair.
- About one pair in five of the truth group and one in two of the pseudogene group is missed at 0.80 identity or
  more (post hoc): those are lost to the stage's gates and the protein rules, not to divergence, and no bridge is
  needed for them.
- Half of the pseudogene pairs (170) have a protein unit on BOTH genes and are still apart: the protein tier's own
  rules, not a missing frame.
- One transcript per gene, level A only (CHM13, sample = reference); a pair's class was not checked gene by gene.

### Predictions
Target under 100: WRONG (448; 318 post hoc). Truth group led by "one none" and "neither" with no or weak alignment:
right (577 of 825; 527 / 306 of them without alignment). Pseudogene group 200-300 pairs: WRONG (353); more than half
at 0.80 or more: WRONG on the registered measure (0.14), right post hoc (0.53).

### Recommendation
Register a translated-search test before building anything: the protein of the gene that has one, aligned to the bare
locus of the other (miniprot), on the 318-448 target pairs of level A as development, with a bar on unrelated pairs
taken from reversed or shuffled proteins, then the thirteen samples. The default stays as it is.

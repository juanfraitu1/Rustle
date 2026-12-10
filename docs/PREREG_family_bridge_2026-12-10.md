# Rows 2299 / 2300: a whole multi-copy family of frameless loci joins a gene family through the translated search

Registered 2026-12-10, before any search of this row ran (user goal 2026-12-10). Follows rows 2295-2297: the bridge
attaches single loci without a protein and skips every locus that sits in a stage family. Script
`bench/denovo_eval/protein_bridge.py` (`famprep`, `famtable`, `famparents`, `famdescribe`, `fverdict`; self-test).
`protein_families.py`, `transcript_proteins.py`, `silent_copies.py`, `graph_compare.py` and the advisor page are not
edited. No gate, seed, aligner for the stage or clustering is varied (closed classes; rows 2227, 2292-2294 read).

## The rule, fixed
- Frameless stage family: a family of the stage's table with two or more loci in which no locus has a transcript
  holding a protein unit. Stage families with any protein are left alone. Single frameless loci keep today's rule.
- Search, as the stage `bridge`: every unit's protein and its reverse, miniprot `-S`, on the transcripts of the
  frameless families' loci, transcript strand, cover 0.35 of the protein. A locus attaches to its best protein
  above the floor; floor = the larger of today's bare-locus floor of that sample and the best reversed score of this
  search (with the stage's fallback: best reversed score at any cover when none reaches the cover).
- The family joins a gene family when at least 2 of its loci attach and at least SHARE of the attached loci point
  to the same gene family (a tie for first place does not join). All rows of the stage family then carry that gene
  family's id; nothing else in the table changes.
- Arms: SHARE 0.50 and 0.80. Candidate, by this rule at level A and nothing else: 0.50 if it joins more families
  there than 0.80 and its unrelated false pairs and largest family are at most 1.10 x the bridge table's; else 0.80.
- Base of every comparison: the bridge table as the stage writes it today (cover 0.35, fallback floor).

## Stated before the run: frameless stage families (tables only, no search)
| sample | stage families | frameless | loci in them |
|---|---|---|---|
| level A | 523 | 57 | 147 |
| a1 | 1,022 | 248 | 756 |
| hg | 370 | 78 | 198 |
| HSA | 1,157 | 208 | 517 |
| wtc1 / wtc2 / wtc3 | 166 / 167 / 194 | 16 / 26 / 25 | 87 / 57 / 60 |
| GGO / or / kb | 467 / 340 / 185 | 33 / 39 / 20 | 79 / 95 / 43 |
| testis / adrenal / cortex / heart | 242 / 127 / 96 / 88 | 53 / 8 / 4 / 9 | 189 / 27 / 10 / 32 |
The goal's figure of 276 frameless loci in stage families at level A counts loci in ANY stage family; 147 of them sit
in families that are frameless as a whole, the other 129 share a family with a protein and are out of scope here.

## Development (row 2299), stated as such
Level A of row 2284. Per arm: families joined, loci added, truth pairs found, unrelated false pairs (row 2290's
count), largest family, joined families in their listed parent's gene family.

## Confirmation (row 2300): the thirteen samples of row 2240, candidate against today's bridge table
- F1 no loss: recall lower on no sample.
- F2 unrelated false pairs <= 1.10 x on every sample.
- F3 largest family <= 1.10 x on every sample.
- F4 (human samples on CHM13): of the joined families with a gene whose listed parent (pseudogene and parent, row
  2021's table) is present in the table, at least 0.70 join that parent's gene family, on every sample with 10 or
  more such families; no such sample = FAILS as not measurable.
- F5: at least 10 families joined on at least seven samples.
- Fallback floor, its own bar (G): today's bridge table (with the fallback) against the two tiers keeps B2
  (unrelated false pairs <= 1.10 x) and B3 (largest family <= 1.10 x) of row 2297 on all thirteen samples.
F1-F5 hold: the rule goes into the stage `bridge` behind its own switch (unset = today's table, byte-identical,
self-test and driver test); default = the user's call. F2 or F3 fails: closed, nothing wired. Only F4 or F5 fails:
reported, bench script only.

## Control
The same rule with the reversed proteins standing in for the real ones and no floor: expected to join no family on
any sample; reported per sample and arm.

## Description
Joined families by size and by the relation classes of row 2021 (new gene pairs: pseudogene and parent, same
source, no listed relation); twenty joined families of a1 read by name (the sample with the most frameless
families); what stays unbridged at level A, counted from row 2284's missed pairs by cause.

## My predictions
Level A: 5-15 families joined at 0.50, 0.80 a few fewer; 0.50 is the candidate. Thirteen samples: F1 HOLDS (rows are
only added to a family), F2 HOLDS, F3 HOLDS, F4 FAILS as not measurable (no sample reaches 10 judged families),
F5 FAILS (ten or more joined on at most three samples: a1, HSA, hg). G HOLDS. Control joins none. Most frameless
stage families are non-coding RNA or repeat-made families with no protein relative, so most do not join.

## Cost
Estimate 0.5 node-hours (the search is seconds per sample; the scorer is the cost); stop and report at 2.

## Limits known before the run
Parent truth exists only for human on CHM13 and only for pseudogenes with a listed parent; a joined family without
one is unjudged. A family moved into a large gene family adds a pair with every member, so recall and unrelated
pairs can move on a few families. The agreement rule needs two attached loci, so a family of two with one
attached locus never joins.

## Outcome

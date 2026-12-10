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
Run 2026-12-10 (workspaces `r2299_family_bridge`, `r2300_family_bridge_confirm`; 0.5 node-hours, as estimated).

### Current state
**Candidate SHARE 0.80 (by the level A rule: 0.50 joins no more families there). F1 HOLDS, F2 HOLDS, F3 HOLDS,
F4 FAILS (not measurable), F5 FAILS (ten families joined on 0 of 13). Bar G HOLDS. Bench script only; nothing is
wired into the stage `bridge`; no default changed.**

Development, level A (57 frameless stage families, 147 loci; floor 205): 7 families have an attached locus, 2 join
at both shares (LCE3D / LCE3E into the LCE1 family; TTTY23 / TTTY23B into FAM197Y). Truth pairs 4,597, unrelated
false pairs 75,795 and largest family 507 are the bridge table's, unchanged. Control joins none.

Confirmation, thirteen samples, SHARE 0.80 against today's bridge table:
| sample | frameless families | with an attached locus | joined | recall | unrelated false pairs | largest family | control joins |
|---|---|---|---|---|---|---|---|
| a1 | 248 | 10 | 2 | 0.855 > 0.855 | 16,899 > 16,899 | 566 > 566 | 1 |
| hg | 78 | 3 | 1 | 0.823 > 0.823 | 7,671 > 7,671 | 492 > 492 | 1 |
| HSA | 208 | 11 | 4 | 0.866 > 0.866 | 20,478 > 20,478 | 636 > 650 | 0 |
| wtc1 | 16 | 5 | 1 | 0.845 > 0.845 | 10,265 > 10,265 | 446 > 446 | 1 |
| wtc2 | 26 | 7 | 3 | 0.869 > 0.869 | 9,159 > 9,159 | 392 > 392 | 0 |
| wtc3 | 25 | 7 | 1 | 0.826 > 0.826 | 8,305 > 8,305 | 437 > 437 | 0 |
| GGO | 33 | 7 | 3 | 0.855 > 0.855 | 11,777 > 11,777 | 543 > 543 | 0 |
| or | 39 | 3 | 1 | 0.764 > 0.764 | 10,623 > 10,623 | 503 > 503 | 0 |
| kb | 20 | 6 | 2 | 0.839 > 0.839 | 8,233 > 8,233 | 464 > 464 | 0 |
| testis | 53 | 11 | 4 | 0.703 > 0.705 | 8,881 > 8,957 | 664 > 664 | 0 |
| adrenal | 8 | 0 | 0 | 0.890 > 0.890 | 37,035 > 37,035 | 392 > 392 | 0 |
| cortex | 4 | 2 | 2 | 0.932 > 0.932 | 45,911 > 45,911 | 444 > 444 | 0 |
| heart | 9 | 4 | 2 | 0.884 > 0.944 | 37,750 > 38,432 | 406 > 409 | 0 |
- F1 (recall lower on none): HOLDS. F2 (unrelated <= 1.10 x): largest 1.018 x (heart). HOLDS. F3 (largest family
  <= 1.10 x): largest 1.022 x (HSA). HOLDS.
- F4: joined families with a listed parent present: 1, 1, 1 (hg, wtc1, wtc2; each in the parent's family), never 10
  on a sample. FAILS as not measurable.
- F5: 26 families joined over the thirteen samples (of 767 frameless), at most 4 on a sample. FAILS.
- SHARE 0.50 (description): the same verdicts; it differs on a1 only (4 joined, 20 loci).
- Bar G, the stage's fallback floor: today's bridge table against the two tiers, unrelated false pairs at most
  1.057 x (testis; heart 1.021 x), largest family at most 1.056 x (HSA). B2 and B3 HOLD on all thirteen.
- Control (reversed proteins, no floor): joins one family on a1, hg and wtc1, none on the other ten and none at
  level A. The expectation "none on any sample" is NOT met: without the floor the agreement of two loci is not
  enough on its own, so the floor carries part of the rule's specificity.

Description (human samples, SHARE 0.50 tables, all joined families read by name; a1 has 4, not twenty):
- By size: 2 loci 9 families, 3-5 loci 2, 6 or more 3; seven of the fourteen hold no annotated gene.
- Right by name: PCDH11X / PCDH11Y into the protocadherins (a1, HSA; 8 older-paralogue pairs each), BNIP3P4 into
  BNIP3 / BNIP3L (hg; pseudogene and parent), RHEBP1 / RHEBP2 into the Ras-like GTPase family of about 100 genes
  (wtc1, wtc2; RHEB is one of them; pseudogene and parent 2 pairs, 190-198 pairs with no listed relation), the
  level A pairs LCE3D / LCE3E and TTTY23 / TTTY23B.
- Not right by name: FGF7P3 into a family of SLC48A1 / ZNF846 (wtc2). Unjudged: IFITM1-3 and the families without
  an annotated gene.
- New gene pairs by relation over the six human samples: no listed relation 395, older paralogue 16, pseudogene and
  parent 6.
- Mouse heart: one family of 3 loci joins the largest gene family (406 loci) and alone moves recall from 0.884 to
  0.944 and unrelated pairs by +682: three loci that belong to that family by the truth but have no protein unit.
  One family, not looked at further.
- Still unbridged at level A after the bridge and this rule: 815 of 5,412 truth pairs. By row 2284's causes: a
  protein under 100 amino acids 367, the locus's protein is a neighbour's 128, under the score floor 119, open frame
  inside repeats 72, similar positions under 50 % 53, cover under 35 % 36, apart after clustering 36, single exon 4.
  The ten pairs the bridge found were all short-protein pairs (DEFA, CCL, KRTAP12, CARD16 / CASP1, SCYGR).
  Pairs alike only on nucleotides (0.60-0.80 identity by exact alignment, row 2295 post hoc): 243, not addressed.

### In plain words
- Can a multi-copy family without proteins be tied to the gene family it came from? Rarely. Of 767 such families on
  the thirteen samples 26 join (3 %); nine in ten have no locus that any protein reaches, because most are
  non-coding RNA or unannotated families with no protein relative.
- How often is the tie right? Where it can be read by name it is mostly right (protocadherin X / Y, BNIP3P4, RHEB
  pseudogenes, LCE3; one wrong of eight judged by name), but only three joined families have a listed parent, so it is not
  measured, and the control joins a family on three samples when the floor is taken away.
- What is still not bridged between nucleotides and protein: proteins under 100 amino acids (the largest class by
  far), loci whose frame is a neighbour's or lies in repeats, pairs with a protein on both genes that the protein
  rules keep apart, and pairs alike only on nucleotides at 60-80 % identity.

### Three sentences for the advisor page (not put on the page by this row)
A translated search places single transcribed loci without a reading frame into their parent's gene family, right
in 19 of 20 judged cases, and is an opt-in stage. Extending it to whole multi-copy families without proteins adds
almost nothing: 26 of 767 such families join on thirteen samples, because most have no protein relative at all.
What separates the nucleotide tier from the protein tier today is mainly proteins shorter than 100 amino acids,
not missing frames.

### Predictions
Level A 5-15 families joined: WRONG (2). Candidate 0.50: WRONG (0.80 by the rule). F1, F2, F3 hold: right. F4 fails
as not measurable: right. F5 fails: right (I allowed up to three samples with ten; none). G holds: right. Control
joins none: WRONG on three samples.

### Recommendation
Leave the family rule in the bench script and do not wire it. Keep the stage `bridge` as it is (its fallback floor
now has its bars). The next question worth a row is the frame call itself (annotated proteins against open frames
of 100 amino acids), since 567 of the 815 unbridged pairs trace to it.

### Item 7, the families read by name: every joined family of the six human samples (added 2026-12-10)
The goal asks for twenty joined families of one human sample. No sample has twenty: the most is 4 (a1, HSA), and the
six human samples together have 14. All 14 are listed; this is every joined family there is, not a selection.
Every joined family of the six human samples (SHARE 0.50; `r2300_family_bridge_confirm/*.f50.describe.tsv`):
| sample | stage family | loci | attached | for the gene family | genes of the stage family | gene family (size; first names) | new gene pairs by relation |
|---|---|---|---|---|---|---|---|
| a1 | MCL103 | 5 | 3 | 2 | (no annotated gene) | 0;  |  |
| a1 | MCL179 | 6 | 5 | 5 | (no annotated gene) | 0;  |  |
| a1 | MCL559 | 2 | 2 | 2 | PCDH11X, PCDH11Y | 4; PCDH1, PCDH20, PCDH7, PCDH9 | paralog_older 8 |
| a1 | MCL76 | 7 | 3 | 2 | (no annotated gene) | 0;  |  |
| hg | MCL342 | 2 | 2 | 2 | BNIP3P4, BNIP3P4 | 2; BNIP3, BNIP3L | pseudogene_of 2; no listed relation 2 |
| HSA | MCL124 | 3 | 3 | 3 | (no annotated gene) | 0;  |  |
| HSA | MCL399 | 2 | 2 | 2 | (no annotated gene) | 0;  |  |
| HSA | MCL665 | 2 | 2 | 2 | PCDH11X, PCDH11Y | 4; PCDH1, PCDH20, PCDH7, PCDH9 | paralog_older 8 |
| HSA | MCL70 | 9 | 2 | 2 | (no annotated gene) | 0;  |  |
| wtc1 | MCL81 | 2 | 2 | 2 | RHEBP1, RHEBP2 | 100; AC034102.1, CDC42, DIRAS1, DNAJC27, GEM, HRAS | no listed relation 198; pseudogene_of 2 |
| wtc2 | MCL138 | 2 | 2 | 2 | (no annotated gene) | 3; RPL39, RPL39P3, ZNF320 |  |
| wtc2 | MCL148 | 2 | 2 | 2 | FGF7P3 | 3; AC078993.1, SLC48A1, ZNF846 | no listed relation 3 |
| wtc2 | MCL82 | 2 | 2 | 2 | RHEBP1, RHEBP2 | 97; CDC42, DIRAS1, GEM, HRAS, IFT27, KRAS | no listed relation 192; pseudogene_of 2 |
| wtc3 | MCL33 | 2 | 2 | 2 | IFITM1, IFITM2, IFITM3 | 0;  |  |
Read by name: right 4 distinct families (PCDH11X / PCDH11Y on a1 and HSA; BNIP3P4 on hg; RHEBP1 / RHEBP2 on wtc1
and wtc2), wrong 1 (FGF7P3 on wtc2), not judgeable 8 (seven with no annotated gene in the stage family, of which six
join a gene family without an annotated gene; IFITM1-3 on wtc3 joins a family without an annotated gene).

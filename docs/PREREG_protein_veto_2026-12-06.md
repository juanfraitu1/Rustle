# Pre-registration, row 2168: the protein tier as a veto inside the stage's families (2026-12-06)

Goal of 2026-12-05, the half still open after rows 2163 to 2167: fewer false members in the stage's (multi-copy)
family without losing members. Written before the run. Workspace `r2168_protein_veto`;
`bench/denovo_eval/protein_tier.py` (new output `OUT.veto.copies.tsv`); proteins and protein families of rows 2164,
2165, 2167 (components, coverage 0.35).

## Rule
Inside one stage family, take the loci that carry a protein. The protein family holding most of them is the
family's own. A locus whose protein lies in ANOTHER protein family leaves the stage family (loci leaving for the
same protein family stay together). Loci without a protein, and families where fewer than two loci carry one, are
untouched. So DNA alignment proposes the family and the proteins can only remove a member, never add one.
This is not one of the closed levers: it is no gate or edge relaxation, no identity or share threshold, no other
clustering; the only numbers are those of Yoo's rule, already fixed.

## What I have seen (disclosure)
The table "both" of rows 2164 / 2165 (loci in one stage family AND one protein family; it drops every locus without
a protein, so it is a different table): on A119b its pairs unrelated by any source were 17 of 974 against 111 of
1,633 for the stage. That is the hint behind this row. The veto table itself has not been computed.

## Claims (five human samples: A119b, HG002, WTC11 r1 to r3; `pairscore.py`, the usual simiiform level; a claim holds on at least 4 of 5)
- P1 precision rises by at least 0.03.
- P2 recall falls by at most 0.01.
- P3 the share of predicted pairs related by no source (false minus related, over predicted) falls to at most 0.75
  of the stage's.
Reported: the ape level; gorillas OR6737 and KB3781; loci removed per sample; the same with MCL protein families.

## Predicted
P2 holds. P3 holds. P1 fails narrowly: few loci carry a protein (a fifth to a third), so the veto can touch only a
minority of pairs; I expect +0.01 to +0.03.

## Reading
P1 to P3 hold: the veto is proposed to the user as the stage's opt-in second step where proteins exist (it needs the
`proteins` stage, so it is annotation-assisted). P2 fails: the veto removes real members and is not used. P1 fails
with P2 and P3 holding: correct but too small to matter; recorded, not proposed.

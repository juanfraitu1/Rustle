# Pre-registration, row 2165: the two-tier family on samples row 2164 did not see (2026-12-06)

Goal of 2026-12-05. Written before the run. Workspace `r2165_two_tier_heldout`; same scripts and settings as row
2164, on WTC11 r2 and r3 (judged) and gorilla OR6737 (reported; its truth is weaker).

## What row 2164 left open
The protein families recalled old paralogues the stage misses (G1), but the precision bar (G2) was written against
the Eutheria-level truth, while the tier's largest family is the zinc-finger genes, related through older nodes and
one HGNC group: of the pairs outside that truth all but 0.005 were related by another source. That figure was read
after the fact on the three samples of row 2164, so it is not a result. This row registers it on unseen samples.

## Definition (unchanged from row 2164)
Multi-copy gene family = the stage's family. Gene family = the protein family (Yoo's blastp rule, components).
A locus pair is "in one family at either tier" when either joins it.

## Claims (WTC11 r2 and r3; a claim holds when it holds on both)
- K1 (the protein tier's pairs are relatives). At least 0.95 of the protein families' gene pairs are related by a
  truth source: a Compara paralogue pair at any level, one HGNC gene group, or one symbol
  (`pairscore.py`: hit + of_which_related over pred_pairs).
- K2 (more members recalled). Recall at the wide level (Eutheria) of "either tier" is at least the stage's + 0.20.
- K3 (old relatives). Recall of pairs dated Simiiformes to Eutheria by the protein families is at least the
  stage's + 0.30.
- K4 (the stage is the recent tier). At the ape level the stage's recall is at least the protein families' + 0.20.
Reported: the same on OR6737; family size distribution of the protein tier; the stage's own share of related pairs.

## Predicted
K1, K2, K3 hold on both. K4 holds on both (0.68 against 0.32 on r1).

## Reading
All four hold: the two tiers are proposed to the user as the definition, with the measured division of labour
(stage = copies made in the apes and catarrhines; protein tier = older relatives). K1 fails: the protein tier needs
a clustering that does not chain before it can be called a gene family.

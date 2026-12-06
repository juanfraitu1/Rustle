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

## Result (2026-12-06, job 4553271, `r2165_two_tier_heldout/*.{ape,old,wide}.txt`)

| claim | WTC11 r2 | WTC11 r3 | result | gorilla OR6737 (reported) |
|---|---|---|---|---|
| K1 protein-family pairs related by a truth source (bar 0.95) | 18,719 / 18,959 (0.987) | 37,128 / 37,251 (0.997) | HOLDS | 0.994 |
| K2 wide recall, stage -> either tier (bar +0.20) | 0.250 -> 0.476 | 0.243 -> 0.579 | HOLDS | 0.266 -> 0.573 |
| K3 recall of pairs dated Simiiformes to Eutheria, stage -> protein (bar +0.30) | 0.053 -> 0.243 (+0.190) | 0.041 -> 0.406 | FAILS on r2 | 0.069 -> 0.385 |
| K4 ape-level recall, stage v protein (bar +0.20) | 0.677 v 0.265 | 0.749 v 0.305 | HOLDS | 0.882 v 0.428 |

Three of four hold; K3 misses its bar on the thinner replicate (the gain is real on both, four- to tenfold, but
0.19 is under the registered 0.30). By the registered reading the two tiers are NOT proposed on this row alone.
What stands on unseen samples: the protein tier's pairs are relatives (K1), the stage is the tier of recent copies
(K4), and either tier together recalls about twice the members at the wide level (K2).
What does not: the protein tier is one family of 190 (r2) and 270 (r3) units for most of its pairs (corrected 2026-12-06: 339 to 345 was the gorilla), and its precision against
the Eutheria-level truth is 0.007. "Related" in K1 includes one HGNC group, which is how the zinc-finger genes
count; whether such a group is a family or a set of domain sharers is the question of row 2166 (user, 2026-12-06).
My predictions: K1, K2, K4 right; K3 wrong on one sample.

## User ruling (2026-12-06, question dialog)
**The two tiers are adopted as the family definition**, with the failed bar K3 on WTC11 r2 stated:
- **multi-copy gene family** = the stage's family (all-against-all of locus DNA; copies made in the apes and
  catarrhines);
- **gene family** = loci joined by a stage family or by a protein family (protein all-against-all of the assembled
  transcripts, Yoo's rule; old relatives).
Limits to state with it: the protein tier needs the `proteins` stage and takes reading frames from the annotation
where a gene overlaps; its pair count is dominated by one zinc-finger family and is not a count of duplications
(rows 2166, 2167). No code default changes: the tiers are the outputs of the stages `families` and `proteins`.
On false pairs the user chose to keep trying (row 2169).

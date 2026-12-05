# PREREG row 2149: does the pair score need a naming change? (2026-12-05)

User: "decide if we need a scoring change". Section E of `docs/GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md`: eight
stranger partner genes are a family copy lying inside or beside a coding gene, and the scorer names the copy after
that coding gene. Read in the code before writing this: `famtruth.map_copy` prefers a protein-coding gene over any
other ON PURPOSE (PREREG DENOVOFAM Amendment 1: DAZ2, GOLGA8Q, SPDYE15 were lost to overlapping non-coding models).
Written before any variant is scored. `bench/o2_truth/aligned_naming.py` at the commit of this document; workspace
`r2149_aligned_naming`; five human samples.

## Variants (frozen; header of the script)
`base` = pairscore's naming (must reproduce 235 / 67 / 52 / 56 / 50 false and 1779 / 694 / 108 / 139 / 123 true).
`aligned` = the same rule on the copy's exons cut to the part of its locus that aligns to other family members.
`aligned_max` = as aligned, without coding-first (the gene with most shared bases).

## Decision rule (frozen)
A naming change is RECOMMENDED to the user only if a variant, on A119b, removes at least half of the 235 - 151 = 84
stranger-partner false pairs' worth (>= 42 false pairs removed) AND on every one of the five samples loses at most
1% of the true pairs. Otherwise: no scoring change; the partner genes are stated as a known class.

## Predictions
- `aligned`: removes fewer than 10 false pairs on A119b (the pseudogene lies inside the coding gene's exons, so the
  coding gene still wins); loses almost no true pair. Does not meet the rule.
- `aligned_max`: removes more than 42 on A119b but loses more than 1% of the true pairs on at least one sample
  (the cases the coding-first rule was made for). Does not meet the rule.
So the predicted decision is: no scoring change.

## Limits stated beforehand
Two variants only. The score is the user's measuring stick: whatever the outcome, adopting a variant is the user's
call and every earlier number would have to be recomputed. Human only.

## Result (2026-12-05): no variant meets the decision rule -> NO scoring change recommended
`base` reproduces pairscore on all five samples. Table: `docs/partner_genes/aligned_naming_2026-12-05.tsv`.

| sample | base P | aligned: false removed / added, true lost, P | aligned_max: false removed / added, true lost, P |
|---|---|---|---|
| A119b | 0.883 | 8 / 3, 0, 0.886 | 63 / 3, 5, 0.910 |
| HG002 | 0.912 | 6 / 2, 1 (1 gained), 0.917 | 15 / 1, 2 (1 gained), 0.929 |
| WTC11 r1 | 0.675 | 15 / 3, 0, 0.730 | 17 / 3, 2 of 108, 0.736 |
| WTC11 r2 | 0.713 | 17 / 3, 0, 0.768 | 20 / 3, 16 of 139, 0.759 |
| WTC11 r3 | 0.711 | 8 / 1, 0, 0.741 | 8 / 1, 0, 0.741 |

- `aligned` removes 8 false pairs on A119b (rule: >= 42): not met. Predicted (fewer than 10): right.
- `aligned_max` removes 63 on A119b but loses 1.9% and 11.5% of the true pairs on WTC11 r1 and r2 (rule: <= 1%):
  not met. Predicted: right. The coding-first rule of the scorer is doing its job.
- **Not predicted:** `aligned` raises precision on WTC11 by 0.03 to 0.055 with no true pair lost (15 / 17 / 8 false
  pairs removed). That is outside the decision rule (which was about the A119b partner genes) and was not asked;
  it is recorded, not adopted. If wanted it needs its own row with gorilla as the unseen sample.

# Row 2312: one-read score refitted on stored statistics (2026-12-10)

User 2026-12-10: "lets preregister and try the candidate analysis".
Background (row 2276): the one-read score (model r1899) takes mean, sd and deciles of every feature from the sample's
own one-read chains, so the same chain scores lower when the seeding pool adds chains; default seeding keeps 0.67 to
0.94 of what primary only keeps. With the r1899 weights on stored statistics the score was pool-independent but
failed two of three bars (weights not fitted for it; primate statistics only).

## Candidate (fixed before the run)

Model `oneread_r2312.json`: the 23 features and decile design of r1899, but mean, sd, deciles (and those of the
shortest intron) are pooled over the fit samples and stored (`chain_rules.design_frozen`), and the weights are
refitted on that design (`chain_rules.fit`). A chain's score then depends on its own features only.
- Fit samples (at most 20,000 one-read chains each, seed 0, label = intron chain in the annotation): A119b, OR6737,
  PTR_mm, PPA_mm, PPY_mm, PAB_mm (primary-only arm of the page, round 6), mouse ES, mouse cortex (today's defaults).
- Cut: the smallest cut on the grid 0.05, 0.10, ... 0.95 at which, on every fit sample, the final GTF with the new
  one-read set (chains passing rule S3b with score >= cut, in place of today's set) is not more than 0.001 below
  today's final-GTF precision. Chosen by the script on the fit samples before any test sample is scored.

## Test (samples not in the fit)

HG002, GGO_KB3781, PTR_AG18354, PPA_PR00251, PPY_AG05252, PAB_AG06213 (page, round 6), mouse heart, adrenal, testis
(all three carry SIRV). Final GTF with the new one-read set against today's final GTF. Note: the six page samples
were already seen with the unrefitted weights in row 2276; they are unseen for this model and cut.
- G1 default seeding keeps >= 0.95 of the primary-only arm's one-read count on each of the six page samples.
- G2 final-GTF precision not lower than today's by more than 0.002 on each of the nine.
- G3 exact annotated chains in the final GTF not fewer than today's on each of the nine.
- G4 no wrong SIRV chain added on heart, adrenal, testis.
Predictions: G1 holds. G4 holds. G3 holds on at least seven of nine (HG002 gains most). G2 holds on the primates and
is at risk on mouse heart and adrenal (final precision 0.60, where one-read chains at 0.3 to 0.4 cost most); I expect
one of the two to fail.
A default change is the user's call after the outcome; the model is not wired into the driver by this row.

## Outcome (2026-12-10, job 4595483; `r2312_oneread_stored_stats/`)

Fit: 160,000 one-read chains of 8 samples, 7,715 annotated. Cut by the rule: 0.25 (worst fit-sample precision change
-0.0020 at 0.20, -0.0003 at 0.25).

Test samples, final GTF today -> with the refitted score at 0.25 (page samples: primary-only arm):

| sample | annotated change | precision change | one-read kept today -> new | default seeding / primary only | SIRV |
|---|---|---|---|---|---|
| HG002 | +19 | +0.0000 | 5 -> 65 | 1.000 | - |
| GGO_KB3781 | -24 | +0.0002 | 165 -> 84 | 1.000 | - |
| PTR_AG18354 | -29 | +0.0000 | 182 -> 109 | 1.009 | - |
| PPA_PR00251 | -220 | -0.0007 | 862 -> 238 | 1.000 | - |
| PPY_AG05252 | -4 | +0.0000 | 151 -> 140 | 1.000 | - |
| PAB_AG06213 | -41 | +0.0002 | 229 -> 107 | 1.000 | - |
| mouse heart | -17 | +0.0017 | 186 -> 99 | - | 50 / 50 unchanged |
| mouse adrenal | -19 | +0.0013 | 214 -> 131 | - | 53 / 54 unchanged |
| mouse testis | -89 | +0.0011 | 436 -> 108 | - | 46 / 46 unchanged |

- G1 HOLDS (0.987 to 1.009 on all twelve page samples): the score is pool-independent.
- G2 HOLDS (worst -0.0007, PPA_PR00251; the mouse libraries gain precision).
- G3 FAILS on eight of nine (only HG002 has more annotated chains; PPY_AG05252 +9 in the default-seeding arm).
- G4 HOLDS.
Predictions: G1 and G4 right. G3 wrong (expected at least seven of nine to hold). G2 wrong in direction (expected a
mouse library to fail; they gain, because the cut rule landed on a stricter score than today's).
Not adoptable: at its registered cut the model keeps about half of today's one-read models and loses annotated chains.

Post hoc, NOT a test (`posthoc.py`): no other cut repairs it. At 0.20 the test samples gain annotated chains on seven
of nine (+30 to +86; PPA_PR00251 -103, testis -36) at -0.0012 or better, but mouse cortex (fit) is at -0.0020. At 0.15
every primate sample gains (+82 to +248) at -0.0000 or better, and mouse heart / adrenal lose 0.0056 / 0.0057. The
primate-against-mouse tension of rows 2250 and 2268 is the same with stored statistics: the cut that is free on the
primates costs on the mouse tissues whose final GTF is at 0.60.

## Addendum before the look: is there a sample quantity that stands in for the final GTF's precision? (step 0)

The post hoc table says the free cut differs by sample with the final GTF's precision P (primates 0.23 to 0.43, mouse
heart / adrenal 0.60), which is unknown without an annotation. Look, descriptive, 17 samples (12 page samples'
primary-only arm, 5 mouse libraries): P against quantities available without an annotation: one-read chains per final
chain, median reads of a final transcript, share of final transcripts with <= 2 reads, mean stored-statistics score of
the rule-passing one-read chains. If one has |Spearman| >= 0.8 with P, a cut as a function of it becomes a candidate
with a test on datasets outside these 17; if none, the sample-dependent cut is closed.
Prediction: none reaches 0.8 (P depends on the annotation's completeness for the species as much as on the sample).

Outcome of the look (`r2312_oneread_stored_stats/proxy.py`, 17 samples), Spearman against the final GTF's precision:
one-read chains per final chain -0.71, mean score of the rule-passing one-read chains +0.64, mean score of all one-read
chains +0.59, median reads of a final transcript +0.35, share of final transcripts with <= 2 reads -0.29. None reaches
0.8; prediction right. The sample-dependent cut is CLOSED by the criterion written above.

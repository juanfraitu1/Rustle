# Row 2223: the family graph expanded with substitution matrices and a position-specific matrix (2026-12-08)

User goal (2026-12-08): "expand variation graphs with blosum, pam or grantham matrices or pssm to allow for fully
defining gene families and multi-copy gene families".

## What is already known (not repeated here)
- Two tiers are the family definition (user 2026-12-06): multi-copy family = the stage's DNA family; gene family =
  stage family or protein family.
- As the pairwise RULE, other matrices do not help (row 2196: BLOSUM45, PAM250, BLOSUM62 positives; fixed units, row 2201).
- Reading outside proteins against the family graph by "any member carries the residue" (rows 2198 / 2200) gains old
  pairs (+0.040 / +0.034) but the related share falls to 0.89-0.90: fails on specificity.
- Not tested before: a position-specific matrix (log-odds, sequence weights, pseudocounts) with a decoy score floor;
  Grantham's distance in any form; the matrices as a measure INSIDE the graph that separates recent copies from old
  relatives.

## The object
`bench/pan_graph/matrix_graph.py` (self-test passes; its local alignment equals parasail's score on a one-member
profile). Per protein family of 2-80 units the protein graph of row 2195 (members aligned by partial order
alignment; node = residue in a column; member = path), expanded:
- per column: four score rows over the 20 residues: `pssm` (2 log2 of weighted member frequency with BLOSUM62
  pseudocounts over background), `b62`, `pam` (weighted mean BLOSUM62 / PAM250 score of the members against the
  residue), `gra` (the same with 4 - Grantham / 20; my scaling);
- per bubble (two residues in a column): BLOSUM62, PAM250, Grantham distance.
Grantham's distance is computed from his three properties and formula (no table on the cluster; within 1 of print).

## Inputs (seen samples; nothing is tuned on them except what is stated)
Isoform-only protein layer on the fixed units (arm O' of row 2201): `r2199_singleton_units/{wtc2,wtc3,or}.o.pf.*`,
`r2195_isoform_protein_layer/T.o.gtf`, stage tables `r2104_family_transfer/T/x.*`. WTC11 r2 and r3 judge; gorilla
OR6737 is description. Scoring as row 2196: `protein_tier.py` + `pairscore.py`, old = Simiiformes to Eutheria,
recent = Homo sapiens to Hominoidea.

## Part 1: gene family (old relatives) by the expanded graph
An outside protein with any exact alignment to a member (score >= 112) is aligned to the family's column scores by
exact local alignment (gap 11 / 1; PAM250 14 / 2), and reversed as its decoy. It joins when its score is >= the
score 1 in 1,000 decoys reach (per arm, per sample) and the alignment spans >= 0.35 of the longer of the protein and
the profile. Four arms: pssm, b62, pam, gra. Base = O'.
- **R (per arm): old-pair recall >= O' + 0.03 with >= 0.95 of the arm's pairs related, on both replicates** (the bar
  of rows 2198 / 2200).
Description: the same with the floor at 1 in 10,000 decoys.

## Part 2: multi-copy family (recent copies) inside the same graph
Per pair of members of one graph, over shared columns (>= 30): identity, mean BLOSUM62, mean PAM250, mean Grantham
distance, share of radical changes (Grantham > 100) among differing columns. Truth pairs whose two genes are in one
graph: recent v older.
- **T: one of the four matrix measures separates recent from older pairs with an area under the curve >= identity's
  + 0.02 on both replicates.**
- **D (one graph defines both): members joined inside their graph when the best measure passes a cut (the measure
  and cut = best Youden point on WTC11 r2) give, on WTC11 r3, pair recall at the ape level >= the stage's - 0.02 AND
  precision >= the stage's - 0.02.** If T fails the measure is identity.

## Verdict rule
R holds for an arm -> that arm is a candidate for the gene-family step (default is the user's call). D holds -> the
expanded graph alone gives both tiers. Otherwise the two tiers stay as they are and the expansion is kept as a
description of the graph (bubble table), nothing wired.

## My predictions
R: pssm meets the recall bar and misses the related share (as the node rule did), b62 / pam / gra the same or
worse; so R fails for all four. T fails (identity already orders pairs by age; the matrices add little). D fails on
recall (the protein rule holds fewer recent pairs than the stage, row 2201).

## Limits
Families over 80 units (two per sample, zinc fingers) get no graph; candidates are only proteins that already have
an exact alignment to a member (the class "score under 112" stays missed); the samples are seen; "related" is the
scorer's (Compara any level, HGNC group, symbol); Part 2 sees only coding copies (the stage also holds non-coding
ones); recent truth pairs are few (155 on WTC11 r2).

## Amendment 1 (2026-12-08, AFTER the first tables were seen; description only, judges nothing)
The pooled decoy floor is a raw score, and raw scores grow with protein length: one floor for all proteins is too low
for long ones and too high for short ones. Described as well: the floor = k times the protein's OWN decoy score,
k = 2, 3, 5, 8 (same alignments, same cover rule).

## Outcome (run 2026-12-08; jobs 4576442-4576444, 4576679; about 1 node-hour; first submission failed on my job script)
**R FAILS for all four arms, T FAILS, D FAILS. The two tiers stay as they are; nothing is wired.** Predictions: all
three right (R: I expected the recall bar to be met; it is not, +0.029 at best).

R, old-pair recall / related share (bar: recall >= O' + 0.03, related >= 0.95, both replicates):

| arm | WTC11 r2 | WTC11 r3 | gorilla OR6737 (description) |
|---|---|---|---|
| O' (pairwise rule) | 0.709 / 0.980 | 0.702 / 0.973 | 0.570 / 0.932 |
| pssm | 0.738 / 0.847 | 0.720 / 0.964 | 0.654 / 0.868 |
| b62 | 0.730 / 0.836 | 0.720 / 0.960 | 0.649 / 0.869 |
| pam | 0.720 / 0.795 | 0.720 / 0.941 | 0.639 / 0.785 |
| gra | 0.720 / 0.937 | 0.709 / 0.894 | 0.570 / 0.917 |
| floor 1 in 10,000: pssm / b62 / pam / gra recall | 0.714 / 0.714 / 0.709 / 0.714 | 0.702 all | 0.570 all |

Joined proteins at the registered floor: 592-3,877 (r2), 691-2,489 (r3) of 76,408 / 100,119 read against a profile.
Amendment 1 (floor = k times the protein's own decoy score; description): worse, not better. At k = 2 recall reaches
0.78-0.80 with 0.11-0.54 related; at k = 8 the pssm keeps +0.013 / +0.020 recall at 0.65 related; only Grantham at
k = 8 keeps the related share (0.977 / 0.963) and then gains nothing. So the failure is not my floor: whatever the
matrix, the proteins that score well against a family's columns and fail the pairwise rule are mostly unrelated
(shared domains), and each one joined pulls its whole family in.

T, area under the curve, recent v older truth pairs inside one graph (74 v 35 on r2, 102 v 43 on r3, 118 v 89 gorilla):

| measure | WTC11 r2 | WTC11 r3 | gorilla |
|---|---|---|---|
| identity | 0.910 | 0.812 | 0.894 |
| mean BLOSUM62 | 0.884 | 0.801 | 0.882 |
| mean PAM250 | 0.827 | 0.759 | 0.828 |
| Grantham distance | 0.893 | 0.785 | 0.882 |
| radical share (Grantham > 100) | 0.456 | 0.356 | 0.448 |

Identity is the best on all three; the radical share carries no age signal.

D, members joined inside their graph at identity >= 0.9298 (the cut from r2), ape-level precision / recall:

| table | WTC11 r2 (cut set here) | WTC11 r3 (judged) | gorilla |
|---|---|---|---|
| stage (multi-copy family) | 0.538 / 0.677 | 0.595 / 0.749 | 0.162 / 0.882 |
| cut inside the protein graph | 0.387 / 0.465 | 0.363 / 0.467 | 0.135 / 0.539 |

Fails on both: recall 0.28 and precision 0.23 under the stage on r3. The protein graph holds 74 of 155 / 102 of 167
recent truth pairs at all; the DNA stage is the better definition of the multi-copy family.

What exists after this row: `matrix_graph.py expand` writes, per protein family, the graph with its column scores
(`.pssm.tsv`) and the BLOSUM62 / PAM250 / Grantham value of every bubble (`.bubbles.tsv`; 219,850 / 267,779 /
312,894 residue pairs on the three samples). It is a description of the graph, usable to label a change inside a
family; it does not define either tier better than what we have.
Not done: families over 80 units; proteins with no exact alignment to any member; the scores on the DNA family
graphs (the codon graph of row 2195 gives the bridge, not used here); a sample not seen before.

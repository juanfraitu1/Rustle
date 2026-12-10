# Row 2229: a size limit on gene families, by splitting (2026-12-08)

User, 2026-12-08: "could we make a max family size to avoid artificial mega families? I think no family should be
bigger than 100 members"; then "lets test the split rule".

Step 0 (description, `r2227_joined_graph_unseen/cap/`): dissolving every family above 100 members costs the stage
nothing (no coding pair changes on seven samples) but takes the union gene table's wide recall from 0.72-0.83 to
0.31-0.48: the giant protein family holds the real zinc fingers (125-427 truth pairs) chained to open frames of
repeat copies.

## The rule (fixed before the run)
`PF_MAX=100` in `bench/pan_graph/protein_families.py` (opt-in, default off): a protein family above 100 units is
re-clustered with the identity floor raised by 5 points (55, 60, ...), again inside every piece still above 100,
until no piece is larger or the floor reaches 100. Nothing else changes; the union table is rebuilt by
`protein_tier.py` as before (isoform-only layer of row 2201, exact Smith-Waterman).

## Samples
Seen in step 0: WTC11 r1 / r2 / r3, A119b, HG002, gorilla OR6737 and KB3781. Not seen for this question: human testis
(HSA), gorilla testis (GGO), mouse testis. Score: `pairscore.py --level eutheria` (mouse: the wide level of row 2201).

## Claims
- **S1 (the real families survive): wide recall of the split union table >= the unsplit table's - 0.05, in at least
  8 of 10 samples and in all three unseen ones.**
- **S2 (the chain goes): predicted pairs at most half of the unsplit table's, in at least 8 of 10 samples.**
- **S3: no protein family above 100 units in any sample.**
Description: `PF_MAX=50`; the default level; which named families lose pairs; the pieces of each split family.

## Verdict rule
S1, S2, S3 hold -> candidate default for the protein tier (the user's call). S1 fails -> a size limit cannot
separate the real large families from the chain; report what does.

## My predictions
S2 and S3 hold. S1 fails: zinc fingers are tied at 50-60 identity, repeat open frames at 90 and more, so a rising
identity bar cuts the real family before the artificial one.

## Limits
The truth lists few zinc-finger pairs, so recall weighs that family by what Compara happens to hold. A real family
above 100 expressed members is split by construction. Identical proteins above 100 would stay one piece.

## Outcome (run 2026-12-08, job 4576881, 87 s for ten samples)
| sample | wide recall, unsplit | split at 100 | predicted pairs, unsplit | split at 100 | largest protein family after |
|---|---|---|---|---|---|
| WTC11 r1 | 0.803 | 0.672 | 70,871 | 9,621 | 96 |
| WTC11 r2 | 0.798 | 0.679 | 50,434 | 5,500 | 103 |
| WTC11 r3 | 0.782 | 0.671 | 67,537 | 8,862 | 96 |
| A119b | 0.804 | 0.772 | 570,302 | 10,846 | 221 |
| HG002 | 0.799 | 0.686 | 393,864 | 5,378 | 217 |
| gorilla OR6737 | 0.715 | 0.631 | 77,307 | 7,720 | 73 |
| gorilla KB3781 | 0.829 | 0.666 | 72,410 | 6,144 | 94 |
| human testis (unseen) | 0.816 | 0.789 | 657,409 | 14,988 | 100 |
| gorilla testis (unseen) | 0.832 | 0.783 | 87,674 | 10,697 | 87 |
| mouse testis (unseen) | 0.683 | 0.513 | 19,710 | 16,719 | 123 |

- **S1 FAILS**: within 0.05 in 3 of 10 samples (A119b, human testis, gorilla testis); 2 of the 3 unseen. Predicted.
- **S2 HOLDS**: pairs at most half in 9 of 10 (7 to 73 times fewer in human and gorilla); not in mouse. Predicted.
- **S3 FAILS**: a family above 100 stays in WTC11 r2 (103), A119b (221), HG002 (217), mouse testis (123): members
  the rising bar never separates (identity 100, the limit named above). Predicted to hold: wrong.
What is lost (human, gorilla): zinc-finger pairs only, 50-70 of 125-430 per sample, plus the 12-20 pairs that tie
zinc fingers to unnamed genes. At the default level recall moves by 0.00-0.02. Mouse testis loses 1,704 of 6,353
pairs among the Gm genes and nearly all Slx / Sly / Ssty / Xlr pairs: real families above 100 expressed members,
which the rule splits by construction.
`PF_MAX=50` (description): same recall as 100 in seven samples, 0.05 lower on A119b and human testis, 0.08 on mouse.
Verdict by the registered rule: not a candidate. The trade it offers (the user's call): in human and gorilla 7-73
times fewer predicted pairs for 0.03-0.16 wide recall, all of it zinc fingers; in mouse testis it breaks the real
X / Y families. `PF_MAX` stays opt-in, default off.

## Amendment 1 (2026-12-08, before its run): what no bar separates is dissolved
User, after the outcome: "the protein tier should be opt in, and we should try as much as possible to dissolve the
big families" (read as: `PF_MAX` stays opt-in; the limit should be strict). Change: a piece still above the limit at
identity 100 becomes single units. Found first, from the stage tables: the families that stayed whole are the
ribosomal DNA arrays (single-exon members on the short arms of chr13 / 14 / 15 / 21 / 22, 104-221 per family) and, in
mouse testis, chrY families (136 and 105 members). Both are stage families, so the union table still holds them.
- **S3': no protein family above 100 in any of the ten samples.**
- **S1'': wide recall of the union table within 0.01 of the split table of the first run, all ten samples.**
Prediction: both hold; the scores do not move, because the stage keeps those families.

## Outcome of Amendment 1 (job 4577046; first run kept in `first/`)
**S3' HOLDS**: largest protein family 65-100 in all ten samples. **S1'' HOLDS**: the split table is identical in
nine samples; mouse testis 0.513 -> 0.503 (120 pairs fewer, all true: a protein family of 123 that the stage does
not hold as one family). Prediction right except for mouse.
Stage families above 100 are ribosomal DNA arrays (human) and chrY families (mouse testis): real, not capped.

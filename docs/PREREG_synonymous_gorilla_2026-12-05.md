# PREREG row 2142: the synonymous-difference arm on two gorilla runs (2026-12-05)

User: "let's do 2 and 3" (2 = one more held-out test of row 2135 before SYN is used as an age column). Row 2135
held on WTC11 r3 / r2, the cell line of one development sample. Here: OR6737 and KB3781 (gorilla; stage runs of row
2104, exon sequences and alignments of row 2137 in `r2137_member_share_gorilla/`), never used for SYN. Written
before any SYN value or seed-free family of a gorilla exists. Workspace `r2142_synonymous_gorilla`.

## Frozen
Row 2135's arms and cut, unchanged: B = exon components; G = B with locus coverage >= 0.30; GS = G with a spliced
edge also kept when SYN <= 0.05 (`exon_families.py families PREFIX SPANS.paf 0.30 9 /dev/null SYN.pairs`).
`synonymous_pairs.py` reads the edges table directly (no pair classes on gorilla; one small change to the script,
at the commit of this document). Scored with `pairscore.py --species gorilla`, default level.

## Claims (both samples)
- **S2:** GS pair recall >= G + 0.05 and members placed > G's. Predicted: holds.
- **S3:** GS precision >= G - 0.10. Predicted: holds.
- **S5 (new, for a thin truth):** share of B's true pairs that GS keeps, minus share of B's false pairs that GS
  keeps, >= 0.15 (WTC11 r3: 0.72 - 0.20). Predicted: holds.
- S1 of row 2135 (GS precision >= B + 0.15) is REPORTED, not in the headline: the gorilla truth is thin (stage
  precision 0.28, row 2104), so an absolute precision step is not expected. Predicted: fails.
Headline = S2 and S3 and S5. The AUC claim S0 cannot be judged (no same / older classes for gorilla pairs).

## Limits stated beforehand
No repeat mask file for the gorilla genome: exon sequences (row 2137) and locus spans are unmasked, the human runs
masked repeats, so locus coverage runs higher and the gate G is looser than in row 2135. Truth = gorilla Compara
through the id map of row 1611, thin. If the headline holds, SYN may be offered as a descriptive age column; it
becomes no rule and no default.

## Result (2026-12-05): S3 HOLDS; S2 FAILS on both, S5 FAILS on KB3781 by 0.001 (I predicted both to hold: wrong); headline FAILS
| | OR6737 | KB3781 |
|---|---|---|
| B precision / recall, members | 0.178 / 0.525, 225 | 0.221 / 0.667, 110 |
| G | 0.240 / 0.389, 172 | 0.281 / 0.440, 83 |
| GS | 0.220 / 0.423, 190 | 0.265 / 0.468, 91 |
| stage | 0.276 / 0.520 | 0.281 / 0.440 |
| S2 recall GS - G (>= 0.05), members | +0.034, +18 | +0.028, +8 |
| S3 precision GS - G (>= -0.10) | -0.020 | -0.016 |
| S5 true kept - false kept (>= 0.15) | 0.805 - 0.619 = 0.186 | 0.701 - 0.552 = 0.149 |
| S1 precision GS - B (reported) | +0.042 | +0.044 |

The direction is the same as in row 2135 (GS between G and B, more members than G at a small precision cost) but
the size is about a third: recall +0.03 against +0.09 to +0.13 on WTC11. SYN <= 0.05 keeps 1,189 of 1,846 and 568
of 910 exon links here: most gorilla exon links are young by this measure, so the cut separates little.
Stated limits apply (no repeat mask: the gate G is looser; thin truth), but the claims were set knowing them.
Consequence: by the registration, SYN is NOT offered as an age column. Row 2135 stands as a result on WTC11 only;
it does not transfer to gorilla at the registered size. Do not tune the cut per species.

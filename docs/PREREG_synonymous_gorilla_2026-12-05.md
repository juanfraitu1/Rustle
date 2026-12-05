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

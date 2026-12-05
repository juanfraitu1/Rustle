# PREREG row 2137: the corrected member-share filter on two gorilla runs (2026-12-05)

After row 2136 (`docs/PREREG_member_share_2026-12-05.md`): the variant "a member with no exon alignment to any
other member is not judged" was only seen on five human samples already used. Frozen as `member_share.py` stands at
the commit of this document (cut 0.5, unaligned members kept). Written before any gorilla file of this row exists.
Samples: OR6737 and KB3781, the stage tables of row 2104 (`r2104_family_transfer/{or,kb}/x`), gorilla truth
(`pairscore.py --species gorilla`), workspace `r2137_member_share_gorilla`. Never used for either row.

Claims, both samples must hold:
- **G1:** false pairs <= 0.85 x the stage's. Predicted: holds.
- **G2:** precision >= stage + 0.02. Predicted: holds on one, uncertain on the other.
- **G3:** recall >= stage - 0.05. Predicted: holds.
Headline = G1 and G2 and G3.

Limits stated beforehand: the gorilla truth is thin (stage precision 0.28 there, row 2104; most "false" pairs are
unjudged relatives), so a small precision move is expected even if the filter works. No repeat mask file exists for
the gorilla genome, so the exon sequences are prepared without one (the human runs masked repeats): more exon
alignments, fewer unaligned members. Nothing becomes a default.

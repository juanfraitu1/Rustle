# PREREG row 2136: a member against its whole family (own exon share) (2026-12-05)

User /goal: better family definition by graph-to-graph comparison, fewer false positives. Written before the
held-out samples are run. `bench/o2_truth/member_share.py` at the commit of this document; workspace
`r2136_member_share`. A post-filter on the default stage's `fam.copies.tsv`; the stage is not touched.

## Why
Row 2135's addendum: the stage's false pairs concentrate on one gene per family (182 of 249 on A119b), a long
partner gene beside a real family (PKD1 in NPIP, USP6 in TBC1D3). The stage's exon-sharing rule is pairwise and
asks half of the exons of the locus with FEWER exons, so the long partner passes through small neighbours.
**Rule:** an exon of a spliced member is shared when half of it aligns to ANY other member of its family (row
2035's exon alignment); own share = shared exons / exons; a member under **0.5** leaves.
Near a closed class, said openly: rows 2023 - 2030 (base share on a variation graph as a fusion LABEL), 2116
(core exons of pan-graph copy rows), register H (reciprocal coverage per PAIR, broke NPIP). This is none of the
three (member against the family union, on the stage's families), but it is a share bar: 0.5 is the stage's own
bar, the only value tried, and is not to be tuned.

## Development (seen: A119b, HG002, WTC11 r1; not evidence)
Precision / recall stage -> filtered: 0.883 / 0.819 -> 0.930 / 0.749; 0.912 / 0.734 -> 0.956 / 0.709;
0.675 / 0.384 -> 0.843 / 0.324. False pairs 235 -> 123, 67 -> 31, 52 -> 17. Members removed 1140 of 4117,
444 of 1372, 241 of 477 judged (coding and non-coding loci).

## Judged on WTC11 r3 and r2 (stage tables of rows 2016 / 2104, exon alignments of row 2135)
`pairscore.py` default level. Both must hold for a claim to hold.
- **F1:** false pairs <= 0.6 x the stage's. Predicted: holds.
- **F2:** precision >= stage + 0.04. Predicted: holds.
- **F3:** recall >= stage - 0.07. Predicted: uncertain (development -0.070, -0.025, -0.060); fails on one.
Headline = F1 and F2 and F3. Described, not judged: which genes leave (named partner genes; true members lost).

## Limits stated beforehand
Both held-out samples are WTC11. Members the stage split into parts, single-exon members and loci without an exon
alignment are never removed. A true member with many extra exons of its own (long isoforms, a copy with a private
3' end) leaves: that is the expected recall cost. Nothing becomes a default.

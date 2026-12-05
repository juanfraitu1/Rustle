# PREREG row 2135: synonymous difference as the age of an exon link (2026-12-05)

User /goal: "improve the graph to graph comparison to define gene families and multi-copy gene families better and
reduce false positives". Written before any held-out sample is run. Workspace `r2135_synonymous_edge`; scripts
`bench/o2_truth/synonymous_pairs.py` (new) and `exon_families.py` (unchanged) at the commit of this document.

## Where the line stood
Seed-free families from shared exons (row 2035, arm B) have precision 0.27 - 0.65: most false pairs are OLDER
relatives. Rows 2036 / 2037: no pairwise score of the exon graph separates a family from its older relatives; the
intron-inclusive locus coverage does (rows 2067 - 2072), but 14 - 50% of true pairs have covered introns under 0.30,
so the gate (arm G) loses a fifth to half of the members. Reads as a second witness (arm K, row 2072) give most of
them back at -0.10 to -0.19 precision. Coverage bars are closed (do not tune 0.30 / 0.50).

## New measure (the header of `synonymous_pairs.py` is the full statement)
Frame of a locus without annotation: the longest stop-free window (>= 100 codons) of its isoforms. On the exon
alignment of a linked pair, each fully aligned codon is identical, synonymous or nonsynonymous.
**SYN = synonymous / (identical + synonymous)**: neutral change, an age that needs exons only. Not protein
similarity as a family rule (rows 1480, 1589, 1590 stay closed): the link is still shared exons on DNA; SYN only
dates it. Not a dS (no correction).

## Step 0 and development (seen: A119b, HG002, WTC11 r1; not evidence)
Pairs judged same / older, same-symbol pairs set aside. AUC same v older, all pairs: SYN 0.862 / 0.907 / 0.889
(locus coverage 0.893 / 0.924 / 0.853, identity 0.789 / 0.883 / 0.762). On the pairs UNDER 0.30 locus coverage
(those the gate drops): SYN AUC 0.863 / 0.856 / 0.871; SYN <= 0.05 keeps 97 of 151, 56 of 81, 34 of 65 same and
21 of 205, 9 of 106, 6 of 171 older. Two cuts were tried (0.05, 0.10); **0.05 is frozen**.
Arm **GS** = arm G with a spliced exon edge also kept when SYN <= 0.05 (`families PREFIX SPANS.paf 0.30 9 /dev/null
SYN.pairs`). Precision / recall B, G, GS: A119b 0.652 / 0.656, 0.924 / 0.526, 0.835 / 0.598; HG002 0.628 / 0.654,
0.892 / 0.531, 0.820 / 0.622; WTC11 r1 0.273 / 0.552, 0.720 / 0.274, 0.665 / 0.423. Seen after the run: GS's new
false pairs are few direct edges (16 / 14 / 8 unrelated) of real recent partial duplications (SMG1 - NPIPB,
LRRC37A2 - NSF, PKD1), spread by chaining: the known fusion-partner class, not addressed here.
Arm **RS** = row 2070's R plus the same keep rule (K's read witness replaced by SYN): 0.816 / 0.764, 0.809 / 0.631,
0.635 / 0.445 against K 0.796 / 0.787, 0.809 / 0.637, 0.534 / 0.420.

## Judged on: WTC11 r3 (held out in rows 2067 - 2072; never used for this rule) and WTC11 r2 (no seed-free run yet)
`pairscore.py` default level, same-symbol pairs set aside. Members placed = distinct truth genes in a hit pair.
- **S0:** SYN AUC same v older on the pairs under 0.30 locus coverage >= 0.80 on both. Predicted: holds.
- **S1:** GS precision >= B + 0.15 on both. Predicted: holds.
- **S2:** GS pair recall >= G + 0.05 and members placed > G's on both. Predicted: holds.
- **S3:** GS precision >= G - 0.10 on both. Predicted: holds on one, uncertain on the other.
- **S4** (WTC11 r3 only, where row 2070's read candidates exist): RS precision >= K + 0.05 and recall >= K - 0.03.
  Predicted: holds (held on WTC11 r1 only in development; would fail on A119b and HG002).
Headline = S1 and S2 and S3. Beside, not judged: the stage's figures on the same assemblies; false pairs by class.

## Limits stated beforehand
Both held-out samples are WTC11 (the same cell line as one development sample): no other tissue, no ape (the truth
loader of the pair table is human only). A locus without an open window of 100 codons gets no SYN and falls back to
the coverage gate. The stage (minimap2 of locus spans + MCL + exon sharing) is not touched; whether SYN helps THERE
is a separate question, and nothing here becomes a default. Cost: minutes on one node.

## Result (2026-12-05): headline HOLDS (S1, S2, S3); S0 holds; S4 FAILS (I predicted a hold: wrong)
| | WTC11 r3 | WTC11 r2 |
|---|---|---|
| S0 SYN AUC same v older, pairs under 0.30 coverage (55 / 173, 85 / 220) | 0.846 | 0.836 |
| B precision / recall, members | 0.269 / 0.570, 159 | 0.336 / 0.714, 162 |
| G | 0.629 / 0.280, 100 | 0.745 / 0.375, 95 |
| **GS** | **0.575 / 0.412, 129** | **0.693 / 0.468, 128** |
| false pairs B / G / GS (of them related) | 431 (392) / 46 (36) / 85 (49) | 395 (367) / 36 (31) / 58 (40) |
| the stage on the same assembly | 0.711 / 0.441 | 0.713 / 0.496 |

S1 +0.31, +0.36 over B. S2 recall +0.13, +0.09 over G, members +29, +33. S3 -0.054, -0.052 against G.
S4 (r3): RS 0.571 / 0.430 against K 0.549 / 0.459: precision +0.022, under the +0.05 bar; R alone 0.644 / 0.344.
On all pairs SYN beats locus coverage as a single score here (AUC 0.863 / 0.875 against 0.823 / 0.824).
SYN <= 0.05 keeps 25 of 55 and 39 of 85 low-coverage true pairs and 9 of 173, 6 of 220 older ones.

Say: the synonymous difference dates an exon link without introns or reads; added to the coverage gate it gives
back about a third of the member genes the gate loses (29 of 59, 33 of 67) and keeps four fifths of the gate's gain
in precision. It does NOT beat the read witness of row 2072 by the registered margin, and no seed-free arm reaches
the stage (GS is 0.02 - 0.14 under it on precision, 0.03 under on recall).
Not checked: any sample that is not WTC11; apes; SYN inside the stage (as a filter on its older-relative false
pairs); the unrelated false pairs GS adds (development: partial duplications such as SMG1 - NPIPB spread by chaining).
Technical: first try of r2 ran the coverage step before the edges table existed (empty coverage, G = 0 pairs; kept
in `first_try/`, no claim read from it); steps reordered, rule untouched. Members = genes in a hit pair, counted
from the hit dump (rows 2067 - 2072 report 157 / 98 for r3's B / G; mine 159 / 100). Scripts ran from the
repository at efeb1fc0 (the workspace snapshot lacked sibling modules).

## After the row: SYN inside the default stage (2026-12-05; seen samples A119b, HG002, WTC11 r1; description, no claim)
`bench/o2_truth/syn_split.py` on the stage's `fam.copies.tsv`; files in `synonymous_step0_2026-12-05/stage/`.
- **Nothing to remove.** Of the stage's exon-linked judged pairs, same / older = 879 / 29, 318 / 16, 86 / 9: the
  stage already keeps older exon-linked relatives out. Splitting families at SYN > 0.10 or 0.15 (modes soft, drop)
  moves precision by at most +0.004 and removes 1 - 5 false pairs. The stage's false pairs (235 / 67 / 52) are not
  old exon links, so SYN cannot date them.
- **Adding members costs precision.** Exon-linked true pairs the stage misses are mostly young (SYN <= 0.05: 201 of
  263, 242 of 269, 25 of 48 same against 44, 15, 12 older). Joining them (`join`, no merging of two families):
  precision / recall 0.883 / 0.819 -> 0.867 / 0.825, 0.912 / 0.734 -> 0.892 / 0.749, 0.675 / 0.384 -> 0.569 / 0.413;
  with merging 0.866 / 0.825, 0.871 / 0.784, 0.565 / 0.463. Precision falls by 0.016 - 0.11, beyond the usual 0.02
  tolerance, on all three, so no held-out test was registered. The added false pairs are again mostly not "related"
  (partial duplications between different genes).
Reading: SYN improves the seed-free graph comparison (row 2135) but does not improve the stage's family definition
in either direction. The stage's remaining false pairs need another explanation (not looked at here).

## What the stage's false pairs are (2026-12-05, seen samples, description; `synonymous_step0_2026-12-05/stage_false.py`)
False coding pairs 249 / 73 / 52 (A119b, HG002, WTC11 r1; pairscore's own count 235 / 67 / 52) sit in 69 / 48 / 24
families; 182 / 63 / 35 of them involve the single worst gene of their family. By reading the names:
- **one partner gene inside a real family** (fusion partner or neighbour): PKD1 in NPIP (22 false, 0 without it),
  USP6 in TBC1D3 (9, 0), GCC2 in RGPD, NOTCH2 in NOTCH2NL, MTPAP in GOLGA6 / 8, SMG1 / BOLA2 with NPIPB;
- **real paralogues the truth level does not hold**: MAGEA2 / 3 / 4 / 6 / 12, CBWD1 / 2 / 5 / 6, TCEAL2 / 3 / 4 / 6,
  ANKRD20A, HLA-F with HLA-A / B / C; and old KRAB-ZNF pairs (124 / 42 / 32 false pairs are "related" by pairscore);
- one cluster of unrelated genes on WTC11 r1 (MCL0: OR52A1, IL34, TFPI, TRDN, RPL39L, HHLA1; 15 false, no hit).
The first class is the one rows 2023 - 2030 and 2115 - 2116 closed (a member's share of the family as a fusion
flag: "do not tune the share further"); reciprocal coverage on pairs is closed too (register H: NPIP 5 of 19).
The second class is a question about the truth level, not about the comparison. Nothing was changed.

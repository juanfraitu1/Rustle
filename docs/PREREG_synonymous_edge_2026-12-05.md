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

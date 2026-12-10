# Row 2230: the joined graph with the family size limit on (2026-12-08)

Row 2227: the joined graph did not build on A119b (one protein family of 5,167 members stayed in seqwish for
1 h 30), and the gene table read from the graphs missed its bar on HG002 by 0.002. Row 2229 gave the opt-in size
limit `PF_MAX=100`. This row asks only about the gene-family half; the multi-copy half is closed (row 2227).

## Fixed before the run
`bench/pan_graph/joined_graph.py` as in row 2227, protein tables of row 2229 Amendment 1 (`T.m100.pf.*`).
Samples: A119b, HG002 (both failed or missed in row 2227), human testis (not yet used for the joined graph).
Limit 30 min per sample on 72 cores.
- **L1: the build ends on all three samples.**
- **L2: wide recall (eutheria) of the gene table read from the graphs >= the size-limited union table's - 0.04, on
  all three.**
Description: against the unlimited union table; pairs; build time.

## Verdict rule
L1 and L2 hold -> the BLOSUM62-extended graph carries the gene family on deep samples when the size limit is on
(opt-in, the user's call). Otherwise say which fails.

## My predictions
L1 holds (largest family 100). L2 holds on two of three.

## Limits
A119b and HG002 were seen in row 2227. The size limit itself costs 0.03-0.11 wide recall on these samples (row 2229).

## Outcome (run 2026-12-08, jobs 4577222-4577224)
| sample | build | graphs | wide recall: unlimited union | size-limited union | from the graphs | pairs from the graphs |
|---|---|---|---|---|---|---|
| A119b | 923 s | 2,897 | 0.804 | 0.772 | 0.761 | 10,050 |
| HG002 | 190 s | 1,715 | 0.799 | 0.686 | 0.642 | 5,109 |
| human testis | 845 s | 3,072 | 0.816 | 0.789 | 0.782 | 12,753 |

- **L1 HOLDS**: all three build (3-15 min); A119b did not end in 1 h 30 without the limit.
- **L2 FAILS** (2 of 3, as predicted): A119b -0.011, human testis -0.007, HG002 -0.044.
The BLOSUM62-extended graph with the size limit on carries the gene family on the two deep testis samples within
0.01 of the table; HG002 loses 35 of 542 pairs (not examined). Opt-in, nothing changes.

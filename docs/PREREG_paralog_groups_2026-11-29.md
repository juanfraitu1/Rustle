# PREREG: the paper's own criterion for a paralog group, on one genome (row 1998, 2026-11-29)

User: what does a paralog cluster mean in the Eichler lab's paper, and can our methodology be made comparable?
## The paper's definition (Guitart 2024, Methods, "Human TBC1D3 paralog grouping")
A phylogeny of the WHOLE gene sequence of every TBC1D3 copy in the validated human haplotype assemblies, outgrouped to
chimpanzee; clades whose internal variation is at most 1.5 times the allelic variation of segmental duplications (15.3
single-nucleotide variants per 10 kbp, so about 23 per 10 kbp = 99.77% identity); a group needs at least 10 independent
copies. Result: 11 groups. ("Clusters 1 and 2" in the same paper are genomic regions, a different thing.)
## Ours (rows 1974 / 1975, `tools/cluster_verdict.py`)
The loci tied reads touch on ONE reference; the spliced sequence of each locus's longest transcript; joined at 99%
identity over half of the shorter, single linkage. Wider than the paper's in three ways (exons only, 99% against 99.77%,
chains against bounded variation) and different in one that cannot be closed from one genome (no alleles, no 10 copies).
## Test
`cluster_verdict.py --paper` = genomic sequence, substitutions only, 99.77%, complete linkage. HG002 family reads (the
setup of row 1975's built step, truth of row 1972) and the two planted sets with private variants (truth exact).
- **E1:** TBC1D3 and NPIP on CHM13, one cluster of 9 and clusters of 6 under our rule, split into more groups.
- **E2:** fewer tied reads are decided on HG002 than with our rule (0.837) by at least 0.10.
- **E3:** the decided reads are right at least as often as with our rule (0.973) minus 0.01.
- **E4:** a decided read names fewer loci in the median.
Prediction: all four hold. Reported beside them: each of the three differences switched on alone.

## First run (job 4522593): the `--paper` arm is VOID, a fault in my new code
The arms `ours`, `genomic`, `tight`, `complete` used the pair rule of rows 1974 / 1975 and stand (`ours` reproduces row
1975's tables byte for byte). The `--paper` arm joined nothing (384 loci, 384 groups): my substitution-only statistic read
only PRIMARY alignment lines, and in an all-vs-all every hit beyond a query's best is a secondary line (43 of 9,201 lines
were primaries). Fixed: per pair the one line with the most aligned bases, secondary or not; self-check added. Rerun below.

## Result (job 4522598 for `--paper`; the other arms from job 4522593)
HG002, 7,476 reads tied between 384 loci:
| grouping | groups | largest | TBC1D3 (7 loci) | NPIP (61 loci) | tied reads decided | decided right | loci a decided read names, median / mean |
|---|---|---|---|---|---|---|---|
| ours: transcript, 99%, single linkage | 169 | 49 | 2 groups (4, 3) | 15 groups (30, 9, 4, ...) | 0.837 | 0.973 | 2 / 3.2 |
| genomic sequence only | 129 | 83 | 1 group | 9 groups (48, ...) | 0.880 | 0.983 | 4 / 12.8 |
| 99.77% only | 230 | 25 | 6 groups | 24 groups (17, 7, ...) | 0.745 | 0.981 | 2 / 2.2 |
| complete linkage only | 195 | 25 | 2 groups (4, 3) | 31 groups (5, 5, 4, ...) | 0.804 | 0.982 | 2 / 2.2 |
| **the paper's criterion** (genomic, substitutions only, 99.77%, complete) | 193 | 49 | 5 groups (3, 1, 1, 1, 1) | 21 groups (17, 8, 4, ...) | 0.698 | 0.966 | 4 / 4.0 |
Planted sets with private variants (ours -> paper): decided 0.826 / 0.703 / 0.828 / 0.709 -> 0.531 / 0.541 / 0.532 /
0.512; right 1.000 in both; loci named, median 7 / 4 / 7 / 5 -> 3.
- **E1 HOLDS:** TBC1D3 2 -> 5 groups, NPIP 15 -> 21 (the paper has 11 TBC1D3 groups over a population of haplotypes).
- **E2 HOLDS:** 0.837 -> 0.698 decided on HG002.
- **E3 HOLDS narrowly:** 0.966 right against 0.973 (bound 0.963).
- **E4 FAILS on HG002** (median 2 -> 4 loci; it falls on the planted sets, 4-7 -> 3): the reads that stay decided under the
  tighter groups are more often those of large near-identical groups. Prediction wrong.
Reading: the differences pull in opposite directions. Genomic sequence makes groups WIDER (introns of young duplicates are
nearly identical: one TBC1D3 group, NPIP 48 in one); the 99.77% cutoff and complete linkage make them tighter. Together the
paper's criterion decides 14 points fewer reads than ours at the same accuracy. Ours is not the paper's definition and
should not be called that; `--paper` is, as far as one genome allows.

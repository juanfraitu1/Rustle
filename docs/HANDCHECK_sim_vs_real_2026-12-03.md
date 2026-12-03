# Hand check: two pairs that are easy in simulation and hard for real reads (2026-12-03)

Post hoc, after row 2078's H3 failed (simulated accuracy on CHM13 does not track the real reads' agreement of row 2077).
Not pre-registered; a look at reads, no bar. Files: `~/ws/r2078_own_genome_sim/handcheck/` (`look.py`, `reads.tsv`,
`pos.py`, `pos.txt`). Real reads: HG002 Kinnex; "own answer" = row 2077 (row 1972's rule without the 8 kb intron limit).

## EIF2S3 (chrX, 12 exons) / EIF2S3B (chr12, its retrocopy): the own-haplotype answer is wrong
Simulated 1.000; real agreement 0.63. 618 reads have a clear CHM13 primary on EIF2S3 while the rule retains EIF2S3B.

| reads | maternal chrX EIF2S3 | paternal chr12 EIF2S3B | rule says |
|---|---|---|---|
| 627 (median 2,505 bases) | AS 2,351, 6 differences | AS 1,708, 125 differences | EIF2S3 |
| 618 (median 2,114 bases) | AS 1,748, 4.5 differences | AS 1,887, 80 differences | EIF2S3B |

HG002 is male: the paternal haplotype has no chrX, so an EIF2S3 read's best paternal place is the retrocopy. The rule
compares the two haplotypes by alignment score (AS), and AS charges every intron (about 32 points here): a read crossing
11 introns loses about 350 points on the gene and nothing on the intronless retrocopy, which then wins although it
differs at 80 bases against 4.5. The 618 reads are EIF2S3 reads; the CHM13 primary is right and the "own genome" answer
is wrong. The longer reads agree only because the retrocopy lacks part of the sequence.
Consequence: row 1972's rule (the paper's, on alignment score) is biased towards intronless copies whenever a gene and
its retrocopy sit on different haplotypes or are compared at all; removing the intron limit (row 2077) does not cure it.

## CCZ1 (chr7:6.0 Mb) / CCZ1B (chr7:6.9 Mb, inverted): the label is by sequence, the place is another matter
Simulated 1.000; real agreement 0.66. 266 reads: own answer CCZ1B, CHM13 primary CCZ1 (near or exact tie on CHM13).
- On the maternal haplotype the copy AT THE CCZ1 PLACE (6.0 Mb, + strand) is labelled CCZ1B: its sequence is closer to
  the reference's CCZ1B. Reads there fit with 1 difference; on the paternal CCZ1 and on CHM13's CCZ1 with 5-6.
- Of the 266 reads, 105 sit at the maternal 6.0 Mb place: CHM13 puts them at 6.0 Mb too. Right place, "wrong" paralog
  only because the paralog is named by sequence.
- 161 sit at the maternal 6.9 Mb place and CHM13 puts them at 6.0 Mb: a real misplacement, a tie on CHM13 because neither
  reference copy matches the maternal allele.
So about 40% of this pair's disagreement is the naming rule, about 60% a real effect of the reference (the maternal
copies are both CCZ1B-like; CHM13 has one of each).

## What this says
- The simulation is not contradicted by these two pairs: its truth is the place of origin by construction, and by place
  EIF2S3 is fully right on CHM13 and CCZ1 partly.
- The real-read truth (rows 1972 / 2077) has two flaws: (1) alignment score against an intronless copy, (2) paralog
  named by sequence where an individual's copy at one place resembles the other paralog. Its 0.941 agreement is still an
  underestimate; these two pairs alone hold 618 + 105 of the 6,616 disagreeing reads.
- Not checked: how many other families are affected; whether the maternal CCZ1 place is a gene conversion or an
  assembly matter; TBC1D3, where the simulation's array level hides what real reads show.

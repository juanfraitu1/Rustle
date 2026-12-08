# PREREG row 2210: do the CT47A reads that fit no reference copy come from a copy CHM13 lacks (2026-12-08)

User, after row 2206: "can we try a couple tests to determine if it is indeed a copy that the reference lacks?"
Seen so far (row 2206, A119b, CHM13): about 20 of about 95 near-tied reads at the CT47A array mismatch every reference
copy at one to four positions. Positions, bases and their recurrence have NOT been looked at.
A119b is testis, so chrX is hemizygous: a second sequence at CT47A cannot be a second allele.

Script `bench/o2_truth/extra_copy.py`, workspace `r2210_ct47a_extra_copy`. Reads = near-tied reads (tie table of row
2087's run) with a record at a CT47A locus (chrX:119,245,000-119,290,000). A VARIANT = a read position that is a
mismatch at every one of the read's tied records, named by its position at the anchor copy (the locus with most reads)
and the read's base.

| test | holds when |
|---|---|
| N1 one sequence | >= 1 variant is RECURRENT (>= 5 reads and >= 0.10 of the reads covering it), and when there are two or more, >= 0.8 of the reads that carry one recurrent variant carry every other one they cover |
| N2 not in CHM13 | the 41-mer around each recurrent variant (read bases) has 0 exact hits in CHM13 on either strand, and the same 41-mer with the reference base has >= 1 |
| N3 in other humans | >= 1 recurrent variant's 41-mer has an exact hit in >= 1 of the 16 HPRC haplotypes (`hprc_panel_2026-12-01`), within 100 kb of a hit of a reference-base 41-mer (inside the array) |

Reading: N1, N2 and N3 = a CT47A copy that CHM13 lacks and other humans carry. N1 and N2 without N3 = a recurrent
sequence the panel does not show: a private copy, or RNA editing if every recurrent variant is A>G on the transcript
strand (recorded). N1 failing = read errors.

Prediction (mine): all three hold (the CT47A array varies in copy number between people).

Described: substitution type of each variant; number of haplotypes with a hit and reference-base hits per haplotype
(array size); reads on chrY in the BAM (male check). Limits: one sample, no DNA of A119b; a hit in the panel shows the
sequence exists in humans, not that A119b carries it at that place.

## Result (2026-12-08, jobs 4563987, 4563988)
| test | outcome |
|---|---|
| N1 one sequence | **FAILS.** Three recurrent variants: chrX:119253949 T>C (32 of 90 covering reads), 119254232 A>G (18 of 88), 119255003 T>C (14 of 88). Of 33 carrier reads, 8 carry every other recurrent variant they cover (0.24) |
| N2 not in CHM13 | **HOLDS.** 0 hits for each of the three 41-mers; their reference versions have 7, 8 and 7 hits |
| N3 in other humans | **HOLDS.** 5 of the 14 panel haplotypes with the array carry them (HG00438 maternal and paternal, HG00621 maternal, HG01891 maternal, HG02257 maternal), every hit inside the array (4.86 kb spacing). There they are the majority of copies: variant 1 in 5 to 11 copies, its reference base in 0 or 1 |

My prediction was wrong on N1, and the registered reading of a failing N1 ("read errors") was too narrow.

What the three tests say together: the reads are not errors (recurrent, 14 to 32 reads) and not RNA editing (the same
bases are in other humans' DNA). They are also not ONE extra copy. Post hoc, the bases at the three positions per read
(reads over CT47A7) are C-A-C (10 reads), C-G-C (3), C-G-T (3) and the reference T-A-T: at least three copy sequences
that CHM13's array does not have. A119b carries a different version of the CT47A array, one that other humans share.
The registered linkage also undercounts: a variant had to mismatch the divergent CT47B1 record too.

Not known: how many copies A119b has and which; no DNA of A119b. Two paternal haplotypes of the panel have no hit at
all (no chrX). chrY reads in the BAM: 603,346 (male).

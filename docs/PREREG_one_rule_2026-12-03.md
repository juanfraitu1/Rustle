# PREREG row 2085: the construction repaired, one rule on every reference, and an unseen ape (2026-12-03; goal step 2)

Registered before any result. Goal `docs/GOAL_close_assembly_2026-12-03.md`, step 2. Follows the hand check of row 2084
(`docs/HANDCHECK_failed_families_2026-12-03.md`). `bench/o2_truth/own_genome_sim.py` with `OGS_RULES=2`, modes `third`,
`otherhap2` (self-test passes with and without the switch). Workspace `~/ws/r2085_one_rule`.

## Rule changes, each justified by the hand check, frozen here
1. **Chained hits dropped before clustering.** A cDNA hit whose span on the genome exceeds 2 x the gene's own span + 20 kb
   is not a copy model (it joined neighbouring genes and hid one of them: RHCE / RHD, EIF3C / EIF3CL, HLA).
2. **ABSENT needs the array.** A copy whose own flanks name a place without a family copy is ABSENT only when the place of
   its array (outer flanks) is empty too; when the array's place holds family copies the copy is scored at array level;
   when the array has no place it is UNDEFINED (SMN, GTF2H2).
3. **Equal fit, one rule on every reference.** The two haplotype copies are both possible origins when they fit within 2
   differences of each other; otherwise the better one is the origin (CLEAR).
   - On a third genome (CHM13): right when the primary there is at the place of ANY possible origin.
   - On the other haplotype of the same individual: only reads with a CLEAR origin are rated (a read that fits both
     haplotypes equally has its own genome on either; counted, not rated).
Everything else as rows 2078 / 2079 / 2081.

## Data
- Development (these data suggested the changes): HG002 on CHM13; HG002 on its other haplotype; gorilla KB3781 on its
  other haplotype. Same reads and alignments as rows 2077 / 2081; copies, flanks and counterparts rebuilt.
- Confirmation (unseen by this method): chimpanzee AG18354, its primary and alternate assemblies (`genomes/PTR/PTR.fa`,
  `haps/alt.fa`) and its reads (`reads/PTR/PTR_AG18354_lcl_mm.bam`), built exactly as the gorilla in row 2081.

## Gates (per figure)
Scored share of the rated reads >= 0.80; >= 1,000 copies on each genome; HG002 maternal copy counts agree with row 2058
in >= 0.80 of families (row 2078's G2).

## Bars (bar 0.98 each)
- D1 (development): HG002 on CHM13, all reads.
- D2 (development): HG002 on its other haplotype, reads with a clear origin.
- D3 (development): KB3781 on its other haplotype, reads with a clear origin.
- C1 (confirmation): chimpanzee AG18354 on its other haplotype, reads with a clear origin.
Pre-specified second reading of each: the same without HLA class I (family F259), because HLA is the most polymorphic
gene family and the hand check could not settle it. Reported: by fit class, wrong v absent v off a copy, families with
>= 50 reads at >= 0.98, the lowest families.

## Prediction
D1 holds (>= 0.99). D2 holds. D3 FAILS with HLA and holds without it. C1 FAILS with HLA and holds without it.

## Reading
C1 holds -> on an ape not used to shape the rules, a genome of the same species at haplotype distance places the family
reads with a clear origin as the own genome does. C1 fails but holds without HLA -> the statement is limited to "outside
HLA class I", which was written here before the result. C1 fails both ways -> the claim is not supported in apes; the
lowest families are listed and looked at before anything else is built.
Limits to say with every figure: the individual, the reference, the share left out (undefined), that inside arrays
"right" means the right array, that "the other haplotype" is not another individual, and that human gene models are
used on the apes.

## Current state (2026-12-03, job 4537578, 19 min; other-haplotype figures re-run in job fix after a correction)
Gates hold: scored share 0.887-0.970; copies 1,392-1,631 per genome; HG002 maternal counts v row 2058: 247 of 288 (0.858).

| bar | reads rated | right | result | without HLA class I |
|---|---|---|---|---|
| D1 HG002 on CHM13 (development) | 125,509 | 0.9946 | HOLDS | 0.9937 |
| D2 HG002 on its other haplotype (development) | 48,167 | 0.9876 | HOLDS | 0.9810 |
| D3 gorilla KB3781 on its other haplotype (development) | 83,437 | 0.8093 | FAILS | 0.8729 |
| C1 chimpanzee AG18354 on its other haplotype (confirmation) | 105,368 | 0.9786 | FAILS (narrowly) | 0.9809 |

**Correction, said plainly.** The first run gave D2 = 0.7939. My new scorer counted HG002's chrX reads (11,754; the
paternal haplotype has no X) as absent, although this row is registered as "everything else as row 2081", where they are
counted apart. I corrected the scorer and re-ran the three other-haplotype figures before reporting; the first outputs
are kept (`d2.first.txt`, `d3.first.txt`, `c1.first.txt`). D3 and C1 did not change.

Predictions: D1, D2 right; C1 right (fails with HLA, holds without); D3 wrong in part (it fails without HLA too).
Reading (registered): C1 fails but holds without HLA -> the statement is limited to "outside HLA class I"; by a margin of
0.001, and with the gorilla failing either way, that is a weak support.

Reported (classes of the scorer, not bars):
| | origin copy has a partner copy on the other haplotype (clear origin) | origin copy has none |
|---|---|---|
| HG002 | 0.9941 of 47,855 | 312 reads |
| gorilla KB3781 | 0.9902 of 68,198 | 15,239 reads: HLA class I 8,618, RHCE / RHD 5,765, ASAH2 876 |
| chimpanzee AG18354 | 0.9951 of 103,625 | 1,743 reads: HLA class I 1,544 of the failing reads, CBWD 371 |
Of the reads without a partner copy: gorilla 11,104 fit the other haplotype worse by >= 3 differences and 4,135 as well
(on a stretch with no copy model); chimpanzee 73 worse, 1,665 as well. None is X-linked. HLA class I is 65% of the
chimpanzee's family reads (a B-cell line) and 31% of the gorilla's.
So: where the other genome has the copy, the reads are placed right (99.0-99.5% in three individuals of three species);
what is lost is the reads of copies the other genome does not hold in an equivalent form, or that our human gene models
fail to mark there. The chained-hit rule did not restore the second RH model on the gorilla.
Files: `~/ws/r2085_one_rule/d1.txt`, `d2.txt`, `d3.txt`, `c1.txt`.

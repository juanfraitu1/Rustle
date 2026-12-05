# Pre-registration, row 2162: gorilla HLA class I and RHCE / RHD on the other haplotype, read from the DNA (2026-12-05)

Open point of `GOAL_close_assembly_2026-12-03.md`: on gorilla KB3781, reads of three families fail when the other
haplotype is the reference (row 2085: HLA class I 8,618 reads, RHCE / RHD 5,765, ASAH2 876). Real difference between
the haplotypes, or gene models? Rows 2084 / 2085 read this from the reads and the copy models; this row reads it from
the two haplotype sequences, which do not depend on the models. Written before the run.
Workspace `r2162_copy_on_other_haplotype`, script `bench/o2_truth/copy_on_other_hap.py`, inputs of row 2081.

## Method
For a copy of one haplotype, its genomic sequence (the model's span) is aligned to the other haplotype (minimap2
`-x asm5 -N 50 -p 0.3`). Alignments on one contig and strand are grouped into places (gaps up to the copy's length).
A place is full when it covers at least 0.9 of the copy; its identity is matches over aligned columns. The best full
place is the one with the highest identity. Verdict per copy:
- (a) SAME PLACE: the best full place overlaps the copy's counterpart (the place its flanks name);
- (b) NO MODEL THERE: the best full place is elsewhere and no copy model of the family overlaps it;
- (c) ANOTHER COPY: the best full place is elsewhere, on another modelled copy of the family;
- (d) NONE: no full place.
Reading: (a) and (b) = the sequence is there, the failure is models or placement; (c) = the haplotypes differ (the
copy's closest relative on the other haplotype is not its positional counterpart); (d) = absent on the other haplotype.

## Control (bar)
C1. Copies whose counterpart is a single copy (status RIGHT in the counterpart tables of row 2081, both directions):
at least 0.90 come out (a). If C1 fails, nothing is read from the targets.

## Targets (no bar, a determination)
kmat_00272 (HLA class I, the copy whose 8,461 reads go elsewhere; counterpart kpat_00288), kpat_00080 (RH, counterpart
kmat_00085) and its reverse kmat_00085, kpat_00541 and kpat_00542 (ASAH2, counterpart kmat_00533). For each: verdict,
identity at the best full place and at the counterpart.

## Predicted
C1 holds (about 0.95). HLA kmat_00272: (c), a real difference. RH kpat_00080: (b), a second RH gene on the maternal
haplotype without a model. ASAH2: (a) or (b).

## Result (2026-12-05, job 4553071, `r2162_copy_on_other_haplotype/{m2p,p2m}.tsv`)
Deviation: the first run (job 4553051, kept in `nocigar/`) aligned without base-level alignment, so its PAF held no
identity; rerun with `-c`. The verdict rule is unchanged. The control held in both runs.

**C1 holds.** Copies with a single counterpart at the same place: maternal on paternal 778 of 800 (0.973), paternal on
maternal 783 of 801 (0.978). Identity of control copies to their counterpart: median 0.9974, 5th percentile 0.9724.

| target | verdict | what the sequences show |
|---|---|---|
| HLA class I, kmat_00272 | (d) none | no base-level alignment of the gene at its counterpart or anywhere; two pieces (1.0 kb at 0.957, 0.3 kb at 0.922) at 39.975 Mb, inside the model its reads go to. Chaining alone put the counterpart at about 3.4% divergence and two other paternal HLA places at 3.7% and 4.2% |
| RH, kmat_00085 on paternal | (a) same place | cover 0.97, identity 0.982 |
| RH, kpat_00080 on maternal | (d) none | 0.77 of it at the counterpart (0.985), its other end at a second maternal place 30 kb further (0.978) that has no model |
| ASAH2, kpat_00541 / kpat_00542 | (a) same place | full length, identity 0.995 |

**Follow-up on RH (not registered; the two 500 kb regions aligned to each other, `rh.{mat,pat}.fa`).** The maternal
haplotype holds two RH genes in opposite orientation (217.99-218.05 Mb and 218.08-218.15 Mb, 0.94 identical, flanked
by 9 kb repeats at 0.98). The paternal haplotype holds one: its sequence follows the maternal one to 218.0516 Mb and
resumes at 218.1457 Mb, so about 94 kb with the second gene are missing, and the paternal region has no internal
repeat. KB3781 is heterozygous for a deletion of one RH gene. The paternal gene is 0.985 / 0.978 to the two maternal
genes, far below an ordinary counterpart (median 0.997).

## Answer to the open point
- **HLA class I: a real difference.** The two haplotypes carry alleles too diverged to align base by base at this
  setting; the reads of the maternal copy fit another paternal HLA gene at least as well as its positional counterpart.
- **RHCE / RHD: a real difference, and a missing model on top.** The haplotypes differ in copy number (two genes
  against one). The paternal gene's reads land on the second maternal gene, which has no copy model: the model is
  missing, but no one-to-one counterpart exists either.
- **ASAH2: gene models / placement.** The sequence is there at 0.995; row 2084 already called it construction.
My predictions: HLA (c) was wrong in letter, right in kind; RH (b) was wrong (I expected only a missing model).
Limit: one animal, three families, verdicts on copies picked because their reads failed. `asm5` does not align
sequences more than a few percent apart, so "none" means diverged or absent, not absent.

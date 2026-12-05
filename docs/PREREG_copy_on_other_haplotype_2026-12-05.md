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

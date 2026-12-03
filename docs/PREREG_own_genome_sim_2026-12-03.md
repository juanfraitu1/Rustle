# PREREG row 2078 (DRAFT, awaiting the user's go): distance of a close assembly from the own genome, on simulated reads (2026-12-03)

Registered before any code is run. Workspace `~/ws/r2078_own_genome_sim`.

## Question (user, 2026-12-03)
"What if we fully simulated reads to their own genome and took some sort of distance from this ideal situation?"
The own genome is not always there; a close assembly must do. Rows 2076 / 2077 measured this with real reads, but their
truth is itself a mapping and moved 2.6 points with one mapper parameter. Simulated reads have a known copy of origin.

## Design
Source genome S = HG002 maternal haplotype (v1.1). References R: S itself (the ideal), HG002 paternal (same individual,
other haplotype), CHM13 (another individual).
1. **Copies on S.** The 1,459 genes of the 420 annotation families of row 1972 (`r1972_eichler_haplotypes/genes.tsv`), one
   transcript model per gene (its exons), cDNA taken from CHM13 and aligned to S (minimap2 splice, all hits). A hit covering
   >= 0.90 of the cDNA at >= 0.90 identity is a copy model on S; overlapping hits on one strand = one copy (best hit kept).
   Copies S has beyond CHM13 are found this way and carry the model of their nearest gene.
2. **Reads.** `plant.py --from-run` on S with these models: every copy 20 reads (scenario E), the tool's default errors,
   ragged ends and 5' truncation; sequence = S's own. Seed 2078.
3. **Counterpart of each S copy on R.** 50 kb flanks on each side of the copy aligned to R (as row 2032,
   `hap_family.py flanks`): the place both flanks agree on at MAPQ >= 20. A family copy of R at that place (found as in 1,
   on R) = the RIGHT copy on R; no copy there = ABSENT in R; flanks not placed = UNDEFINED (reported, left out of rates).
4. **Mapping** of the same reads to S, pat and CHM13 with the pipeline's flags (`map` stage). Per read on R: RIGHT (primary
   on the counterpart copy), WRONG COPY, ABSENT (its copy does not exist in R), and whether the primary is tied (ms).
5. **Distance**, per family and overall: accuracy on S minus accuracy on R (ABSENT reads count as not right).
   Identical copies of S are one unit (`units.py`); S's own accuracy is given strictly and by unit: the gap between the
   two is what no reference can resolve.

## Gates (part A: construction only; no rate is read before they hold)
- G0: the error-free cDNA of >= 0.95 of the S copies maps back to its own copy on S (primary or exact tie).
- G1: a counterpart is defined on CHM13 for >= 0.70 of the S copies (else the measure covers too little).
- G2: copies found on S per family agree with row 2058's count of maternal loci for >= 0.80 of the families both hold
  (the two constructions of "a copy on the haplotype" agree).

## Bars (part B)
- H1 (the ideal is nearly solved): on S, reads right by unit >= 0.97.
- H2 (the cost of a close assembly, ordered): accuracy S >= pat >= CHM13, and S minus CHM13 >= 0.03.
- H3 (the simulation matches real reads): across families with >= 50 reads in both, the per-family accuracy on CHM13
  correlates with row 2077's per-family agreement of real reads, Spearman >= 0.5.
- Reported: share of the CHM13 loss that is ABSENT copies v WRONG COPY; the families with the largest distance; the same
  on pat; strict v unit accuracy on S.

## Prediction
G0-G2 hold. H1 holds. H2 holds with S minus CHM13 about 0.05-0.08 and pat between. H3 holds weakly (0.5-0.6). Most of the
loss is WRONG COPY inside arrays, not ABSENT copies.

## Reading
H2 and H3 hold -> the per-family distance is the answer to "is this assembly close enough for this family", measurable
for any pair of assemblies without a truth from mapping; next = the same with a more distant reference to draw the curve.
H3 fails -> the simulation does not reproduce what real reads show; it is not used as a stand-in, and the reason is
looked for before anything is built on it.

## Limits (to say with every number)
Assignability, not expression: every copy gets reads, silent ones included. One model per gene (no isoforms). Random
errors only. Copies without a defined counterpart are left out, and those sit in the arrays that matter most. One
individual, one species. Planted-benchmark rules apply (units, ragged ends, check against real reads = H3).

## Amendments before the first run (2026-12-03; user: go)
- Status: no longer a draft; part A (construction and gates) is run first, no rate is read before the gates hold.
- Copy rule made stricter: a hit of a multi-exon model must keep at least half of the model's introns. Without this,
  every unannotated processed pseudogene of a family gene would count as a copy and receive reads.
- "Overlapping hits = one copy" is defined on exon bases (>= 50 shared), not on spans (planted-benchmark rule 7).
- G2's "agree" = equal counts, or within 1 for families with >= 10 loci in row 2058.
- Place between the flanks: both flank hits primary, MAPQ >= 20, covering >= half of the flank, on one contig, at most
  max(3 x copy span, copy span + 100 kb) apart; exactly one family copy of R there = the right copy, none = ABSENT,
  several = UNDEFINED.
- Script: `bench/o2_truth/own_genome_sim.py` (self-test passes).

## Current state (2026-12-03, part A, job 4537472, 5 min): G1 FAILS, no rate read
Copies found: maternal 1,487 (411 families), paternal 1,382 (370), CHM13 1,525 (416). Reads planted: 29,240 at 1,462
copies of families with >= 2 copies.
- G0 HOLDS: 1,461 of 1,487 error-free transcripts map back to their own copy (0.983).
- G1 FAILS: counterpart defined on CHM13 for 965 of 1,487 copies (0.649, bar 0.70): RIGHT 953, ABSENT 12, UNDEFINED 522.
  On the paternal haplotype: RIGHT 842, ABSENT 15, UNDEFINED 630 (149 of them on chrX, which the paternal haplotype lacks:
  the rule calls them UNDEFINED, they are absent).
- G2 HOLDS: copies per family agree with row 2058's maternal loci in 239 of 288 families (0.830).
Why undefined on CHM13 (construction, not a result): neither flank placed 181, one flank placed 229, several family
copies between the flanks 61, flanks too far apart 51. By chromosome: chr4 79, chr8 73, chr5 47, chrX 38, chr16 37:
the tandem arrays, whose 50 kb flanks are themselves repeats. The flank rule fails exactly where the families are arrays.
Part B is NOT run. Decision with the user: how to define the right place for copies inside arrays.

## Amendment after part A, before any rate (2026-12-03; user: "lets do 1")
- **Array level for copies the flank rule cannot place.** Array = a family's copies on one contig of S chained at gaps
  <= 2 Mb (row 2066's definition; a lone copy is an array of one). Its outer flanks (100 kb each side) are placed on R as
  before, at most max(3 x array span, array span + 1 Mb) apart. A read of such a copy is RIGHT when its primary is on a
  copy of the same family inside that place; no family copy there = ABSENT. Copies with a defined copy-level counterpart
  stay at copy level.
- **A copy whose chromosome R does not have is ABSENT**, not UNDEFINED (chrX on the paternal haplotype).
- **G1** counts copy-level and array-level counterparts as defined (bar unchanged, 0.70).
- **The ideal is scored level-matched:** for each other reference R, accuracy on S is computed on the same copies and at
  the level (copy / array) R allows for each; the distance of H2 is the difference of these. S's strict and by-unit
  accuracy over all copies is still H1.
- Fixed before any rate: the truth file has no header (the scorer skipped its first read); G0's denominator is the planted
  copies (1,461 of 1,462, not of 1,487).
- H3 compares families of row 2058 with annotation families through the gene ids (majority family).

## Current state (2026-12-03, part B, job 4537475, 10 min)
Gates after the amendment: G0 0.999, G1 0.886 (RIGHT 953, ARRAY 348, ABSENT 16, UNDEFINED 170), G2 0.830: all hold.

| reads of 25,840 scored (3,400 undefined left out) | right | wrong copy | absent | unmapped | accuracy |
|---|---|---|---|---|---|
| maternal, level-matched to CHM13 (the ideal) | 25,421 | 384 | 0 | 35 | 0.9838 |
| CHM13 | 24,614 | 815 | 320 | 91 | 0.9526 |
| maternal, level-matched to paternal | 25,199 | 606 | 0 | 35 | 0.9752 |
| paternal | 22,075 | 427 | 3,280 | 58 | 0.8543 |
Own haplotype over all 29,240 reads: strict 0.8971, by unit 0.9745.

- H1 HOLDS: 0.9745 by unit (bar 0.97).
- H2 FAILS as registered: paternal (0.854) is below CHM13 (0.953), so the order does not hold; the cause is chrX
  (2,900 reads absent on the paternal haplotype). The distance part holds narrowly: 0.9838 - 0.9526 = 0.031 (bar 0.03).
  Without chrX (post hoc): paternal 0.962 against its ideal 0.992, distance 0.030, the same as CHM13's.
- H3 FAILS: Spearman 0.206 over 39 families (bar 0.5).
Reading (registered): the simulation does not reproduce what real reads show per family; it is not used as a stand-in.

Why H3 fails, looked at afterwards (not tested):
- Array level is lenient exactly where real reads disagree: TBC1D3 simulated 1.000 (any copy inside the array is right)
  against 0.275 for real reads (which paralog).
- Pairs the simulation finds easy but real reads do not: EIF2S3 / EIF2S3B, CCZ1 / CCZ1B, PRH1 / PRH2, LRRC37A, GK / GK3P,
  TAF1 / TAF1L (simulated 1.000, real 0.63-0.84). Either real reads differ from the reference copies there (alleles,
  isoforms the single model lacks), or row 2077's truth is still wrong there.
- Real reads weight copies by expression; the simulation gives every copy 20 reads.
Per family, 363 with >= 40 scored reads: distance <= 0.01 in 308, >= 0.10 in 33 (largest: SMN1/2, KIR3DL, KIR2DL,
OR2T, HNRNPCL, OR4N4, RFPL4A, LGALS7, MAGED4, CST, GTF2H2). NOT verified: SMN1/2 "absent on CHM13" looks like an artefact
of the flank rule in the SMA region.
Files: `~/ws/r2078_own_genome_sim/{self,self_as_chm,chm,self_as_pat,pat,h3,gates2}.txt`.

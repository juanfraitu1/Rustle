# PREREG r2060: trans-species polymorphisms on the phased ape assemblies (2026-12-02)

User: "Let's try it" (after: one individual per species cannot give frequencies or rare variants; a trans-species
polymorphism (TSP) scan is only worth it with phased haplotypes and Leffler-style linked shared sites). Unparks the TSP
arm of the ape selection side project in a narrow form (no frequency statistics, no GSEA).

## Data
One human CDS per autosomal gene (CHM13 RefSeq Liftoff `annot_dl/refseq.gff3.gz`: NM_ only, longest CDS, Liftoff extra
copies and chrX/Y/M dropped; 18,380 genes). Two haplotypes per individual: human HG002 v1.1 mat + pat, chimp PTR pri + alt,
bonobo PPA mat + pat, Sumatran orangutan PAB pri + alt, Bornean orangutan PPY pri + alt. Gorilla left out (one haplotype on
disk). minimap2 2.30 `-x splice:hq -c --cs=long --secondary=yes -N 5`. `bench/ape_tsp/tsp_scan.py`, workspace `r2060_ape_tsp`.

## Calls (fixed here)
- A gene passes a haplotype when its best primary covers >= 0.90 of the CDS and no other hit scores >= 0.98 x it
  (possible paralog / collapse); a species counts for the gene only when both haplotypes pass.
- Heterozygous column = the two haplotypes carry different bases (indels ignored). Shared site of a pair = both species
  heterozygous with the same two alleles.
- Haplotype candidate = two shared sites in one gene, same phase in both species (the four haplotypes group by allele),
  <= 10 kb apart on HG002 mat, no site between them where the two species are homozygous for different bases.
- Chance expectation of shared single sites: per class (CpG or not x allele pair), n_x x n_y / columns both species call.
- Pairs: cross-genus (human-Pan, human-Pongo, Pan-Pongo) = the test; within-genus (PTR-PPA, PPY-PAB; splits < 2 My, shared
  variation mostly incomplete lineage sorting) = sensitivity check only.

## Bars (order fixed)
- S0 (sanity, judged first): within-genus pairs show shared sites >= 3 x chance. If not, the pipeline cannot see shared
  polymorphism at all: stop, no other reading.
- T1 (control): >= 1 MHC class I / II gene (HLA-A, -B, -C, -DRB1, -DQA1, -DQB1, -DPA1, -DPB1) is a haplotype candidate in
  human-PTR or human-PPA.
- T2 (signal): human-Pan shared single sites, MHC excluded, >= 2 x chance in at least one of the two pairs.
Reported, not judged: candidate genes per pair with and without MHC, het per kb per species, genes lost to the paralog filter.

## Prediction
S0 holds easily. T1 is a coin toss: the MHC genes may fail the paralog filter or map to a different locus in chimp. T2 FAILS
(<= 1.5 x): outside MHC, shared single sites between genera are mostly recurrent mutation. Few (0-10) non-MHC candidates,
almost all human-Pan; Pongo pairs ~0.

## Current state (2026-12-02)
Read (job 4533879, 35 min; tables in `r2060_ape_tsp/out/`). S0 HOLDS (within-genus 17x and 89x chance). T1 HOLDS (HLA-B, HLA-C
human-chimp; class II DQA1 / DQB1 / DRB1 / DRB5 human-bonobo and human-Bornean orangutan). T2 HOLDS as registered (8.3x, 8.2x)
and my prediction was wrong, but the excess is mostly an artefact: half the human-chimp non-MHC shared sites are in tandem-repeat
coding genes (MUC4, C17orf97, MUC2, MUC21, DSPP), and every non-MHC haplotype candidate is one of these or PSG9. The bar did not
foresee repeat-unit misalignment. Unexamined: 30 human-chimp genes with 1-2 shared sites (~4x chance), immune genes among them
(OAS1, LILRB3 / 5, KIR2DL1, TNFRSF13B, RAET1G). Human-orangutan shares as much as human-chimp, which a real TSP signal would not.

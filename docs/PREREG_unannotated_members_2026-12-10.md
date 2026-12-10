# PREREG: expressed unannotated family members (row 2316, 2026-12-10, user goal)

Written before any table of this row exists. The six pipeline runs were submitted first (jobs 4595588-4595594);
none of their family tables was opened before this file was written.

## Question
A use of Rustle beyond assembly: a transcribed locus with no gene in the species' annotation, which the family
layers (multi-copy family of the `families` stage, or gene family of the protein tier) place in a family with a
named member, is reported as an unannotated family member. Is that report right, and does it beat plain alignment?

## Data
Six testis libraries of row 2087 (A119b, OR6737, PTR, PPA, PPY, PAB), run again with ONE recipe at today's defaults:
`all` then `proteins`, driver and bench snapshot of 2026-12-10 in workspace `r2316_unannotated_members/snap`,
`run.sbatch TAG` -> `r2316_unannotated_members/TAG/g.*`. Reason for the rerun: the cached runs of row 2087 predate
the protein tier and the seeding / rescue defaults of 2026-12-07 to 12-09.
Repeat tables: gorilla and human as in row 2231; PTR, PPA, PPY, PAB from GenomeArk (`rm/fetch_rm.sh`, RepeatMasker
of the primary assemblies, RefSeq names through the assembly report; every chromosome length matched). They are
passed with `RUSTLE_PROTEINS_REPEATS`, no sidecar is written beside the shared genomes.

## Definitions (tool `bench/pan_graph/unannotated_members.py`)
- LOCUS = an assembled gene (`gene_id` of `PREFIX.o2.gtf`) with at least one transcript that is not `homology_only`
  (reads of its own). Its family = the family of `PREFIX.proteins.pf.union.copies.tsv` whose row shares the most
  exon bases with it on its strand; tier = `multi-copy` when that row is a row of `PREFIX.fam.copies.tsv`, else `protein`.
- UNANNOTATED in annotation A = no gene or pseudogene of A overlaps the locus span on either strand.
- NAMED member = another locus of the family whose exons overlap, on strand, exons of a gene of A with an approved
  HGNC symbol (LOC and clone names are not names).
- CALL = unannotated locus in a family of two or more loci with at least one named member.
- Repeat share = exon bases of the locus inside the repeat table / exon bases; repeat-dominated = half or more.
- RELATED symbols = same symbol, a shared HGNC gene group, or an Ensembl paralogue pair at any level
  (`related` of `pairscore.py`, by symbol). The family name of a call is RIGHT when the held-out symbol is related
  to at least half of the call's named members (reported beside it: related to any).
- BASELINE: the locus's transcript with most reads, aligned with `minimap2 -x asm20 -c` to the longest transcript of
  every named gene of A; the best-scoring gene wins; right when the held-out symbol is related to it.

## Step (a), description, no bar
Per species, against its RefSeq annotation: loci, unannotated loci, calls; calls by spliced / unspliced, tier and
repeat share.

## Step (b): how independent are the two ape annotations
RefSeq of the five apes is NCBI's own Gnomon annotation (RNA-seq and protein alignments on the ape genome). CAT
(T2T-primates consensus, `genomes/TAG/dl/cat.bed`, gene names in column 13) projects human GENCODE through Cactus
(transMap), adds Liftoff and AUGUSTUS. Different methods, so one is not a copy of the other; both lean on similarity
to known human genes, so a locus missing from both is judged by neither, and the held-out set is tilted towards
conserved genes. Reading: independent enough to judge a family NAME, not to count how many real genes are missed.
Human is different: CHM13 RefSeq and CHM13 GENCODE are both projections (row 2279), so human gets the leave-one-out
test instead. HG002 is not run (its genome has its own annotation and no run with the protein tier at this recipe).

## Step (c): bars
H = held-out test on the five apes, both directions pooled (visible RefSeq / judged by CAT, visible CAT / judged by
RefSeq). A call is judgeable when a gene of the held-out annotation with an HGNC symbol overlaps its exons on strand.
- **U1** precision of the family name over judgeable calls >= 0.80.
- **U2** of the held-out expressed family members (unannotated loci whose held-out symbol has a related named gene in
  the visible annotation), the share returned as a call with the right name >= 0.50.
- **U3** repeat-dominated share of the calls of step (a) <= 0.20.
- **U4** the family route is not below the baseline: precision >= baseline - 0.02 and returned share >= baseline - 0.02
  on the same loci.
A direction with fewer than 30 judgeable calls is reported, not judged.
L = leave-one-gene-out on A119b (CHM13 RefSeq): every expressed locus on a named gene g is treated as unannotated
(g and genes with g's symbol are removed from the named members and from the baseline's targets).
- **L1** precision >= 0.80; **L2** returned with the right name >= 0.50 of the loci whose gene has a related named
  gene; **L3** not below the baseline (as U4).

## Predictions (stated first)
U1 holds (about 0.85). U2 FAILS (about 0.35: a relative must itself be expressed and within reach of the tiers).
U3 holds narrowly (about 0.15). U4: precision holds, returned share FAILS (plain alignment against a whole
annotation reaches more; rows 2103, 2249 went that way). L1 holds (about 0.90), L2 holds (about 0.60), L3 as U4.

## What a result means
All of U1, U2, U4 hold: "family-aware annotation of new genomes" is a use that can be claimed, with the table as an
opt-in report. U1 holds and U4 fails on returned share: the report is right but adds nothing over alignment to an
annotation; what it can still say is the part alignment cannot (no annotation needed for the family, tier label).
U1 fails: not a use. No default changes either way.

## Not reopened
Silent copies, carried junctions as gene models, the five closed evidence lines for candidate rows, graph recruiting
(rows 2103, 2198, 2221), identity thresholds for candidates.

## Amendment 1 (2026-12-10, before any table of the six runs; found in the plumbing test on WTC11 r1, a sample outside the test)
The baseline as first written was unfair in the leave-one-out test: minimap2 keeps a secondary only above 0.8 of the
best score, so behind a gene's own transcript its relatives were dropped (761 of 14,526 loci had any other gene), and
the other genes it did report were mostly genes lying on the same locus (read-through, shared exons), not relatives.
Changed: `-p 0.1 -N 50`, and a gene whose span overlaps the locus is not a baseline answer. Nothing else changes.

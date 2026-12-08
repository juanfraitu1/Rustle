# PREREG, step 0: haplotype-resolved isoforms at single-copy genes (2026-12-08, row 2212)

User (2026-12-08, after the survey of Strainy-style clustering): try the one untested place, separating the two haplotypes
of an ordinary single-copy gene from the reads' linked variant sites, and ask whether isoform use differs by haplotype.
Written before any number. Step 0: descriptive, three chromosomes, nothing becomes a default.

**Data.** HG002 Kinnex on CHM13 (`reads/HSA/HG002_kinnex.t2t.bam` + its score table, assembly
`r1931_hg002_sequences/hg/g.final.gtf`), chr20-22. Single-copy = gene not overlapping any family locus of that run
(`g.fam.loci.tsv`) and alone in its tie group.
**Clustering (existing code, no new method).** `locus_sequences.py --dump`: per locus and isoform the sequences IsoCon's
ported test keeps, each with the non-reference alleles its reads carry together. Per locus, sequences sharing >= half of
the smaller one's linked sites are merged (`linked_divergence.merge`, the Strainy-like step of row 2010); sequences equal to
the reference form one cluster. A haplotype cluster needs >= 5 reads.
**Truth.** Each clustered read is aligned to HG002's maternal and paternal assemblies (`r1776_hg002_room/{mat,pat}.mmi`);
fewer differences (substitutions + insertion + deletion events of the primary) = its haplotype; equal = undecided.

**Predictions.**
- S1 (reach): of single-copy loci with >= 20 clustered reads, >= 0.30 show exactly two haplotype clusters.
- S2 (purity): in those loci, pooled over decided reads, >= 0.90 of a cluster's reads carry its majority haplotype, and
  >= 0.80 of the loci have clusters with opposite majorities.
- S3 (isoform use by haplotype): among two-cluster loci with >= 2 isoforms of >= 5 reads, isoform x cluster is tested
  (chi-square, Bonferroni at 0.05). Predicted: under 0.05 of tested loci significant; of those, >= 0.80 also significant
  when the reads are grouped by the truth instead of the clusters.
- Reported beside: loci where the truth itself shows both haplotypes (>= 5 decided reads each) and the share of them the
  clusters split (recall of the clustering).

**Reading.** S2 failing = the clusters are not haplotypes; stop. S2 holding with S3's count near zero = it works but finds
little; S3 with a real count = a candidate product (allele-specific isoforms), to be judged on a fresh sample.
Limits: one individual, three chromosomes; chrX absent from the paternal assembly (not in the chromosomes used); the
truth by differences favours neither parent only where the read covers a heterozygous site. Cost: under 2 node-hours.

## Result (2026-12-08, job 4564002, 807 s): the clusters as built are NOT clean haplotypes; the signal exists in the truth

4,863 single-copy transcripts on chr20-22; 629 loci with >= 20 clustered reads (195,350 reads).

| claim | bar | result | |
|---|---|---|---|
| S1 two haplotype clusters | >= 0.30 | 214 of 629 = 0.340 | holds |
| S2 pooled purity | >= 0.90 | 30,187 of 37,720 = 0.800 | FAILS |
| S2 opposite majorities | >= 0.80 | 135 of 167 = 0.808 | holds |
| S3 significant isoform x cluster | < 0.05 | 68 of 122 = 0.557 | FAILS |
| S3 confirmed by the truth grouping | >= 0.80 | 12 of 68 = 0.18 | FAILS |

- Clusters: one 240, two 214, three or more 175 loci. In 47 two-cluster loci one cluster had no decided read.
- Recall: the truth shows both haplotypes in 401 loci; the clusters split 165 of them (0.411).
- Why S3 fails (read from the table, not tested): the sequences are decided PER ISOFORM, so a variant is called in the
  isoforms deep enough to show it and its reads in thinner isoforms fall into the reference cluster. Cluster and isoform
  are then tied by construction; in 65 of 214 two-cluster loci the smaller cluster holds under 0.10 of the reads.
- Post hoc, not registered: grouping reads by the TRUTH, 37 of 313 testable loci (0.12) use their isoforms differently
  by haplotype (Bonferroni; 89 at unadjusted p < 0.01). 103,270 reads decided, 87,376 undecided (no heterozygous site covered).
- Reading: this row says the existing per-isoform sequences cannot be reused as haplotypes. It does not say the idea
  fails: a clustering per LOCUS (reads assigned by their alleles at the linked sites, across isoforms) was not built.
  Next step, if wanted, is that clustering, judged on fresh chromosomes with the same truth and S2 / S3 bars.

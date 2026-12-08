# PREREG: haplotypes per gene from linked sites across isoforms, isoform use and allele-specific junctions (2026-12-08, row 2213)

User (2026-12-08, after row 2212): build the per-gene clustering even though it is outside the thesis, and include
allele-specific junctions (longcallR's Fisher test). Written before any number; rules fixed here, judged once on chromosomes
not used in row 2212. Nothing becomes a default.

**Data.** HG002 Kinnex on CHM13, chr16-19 (fresh). Genes of `r1931_hg002_sequences/hg/g.final.gtf` not overlapping a family
locus. Reads = primary records with mapping quality >= 20 overlapping exactly one such gene; at most about 2,000 per gene
(kept by a hash of the read name). Genes with >= 20 reads.
**Method (`bench/o2_families/hap_phase.py`, new, no annotation, no assembly of the individual).**
1. Site = a substitution carried by >= 5 reads, with >= 12 reads covering it and the substitution on 0.2-0.8 of them.
   Indels are not used (row 2182: recurrent indels are errors).
2. Linkage between two sites = reads with the same allele pattern at both (both changed or both reference) minus reads with
   opposite patterns. Sites are phased greedily from the best covered one: the next site is the one most strongly linked to
   the phased ones (|sum| >= 3), with the sign of that sum; sites never linked are left out. This is the two-cluster case of
   the correlation Strainy clusters on.
3. A read's haplotype = the sign of its summed phased alleles; zero or no phased site = unassigned. Isoforms play no part.
4. Isoform use by haplotype: chi-square on isoform (intron chain, >= 5 reads) x haplotype, Bonferroni at 0.05 (as row 2212).
5. Allele-specific junctions: per intron, reads spanning it split into using / not using, by haplotype, Fisher exact,
   Benjamini-Hochberg over all tests; a call needs q < 0.05 and |difference in usage| >= 0.3 (`bench/asj_o2/asj_o2.py`
   `junction_tests` + `bh`, the test longcallR applies).
**Truth.** As row 2212: each read against HG002's maternal and paternal assemblies, fewer differences wins, equal = undecided.

**Bars.**
- H1 purity: in genes with two haplotypes of >= 5 reads, >= 0.90 of decided reads carry their cluster's majority parent
  (pooled), and >= 0.90 of the genes have opposite majorities.
- H2 recall: of genes where the truth shows both parents (>= 5 decided reads each), >= 0.60 get two haplotypes.
- H3 isoform use: of genes significant by the clusters, >= 0.80 have p < 0.01 when the same test groups reads by the truth.
- H4 junctions: of junction calls, >= 0.80 are confirmed by the truth grouping (same direction after matching each
  cluster to its majority parent, |difference| >= 0.15, p < 0.05). Counts of calls and genes are reported.
- Reported beside: share of reads assigned, genes with no site, and the same isoform / junction counts from the truth alone.

**Reading.** H1 failing = stop, the clusters are not haplotypes. H1 + H2 holding and H3 / H4 holding = a working
allele-specific isoform / junction report from RNA reads alone, to be repeated on a second individual before any wiring.
Limits: one individual; the truth decides only reads covering a heterozygous site; imprinting or one silent allele gives
one cluster by design. Cost: under 1.5 node-hours.

## Result (2026-12-08, job 4564096, 952 s): ALL FOUR BARS HOLD

2,046 single-copy genes with >= 20 reads on chr16-19, 1,088,620 reads.

| bar | needed | result | |
|---|---|---|---|
| H1 purity | >= 0.90 | 440,157 of 443,358 = 0.993 | holds |
| H1 opposite majorities | >= 0.90 | 1,213 of 1,243 = 0.976 | holds |
| H2 recall | >= 0.60 | 1,262 of 1,464 = 0.862 | holds |
| H3 isoform use confirmed by the truth | >= 0.80 | 39 of 42 = 0.929 | holds |
| H4 junction calls confirmed by the truth | >= 0.80 | 43 of 45 = 0.956 | holds |

- Two haplotypes in 1,334 genes; no phased site in 684; in 91 one cluster had no decided read. Reads assigned 457,081
  (0.42); the rest cover no phased site.
- Isoform use: 798 genes tested, 42 significant (truth alone: 939 tested, 42 significant).
- Junctions: 15,938 tests, 45 calls in 26 genes (truth alone: 204 tests at q < 0.05 of 19,636, without the 0.3 floor on the
  difference, so not the same count).
- Post hoc: 6 of the 45 calls are pairs of the same intron end shifted by <= 10 bp (e.g. chr17:38,497,350 / 38,497,355,
  one haplotype each). The truth confirms that they follow the haplotype; it cannot tell a real splice-site change from a
  small insertion or deletion of one haplotype beside the junction that moves the aligned boundary. Not resolved here.
- Reading: with reads alone, clustering per gene across isoforms gives haplotypes (row 2212's failure was the per-isoform
  step), and both reports built on them agree with the individual's own assemblies. One individual; before any wiring,
  repeat on a second individual with haplotype assemblies (gorilla KB3781), and read the shifted pairs against the DNA.

## Amendment 1 (2026-12-08, before any number): second individual, gorilla KB3781

User: "lets repeat in other individual". Same script, same rules, same four bars H1-H4, nothing retuned.
Gorilla fibroblast KB3781 on the gorilla reference (`reads/GGO/GGO_KB3781_fib_mm.bam`; the reference is this individual's
own assembly, so reference alleles are one of its haplotypes), genes of `r1928_real_haplotypes/kb/g.final.gtf` outside its
family loci, all 23 autosomes (X and Y left out: the parents' assemblies differ there by design). Truth: its maternal and
paternal assemblies (`o2contested/haps/KB3781.{mat,pat}.mmi`). Also reported: junction calls that are pairs of one intron
end shifted by <= 10 bp. Limit known beforehand: a fibroblast sample is shallower than HG002 Kinnex, so fewer genes reach
20 reads and fewer junctions are testable; the bars are shares and stay. Cost: under 1.5 node-hours.

### Result of amendment 1 (2026-12-08, job 4564149, 2,506 s): ALL FOUR BARS HOLD on the second individual

Gorilla KB3781, 23 autosomes: 9,591 single-copy genes with >= 20 reads, 4,638,023 reads.

| bar | needed | HG002 (chr16-19) | KB3781 (autosomes) |
|---|---|---|---|
| H1 purity | >= 0.90 | 0.993 | 2,783,548 of 2,788,622 = 0.998 |
| H1 opposite majorities | >= 0.90 | 0.976 | 6,799 of 6,859 = 0.991 |
| H2 recall | >= 0.60 | 0.862 | 6,856 of 7,682 = 0.892 |
| H3 isoform use confirmed | >= 0.80 | 39 of 42 = 0.929 | 191 of 197 = 0.970 |
| H4 junction calls confirmed | >= 0.80 | 43 of 45 = 0.956 | 358 of 400 = 0.895 |

- Two haplotypes in 6,980 genes; no phased site in 2,553; 0.61 of reads assigned. Isoform use tested in 5,182 genes;
  junctions: 95,388 tests, 400 calls in 183 genes.
- Shifted pairs (one intron end <= 10 bp apart, one haplotype each): 18 of 400 calls (HG002 6 of 45). Still not read
  against the DNA.
- Reading: the result repeats on a second individual of another species with nothing retuned. Still open: the shifted
  pairs; a tissue with allele-specific expression expected (testis); wiring is the user's call.

## Amendment 2 (2026-12-08, before any number): the shifted pairs against the DNA, and a read-level check

User: read the shifted pairs against the two parental assemblies; and "check if we are doing well in clustering by haplotype".
- **Shifted pairs** (`bench/o2_families/shifted_pairs.py`): for each pair of junction calls of one gene that share one
  intron end and differ by <= 10 bp at the other, the reference window (150 bp each side) is aligned to the maternal and
  the paternal assembly; a difference present on one parent only is heterozygous. Classes: `indel` = a heterozygous
  insertion / deletion within 12 bp of the shifted ends (the boundary may have moved in coordinates only; also noted when its
  length equals the shift); `site` = no such indel but a heterozygous substitution within 3 bp of a shifted end (a changed
  splice site); `none` = neither. Descriptive. Prediction: at least half are `indel`.
- **Read level** (descriptive, both individuals, existing files): of the reads the truth decides, the share the clustering
  assigns, and of those the share on the right parent (cluster matched to its majority parent); the same within genes where
  the truth shows both parents. Gene-level purity and recall are H1 / H2 above.

### Result of amendment 2 (2026-12-08, job 4564389, 145 s)

**Shifted pairs: the prediction (at least half `indel`) FAILS; none is an indel.**

| | pairs | `site` | `indel` | `none` |
|---|---|---|---|---|
| HG002 chr16-19 | 3 | 1 | 0 | 2 |
| KB3781 autosomes | 9 | 6 | 0 | 3 |

Seven of twelve carry a heterozygous substitution within 3 bp of a shifted end (a changed splice site). Of the five
`none`, two have a heterozygous substitution 5-6 bp from the end (outside the 3 bp window), three have no heterozygous
difference within 15 bp. No pair is explained by an insertion or deletion beside the junction, so the shifted calls are
kept as calls.

**Read level (descriptive).**

| | reads the truth decides | assigned by the clustering | of those on the right parent | reads the truth cannot decide, assigned |
|---|---|---|---|---|
| HG002 chr16-19 | 527,760 | 443,641 = 0.841 | 0.993 | 13,440 of 560,860 |
| KB3781 autosomes | 3,051,042 | 2,789,429 = 0.914 | 0.998 | 26,361 of 1,586,981 |

Within genes where the truth shows both parents the shares are the same to the third digit (0.847 / 0.993; 0.919 / 0.998).
The clustering leaves 8-16 % of decidable reads unassigned (sites below the 5-read or 0.2-0.8 rule, or not linked).

## Wired as a default (user, 2026-12-08)

User: "lets wire this as default, I think it will be important later specially if my advisor wants me to make any
differential analysis between species or between tissues." Stage `haplotypes` of `tools/rustle_pipeline.sh`, run by `all`
after the last stage (`RUSTLE_HAPLOTYPES=0` = off; skipped with a message when the pipeline's Python lacks pysam / scipy /
numpy): `hap_phase.py report` -> `PREFIX.hap.reads.tsv.gz`, `PREFIX.hap.genes.tsv`, `PREFIX.hap.junctions.tsv`.
End to end on KB3781 (job 4564403): 308 s at 72 threads; 9,939 genes with >= 20 reads (all contigs, X / Y included), two
haplotypes in 7,002, isoform use differs in 205 of 5,241, 425 allele-specific junctions of 97,397 tested. Test
`haplotypes_reads_the_final_assembly_and_the_family_loci`; the driver's 29 dispatch tests pass.
Not done: a whole `all` run with the stage in it; X / Y were not judged (a male's X genes give one cluster); haplotype
numbers are per gene, so nothing is phased across genes; a comparison between samples (the differential analysis) is not built.

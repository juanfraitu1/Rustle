# PREREG row 2012: reads whose "intron" is a tandem-repeat length difference, repaired before assembly

2026-11-30. Workspace `r2012_tandem_gap_repair`. Written before any assembly of a repaired BAM was run.

## Why

Step 0 of the same day (descriptive, workspace `palindrome_tandem_step0_2026-11-30`, OR6737 and KB3781): where the sample has
fewer units of a tandem repeat than the reference, minimap2 writes the missing units as an N operation without splice sites.
Such gaps copy their own flanks (share of the gap's 11-mers found in the flanks >= 0.5) at 427 of 8,230 recurrent
non-canonical N sites on OR6737 and 349 of 19,932 on KB3781, against 0.18% / 0.13% of canonical introns. In coding sequence
their lengths are multiples of 3 (69 of 82, 88 of 95). On KB3781's own haplotypes 79 of 95 such sites are on exactly one
haplotype: length alleles, not splicing. The strict junction gate drops the reads: on OR6737 2,982 of the 8,101 reads with
such a gap (sites with >= 5 reads) end as "non-canonical junction", and 138 of 304 sites have no read in any transcript.
The open item "strongly supported non-canonical junctions" (GOLGA6L2, GOLGA6L22 on A119b) is partly this class.
User, 2026-11-30: run the pre-registered test of the repair.

## The rule (frozen; `bench/famcmp/tandem_gaps.py repair`)

Per alignment record, an N operation of <= 10 kb whose ends are not GT-AG / GC-AG / AT-AC on either strand and whose 11-mers
occur in its flanks (each flank as long as the gap, 100 to 2,000 bases) for a share >= 0.5 is rewritten as a deletion: the
exon runs through, at the reference length. No read count, no annotation, no second sample. Canonical introns are never
touched. The thresholds are those of the step 0 and are not tuned here.

## Arms

`rustle_pipeline.sh assemble` at today's defaults, one snapshot of the driver, same binaries:
A = the sample's BAM; B = the repaired BAM (its own score table in the row directory). Judged on `PREFIX.final.gtf`,
multi-exon intron chains; `PREFIX.gtf` is reported beside it.

## Data

Development (the step 0 was made on them; reported, they do not decide): OR6737 gorilla testis, KB3781 gorilla fibroblast,
truth `apetools/GGO.refseq.gtf`, the CAT annotation `r1878_shortexons_truth/cat.ggo.gtf` reported beside it.
Judging (the rule has not seen them, except that three GOLGA loci of A119b were looked at in the step 0; both samples were
used for other rows): A119b human testis and WTC11 replicate 1 on CHM13, truth `ptr_ppa_rules/gffcmp/hsa.ref.gtf`.
OR6737 is the panel-size run (about 40 minutes); the other samples run only if its arm B finishes and rewrites reads.

## Measures and bars (per judging sample, `tandem_gaps.py score`)

NEW = chains of B not in A, LOST = chains of A not in B; annotated = the chain is in the truth.
- **G1 gain:** NEW annotated >= 10.
- **G2 no harm:** LOST annotated <= one third of NEW annotated.
- **G3 precision:** annotated share of NEW >= annotated share of all chains of A minus 0.05.
- **G4 cost:** wall time of arm B including the repair pass <= 2 x arm A.
Reported, no bar: NEW chains with a repaired site inside an exon (the attributable ones), records rewritten, the models at
GOLGA6L2 / GOLGA6L22 on A119b, the development samples on both gorilla annotations.

## Decision rule

**CANDIDATE** for an opt-in switch of `assemble` (a default is the user's call) = G1, G2, G3 and G4 hold on both judging
samples. **HARMLESS, NO GAIN** = G2 holds on both and G1 fails on at least one: the reads are real but add no chains; not
built into the driver. **FAIL** = G2 fails on a judging sample.

## Predictions (mine)

Heterozygous sites already have the reference-length allele assembled, so most rewritten reads add support, not chains.
G1 holds on A119b (30-80 annotated new chains), fails or is marginal on WTC11 (under 20). G2 holds on both. G3 holds on A119b,
uncertain on WTC11 (few chains). G4 holds on WTC11 and may fail on A119b (the rewrite is a Python pass over a 96 GB BAM).
Expected verdict: HARMLESS, NO GAIN, by WTC11.

## Limits

RefSeq truths are incomplete, and a repaired transcript is annotated only if the annotation has the reference-length form.
A length allele cannot be written in a GTF: the repair restores the reference structure and says nothing about the allele.
The 11-mer test misses repeats with diverged units (GOLGA6L2's top site scored 0.21) and canonical-looking gaps.
Families, labels and the multi-copy stage on repaired reads are not judged.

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

## Result (2026-11-30, jobs 4526672 / 4526707 / 4526708 / 4526709)

**NOT A CANDIDATE: the precision bar G3 fails on both judging samples.** G1, G2 and G4 hold on both, so no chain is
harmed, but the outcome is none of the three registered verdicts (the rule had no case for "gain and no harm, imprecise");
it is reported as it stands and nothing is built into the driver.

`PREFIX.final.gtf`, multi-exon chains; annotated = RefSeq (`hsa.ref.gtf` / `GGO.refseq.gtf`):

| sample | sites / records rewritten | chains A (annotated share) | NEW (annotated) | LOST (annotated) | G1 | G2 | G3 | wall A / B incl. repair |
|---|---|---|---|---|---|---|---|---|
| WTC11 r1 (judging) | 34,159 / 434,108 | 41,847 (0.599) | 68 (16 = 0.24) | 5 (1) | holds | holds | fails | 401 s / 647 s (1.61x) |
| A119b (judging) | 1,383,223 / 4,958,492 | 147,989 (0.236) | 1,717 (28 = 0.016) | 47 (2) | holds | holds | fails | 2,720 s / 5,272 s (1.94x) |
| OR6737 (development) | 60,835 / 134,807 | 57,859 (0.420) | 146 (30 = 0.21) | 9 (0) | holds | holds | fails | 531 s / 818 s |
| KB3781 (development) | 35,644 / 221,450 | 53,175 (0.440) | 34 (8 = 0.24) | 5 (1) | fails | holds | fails | 1,282 s / 2,014 s |

On `PREFIX.gtf` the verdicts are the same (A119b: NEW 1,836, 22 annotated, LOST 116, 2 annotated). CAT annotation on the
gorillas: OR6737 NEW 16 annotated, LOST 1; KB3781 NEW 1 annotated. Nearly every NEW chain has a repaired site inside an
exon (68 of 68, 1,706 of 1,717, 144 of 146): the change is the repair's.

Reported, no bar:
- Almost all rewritten records are secondary alignments (A119b 4,836,041 of 4,958,492; OR6737 128,392 of 134,807), and most
  sites have one record (A119b 865,162 of 1,383,223). The frozen rule has no read count; the step 0 counted recurrent sites only.
- GOLGA6L2 (A119b): 6 transcripts in A, 9 in B; GOLGA6L22: 1 and 1. 455 and 779 repaired sites lie in the two loci.

Post hoc (not registered, `posthoc.py`, `a1.where.txt`):
- A119b: 1,163 of the 1,717 NEW chains lie in chr13:13-16 Mb and chr21:7-11 Mb (acrocentric short arms), median 2 exons,
  median 765 records at the repaired site; 1,613 have an unannotated intron. The repair mostly lets satellite-array reads
  through the junction gate there; it is not a gain in gene models.
- WTC11: of 68 NEW chains 33 have an unannotated intron, 16 are annotated, 9 are a contiguous part of an annotated chain,
  6 a new combination, and in 4 the repaired gap is an ANNOTATED intron (the repair removed a real intron; A119b 7).
- Annotated chains gained per sample are 16 to 30 against 25,000 to 35,000 annotated chains in the base: under 0.1%.

Predictions against the result: G1 on WTC11 predicted to fail, it holds (16); A119b predicted 30-80 annotated NEW, it is 28;
G3 predicted to hold on A119b, it fails by a wide margin; G2 and G4 as predicted. The expected verdict (HARMLESS, NO GAIN)
was wrong in its reason: there is a small gain, and it comes with three to sixty times as many unannotated chains.

Not tested: the rule with a read-count floor, primaries only, or acrocentric arms excluded (each would be a new rule and a
new row); whether the unannotated NEW chains are real transcripts; families and labels on repaired reads.

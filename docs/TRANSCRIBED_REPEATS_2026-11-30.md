# Palindromes and tandem repeats inside transcripts: can they be modelled better? (2026-11-30, step 0 + register 2012)

User's goal: figure out whether palindromic regions or tandem repeats that are expressed could be modelled better.
Answer in one line: **palindrome arms need no new model; tandem-repeat length differences inside transcripts are real
alleles that the assembler drops as "non-canonical junctions", and the one repair that follows from that was tested
(row 2012) and is not a candidate.** Tandem gene ARRAYS are a different question, see `TANDEM_ARRAYS_2026-11-19.md`.

Step 0 is descriptive (no bar, no register row): OR6737 gorilla testis and KB3781 gorilla fibroblast, runs at the defaults of
2026-11-23. Code `bench/transcribed_repeats/` (`step0.py scan`, `analyse.py`, `mirror.py`, `follow.py pick|prov|hap`);
workspace `palindrome_tandem_step0_2026-11-30` (`{or,kb}.report.txt`, `or.prov.txt`, `kb.hap.txt`, `kb.hap_sites.tsv`).
The test of the repair: `PREREG_tandem_gap_repair_2026-11-30.md`, `bench/famcmp/tandem_gaps.py`, workspace
`r2012_tandem_gap_repair`. Numbers are OR6737 / KB3781 unless said.

## Palindromes (inverted pairs of tied places on one contig): no lever

A near-tied read (a second alignment within 10 of the best chaining score) counts as palindromic when the partner is on the
same contig in the other orientation.
- 33% / 8% of near-tied reads have an inverted partner on the same contig; 45% / 56% a direct one.
- 160 / 91 inverted pairs of places have >= 5 such reads, mostly on chrX (MAGEA9, EOLA1/2, IKBKG, DMRTC1B).
- The multi-copy mode already has transcripts at both arms for 144 of the 160 (OR6737).
- Isoforms present at one arm only are carried by reads that do NOT tie (748 of 834 on OR6737): the arms differ there.
  One-sided isoforms with >= 2 tied full-length reads that are all exact ties: 1 / 7.
So "complete the mirror arm" would add one to seven transcripts per sample: not offered. What is left is a label: the
orientation (inverted / direct) of a tied pair of places, which the mode does not print today.

## Tandem repeats inside a transcript: length alleles read as introns

Where the sample has fewer units of a repeat than the reference, minimap2 `splice:hq` writes the missing units as an N
operation without splice sites; where it has more, as an insertion. Test for "this gap is a repeat unit": the share of the
gap's 11-mers found in its own flanks (each flank as long as the gap, 100 to 2,000 bases) is >= 0.5.
- Control, canonical introns: 0.18% / 0.13% pass.
- Recurrent (>= 2 reads) non-canonical N of <= 10 kb: 427 of 8,230 / 349 of 19,932 pass. Insertions >= 30 bp: 664 of 1,031 /
  562 of 1,148.
- In coding sequence the lengths are multiples of 3: N sites 69 of 82 / 88 of 95; insertions 143 of 176 / 73 of 120 (chance 1/3).
- KB3781 against its own two haplotypes: 79 of 95 N sites, 101 of 117 insertion sites and 5 of 6 deletions are on exactly one
  haplotype (reads of one haplotype all carry it, reads of the other none). These are heterozygous length alleles; 12 N
  sites are on neither haplotype (not explained).
- What the assembler does with them (OR6737, read provenance, sites with >= 5 reads): of 8,101 reads with such a gap 2,982
  (37%) end as "none: non-canonical junction"; 0 of 139 contraction sites are written as an intron (correct); at 138 of 304
  sites no read is carried by any transcript. Expansions are carried: an insertion does not show in a GTF.
- A119b spot check of the open item "strongly supported non-canonical junctions": GOLGA6L22 7 of 8 non-canonical sites pass,
  GOLGA6L2 19 of 32 (its top site, 229 reads, scores 0.21: diverged units), GOLGA8Q 0 of 2. The item is this class only in part.

## The repair, tested (row 2012): not a candidate

Rule: before assembly, a non-canonical N of <= 10 kb that passes the test is rewritten as a deletion, so the exon runs
through at the reference length. Every alignment record, no read count. Judged on two human samples the rule had not seen.

| sample | NEW chains (annotated) | LOST chains (annotated) | annotated share of NEW vs of the base | wall vs base |
|---|---|---|---|---|
| WTC11 r1 (judging) | 68 (16) | 5 (1) | 0.24 vs 0.60 | 1.61x |
| A119b (judging) | 1,717 (28) | 47 (2) | 0.016 vs 0.24 | 1.94x |
| OR6737 (development) | 146 (30) | 9 (0) | 0.21 vs 0.42 | 1.54x |
| KB3781 (development) | 34 (8) | 5 (1) | 0.24 vs 0.44 | 1.57x |

The gain, no-harm and cost bars hold on both judging samples; the precision bar fails on both. The annotated gain is under
0.1% of the base's annotated chains on every sample. About 97% of the rewritten records are secondary alignments and most
sites have a single record. Post hoc: 1,163 of A119b's 1,717 new chains lie on the acrocentric short arms (chr13:13-16 Mb,
chr21:7-11 Mb), two-exon chains from satellite reads now let through the junction gate; 4 (WTC11) / 7 (A119b) new chains come
from a repaired gap that is an annotated intron. GOLGA6L2 goes from 6 to 9 transcripts, GOLGA6L22 stays at 1.
Nothing is built into the driver.

## What this leaves

- My reading of the small gain: the reads are real and the alleles are real, but the reference-length transcript is nearly always assembled already from
  the other haplotype or from reads without the gap: the dropped reads cost support, not chains.
- A length allele cannot be written in a GTF. Reporting it would be a per-transcript note ("repeat shorter by N units in
  M reads"), not a model: not built, not tested.
- Not tested: the repair with a read-count floor or on primary alignments only (each a new rule and a new register row);
  whether the unannotated new chains are real; samples other than the four above; the 11-mer test misses diverged units.

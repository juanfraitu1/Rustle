# PREREG: comparison between samples on top of the haplotypes stage (2026-12-08, row 2214)

User goal of 2026-12-08 (three parts, below). Written before any number. No default is changed: the comparison is a
bench script (`bench/o2_families/hap_compare.py`), and the two extra tables it needs from each sample
(`hap_phase.py report ... --extra`: `PREFIX.hap.sites.tsv` = phased sites with the haplotype of the changed base,
`PREFIX.hap.usage.tsv` = per intron the reads using it of those spanning it, all reads and per haplotype) are NOT written
by the pipeline's stage. Only existing runs and BAMs. Cost: under 1.5 node-hours, one job.

Common to all parts: the samples of one comparison are read on the SAME gene models (one sample's `final.gtf` and family
loci), because gene ids are per assembly. A junction = an intron by coordinates. Differential test = Fisher exact on
(using, spanning but not using) between two samples, junctions with >= 10 spanning reads in both and some variation,
Benjamini-Hochberg, call at q < 0.05 and a difference in usage >= 0.3 (the rule of the junction calls of row 2213).

## Part 1: same individual (WTC11 replicates r1, r2, r3; gene models of r3, `r2104_family_transfer/wtc3`)
- Haplotypes of a gene are matched between two samples by their shared phased sites (same position and changed base):
  the same numbering when most shared sites put the changed base on the same haplotype, swapped when most do not;
  no shared site or an even split = not matched.
- **M1 (user's bar): of genes with two haplotypes in both replicates, >= 0.95 are matched**, each of the three pairs.
- M1b (added): of genes with >= 2 shared sites, >= 0.95 have ALL shared sites agreeing (a match is not a coin flip).
- **R1: a junction call of one replicate repeats in another** when, in the other replicate with matched haplotypes, both
  haplotypes span it, Fisher p < 0.05, the same direction and a difference >= 0.15. The share of testable calls is
  reported per ordered pair; predicted >= 0.80.
- **D1 (false-call control): between replicates the differential test calls under 0.005 of its tests**, pooled usage and
  usage per matched haplotype, each pair.
- Table per pair: gene, junction, usage per haplotype per sample in one numbering, the calls, the differential flags.

## Part 2: two individuals of one species (gorilla testis OR6737 = A, fibroblast KB3781 = B; gene models of OR6737, `r2104_family_transfer/or`)
Haplotypes are not matched. (a) per junction with a call in either: allele-specific in both, or in one only with the other
tested and not called, or in one only and not testable in the other. (b) D2 = the pooled differential test.
**Tissue and individual are confounded: a difference here is testis v fibroblast, or animal v animal, or both.**
Prediction: D2's share is at least ten times D1's pooled share; no bar.

## Part 3: between species, step 0 (count only, no test)
Junction calls of human WTC11 r3 (CHM13) and of chimpanzee testis `PTR_mm` (own gene models, no family table exists for
that run, so its family genes are not left out). For each call the two intron ends (200 bp windows of the own genome) are
aligned to the other species' genome (`minimap2 -x asm20`); placed = both ends aligned at mapping quality >= 20, on the same
sequence and strand, at 0.5-2 x the intron's length from each other. P3 = placed / calls, both directions. Predicted >= 0.80.

Limits known beforehand: WTC11 has no parental assemblies, so part 1 has no truth (agreement between replicates only);
gene models of one sample hide genes only the other expresses; part 3 says nothing about whether the junction is used or
allele-specific in the other species.

## Result (2026-12-08, job 4564465, 644 s)

Per sample (genes with >= 20 reads / with two haplotypes / junction calls): WTC11 r1 9,068 / 4,837 / 102; r2 7,983 / 3,738 /
58; r3 9,370 / 4,884 / 107; gorilla OR6737 10,675 / 7,498 / 371; KB3781 9,744 / 6,946 / 402; chimpanzee testis 8,777 / 4,494 / 156.

### The one table: what repeats, what differs, what could not be compared

| part | question | bar or prediction | result | |
|---|---|---|---|---|
| 1 | haplotypes matched between replicates (M1) | >= 0.95 | r1-r2 3,567 of 3,620 = 0.985; r1-r3 4,430 of 4,507 = 0.983; r2-r3 3,579 of 3,628 = 0.986 | HOLDS |
| 1 | all shared sites agree, genes with >= 2 (M1b, added) | >= 0.95 | 0.959; 0.946; 0.961 | fails on r1-r3 by 0.004 |
| 1 | a junction call repeats in the other replicate (R1) | reported; predicted >= 0.80 | r1 in r2 70 of 89 = 0.787; r2 in r1 56 of 57 = 0.982; r1 in r3 95 of 102 = 0.931; r3 in r1 99 of 103 = 0.961; r2 in r3 57 of 58 = 0.983; r3 in r2 79 of 93 = 0.849 | repeats; prediction missed once (into the shallow r2) |
| 1 | differential calls between replicates, pooled (D1) | < 0.005 | 21 of 82,344; 0 of 107,408; 8 of 83,550 (at most 0.00026) | HOLDS |
| 1 | the same per matched haplotype (D1) | < 0.005 | 7 of 56,232; 6 of 86,398; 3 of 56,757 (at most 0.00012) | HOLDS |
| 1 | could not be compared | | not matched: 53, 77, 49 genes (no shared site or an even split); calls in a gene not matched or a junction absent in the other: 13 + 1, 0 + 4, 0 + 14 | |
| 2 | allele-specific in both gorilla samples | none | 50 junctions (calls: testis 371, fibroblast 402) | |
| 2 | allele-specific in one, tested in the other without a call | none | testis only 84; fibroblast only 166 | differs |
| 2 | allele-specific in one, not testable in the other | none | testis only 237; fibroblast only 186 | could not be compared |
| 2 | differential usage testis v fibroblast, pooled (D2) | predicted >= 10 x D1 | 1,500 of 110,361 = 0.0136 = 52 x the largest replicate rate | prediction holds |
| 2 | junctions in one sample's table only | | testis 47,368; fibroblast 40,029 (122,106 in both) | could not be compared |
| 3 | human calls with both ends on the chimpanzee genome | predicted >= 0.80 | 78 of 107 = 0.729 | prediction FAILS |
| 3 | chimpanzee calls with both ends on the human genome | predicted >= 0.80 | 111 of 156 = 0.712 | prediction FAILS |
| 3 | not placed, by reason | | human: an end at mapping quality < 20: 19, not aligned 2, other distance 4, other sequence or strand 4; chimpanzee: 40, 2, 3, 0 | could not be compared |

### Reading
- Part 1: the user's two bars hold (matching, false-call control). Between replicates the differential test calls at most
  26 per 100,000 tests, so a call of this test between other samples is not replicate noise. A junction call repeats in
  0.79-0.98 of the cases where the other replicate can test it; the two lowest shares are calls looked for in r2, the
  replicate with half the reads. M1b fails by a hair on one pair: in about 5 % of genes with several shared sites one
  site is phased the other way in the other replicate (not examined further).
- Part 2: **tissue and individual are confounded** (OR6737 testis, KB3781 fibroblast, two animals). 1.4 % of tested
  junctions differ in usage, 52 x the replicate rate; that says testis and fibroblast of two gorillas differ, not which
  of the two causes it. Allele-specific calls mostly cannot be compared: of 773 calls, 50 are shared, 250 are tested in
  the other sample without a call, 423 are not testable there. No haplotype is matched across the two animals, so the 50
  shared calls say "allele-specific in both", not "the same allele".
- Part 3: about 0.72 of calls can be placed on the other species' genome with 200 bp windows. Most failures are an end
  aligned at low mapping quality, i.e. the window is too short or repeated, not a junction that does not exist there.
  Longer windows or a whole-genome alignment were not tried (step 0 only, as asked).

### For the user to decide (no default was changed)
1. Whether the pipeline's `haplotypes` stage should also write `PREFIX.hap.sites.tsv` and `PREFIX.hap.usage.tsv`. Without
   them a sample has to be read again (`hap_phase.py report ... --extra`) before it can be compared.
2. Whether the comparison should become a named stage (it needs two prefixes on the same gene models; today it is
   `bench/o2_families/hap_compare.py same | across`).
3. Whether samples to be compared should be read on one sample's gene models (as here) or on a merged set; the choice
   decides which genes can be compared at all (47,368 and 40,029 junctions were in one gorilla table only).

## Decisions taken (user, 2026-12-08: "lets do all 3")

1. The pipeline's `haplotypes` stage now also writes `PREFIX.hap.sites.tsv` and `PREFIX.hap.usage.tsv` (the driver passes `--extra`).
2. Named stage `hapcompare` (by name only, not part of `all`): second sample = `RUSTLE_HAPCOMPARE_WITH=PREFIX_B,BAM_B`,
   `RUSTLE_HAPCOMPARE_MODE=across` (default) or `same` -> `PREFIX.hapcompare.tsv`, `.log`, `.models.gtf`, `.A.hap.*`, `.B.hap.*`.
3. Both samples are read on MERGED gene models (`hap_compare.py models`: the genes of both assemblies, overlapping spans
   joined, strand ignored), family loci of either sample left out. Consequence: the stage reads both BAMs again; the
   tables of decision 1 are on each sample's own genes and serve a comparison only when the same models were used.

End to end through the driver (job 4564486, 36 threads each, both at once):
- gorilla OR6737 v KB3781, `across`, 519 s: junctions in both usage tables 146,051 (one sample's models: 122,106);
  differential 2,280 of 133,197 = 0.0171; allele-specific calls 459 / 478, in both 50, tested in the other without a
  call 302, not testable 535. Tissue and individual stay confounded.
- WTC11 r1 v r3, `same`, 349 s: matched 4,885 of 4,986 = 0.980; all shared sites agree 0.942; calls repeat 140 of 150 and
  133 of 148; differential pooled 0 of 127,351, per haplotype 12 of 99,473.
The driver's 29 dispatch tests pass. Not done: `hapcompare` has no test of its own; a whole `all` run was not repeated.

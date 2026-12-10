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

## Amendment 1 (2026-12-08, written before any number): the three unchecked points

User: check the ~5 % of genes where a shared site is phased the other way in another replicate, and whether any part 2
or part 3 call is real biology rather than depth. Tables only, plus one alignment with base-level CIGARs (under 0.2 node-hours).
`hap_compare.py discord | power | depth | lifted`.

- **Discordant genes** (WTC11 r1, r2, r3 on r3's models, each pair, the third replicate as referee). Shape: one site,
  a block with one switch point, or scattered. Predictions: A1 at least half are one-site cases; A2 a site phased the
  other way lies at least twice as far from its nearest agreeing site as agreeing sites lie from each other (weak
  linkage); A3 where the referee can say, it sides against r2 (half the reads) in at least 0.6 of the sites of pairs with r2.
- **Part 2, depth** (gorilla, the stage's tables on merged models; WTC11 r1 v r3 as the control). B1: the differential
  call rate of the gorilla pair does not fall with depth (rate at >= 50 spanning reads >= rate at 10-19), and the
  replicate rate stays under 0.0005 in every depth class. B2 (no bar): allele-specific calls of one sample tested in the
  other without a call are split into absent at adequate depth (>= 20 spanning reads per haplotype, difference < 0.1),
  a difference >= 0.15 below the call bar, and too shallow or in between.
  What this cannot give: tissue against individual. Only two gorillas exist here, one tissue each.
- **Part 3, biology** : a placed call's intron, carried over base by base (`minimap2 -c`), is looked up among the used
  junctions of the other species' sample (exact, or within 3 bp at both ends). B3: at least half of the placed calls
  are used junctions there. Tissues differ (WTC11 stem cells, chimpanzee testis), so absence is weak evidence.

### Amendment 1, result (2026-12-08, jobs 4564536 and the rerun of the alignment; `r2214_haplotype_compare/amend1*.out`)

Correction during the run: `minimap2 -c -x asm20` keeps only alignments scoring 200 (a perfect 200 bp window), so the
first lookup saw 2 calls; rerun with `-s 40`.

| check | prediction | result | |
|---|---|---|---|
| discordant genes, of those with >= 2 shared sites | | r1-r2 68 of 2,041 (0.033); r1-r3 127 of 2,779 (0.046); r2-r3 65 of 2,034 (0.032); even splits 15, 23, 15 | |
| A1 one-site cases | >= half | 42 of 68; 71 of 127; 32 of 65 (0.62, 0.56, 0.49) | holds twice, fails once by one gene |
| shape of the rest | | scattered 26, 51, 31; a block with one switch point 0, 5, 2 | blocks are rare |
| A2 distance to the nearest agreeing site, sites the other way v agreeing sites (median bp) | >= 2 x | 58 v 28; 57.5 v 40; 60 v 26 | holds twice, fails once (1.4 x) |
| A3 referee sides against r2 | >= 0.6 | r1-r2: 71 of 126 = 0.56; r2-r3: 78 of 146 = 0.53 | FAILS: no replicate is the one at fault |
| B1 gorilla differential rate by depth (10-19 / 20-49 / >= 50 spanning reads) | does not fall | 336 of 9,128 = 0.037; 829 of 22,540 = 0.037; 1,115 of 101,529 = 0.011 | FAILS as worded (falls at high depth) |
| B1 replicate rate by depth (WTC11 r1 v r3) | < 0.0005 each | 0 of 7,213; 0 of 23,102; 0 of 97,036 | HOLDS |
| size of the gorilla calls | | 2,280 calls in 1,105 genes; difference >= 0.5 in 577; on / off in 40 | |
| B2 testis calls tested in the fibroblast without a call (107) | none | absent at adequate depth 54; a difference >= 0.15 below the bar 32; too shallow or in between 21 | |
| B2 fibroblast calls tested in the testis without a call (195) | none | absent 74; below the bar 75; too shallow 46 | |
| B3 human calls: intron is a used junction in chimpanzee testis | >= half of placed | 32 of 85 = 0.38; tested there 18, called there 0 | FAILS |
| B3 chimpanzee calls: intron is a used junction in WTC11 r3 | >= half of placed | 33 of 119 = 0.28; tested there 14, called there 0 | FAILS |

Reading.
- Discordant genes: single sites or scattered sites, hardly ever a block. The haplotypes of a gene do not switch
  half-way; single sites are placed on the wrong side. Such sites sit farther from their neighbours (fewer reads link
  them), and the third replicate sides with either replicate about equally, so it is noise at weakly linked sites, not
  the shallow replicate. Read assignment uses all phased sites of a gene, so one such site moves few reads (not measured).
- Part 2: the calls are not sampling noise. The same test at the same depths calls nothing between replicates (0 of
  127,351), while the gorilla pair is called at 1-4 % in every depth class. My prediction about the trend was wrong:
  the rate is lower among the deepest junctions. Whether a call is tissue or animal cannot be answered with two
  gorillas of one tissue each. Allele-specific calls that the other sample could test: 128 of 302 are absent there at
  adequate depth (a real difference between the samples), 107 show a difference below the bar, 67 are undecided; the 535
  not testable ones stay unknown. For the fibroblast, row 2213 judged its calls against the parents' assemblies (0.90 confirmed).
- Part 3: about a third of the placed calls are junctions the other species' sample uses; none of the 32 tested there
  is allele-specific there as well. That is what a variant private to one individual predicts. "Not a used junction"
  mixes a junction that does not exist with a gene the other tissue does not express (stem cells v testis).

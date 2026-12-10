# PREREG row 2215: follow-up of the comparison between samples (2026-12-08)

User goal of 2026-12-08, three parts. Written before any number of parts 2 and 3. No default is changed: the arms of
part 2 are environment names read only by `bench/o2_families/hap_phase.py` (`HAP_LINK`, `HAP_LINK_SHARE`, `HAP_DUMP`).
Cost of parts 2 and 3 together: under 1.5 node-hours, one job. Workspace `r2215_haplotype_followup`.

## Part 1: tissue against individual

What we have (species, individual, tissue):

| species | sample | individual | tissue |
|---|---|---|---|
| human | A119b | A119b | testis |
| human | HG002 | HG002 | lymphoblastoid cell line |
| human | WTC11 r1, r2, r3 | WTC11 | induced stem cells (three replicates) |
| gorilla | OR6737 | OR6737 | testis |
| gorilla | KB3781 | KB3781 | fibroblast line |
| chimpanzee | PTR | 8720-2 | testis |
| chimpanzee | AG18354 | AG18354 | lymphoblastoid line |
| bonobo | PPA | 5013 | testis |
| bonobo | PR00251 | PR00251 | fibroblast line (fragmentary RNA) |
| orangutans | PPY 3405, PAB 1991-51 | each its own | testis (tissue unconfirmed) |
| orangutans | AG05252, AG06213 | each its own | fibroblast line |
| mouse | adrenal, cortex, ES cells, heart, testis (ENCODE) | not recorded here; inbred strains carry no two haplotypes | five tissues |

Within a species no two samples share the individual except the WTC11 replicates (one tissue), and no two samples share
the tissue. Testis and fibroblast are shared ACROSS species only. So no pair here separates tissue from individual.

Proposed public set (ENCODE long-read RNA, PacBio Sequel II, human tissue; catalogue queried 2026-12-08, sizes = released
FASTQ): two donors with the same two tissues.

| | donor ENCDO856ZOJ | donor ENCDO520EJG |
|---|---|---|
| lower lobe of left lung | ENCSR261GOA, 1.51 GB | ENCSR986WKB, 0.50 GB |
| right cardiac atrium | ENCSR553SVP, 1.73 GB | ENCSR435UUS, 0.49 GB |

Total 4.2 GB to download; mapping the four to CHM13 and four `assemble` runs about 3 node-hours; six `hapcompare` pairs
about 1 node-hour. **Nothing is downloaded before the user's word.** Planned reading once it is there: `same` for the two
pairs within a donor (tissue differs), `across` for the two pairs within a tissue (donor differs) and the two diagonal
pairs; a differential junction follows the tissue when both within-donor pairs call it and neither within-tissue pair
does, the individual when it is the other way round, neither otherwise; false-call control = the replicate rate of row
2214 (at most 26 per 100,000). Limits known now: the two smaller libraries are a third of the size of the others, the
donors' ages and sexes were not compared, the libraries were not checked for read quality.

## Part 2: weakly linked sites

Today a site joins a gene's haplotypes when its link score (reads agreeing minus reads disagreeing with the sites
already placed) is >= 3. Arms: **L6** (score >= 6), **L10** (score >= 10), **S8** (score >= 3 and >= 0.8 of the reads
that link it). Everything else unchanged.
- Discordance: WTC11 r1, r2, r3 on r3's gene models, `hap_compare.py discord`; measure = genes with a site phased the
  other way / genes with >= 2 shared sites, pooled over the three pairs (today 260 of 6,854 = 0.038).
- Truth: HG002 chr16-19 and KB3781 autosomes, the setup of row 2213 (`collect` + `judge` on the same reads and parents' tables).
- **Bars (user): discordant share at least halved; reads on the right parent (purity) not lower on either truth sample;
  share of reads assigned not more than 0.02 lower on either.** Added by me for the junction calls: confirmed share not
  more than 0.02 lower and confirmed calls not under 0.9 of today's, both samples. An arm passes only with all of them.
- Prediction: S8 passes; L6 and L10 lower the discordance by less than half or lose more than 0.02 of the reads.
- **Reads one misphased site moves today** (`hap_phase.py sitecheck`, both truth samples): a phased site is wrong when
  the truth-labelled reads voting through it alone land on the wrong parent more often than on the right one (>= 5
  such reads); the reads it moves = reads whose haplotype changes when the gene's wrong sites are left out.
  Predictions: wrong sites under 0.02 of judged sites; median at most 5 reads per wrong site; under 0.005 of assigned reads moved.

## Part 3: between species, same tissue (human testis A119b, chimpanzee testis PTR)

**Species and individual are confounded: one animal each.** Gene models: each sample's own (`r2104_family_transfer/a1`;
`PTR_mm`, no family table). (a) The placement of row 2214's part 3 again for the allele-specific calls of both, with
base-level alignments (`minimap2 -c -x asm20 -s 40`, 200 bp windows at both intron ends): share placed with both
boundaries, share that is a used junction of the other sample. (b) Every human junction with >= 10 spanning reads placed
the same way; for those the chimpanzee sample also uses (exact or within 3 bp), the differential test of row 2214.
Predictions: P1 at least half of the placed calls are used junctions in the other testis (0.38 / 0.28 with stem cells);
P2 at least 0.8 of the human junctions are placed and at least half of the placed are used in chimpanzee testis;
P3 the differential rate lies between the replicate rate (0) and the gorilla testis-fibroblast rate (0.017), which is a
rough scale only (other species, other confound). Not done: junctions only one species uses are not compared.

## Result (2026-12-08, job 4564606, 5,544 s = 1.54 node-hours; the estimate of "under 1.5" was slightly exceeded)

### The one table: what was learned, and what should become a default

| part | question | bar or prediction | result | |
|---|---|---|---|---|
| 1 | does any pair we have separate tissue from individual? | | no (table above) | named set awaits the user |
| 1 | smallest public set | | ENCODE, two donors x lung lower left lobe and right cardiac atrium, PacBio, 4.2 GB, about 4 node-hours | NOT downloaded |
| 2 | WTC11 genes with a site phased the other way | at least halved (today 260 of 6,854 = 0.038) | L6 212 of 6,721 = 0.032; L10 161 of 6,556 = 0.025; **S8 0 of 6,326** | only S8 holds |
| 2 | reads on the right parent, HG002 / KB3781 | not lower (0.993 / 0.998) | L6 0.993 / 0.998; L10 0.994 / 0.998; S8 0.995 / 0.999 | all hold |
| 2 | share of reads assigned, HG002 / KB3781 | not more than 0.02 lower (0.4199 / 0.6071) | L6 0.4163 / 0.6062; L10 0.4140 / 0.6051; S8 0.4193 / 0.6073 | all hold |
| 2 | junction calls confirmed by the truth (added bar) | share not more than 0.02 lower, count >= 0.9 of today (43 of 45; 358 of 400) | L6 43 of 45, 372 of 395; L10 41 of 43, 352 of 395; S8 41 of 43, 352 of 385 | all hold |
| 2 | sites wrong by the truth, HG002 / KB3781 | predicted < 0.02 today | today 348 of 6,343 = 0.055 / 421 of 38,407 = 0.011; S8 3 of 5,010 / 5 of 35,849 | prediction fails on HG002; S8 removes nearly all |
| 2 | reads a wrong site moves today | median <= 5; < 0.005 of assigned | median 4.0 / 2.2 per site (mean 7.4 / 6.6); 1,681 of 449,603 = 0.0037 / 2,411 of 2,803,157 = 0.0009 | hold |
| 2 | **verdict** | | **S8 (score >= 3 and >= 0.8 of the linking reads) passes every bar; L6 and L10 do not halve the discordance**, as predicted | candidate default, awaits the user |
| 3 | allele-specific calls placed with both boundaries | | human 449 of 581 = 0.77; chimpanzee 119 of 156 = 0.76 | |
| 3 | placed calls that are used junctions in the other testis (P1) | >= half | human 126 of 449 = 0.28; chimpanzee 51 of 119 = 0.43 | FAILS |
| 3 | of those, allele-specific in the other species too | | 1 of 62 tested; 2 of 32 tested | |
| 3 | human junctions with >= 10 spanning reads placed (P2) | >= 0.8 | 179,811 of 189,704 = 0.95 | holds |
| 3 | placed junctions the chimpanzee testis uses (P2) | >= half | 74,290 of 179,739 = 0.41 | FAILS |
| 3 | differential usage, junctions both use (P3) | between 0 and 0.017 | 4,044 of 67,018 = 0.060 in 2,310 genes; difference >= 0.5 in 2,024; by depth 0.092 / 0.072 / 0.041 | FAILS: above the gorilla tissue pair |
| | driver test for `hapcompare` | | `hapcompare_reads_both_samples_on_merged_models`; 30 dispatch tests pass | done |

### Reading
- Part 2. The misphased sites are sites whose linking reads disagree among themselves; a higher score floor (L6, L10)
  does not find them, the share of agreeing reads does. With S8 no gene has a site phased the other way between
  replicates and 3 + 5 sites are wrong by the truth instead of 348 + 421, at no cost in reads. Small costs to name:
  opposite majorities 0.976 -> 0.969 (HG002) and 0.991 -> 0.988 (KB3781), two confirmed junction calls fewer on HG002
  and six fewer on KB3781 (its confirmed share rises 0.895 -> 0.914). What today's wrong sites cost: 0.4 % and 0.09 % of
  assigned reads, so the gain in reads is small; the gain is in the site table that `hapcompare same` matches on.
  S8 was chosen among three arms on these very samples: it has not been seen on a sample outside them.
- Part 3. **Species and individual are confounded (one human, one chimpanzee).** 6 % of the junctions both testes use
  differ in usage, 3.5 x the gorilla testis-fibroblast pair (rough scale only: other species, other confound, other
  placement step). Not checked: how much of the 6 % comes from the placement itself (a junction matched to a
  neighbouring one within 3 bp, 1,109 such matches, or a window on a paralogue), and library differences between the
  two testis samples. 59 % of placed human junctions are not in the chimpanzee table: not used, or under 3 reads, or
  in a gene with under 20 reads there. Allele-specific calls almost never repeat across species (3 of 94 tested).

### For the user to decide (no default was changed)
1. Download the ENCODE set of part 1 (4.2 GB, about 4 node-hours in all)?
2. Make S8 the linkage rule of the `haplotypes` stage (`HAP_LINK_SHARE` 0 -> 0.8 in `hap_phase.py`)? Recommended, with one
   unseen sample first if wanted (e.g. A119b has no truth; no third truth sample exists here).

## Decisions (user, 2026-12-08: "lets download the encode set and make the 0.8 rule the linkage for haplotypes")
- **S8 is the default** linkage rule of `hap_phase.py` and so of the `haplotypes` and `hapcompare` stages
  (`HAP_LINK_SHARE` unset = 0.8; `=0` = the rule before). Numbers of rows 2213 and 2214 were made with the rule before.
- The ENCODE set is downloaded; its plan follows as amendment 1.

## Amendment 1 (2026-12-08, before any number): part 1 on the ENCODE set

Samples (reads from the catalogue): donor A = ENCDO856ZOJ, donor B = ENCDO520EJG; tissue 1 = lower lobe of left lung
(A: ENCFF552NVU, 2.61 M reads; B: ENCFF341BSQ, 0.80 M), tissue 2 = right cardiac atrium (A: ENCFF899MTI, 2.50 M;
B: ENCFF242WRZ, 0.78 M). Mapped to CHM13 with the flags of `genomes/map_reads.sbatch`; checked first: at least 0.9 of
introns GT-AG on the read's strand (else the reads are not oriented and the run stops). `all --to families` each.
Cost: about 3 node-hours, one job.

Change to the plan above, stated before the run: the six comparisons are made with `hap_compare.py` on ONE set of gene
models merged from all four assemblies (family loci of all four left out), not with the `hapcompare` stage pair by
pair. Reason: the stage merges the models of its two samples, so a junction's gene would differ from pair to pair;
junctions are compared by coordinates either way. The linkage rule is the new default (S8).

- Within a donor (`same`): haplotypes matched between the two tissues; M1 predicted >= 0.95 in both donors.
- `hap_compare.py follow`: the differential test (pooled usage, rule of row 2214) on the two tissue pairs (within A,
  within B) and the two individual pairs (within lung, within atrium). A junction called somewhere and testable in all
  four pairs **follows the tissue** when both tissue pairs call it in the same direction and no individual pair calls
  it; **follows the individual** the other way round; else neither. Because donor B has a third of the reads, a second
  reading by size is reported beside it: mean difference of the two tissue pairs >= 0.2 with the mean of the two
  individual pairs < 0.1 = tissue, the mirror = individual.
- Predictions: F1 the two tissue pairs have a higher differential rate than the two individual pairs; F2 junctions
  following the tissue outnumber those following the individual at least five to one (both readings); F3 the individual
  pairs' rate is above the replicate rate of row 2214 (26 per 100,000).
- Allele-specific calls: share of a donor's calls in one tissue that repeat in its other tissue (R1 of `same`), no bar.
Limits: one pair of donors and one pair of tissues; batch (library, run) is not separable from donor or tissue here;
the differential test has less power in donor B.

### Amendment 1, result (2026-12-08, job 4564968, 3,837 s = 1.07 node-hours)

Reads oriented in all four libraries (GT-AG on the read strand 0.971-0.991). Assemblies: 32,936 / 32,374 transcripts
(donor A lung / atrium), 22,030 / 19,660 (donor B). Merged models: 14,217 genes.

| question | prediction | result | |
|---|---|---|---|
| haplotypes matched between a donor's two tissues (M1) | >= 0.95 | A 3,104 of 3,365 = 0.922; B 1,839 of 1,950 = 0.943 | FAILS (the unmatched genes share no site; where sites are shared all agree: 1,558 of 1,558 and 924 of 924) |
| differential rate, tissue pairs (lung v atrium) | F1: above both individual pairs | within A 1,420 of 78,241 = 0.0182; within B 609 of 38,338 = 0.0159 | |
| differential rate, individual pairs (A v B) | | lung 970 of 59,809 = 0.0162; atrium 616 of 52,410 = 0.0118 | F1 FAILS: means 0.0170 v 0.0140, but the lung individual pair is above donor B's tissue pair |
| individual pairs above the replicate rate (F3) | > 0.00026 | 0.0162 and 0.0118 = 45-62 x | holds |
| called junctions testable in all four pairs | | 1,330 of 2,843 (1,513 not testable in all four) | |
| follows the tissue / the individual / neither (calls) | F2: at least 5 to 1 | 238 / 149 / 942 (+ 1 in all four) = 1.6 to 1 | FAILS |
| the same by size of the difference | F2 | 382 / 251 / 697 = 1.5 to 1 | FAILS |
| allele-specific calls repeating in the donor's other tissue | no bar | A 67 of 94 and 72 of 92 testable; B 15 of 16 and 24 of 25 | |
| allele-specific in both donors, same tissue | no bar | 9 (of 166 and 49 calls); 9 (of 156 and 39) | |

Reading. Tissue and individual can now be separated, and the answer is not "mostly tissue": lung against atrium
changes junction usage at 1.6-1.8 % of tested junctions, donor against donor at 1.2-1.6 %, and of the calls that can be
attributed 238 follow the tissue and 149 the individual. All three of my predictions about the size of the tissue
effect were wrong. Most called junctions (942 of 1,330) are called in one pair only or mixed and cannot be attributed.
**What "individual" contains here:** genotype, but also age, sex, and everything that differs between the two donors'
libraries (donor B has a third of the reads; batch is not separable from donor). So 149 is an upper bound on what
genotype explains. For the gorilla pair of row 2214 this means its 1.4-1.7 % cannot be read as a tissue effect.
Allele-specific calls behave as a property of the individual: 0.71-0.96 repeat in the same donor's other tissue,
almost none are shared between donors. Haplotype matching across tissues misses the 0.95 predicted (0.92 / 0.94)
because genes share no phased site, not because sites disagree.
Not checked: a second donor pair or tissue pair; whether the junctions that follow the individual sit near a
heterozygous site of that donor (that would separate genotype from batch).

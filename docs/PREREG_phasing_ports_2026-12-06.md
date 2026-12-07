# PREREG: two pieces ported from phasing tools, one for O2 and one for O3 (registers 2180, 2181, 2026-12-06)

## Current state
Registered before either was run. RUN 2026-12-06 (job 4553991, 463 s): row 2180 W1 FAILS, W2 holds; row 2181 T1, T2, T3 FAIL. Results at the end. Follows row 2179 (`docs/PREREG_site_evidence_2026-12-06.md`), same user /goal: "see
what other tools such as WhatsHap do and port in any necessary modules", for O2 and O3.

Row 2179 closed the caller-style site evidence. The source reading of that day left two pieces of the phasing tools that
the repository does not have. Each is ported here in its smallest form and judged on data with truth.

## Row 2180 (O2): WhatsHap's allele detection by realigning a window
What WhatsHap does (`whatshap/variants.py:811-863`, read, not run): the allele a read carries at a site is not read off
the alignment column. A window of 10 bases each side of the site is cut from the read and compared, by plain edit
distance, with the reference window and with the window carrying the other allele. The lower cost wins. Equal cost =
no allele for that read. The window stops at an intron.

What we do today: the allele is the base in the alignment column (`=` / `X` of the record).

Port: `site_evidence.py realign`, the same rule, on the sites and reads of row 2179 (substitutions carried by >= 2
reads of a tied group; KB3781 and HG002; truth per read and site from the individual's haplotypes as in row 2040).
Unit: a CARRIER read-site (a read that carries the site's base in its alignment column) with a judgement.
`changed` = the window gives the reference allele or no allele.

Claims, judged on HG002 (KB3781 reported beside it):
- W1 (it changes something): `changed` is >= 1% of the carrier read-sites.
- W2 (what it removes is not real): the share not in the DNA among `changed` is >= 0.20 above that among unchanged.
Reading fixed in advance: both hold = wire the window rule into the collection of the sequence test (next row, its
effect on S of row 2040). W1 fails = the alignment column already gives the window's allele for substitutions; the
module is not needed here. W1 holds and W2 fails = it moves alleles without telling real from not; not adopted.
Limit stated now: the truth judges substitutions only, so indel alleles, where the window rule matters most for DNA
reads, are not judged by this row.
My prediction: W1 fails (well under 1%): a substitution with no indel beside it costs one edit less against its own
allele, whatever the window.

## Row 2181 (O3): more haplotypes than a locus can hold
What the phasing tools do: `whatshap polyphase` and Paraphase treat copies collapsed on one place as extra haplotypes;
the count of haplotypes above the ploidy is the copy signal. Row 2010's rule L calls a group when one merged cluster of
linked sites is deep and divergent (>= 20 reads, >= 1 linked substitution per kb); its false calls are mostly the second
allele of a heterozygous locus (41-48 of 61), which no divergence bar removes. A locus holds two alleles. A copy the
reference lacks adds a third haplotype.

Port: `linked_divergence.py --merged --third M`. Haplotypes of a locus = the merged clusters of linked sites (row 2010's
merging, unchanged) with >= M reads each, plus one for the reads with no linked site when they are >= M. Rule T: a group
is called when one of its loci has >= 3 haplotypes. M = 20, the depth of rule L, not tuned.

Data: the removal parts 1 and 2 of row 2004 (`r2004_o3_real_removal/B.1`, `B.2`; one expressed copy per family set to N
on KB3781's own reference), the dumps row 2010 was judged on. These parts have been seen with rule L; rule T has never
been run on them and has no free setting.
Rule L on them: positive groups 32 of 82, null groups 76 of 1,843.

Claims (parts 1 + 2 pooled):
- T1 (fewer false calls): null groups called by T <= 38 of 1,843 (half of L's).
- T2 (keeps the recall): positive groups called by T >= 25 of 82 (0.30).
- T3 (the two together): groups called by L AND T: null <= 19, positive >= 20.
Reading fixed in advance: T1 and T2 hold = the haplotype count is the O3 rule to build on. T1 holds, T2 fails = a third
haplotype is specific but rare (the resident copy must itself show two alleles); usable as a confirming label at most.
T1 fails = clusters of one haplotype are split (isoforms that share no site), the count is not a ploidy.
My prediction: T2 fails (under 15 of 82), T1 holds.

## Cost
One job, under 30 minutes on one node: about 0.5 node-hours.

## Results (2026-12-06, job 4553991; `r2180_window_alleles/{kb,hg}.txt`, `r2181_third_haplotype/part{1,2}.txt`)

### Row 2180
| sample | carrier read-sites | changed by the window | of them to reference / no allele | not in DNA, changed | not in DNA, unchanged |
|---|---|---|---|---|---|
| HG002 | 112,430 | 848 (0.0075) | 39 / 809 | 0.479 | 0.213 |
| KB3781 | 16,204 | 67 (0.0041) | 1 / 66 | 0.478 | 0.239 |

W1 FAILS (0.0075, bar 0.01). W2 HOLDS (+0.266). By the reading fixed in advance: the alignment column already gives
the window's allele for substitutions; the module is not needed here. What it changes is twice as often not in the DNA,
so the rule is sound, but it touches under 1% of the read-sites: on HG002 it would take away 406 of the 24,157
not-in-DNA read-sites and 442 in-DNA ones. Prediction right. Not wired. The code stays as `site_evidence.py realign`
(functions `edit`, `window_allele`, self-checked), which is the place to start from if indel alleles are ever judged.

### Row 2181 (parts 1 + 2 pooled)
| rule | positive groups called (of 82) | null groups called (of 1,843) |
|---|---|---|
| L (row 2010) | 32 | 76 |
| T (>= 3 haplotypes of >= 20 reads) | 6 | 79 |
| L and T | 2 | 7 |

T1 FAILS (79, bar 38). T2 FAILS (6, bar 25). T3: null holds (7), positive fails (2). By the reading fixed in advance: the
count of merged clusters is not a ploidy. A third deep haplotype is rare where a copy was removed and as frequent as
rule L's calls where none was. Prediction: T2 fails (right), T1 holds (wrong). Not adopted; `--third` stays as an option
of the script.

# Second part, registered 2026-12-06 after rows 2180 / 2181 were read and before either row below was run

## Row 2182 (O2): the window rule on INDEL alleles
Row 2180 judged substitutions only. Realigning a window matters most for insertions and deletions, because the same
change can be written at several positions inside a repeat of one base. `site_evidence.py indels`, same samples and
groups as row 2179.
- Truth for an indel a read carries: the read's best hit on the individual's maternal or paternal assembly (fewest
  edits and clipped bases, as before) has NO insertion or deletion inside the read window that spans the indel, the run
  of equal bases around it and three bases each side. `in DNA` when either haplotype is clean there.
- Site = one indel (position, kind, bases) of one tied group, written as the alignment gives it. Label as in row 2179.
- Window rule (row 2180's, with the indel applied to the reference window) on every carrier read-site.
- Same allele, other position: two indel sites of a group are ONE allele when they are equal after shifting each as far
  left in the reference as it goes. Merging them is the part of realignment that does not need the reads.
Reported without a claim: the share in the DNA of indel sites carried by one read and by two or more, and by the length
of the run of equal bases.
Claims on HG002 (KB3781 beside it):
- I1: the window rule changes >= 1% of the carrier read-sites of indel sites carried by >= 2 reads.
- I2: the changed ones are not in the DNA >= 0.20 more often than the unchanged.
- I3: merging equal alleles raises the number of indel sites with >= 2 reads by >= 5%, and the sites raised this way are
  in the DNA no less than 0.10 below the indel sites that already had >= 2 reads.
Reading fixed in advance: I3 holds = write indels left-shifted in the collection (a small correction to build). I1 and I2
hold = the window rule is needed for indels. Neither = the alignment already writes indels consistently; nothing to port.
My prediction: all three fail; minimap2 places the same indel in the same context at the same position.

## Row 2183 (O3): a second individual tells an allele from a copy
Every single-sample rule for a copy the reference lacks stops at the same place: the second allele of a heterozygous
locus looks like a collapsed copy (rows 1927, 2010 follow-up, 2181). Phasing tools cannot separate the two either; they
are told the ploidy. What separates them is a second individual: a copy is in every individual, so its cluster of linked
differences is seen beside the resident's reads in both; an allele is seen in both only when both are heterozygous for
it.
- Data: the removal parts 1 and 2 of row 2004 (copies set to N on KB3781's reference; KB3781's calls by rule L are
  `r2010_linked_divergence/calls.{1,2}.tsv`: 32 positive groups, 76 null groups). New: the reads of OR6737 (another
  gorilla, testis; KB3781 is fibroblast) brought onto the same two reduced references by the recipe of row 2004 (reads
  with a record on a removed copy realigned to the reduced reference, the family loci's other reads kept), and the same
  detector dump made for them (`locus_sequences.py --count conflicts --dump`, same `sub.gtf`).
- Rule X, per cluster KB3781 called: OR6737 has, at the same locus, a merged cluster (row 2010's merging) of >= 5 reads
  that shares >= half of the called cluster's linked sites, AND >= 5 other reads at that locus. A group is confirmed
  when one of its called clusters is.
- A positive call is APPLICABLE when OR6737 has >= 10 primary reads from the group's removed copy on the full reference.
Claims (parts pooled):
- X1 (alleles are mostly private): of the null groups rule L calls, <= 0.35 are confirmed.
- X2 (copies are shared): of the applicable positive groups rule L calls, >= 0.70 are confirmed.
- X3 (usable across tissues): >= half of the positive groups rule L calls are applicable.
Reading fixed in advance: X1 and X2 hold = the O3 rule becomes "a linked cluster seen in two individuals"; X3 says how
often two samples of different tissue allow it. X1 fails = alleles are shared as often as copies; a second individual
does not help. X2 fails = the cluster of a removed copy does not carry the same sites in another individual.
My prediction: X1 holds (near 0.2), X2 holds, X3 fails (testis against fibroblast).
Cost: one job of about two hours on one node (2 node-hours); the OR6737 BAM subsets are deleted after the dumps exist.

# Third part, registered 2026-12-06 after row 2182 was read and before the row below was run

## Row 2184 (O2): indels are not separating evidence
Row 2182 found that an indel carried by two or more reads of a tied group is in the individual's DNA for 0.06 of sites
(HG002 871 of 14,157; KB3781 84 of 1,571), against 0.58 for substitutions (row 2179). Today the sequence test lets every
difference of >= 2 reads act as a site, indels included, and leaves it to the per-read error rates to reject them.
Arm N of `family_correction.py`: every insertion and deletion is set back to the reference (it stays counted in the
read's own error rate); the sequence test (`decide`, unchanged) runs on what is left. No setting. Judge and data of row
2040 (S = kept non-reference sequences of >= 3 reads confirmed in the DNA; R = in-DNA substitution read-sites set back).
Row 2040's A0 on HG002: 643 sequences, 426 confirmed, S 0.663, R 0.407.
Claims on HG002 (KB3781 beside it):
- N1: S of N >= S of A0 + 0.02.
- N2: confirmed sequences of N >= 0.98 x A0's.
- N3: R of N <= R of A0 + 0.01.
Reading fixed in advance: all three hold = candidate change for the user (indels out of the separating evidence). N1
fails with N2, N3 holding = harmless, no gain: the test already discounts indels. N2 or N3 fails = indels carry real
separating evidence for some sequences; leave as is.
My prediction: N1 fails (under 0.02), N2 and N3 hold.
Cost: one job of about 10 minutes on one node.

## Results of the second and third part (2026-12-06)

### Row 2182 (job 4554055; `r2182_indel_alleles/{kb,hg}.txt`)
| | HG002 | KB3781 |
|---|---|---|
| indel sites of one read, in the DNA | 0.023 (58,368 judged) | 0.019 (7,254) |
| indel sites of >= 2 reads, in the DNA | 0.062 (871 in, 13,286 not, 160 mixed) | 0.053 (84 in, 1,487 not, 9 mixed) |
| the same in runs of >= 3 equal bases / elsewhere | 0.040 / 0.109 | 0.040 / 0.073 |
| I1 carrier read-sites changed by the window | 329 of 61,373 (0.0054) | 49 of 6,549 (0.0075) |
| I2 not in the DNA, changed v unchanged | 0.641 v 0.860 | 0.939 v 0.865 |
| I3 alleles raised to >= 2 reads by merging | 185 on 14,245 (0.013); in the DNA 0.039 v 0.060 | 1 on 1,581 |

I1, I2, I3 FAIL (prediction right). The alignment already writes indels consistently and the window rule has nothing to
add. The description is the finding: a recurrent indel in a tied group is a recurrent error 94% of the time.

### Row 2183 (job 4554052; `r2183_second_individual/score.txt`, dumps `or.{1,2}/masked.dump.tsv`)
| | part 1 | part 2 | pooled |
|---|---|---|---|
| null groups called by L, confirmed in OR6737 | 5 of 33 | 2 of 43 | 7 of 76 (0.09) |
| positive groups called by L, applicable | 15 of 16 | 16 of 16 | 31 of 32 |
| applicable positive groups confirmed | 6 | 7 | 13 of 31 (0.42) |

X1 HOLDS, X3 HOLDS, X2 FAILS. Prediction: X1 right, X2 wrong, X3 wrong (the removed copies are expressed in testis too).
By the reading fixed in advance: the cluster of a removed copy does not carry the same sites in another individual often
enough. Post hoc description: 37 of the 76 null groups cannot be judged in OR6737 (no dump or under 10 reads at the
locus); among groups with >= 10 reads 13 of 27 positive against 7 of 39 null. Why applicable positives are not confirmed:
shares under half of the sites 8, no 5 other reads 5, too few reads at the locus 5 (2 under 10 reads, 3 not in the dump),
no shared site 1. Confirmed calls are removed copies 13 of 20 times (rule L alone 32 of 108). Not adopted. If taken up:
one fresh registered row with the sharing bar set beforehand and two samples of one tissue.

### Row 2184 (job 4554094; `r2184_no_indel_sites/{kb,hg}.txt`)
| arm | HG002 sequences / confirmed / S / R | KB3781 |
|---|---|---|
| A0 | 643 / 426 / 0.663 / 0.407 | 107 / 50 / 0.467 / 0.333 |
| N (indels set back) | 663 / 421 / 0.635 / 0.407 | 113 / 51 / 0.451 / 0.333 |

N1 FAILS (-0.028), N2 HOLDS (421 >= 417.5), N3 HOLDS. Prediction right. Harmless, no gain: leave as is.

## Modules of the phasing tools and where each stands here (2026-12-06)
| module (tool) | what it needs | what we have | row, verdict |
|---|---|---|---|
| candidate sites from a pileup (WhatsHap finder, longcallR, Clair3-RNA) | depth 4-6, share of reads | a difference in >= 2 reads; rule P of row 2040 | 2179: caller evidence 0.707, below P; the tools' own cuts on our table (post hoc): precision 0.62-0.77 v P 0.82 |
| base quality (longcallR) | qualities | tried inside the sequence test | 1933, 2179: at chance |
| dense clusters, read-end homopolymers (longcallR) | pileup | homopolymer and block-end evidence | 2179: at chance |
| editing flag (longcallR, Clair3-RNA database) | strand or a database | linked A>G fold, default | 2011-2017: works |
| allele by realigning a window (WhatsHap) | reference | alignment column | 2180 substitutions, 2182 indels: changes under 1% |
| read selection to 15x (WhatsHap) | | not needed: its only purpose is a solver exponential in coverage | no test |
| minimum error correction over two haplotypes (WhatsHap) | genotyped sites, ploidy 2 | folding in `decide`; correlation clusters | 1926, 1932 |
| cluster editing + threading for more haplotypes (polyphase) | ploidy, equal coverage | correlation clustering (`copy_phasing`) | 1823, 2047, 2102: no gain for placing reads |
| phase-consistency score of a site (longcallR) | two haplotypes | linkage between sites | 2179 V3: adds nothing |
| haplotag: read to haplotype by its alleles | phased sites | folding; `place_reassign.py` | 2018, 2019 |
| haplotype count above the ploidy (polyphase, Paraphase) | ploidy | sequence count; third haplotype | 1983, 2004, 2181: fail on real reads |
| not in any tool: a second individual | another sample | `second_individual.py` | 2183: enrichment, X2 fails |
All three tools drop reads under mapping quality 20 / 20 / 5 and every secondary alignment, and model two haplotypes.

# Fourth part, registered 2026-12-06 after rows 2182-2184 were read and before either row below was run

## Row 2187 (O2): the WhatsHap program itself on our tied reads
(Registered here as row 2185; renumbered 2187 the same day, before it was scored into the register, because another
session had written a row 2185 of its own. Workspace `r2187_whatshap_run`.)
Rows 2179-2182 tested WhatsHap's parts as ports. Here the program (2.8, `whatshap phase`) is run, with the two things
that stop it from seeing our reads removed: the records of every tied group of HG002 are written to a BAM as primary
alignments with mapping quality 60 (read names made unique per group), and the candidate sites are given to it as a VCF
(the substitutions of row 2179's table, each as a heterozygous site; one base per position, the best supported).
Run: `whatshap phase --reference CHM13 --ignore-read-groups --distrust-genotypes --include-homozygous`. With these
switches it may turn a site homozygous (its way of calling a site an error) or leave it unphased. Its own limits stay
as they are: at most 15 reads per position, reads covering one site are dropped.
Classes per site: `kept` = heterozygous and phased in the output; `dropped` = made homozygous or left unphased.
Label per site: row 2179's (in the DNA / not), mixed left out; sites not written to the VCF are not judged.
Claims (HG002):
- H1: `kept` sites are in the DNA >= 0.20 more often than `dropped` sites.
- H2: `kept` reaches rule P's point: precision >= 0.82 at recall >= 0.514 (of the judged sites).
Reading fixed in advance: both hold = WhatsHap in front of the sequence test is worth wiring. H1 only = it sorts, no
better than rule P. Neither = the program confirms row 2179's V3 (agreement between sites does not tell these classes
apart).
My prediction: both fail.

## Row 2186 (O3): the second-individual rule with its bar fixed, on a part it has not seen
Row 2183's rule failed its recall bar on parts 1 and 2. Development on those two parts (seen; `r2183_second_individual/
dev_grid.txt`), among groups where OR6737 has >= 10 reads at the locus:

| bar (share of sites, cluster reads, other reads) | positive confirmed | null confirmed |
|---|---|---|
| 0.5, 5, 5 (row 2183) | 13 of 27 | 7 of 39 |
| 0.5, 5, 0 | 20 of 27 | 14 of 39 |
| 0.25, 5, 0 | 23 of 27 | 20 of 39 |
| any site, 5, 0 | 26 of 27 | 31 of 39 |

FROZEN: 0.5, 5, 0 (a cluster of >= 5 reads sharing >= half of the called cluster's linked sites; no demand for other
reads, because where the second animal does not express the resident copy there are none).
Test: part 0 of row 2004 (`r2004_o3_real_removal/B.0`). Part 0 was the development part of rule L (rows 2004 / 2010),
so rule L's calls there are not fresh; rule X has never been run on it. KB3781's calls by rule L on part 0 are made now
with row 2010's command; OR6737 is brought onto part 0's reduced reference by row 2183's recipe.
Claims, among called groups where OR6737 has >= 10 reads at the locus:
- Y1: positive groups confirmed >= 0.60.
- Y2: null groups confirmed <= 0.40.
- Y3: Y1's share minus Y2's share >= 0.25.
Reported: how many called groups OR6737 cannot judge, and the share of real copies among confirmed calls.
Reading fixed in advance: all hold = a second individual is a usable confirming label for a called cluster (it does not
find copies, it sorts calls). Y3 fails = no carry-over; the direction is closed on these samples.
My prediction: Y1 holds, Y2 fails narrowly, Y3 fails narrowly (about a third of alleles are shared between two gorillas).
Cost: one job of about 40 minutes on one node (0.7 node-hours), WhatsHap itself on the login node (one thread, minutes).

## Results of the fourth part (2026-12-06)

### Row 2187, registered above as 2185 (inputs by job 4554103; `r2187_whatshap_run/score.txt`, `whatshap.log`)
28,135 records and 12,713 sites went in; WhatsHap 2.8 took 33 s on one thread.

| WhatsHap's verdict | judged sites | in the DNA |
|---|---|---|
| kept (heterozygous and phased) | 10,513 | 0.585 |
| left unphased | 826 | 0.508 |
| made homozygous | 844 | 0.621 |

H1 FAILS (0.585 against 0.565 for the dropped). H2 FAILS (precision 0.585 at recall 0.867; rule P on the same sites
0.827 at 0.523). Prediction right. The program phases nearly every site it is given and what it drops is no more often
absent from the DNA than what it keeps.

### Row 2186 (job 4554103, 936 s; `r2186_second_individual_fresh/score.txt`, calls `calls.0.tsv`, dump `or.0/masked.dump.tsv`)
Rule L on part 0: positive groups 23 of 44, null groups 30 of 777.

| | positive groups called | null groups called |
|---|---|---|
| OR6737 has >= 10 reads at the locus | 19 | 16 |
| of those, confirmed (frozen bar 0.5, 5, 0) | 15 (0.79) | 5 (0.31) |
| all called, confirmed | 16 of 23 | 8 of 30 |

Y1 HOLDS (0.79), Y2 HOLDS (0.31), Y3 HOLDS (0.48). Prediction: Y1 right, Y2 and Y3 wrong. Real copies among confirmed
calls: 16 of 24, against 23 of 53 for rule L alone. By the reading fixed in advance: a second individual is a usable
confirming label for a called cluster. It sorts calls; it does not find copies, and it is silent where the second sample
does not express the locus (4 of 23 positive, 14 of 30 null groups). Limits: one pair of gorillas (fibroblast and
testis), 35 judged groups, copies removed by hand, and part 0 was the development part of rule L.
In the module table above, the last line now reads: row 2183 fails its recall bar; row 2186 with the bar fixed holds.

# Fifth part, registered 2026-12-06 after rows 2186 / 2187 were read and before the row below was run

## Row 2188 (O2): the site results on four more individuals
Rows 2179 and 2182 rest on KB3781 and HG002, both used on this line many times. The four other T2T individuals of row
2054 (chimpanzee PTR AG18354, bonobo PPA PR00251, Sumatran orangutan PAB AG06213, Bornean orangutan PPY AG05252; runs
with the sequence test's cache in `r2054_ape_t2t_individuals`, haplotypes `genomes/TAG/haps`) have never had a site
table. Same recipe: row 2040's preparation (`align.sh`: exons on the reference, tied reads on both haplotypes), then
`site_evidence.py table` and `indels`. Nothing is fitted on them: model M is the one fitted on KB3781 (row 2179's
table), rule P is row 2040's.
Claims, each over the four individuals:
- V1': the area under the curve of M is >= 0.90 in at least three (the caller evidence separates).
- V2': at rule P's recall M is >= P + 0.05 in precision in at least three.
- D1 (depth, the post hoc reading of row 2179 made a claim): the share of sites in the DNA is lower at 2 reads than at
  10 or more reads by >= 0.25, in all four.
- D2 (indels, row 2182's description made a claim): indel sites of >= 2 reads are in the DNA for <= 0.15, in all four.
Reading fixed in advance: V1' and V2' fail and D1, D2 hold = rows 2179 / 2182 stand on six individuals. Anything else is
reported as it falls.
My prediction: V1', V2' fail; D1, D2 hold.
Cost: one job of about 40 minutes on one node (0.7 node-hours).

# Sixth part, registered 2026-12-06 before the row below was run

## Row 2189 (O2): the long-read RNA caller longcallR itself on our tied reads
The source reading of row 2179 covered longcallR and Clair3-RNA; neither was run. longcallR 2.0.0 (bioconda build; the
clone at 3f4519b did not compile here) is run on the BAM made for row 2187 (HG002's tied-group records as primaries with
mapping quality 60, so its mapping-quality and secondary filters do not discard them), preset `hifi-masseq` (Kinnex),
all other settings its own. It finds its own sites; nothing of ours is given to it.
Unit: the judged sites of row 2179's HG002 table that are in the VCF given to WhatsHap (one base per position).
Classes: `PASS` in longcallR's VCF with the same base; `filtered` (in its VCF with another FILTER); `absent`.
Claims:
- L1: `PASS` sites are in the DNA >= 0.20 more often than the others.
- L2: `PASS` reaches rule P's point: precision >= 0.82 at recall >= 0.514.
Reported: the count and in-DNA share per FILTER value, and how many of its PASS calls are not among our sites.
Reading fixed in advance: both hold = a real caller separates what our rule does not; wire it in front of the sequence
test. L1 only = it sorts, at a recall too low to replace rule P. Neither = row 2179's reading holds for the real tool.
My prediction: L1 holds narrowly (its depth floor of 10 keeps the deep sites, which are the real ones), L2 fails on recall.
Cost: minutes on the login node (28,135 records).

## Result of row 2189 (2026-12-06; `r2189_longcallr_run/score.txt`, `hg.vcf`, `longcallr.log`; 11 s with 8 threads)

| longcallR's verdict on our site | judged sites | in the DNA |
|---|---|---|
| PASS | 2,188 | 0.894 |
| Dense (too many candidates in 500 bases) | 1,630 | 0.826 |
| LowQual | 155 | 0.794 |
| HomRef | 251 | 0.681 |
| RnaEdit | 1,186 | 0.116 |
| not in its VCF | 6,773 | 0.497 |

L1 HOLDS (0.894 against 0.515 for the rest). L2 FAILS (recall 0.275, bar 0.514). Prediction right on both.
Post hoc (not registered): all its records but RnaEdit give precision 0.851 at recall 0.507, rule P's point (0.827 at
0.523). Its `Dense` filter throws out sites that are mostly real: in a tied group many true differences sit close
together, which is what a copy difference looks like. Its editing flag is the sharpest single filter seen on this line
(0.116 in the DNA); the default editing fold covers the linked part of it. More than half of our sites are too thin for
it to report at all, and those are at chance.
By the reading fixed in advance: the caller sorts, at a recall too low to replace rule P.

## Result of row 2188 (2026-12-06, job 4554202, 1,025 s; `r2188_site_evidence_apes/TAG.{sites.tsv,fit.txt,indels.txt}`)

| | PTR | PPA | PPY | PAB |
|---|---|---|---|---|
| judged sites (in the DNA / not) | 2,485 / 5,125 | 4,471 / 7,092 | 2,462 / 1,496 | 1,681 / 1,383 |
| area under the curve of M (frozen) | 0.475 | 0.648 | 0.598 | 0.512 |
| rule P precision (recall) | 0.366 (0.575) | 0.551 (0.532) | 0.713 (0.520) | 0.626 (0.659) |
| M precision at P's recall | 0.318 | 0.505 | 0.692 | 0.590 |
| indel sites of >= 2 reads in the DNA | 0.061 | 0.043 | 0.056 | 0.095 |
| in the DNA at 2 reads / at 10+ reads | 0.450 / 0.233 | 0.312 / 0.423 | 0.620 / 0.660 | 0.519 / 0.478 |
| the same without mitochondrial groups (post hoc) | 0.477 / 0.538 | 0.327 / 0.661 | 0.637 / 0.791 | 0.600 / 0.533 |

V1' FAILS, V2' FAILS, D2 HOLDS, D1 FAILS (my prediction on D1 was wrong). The registered reading "rows 2179 / 2182 stand
on six individuals" holds for the caller evidence and for indels, not for depth.
Post hoc: the deep sites that are not in the DNA are concentrated in few groups, and the largest are mitochondrial
(PTR: 737 and 454 of 1,464 in two groups on NC_001643.1). The truth is the best hit on the nuclear haplotypes, so it is
not valid for those groups. Leaving them out, depth separates in bonobo only. Rule P adds 0.04-0.16 precision over the
base here, against 0.24 on HG002: its gain is not shown outside the two individuals it was made on.
Not checked: whether mitochondrial groups are also in the HG002 / KB3781 tables of row 2179.
In the module table above: "depth is what is missing" is true of HG002 and KB3781 and is not a general statement.

# Seventh part, registered 2026-12-06 before the row below was run

## Row 2191 (O2): Clair3-RNA itself on our tied reads
The third tool of the source reading, the only one with a trained pileup network. Clair3-RNA (clone 5090674, its
published models, platform `hifi_mas_minimap2`, own settings) on row 2187's BAM of HG002's tied-group records. Its models
were trained on HG002 (on GRCh38), which favours the tool. Unit, label and classes as in row 2189: `PASS` with the same
base, `filtered` / other, `absent`.
Claims:
- C1: `PASS` sites are in the DNA >= 0.20 more often than our other judged sites.
- C2: `PASS` reaches precision >= 0.82 at recall >= 0.514.
Reading fixed in advance: both hold = a trained caller separates what rule P does not; a caller step is then necessary
and is the module to port. C1 only or neither = no caller step, as rows 2179 / 2187 / 2189.
If the tool cannot be installed or run here, the row is closed as NOT RUN with the reason.
My prediction: C1 holds, C2 fails on recall (as longcallR).
Cost: download and environment on the login node, the run in a job of under 15 minutes (0.25 node-hours).

## Result of row 2191 (2026-12-06, job 4554920, 122 s; container `hkubal/clair3-rna:latest`, because the model server
## answered 403 and bioconda's Clair3 is a different framework; `r2191_clair3rna_run/score.txt`, `out/output.vcf.gz`)
PASS 3,294 of our judged sites, 0.905 in the DNA; not reported 8,885, 0.463. C1 HOLDS (0.905 against 0.463). C2 FAILS
on recall (0.420, bar 0.514). Prediction right. By the reading fixed in advance: no caller step.
Post hoc (not registered): at the same recall of 0.42 rule P's sites ranked by support give 0.832, all sites ranked by
support 0.740. So the trained caller is 0.07 above our rule at equal recall, on the individual its model was trained on.
Whether that edge is real is row 2192.

# Eighth part, registered 2026-12-06 after row 2191 was read and before the row below was run

## Row 2192 (O2): is Clair3-RNA's edge over rule P real on an individual it was not trained on?
KB3781 (gorilla fibroblast; the model is human HG002). Same making of the inputs as row 2187 (`site_evidence.py
whatshap-inputs` on `r1928_real_haplotypes/kb`), Clair3-RNA as in row 2191. Judged sites: row 2179's KB3781 table
without the mitochondrial groups (their truth is not valid, row 2188), one base per position.
Claims:
- G1: at the recall its PASS sites reach, their precision is >= 0.05 above that of rule P's sites ranked by support
  and cut at the same recall (if P's sites do not reach that recall: above P's precision at P's own recall).
- G2: PASS sites are in the DNA >= 0.20 more often than the others.
Reading fixed in advance: G1 holds = a trained pileup caller adds something our rule lacks; it is the one module worth
an opt-in filter in front of the sequence test, to be tested on the test's own score next. G1 fails = the edge on HG002
is the training sample; no caller step.
My prediction: G2 holds, G1 fails.
Cost: one job of about 10 minutes (0.2 node-hours).

## Result of row 2192 (2026-12-06, job 4555036 and a rerun; `r2192_clair3rna_gorilla/score.txt`)
The first run wrote no calls: without `--include_all_ctgs` Clair3-RNA reads only contigs named chr1-22, X, Y. The
registration did not fix that option; the rerun sets it and changes nothing else.
3,884 records; 1,841 judged sites (1,035 in the DNA). PASS 591 sites, 0.836 in the DNA, recall 0.477; the others 0.433.
Rule P's sites ranked by support and cut at recall 0.477: 0.871. Rule P as it is: 0.778 at 0.584.
G1 FAILS (0.836 against 0.871). G2 HOLDS. Prediction right. By the reading fixed in advance: the edge on HG002 is the
training sample; no caller step.

## Row 2190 (no claim): the switch `RUSTLE_PLACED_SECOND_BAM` run inside the `placed` stage
KB3781 with OR6737 (job 4554913, 449 s, `r2190_placed_second_switch`): 24 calls, confirmed 5, not confirmed 8, not judged
11. KB3781's own reference lacks nothing, so the calls are alleles and 5 of 13 judged are confirmed all the same.

## Where the tools stand after rows 2187, 2189, 2191, 2192
| tool, run on our tied reads | precision / recall of what it keeps | rule P at the same recall |
|---|---|---|
| WhatsHap 2.8 (HG002) | 0.585 / 0.867 | does not sort |
| longcallR 2.0.0 (HG002), all but its editing flag | 0.851 / 0.507 | 0.827 at 0.523 |
| Clair3-RNA (HG002, its training sample) | 0.905 / 0.420 | 0.832 |
| Clair3-RNA (KB3781) | 0.836 / 0.477 | 0.871 |

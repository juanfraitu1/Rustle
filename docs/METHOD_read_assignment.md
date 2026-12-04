# Assigning reads to the copies of a multi-copy family: the method and what supports it

Written 2026-12-03 (goal `docs/GOAL_assignment_method_2026-12-03.md`). One place for the procedure, the number behind each
step, the sample it was measured on, and what is left out. Every number names its register row
(`docs/NEGATIVE_RESULTS_REGISTER.md`); the row's PREREG document has the rule as it was fixed before the result.
Advisor entry: N22 of `docs/ADVISOR_QUESTIONS.md`.

## In one paragraph
On an assembly of the same species, the aligner's primary alignment already places a multi-copy read where the
individual's own genome would in 97-99.5% of cases for a human. No rule we tried places reads better than the primary,
on either of two truths. So the method does not re-assign reads. It keeps the primary and says how far it can be trusted:
reads are clear, shared between identical places, or contested; copies are labelled by what supports them; families are
flagged by how contested their reads are; inside a tandem array a read is assigned to the array, not to a unit; and
sequences that recur in the reads and match no copy are reported as candidates for what the reference lacks.
Reporting a read's near-tied places as a set recovers the right place for part of the wrongly placed reads, but
not sharply enough for a claim over the primary (rows 2094, 2095; section "Can we claim more than the primary?").

## The procedure

| step | what is done | where in the pipeline | what was measured | row |
|---|---|---|---|---|
| 1 | Align, keeping every near-tied alternative and `=` / `X` in the CIGAR | stage `map` (`minimap2 -x splice:hq --eqx -Y -N 50 -p 0.1 --secondary=yes`) | later stages need the secondaries and the match / mismatch positions | 1973 |
| 2 | A read with no near-tied place elsewhere: the primary is its place (CLEAR) | default | right for 124,032 of 124,354 reads outside the contested pool = 99.7% | 2085, 2088 |
| 3 | A read whose other place differs in no base, indel or intron position: it belongs to every such place (SHARED) | `RUSTLE_O2_READ_CLASS=1`; shares for quantities `RUSTLE_O2_SHARES=1` | 763 of 125,509 reads (0.6%); accepting every identical place moves 0.9946 to 0.9948 | 2090, 2091 |
| 4 | A read with a near-tied place that differs: the primary is kept and the read is marked (CONTESTED) | `RUSTLE_O2_READ_CLASS=1` | 1,080 reads; the primary is right for 69.4%; choosing by fewest differences 66.9%, by the individual's own alleles 66.0% | 2088, 2089, 2090 |
| 5 | Each copy is labelled by what supports it: `expressed` / `shared` / `homology_only` from read counts; `supported` when two reads carry the copy's own base | default (counts); `RUSTLE_O2_PSV=1` (sequence) | `supported` copies are real in 111 of 112 and 130 of 138 on planted reads; on real reads 8 of 13, too few to judge | 1905-1918, 1991, 2074, 2075 |
| 6 | Each family carries its contested and shared read counts and whether its copies form an array | `RUSTLE_O2_READ_CLASS=1` (report columns) | the contested share separates the 16 families that fail on other human assemblies from the 109 that never do, AUC 0.91 | 2086, 2091 |
| 7 | Inside a tandem array a read is assigned to the array | scoring rule; column `in_array` | units of two genomes do not correspond one to one; in 5 of 12 scorable families at least 13-26% of the reads come from units the reference lacks | 2063 (hand check), 2066 |
| 8 | A sequence that recurs in the reads and matches no copy is reported as a candidate allele or copy the reference lacks | `RUSTLE_O2_SEQUENCES=1` | on HG002, of those that could be judged, 459 are in its own genome and 98 are not; the SMN mix in 217 reads is one of its four SMN copies | 1926-1931, 2093 |

All figures in steps 2-4 and 6: HG002 Kinnex reads on CHM13, 125,509 reads scored, 3.5% of family reads left out because
their copy's place cannot be defined. Steps 5 and 8 name their own samples.

## What "right" means (the truth every figure above rests on)
- **Origin of a read** = the copy on the individual's own two haplotype assemblies that it fits with the fewest
  differences (mismatches + unaligned bases). When the two haplotypes fit within 2 differences, both copies are possible
  origins.
- **Right** = the read's primary on the other assembly is at that copy's PLACE. The place comes from the sequence on both
  sides of the copy (50 kb). Where that fails (inside a tandem array), the place of the array from its outer flanks: then
  right = a copy of the family inside the array's place. Copies whose place cannot be defined are left out and counted.
- Earlier truths were wrong in two ways, found by hand (`docs/HANDCHECK_sim_vs_real_2026-12-03.md`): comparing haplotypes
  by alignment score lets an intronless retrocopy beat the gene (the score charges every intron), and naming a copy by
  sequence mislabels an individual's copy that resembles the other paralog. The figures 91.5% (row 1972), 94.1% (row 2077)
  and "27% for TBC1D3" are figures about a paralog's name under that rule, not about where reads belong.
- Rules 2 (row 2085) repaired the copy models after a second hand check
  (`docs/HANDCHECK_failed_families_2026-12-03.md`): cDNA hits chained across neighbouring genes are dropped, and a copy
  is called absent only when its array's place is empty too.

## How far it holds

| individual, reads | assembly | reads scored | placed right | left out | row |
|---|---|---|---|---|---|
| HG002 (human) | CHM13 | 125,509 | 99.5% | 3.5% | 2085 |
| HG002 | eight haplotypes of four other humans (contig-level) | 109,910-124,018 | 97.2-99.1%; six of eight >= 98% | 6-15% | 2086 |
| HG002 | its own other haplotype, reads with a clear origin | 48,167 | 98.8% (99.4% where a partner copy exists) | 3.7% | 2085 |
| AG18354 (chimpanzee), unseen by the method | its own other haplotype | 105,368 | 97.9% (99.5% with a partner copy); 98.1% without HLA class I | 10.5% | 2085 |
| KB3781 (gorilla) | its own other haplotype | 83,437 | 80.9% (99.0% with a partner copy) | 11.3% | 2085 |

- For a human the result does not depend much on which human assembly is used, and the failures belong to families: of
  129 families with enough reads on all eight, 109 are never under 98%; NBPF, NPIP and RGPD are under 98% on every one;
  FAM156, TCAF2, OR2T, NOMO1, LRRC37A, SMN fail on some.
- For the apes only the other haplotype of the same individual could be tested: each ape with haplotype assemblies is the
  individual its reference was built from. What is lost there is the reads of copies with no partner copy on the other
  haplotype: HLA class I (a third of the gorilla's and two thirds of the chimpanzee's family reads), RHCE / RHD and ASAH2
  in the gorilla. Whether that is a real difference between the two genomes or our human gene models missing the copy is
  not settled.

## Can we claim more than the primary? Sets of places (rows 2094, 2095)

**Question (user, 2026-12-03):** what would let us say Rustle assigns reads to copies at least slightly better than
minimap2. Choosing ONE place better than the primary is closed (table below). What was tested instead: give a read the
SET of places it cannot tell apart, the primary always among them. A set can only add a right place; it is never
under the primary. The price is that some reads get about two places instead of one.

**Verdict: no claim of the registered kind is earned.** Two registered tests, both not confirmed.

| set | wrong primaries that have the right place in the set | reads given about two places | registered bars | outcome |
|---|---|---|---|---|
| exact `ms` ties (primary + records at the read's best `ms`) | 3-44% | 1-3% | repaired >= 10% and >= 98% of reads at one place, each on 6 of 8 unseen haplotypes | repaired HOLDS (6 of 8); one place FAILS (4 of 8). Row 2095 |
| within 10 `ms` of the best | 8-86% (17-90% on the first eight) | 4-7% | repaired >= 1/3, >= 98% at one place, on 6 of 8; both apes | repaired HOLDS on 7 of 8 humans and the gorilla, FAILS on the chimpanzee (15%); one place FAILS on 8 of 8 humans. Row 2094 |
| chosen by a model on the record's other fields (`ms`, AS, NM, `de`, `cm` minimizers, `s1`, clipping, CIGAR shape with = / X) | within -4 to +6 points of exact ties | as exact ties | >= 10 points over exact ties on 6 of 8 | FAILS on 8 of 8. Row 2095 |
| every record minimap2 reported | 98% (CHM13) | 95% | reference arm | 2-16 x fewer repairs per read given a set than the band of 10. Row 2094 |

Right place reported, primary against set, on the eight haplotypes no rule was shaped on (HG00621, HG01106, HG02148,
HG03540; row 2095):

| reference | primary | exact ties | within 10 | reads at one place, exact ties | within 10 |
|---|---|---|---|---|---|
| HG00621 maternal | 0.9896 | 0.9908 | 0.9945 | 0.975 | 0.940 |
| HG00621 paternal | 0.9875 | 0.9880 | 0.9898 | 0.969 | 0.936 |
| HG01106 maternal | 0.9918 | 0.9934 | 0.9954 | 0.990 | 0.944 |
| HG01106 paternal | 0.9644 | 0.9651 | 0.9662 | 0.974 | 0.942 |
| HG02148 maternal | 0.9909 | 0.9943 | 0.9959 | 0.990 | 0.962 |
| HG02148 paternal | 0.9881 | 0.9922 | 0.9971 | 0.986 | 0.933 |
| HG03540 maternal | 0.9708 | 0.9729 | 0.9751 | 0.970 | 0.925 |
| HG03540 paternal | 0.9923 | 0.9941 | 0.9969 | 0.985 | 0.956 |

- **May be said:** for about half of the reads minimap2's primary places wrongly (median 56% over the 17
  human references; it ranges from 8% to 90%), the right place is among the alignments within 10 `ms` of the best, which
  stage `o2` keeps and reports (the tie table, `RUSTLE_O2_READ_CLASS=1`). Reporting them costs 4-7% of the family
  reads a second place. This is what the primary hides, read off minimap2's own records.
- **May not be said:** that Rustle assigns reads to copies better than minimap2; that nearly every read still gets one
  place; that the gain holds in the chimpanzee; that the CIGAR, = / X or minimizer tags add to `ms`.
- **Two corrections of what was believed before these rows.** (1) "minimap2 struggles mostly in fully tied reads":
  on this truth only 3-44% of the wrong primaries are exact `ms` ties with the right place; most have it a few `ms`
  below or more than 10 below. (2) My estimate before row 2094, that about 0.9% of the reads would get a set, was five
  times too low (4.6% on CHM13): a set also holds near-tied records at the right place (other copies of one array)
  and off every copy model.
- **Four further directions, rows 2096-2099 (2026-12-04, `docs/PREREG_four_claims_2026-12-04.md`).** (1) The BAM
  does not say which human assembly places the reads best: mean divergence against the share placed right, Spearman
  -0.20 over 17 references (row 2096). (2) The `ms` lead is not a better confidence than MAPQ: at the number of
  reads called clear, MAPQ keeps fewer wrong reads on 15 of 17 references (row 2097). (3) Reads per place: the EM of
  stage `o2` is within 10% of the plain count of primaries on 6 of 8 unseen references, an equal split is worse (row
  2098). (4) Counted at the truth's own level (an array is one place), the set of exact `ms` ties leaves 99.2-99.75%
  of the reads at one place on all 17 references; the set within 10 `ms` 96.8-98.5% (row 2099; the place unit merges
  arrays slightly more coarsely than the truth, 0.1-1.1% of the reads).
- **A vote across separately mapped references (rows 2100, 2101; idea from the ThesisVault: Guitart 2024, Dishuck
  2025).** The same reads are mapped to 17 human assemblies; a read moves on the target when more than 2/3 of the
  other assemblies, carried over through flank alignments, name another place. Ceiling (row 2100): 36-94% of the
  wrong primaries are right on most other references. The vote itself (row 2101): more reads right than the primary
  on 8 of 8 newer targets (+0.001 to +0.020), but the registered bar on fixes against breaks holds on 5 of 8 only,
  and **on CHM13 the vote is harmful** (0.9946 -> 0.9925). It helps a contig-level assembly, not the best reference;
  it needs a panel of assemblies with copy models. Not a claim over minimap2 on CHM13.
- **The one statement every bar has met:** the set of exact `ms` ties is never under the primary, holds the right
  place for 3-44% of the wrongly placed reads (>= 10% on 6 of 8 unseen references), and leaves more than 99% of the
  reads at one place when an array counts as one place.
- **Not tested:** another individual's reads; an ape on a third genome; what a downstream count does with a set.
  Every human reference held today has now been seen for these arms: a further test needs new references.

## What was tried and is closed

| idea | result | rows |
|---|---|---|
| Place a read by the PSVs it carries (bubbles in a graph, own alleles, every copy as a path) | gives the alignment score back; fixed 9 wrong primaries, broke 89 | 1777, 1783, 2046 |
| Cluster reads by their variants, then assign | places only where the primary is already right | 1823, 1932, 2047 |
| Write the individual's own variants into the reference | fixed 9, broke 123 | 2053 |
| Add other humans' haplotypes as extra paths | their copies attract reads the own genome places elsewhere | 2033 |
| Choose among near-tied alignments by fewest differences, or with the individual's own alleles not counted | 66.9% and 66.0% right against the primary's 69.4% on the reads with something to go on | 2089, 2090 |
| Give a read the set of its near-tied places, as a claim over the primary | the right place is often in the set, but 1-7% of the reads get a set; registered bars not met | 2094, 2095 |
| Choose the members of that set with the other fields of the BAM record (AS, NM, `de`, `cm`, `s1`, clipping, CIGAR shape) | no better than exact `ms` ties on 8 of 8 unseen haplotypes | 2095 |
| A family-wide error background for the sequence test | marks real sequences more often than false ones (22% against 16%) | 2071 |
| A "contradicted" label for copies | a third of real copies called contradicted; fails on unseen planted data too | 2074, 2075 |
| Copy number difference as the predictor of where a reference fails | not concentrated there | 2076 |
| Simulated reads as a stand-in for real ones per family | rank correlation 0.46 against a bar of 0.5; pessimistic (95.3% against 99.5%) | 2078, 2079 |
| Assign a read to a unit inside a tandem array | units of two genomes do not correspond; reported at array level | 2063, 2066 |

The most the per-read ideas could have added on HG002: 359 reads, 0.29% of the family reads (row 2088).

## The switches

| switch | default | writes | checked |
|---|---|---|---|
| `RUSTLE_O2_PSV=1` | off | `PREFIX.o2.psv.tsv`; report columns `psv_label`, `psv_supported` | off = byte-identical on planted sets, HG002 and gorilla KB3781 through the pipeline (row 2092) |
| `RUSTLE_O2_READ_CLASS=1` | off | `PREFIX.o2.read_class.tsv.gz`, `.read_class.loci.tsv`; report columns `reads_shared`, `reads_contested`, `in_array` | off = byte-identical on planted sets, HG002 and gorilla KB3781 through the pipeline (row 2092) |
Both need alignments with `=` / `X` and refuse a file without them. On HG002 they add about 4 minutes to the stage.

## Limits that go with every statement
- One human individual's reads; one unseen ape (the chimpanzee); no second individual of an ape.
- Inside a tandem array "right" is the right array. Which unit a read comes from is not measured, and is not a stable
  question across genomes.
- 3.5-15% of family reads sit at copies whose place cannot be defined and are left out of the rates.
- The rules for the truth were shaped on HG002 and the gorilla; the chimpanzee and the eight other human assemblies were
  not used for that.
- Human gene models are used on the apes; a copy they do not mark counts as lost.
- The copy label `supported` and the sharing figure of the read classes each rest on a narrow or after-the-fact check
  (rows 2075, 2091): say so when quoting them.

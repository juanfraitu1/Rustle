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

## What was tried and is closed

| idea | result | rows |
|---|---|---|
| Place a read by the PSVs it carries (bubbles in a graph, own alleles, every copy as a path) | gives the alignment score back; fixed 9 wrong primaries, broke 89 | 1777, 1783, 2046 |
| Cluster reads by their variants, then assign | places only where the primary is already right | 1823, 1932, 2047 |
| Write the individual's own variants into the reference | fixed 9, broke 123 | 2053 |
| Add other humans' haplotypes as extra paths | their copies attract reads the own genome places elsewhere | 2033 |
| Choose among near-tied alignments by fewest differences, or with the individual's own alleles not counted | 66.9% and 66.0% right against the primary's 69.4% on the reads with something to go on | 2089, 2090 |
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

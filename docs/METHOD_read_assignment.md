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
A vote of other human assemblies is the one rule that moved reads and gained on every assembly it was confirmed on,
but it failed one of its two registered bars and is harmful on CHM13 (rows 2100, 2101).

## The procedure

| step | what is done | where in the pipeline | what was measured | row |
|---|---|---|---|---|
| 1 | Align, keeping every near-tied alternative and `=` / `X` in the CIGAR | stage `map` (`minimap2 -x splice:hq --eqx -Y -N 50 -p 0.1 --secondary=yes`) | later stages need the secondaries and the match / mismatch positions | 1973 |
| 2 | A read with no near-tied place elsewhere: the primary is its place (CLEAR) | default | right for 124,032 of 124,354 reads outside the contested pool = 99.7% | 2085, 2088 |
| 3 | A read whose other place differs in no base, indel or intron position: it belongs to every such place (SHARED) | default since 2026-12-05 (`RUSTLE_O2_READ_CLASS=0` = off); shares for quantities `RUSTLE_O2_SHARES=1` | 763 of 125,509 reads (0.6%); accepting every identical place moves 0.9946 to 0.9948 | 2090, 2091 |
| 4 | A read with a near-tied place that differs: the primary is kept and the read is marked (CONTESTED) | default since 2026-12-05 (`RUSTLE_O2_READ_CLASS=0` = off) | 1,080 reads; the primary is right for 69.4%; choosing by fewest differences 66.9%, by the individual's own alleles 66.0% | 2088, 2089, 2090 |
| 5 | Each copy is labelled by what supports it: `expressed` / `shared` / `homology_only` from read counts; `supported` when two reads carry the copy's own base | default (counts); `RUSTLE_O2_PSV` (sequence; default on since 2026-12-07) | `supported` copies are real in 111 of 112 and 130 of 138 on planted reads (0.98-0.99 with rule 3, row 2206); on real reads UNTESTED, see the last section | 1905-1918, 1991, 2074, 2075 |
| 6 | Each family carries its contested and shared read counts and whether its copies form an array | default since 2026-12-05 (report columns) | the contested share separates the 16 families that fail on other human assemblies from the 109 that never do, AUC 0.91 | 2086, 2091 |
| 7 | Inside a tandem array a read is assigned to the array | scoring rule; column `in_array` | units of two genomes do not correspond one to one; in 5 of 12 scorable families at least 13-26% of the reads come from units the reference lacks | 2063 (hand check), 2066 |
| 8 | A sequence that recurs in the reads and matches no copy is reported as a candidate allele or copy the reference lacks | `RUSTLE_O2_SEQUENCES=1` | on HG002, of those that could be judged, 459 are in its own genome and 98 are not; the SMN mix in 217 reads is one of its four SMN copies | 1926-1931, 2093 |

Step 8 has a second, wider form since 2026-12-05 (row 2154): stage `placed` searches every read of the family loci, not
only the tied ones, and the read classes (on by default since 2026-12-05, user) then mark the reads on a sequence the reference lacks beside their
class (`placed_sequence`; report column `reads_on_placed`). Why beside and not inside the classes: of the reads of 80
CHM13 copies set to N (two parts), 96-97% are CLEAR at the copy that absorbs them, so steps 2-4 cannot show them. The
mark is a copy or an allele the reference lacks, not a missing copy (rows 2010, 2083).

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

**Where this stands after rows 2094-2101 (2026-12-03 / 04), in one table.** Every row was registered before its count;
"new" = the eight haplotypes of HG00621, HG01106, HG02148, HG03540, which no rule was shaped on.

| row | what was asked | registered outcome | what it is worth |
|---|---|---|---|
| 2094 | set of places within 10 `ms` | not confirmed | the right place is in the set for about half of the wrong primaries; 4-7% of reads get a set |
| 2095 | set of exact `ms` ties; a model on other BAM fields | neither confirmed | ties repair 3-44%; AS, NM, `de`, minimizers, clipping, CIGAR shape add nothing to `ms` |
| 2096 | can the BAM say which assembly places best | fails | no: rank correlation -0.20 |
| 2097 | `ms` lead against MAPQ as confidence | fails | neither is better |
| 2098 | reads per place: EM or split against counting primaries | fails | EM within 10% of the plain count; a split is worse |
| 2099 | sets counted with an array as one place | exact ties HOLD, within 10 fails | exact ties leave > 99% of reads at one place on 17 of 17 |
| 2100 | ceiling of a vote across 17 assemblies | HOLDS | 36-94% of wrong primaries are right on most other assemblies |
| 2101 | the vote itself | gain HOLDS (8 of 8), fix / break bar fails (5 of 8) | gains on contig-level targets, HARMFUL on CHM13 |

The sections below give each in turn: sets (this section), the four further directions, the vote.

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
- **The one statement every bar has met:** the set of exact `ms` ties is never under the primary, holds the right
  place for 3-44% of the wrongly placed reads (>= 10% on 6 of 8 unseen references), and leaves more than 99% of the
  reads at one place when an array counts as one place.
- **Not tested:** another individual's reads; an ape on a third genome; what a downstream count does with a set.
  Every human reference held today has now been seen for these arms: a further test needs new references.

## Four further directions that do not move a read (rows 2096-2099)

`docs/PREREG_four_claims_2026-12-04.md`; HG002 reads on 17 human references (9 development, 8 new); read tables in
workspace `r2096_reference_choice`.

| row | question | bar | result | verdict |
|---|---|---|---|---|
| 2096 | Does the mean divergence (`de`) of the primaries rank the assemblies by how well they place the reads? | Spearman <= -0.60 over 17; per family <= -0.50 | -0.20; per family -0.09 (17 families) | both fail |
| 2097 | Is the `ms` lead over the best other copy a better confidence than MAPQ? | AUC + 0.02; fewer wrong reads among the clear reads than among as many by MAPQ (x 0.9); 6 of 8 new | AUC higher on 13 of 17 but by the margin on 4 of 8; MAPQ keeps fewer wrong reads on 15 of 17 | both fail |
| 2098 | Reads per place: the EM of stage `o2`, or an equal split, against counting primaries | misallocated share <= 0.9 x the primary count; 6 of 8 new | EM 2 of 8 (lower at all on 6 of 8); split 0 of 8 | both fail |
| 2099 | Sets with an array counted as one place | >= 98% of reads at one place; 6 of 8 new | exact ties 8 of 8 (99.2-99.75%); within 10 `ms` 3 of 8 (96.8-98.5%) | ties hold, band fails |

- **May be said:** the class "clear" and MAPQ are equally good filters; the EM does not count reads per place worse
  than the primaries do; with an array as one place the exact-tie set leaves more than 99% of the reads at one place.
- **May not be said:** that the BAM tells which assembly to use; that our confidence beats MAPQ; that the EM
  quantifies copies better than counting primaries (row 1970 said the same for planted reads).
- **Caveats.** Row 2096 has 17 points and CHM13 is the only complete assembly among them. In rows 2098 and 2099 the
  place unit merges arrays a little more coarsely than the truth (0.1-1.1% of the reads; the registered gate failed on
  this). In row 2098 the EM did not converge in 5,000 rounds on 6 of 17 references.

## A vote across separately mapped assemblies (rows 2100, 2101)

**Source of the idea.** ThesisVault, inspected on the user's goal (2026-12-04): Guitart 2024 (TBC1D3) and Dishuck 2025
(NPIP) map the reads separately to many haplotype assemblies and compare the primaries; Nurk 2022 notes that where a
read lands depends on which copies the reference holds. It is the one read-placing idea of the vault the register had
not closed (the others: rows 1351-1359, 1648, 1823, 2047, 2051, 2089). It differs from row 2033, which put other
humans' copies INTO one reference, where they attract reads.

**The rule (fixed before any count).** Target assembly T, panel = the other 16 human assemblies. The flanks of every
copy model of a panel assembly are aligned to T, which names the copy or array on T it corresponds to. A read's
primary on a panel assembly is one vote for that place on T. The read moves when at least half of the panel votes, one
place holds more than 2/3 of the votes, and it is not the place of T's primary. Nothing of the individual's own genome
is used.

**Ceiling (row 2100, `docs/PREREG_panel_vote_ceiling_2026-12-04.md`).** For the same reads: wrong on the target and right
on most of the other 16 = recoverable; right on the target and wrong on most others = at risk. Recoverable is 36-94%
of the wrong primaries on the 8 new targets; at risk is at most half of that on 7 of 8. Both bars hold.

**The vote (row 2101, `docs/PREREG_panel_vote_2026-12-04.md`).**

| target | primary right | moved | fixed | broken | right after | fixed >= 2 x broken and >= 20% of wrong | gain >= 0.001 |
|---|---|---|---|---|---|---|---|
| CHM13 (development) | 0.9946 | 777 | 201 | 467 | 0.9925 | fails | fails |
| HG00621 maternal | 0.9896 | 155 | 138 | 5 | 0.9907 | fails (9% of wrong) | holds |
| HG00621 paternal | 0.9875 | 470 | 355 | 9 | 0.9905 | holds | holds |
| HG01106 maternal | 0.9918 | 412 | 369 | 4 | 0.9948 | holds | holds |
| HG01106 paternal | 0.9644 | 2,354 | 2,339 | 7 | 0.9848 | holds | holds |
| HG02148 maternal | 0.9909 | 426 | 314 | 85 | 0.9928 | holds | holds |
| HG02148 paternal | 0.9881 | 396 | 246 | 58 | 0.9896 | fails (17% of wrong) | holds |
| HG03540 maternal | 0.9708 | 1,522 | 1,464 | 1 | 0.9827 | holds | holds |
| HG03540 paternal | 0.9923 | 457 | 295 | 152 | 0.9934 | fails (breaks) | holds |

Registered outcome: the gain bar holds (8 of 8), the fix / break bar fails (5 of 8, bar 6). Not "both hold".

- **May be said:** on a contig-level human assembly, a vote of other human assemblies places 0.1-2.0% more of the
  multi-copy family reads where the individual's own genome would than minimap2's primary does, on each of eight
  assemblies it was not shaped on; it is the first rule tested here that moves reads and gains on every confirmation
  reference.
- **May not be said:** that Rustle assigns reads better than minimap2; that the vote helps on CHM13 (it loses 0.2
  points there: 16 contig-level assemblies outvote a right primary on the more complete genome); that it passed its
  registered test; that it is in the pipeline (it is a scoring script, `bench/o2_truth/own_genome_sim.py panelvote`);
  that it applies to apes (it needs several assemblies of the species with copy models).
- **Caveats.** Inside arrays a fixed read is at the right array, not the right copy. The panel holds the target's
  sister haplotype. One individual's reads. The flag "most of the panel says the target lacks the copy" does not
  work (91-100% of the flagged reads are rightly placed).
- **Open (each a new rule, needing assemblies not seen here):** a quorum or margin that protects a right primary on a
  complete target; the vote without the sister haplotype; why CHM13 loses, by family.
- **Reusable:** workspace `r2101_panel_vote/` holds the place tables between assemblies (`cp/`, 9 targets x 16), the
  read tables with each read's primary copy (`tab/`) and the flanks (`fl/`).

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
| Rank the available assemblies from the BAM (mean divergence, near-tie share, MAPQ) | does not follow how well they place the reads (-0.20) | 2096 |
| The `ms` lead as a better confidence than MAPQ | neither is better | 2097 |
| Count reads per place with the EM or an equal split | EM within 10% of counting primaries, split worse | 2098 |
| A vote of other assemblies to move a read | gains on contig-level targets, fails its fix / break bar, harmful on CHM13 | 2100, 2101 |
| A family-wide error background for the sequence test | marks real sequences more often than false ones (22% against 16%) | 2071 |
| A "contradicted" label for copies | a third of real copies called contradicted; fails on unseen planted data too | 2074, 2075 |
| Copy number difference as the predictor of where a reference fails | not concentrated there | 2076 |
| Simulated reads as a stand-in for real ones per family | rank correlation 0.46 against a bar of 0.5; pessimistic (95.3% against 99.5%) | 2078, 2079 |
| Assign a read to a unit inside a tandem array | units of two genomes do not correspond; reported at array level | 2063, 2066 |

The most the per-read ideas could have added on HG002: 359 reads, 0.29% of the family reads (row 2088).

## The switches

| switch | default | writes | checked |
|---|---|---|---|
| `RUSTLE_O2_PSV` | **on** since 2026-12-07 (row 2206; `=0` off): per-copy test at distinguishing bases, labels `supported` / `not_carried` / `identical` / `unconfirmed` with read counts | `PREFIX.o2.psv.tsv`; report columns `psv_label`, `psv_supported` | off = byte-identical on planted sets, HG002 and gorilla KB3781 through the pipeline (row 2092) |
| `RUSTLE_O2_READ_CLASS` | ON since 2026-12-05 (user; `=0` = off) | `PREFIX.o2.read_class.tsv.gz`, `.read_class.loci.tsv`; report columns `reads_shared`, `reads_contested`, `in_array` | off = byte-identical on planted sets, HG002 and gorilla KB3781 through the pipeline (row 2092) |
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

## What the per-copy label `supported` has been tested against (2026-12-08, row 2219 and its amendments 2 and 3)

**State: validated on planted reads only. On real reads it is untested, not failed.**

| test | result | may it be quoted? |
|---|---|---|
| planted reads, seeds 2206-2208 (row 2206) | `supported` copies expressed 0.981-0.993; silent copies called `not_carried` 35 of 37 | yes |
| expressed copies called `not_carried`, real reads | 0 of 75 (KB3781), 1 of 418 (HG002), row 2219 | yes, with the limit below |
| `supported` copies expressed, real reads (`score-hg` P1) | 29 of 48 = 0.604 (KB3781, its own reference), 236 of 391 = 0.604 (HG002 on CHM13); 0.602 in row 2206 | **NO: withdrawn** |

Why the 0.60 is withdrawn. The origin truth of row 1785 (`r1785_truth_repair/{kb,hg}/reads.tsv`) was built by
`neutral_truth.py select` from reads whose primary lies on an ANNOTATED member of a Compara paralog family, then capped
per class. The label works on the de novo loci of the tie table. Of the reads that carry a `supported` locus, 16,100 of
17,154 (KB3781) and 52,614 of 55,575 (HG002) were never selected for the truth; the cap dropped 29 and 202. So:
- every one of the 19 + 155 `supported` loci the truth calls "silent" was judged on other reads (its carrying reads:
  479 of 483 and 6,381 of 6,452 never selected); none is contradicted by a carrying read;
- the `supported` loci the truth calls expressed are judged on other reads as well (27 of 29, 204 of 236);
- "silent" in that table means "no decidable read OF THE PANEL originates here".
The same holds for any other statistic of `score-hg` that divides by loci "with truth": it describes the panel.
The equal figure on the reference individual and on another individual (0.604 both) is therefore no evidence either way
about the effect of the individual; that question is open again.

Post hoc, not a registered measure: of the carrying reads the truth does decide, 345 of 383 (0.90) originate at the
labelled locus on HG002 and 6 of 9 on KB3781, all on loci the truth already calls expressed.

What would test it (proposed, not run): the origin of the carrying reads themselves on the parents' assemblies.
`PSV_DUMP=FILE psv_labels.py label ...` writes locus and carrying read; those reads, re-aligned, go through
`neutral_truth.py score` without `select`. Files of this check: workspace `r2219_o2_o3_attainment`
(`{kb,hg}.psv.tsv`, `{kb,hg}.carry.tsv`, `{kb,hg}.amend2.txt`, `amend2.py`).

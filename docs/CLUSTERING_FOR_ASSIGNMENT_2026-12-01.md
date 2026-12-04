# Is clustering of variants or errors needed to assign reads to copies? Evidence so far and what to test next (2026-12-01)

Synthesis of existing register rows, no new run. Written because the advisor holds that correlation clustering (as in Strainy)
and clustering of errors or variants are imperative for assigning reads to gene copies (O2). Purpose: keep the question open in a
checkable form. Nothing here is a ruling.

## The claim, split in three

1. Assignment: clustering is needed to decide which REFERENCE copy a multimapping read comes from.
2. Detection: clustering is needed to see sequences or copies the reference lacks (O3).
3. Cleaning: clustering is needed to tell read errors from real differences before counting sequences.

## 1. Assignment among reference copies: tested, no gain

| Row | Test | Result |
|---|---|---|
| 1823 | `copy_phasing` (Strainy port, correlation clustering) on HG002 against its own haplotypes, four quarters pooled | 1,673 decidable near ties: places 783, 26 wrong; the primary is wrong on 19 of them; fixes 0, breaks 7; sends 807 clear-lead molecules of reference copies to "new" copies |
| 1829 | 30,000 HG002 near-tied reads (ms gap <= 10), what could separate them | truth limit 68%; of the judged, 88% undecidable; of 1,159 decidable: reference lead 949, own variant 11, structure 17; the lead points wrong for 109 |
| 2043 | the same reads by gap | undecidable: gap 0 98.5%, 1-5 73.9%, 6-10 41.0% (ms) |
| 2041 | HG002 family reads at NPIP / TBC1D3 places, per read | primary at a possible origin for 523 of 584 (0.90); 339 (0.58) can originate from 2-5 copies even with the individual's haplotypes; ceiling of any provenance rule over the primary 0.10 |
| 1932 | correlation clustering as the candidate step of the sequence test | equals the plain folding (hom 97 v 98, het 108 v 106), purity 0.66 v 0.70, 1.5 x the time; stopped at development |
| 1786 | how far a score lead carries | keeping the primary above a lead of 10 is wrong 0.08-0.9%; below 6 the primary is wrong 11-33% |
| 1375-1377 | first Strainy port for O3 | not adopted ("detects but not sensitive") |

Why, in one paragraph: a cluster says which reads belong together, not which copy they come from. Naming the copy needs a
difference between the copies inside the read. Where the reference has one, the alignment score already uses it; where the
individual has one the reference lacks, row 1829 counts 11 reads; where there is none, nothing in the read decides.

## 2. Detection of sequences the reference lacks: clustering helps

- Row 2010: merging sequences by linked sites gives the count's recall (32 v 33 of 82 groups) at a sixth of the false calls (76 v
  480 null groups); a removed copy's pure cluster goes from a median 0.25 to 0.87 of its reads (development).
- `copy_phasing`: correlation clustering beats label propagation inside it (P5 0.829 v 0.660); row 1823: certified flag in 13 of 13
  families with >= 6 outside molecules, false flags rising with depth.
- Limit: on real reads the flag is not specific (row 2004: 18% of the reference individual's groups flagged on its own complete
  reference); most false calls are second-haplotype alleles (row 2010 follow-up).

## 3. Cleaning errors: a pileup helps, clustering adds little by itself

- Row 2040: family pileup + correlation clustering raises the share of kept non-reference sequences confirmed in the DNA from 0.663
  to 0.792 on HG002 (confirmed 420 of 426 kept); clustering alone +0.028 on HG002 (+0.123 on KB3781, did not transfer). Cost: 15%
  more real read differences set back. Candidate, not wired.

## What the evidence does NOT cover (the advisor's fair objections)

- Two individuals with truth (HG002, KB3781); 68% of HG002's near-tied reads are not judged at all.
- Reads are about 2 kb of transcript. Strainy links long genomic reads that overlap along a locus; 70% of the undecidable HG002
  reads sit on genes whose transcripts differ somewhere the read does not reach (row 1829).
- Our port of Strainy's logic was run, never the Strainy tool.
- No judged sample whose copies differ strongly from the reference (another individual on a T2T reference has no per-read truth).
- Row 1823 clustered per family with one setting (`--semi --guard --tie-ms 10`); no grid.

## To explore, each as a pre-registered row (none run)

| # | Question | Design | The advisor is right if |
|---|---|---|---|
| A (RUN, row 2044: STOPS) | Can reads that do not reach a separating site be placed THROUGH reads that do (transitive linking, Strainy's actual idea)? | HG002, the 5,871 undecidable reads of row 1829 with "copies differ elsewhere": link reads of one gene by shared own variants (heterozygous or copy-specific sites seen in >= 2 reads), propagate the placement of the decidable reads; judge on the own-haplotype truth. First a ceiling: how many undecidable reads share >= 1 informative site with a decidable read | the ceiling is >= 0.3 of the undecidable reads and the propagated placement is wrong <= 5% |
| B | Does clustering matter when the sample differs from the reference? | planted families with private and heterozygous variants (`bench/o2_families/plant.py --private / --het`, fresh seeds; check the planted-benchmark rules first): primary v primary + clusters, pair-level truth | clusters fix >= 0.2 of the primary's wrong reads without breaking more than they fix |
| C | Is the limit the read length? | the same HG002 loci with longer reads (HG002 genomic HiFi of row 2042, or ONT cDNA if available): share of near ties decidable by read length | the undecidable share falls with length and clustering places the gain |
| D | Does the Strainy tool itself do better than our port? | Strainy on the reads of 10-20 HG002 truth families against the family's copies as a graph; same truth as row 1823 | it places more decidable near ties than 783 of 1,673 at <= 26 wrong |
| E (RUN, row 2045) | Which of the "new copy" clusters of row 1823 are real? | the 807 molecules sent to new copies against HG002's haplotypes: allele, other copy, or error | most are alleles or copies the reference lacks, not errors |

Result of A (row 2044, 2026-12-01): for 91% of the undecidable HG002 reads (5,338 of 5,871 in the A population) the tied copies are identical over the whole read, so no link through the read's sequence can place them; 5.1% have copies that differ inside the read (mostly by 1-3 bases, where the read errs at the separating site). The ceiling of A is about 5% of the undecidable reads, under the 0.30 bar: A stops. What remains for these reads is a prior outside the read (expression share between copies, isoform structure, read ends), which is the EM labelling the `o2` stage already does, not clustering.

Result of E (row 2045, 2026-12-01): MIXED by the pre-registered measure, but 730 of the 807 'new copy' molecules are one heterozygous copy (APOBEC3C region) split into its maternal and paternal alleles; each allele differs from CHM13 at one site, and `copy_phasing` accepts a haplotype as a reference copy only when it equals one, so both became 'new'. 53 more are read-side (fit CHM13 as well as HG002). Lesson for any clustering used on another individual: haplotypes must be matched to reference copies with a tolerance for alleles, or every heterozygous copy looks like a new one.

Result of B (row 2047, run by another session; numbers read from `r2047_cluster_private/*.score.txt` on 2026-12-01, the row's verdict is its owner's to write): three fresh planted seeds whose copies carry private variants and a second allele, scenarios E/S/D pooled: the primary is wrong for 8,810 of 65,400 reads; `copy_phasing` sees 40,206 tied reads, abstains on 36,999 (92%), places 3,207 (3,168 right); it fixes 4 of the primary's wrong reads (0.05%) and breaks 37 (all on seed 2048, scenario S). The bar (fixes >= 0.20 x the primary's wrong reads and fixes > breaks) fails by three orders of magnitude. Control (sample = reference): fixes 0, breaks 0. So even where the sample differs from the reference, clustering does not name the copy the primary missed.

Result of B (row 2047, 2026-12-01): FAILS. Planted samples with private + heterozygous variants, fresh seeds 2047-2049: the primary is wrong for 8,810 reads; copy_phasing (row 1823 settings) places 3,207 tied reads, fixes 4, breaks 37; the control without private variants is the same (0 / 0). It places only where the primary is already right.

Result of C (row 2049, 2026-12-01): on real reads decidability FALLS with transcript-read length over the populated bins (0.155 / 0.117 / 0.076; the >= 4 kb bin has 48 reads, 0.375); in the genome the tied copies differ within 10 kb beyond the read for 95% of undecidable reads (5 kb: 59%). So DNA-level reads could place them; transcript reads cannot reach intron / flank differences.

Result of E (row 2050, 2026-12-01): of 404 judged 'new copy' molecules only 9% fit HG002's own genome better than CHM13 (same-family control 25%): the new-copy clusters are not the individual's sequence.

Result of D (row 2051, 2026-12-01): Strainy 1.2 itself finds no variant site in stranded Iso-Seq reads (its SNP filter needs both strands); with half the reads reverse-complemented it runs, and on the 3 of 15 HG002 families with reads from >= 2 copies it groups reads by copy no better than our port (median ARI 0.425 v 0.797). Thin panel.
Result of D widened (row 2055, 2026-12-02): on all 16 scorable HG002 families (four quarters) Strainy 0.447 v port 0.876 median ARI; port better in 11 of 16. Strainy over-splits. D is closed: the port stays.

Order suggested now: C or D (new data or a Strainy install). C and D need new data or a new tool install. C and D need new data
or a new tool install.

Result on the truth by place (row 2102, 2026-12-04): Strainy 1.2, the port and IsoCon's clustering, each cluster named by its clear reads, do not beat the primary on CHM13 or HG01106 paternal (port: 68 fixed / 104 broken and 100 / 29); named with the truth, Strainy and the port pass the bar on CHM13 only. Winnowmap hurts on CHM13 and helps on HG01106 paternal through one family (HLA-DRB). `docs/PREREG_three_methods_2026-12-04.md`.

## What can be said today

Clustering is useful for detecting and describing sequences that differ from the reference, and for cleaning them with a family
pileup. For assigning reads among the copies the reference already has, two direct tests show no gain and the measured ceiling
over minimap2's primary is about a tenth of family reads, most of which no read-level signal reaches. This is on 2 kb transcript
reads of two individuals; rows A to E are what would change the statement.

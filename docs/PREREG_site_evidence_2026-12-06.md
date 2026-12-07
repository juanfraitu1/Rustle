# PREREG: does variant-caller style evidence at a site tell an in-DNA difference from the rest? (register 2179, 2026-12-06)

## Current state
Registered before any site table was made. Script `bench/o2_truth/site_evidence.py`, workspace `r2179_site_evidence`.
RUN 2026-12-06 (job 4553954): V1, V2 and V3 all FAIL. Result at the end.

## Question (user /goal, 2026-12-06)
"We are unable still to differentiate PSVs from errors or other quirks of the reads. Can we see what other tools such as
WhatsHap do and port in any necessary modules? Do we need to perform pileups and variant calling-like steps too?"

Phasing tools (WhatsHap, HapCUT2, WhatsHap polyphase) do not find sites. They take a list of variant sites from a variant
caller and decide which reads go together. So the part of them that tells a variant from an error is the caller before
them: a pileup per site and a decision from several kinds of evidence (support, share of reads, base quality, sequence
context, position in the read, agreement with neighbouring sites). This row asks whether that evidence, computed on our
own tied groups, separates what today's rule cannot. It is a ceiling test of hand-made features with the truth, made
before installing or porting any caller.

What is already known and is not repeated here:
- Today's rule (A0): a difference seen in one read only is dropped, a read takes the alleles of the sequence it folds
  into. On HG002 0.663 of kept non-reference sequences are confirmed in its DNA (row 2040).
- A two-part pileup rule (row 2040, arm P: a substitution in a reference family column kept at >= 2 reads, any other at
  >= 10 reads and >= 0.10 of the covering reads) with correlation clustering raised that to 0.792 and set back 15% more
  real read differences. Not wired.
- Base qualities inside the sequence test did not help (row 1933). Clustering does not place reads among reference
  copies (rows 1823, 2047, 2102). 91% of undecidable near ties are identical over the whole read (row 2044).
- Editing (linked A>G) is detected and folded by default (rows 2011-2017).

## Data (both samples have been used on this line before; the features are new, the truth is the same)
The collections and truth of row 2040, unchanged: tied groups of the sequence test's cache (KB3781
`r1928_real_haplotypes/kb`, HG002 `r1931_hg002_sequences/hg`), reference family columns from `r2040_family_correction/
{kb,hg}/ref.paf`, truth from the reads' best hit on the individual's maternal and paternal assemblies (`mat.sam`,
`pat.sam`).

## Unit and label
- Unit: a SITE = one substitution (position, base) inside one tied group, carried by >= 2 reads (the differences today's
  rule lets through).
- Label, from the haplotypes only: `in DNA` when >= 0.8 of the carrying reads with a judgement match a haplotype at that
  base, `not in DNA` when <= 0.2, else `mixed` (counted, left out). A site needs >= 2 judged carrying reads.
- Groups with more than 1,000 distinct read patterns are left out, as the sequence test leaves them out (added before
  any table was made).

## Evidence per site (no haplotype enters)
1. `n` reads carrying it; `cov` reads covering the position; `frac = n / cov`.
2. `psv`: the base is in a reference family column (row 2040's definition).
3. `bq`: mean base quality of the carrying reads at the site.
4. `hp`: longest homopolymer the site touches, in the reference or made by the new base.
5. `edge`: median distance of the site to the nearest end of the read's aligned block (exon end or read end).
6. `indel`: share of carrying reads with an insertion or deletion within 5 bases.
7. `ts`: transition; `ag`: A>G or T>C (editing-like on one of the strands).
8. `link`: the phasing evidence. The largest Jaccard overlap between this site's carrying reads and the carrying reads of
   any OTHER site of the group (1 = the site always travels with another one, 0 = it travels alone).
9. `ends`: distinct (start, end) pairs among the carrying reads divided by `n` (independent molecules).

## Arms
- A0: keep every site (all have >= 2 reads). Its precision is the base rate.
- P: row 2040's frozen rule (`psv` and n >= 2, or n >= 10 and frac >= 0.10), read off the same table.
- M: logistic regression on the evidence above (standardised, log of `n` and `cov`), fit on KB3781's sites, applied
  unchanged to HG002's sites. If KB3781 has fewer than 200 sites in either class, M is instead fit and judged inside
  HG002 by five folds that keep each tied group in one fold; this is decided on the class counts alone.
- M-noPSV and M-noLink: the same without `psv`, without `link` (what each adds).

## Claims, judged on HG002 (precision = share of kept sites `in DNA`; recall = share of `in DNA` sites kept)
- V1 (the evidence separates): area under the ROC curve of M >= 0.90.
- V2 (better than the rule we have): at the recall of P, the precision of M is >= the precision of P + 0.05.
- V3 (phasing evidence carries it): M-noLink loses >= 0.03 of M's area under the curve.
Reported without a claim: the area under the curve of every single piece of evidence, class counts, the mixed share,
M's weights, and the same numbers for HG002 -> KB3781.

## Readings fixed in advance
- V1 and V2 hold: a variant-calling-like site step is worth building. Next row: a real long-read RNA caller (longcallR or
  Clair3-RNA) on the same sites against the same truth, and the step in front of the sequence test.
- V1 holds, V2 fails: the evidence separates, but no better than the two-part rule already tested. No caller is needed;
  the open question stays row 2040's (wire P or not).
- V1 fails: caller-style evidence does not tell these classes apart. The differences that are not in the DNA are then not
  errors in a caller's sense, and a pileup or caller step would not remove them.
- V3 tells whether a phasing module (agreement between sites) is the part worth porting, or the per-site evidence.

## My prediction
V1 fails narrowly (area 0.80-0.88): rows 1929-1933 found the non-DNA differences recurrent, in independent molecules,
substitutions outside homopolymers and not low in base quality, so the classic error evidence should be weak; `psv` and
`link` should carry most of what there is. V2 fails. V3 holds.

## Cost
Two jobs of under 15 minutes on one node each: about 0.3 node-hours.

## Result (2026-12-06, job 4553954, 326 s; `r2179_site_evidence/fit.txt`, tables `kb.sites.tsv`, `hg.sites.tsv`)
KB3781 had 1,128 / 1,081 sites, so the registered arm (fit on KB3781, judged on HG002) was used. Groups left out as
hypervariable: 1 and 13. Mixed sites left out: 102 and 441.

| arm, HG002 (12,792 sites: 7,427 in DNA, 5,365 not) | area under the curve | precision | recall |
|---|---|---|---|
| A0 (every site of >= 2 reads) | | 0.581 | 1.000 |
| P (row 2040's rule) | | 0.820 | 0.514 |
| M (all evidence) | 0.707 | 0.730 | 0.514 |
| M without the family column | 0.672 | 0.693 | 0.514 |
| M without linkage | 0.715 | 0.731 | 0.514 |

Single pieces of evidence on HG002 (area, direction free): share of reads 0.713, support 0.689, A>G-like 0.666, family
column 0.647, linkage 0.627, transition 0.592, coverage 0.561, distance to block end 0.554, base quality 0.538,
homopolymer 0.537, read ends 0.533, nearby indel 0.514. HG002 -> KB3781 (no claim): M 0.703, P precision 0.763 at
recall 0.577, M there 0.680.

- V1 FAILS (0.707, bar 0.90). V2 FAILS (0.730 against 0.820 + 0.05). V3 FAILS (dropping linkage raises the area by 0.009).
- My prediction: V1 fails (right, but I expected 0.80-0.88), V2 fails (right), V3 holds (wrong: agreement between sites
  adds nothing).

Reading, as fixed in advance: caller-style evidence does not tell these classes apart. The evidence a caller uses
against sequencing errors (base quality, homopolymers, nearby indels, position in the block) is at chance. The
differences that are not in the DNA are not errors in a caller's sense, and a pileup or caller step would not remove
them. The two-part rule P stays the best site rule measured.

Post hoc (not registered; description only):
- Share of sites in the DNA by read support, HG002: 2 reads 0.40 (5,018 sites), 3-4 reads 0.60, 5-9 reads 0.72, 10-29
  reads 0.78, 30 or more 0.92. KB3781: 0.33, 0.48, 0.56, 0.97, 0.97. Depth is what separates, and 39% of HG002's sites
  have exactly two reads.
- 9,280 of HG002's 12,792 sites are carried by 0.3 or more of the covering reads; 0.32 of those are still not in the
  DNA. These are thin groups, not rare alleles in deep ones.
- HG002: 0.64 of the not-in-DNA sites are A>G or T>C against 0.31 of the in-DNA sites (KB3781 0.40 against 0.36). The
  tables are made before the editing fold, so much of HG002's not-in-DNA class is editing that the fold handles when
  two or more such sites are linked.

Source reading of the same day (clones of WhatsHap, longcallR 3f4519b, Clair3-RNA 5090674; read, not run):
- WhatsHap `phase` needs a genotyped VCF, phases heterozygous sites only, removes no site, and does not report which
  read bases its minimum-error-correction solution flipped. It drops reads under mapping quality 20 and secondaries.
  Allele detection = edit distance of a window of 10 bases each side against both alleles, equal cost = no allele.
  `polyphase` needs the ploidy and assumes equal coverage per haplotype. Its candidate finder asks for 3 reads and 0.25
  of the reads.
- longcallR: mapping quality >= 20, no secondaries, depth >= 6, share >= 0.05, two bases of quality >= 10, dense-cluster
  and read-end homopolymer filters, strand-aware editing flag, diploid, a heterozygous site whose phase score is under
  11 becomes LowQual. No paralogue logic.
- Clair3-RNA: mapping quality >= 5, depth >= 4, share >= 0.08, pileup counts in a 33-base window, diploid, WhatsHap
  between two passes. No paralogue logic.
None of the three keeps the reads of a tied group, and all three need more depth than most of our sites have.

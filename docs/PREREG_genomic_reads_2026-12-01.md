# PREREG: are HG002's unexplained non-reference sequences in its genomic HiFi reads? (register 2042, 2026-12-01)

## Current state
Registered before any genomic read is counted (a89788f9). RUN 2026-12-01 (jobs 4531534, 4531581 grep, 4531768 count): G0 FAILS narrowly = NO VERDICT; G1 holds. Script `bench/o2_truth/genomic_kmers.py`, workspace `r2042_genomic_reads`.

## Question (user, step 1 of the plan after row 2040)
Row 2040's correction removes recurrent read differences that the haplotype assemblies do not explain. Whether that is
right depends on what those differences are. On HG002, 98 of 648 recurrent non-reference sequences among tied copies
are explained nowhere on either assembly (row 1933's table, today's defaults with the hypervariable guard). Rows
1929-1930 and 2039 removed mosaics, PCR duplicates, lower-scoring hits and patchworks of family alleles; the decisive
data named each time was the individual's genomic reads. KB3781 has none. HG002 has: PacBio HiFi DNA reads of the same
cell line (HPRC, 20 kb library, cells m64011_190830_220126 and m64011_190901_095311, about 16x together; md5 checked).

## Method
- Sequences and classes: row 1933's HG002 table (`r1933_quality_model/HG002g.none/g.o2.sequences.tsv`, >= 3 reads,
  non-reference), classed by row 1931's rule (`explain.py`, copied unchanged). The class counts must reproduce
  418 / 58 / 74 / 98 or nothing is scored.
- Each substitution of a sequence = one 31-mer of CHM13 centred on the site, with every other substitution of that
  sequence inside the window written in (alt). The window must lie inside one exon of the locus read at and hold no
  indel of the sequence; other sites are not scorable. Controls of the same window: ref (the reference base at the
  site) and two DECOYS (the site set to each of the two other bases).
- Counting: `grep -F` of all k-mers and their reverse complements over the genomic reads, then the number of reads
  holding each k-mer (either strand). A k-mer is PRESENT at >= 3 reads. The same k-mers are looked up in HG002's
  maternal and paternal assemblies (v1.1), anywhere.
- A sequence is IN DNA READS when >= 0.8 of its scorable sites' alt k-mers are present, NOT IN DNA READS at <= 0.2,
  partly in between.

## Claims
- G0 machinery (else NO VERDICT): of the sequences in the DNA at the best hit (418), >= 0.90 are IN DNA READS.
- G1 specificity (else NO VERDICT): decoy rate over those sequences' sites <= 0.10.
- F, the answer: the share of the 98 unexplained sequences IN DNA READS, read by bands fixed now:
  - F >= 0.5: MOSTLY REAL DNA the assemblies lack or the alignment judge missed. A correction must NOT remove them;
    correction work targets one-read noise only, and the S measure of row 2040 counted real sequences as wrong.
  - F <= 0.2: MOSTLY NOT IN THE DNA (library, RT or RNA-level). They are a legitimate target for correction, and the
    per-sequence labels become a training and judging set.
  - in between: MIXED; the per-sequence labels are the result, the bands give no single reading.

## Described, not judged
- Of unexplained sequences IN DNA READS: share whose alt k-mers are also in an assembly (the judge's alignment missed
  them) or in none (sequence the assemblies lack).
- Editing-like sequences (every site A>G on the transcript strand, >= 2 sites; row 2011's class): expected NOT in DNA
  reads; reported apart, since the editing fold (default since 2026-12-01) already handles them.
- The partly explained (74) and one-lower-place (58) classes; read counts of alt against ref k-mers.

## Limits stated now
- About 16x: a variant in one copy of one haplotype has about 8 reads; P(<= 2 reads) about 1-2%. A k-mer can be present
  because ANOTHER copy carries the same 31 bases; that still means the bases are in this individual's DNA.
- Same cell line, different growths: a somatic or culture variant can differ between the DNA and RNA batches.
- Substitutions only (indels were 5% of row 1928's unexplained alleles).

## Predictions (mine)
G0 and G1 hold. F MIXED, about 0.3: the HG002 assemblies are near complete, so most of these should not be in the DNA,
but collapsed segmental duplications leave room for some. Of those in DNA reads I expect most to be absent from both
assemblies (collapses), not missed by the alignment judge.

## Result (`r2042_genomic_reads/score.txt`, `sequences.tsv`, `counts.tsv`)
Classes reproduced exactly (418 / 58 / 74 / 98). 7,712 k-mer windows; 1,716 sites not scorable (window leaves the
exon), 110 more (indel or N in the window). Scored sequences: 382 / 55 / 62 / 76. Reads holding some k-mer: 2.24 M of
the two cells (family regions are repetitive); counting was moved from one core to 72 (same rule, `count` parallel).

| class | sequences | in DNA reads | partly | not | sites | alt present | decoy rate |
|---|---|---|---|---|---|---|---|
| in the DNA at the best hit | 382 | 335 (0.877) | 43 | 4 | 3,671 | 0.885 | 0.075 |
| one lower-scoring place | 55 | 32 | 9 | 14 | 484 | 0.727 | 0.053 |
| partly explained | 62 | 25 | 22 | 15 | 317 | 0.596 | 0.155 |
| explained nowhere | 76 | 26 (0.342) | 26 | 24 | 275 | 0.440 | 0.162 |

- **G0 FAILS (0.877, bar 0.90): NO VERDICT.** F = 0.342 is not read by its bands.
- G1 holds (0.075).
- Why G0 fails (described after the run): the windows are CHM13 with the sequence's own substitutions written in. When
  the individual's copy differs from CHM13 elsewhere in the 31 bases (a difference the sequence test does not list
  because every read of the group carries it), neither the alt nor the ref k-mer exists in its DNA. That is 385 of
  3,671 confirmed sites (ref and alt both under 3 reads) and 78 of 275 unexplained sites. Where the window exists in
  the reads, confirmed sites are present 3,249 of 3,286 (0.989): the counting works, the window building does not.
- Described, no verdict: where the window exists, unexplained sites are present 121 of 197 (0.61). EVERY present
  unexplained alt k-mer (121 of 121) is also somewhere in HG002's assemblies: no sign of sequence the assemblies lack.
  Their decoy rate is 0.16, so some of that presence is repeat context that many copies share.
- Editing-like sequences: 19 of the 76 unexplained (8 not in DNA reads, 10 partly, 1 in). The default editing fold
  already targets that class.
- Predictions: G0 wrong (the window rule, not coverage); G1 right; "most in DNA reads are absent from the assemblies"
  WRONG (0 of 121 sites absent).
- Next, if wanted, a new row: build each window from the individual's DNA context (the read's best haplotype hit or
  the sequence's own reads) instead of CHM13; same claims.

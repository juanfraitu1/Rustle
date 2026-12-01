# PREREG: are HG002's unexplained non-reference sequences in its genomic HiFi reads? (register 2042, 2026-12-01)

## Current state
Registered before any genomic read is counted. Script `bench/o2_truth/genomic_kmers.py`, workspace `r2042_genomic_reads`.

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

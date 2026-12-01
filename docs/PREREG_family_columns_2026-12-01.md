# PREREG: are KB3781's unexplained non-reference sequences a patchwork of alleles found elsewhere in the animal's own family copies? The family pileup (register 2039, 2026-12-01)

## Current state
Registered before any result. Script `bench/o2_truth/family_columns.py`, workspace `r2039_family_columns`.

## Question (advisor via the user, 2026-12-01)
The advisor's suggestion: share information across a family by stacking its members in a pileup, so that a sample variant
can be read against the bases every member carries in that column. Rows 1929 and 1930 left 47 of KB3781's 107 recurrent
non-reference sequences "explained nowhere": recurrent in independent molecules, with a substitution spectrum like that
of related copies, yet absent from both of the animal's haplotypes at the read's best hit, absent from every single
lower-scoring hit (`-N 200 -p 0.2`), and not mosaics with one switch between TIED copies. What those checks did not cover:
- a variant compared column by column against EVERY homologous segment of the animal's DNA. A segment can be a distant or
  partial copy (an exon of a pseudogene, an older paralogue) that no read aligns to as a whole, and the families stage
  lists no member beyond the tied group for 82 of the 100 sequences;
- a patchwork in which different variants of one sequence come from different members (several switches; row 1929
  tested one switch between tied copies only; row 1930 tested one hit at a time).

## Method
- Sequences: KB3781's sequence-test output at today's defaults (`r1928_real_haplotypes/kb/g.o2.sequences.tsv`, >= 3
  reads, non-reference), classed exactly as in row 1930 (`r1930_lower_hits/explain.py`, rule copied; the class counts must
  reproduce row 1930's 47 / 5 / 8 / 47 or nothing is scored).
- Family columns: each exon of the locus the sequence was read at (`g.multicopy.gtf`, reference GGO.fa) is aligned to
  the maternal and the paternal haplotype assembly of KB3781 (`minimap2 -c --cs -x asm20 -s 40 -m 20 -N 2000 -p 0.01`).
  Every hit is a member segment. A column = one reference position of the exon; its bases = the base every hit puts
  there (reverse complemented for hits on the minus strand).
- A variant site (position, alternative base, as in the `alleles` column) is CARRIED when at least one hit has the
  alternative base in that column. DECOY = the same column with each of the two bases that are neither the reference nor
  the alternative; decoy rate = the mean of the two.
- A sequence is a PATCHWORK when >= 0.8 of its substitution sites are carried.

## Claims
- C0 machinery (must hold, else NO VERDICT): of the sequences in the DNA at the best hit (row 1930: 47), >= 0.90 are
  patchworks by this rule (their own copy is one of the hits).
- C1: of the sequences explained nowhere (47), >= 0.50 are patchworks.
- C2 specificity: over the sites of those 47 sequences, carried rate >= 3 x decoy rate.
The patchwork explanation holds only if C0, C1 and C2 all hold. Then HG002 (row 1931, 98 sequences explained nowhere)
is the confirmation sample in a new row, scored by the same script.

## Described, not judged (the advisor's "PSVs like SNPs" question)
- Share of the sample's variant sites that sit at a family PSV column (some hit differs from the reference there), for
  each class.
- Hits per exon; members needed to cover a patchwork's carried sites (greedy); whether those hits fall at the tied
  loci, at other loci of the same `families` family, or outside any family.

## Predictions (mine)
C0 holds. C1 FAILS (about 0.25): row 1929 found three quarters of these mismatches absent from the closest copies, and more
distant copies should carry a given base less often, not more. C2 holds (the alternative bases are not random). I expect
most variant sites of the unexplained class to fall OUTSIDE PSV columns, meaning they look like new variants rather
than known paralogue differences.

## Result
(not run)

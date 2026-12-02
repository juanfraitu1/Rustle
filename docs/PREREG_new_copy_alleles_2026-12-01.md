# PREREG row 2045: are the 807 "new copy" molecules of row 1823 HG002's alleles? (2026-12-01)

Test E of `docs/CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`; user: "lets check if those are alleles". Written before any count of
this row is seen.

## Question

Row 1823 ran `copy_phasing` (correlation clustering, the Strainy port) on HG002 and put 807 clear-lead molecules on "new" copies,
although the own-haplotype truth places each at ONE CHM13 copy (truth kind `one`: decidable, a single origin among its CHM13
loci). So none of them comes from a copy CHM13 lacks, by construction. What made the clustering call them new: HG002's own allele
of that copy differing from CHM13 (the reads cluster apart because the individual differs from the reference), or something in
the reads themselves (errors, clipping)?

## Data

`goal_multicopy_dev/cc_all/` (row 1823, all four HG002 quarters): `run.o2.tsv` (assignments), `truth.tsv`, `tie_split.tsv`.
Molecules: truth kind `one`, assigned `new:*`, clear on ms (two best CHM13 places more than 10 apart; `records.near_tied`), as
row 1823's scorer; expected 807 (a count that differs is reported, and the row reads the population it finds). Control: truth kind
`one`, clear, assigned ABSTAIN, in the same families. All CHM13 records of these reads re-extracted from Fritz's
`reads/HSA/HG002_kinnex.t2t.bam`; HG002 v1.1 mat / pat indexes `r1776_hg002_room/{mat,pat}.mmi`, mapped as `neutral_truth.hap_hits`.

## Measure (`bench/o2_truth/new_copy_alleles.py`)

Per molecule: NM_ref = the lowest NM of its CHM13 records on the truth's origin locus; NM_hg = the lowest NM over its HG002 hits
(mat or pat); D = NM_ref - NM_hg = differences from CHM13 that HG002's own genome explains. Which haplotype fits better (mat, pat,
equal). Per new cluster: its molecules' share with D >= 2.

## Decision rule (on the new-copy molecules)

- ALLELES: >= 0.50 have D >= 2, AND that share is >= 2 x the control's.
- READ-SIDE (errors, clipping): >= 0.50 have D <= 0 (the read fits CHM13 as well as HG002, so no sequence difference of the
  individual explains the split).
- Otherwise MIXED, described by the shares.

## Prediction

ALLELES: the clustering splits a copy's reads by HG002's alleles, as row 1823 guessed ("HG002's alleles differ from CHM13's"); I
expect >= 0.6 with D >= 2 and the control under 0.3.

## Limits

One individual; D counts edits, not their positions, so an allele and a cluster of shared read errors at the same site are not
told apart when HG002's genome carries neither; truth kind `one` excludes reads with several possible origins.

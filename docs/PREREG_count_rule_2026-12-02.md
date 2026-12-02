# PREREG r2056: the counting rule for putative new copies (2026-12-02)

User: "lets try both but lets start with the counting rule" (after the F60 look in row 2055: the port's two "putative new
copies" in CCZ1/CCZ1B were the maternal alleles of the two known copies).

## Question
From transcripts alone, can the port's putative new copies be kept only where the family has MORE groups than one individual
can carry (2 versions per expressed copy), and does that drop the allele look-alikes while keeping real extra copies?

## Panel
HG002, every family of `goal_multicopy_dev/cc_all` (in.copies.tsv), reads of the four quarters (row 2055's `port/all.bam`),
copy_phasing re-run with `--dump`, same flags as row 2055 (`--clusterer cc --semi --guard --tie-ms 10`). Workspace
`r2056_count_rule`, `bench/o2_truth/count_rule.py`.

## Rule (fixed here)
Real groups = merged haplotypes with >= 6 reads (MIN_SUPPORT) whose fate is not duplicate / chimera. Expressed copies = copies
whose pile has >= 6 reads. OVER COUNT = groups > 2 x expressed copies. Putative calls are kept only in over-count families.

## Truth
The family's pile reads aligned to HG002 mat and pat (splice:hq -uf, primaries). On each haplotype, reads with MAPQ >= 10,
spans merged within 20 kb, loci with >= 6 reads. EXTRA = mat or pat loci > CHM13 annotated copies of the family.
Known weakness: MAPQ >= 10 drops reads of near-identical copies on the haplotypes too, so EXTRA undercounts there.

## Bar
K1: the rule drops >= 0.80 of the putative calls in no-extra families AND keeps >= 0.50 of those in extra families (needs
>= 5 such calls; fewer -> keep NOT TESTABLE, reported as such, K1 not passed).
Described: family-level precision / recall of OVER COUNT against EXTRA; F60 (expect dropped).

## Prediction
Drop holds (few families exceed 2 x); keep is weak or not testable: K1 does not pass.

## Current state (2026-12-02)
K1 FAILS: drop 0.714 of 21 (bar 0.80), keep 1 of 3 (not testable). 22 families over count, 10 truth extra, 2 both. The port's
group count is dominated by over-splitting (F51: 37 groups, 4 copies, one expressed locus per parent), so counting its groups
does not count versions.

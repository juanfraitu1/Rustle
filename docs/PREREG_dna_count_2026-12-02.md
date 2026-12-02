# PREREG r2057: copy number from the individual's DNA decides the putative new copies (2026-12-02)

User: "lets try both but lets start with the counting rule"; this is the second one (the counting rule, row 2056, FAILED).

## Panel and truth
Row 2056's: HG002, every cc_all family, its putative calls (`r2056_count_rule/dump.jsonl`) and its truth column
(`truth_extra`: more expressed loci on mat or pat than CHM13 copies). Fixed before this row; not recomputed.

## Rule (fixed here)
HG002 HiFi DNA (`r2042_genomic_reads/dna/*.Q20.fastq`, ~16x) on CHM13 (map-hifi). Depth per copy = mean depth over its
exons (`samtools bedcov`, default read filters, MAPQ 0 included so reads of near-identical copies still count somewhere).
Baseline = median mean depth over 2,000 random autosomal 10 kb windows (seed 2057). Family excess
E = sum(2 x copy depth / baseline) - 2 x copies. OVER = E >= 0.75. Putative calls are kept only in OVER families.
`bench/o2_truth/dna_count.py`, workspace `r2057_dna_count`.

## Bars
K1 drop >= 0.80 of the putative calls in no-extra families (as row 2056).
K2 (new, because HG002 has only 3 putative calls in extra families): family level, OVER against truth_extra, precision >= 0.50
AND recall >= 0.50. Pass = K1 and K2.

## Prediction
K1 holds (few families show excess). K2: unsure; the truth is unvalidated and counts EXPRESSED loci, while depth counts
all copies, so unexpressed extra copies count against precision. Leaning FAIL on precision.

## Current state (2026-12-02)
FAILS: K1 drop 0.810 (holds), K2 precision 0.021, recall 0.100. Baseline depth 16.9. 8 of 10 truth-extra families have a DNA
deficit: the expressed-loci truth of row 2056 is likely wrong, so neither rule has been judged against a trustworthy truth.

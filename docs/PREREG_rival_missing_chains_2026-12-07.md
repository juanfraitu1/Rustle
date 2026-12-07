# PREREG: why a StringTie or FLAIR chain is not in Rustle (row 2202, 2026-12-07)

User goal (2026-12-07): establish how Rustle differs from StringTie and FLAIR; can every chain those tools produce and
Rustle lacks be explained? The instrumented StringTie (`~/stringtie_modded`) may be used. Descriptive; the bar is on
completeness of the explanation, not on which tool is right.

## Inputs (cached, nothing reassembled)
- Gorilla testis OR6737: Rustle `r2104_family_transfer/or/x.*` (`all`, own-pool seeding, 2026-12-04); human testis A119b:
  `r2109_exon_share_threshold/t0.1/a1/x.*` (same driver generation).
- StringTie 3.0.1 `-L` and FLAIR collapse, de novo, the GTFs of the public comparison page
  (`advisor_share/assembler_plot_2026-11-10/gffcompare/{GGO,A119b}.{stringtie,flair.isoforms}.gtf`).
- The sample BAMs (every record).

## Method (`bench/rival_missing/why_missing.py`)
Multi-exon chains only, compared without strand. For each rival chain absent from `x.final.gtf`, the first cause that applies:
in `x.gtf` (a final layer removed it); in `x.polish_reasons.tsv` (rule name); in the one-read tier; in the floor-1 run's
table (rule name); otherwise never a candidate, and the alignment records are asked (`bench/o2_truth/missed_evidence.py`:
exact read, near read, tiled by partial reads, introns only across reads of other isoforms, introns in no record).

A chain counts as EXPLAINED when its cause is a named Rustle rule, or a read-level fact that makes the absence a
consequence of Rustle's design (no record carries the chain: Rustle reports only chains a read shows; the chain is only
on secondary records; one read). UNEXPLAINED = an exact primary record of mapping quality >= 1 on >= 2 reads and no table
row, or any chain the cascade cannot place.

## Claims, fixed before the run
- C1: unexplained <= 1% of the missing chains, for each tool on each sample. Every unexplained chain (or 30 at random if
  more) is then examined by hand until it has a cause or is reported as open.
- C2 (my prediction): for StringTie, > 50% of the missing chains have no read with the exact chain (it reports paths of
  its graph).
- C3 (my prediction): for FLAIR, > 50% of the missing chains are in Rustle's tables or one-read tier (Rustle saw the
  chain and removed it by rule), sub-chain collapse and the isoform fraction being the two largest causes.
- Follow-up with the instrumented StringTie: for five StringTie chains with no exact read, the trace must show the
  reads and the graph path that produced them.

## Not claimed
Which chains are right. Single-exon transcripts. Ends.

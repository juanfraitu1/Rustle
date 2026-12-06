# Pre-registration, row 2176: the strict family table on a mouse testis sample (2026-12-06)

User, 2026-12-06: "could we try to find a testis mouse sample?" Written before the reads were downloaded.
Workspace `r2176_strict_mouse_testis`.

## Sample (found in ENCODE, long read RNA-seq, Mus musculus, testis; two experiments exist)
- **Judged: ENCSR001WAO**, file ENCFF211PZS: adult male C57 testis, capped mRNA, PacBio Sequel II, 1,313,245 reads
  (0.63 GB), Guigo lab, released 2026-05-13.
- Reported if run: ENCSR056XAD, file ENCFF253YFQ: the same tissue on Oxford Nanopore MinION, 14,185,333 reads.
Neither has been downloaded or looked at. Mapping as every other sample (`genomes/map_reads.sbatch`), then
`rustle_pipeline.sh all --no-flag --gff gencode.vM27.gtf` with `RUSTLE_STRICT_FAMILIES=1`, as committed. Truth and
levels of row 2174 (mouse Compara paralogues; mouse level, rodent level). Rule of row 2170 frozen.

## Why this sample
Row 2174 (adrenal, cortex, heart) could not show a gain because somatic tissues have almost nothing of the kind the
rule removes. Testis is where the tandem families and their fusion partners are expressed; on human testis the rule
removed a third of the unrelated pairs (row 2171).

## Claims (one sample; stage family -> strict table; each holds or fails)
- S1 rodent-level recall falls by at most 0.02.
- S2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- S3 rodent-level precision rises by at least 0.02.
- S4 mouse-level recall falls by at most 0.01.
If the stage's family has fewer than 10 pairs related by no source, S2 and S3 cannot be judged and count as failing.

## Limits known beforehand
The library is unstranded capped cDNA and the mapping assumes forward-strand reads (`-uf`), as for the other ENCODE
mouse samples; reads in the other orientation lose their splice signal. The share of spliced primary reads on each
strand is reported. 1.3 million reads is a small sample (the adrenal run had a comparable BAM).
Mouse "unrelated" pairs are mostly predicted and zinc-finger genes the truth does not pair (row 2174), which the rule
should leave alone; so a real gain here needs fusion partners to exist.

## Predicted
S1 holds; S4 fails or holds narrowly (a zinc-finger member may leave again, as Zfp931 did); S2 and S3 fail: I expect
the mouse false pairs to be the truth's gaps here too.

## Reading
S1 to S4 hold: first confirmation outside human; goes to the user. S4 or S1 fails: the rule costs members in mouse
testis too; it stays a human-only opt-in. S1 / S4 hold, S2 / S3 fail: harmless, gain not shown; the false-pair half of
the goal is closed as "human only".

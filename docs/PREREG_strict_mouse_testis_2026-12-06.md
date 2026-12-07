# Pre-registration, row 2176: the strict family table on a mouse testis sample (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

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

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): S1 HOLDS (1 of 1; before HOLDS, 1 of 1); S2 FAILS (0 of 1; before FAILS, 0 of 1); S3 FAILS (0 of 1; before FAILS, 0 of 1); S4 HOLDS (1 of 1; before HOLDS, 1 of 1). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| S1 | rodent recall, stage -> strict, falls <= 0.02 | mouse testis | 0.395 -> 0.394 | 0.395 -> 0.395 | holds |
| S1 | rodent recall, stage -> strict, falls <= 0.02 | **VERDICT (needs 1 of 1)** | 1 of 1 | 1 of 1 | **HOLDS** |
| S2 | share of pairs related by no source <= 0.75 of the stage | mouse testis | 0.094 -> 0.094 | 0.094 -> 0.094 | fails |
| S2 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 1 of 1)** | 0 of 1 | 0 of 1 | **FAILS** |
| S3 | rodent precision, stage -> strict, >= +0.02 | mouse testis | 0.902 -> 0.902 | 0.902 -> 0.903 | fails |
| S3 | rodent precision, stage -> strict, >= +0.02 | **VERDICT (needs 1 of 1)** | 0 of 1 | 0 of 1 | **FAILS** |
| S4 | mouse-level recall, stage -> strict, falls <= 0.01 | mouse testis | 0.530 -> 0.529 | 0.530 -> 0.530 | holds |
| S4 | mouse-level recall, stage -> strict, falls <= 0.01 | **VERDICT (needs 1 of 1)** | 1 of 1 | 1 of 1 | **HOLDS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, jobs 4553478 map, 4553479 run and score; `r2176_strict_mouse_testis/testis.{rodent,mouse}.txt`)
Download verified by ENCODE's checksum. 1,313,245 reads in, 1,304,733 primary mapped. The strand report I planned is
uninformative: with forward-strand mapping every spliced read carries the same tag, so the share of reads lost to
orientation is not known. `all` with the switch on ran to the strict table (exit 0).
Stage family: 1,317 loci in families, 4,712 predicted coding pairs, precision 0.902 at the rodent level (the best
stage precision of any sample on this line).

| claim (stage -> strict) | result | |
|---|---|---|
| S1 rodent-level recall (-0.02 at most) | 0.395 -> 0.394 | HOLDS |
| S2 unrelated share (to 0.75) | 0.094 -> 0.094 | FAILS |
| S3 rodent-level precision (+0.02) | 0.902 -> 0.902 | FAILS |
| S4 mouse-level recall (-0.01 at most) | 0.530 -> 0.529 | HOLDS |

11 loci flagged by the veto, 3 leave; they take 14 pairs, all 14 true (kallikrein genes), no false pair.
Registered reading: **harmless, gain not shown; the false-pair half of the goal is closed as "human only".**
My prediction was right on all four (S4 held).
Why (description): of the 443 pairs related by no source, 334 are Gm-Gm, 46 Gm-Zfp, 16 Zfp-Zfp; 354 share one name
stem and 413 involve a predicted (Gm) gene. As in the somatic tissues and in gorilla, they are family members the
truth does not pair, not fusion partners. Mouse testis has tandem families in number (4,252 true pairs found) but
the stage does not join them with partner genes the way it does in human (GOLGA, NPIP, NBPF).
Not run: the Nanopore library of the same tissue (ENCSR056XAD).

# PREREG: a second read count per transcript that includes partial reads (row 1997, 2026-11-29)

User: pre-register and run an opt-in second count (exact reads plus partial reads shared by an EM), judged on a set with
known counts before anything reads it. Background: `docs/PARTIAL_TRANSCRIPTS_OTHER_TOOLS_2026-11-29.md` (a read covering
only part of a chain is counted for no transcript: 8-9% of the spliced primaries of WTC11).

## The count (`tools/partial_counts.py`, frozen before the judged run; md5 in workspace `r1997_partial_counts/frozen.md5`)
A primary read is PARTIAL for a transcript when its intron chain is a contiguous piece of the transcript's chain and both
read ends lie inside the exons flanking that piece (10 bp slack). Per contig an EM shares each partial read among its
compatible transcripts in proportion to their counts (start: exact count + 0.01; 50 rounds). `count = exact + partial`.
A side table only: no GTF attribute, no filter and no stage reads it.

## Development (looked at): fly simulated (IsoSeqSim), assembly `r1987_one_read_loci/sp/dme/x.gtf`
Partial reads 1.3% of the spliced primaries; 662 of 6,784 matched transcripts change, 553 (0.835) closer to the truth;
summed |count - truth| 0.885 x; counted / true 0.996 -> 1.010. The simulator truncates few reads: little room.

## Judged once (scorer `bench/o2_truth/partial_counts_score.py`)
- Simulated mouse and zebrafish (assemblies `sp/mmu`, `sp/dre`; truth = primary reads named after the transcript,
  matched by exact chain).
- SIRV mix E0 (61 spliced isoforms, equimolar) in two real PacBio libraries: mouse ES (`reads/MMU/MMU_ES_mm.bam`) and
  WTC11 LRGASP (`r1989_unspliced_support/sirv/pacbio.bam`); counted on the TRUE isoforms (`genomes/MMU/MMU.ref.gtf`).

Bars (fixed before the development result was seen, not moved after it):
- C1, both simulated sets: of the matched transcripts whose count changes by >= 0.5 read, >= 80% move closer.
- C2, both simulated sets: summed |count - truth| falls by >= 20%.
- C3, both SIRV libraries: median |log2((count + 1) / (median + 1))| over the isoforms falls by >= 0.05.

Predictions: C1 holds; C2 FAILS (too few partial reads in the simulation, as on fly); C3 holds on both.
A pass makes a candidate opt-in column, not a default; wiring it is the user's call.

Limits known beforehand: the simulated assemblies and the SIRV libraries were used by other rows (for other questions);
the SIRV count is on the true isoforms, so it tests the sharing rule, not the assembly; primaries only.

## Outcome (job 4521976, scripts unchanged since the freeze)
| set | partial reads | changed | closer (C1 >= 0.80) | summed error (C2 <= 0.80 x) |
|---|---|---|---|---|
| mouse simulated | 1.5% | 4,789 of 25,428 | 0.820 | 0.823 x |
| zebrafish simulated | 2.4% | 2,348 of 12,293 | 0.920 | 0.763 x |

| SIRV library | partial reads | spread, exact | spread, with partial (C3: lower by >= 0.05) |
|---|---|---|---|
| mouse ES | 4.2% | 0.770 | 0.732 |
| WTC11 | 4.0% | 1.053 | 1.065 |

- C1 HOLDS (0.820, 0.920). C2 FAILS (mouse 17.7% lower, bar 20%; zebrafish 23.7%). C3 FAILS (-0.038 and +0.012).
- Predictions: C1 right, C2 right (narrowly), C3 WRONG: on real spike-in reads the equimolar isoforms do not come closer.
- Reading: the count moves in the right direction where the truth is the reads themselves (simulated), by less than the
  bar; on real reads the unevenness between SIRV isoforms is not made by partial reads (they are 4% of the reads while
  counts differ by a factor of 1.7-2). Not a candidate; `tools/partial_counts.py` stays an unwired script.
- Not tested: partial reads given to transcripts that were NOT assembled (5% of spliced reads match no transcript), and
  secondaries.

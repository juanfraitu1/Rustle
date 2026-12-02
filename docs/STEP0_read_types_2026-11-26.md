# STEP 0: the pipeline on reads that are not FLNC (row 1973, 2026-11-26)

The user's request: harden the pipeline so that someone with CCS reads that were not refined to FLNC, or with nanopore
reads, benefits fully. This step measures where the unchanged pipeline breaks. Description only, no bar.

## Design
- Reads: the 648,764 FLNC reads of gorilla testis OR6737 whose primary alignment lies on NC_073228.2, NC_073236.2 or
  NC_073243.2, mapped again to the whole genome.
- `bench/readtypes/degrade.py` turns them, molecule by molecule and with the names kept, into
  - **raw-CCS-like:** 5' primer + read + polyA tail (15-60) + 3' primer, half of the reads reverse-complemented;
  - **noisy:** uniform errors at 3% or 8% per base (a third each substitutions, insertions, deletions).
- Every arm holds the same molecules, so arm A (FLNC, the usual flags) is the answer.
- `bench/readtypes/read_agree.py`: per read, the primary alignment against arm A's (place, transcript strand, intron
  chain). `bench/o2_families/depth_score.py`: spliced intron chains of each assembly against arm A's 9,642.
- Mapping: `minimap2 -a PRESET --eqx -Y -N 50 -p 0.1 --secondary=yes`; `assemble --seed-pool good` with the flags of the
  current real runs. Workspace `r1973_read_types_step0` (`reads.sbatch`, `arm.sbatch`, `snap.sbatch`, `result*.txt`).

## Result
| arm | preset | reads at the same place | same strand (spliced / unspliced) | same intron chain | A's chains kept | chains added |
|---|---|---|---|---|---|---|
| B1 raw-CCS-like | `splice:hq -uf` | 0.9996 | 0.500 / 0.501 | 0.536 | 6,743 (69.9%) | 632 |
| B2 raw-CCS-like | `splice:hq` | 0.9996 | 0.997 / 0.501 | 0.995 | 9,560 (99.1%) | 68 |
| C1 3% errors | `splice:hq -uf` | 0.9988 | 0.999 / 0.995 | 0.935 | 9,174 (95.1%) | 516 |
| C2 8% errors | `splice:hq -uf` | 0.9965 | 0.997 / 0.991 | 0.769 | 8,181 (84.8%) | 1,373 |
| C3 8% errors | `splice -uf -k14` | 0.9991 | 1.000 / 0.995 | 0.834 | 8,506 (88.2%) | 1,536 |

With `RUSTLE_READ_JUNCTION_SNAP=10` (read junctions snapped to better-supported ones within 10 bp, off by default):
| arm | A's chains kept | chains added |
|---|---|---|
| A FLNC | 8,920 (92.5%) | 395 |
| C1 3% errors | 8,700 (90.2%) | 728 |
| C2 8% errors | 8,230 (85.4%) | 1,339 |
| C3 8% errors, `-k14` | 8,243 (85.5%) | 1,711 |

## Reading
- **Orientation is the large failure and one mapping flag removes most of it.** Unoriented reads mapped as oriented put
  half of the reads on the wrong strand and lose 30% of the chains. Mapped without `-uf`, minimap2 sets `ts` from the
  splice sites and the assembler already honours it: 99.1% of the chains are kept.
- **What stays wrong: unspliced unoriented reads.** They have no splice site, so half of them (about 3% of all reads)
  keep the wrong strand. They need orienting before mapping (tail or primer).
- **Errors do not move reads; they damage junctions.** Over 99.6% of the reads stay at the same place in every error arm
  and MAPQ 0 does not grow. At 8% errors 23% of the spliced reads show another intron chain; the assembly keeps 85% of
  the chains and adds about 1,400 that the FLNC assembly lacks.
- **The existing read-junction snap is not the repair.** At 10 bp it gains 49 chains at 8% errors, loses chains at 3% and
  with `-k14`, and costs 7.5% of the chains on FLNC reads. Do not offer it as the nanopore setting.
- minimap2's noisy-read seed (`-k14`) keeps 325 more chains than `splice:hq` at 8% errors and adds 163 more.

## Changed in this row
`tools/check_reads.py` (the warnings at the start of `assemble`; warnings only):
- a polyA tail behind a primer was not seen (the check read the last 20 bases, which are primer): it now also looks for
  the tail inside the soft-clipped ends. Arms B1 and B2: 97.8% of the reads flagged (0 before); FLNC arm 0.04%, no warning.
- on unoriented reads mapped without `-uf` it warned "aligned as oriented, on the wrong strand", which is false there:
  the antisense count now takes `ts` into account. Arm B2: 8 reads (47,210 before); arm B1 unchanged at 47.5%.

## Limits
- The errors are uniform. Real nanopore errors cluster in homopolymers and the reads are cut short at the 5' end: the
  error arms show the kind of damage, not its size. No threshold may be set on them.
- Ends were not scored, so the effect of untrimmed tails and primers on transcript ends is unknown.
- One sample, three chromosomes, assembly only (no family, `o2` or assignment stage; the near-tie bands were not tested).

## Next
1. Real reads of two platforms from one RNA sample (PacBio and nanopore cDNA / direct RNA), to size the junction damage.
2. A way into the pipeline for reads that are not FLNC: the mapping flags per read type, and orienting / trimming
   before mapping. A new stage or option is the user's call.
3. A junction repair for noisy reads, designed on the real reads of item 1.

## Stage `map` (built 2026-11-26 at the user's request; items 1 and 2 of Next)
`rustle_pipeline.sh map --reads READS.fastq[.gz]|UNALIGNED.bam --reads-type flnc|ccs|ont-cdna|ont-drna --fasta G --out PREFIX`
writes `PREFIX.bam`. Types `ccs` and `ont-cdna` are mapped without `-uf` after `tools/orient_reads.py` (orient by the
polyA tail, cut the tail); `ont-drna` is mapped as oriented with `-k14`, U turned to T; `flnc` is the standard mapping.

Test on the molecules of this row (job 4510321):
| route | unspliced reads on the right strand | 3' end within 5 bp of FLNC | A's chains kept | chains added |
|---|---|---|---|---|
| B2 raw-CCS-like, no `-uf` only | 0.501 | 0.831 | 9,560 | 68 |
| B3 raw-CCS-like, `map --reads-type ccs` | 0.996 | 0.998 | 9,573 | 52 |

`--reads-type flnc` reproduces arm A exactly. Whole `cargo test` passes with the stage in the driver.

## Real reads (row 1976, workspace `r1976_read_types_real`)
ENCODE LRGASP WTC11, replicate 1 of each: PacBio ENCFF563QZR (2.6 M reads, type `ccs`), nanopore PCR-cDNA ENCFF263YFG
(10.9 M, `ont-cdna`), nanopore direct RNA ENCFF155CFF (`ont-drna`). `map`, then `assemble --seed-pool good`, on CHM13.
Different molecules and depths, so RefSeq is the yardstick (`bench/readtypes/junction_exact.py`).

| | PacBio | nanopore cDNA | direct RNA |
|---|---|---|---|
| reads aligned | 2,563,421 | 9,023,944 | 745,729 |
| reads oriented by their tail | 99.9% | 37.4% | not needed |
| read introns exact / near / far | 98.2 / 0.7 / 1.2% | 95.1 / 2.1 / 2.8% | 96.3 / 2.1 / 1.6% |
| spliced reads with every intron annotated | 86.7% | 81.3% | 83.4% |
| assembled spliced chains | 45,244 | 56,083 | 19,372 |
| ... a whole annotated chain | 55.9% | 25.0% | 44.8% |
| ... part of an annotated chain (cut short) | 9.7% | 24.7% | 34.0% |
| ... annotated introns, new combination | 7.3% | 2.0% | 1.0% |
| ... an intron near an annotated one | 8.3% | 8.3% | 9.3% |
| ... an intron far from any annotated site | 18.8% | 40.0% | 10.9% |

near = both ends within 10 bp of an annotated splice site; far = not.

- **Moved junctions are not the nanopore problem at the assembly level.** Three times more read introns are moved
  than on PacBio, yet the share of assembled chains with a moved junction is the same (8 to 9%): the assembler's
  support rules already absorb them. Item 3 as planned (a junction repair) would aim at the wrong thing.
- **Transcripts cut short are.** A quarter to a third of the nanopore chains are a contiguous part of an annotated
  chain, against a tenth on PacBio.
- **The cDNA set also carries 22,441 chains with an unannotated intron (40%).** Cause not examined (depth four times
  PacBio's, PCR artefacts, or the 63% of reads that could not be oriented).
- The tail orienter is enough for CCS reads and not for nanopore cDNA (no tail found in 63% of the reads).
- Found on the real reads and repaired: tails longer than 200 bases, or with two other bases inside, were cut only in
  part (7% of the PacBio reads kept tail bases, 0.3% after the repair; 20,000 reads; the arms were not rerun).

Limits: one cell line, one replicate; the annotation is not the truth (an unannotated chain may be real); the direct
RNA experiment's RNA preparation was not checked against the other two.

Next: (a) what the far-intron chains of the cDNA set are (splice-site motif, strand, support); (b) the cut-short
chains: which rule lets a 5'-truncated read set through; (c) primer-aware orienting (pychopper) for nanopore cDNA.

# PREREG rows 2284, 2285: what the family layers find when every gene is expressed (2026-12-10)

## Current state
Registered before any run of either level. Only a plumbing run on chr22 was made before (exit codes and file sizes
read, no score). No outcome yet.

## Why
User goal 2026-12-10: a ceiling that separates "not expressed" from "not findable". A real sample misses a known
pair either because a gene has no transcript or because the layers cannot join the two genes. With every gene
expressed, only the second reason is left. A failed bar is reported as failed; no rule is changed after looking.

## Two levels (fixed)
Curated transcripts = every `BestRefSeq` NM_ / NR_ transcript on CHM13 (`apetools/HG002_kinnex.t2t/refseq.gtf`,
69,666 + 23,693). Code: `bench/denovo_eval/ceiling.py` (self-test), nothing else is new.
- **Level A, perfect assembly.** Those transcripts are the assembly, no reads (`ceiling.py assembly`). A locus = the
  same-strand transcripts joined through overlapping exons; no gene id or name of the annotation is written. Every
  transcript carries reads = 10.
- **Level B, perfect expression, real assembler.** 10 reads from every one of those transcripts (`ceiling.py reads`,
  seed 2284; the read model of `plant.py`: substitutions 0.001, insertions 0.002, deletions 0.002 per base, 0.7 of the
  reads full length and the others cut at the 5' end, 0-20 bases off each end). Driver `map --reads-type flnc`, then
  `all --no-flag` at today's defaults.
- The driver asks every stage for `--bam` by name: level A is given a BAM with the genome's header and no record.
- On both: driver stages `families` and `proteins` at their defaults, without `--gff`. The layers read the GTF and
  the genome, never the annotation.
- Beside both: testis A119b, the tables of row 2240 (`r2240_score_floor/a1.sim80.union.copies.tsv` on the assembly of
  `r2104_family_transfer/a1`; that assembly is of 2026-12-04, before the seeding defaults of 12-07 / 12-09).

## Truth and score
`pairscore.py --level eutheria` as in row 2240, on the gene-family table (`PREFIX.proteins.pf.union.copies.tsv`);
the multi-copy stage table alone is stated beside it. Pairs duplicated within primates = Ensembl's last common
ancestor from Homo sapiens to Primates; before = Euarchontoglires, Boreoeutheria, Eutheria.

## Bars
- E1: pair recall at level A >= 0.90 (truth pairs among genes that carry a level A transcript).
- E2: the same for pairs duplicated within primates >= 0.95.
- E3: truth pairs among ALL protein-coding genes in which a gene has no A119b transcript (the pairs A119b misses
  because a gene is not expressed): >= 0.90 of them are found at level A.
- E4: recall of level B on level A's truth pairs is at most 0.05 under level A's.
- E5: unrelated false pairs / predicted pairs (pairscore: false - related, over pred_pairs) at level A and at level B
  is not above A119b's. Stated per level; E5 holds when both hold.

## Description (no bar)
- Every truth pair missed at level A by cause, first that applies (`ceiling.py causes`): no open frame of 100 amino
  acids; other: open frame inside repeats; other: the locus's protein is a neighbour's; under the score floor;
  similar positions under 50 %; single exon; other: cover under 35 %; other: linked by the rule and apart after
  clustering. Count of pairs with a single-exon gene in every class. This list is the method's limit.
- Largest family at both levels.
- Level B (`ceiling.py copies`): copies of level A's multi-copy families (stage families of two or more loci) with a
  level B locus on them (half of the copy's exon bases), with a locus of their own, with an exact curated intron chain
  assembled; split by the share of the copy's reads whose best score is also reached off the copy (none, under half,
  half or more). The origin of every read is its name.
- How much of A119b's gap is expression: of the truth pairs it does not find, the share with an unexpressed gene.

## Row 2285: graphs (stated, no bar)
60 families from level A's gene-family table, chosen as in row 2275 (`sample_graphs.py panel`, the copy of row 2280;
no list of seen genes: nothing is tested), selective links (`unaligned`). Stated: the share of family loci that share
a junction with a relative, and row 2280's table (`tiers`, cut 0.928 taken on A119b) for level A.

## Predictions (mine)
- E1 FAILS: 0.84-0.88 (A119b reaches 0.855 among its expressed genes, and the unexpressed genes are not easier).
- E2 FAILS narrowly: 0.90-0.95. E3 FAILS: 0.82-0.88.
- E4 HOLDS: level B loses 0.01-0.04 (single-exon genes under the read floor, long transcripts with cut reads).
- E5 HOLDS narrowly, low confidence: the curated set has no repeat-rich unannotated loci; share 0.10-0.14 against 0.131.
- Causes: similar positions under 50 % and under the score floor together over half of the missed pairs; apart after
  clustering next. Largest family: zinc fingers, 700-1,000 loci.
- Level B: a locus on over 0.9 of the copies; copies with half or more tied reads keep a locus but lose the exact chain
  more often than the others.
- Graphs: 0.40-0.50 of older relatives share a junction with a relative (samples: 0.43-0.44).

## Limits, stated now
- Sample = reference at level B: no private variants, no missing copies; reference-identical copies give identical reads.
- Equal depth is not a real library: rules set relative to the sample (the single-exon floor is a quantile of the
  multi-exon read counts) meet a flat distribution.
- The curated models are a Liftoff placement on CHM13; some carry non-canonical introns no assembler reproduces.
- Level A's loci are mine (exon overlap); a read-through curated transcript joins two genes into one locus.
- A119b's tables are from the assembly of 2026-12-04. One read depth, one seed.

## Cost
One node, under 2 node-hours in all; the read simulation, mapping and level B assembly under 1 node-hour of it.
No default, driver switch or stage is added.

# PREREG rows 2284, 2285: what the family layers find when every gene is expressed (2026-12-10)

## Current state
RUN 2026-12-10 (job 4592844, 41 min on one node). E1, E2, E3, E5 FAIL, E4 HOLDS. Not everything is findable when
everything is expressed: 0.848 of the known pairs, 0.922 of the recent ones, 0.621 of the older ones. Most of a real
sample's gap is expression. Outcome and recommendation at the end. Registered before any run of either level; only a
plumbing run on chr22 was made before (exit codes and file sizes read, no score).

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

## Outcome (2026-12-10)
Job 4592844, 2,448 s on one node (0.68 node-hours; with the two plumbing runs 0.85). Workspace
`r2284_ceiling_expression`: `bars.txt`, `bars.stage_only.txt`, `causes.txt`, `A/x.proteins.pf.missed_pairs.tsv`,
`largest.txt`, `copies.txt`, `posthoc.py`, `top.py`; graphs in `r2285_ceiling_graphs` (`use.A.txt`, `tiers.txt`).
Level A: 93,359 transcripts, 28,960 loci. Level B: 933,590 reads.

### Bars (gene-family table; truth 7,147 pairs among all protein-coding genes, 5,744 within primates, 1,403 before)
| | level A | level B | A119b |
|---|---|---|---|
| truth pairs among genes with a transcript | 5,412 | 6,397 | 2,547 |
| recall among them | 0.848 | 0.866 | 0.855 |
| ... duplicated within primates | 0.922 (3,754 of 4,070) | 0.936 | 0.917 |
| ... duplicated before primates | 0.621 (833 of 1,342) | 0.589 | 0.645 |
| pairs found, of all 7,147 | 4,587 (0.642) | 5,540 (0.775) | 2,177 (0.305) |
| predicted pairs / unrelated false / share | 228,700 / 75,657 / 0.331 | 195,674 / 50,918 / 0.260 | 127,867 / 16,784 / 0.131 |
| multi-copy stage table alone: recall / share unrelated | 0.522 / 0.024 | 0.622 / 0.011 | 0.547 / 0.068 |

- **E1 FAILS:** 0.848 (bar 0.90). **E2 FAILS:** 0.922 (bar 0.95).
- **E3 FAILS:** A119b does not find 4,970 pairs; 4,600 of them (0.926) have a gene without a transcript, and level A
  finds 2,704 of those (0.588; bar 0.90).
- **E4 HOLDS:** level B finds 0.804 of level A's truth pairs against 0.848 (loses 0.044; bar 0.05).
- **E5 FAILS** at both levels: 0.331 and 0.260 against 0.131.

Found afterwards, not a change of any bar:
- E3: 1,368 of the 4,600 pairs have a gene with no curated transcript at all (107 truth genes, mostly members of recent
  arrays: FAM90A, GAGE, CT47A, KRTAP, GOLGA6L; 1,319 of those pairs are within primates), so level A cannot test them.
  Among the 3,232 pairs with both genes at level A, 2,704 are found (0.837): still under the bar.
- E5: at level A the second largest family is 385 olfactory receptor genes (73,920 pairs), which testis does not
  express; Ensembl's pairs up to Eutheria and the HGNC groups (one per receptor family) do not cover pairs across
  receptor families, so the scorer counts them as unrelated. That is about the size of the excess (58,873). Not counted
  pair by pair. The measure is not comparable between a tissue and the whole gene set until this is handled.
- Level B has MORE truth pairs than level A (6,397 against 5,412): reads of a curated transcript that tie with a copy
  lacking a curated model are seeded there too, the copy gets a transcript, and 1,191 of those 1,220 extra pairs are
  found. The family is right; the "expression" of that copy is the tie, not a fact (sample = reference).
- Level B loses 2,578 genes of level A: 2,375 have only single-exon models, 2,305 only NR_ models, 282 are
  protein-coding, 59 are in a truth pair.

### The method's limit: the 825 truth pairs missed at level A, by cause
| cause | pairs | share | with a single-exon gene | within primates |
|---|---|---|---|---|
| no open frame of 100 amino acids | 377 | 0.457 | 61 | 113 |
| other: the locus's protein is a neighbour's | 128 | 0.155 | 15 | 83 |
| under the score floor | 119 | 0.144 | 57 | 75 |
| other: open frame inside repeats | 72 | 0.087 | 35 | 0 |
| similar positions under 50 % | 53 | 0.064 | 21 | 6 |
| other: cover under 35 % | 36 | 0.044 | 0 | 17 |
| other: linked by the rule, apart after clustering | 36 | 0.044 | 0 | 21 |
| single exon | 4 | 0.005 | 4 | 1 |

"No open frame of 100 amino acids" is short proteins, not missing frames: UQCRH, HMGN2 / HMGN4, LCE3, SPRR1, the
metallothioneins. Examples read by name only; the class was not checked gene by gene.

### Largest family
Level A: 506 loci (455 protein-coding genes, zinc fingers), then 475 (olfactory receptors), 125 (RAB / RAS), 111
(kinases). Level B: 518, 362, 119, 111 (USP17L). A119b: 557, 525 and 266 (no protein-coding gene), 367 (ANKRD / POTE).

### Level B: copies of level A's multi-copy families (523 families, 1,806 copies)
| copies by share of their reads that tie | copies | a level B locus on it | a locus of its own | exact curated intron chain assembled / copies with a spliced model | primary on its own copy |
|---|---|---|---|---|---|
| no tied read | 1,311 | 1,240 | 1,238 | 1,019 / 1,072 (0.951) | 1.000 |
| under half tied | 149 | 146 | 145 | 118 / 131 (0.901) | 0.943 |
| half or more tied | 346 | 334 | 331 | 250 / 266 (0.940) | 0.417 |
| all | 1,806 | 1,720 (0.952) | 1,714 | 1,387 / 1,469 (0.944) | 0.911 |

Near-identical copies whose reads tie keep their locus (0.965) and their exact intron chain (0.940) although fewer
than half of their reads have the primary on the right copy: seeding every tied place recovers them.

### Row 2285: graphs of 60 level A families (723 eligible; 543 loci: 22 multi-copy, 251 older relatives, 270 control)
- Family loci that share a junction with a relative: 153 of 273 (0.560); multi-copy 22 of 22, older relatives 131 of
  251 (0.522; samples 0.43-0.44); control 0 of 270. Every locus with a carried junction has a relative as nearest (153 of 153).
- Older relatives: 542 of 2,367 junctions carried to the nearest locus, 516 used by it (0.952).
- Row 2280's table: AUC by junction share 0.971 (shared graph bases 0.999, DNA alignment 1.000); with A119b's cut
  0.928, multi-copy loci at or above it 14 of 22 (0.636), older relatives below it 206 of 210 (0.981).

### Predictions
E1 fails at 0.84-0.88 (right, 0.848). E2 fails at 0.90-0.95 (right, 0.922). E3 fails (right) at 0.82-0.88 (WRONG, 0.588;
0.837 where both genes have a curated transcript). E4 holds (right) with a loss of 0.01-0.04 (0.044, just outside).
E5 holds (WRONG). Causes "similar positions under 50 % and score floor over half" (WRONG: 0.21; short proteins lead).
Largest family 700-1,000 loci (WRONG, 506). Tied copies lose the exact chain more often (WRONG in size: 0.940 against
0.951). Older relatives sharing a junction 0.40-0.50 (0.522, just above).

### In plain words
- Is everything findable when everything is expressed? No. With every curated gene expressed the layers join 0.848 of
  the known pairs: 0.922 of those duplicated within primates and 0.621 of the older ones. A real sample reaches the
  same share of the pairs it expresses (A119b 0.855), so 0.85 is the method's level, not a sample's.
- What stays unfindable, and why: proteins shorter than 100 amino acids (46 % of the missed pairs), loci whose protein
  comes from an overlapping neighbour (16 %), alignments under the score floor (14 %), open frames inside repeats
  (9 %), similar positions under 50 % (6 %), cover and clustering (4 % each). Single-exon genes are not a cause at
  level A; at level B they are the genes the assembler loses (2,375 of 2,578).
- How much of a real sample's gap is expression: A119b finds 2,177 of 7,147 known pairs. Of the 4,970 it does not
  find, 0.93 have a gene without a transcript; where both genes have a curated transcript, 0.84 of those pairs are
  found once they are expressed. With everything expressed the count is 4,587 (level A) or 5,540 (level B).

### Three sentences for the advisor page (not put there)
1. When every curated gene is given as a transcript, the family layers join 85 % of the known paralog pairs (92 % of
   those duplicated within primates, 62 % of the older ones), the same share a real testis sample reaches among the
   genes it expresses.
2. Of the pairs the testis sample does not find, 93 % have a gene with no transcript in the sample, so its gap is
   expression, not the method.
3. What the method itself cannot find is mostly proteins shorter than 100 amino acids and genes whose reading frame
   belongs to an overlapping neighbour.

### Recommendation (for the user to decide)
- No default, switch or stage changes. Quote a sample's recall among its expressed genes beside this ceiling (0.85).
- The 100 amino acid minimum is the largest single limit (377 pairs). A lower minimum is a candidate for a row of its
  own, to be judged on real samples by unrelated false pairs; not tested here.
- "The locus's protein is a neighbour's" (128 pairs) partly comes from level A's own loci (a read-through curated
  transcript joins two genes); check it on a real assembly before reading it as a limit of row 2237's rule.
- Before the share of unrelated false pairs is compared across gene sets again, olfactory receptors need a group.
- Level B shows the cost named in the tie discussion: tied seeding gives transcripts to copies with no model of their
  own. Family membership gains from it; a statement of per-copy expression does not.

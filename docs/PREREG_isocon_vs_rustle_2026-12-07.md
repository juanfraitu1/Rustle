# PREREG: IsoCon's transcripts against Rustle's, read for reference bias (2026-12-07, row 2208)

User goal: compare the transcripts IsoCon produces with Rustle's, and say whether any other IsoCon function is worth porting
if reference bias is one of our shortcomings. Written before any number of this comparison was seen (row 2197 gave only the
chain counts against RefSeq: IsoCon 32,221 chains / 12,550 correct, Rustle 46,976 / 20,317).

**Data (cached, no new IsoCon run).** Chimpanzee testis `PTR_mm`: IsoCon's 215,833 sequences of row 2197
(`isocon_multicopy/PTR_mm/all/isocon/ALL/final_candidates.fa`; reads pooled per RefSeq gene span, so IsoCon saw only reads
the reference placed), Rustle `artifact_refresh_2026-12-01/runs/PTR_mm/pri/x.final.gtf`, RefSeq of the sample table.
Sequences are aligned once to the chimpanzee reference (`minimap2 -ax splice:hq -uf --eqx`, primary record only).
Script `bench/o2_families/isocon_vs_rustle.py`, workspace `r2208_isocon_vs_rustle`. Cost: under 0.3 node-hours.

**Measured.** Multi-exon intron chains (chromosome + introns): shared, IsoCon only, Rustle only, each with its RefSeq-exact
count. Per IsoCon sequence: edits per kb against the reference (substitutions + insertion events + deletion events),
longest insertion, longest clipped end, support (reads, from the header). Sequences per chain. Unmapped reads of the BAM.

**Predictions (descriptive, one sample; none is a bar for a default).**
- P1: under 0.15 of IsoCon-only chains are RefSeq-exact (IsoCon's extra chains are mostly not annotated transcripts).
- P2: IsoCon-only sequences are not further from the reference than shared ones: median edits per kb within 1.5 x. If
  they are much further, divergence from the reference is a candidate reason why Rustle lacks them.
- P3: under 0.05 of IsoCon sequences with >= 5 reads carry an insertion >= 20 bp or a clipped end >= 50 bp (sequence the
  reference does not have at that place).
- P4: under 0.02 of the BAM's reads are unmapped (reads no reference-based step can use).

**What would change the answer on porting.** P2 or P3 failing clearly = the sample's own sequence per transcript (IsoCon's
consensus step, not ported) holds information Rustle's coordinates drop, worth a pre-registered test. All holding = no port.
Limits: one sample of the reference species (little divergence expected); IsoCon was given gene spans from the annotation.

## Result (2026-12-07, job 4563833, 184 s): all four predictions hold, nothing to port

| | chains | RefSeq-exact | share |
|---|---|---|---|
| shared | 20,412 | 12,125 | 0.594 |
| IsoCon only | 11,801 | 424 | 0.036 |
| Rustle only | 26,564 | 8,192 | 0.308 |

| IsoCon sequences | n | edits per kb, median (p90) | identical to reference | insertion >= 20 bp or clip >= 50 bp |
|---|---|---|---|---|
| shared chain, all | 148,124 | 0.38 (1.64) | 0.405 | 0.0083 |
| IsoCon-only chain, all | 42,697 | 0.41 (1.97) | 0.400 | 0.0144 |
| shared chain, >= 5 reads | 57,976 | 0.35 (1.49) | 0.419 | 0.0096 |
| IsoCon-only chain, >= 5 reads | 7,644 | 0.35 (1.55) | 0.450 | 0.0052 |

- P1 holds (0.036). P2 holds (0.41 against 0.38). P3 holds (0.0096 / 0.0052). P4 holds (449 unmapped of 1,509,097 primary records).
- Of 215,833 sequences 81 were not placed and 24,931 are single-exon. 0.73 of shared chains have two or more IsoCon
  sequences (median 3, largest 1,347).
- Reading: the chains only IsoCon has are not annotated transcripts and are not further from the reference than the shared
  ones, so divergence from the reference is not why Rustle lacks them. What IsoCon adds is the sample's own bases per
  transcript (0.60 of sequences differ from the reference by at least one base); Rustle's use of those bases is the ported
  test on tied groups (rows 1926-1931).
- IsoCon's parts against Rustle: nearest-neighbour graph + partition (rows 1932, 2102 closed), statistical test (ported,
  `recurrence_test.py`), base-quality model (row 1933 closed), end-invariant collapsing (sub-chain and end rules), read
  correction to a consensus (NOT ported; the only part without a counterpart, and this run gives no reason to port it).
- Limits: IsoCon saw only reads the reference placed; sample of the reference species; whether the BAM kept unmapped
  reads was not checked.

## Amendment 1 (2026-12-07, before any number): the same sample on a distant reference

User: "could we make a quick test?" of the one case left open (a sample mapped to a distant reference).
- The same chimpanzee testis reads (primary records of `PTR_mm.bam`) are mapped to human CHM13 with the base command
  (`minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes`), Rustle is run on that BAM as in the base run
  (driver snapshot of 2026-12-01, `assemble --seed-pool primary`, no guide), and IsoCon's cached sequences are aligned to CHM13.
- Truth = human RefSeq on CHM13, exact intron chain (only transcripts whose structure is conserved can match).
- Statistic: of the RefSeq-exact chains IsoCon's sequences give, the share Rustle lacks. On the own reference it is
  424 of 12,550 = 0.034.
- **D1 (prediction): on CHM13 the share stays under 0.07** (under twice the own-reference value). Clearly above = the
  consensus sequence places transcripts that single reads lose on a distant reference: a reason to test a port.
- Reported beside it: all chain counts, edits per kb (now the species divergence), unmapped reads.
- Limits: today's binary against the 2026-12-01 run on the own reference (not rerun); IsoCon's pools were made on the
  chimpanzee reference; one sample. Cost: under 1.5 node-hours.

### Result of amendment 1 (2026-12-08, job 4563906, 1,211 s): D1 HOLDS, still nothing to port

| chimpanzee reads on | IsoCon RefSeq-exact chains | of them Rustle lacks | share |
|---|---|---|---|
| chimpanzee reference (chimpanzee RefSeq) | 12,550 | 424 | 0.034 |
| human CHM13 (human RefSeq) | 11,082 | 441 | 0.040 |

- On CHM13: chains shared 19,590 (10,641 exact), IsoCon only 12,754 (441 exact = 0.035), Rustle only 25,267 (6,253 exact).
  Rustle 53,917 transcripts. Unmapped 1,032 of 1,509,097 reads; 138 IsoCon sequences unplaced.
- Edits per kb (median) rise to 6.5 (shared) and 7.2 (IsoCon only), the species divergence. IsoCon-only sequences carry an
  insertion >= 20 bp or a clip >= 50 bp in 0.12 (0.15 at >= 5 reads) against 0.03 for shared ones: on a distant reference
  IsoCon's extra chains are often sequences the reference lacks at that place, but they are not annotated transcripts
  (0.035 exact, as on the own reference). Not judged further.
- Reading: a consensus sequence does not place conserved transcripts that Rustle's single reads lose at about 0.7 %
  divergence. Limits as registered (today's binary; pools made on the chimpanzee reference; one sample; the two rows use
  different truths, so only the share is compared).

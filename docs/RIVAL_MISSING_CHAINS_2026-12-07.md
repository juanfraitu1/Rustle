# Why a StringTie or FLAIR chain is not in Rustle (row 2202, 2026-12-07)

## Current state
Every multi-exon intron chain that StringTie 3.0.1 `-L` or FLAIR collapse reports and Rustle's `final.gtf` lacks was given
the first cause that applies, on gorilla testis OR6737 and human testis A119b
(`docs/PREREG_rival_missing_chains_2026-12-07.md`, `bench/rival_missing/why_missing.py`, workspace
`r2202_rival_missing_chains`). Nothing was reassembled. This says why Rustle lacks a chain, not which tool is right.

| cause | StringTie, gorilla | StringTie, human | FLAIR, gorilla | FLAIR, human |
|---|---|---|---|---|
| chains of the tool / also in Rustle / missing | 67,491 / 40,793 / 26,698 | 211,865 / 80,283 / 131,582 | 138,125 / 41,115 / 97,010 | 626,983 / 94,604 / 532,379 |
| one read has the chain (read floor of two; Rustle lists it in the one-read tier or removes it at one read by a rule) | 15,502 (58.1%) | 55,863 (42.5%) | 44,015 (45.4%) | 255,891 (48.1%) |
| two or more reads, removed by a named rule (isoform fraction, retained intron, sub-chain collapse, spliced share) | 4,714 (17.7%) | 15,152 (11.5%) | 21,084 (21.7%) | 75,229 (14.1%) |
| in the main assembly, removed by a layer of `final.gtf` (chain score, 5' truncation, sub-chain layer) | 366 (1.4%) | 5,465 (4.2%) | 642 (0.7%) | 4,751 (0.9%) |
| junction gate: an intron that is not GT-AG / GC-AG / AT-AC | 2,348 (8.8%) | 33,014 (25.1%) | 24,547 (25.3%) | 186,107 (35.0%) |
| junction snap: Rustle holds the same chain with every junction within 10 bp | 303 (1.1%) | 787 (0.6%) | 6,582 (6.8%) | 10,020 (1.9%) |
| only the floor-1 run has it (its reads there are near-tie secondary alignments) | 291 (1.1%) | 377 (0.3%) | 140 (0.1%) | 381 (0.1%) |
| no read carries the chain (the tool built it) | 3,157 (11.8%) | 20,700 (15.7%) | 0 | 0 |
| the chain is only on secondary alignments | 17 (0.1%) | 224 (0.2%) | 0 | 0 |

Rule split of the second line (default run): isoform fraction 3,141 / 6,893 / 18,241 / 62,056; retained intron 826 / 3,771 /
1,197 / 5,394; sub-chain collapse 744 / 4,467 / 180 / 1,919; spliced share 3 / 21 / 775 / 4,680; collapsed or other 0 / 0 /
691 / 1,180.

## Claims
- C1 (unexplained <= 1%): HOLDS. No chain with an exact primary read and canonical introns is without a Rustle record.
  What stays open is inside "no read carries the chain": 17 gorilla and 10 human StringTie chains hold an intron that no
  alignment record shows (below).
- C2 (my prediction: > 50% of StringTie's missing chains have no exact read): WRONG, 11.8% and 15.7%. Most missing
  StringTie chains are one-read chains.
- C3 (my prediction for FLAIR): the share in Rustle's tables or one-read tier holds (67.8% and 63.1%), but the two
  largest causes are one read and the isoform fraction, not sub-chain collapse (0.4% and 0.8%, both runs). The junction gate, which I
  had not listed, is a quarter to a third.

## The instrumented StringTie (`~/ws/r1636/src/stringtie`, `STRINGTIE_PARITY_LOG`; workspace `trace/`)
- NC_073228.2:11741638-11754222, STRG.3.8 (`w1`): six reads carry the chain; the trace gives `origin=long_trflong`,
  longcov 6. Its last "intron" is a 57 bp gap GT..GG inside a tandem duplication (a length allele). StringTie has no
  motif test; Rustle's junction gate refuses the gap, and Rustle holds the chain without it (3 reads, removed as a
  retained intron).
- NC_073224.2:240127391-240137945, STRG.2.3 (`w4`): no read has the chain. The trace shows a seed transfrag picked in the
  `open_ends` pass and extended node by node (`backfwd_extension`, 2-4 candidate nodes per step): the chain is a path of
  the splice graph. Rustle reports only chains a read carries (path builders: rows 2005 / 2006, closed).
- NC_073229.2:52974637-52990141, STRG.1.2 (`w2`): intron 52989222-52990141 is in no read. One read (62 mismatches) has a
  44 bp exon there; StringTie makes no graph node for that exon and the read's transfrag goes from the node before to
  the node after. Of the 17 gorilla chains with such an intron, 3 skip an exon under 50 bp of one read, 6 skip longer
  exons, 8 join a donor and an acceptor no read joins (`w3` is one): the StringTie step behind those 14 was not found.

## Limits
- Single-exon transcripts and transcript ends are not compared. Chains are compared without strand.
- "Junction snap" is inferred from the 10 bp neighbour: the snap runs before the tables are written, so a moved chain
  has no row of its own. `snapped_from` tags exist on about 2,000 transcripts only.
- The junction gate class holds chains whose refused intron may be a real non-canonical intron; in human 65% (StringTie) and 54% (FLAIR)
  of the class are chains with no accepted intron left (92% of them one-intron chains, 61-66% of those gaps over 1 kb).
- StringTie and FLAIR GTFs are the ones of the public comparison page (made at PSU); FLAIR aligns the reads itself.
- Rustle runs: `r2104_family_transfer/or`, `r2109_exon_share_threshold/t0.1/a1` (own-pool seeding, 2026-12-04).

## Seen on the way (not acted on)
In the gorilla run 22,263 chains of the floor-1 assembly are in neither `final.gtf` nor a tier of `x.ranked.gtf`
(6,990 with 2 reads there, 3,904 with 3, 10,983 with 4 or more, 386 with 1): tier 2 takes one-read chains only. That
run's list predates the table tier (2026-12-05); whether the table tier holds them was not checked.

## Reproduce
`sbatch -J or run.sbatch or GGO PREFIX BAM GENOME` in the workspace (2.5 min gorilla, 6.5 min human, one node);
per-chain tables `{or,a1}.{stringtie,flair}.tsv`, summaries `.txt`.

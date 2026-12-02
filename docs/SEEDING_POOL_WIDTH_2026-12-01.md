# Which secondary alignments should seed the assembly: ties, near ties, and the cutoff (2026-12-01, register row 2043)

Descriptive, not pre-registered. Asked by the user on 2026-12-01 in four steps: (1) are only exactly tied multimappers useful for new
loci, (2) is there a point where high-scoring secondaries become harmful, (3) why does the 0.98 pool lower precision, (4) are exact
ties the only undecidable reads. Outcome: the user set the assembly's seeding cutoff to 0.99 (was 0.98); the family stages keep 0.98.

Runs: workspace `artifact_refresh_2026-12-01/` (12 samples of the public comparison page, driver snapshot `driver.sh` of 2026-12-01,
`RUSTLE_PTC=0 RUSTLE_ONEREAD_TIER=0`, stage `assemble`, scored on `PREFIX.final.gtf`). Correct = a multi-exon intron chain that is
exactly a RefSeq chain; precision = correct / distinct chains. Public page: the assembler comparison artifact, tabs 3 to 5.

## Words

- Tie: a secondary alignment whose AS equals the read's best AS over the whole BAM (`--seed-pool good --seed-as-ratio 1.0`).
- Band: AS at least R x best. `good` was R = 0.98.
- No ties: 0.98 x best <= AS < best (a filtered BAM, `pools/pool_bam_noties.py`, then `--seed-pool all`).
- New locus: a locus of the run that the primary-only run lacks and no StringTie or FLAIR transcript overlaps (`bench/famcmp/seeded_loci.py`).

## 1. Ties are not the only useful secondaries (12 samples)

| | Ties only | 0.98 band without the ties |
|---|---|---|
| New loci per sample | 106 to 619 | 106 to 1,002 |
| Share of the new loci of the whole 0.98 pool | 23% to 63% | 55% to 89% |
| Correct chains gained over primary only | 4 to 82 | 20 to 162 |

The band without ties gives more new loci on 10 of 12 samples (two level) and more correct chains on all 12. The hypothesis "only
ties make new loci" does not hold. Ties are the more reliable addition per chain (next section).

## 2. No cliff, a knee near 0.99 (OR6737 sweep, `sweep/`)

Each row: what that step adds over the row above. Primary only: 57,859 chains, 24,311 correct (0.420).

| AS >= R x best | Chains added | Correct among them | Share | New loci added | With an exact RefSeq chain |
|---|---|---|---|---|---|
| 1.00 (ties) | 143 | 41 | 29% | 114 | 15 |
| 0.995 | 144 | 22 | 15% | 44 | 7 |
| 0.99 | 164 | 30 | 18% | 77 | 21 |
| 0.98 | 247 | 23 | 9% | 104 | 8 |
| 0.97 | 170 | 13 | 8% | 81 | 5 |
| 0.95 | 456 | 26 | 6% | 166 | 8 |
| 0.90 | 662 | 44 | 7% | 330 | 27 |
| 0.80 | 664 | 44 | 7% | 365 | 16 |
| every secondary | 2,713 | 129 | 5% | 4,297 | 95 |

Counts are net (chains of the wider run minus chains of the narrower one). Every step dilutes precision, ties included; below 0.99
the additions are 6-9% correct. One sample.

## 3. 0.99 against 0.98 on 12 samples

"Gain kept" = correct chains gained over primary only at 0.99 / at 0.98. "Extra kept" = the same for all chains.

| Sample | `good`: gain kept | `good`: extra kept | `good`: precision | own pool: gain kept | own pool: extra kept | own pool: precision |
|---|---|---|---|---|---|---|
| A119b | 142 / 187 | 63% | +0.0015 | 89 / 108 | 68% | +0.0011 |
| HG002 | 45 / 58 | 64% | +0.0009 | 33 / 35 | 70% | +0.0006 |
| OR6737 | 93 / 116 | 65% | +0.0014 | 50 / 58 | 68% | +0.0009 |
| KB3781 | 25 / 44 | 60% | +0.0008 | 15 / 25 | 68% | +0.0003 |
| PTR testis | 94 / 112 | 76% | +0.0005 | 67 / 79 | 79% | +0.0004 |
| PTR AG18354 | 34 / 45 | 57% | +0.0015 | 29 / 34 | 66% | +0.0007 |
| PPA testis | 153 / 180 | 78% | +0.0010 | 97 / 110 | 84% | +0.0004 |
| PPA PR00251 | 50 / 59 | 76% | +0.0007 | 38 / 44 | 78% | +0.0006 |
| PPY testis | 96 / 113 | 77% | +0.0008 | 79 / 95 | 78% | +0.0006 |
| PPY AG05252 | 34 / 33 | 77% | +0.0011 | 32 / 31 | 80% | +0.0009 |
| PAB testis | 126 / 145 | 72% | +0.0014 | 92 / 104 | 80% | +0.0007 |
| PAB AG06213 | 15 / 30 | 56% | +0.0021 | 13 / 22 | 62% | +0.0014 |

Precision rises on all 12 for both pools. The share of the gain kept exceeds the share of extra chains kept on 10 of 12 (`good`) and
10 of 12 (own pool); the exceptions both times are the fibroblasts KB3781 and PAB AG06213. The effect is small: about a thousandth
of precision for at most 45 correct chains per sample. Tables: `r99/ID.score.txt`, `own/ID.score.txt`.

## 4. Why the 0.98 pool lowers precision (11 samples; A119b did not finish)

Every chain a wider pool has and the next narrower one lacks (`why98/why98.py`, set difference, so not the net counts of section 2):

| Added by | Chains | Exact RefSeq | Carried only by secondary alignments | At a new locus |
|---|---|---|---|---|
| ties over primary | 2,656 | 13.9% | 19% | 36% |
| 0.99 over ties | 4,602 | 9.4% | 43% | 31% |
| 0.98 over 0.99 | 3,375 | 6.2% | 52% | 34% |

Of the 0.98-over-0.99 chains 79% hold an intron RefSeq lacks and 10% are a run of consecutive introns of a RefSeq chain. 0.98 also
loses 768 chains that 0.99 has (39 correct). All added introns are canonical, which the assembler enforces, so the motif says nothing.

The secondary-only chains are reads counted twice (`why98/twice.py`): for 97% (ties), 99% (0.99) and 97% (0.98) of them, most
supporting reads lie inside a transcript of the same assembly at the place of their primary alignment; the chain at the second
place matches RefSeq for 19%, 12% and 6%. Only 15-21% of these chains sit where no read has its primary at the first junction.
Caveat: nearly every expressed place has a transcript, so the 97-99% shows reuse, not falseness; RefSeq cannot tell an unannotated
expressed copy from a false one.

The other half of the additions is carried by primary reads at that place: chains under the reporting threshold that the extra
secondary support lifts over it (6.0% correct).

## 5. Exact ties are not the only undecidable reads (HG002, row 1829 layer 2)

30,000 HG002 reads within 10 on ms, judged against HG002's own haplotypes (`r1829_near_tie_census/layer2/truth`), cross-tabulated
here by the gap between the read's two best places (`as_tabs/sel.bam`). Undecidable = the read fits two or more of the individual's
own copies equally. Shares are of the judged reads; 68% of the 30,000 are a truth limit and not judged.

| Gap | Judged (ms gap) | Undecidable, ms gap | Judged (AS gap) | Undecidable, AS gap |
|---|---|---|---|---|
| 0 | 6,981 | 98.5% | 6,957 | 98.7% |
| 1-5 | 1,450 | 73.9% | 1,338 | 77.5% |
| 6-10 | 1,142 | 41.0% | 948 | 49.3% |
| > 10 | 3 | - | 333 | 14.1% |

Among decidable reads the higher-scoring reference place is right for 949 and wrong for 109; the primary is wrong for 21 of 283 and
121 of 875 (the two strata); 11 reads are placed by the individual's own variant and 17 by intron structure. So a gap of 1 to 10 is
neither a trustworthy lead nor, in most cases, something a correction can use. One individual; reads selected on ms.

## What changed in the code (user 2026-12-01)

`tools/rustle_pipeline.sh`: the own pool (main assembly of `all`, `RP_OWN_RATIO`) and `assemble` on its own with `good` seed at
0.99; the family stages and the assemblies they start keep 0.98 (register 1100); `--seed-as-ratio` / `RUSTLE_SEED_AS_RATIO` win;
the resume record of `all` carries the own-pool ratio. `all --seed-pool good` still uses one ratio (0.98) for assembly and families.
`tests/pipeline_seed_pool.rs` follows; whole `cargo test` clean.

## Not tested

- `RUSTLE_SEED_SPLICED=support` (a spliced chain seeds only when a primary alignment carries it) removes the secondary-only chains
  at any cutoff; not run on these samples.
- Whether the secondary-only chains that match RefSeq are truly expressed at the second place (needs HG002's haplotypes as in row 1829).
- New against lost chains per sample for the sweep; A119b in section 4.
- `pool_bam.py --rule own` runs out of memory on HG002 with two runs of 36 threads on one node (12 threads, one at a time, works).

# Partial transcripts: what other assemblers do, and what Rustle has (2026-11-29)

Question (user): what do other assemblers do with partial transcripts (a chain that is a contiguous piece of a longer
one), do we have that, do we need a new option? Code reading and register search only; no run, no register row.
Sources read: FLAIR 3.0.1 (`flair_transcriptome.py`, `filter_collapsed_isoforms.py`), IsoQuant 4.1.0 (`isoquant.py`,
`model_construction/intron_graph.py`), bambu's help page, StringTie 3.0.3 help. StringTie's internals and the tools not
installed here (TAMA, Iso-Seq collapse, SQANTI3 classes) are from memory, not re-read.

| tool | what it does with a contained chain | Rustle's counterpart | state |
|---|---|---|---|
| FLAIR `--filter default` | kept only with >= `-s` reads AND more than 1.2 x the reads of the containing isoform | sub-chain collapse, `RUSTLE_POLISH_ISM_RATIO` (kept at >= 0.3 x; 1.2 gives FLAIR's rule) | default |
| FLAIR `--filter nosubset` | every contained isoform removed | `RUSTLE_POLISH_SUBCHAIN=drop` | opt-in |
| FLAIR `--filter comprehensive` | all contained isoforms kept | `RUSTLE_POLISH_ISM_RATIO=0` | opt-in |
| FLAIR `--stringent` | a supporting read must cover 80% and reach both end exons | a read counts for a chain only with the whole chain | default, stricter |
| FLAIR `-p`, `--3prime_regions`; StringTie `--ptf` | a BED of promoters / end sites confirms an inner start or end | from the reads only: cap G starts, early polyA ends (`PREFIX.capstarts.gtf`, `PREFIX.earlyends.gtf`) | side files; no BED input |
| IsoQuant | an inner read end makes a start / end only when its peak passes a share of the dominant end and of the reads running through (0.05; 0.01-0.1 by strategy) | `RUSTLE_POLISH_ISM_END_PEAK` (row 1840), measured against run-through reads in row 1841 | tested, FAILED, opt-in |
| IsoQuant `fl_only` strategies | models only from reads with both ends confirmed | not present; FLNC input is already full length by construction | not needed for PacBio |
| bambu `remove.subsetTx`, `min.readFractionByEqClass` | read classes that are subsets of KNOWN transcripts removed; a subset needs a share of its supersets' reads | guided rule G1d on `final.gtf` (row 1934); the collapse ratio | default in guided mode |
| Iso-Seq collapse, TAMA `no_cap` (memory) | 5'-shorter chains merged into the longer, 3' differences kept | 5' truncation rule `RUSTLE_TRUNC5_RATIO` 3.22; 3'-only exemption `RUSTLE_POLISH_ISM_RATIO_3P` (row 1843, FAILED) | default; opt-in |
| SQANTI3 (memory) | labels the class (incomplete splice match, 5' / 3' / internal fragment), filtering left to the user | `RUSTLE_POLISH_SUBCHAIN=tag` (`subchain_of`) | opt-in |
| StringTie `-L` (memory) | no switch; contained reads feed the longer path, `-f` drops low-fraction isoforms | isoform fraction 0.02 | default |

## Reading
- Every mechanism has a counterpart or was tested and closed (rows 1810, 1815, 1837-1843). The sub-chain question is a
  recall / precision dial the user sets; no tool has a rule that separates real partial isoforms from truncated reads on
  the real libraries (row 1841: admitted chains 0.02-0.03 precise on apes).
- The one thing others have that Rustle lacks is an INPUT of outside end evidence (a BED of promoters, CAGE peaks or
  polyA sites). Row 1716 used CAGE once, as a scorer. Not proposed: few species have such a file.

## Partial reads and the abundance (measured 2026-11-29)
`bench/o2_truth/partial_reads.py`, workspace `partial_reads_2026-11-29`. Code: `TPM = reads / sum of reads x 1e6` and
`cov = reads per kb` (`annotate_tpm` in `src/copy_assign_bin.rs`), both from the `reads` attribute; the sub-chain collapse
DROPS a contained transcript, its reads are not moved to the longer one. WTC11 replicates 2 / 3, `PREFIX.gtf` (pool good):

| spliced primary reads | r2 | r3 |
|---|---|---|
| chain equals an emitted chain | 0.798 | 0.793 |
| contiguous piece of exactly one emitted chain | 0.046 | 0.039 |
| contiguous piece of several | 0.041 | 0.045 |
| piece of none | 0.115 | 0.123 |

- `reads` equals the count of exact-chain primaries on 94.7% / 93.7% of the spliced transcripts (above it on 5-6%: seeded
  secondaries). So a read covering only part of a chain is counted for NO transcript: 8-9% of the spliced primaries.
- Per transcript, partial reads against `reads`: median 0.11 / 0.12, 90th percentile 0.80 / 0.94; on 2,628 of 34,183 and
  4,385 of 47,299 transcripts they are at least as many as the counted reads.
- StringTie, IsoQuant, bambu and FLAIR quantify give such reads to the compatible transcripts (an EM or a share). Rustle
  does not: the one gap found. Not measured: whether an abundance with partial reads is closer to a truth (needs a
  simulated set with known counts), and the effect on the filters that compare `reads` (isoform fraction, collapse ratio).
- The planted set gave `reads` far above the exact primaries (49,283 against 5,909): not explained, left out.

## Why the partial share at genes is twice the spike-ins' (measured 2026-11-29)

Script `bench/o2_truth/partial_why.py`, workspace `partial_why_2026-11-29/`. Same mouse ES library and alignment for the
genes (`^chr`) and the spike-ins (`^SIRV`); classes as `tools/partial_counts.py`.

Predictions written before the gene scans were read:
1. Part of the gap is the definition: the 8-9% came from `partial_reads.py`, which has no rule on the read ends; under the 1997 rule the gene share is near 6%.
2. Re-weighting the genes to the spike-ins' transcript lengths removes less than half of what remains.
3. Recurrent partial chains (>= 5 reads, a shorter isoform and not a one-off truncation) hold a larger share of the partial reads at genes than at the spike-ins, and the share is lower against the annotation than against the assembly.

Outcome (job 4522052, `partial_why_2026-11-29/run.4522052.out`). Share = partial / (exact + partial).

| reads | reference | share | re-weighted to the spike-ins' lengths | to their intron counts |
|---|---|---|---|---|
| mouse ES spike-ins | true isoforms | 0.044 | | |
| mouse ES genes | annotation | 0.070 | 0.031 | 0.041 |
| mouse ES genes | assembly | 0.064 | 0.038 | 0.038 |
| WTC11 r2 genes | assembly | 0.081 | 0.054 | 0.059 |

- Transcript length is the reason. The share rises from 2-3% under 1 kb to 13-24% above 6 kb; no spike-in isoform is longer than 2.5 kb, while most gene reads sit on longer transcripts. At the lengths the spike-ins cover, mouse genes are not higher.
- 99% of the partial reads at genes lack introns at the 5' end only (spike-ins 76%): 5' truncated copies.
- Of the earlier 8.7% on WTC11, 1.6 points were reads whose ends leave the flanking exons (not partial under the 1997 rule); 7.1% remain.
- WTC11 stays 1-1.5 points above the mouse spike-ins after re-weighting; that compares two libraries and is not attributed.
- Predictions: 1 partly right (definition is 1.6 points; the rest is 7.1%, not 6%); 2 wrong (length removes the whole gap in mouse ES); 3 wrong (chains seen >= 5 times hold 71-76% of the partial reads at genes and 89% at the spike-ins; annotation or assembly as reference changes little). The recurrence figure depends on depth per transcript and was a weak test.
- Limits: the spike-in bins hold few isoforms (the 1.5-2 kb bin is at 9.9%), so the re-weighted figures carry a point or so of noise; lengths above 2.5 kb have no spike-in to compare against.

## Would a higher minimap2 intron limit (-G 400k) help? (measured 2026-11-29)

First count (`partial_why_2026-11-29/bigintron.py`, mouse ES, annotation): 1,641 of 374,547 partial reads (0.44%) stop at
an intron over 200 kb, 1,585 of them clipped by 30+ bases there; 4 of 5.0 million exact reads span such an intron.
Then both libraries were re-aligned with the same options plus `-G 400k` (`bench/o2_truth/intron_limit.py`, workspace
`intron_limit_2026-11-29/`, job 4522128). Predictions before reading it: a few thousand reads at most gain a long intron;
under 0.5% of the partial reads become exact; most gained introns are annotated, and a fifth or more of the distinct
ones are not (joins across neighbours).

Outcome (jobs 4522128 and the `ends` rerun; `intron_limit_2026-11-29/{wtc2,es}.txt`, `*.ends.txt`).

| | WTC11 r2 | mouse ES |
|---|---|---|
| primaries | 1,632,428 | 8,194,807 |
| reads gaining an intron over 200 kb | 2,041 | 11,581 |
| aligned bases gained per such read (median) | 391 | 22 |
| gained introns in the annotation: introns / reads / genes | 194 / 1,549 / 161 | 80 / 2,915 / 69 |
| gained introns not in the annotation: introns / reads | 612 / 702 | 3,928 / 10,460 |
| ... of those with two or more reads | 48 | 825 |
| ... inside one gene / joining two genes / an end outside genes (introns) | 174 / 208 / 230 | 173 / 1,381 / 2,374 |
| primaries moved to another place | 106 | 5,404 |
| partial reads (annotation as reference) | 104,854 -> 104,287 | 374,547 -> 372,922 |
| annotated introns over 200 kb / over 400 kb | 1,364 / 160 | 535 / 95 |

- Partial reads fall by 0.5% and 0.4%: the limit is not the reason for them.
- The gain is the long introns of 161 and 69 genes. The cost is long joins the annotation lacks: three quarters of the
  distinct gained introns in WTC11 and 98% in mouse ES, where they also carry 78% of the reads that gain one and add a
  median of 22 bases (a short piece placed 200-400 kb away).
- Only 3 of the unannotated joins in WTC11 link two genes recorded as related; mouse has no relations table here.
- Predictions: size right (thousands of reads, about 0.5% of the partial reads); the unannotated share was far above the
  "fifth or more" guessed.
- Not done: no assembly was run on the re-aligned reads, so the effect on transcripts and families is not measured.

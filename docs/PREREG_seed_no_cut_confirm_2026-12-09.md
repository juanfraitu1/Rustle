# Row 2243: seeding without the mapping-quality cut on unseen data; what still separates it from the earlier default (2026-12-09)

Goal (user, 2026-12-09). Follows row 2242 (`PREREG_false_copy_causes_2026-12-09.md`). No default changes.

## Part 1: confirmation (written before any run)

Arms, same driver and binary snapshot as rows 2204 / 2241 / 2242 (`r2204_ms_metric/snap`):
- S3: today's default, primaries with mapping quality >= 20 + alignments within 3 ms (`seedrule_bam.py --mapq 19 --gap 3`).
- S0: no quality cut, every primary + alignments within 3 ms (`--mapq -1 --gap 3`; in the driver `RUSTLE_SEED_MIN_MAPQ=0`).
- W: the default before (`pool_bam.py --rule ownties:ms:0.99:1:0`).

Data: fresh planted seeds 2243, 2244, 2245 (scenarios E and S; `plant.py`, mapped as in `run_tools.sh`), never looked at;
real samples HG002 (Kinnex) and WTC11 r2, not used in row 2242. Real score: exact intron chains of the final GTF against
RefSeq (`chainscore.py`).

Bars, S0 against S3:
- C1 copies found not lower (pooled and per set).
- C2 isoform recall higher on every planted set.
- C3 isoform precision higher on every planted set.
- C4 false copies not higher (pooled).
- C5 exact chains on each real sample >= 1.000 of S3's.
- C6 precision on each real sample not lower by more than 0.001.

Predictions: C1, C2, C3 hold (as on the six old sets: +1 to +2 copies, recall +0.01 to +0.06, precision +0.02 to +0.07);
C4 holds (equal within 2); C5 holds; C6 holds on WTC11 r2, least certain on HG002 (deepest sample, most low-quality
primaries).

## Parts 2 and 3: examination on the six old sets (no bars)

Transcripts only S0 has against W, and the false isoforms with an intron no model of the copy has, by chain, carrying
reads and true origin (`r2242_false_copies/trace.py`), and the filter that acts under W.

## Parts 2 and 3: result on the six old sets (`r2242_false_copies/gap.py`)

Part 2. Transcripts S0 has and W lacks: 217 (W has 55 S0 lacks). 117 elsewhere (places without a planted copy), 53 parts
of a model at a true copy, 42 parts of a model at a silent copy, 5 other. Carried by tied reads of a sister copy or of an
unplanted place in 207 of 217. Under W the same chain was built and dropped by the polish rule `ism` in 205 cases and by
`frac` in 9 (`x.polish_reasons.tsv`). `ism` keeps a contained chain only when its reads reach a share of the containing
chain's reads; W's near-tie band (secondaries 4+ ms behind) raised the containing chain's count, S0 does not have it.
Examples: TSPY LOFF_G1000007 `DN_chrY_8985400_5` (13 reads, 12 tied), TSPY LOFF_G1000015 `DN_chrY_9066595_5` (silent
copy), `DN_chrY_9005871_4` (elsewhere, 21 tied reads).

Part 3. False isoforms with an intron no model of the copy has, S3 (92) / S0 (101) / W (106):
- sister copy's splicing carried over by tied reads (an intron with one or both ends new): 56 / 56 / 57. Trade-off.
  E.g. GOLGA8 CHM13_G0018298 `DN_chr15_28345962_7` (20 reads of a copy > 20 bases away), NPIP CHM13_G0021187.
- junction shifted by <= 10 bases on the copy's OWN reads (alignment artefact): 23 / 32 / 28. E.g. GOLGA6L LOFF_G0000986
  `DN_chr15_82180587_11` (26 own primaries, quality >= 20), NPIP CHM13_G0021048. Correctable in principle; a junction
  snap exists in the assembler and is not examined here.
- shifted junction on a sister copy's reads: 9 / 8 / 16. Short intron (< 70 bases): 4 / 4 / 4. Other: 0 / 1 / 4.

## Amendment 1 (2026-12-09): one fix for part 2, written before any run on the fresh seeds or the two real samples

Fix: `echo_filter.py --fragments` after arm S0 (arm S0f). A transcript is dropped when its intron chain is a contiguous
part of a longer transcript's chain at the same place, no preferring primary (no second place within 3 ms) has exactly
its chain, and at least 2 preferring primaries have exactly the longer chain. Settings fixed: gap 3, min 2.
Development (old seeds 1951, 1952): E precision 0.750 -> 0.782 and 0.720 -> 0.764, one isoform lost per set; S: 3 and 0
transcripts dropped (at a silent or unplanted place the longer chain has no preferring read either; trade-off).
Bars: C1-C6 of part 1, S0f against S3. Predictions: all six hold; on S sets the gain over S0 is under 0.01; real
samples lose fewer than 20 chains to the filter.

## Outcome (2026-12-09)

Fresh planted seeds 2243-2245, six sets pooled (609 expressed copies):

| arm | copies found | false copies | isoform recall | isoform precision | joined | elsewhere |
|---|---|---|---|---|---|---|
| W (default before) | 590 | 95 | 0.820 | 0.675 | 18 | 184 |
| S3 (today's default) | 585 | 93 | 0.777 | 0.589 | 20 | 285 |
| S0 (no quality cut) | 590 | 93 | 0.820 | 0.639 | 20 | 285 |
| S0f (S0 + tied-fragment filter) | 590 | 93 | 0.817 | 0.661 | 20 | 285 |

Per set, S3 / S0 / S0f isoform precision: 0.697 / 0.752 / 0.784, 0.485 / 0.537 / 0.545, 0.664 / 0.715 / 0.755,
0.448 / 0.485 / 0.497, 0.662 / 0.736 / 0.767, 0.483 / 0.507 / 0.513; isoform recall 0.778 / 0.824 / 0.820,
0.782 / 0.823 / 0.823, 0.787 / 0.828 / 0.824, 0.714 / 0.762 / 0.762, 0.778 / 0.828 / 0.824, 0.813 / 0.837 / 0.829.
Copies found per set: S0 = S0f, +1 over S3 on five sets, equal on one.

Real samples, final GTF, exact chains (precision), W / S3 / S0 / S0f:
- HG002: 29,220 (0.3081) / 29,178 (0.3096) / 29,199 (0.3090) / 29,198 (0.3090)
- WTC11 r2: 20,064 (0.6388) / 20,049 (0.6399) / 20,062 (0.6393) / 20,060 (0.6393)

Bars, S0 against S3: C1 holds, C2 holds (every set), C3 holds (every set), C4 holds (93 = 93), C5 holds (1.0007, 1.0006),
C6 holds (-0.0006, -0.0006). All as predicted.
Bars, S0f against S3: C1-C6 all hold (chains 1.0007, 1.0005). The filter drops 68 transcripts on the six planted sets
(52 on the E sets, 15 on the S sets), costs 3 true isoforms, and 11 + 3 transcripts (1 + 2 exact chains) on the real
samples. As predicted. It closes about 60% of the precision gap to W (0.639 -> 0.661 v 0.675).

Recommendation (the default is the user's call): drop the quality cut (`RUSTLE_SEED_MIN_MAPQ=0`): it holds on nine
planted sets beyond the development one and five real samples, costing 0.0003-0.0009 precision on real reads for
0.06-0.23% more exact chains. The tied-fragment filter passes its bars but is a second pass over the BAM in Python and
acts on few real transcripts; keep it opt-in until it is wired or the `ism` rule is given the same test.

Unchecked: the shifted junctions on a copy's own reads (23-32 false isoforms, part 3); the 285 transcripts at places
without a planted copy (trade-off of tied seeding, untouched by either fix); the filter inside the driver.

## DEFAULT (user, 2026-12-09, after this row): no quality cut

`RUSTLE_SEED_MIN_MAPQ` unset = 0: the main assembly is seeded on every primary + every alignment within 3 ms of the read's best (`RUSTLE_SEED_MIN_MAPQ=20` = the rule of row 2241). Changed in `tools/rustle_pipeline.sh` (default, header, log line). Checked through the driver on planted seed 2243 E: same pool (21,730 seeds) and same scores as arm S0; driver tests 30 + 41 pass. The tied-fragment filter stays an opt-in tool, not wired.

## Addendum (2026-12-09): canonical class, and the fragment filter in the driver

Non-canonical planted models. 118 of the 1,036 planted multi-exon isoforms of the six old sets have an intron other than
GT-AG / GC-AG / AT-AC in the annotation model; none is assembled under any arm. All 47 "shifted junction" introns of
part 3 are of this kind: model non-canonical, transcript canonical a few bases away (`r2242_false_copies/shift.py`). They
are an artefact of the planted truth (planted-benchmark rule 4), not of the assembler. `score.py --canonical GENOME.fa`
now adds a row without the copies that have such a model (copy counts unchanged).

Isoform recall / precision, all copies and canonical class (pooled over six sets each):

| arm | old ALL | old CANONICAL | fresh ALL | fresh CANONICAL |
|---|---|---|---|---|
| W | 0.820 / 0.677 | 0.929 / 0.732 | 0.820 / 0.675 | 0.921 / 0.729 |
| S3 | 0.776 / 0.600 | 0.880 / 0.637 | 0.777 / 0.589 | 0.873 / 0.625 |
| S0 (default) | 0.820 / 0.645 | 0.929 / 0.692 | 0.820 / 0.639 | 0.921 / 0.682 |
| S0f | 0.816 / 0.664 | 0.924 / 0.712 | 0.817 / 0.661 | 0.916 / 0.707 |

The order of the arms does not change; the remaining precision gap S0 v W is 0.04-0.05 in the canonical class, half of
it closed by the fragment filter.

Driver. `RUSTLE_TIED_FRAGMENTS=1` (opt-in) runs `echo_filter.py --fragments` on PREFIX.final.gtf after the chain score
filter (list in PREFIX.tied_fragments.tsv; PREFIX.gtf untouched). WTC11 r2 through the driver: 3 of 31,925 transcripts
taken out, 20,060 exact chains at 0.6393, identical to arm S0f. Driver tests 30 + 41 pass.

Planted set 2243 E through the driver: PREFIX.final.gtf has 250 transcripts, isoform recall 0.812, precision 0.858, and the filter finds 0 tied fragments in it; PREFIX.gtf of the same run is at 0.824 / 0.752. The layered assembly already drops contained chains (`RUSTLE_FINAL_SUBCHAIN=drop`). All planted scores of rows 2241-2243 are on PREFIX.gtf, the real-sample scores on PREFIX.final.gtf: the fragment artefact is one of PREFIX.gtf, and the switch adds almost nothing to the final product (3 transcripts on WTC11 r2).

Final GTF, twelve planted sets (`r2243_no_cut_confirm/canonical.final.txt`), copies found of 609 / false copies /
isoform recall / isoform precision; canonical class in brackets:

| arm | old seeds | fresh seeds |
|---|---|---|
| W | 586 / 88 / 0.808 / 0.743 (0.920 / 0.789) | 587 / 95 / 0.809 / 0.737 (0.913 / 0.783) |
| S3 | 579 / 87 / 0.764 / 0.726 (0.872 / 0.767) | 582 / 93 / 0.766 / 0.717 (0.866 / 0.757) |
| S0 (default) | 586 / 87 / 0.803 / 0.747 (0.914 / 0.793) | 587 / 93 / 0.806 / 0.742 (0.909 / 0.783) |

On the final GTF S0 is above S3 on recall and precision in all twelve sets but one (1953 S precision 0.594 v 0.591 holds;
2245 S recall 0.813 v 0.789 holds; every set holds), and level with W: precision equal or higher pooled, recall 0.003-0.006
lower (4 to 5 isoforms per six sets). The precision gap to W seen on PREFIX.gtf does not exist in the final product.

The isoforms W has and S0 lacks in the final GTF (`r2243_no_cut_confirm/lost.py`): one planted isoform, the same in 9 of the 12 sets, NPIP LOFF_G0001030 LOFF_T0001277 (20 planted reads; its 7 introns are a contiguous part of the copy's 9-intron isoform). Under S0 it is assembled with 16-21 reads, passes the chain score filter and is dropped by the layered run's contained-chain rule; under W it carries 44-56 records, more than the 20 planted, because near-tie secondaries of sister copies are counted, and survives. A cost of the contained-chain rule on a true contained isoform, not of the seeding.

The contained-chain rule on real samples (`r2243_no_cut_confirm/contained.py`, arm S0, chains that pass the chain score
and are absent from the final GTF because a longer final chain contains them; exact RefSeq chains among them):

| sample | dropped | of them RefSeq | kept chains, RefSeq share |
|---|---|---|---|
| OR6737 | 2,133 | 36 (0.017) | 0.420 |
| KB3781 | 1,552 | 19 (0.012) | 0.440 |
| WTC11 r1 | 493 | 33 (0.067) | 0.598 |
| WTC11 r2 | 533 | 20 (0.038) | 0.639 |
| HG002 | 2,694 | 26 (0.010) | 0.309 |

The rule costs 19-36 true chains per sample (0.08-0.15% of the exact chains) and removes 460-2,668 chains that match no
RefSeq model. True and false dropped chains have the same read counts, so a read floor does not separate them. No change.

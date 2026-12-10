# The ranked list and its three tiers: what Rustle reports beyond the strict set (2026-12-04)

## Current state
Since 2026-12-04 (commit d51a7db0, the user's decision after row 2129) `PREFIX.ranked.gtf` has **three tiers by default**.
The third tier holds the multi-exon chains the assembler's rules removed, each with the rule that removed it, and costs no
extra assembly. Rows 2126-2129 of `NEGATIVE_RESULTS_REGISTER.md` hold the measurements; this page is the reference for the
file, the switches, the numbers and the two side questions that were closed on the way (rows 2127, 2128).

Why it exists: a request to report chains with little support too, in a form that is easy to remove before counting
(advisor meeting, as the user reads it; `ADVISOR_QUESTIONS.md` N23). The strict set does not change.

## 1. The file
`PREFIX.ranked.gtf` is written by the `oneread` step (a last step of `all`; `RUSTLE_RANKED_LIST=0` = no file). It is a
reading order over transcripts that other products already hold or that the assembler dropped. No other stage reads it.

| tier | what it holds | order | made from |
|---|---|---|---|
| 1 | every transcript of `PREFIX.final.gtf` (the strict set; since 2026-12-09 it includes the fraction-dropped chains with chain score >= 0.2, tagged `rescued "frac"`, row 2244, `RUSTLE_FRAC_RESCUE=0` off) | most `reads` first | the default assembly and its layers |
| 2 | chains seen in ONE read that tier 1 lacks | best `oneread_score` first | `PREFIX.oneread.ranked.gtf` (the floor-1 assembly) |
| 3 | multi-exon chains a rule removed, in neither earlier tier | most `reads` first | the tables of dropped transcripts (below) |

Attributes on every transcript line: `list_tier "1|2|3"`, `list_rank "N"` (one running rank over the file), and
`list_sensitive "1"` on tier 1 plus the best 10% of tier 2. Tier 3 lines also carry:
- `dropped_by "RULE"`: the rule that removed the chain (table below);
- `dropped_run "floor1"`: present when only the floor-1 run had the chain (so it has one read, or the default run never
  formed it); absent when the default run dropped it;
- `reads`: the read count the assembler recorded when it dropped the chain;
- `gene_id` = the transcript's own id (the tables hold no gene); ids end in `.tail` (default run) or `.tail.f1`.

Tier 3 has transcript and exon lines only: no TPM, no coverage, no ends layer. Single-exon dropped transcripts are not in it.

### Taking tiers out
```bash
# tiers 1 and 2 only: collect the ids of the tiers to keep, then filter every line
grep -P '\ttranscript\t' PREFIX.ranked.gtf | grep -v 'list_tier "3"' | grep -o 'transcript_id "[^"]*"' > keep.ids
grep -F -f keep.ids PREFIX.ranked.gtf > tiers12.gtf
# tier 3 by rule: only what the isoform fraction removed in the default run
grep -P '\ttranscript\t' PREFIX.ranked.gtf | grep 'dropped_by "frac"' | grep -v dropped_run
```
Exon lines carry no `list_tier`; filter them through the transcript ids. For counting, use `PREFIX.final.gtf` itself.

### Switches
| setting | effect |
|---|---|
| `RUSTLE_RANKED_TAIL` unset or `tables` | tier 3 from the tables (default since 2026-12-04) |
| `RUSTLE_RANKED_TAIL=0` | two tiers, the file as it was from 2026-11-22 to 2026-12-04 |
| `RUSTLE_RANKED_TAIL=1` | tier 3 from one more assembly with a one-read floor and four rules off (rows 1884 / 1891); ids end in `.tail`, no `dropped_by` |
| `RUSTLE_RANKED_LIST=0` | no `PREFIX.ranked.gtf` |
| `RUSTLE_POLISH_REASONS=0` | no tables, so the default tier 3 is skipped with a warning (two tiers) |

A binary built before `copy_assign --polish-reasons` existed (2026-11-24) writes no tables: same warning, two tiers.

## 2. Where tier 3 comes from
The assembler writes `PREFIX.polish_reasons.tsv` (since 2026-11-24): one line per transcript its polishing removed, with
`transcript, contig, strand, exons, reads, rule`. The floor-1 assembly of the one-read step writes the same table beside
its `f1.gtf` (`PREFIX.oneread.d/f1.polish_reasons.tsv`, or `PREFIX.multicopy.d/` when that stage made the run).
`tools/ranked_list.py --tail-tables DEFAULT.tsv[,FLOOR1.tsv]` takes every multi-exon row of both, keeps one row per intron
chain (the default run's row wins; inside a table the row with most reads), and removes chains tiers 1 and 2 hold.

| `dropped_by` | rule | switch |
|---|---|---|
| `frac` | isoform fraction: reads below 0.02 x the best chain of the locus | `RUSTLE_POLISH_ISOFORM_FRACTION` |
| `ism` | sub-chain collapse: an intron chain contained in a longer one, below 0.3 x its reads | `RUSTLE_POLISH_ISM_RATIO` |
| `ret` | retained intron against the spliced form, ratio 10 | `RUSTLE_POLISH_RETAINED_RATIO` |
| `spliced_share` | junction used by under 0.05 of the reads that cross it | `RUSTLE_POLISH_SPLICED_SHARE` |
| `collapsed_or_other` | removed between the unpolished and the polished GTF with no rule mark: junction snap or replacement, merged duplicates | – |
| `floor`, `shadow`, `ism_mono`, `mono_primed` | single-exon rules; they do not appear in tier 3 (multi-exon only) | – |

Size of each class in tier 3 and its annotated share (RefSeq intron chains; `r2129_table_tier_check/*.txt`):

| class | OR6737 | KB3781 | HG002 | A119b | mouse heart |
|---|---|---|---|---|---|
| `frac`, default run | 26,782 / 8.1% | 53,308 / 7.2% | 159,537 / 6.7% | 108,626 / 5.7% | 3,454 / 7.6% |
| `frac`, floor-1 run | 101,340 / 2.3% | 144,669 / 1.9% | 447,359 / 1.1% | 503,324 / 1.1% | 11,383 / 2.7% |
| `ism`, default run | 52,676 / 0.7% | 64,479 / 0.8% | 174,511 / 0.7% | 171,504 / 0.7% | 8,882 / 9.3% |
| `ism`, floor-1 run | 55,063 / 0.6% | 63,791 / 0.5% | 154,472 / 0.4% | 168,881 / 0.5% | 16,411 / 6.0% |
| `ret`, default run | 2,374 / 4.1% | 3,526 / 2.9% | 10,355 / 3.1% | 14,875 / 2.4% | 295 / 17% |
| `spliced_share`, default run | 1,134 / 6.3% | 3,364 / 5.2% | 14,900 / 4.0% | 8,235 / 3.4% | 157 / 8.9% |
| `collapsed_or_other`, default run | 891 / 12% | 931 / 17% | 1,390 / 19% | 1,733 / 12% | 332 / 9.0% |

The tier is ordered by reads, not by class. Ordering it by class is an untested lead (the default run's `frac` rows are
three to six times as often annotated as the floor-1 rows); nothing was tuned.

## 3. The numbers
Multi-exon chains / share with an annotated RefSeq intron chain. Runs: gorillas = row 1966 (`r1966_thin_isoform_reasons/
{or,kb}.t98`, defaults of 2026-11-26); HG002, A119b = `r2109_exon_share_threshold/t0.1/{hg,a1}` (copies of row 2104's
runs, defaults of 2026-12-04); mouse heart = `r1991_two_read_copies/confirm/heart` (2026-11-27).

| tier | OR6737 | KB3781 | HG002 | A119b | mouse heart |
|---|---|---|---|---|---|
| 1 | 58,557 / 42% | 53,509 / 44% | 94,817 / 31% | 149,627 / 23% | 21,229 / 61% |
| 2 | 123,751 / 5.0% | 68,558 / 4.9% | 224,244 / 1.4% | 420,143 / 1.6% | 23,747 / 11% |
| 3 | 259,976 / 2.2% | 362,434 / 2.2% | 1,072,112 / 1.8% | 1,103,056 / 1.4% | 44,468 / 5.8% |

The file grows accordingly: on the two deep human libraries tier 3 is about a million transcripts.

### Against the other assemblers (row 2129; the list cut at each tool's own output size)
Tier 3 can only matter where a tool's output is longer than tiers 1 and 2 together. That is FLAIR on three samples:

| sample | FLAIR size | FLAIR correct | two tiers | with tier 3 (tables) | with tier 3 (`=1`) |
|---|---|---|---|---|---|
| HG002 | 728,951 | 38,489 | 32,270, list ends at 319,061 (behind) | 45,812 (ahead, +7,323) | – |
| A119b | 626,983 | 39,230 | 41,721, list ends at 569,770 | 43,368 | – |
| KB3781 | 197,662 | 24,734 | 26,815, list ends at 122,067 | 30,122 | 30,001 |

Every other comparison (StringTie, IsoQuant, bambu on all five samples; FLAIR on OR6737) falls inside tiers 1-2 and is the
same number with or without a third tier. Row 1884 measured `=1` on HG002 at the defaults of 2026-11-22: 45,207 against
38,489; that run and the table run above are not one pair (different default dates).

### Tables against the relaxed assembly (rows 2126, 2129; like for like on the gorillas)
| | OR6737 | KB3781 |
|---|---|---|
| tier 3 of `=1` | 262,580 | 357,682 |
| of it in the tables | 249,651 (0.951) | 348,290 (0.974) |
| tables only | 10,325 | 14,144 |
| annotated chains the table tier gains / loses | +158 / -244 | +249 / -163 |
| annotated share: shared / `=1` only / tables only | 2.2% / 1.9% / 1.5% | 2.3% / 1.7% / 1.8% |

The two are different chain sets of the same quality. The bar set in row 2126 (tables hold 0.99 of the `=1` tier) was
missed; rule drops are sequential, the tables also hold drops of rules the relaxed run leaves on, and 7-10% of the
`=1`-only chains were built by a junction snap or replacement inside the relaxed run. The rest of the difference is untraced.

## 4. Two questions closed on the way
### 4.1 Is the isoform fraction judged against the wrong gene? (row 2127)
The rule compares a chain with the best-supported chain of its **locus**, and the locus is every chain connected through
shared introns (`family_detect::collapse_loci_groups`). The bridge regrouping that cuts a readthrough-joined locus into
final genes runs after the polish. So a chain can be judged against a neighbour's reads.

`bench/ranked_tiers/frac_judge.py` rebuilds the locus rule from `PREFIX.gtf` + `PREFIX.polish_reasons.tsv`. It reproduces
every recorded fraction drop on eight samples (0.1-0.5% of surviving chains would be dropped by the rebuild).

| sample | fraction drops | judged against a chain of another final gene | would survive inside its own gene | annotated: those / all fraction drops |
|---|---|---|---|---|
| OR6737 | 26,782 | 2.2% | 1.3% | 17% / 8.1% |
| KB3781 | 53,309 | 2.7% | 1.0% | 14% / 7.2% |
| mouse ES | 45,052 | 1.6% | 0.6% | 13% / 3.4% |
| mouse heart | 3,468 | 0.5% | 0.2% | – |
| mouse adrenal | 4,991 | 1.4% | 0.7% | 8% / 7.6% |
| mouse cortex | 5,521 | 1.1% | 0.9% | 10% / 5.3% |
| WTC11 r3 | 16,237 | 1.2% | 0.6% | 21% / 14% |
| A119b | 107,412 | 8.7% | 5.8% | 6.0% / 5.8% |

Reading: the order of the two steps is a real property of the code and costs little. Applying the fraction after the
regrouping would add chains at 6-21% annotated: 1-75 annotated chains per sample outside A119b, about 370 with about 5,800
unannotated ones on A119b. **Closed: the order stays.** The would-survive figures are upper bounds (later rules not applied).

A119b (`frac_why.py`): 691 loci hold two or more final genes (1.3% of loci, 10.4% of chains; OR6737 0.7% / 2.3%, WTC11
0.3% / 1.0%), 4,048 linking chains against 218 and 85, and 70% of them carry introns of ONE RefSeq gene: long genes
(SYNE2, ANKRD36C) that end up as several final genes. By RefSeq genes the A119b figure is 5.4%. A second A119b run
(seeding ratio 0.95) gives 9.1% / 5.8%: not the seeding. Why A119b has about 18 times the linking chains of OR6737 at
2.4 times the reads is not explained.

### 4.2 Annotated genes split over several gene ids (row 2128)
`bench/ranked_tiers/split_genes.py`: kept chains with introns of exactly one RefSeq gene; the gene is split when they
fall into two or more final gene ids.

| sample | genes with kept chains | split | pieces were one locus before the polish |
|---|---|---|---|
| A119b | 21,487 | 2,004 (9.3%) | 152 |
| WTC11 r3 | 13,136 | 482 (3.7%) | 6 |
| OR6737 | 15,343 | 627 (4.1%) | 13 |
| KB3781 | 13,324 | 551 (4.1%) | 23 |
| mouse ES | 13,108 | 330 (2.5%) | 7 |
| mouse heart | 10,517 | 188 (1.8%) | 2 |
| mouse cortex | 11,947 | 269 (2.3%) | 2 |

Over 90% of split genes were never one locus: no chain, kept or dropped, links their parts. For the rest, join rules on
the dropped linking chains were judged on pairs of final genes (same RefSeq gene = right, different genes = wrong):

| join the pair when | A119b right / wrong | six other samples, right / wrong |
|---|---|---|
| any dropped chain links them | 163 / 344 | 32 / 342 |
| five or more linking chains | 95 / 39 | 6 / 9 |
| linking reads >= 50% of the weaker gene's best chain | 93 / 44 | 14 / 9 |
| linking reads >= the weaker gene's best chain | 61 / 16 | 11 / 2 |
| a link was dropped as a sub-chain | 84 / 18 | 12 / 9 |

**Closed: no rule.** None separates the two kinds; the best repairs under 100 of 2,004. Joining by proximity on a strand
was not measured (it would merge neighbours and nested genes). Transcripts are not affected, only gene ids: say "gene ids
are conservative".

## 5. Why the isoform fraction stays (summary for a reader who asks)
Every chain here is a whole read, so a low fraction does not make a chain an assembly artefact as it does for short reads.
The rule is kept because errors grow with a gene's expression and only a threshold relative to the locus follows that:
what it removes is 3-14% annotated on eight samples against 23-61% for the strict set; it was classed general, not a
primate fit, in the rule ablation (row 1793); a depth-aware fraction, an absolute read exemption, one-event siblings and a
capped-and-polyadenylated exemption all failed (rows 873, 1063, 1719, 1724); 0.01 was about neutral and failed its check
on mouse (row 1837). Its cost: it is the main reason annotated isoforms with two or more own reads are missed (71-76% of
them on the gorillas, row 1966). Those chains are now tier 3 with `dropped_by "frac"`.
Since 2026-12-09 (user, row 2244) the ones the frozen chain score rates at 0.2 or more go back into `PREFIX.final.gtf`
(tier 1, tag `rescued "frac"`): the rule itself is unchanged, the score picks a few percent of its drops. Tables and figures above this line were made before that change.

## 6. Reproduce
```bash
W=/path/to/workspace; B=bench/ranked_tiers
# the tier as a file, from any finished run (seconds to minutes)
python3 tools/ranked_list.py PREFIX.final.gtf PREFIX.oneread.ranked.gtf out.gtf \
    --tail-tables PREFIX.polish_reasons.tsv,PREFIX.oneread.d/f1.polish_reasons.tsv
python3 $B/test_table_tail.py                                   # self-check of the tool
# row 2126: tables against the tier of RUSTLE_RANKED_TAIL=1 (RANKED.gtf must hold that tier)
python3 $B/tail_from_tables.py RANKED.gtf PREFIX.polish_reasons.tsv F1.polish_reasons.tsv REFSEQ.gff
# row 2129: the list at each tool's size (SETS.tsv = row 1880's table of truth and tool outputs)
python3 $B/tier_vs_rivals.py SETS.tsv NAME PREFIX.final.gtf PREFIX.oneread.ranked.gtf DEFAULT.tsv,FLOOR1.tsv [OLD_RANKED.gtf]
# rows 2127 / 2128 (annotation as GFF3 or GTF)
python3 $B/frac_why.py PREFIX.gtf PREFIX.polish_reasons.tsv ANNOT 0.02 survivors.tsv   # runs frac_judge.py, then the loci
python3 $B/split_genes.py PREFIX.gtf PREFIX.polish_reasons.tsv ANNOT
```
Outputs of the registered runs: workspaces `r2126_tier3_from_tables/`, `r2127_fraction_judge/` (`rerun.sh` lists every
input), `r2128_split_gene_ids/`, `r2129_table_tier_check/` (`score.sh`, `driver.sbatch`, `driver2.sbatch`, `test*.sbatch`).

Checks made: the driver's `oneread` stage on a copy of a cached WTC11 r2 run, with `tables` set and with the switch unset
(jobs 4549163, 4549366; the two lists are byte-identical, tiers 1-2 equal the cached two-tier list, 87,978 chains in
tier 3, no assembly started); whole `cargo test --release` before and after the default change (1,594 passed).

## 7. Limits and what is not done
- RefSeq is the truth throughout; on apes it is a set of computed models (the caveat of row 1880).
- HG002 and mouse heart have no like-for-like pair of the two tier-3 routes on one run (needs the relaxed assembly, about
  0.35 and 0.1 node-hours).
- The cause of most `=1`-only chains, and of A119b's many multi-gene loci, is not traced.
- The driver's refusal of a bad `RUSTLE_RANKED_TAIL` value was not exercised through a run.
- Tier 3 from the tables needs both runs of the pipeline as they are today; with `RUSTLE_ONEREAD_TIER=0` there is no
  ranked list at all.
- `PREFIX.ranked.gtf` files made before 2026-12-04 have two tiers.

## Do not say
- That tier 2 or tier 3 chains are mostly real: they are 1-11% annotated.
- That the table tier is the same chain set as the tier of rows 1884 / 1891.
- That bambu makes up transcripts (`ADVISOR_QUESTIONS.md` N9: it under-calls).

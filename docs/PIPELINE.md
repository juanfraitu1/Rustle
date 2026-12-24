# The pipeline: products, haplotypes, multimappers, performance, data, scripts

**Terms (user 2026-12-22).** A **paralog** is any member of a family (genes, pseudogenes and gene fragments alike). A **copy** is a paralog with another paralog of its family so similar that reads start to confuse the two: >= 0.995 identity over >= 0.8 of the shorter, as a locus or as a transcript (row 2608). A **group** is a set of copies that reads cannot tell apart; its reads are counted for the group. A sequence the reads carry and the genome lacks is a "read-only sequence" until it is labelled allele or extra copy. File, column and stage names are unchanged: the label value `member` and the stage `members` mean paralog. Register rows keep the wording of their day.

Consolidated 2026-12-11 from the documents named in the last column: each is one chapter here, text unchanged, headings one level down. Register rows, code comments and older text cite the former file names; search this file for the name. Each chapter opens with its own `Current state` block. For running the pipeline step by step see `docs/WALKTHROUGH.md`.

| chapter | title | what it answers | formerly |
|---|---|---|---|
| 1 | The ranked list and its three tiers: what Rustle reports beyond the strict set (2026-12-04) | what the pipeline reports beyond the main assembly | `docs/RANKED_TIERS_2026-12-04.md` |
| 2 | Which multimappers Rustle uses, and on which score (consolidated 2026-12-07) | which multimapping reads the assembly uses, on which score | `docs/MULTIMAPPER_SELECTION.md` |
| 3 | Haplotypes per gene, and comparing samples on them | haplotypes per gene, phased variants, usage by haplotype, two samples compared | `docs/HAPLOTYPES.md` |
| 4 | Pipeline performance: where the time goes and the switches that change it | where the time goes, speed switches | `docs/PERFORMANCE.md` |
| 5 | Datasets — what they are, where they came from, how to rebuild them | datasets and products, where they came from, how to rebuild them | `docs/DATA.md` |
| 6 | Reproduce | the command behind each reported number | `REPRODUCE.md` |
| 7 | bench/ — the analysis scripts and per-topic reports | the analysis scripts under bench/ | `bench/README.md` |
| 8 | Tables of the publication figures | tables of the publication figures | `figures/README.md` |
| 9 | bridge_units fixture: the units execution against its dev prototype | the bridge_units test fixture | `tests/fixtures/bridge_units/README.md` |

---

<!-- chapter 1: formerly docs/RANKED_TIERS_2026-12-04.md -->

## The ranked list and its three tiers: what Rustle reports beyond the strict set (2026-12-04)

### Current state
Since 2026-12-04 (commit d51a7db0, the user's decision after row 2129) `PREFIX.ranked.gtf` has **three tiers by default**.
The third tier holds the multi-exon chains the assembler's rules removed, each with the rule that removed it, and costs no
extra assembly. Rows 2126-2129 of `NEGATIVE_RESULTS_REGISTER.md` hold the measurements; this page is the reference for the
file, the switches, the numbers and the two side questions that were closed on the way (rows 2127, 2128).

Why it exists: a request to report chains with little support too, in a form that is easy to remove before counting
(advisor meeting, as the user reads it; `ADVISOR_QUESTIONS.md` N23). The strict set does not change.

### 1. The file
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

#### Taking tiers out
```bash
# tiers 1 and 2 only: collect the ids of the tiers to keep, then filter every line
grep -P '\ttranscript\t' PREFIX.ranked.gtf | grep -v 'list_tier "3"' | grep -o 'transcript_id "[^"]*"' > keep.ids
grep -F -f keep.ids PREFIX.ranked.gtf > tiers12.gtf
# tier 3 by rule: only what the isoform fraction removed in the default run
grep -P '\ttranscript\t' PREFIX.ranked.gtf | grep 'dropped_by "frac"' | grep -v dropped_run
```
Exon lines carry no `list_tier`; filter them through the transcript ids. For counting, use `PREFIX.final.gtf` itself.

#### Switches
| setting | effect |
|---|---|
| `RUSTLE_RANKED_TAIL` unset or `tables` | tier 3 from the tables (default since 2026-12-04) |
| `RUSTLE_RANKED_TAIL=0` | two tiers, the file as it was from 2026-11-22 to 2026-12-04 |
| `RUSTLE_RANKED_TAIL=1` | tier 3 from one more assembly with a one-read floor and four rules off (rows 1884 / 1891); ids end in `.tail`, no `dropped_by` |
| `RUSTLE_RANKED_LIST=0` | no `PREFIX.ranked.gtf` |
| `RUSTLE_POLISH_REASONS=0` | no tables, so the default tier 3 is skipped with a warning (two tiers) |

A binary built before `copy_assign --polish-reasons` existed (2026-11-24) writes no tables: same warning, two tiers.

### 2. Where tier 3 comes from
The assembler writes `PREFIX.polish_reasons.tsv` (since 2026-11-24): one line per transcript its polishing removed, with
`transcript, contig, strand, exons, reads, rule`. The floor-1 assembly of the one-read step writes the same table beside
its `f1.gtf` (`PREFIX.oneread.d/f1.polish_reasons.tsv`, or `PREFIX.multicopy.d/` when that stage made the run).
`tools/ranked_list.py --tail-tables DEFAULT.tsv[,FLOOR1.tsv]` takes every multi-exon row of both, keeps one row per intron
chain (the default run's row wins; inside a table the row with most reads), and removes chains tiers 1 and 2 hold.

| `dropped_by` | rule | switch |
|---|---|---|
| `frac` | isoform fraction: reads below 0.01 x the best chain of the locus (0.02 before 2026-12-19) | `RUSTLE_POLISH_ISOFORM_FRACTION` |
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

### 3. The numbers
Multi-exon chains / share with an annotated RefSeq intron chain. Runs: gorillas = row 1966 (`r1966_thin_isoform_reasons/
{or,kb}.t98`, defaults of 2026-11-26); HG002, A119b = `r2109_exon_share_threshold/t0.1/{hg,a1}` (copies of row 2104's
runs, defaults of 2026-12-04); mouse heart = `r1991_two_read_copies/confirm/heart` (2026-11-27).

| tier | OR6737 | KB3781 | HG002 | A119b | mouse heart |
|---|---|---|---|---|---|
| 1 | 58,557 / 42% | 53,509 / 44% | 94,817 / 31% | 149,627 / 23% | 21,229 / 61% |
| 2 | 123,751 / 5.0% | 68,558 / 4.9% | 224,244 / 1.4% | 420,143 / 1.6% | 23,747 / 11% |
| 3 | 259,976 / 2.2% | 362,434 / 2.2% | 1,072,112 / 1.8% | 1,103,056 / 1.4% | 44,468 / 5.8% |

The file grows accordingly: on the two deep human libraries tier 3 is about a million transcripts.

#### Against the other assemblers (row 2129; the list cut at each tool's own output size)
Tier 3 can only matter where a tool's output is longer than tiers 1 and 2 together. That is FLAIR on three samples:

| sample | FLAIR size | FLAIR correct | two tiers | with tier 3 (tables) | with tier 3 (`=1`) |
|---|---|---|---|---|---|
| HG002 | 728,951 | 38,489 | 32,270, list ends at 319,061 (behind) | 45,812 (ahead, +7,323) | – |
| A119b | 626,983 | 39,230 | 41,721, list ends at 569,770 | 43,368 | – |
| KB3781 | 197,662 | 24,734 | 26,815, list ends at 122,067 | 30,122 | 30,001 |

Every other comparison (StringTie, IsoQuant, bambu on all five samples; FLAIR on OR6737) falls inside tiers 1-2 and is the
same number with or without a third tier. Row 1884 measured `=1` on HG002 at the defaults of 2026-11-22: 45,207 against
38,489; that run and the table run above are not one pair (different default dates).

#### Tables against the relaxed assembly (rows 2126, 2129; like for like on the gorillas)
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

### 4. Two questions closed on the way
#### 4.1 Is the isoform fraction judged against the wrong gene? (row 2127)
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

#### 4.2 Annotated genes split over several gene ids (row 2128)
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

### 5. Why the isoform fraction stays (summary for a reader who asks)
Every chain here is a whole read, so a low fraction does not make a chain an assembly artefact as it does for short reads.
The rule is kept because errors grow with a gene's expression and only a threshold relative to the locus follows that:
what it removes is 3-14% annotated on eight samples against 23-61% for the strict set; it was classed general, not a
primate fit, in the rule ablation (row 1793); a depth-aware fraction, an absolute read exemption, one-event siblings and a
capped-and-polyadenylated exemption all failed (rows 873, 1063, 1719, 1724); 0.01 was about neutral and failed its check
on mouse (row 1837). Its cost: it is the main reason annotated isoforms with two or more own reads are missed (71-76% of
them on the gorillas, row 1966). Those chains are now tier 3 with `dropped_by "frac"`.
Since 2026-12-09 (user, row 2244) the ones the frozen chain score rates at 0.2 or more go back into `PREFIX.final.gtf`
(tier 1, tag `rescued "frac"`): the rule itself is unchanged, the score picks a few percent of its drops. Tables and figures above this line were made before that change.

### 6. Reproduce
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

### 7. Limits and what is not done
- RefSeq is the truth throughout; on apes it is a set of computed models (the caveat of row 1880).
- HG002 and mouse heart have no like-for-like pair of the two tier-3 routes on one run (needs the relaxed assembly, about
  0.35 and 0.1 node-hours).
- The cause of most `=1`-only chains, and of A119b's many multi-gene loci, is not traced.
- The driver's refusal of a bad `RUSTLE_RANKED_TAIL` value was not exercised through a run.
- Tier 3 from the tables needs both runs of the pipeline as they are today; with `RUSTLE_ONEREAD_TIER=0` there is no
  ranked list at all.
- `PREFIX.ranked.gtf` files made before 2026-12-04 have two tiers.

### Do not say
- That tier 2 or tier 3 chains are mostly real: they are 1-11% annotated.
- That the table tier is the same chain set as the tier of rows 1884 / 1891.
- That bambu makes up transcripts (`ADVISOR_QUESTIONS.md` N9: it under-calls).

---

<!-- chapter 2: formerly docs/MULTIMAPPER_SELECTION.md -->

## Which multimappers Rustle uses, and on which score (consolidated 2026-12-07)

One place for the decisions about secondary alignments: which score defines a tie, which secondaries seed and assemble,
what can be assigned, and what the switches are. Each line names the register row it rests on
(`docs/NEGATIVE_RESULTS_REGISTER.md`); the newest evidence is row 2204 (`docs/PREREG_ms_metric_and_psv_2026-12-07.md`,
workspace `r2204_ms_metric`).

### 1. The two scores

minimap2 gives every alignment two scores. `AS` is the full alignment score; in splice mode it pays about 24 per intron.
`ms` is the best-scoring segment and pays nothing for introns. minimap2 ranks on `ms`, breaks exact ties by a hash, and
never looks at `AS` when it picks the primary (source read 2026-11-25; `memory: minimap2-primary-selection`).

| statement | evidence | row |
|---|---|---|
| `ms` is the score to define ties and bands on | a primary below a rival on AS is right in 99.7-100% of judged reads: it won on `ms` and loses on AS only by its introns | 1954, 2002 |
| "take the best AS" is wrong | wrong for 17% (HG002) and 40% (KB3781) of reads with an AS lead of 11-50; over all reads with a lead above 10: 2.8% and 3.6%, nearly all of them reads whose best-AS locus is not the primary | 1786, 2550 |
| keeping the primary when it leads the second-best alignment is right | wrong locus for 0.14-0.15% (HG002) and 0.01% (KB3781) of kept reads at any margin, 0.11% and 0.00% at a lead above 10, on `ms` and on AS alike (the single-reference rule of Guitart's 2026 dissertation) | 2550 |
| AS favours intronless copies | 207 OR6737 reads on processed ribosomal copies tie exactly on `ms` with the spliced parent; the parent is 24 x introns behind on AS and outside the AS pool in all 207 | 1953 |
| `ms` does not untie AS ties | 3,643 of 3,679 `ms`-tied reads are also AS-tied | 2002 |

### 2. What a lead on `ms` means (truth: the individual's own haplotypes)

HG002 on CHM13 and KB3781 on its own assembly, family reads; primary P against the best other alignment R (row 2204 part B;
the lead columns agree with row 2002).

| `ms` lead | reads (HG002) | both places fit the individual | when one fits, it is P | read carries a differing site |
|---|---|---|---|---|
| 0 (exact tie) | 3,653 | 0.986 (KB3781 0.968) | coin toss | 0.107 (votes equal in 0.993) |
| 1-5 (about one site) | 1,810 | 0.888 (0.990) | 107 of 124 | 0.983 |
| 6-10 (about two sites) | 1,333 | 0.637 (0.813) | 285 of 292 | 0.979 |
| > 10 | 115,995 | 0.034 (0.007) | 57,480 of 57,519 | 0.999 |

- **An exact `ms` tie is unresolvable.** Nothing in the read separates the places (row 2044: 91% identical over the read
  on the individual's own copies). Claim B1 holds on HG002 and misses its first bar by 0.008 on KB3781.
- **A lead of 1-10 is a real sequence difference against the reference** (B2 holds, 0.98-0.99), **but it does not assign**:
  both of the individual's copies still fit in 0.64-0.99 of judged pairs (B4 fails: one-fits 0.21 and 0.03), and a
  PSV call from one or two sites is at the fitting place in 0.89 / 0.78 of the pairs where one fits (B3 fails).
- **Three or more differing sites assign.** HG002: at lead 6-10 with a margin of >= 3 sites the call is right in 111 of
  111 and one place fits in 0.88; at lead > 10 it is right in 14,602 of 14,602. So the usable rule is the vote margin,
  not "any `ms` difference".
- Per read, nothing beats keeping minimap2's primary (row 1949); the EM across reads is worse on one-origin molecules.

### 3. Which secondaries seed and assemble

The main assembly seeds from the **own pool** (row 1984, cutoff 0.99 by the user, row 2043): a secondary seeds where a
primary read is placed and with introns a primary shows. Until 2026-12-07 it compared AS (arm T below, called "today"
in the table); since then the default is arm W (section 5). The family stages use the `good` pool (AS >= 0.98).
Row 2204 part A, every arm against today's rule T (planted seeds 1951-1953 E / S; OR6737, KB3781, WTC11 r1 on RefSeq):

| arm | rule | secondaries kept (OR6737) | exact chains v T (OR / KB / WTC) | real precision v T | planted isoform precision (mean of 6) | verdict |
|---|---|---|---|---|---|---|
| T | AS >= 0.99, gated (today) | 62,138 | 24,361 / 23,421 / 25,074 | - | 0.679 | reference |
| M | `ms` >= 0.99, gated | 23,066 | +3 / +4 / 0 | 0 / 0 / +0.0001 | 0.670 | **holds A1-A4: candidate** |
| U | T + every exact `ms` tie | 65,393 | +2 / 0 / 0 | 0 / 0 / -0.0001 | 0.665 | fails A2 by 0.003 |
| W | M + every exact `ms` tie | 26,125 | +6 / +4 / 0 | 0 / -0.0001 / +0.0001 | 0.658 | fails A2 (-0.021) |
| X | exact `ms` ties only | 11,696 | -14 / -8 / -11 | +0.0011 / +0.0005 / +0.0005 | 0.624 | fails A2 (-0.055) |
| V | T + every secondary within 10 `ms` | 73,364 | +38 / +5 / +5 | 0 / -0.0002 / -0.0007 | 0.554 | fails A2 (-0.125) |

Planted copies found and isoform recall are the same in all six arms; every arm keeps >= 0.999 of T's exact chains.
- **The gates on `ms` (M) give today's assembly with about a third of the secondaries.** That is the measured form of
  "ms is the better metric" for seeding.
- **Letting every exact tie seed (U, W) costs little and gains little**: +0 to +6 exact chains on real data, one or two
  more false copies in two of the three half-silent planted sets, planted precision -0.013 / -0.021 against a bar of
  -0.01. It is the user's statement as a switch (below), not a measured gain. Earlier forms of the same idea: rows
  1951, 1953, 1958, 2003, 2143.
- **Near ties must not all seed (V).** They are unresolvable for assignment (section 2) but seeding them everywhere gives
  about 13 more silent copies a transcript per half-silent set. The gated rule already admits them where a primary
  supports the place (row 2043: additions of the near-tie band are 15-18% correct, exact ties 29%).

### 4. What each step reads today

| step | score | rule | switch |
|---|---|---|---|
| minimap2's primary | `ms` | best `ms`, hash on ties | - |
| main assembly (`all`): own pool | `ms` (default) or AS | ratio 0.99 + a placed primary + its introns | `--seed-metric as\|ms`, `--seed-ties gated\|all` |
| family stages: `good` pool | AS | AS >= 0.98 x best | `--seed-as-ratio` |
| tie table, EM labels, support tier | `ms` | rival within 10 `ms` | - |
| read classes | CIGAR | `shared` = identical alignment at the other place, `contested` = differs | `RUSTLE_COPIES_READ_CLASS` |
| merged counts | read classes | only `shared` reads merge genes (user 2026-12-06: within 10 is not reliable ambiguity) | `RUSTLE_COPIES_MERGED_COUNTS` |
| PSV label per locus | =/X votes | supported at >= 2 reads, one-sided | `RUSTLE_COPIES_PSV` (default ON since 2026-12-07, row 2206; rule 3 = carry / fit / lack reads) |

### 5. The switches of row 2204

**Defaults since 2026-12-07 (user): `ms` + `all` = arm W.** An unresolvable read seeds every place it ties at.
- `--seed-metric as|ms` (`RUSTLE_SEED_METRIC`; default `ms`): the score the own pool compares.
- `--seed-ties gated|all` (`RUSTLE_SEED_TIES`; default `all`): `all` = every secondary that ties exactly on `ms` with
  the read's best seeds and assembles at its place, whatever the gates say (arm U with `as`, arm W with `ms`).
- **AS fallback:** `--seed-metric as --seed-ties gated` is the assembly before this date, byte for byte (arm T). A resume
  record made before the change differs from the new default, so the assembly is redone on the next run.
- Checked: the driver's `as`, `ms` and `as` + `all` give the same assembly as arms T, M and U on a planted set.
- Not covered by the switch: the `good` pool of the family stages reads AS inside the assembler (Rust).

### 6. Decided, and open

Decided by the user 2026-12-07: the own pool compares `ms` by default; every exact `ms` tie seeds by default (arm W:
real chains +6 / +4 / 0, real precision within 0.0001, planted isoform precision 0.658 against 0.679, one or two more
false copies in two of three half-silent planted sets; accepted knowingly, below the registered bar A2).
Open:
0. Row 2211: counting over the places within 10 ms (today's merged counts use identical alignments only, user ruling
   2026-12-06); whether to trade precision for the +22 to +84 chains of a wider gate. Seeding stays as is otherwise.
1. The `good` pool of the family stages still reads AS (inside the assembler).
2. A PSV assignment rule for reads with >= 3 differing sites: the table says it would be right, but those reads are
   almost all already right at the primary (lead > 10: 0.999), so it would change few reads. Not built.

### 7. The largest pool that still helps (row 2211, 2026-12-08)

`docs/PREREG_effective_pool_2026-12-08.md`, workspace `r2211_effective_pool`. The BAMs hold secondaries down to 0.1 x the
best chain score (`minimap2 -N 50 -p 0.1`).

**Truth by gap** (`bench/copies_truth/pool_truth.py`): share of secondary places the molecule can come from, and the error of
counting a read equally at the primary and every place within G (total variation against its origin loci).

| ms gap to the primary | true place, HG002 | true place, KB3781 | counting rule | error HG002 (tied reads) | error KB3781 |
|---|---|---|---|---|---|
| 0 | 0.994 | 1.000 | primary only | 0.053 (0.500) | 0.0100 |
| 1-3 | 0.905 | 1.000 | + exact ties | 0.033 (0.044) | 0.0095 |
| 4-5 | 0.888 | 0.993 | + within 3 | 0.032 (0.043) | 0.0094 |
| 6-10 | 0.663 | 0.822 | + within 5 | 0.026 (0.040) | 0.0044 |
| 11-20 | 0.361 | 0.025 | + within 10 | **0.024 (0.038)** | **0.0041** |
| 21-50 | 0.180 | 0.034 | + within 20 | 0.028 (0.044) | 0.0153 |
| 51-100 | 0.013 | 0.012 | + within 50 | 0.052 (0.072) | 0.0369 |
| > 100 | 0.001 [226,000 places] | 0.001 [262,000] | + every secondary | 0.676 (0.129) | 0.737 |

B1-B5 hold. **For counting, the effective pool is the primary plus every place within 10 ms**; exact ties alone remove most
of the error of tied reads (0.50 -> 0.04); beyond 10 the error rises, and nine in ten of the BAM's secondary places are
more than 100 behind and true in 1 of 1,000.

**Seeding arms against the default W** (gates at ms >= 0.99 x best + exact ties; OR6737 / KB3781 / WTC11 r1):

| arm | secondaries kept (OR6737) | exact chains v W | real precision v W | planted isoform precision | false copies (3 S sets) | transcripts where no primary covers |
|---|---|---|---|---|---|---|
| P primaries only | 0 | -56 / -19 / -26 | +0.0014 / +0.0011 / +0.0010 | 0.705 | 72 | 7 / 7 / 4 |
| W default | 26,125 | 24,367 / 23,425 / 25,074 | - | 0.658 | 88 | 15 / 9 / 51 |
| W3: + within 3 ungated | 26,544 | +1 / 0 / 0 | 0 | 0.657 | 89 | 16 / 9 / 54 |
| W10: + within 10 ungated | 33,755 | +37 / +6 / +5 | 0 / -0.0001 / -0.0007 | 0.553 | 125 | 50 / 20 / 173 |
| G95: gate at 0.95 | 80,773 | +22 / +26 / +14 | -0.0030 / -0.0014 / -0.0015 | 0.638 | 88 | 21 / 11 / 54 |
| G90 | 125,833 | +41 / +29 / +25 | -0.0043 / -0.0025 / -0.0026 | 0.628 | 88 | 30 / 15 / 57 |
| G50 | 560,440 | +84 / +42 / +36 | -0.0054 / -0.0040 / -0.0046 | 0.597 | 89 | 115 / 62 / 128 |
| G10: every secondary, gated | 1,293,165 | +94 / +35 / +24 | -0.0062 / -0.0040 / -0.0060 | 0.572 | 89 | 296 / 132 / 223 |

- **Q1 FAILS on its bars, with a real gain:** secondaries add 19-56 exact chains over primaries only at -0.001 precision,
  but on planted reads primaries only is better on every measure (precision 0.705 v 0.658, 16 fewer false copies, 4 more
  expressed copies found). Planted reads have sample = reference, which favours the primary.
- **Q2 FAILS as a gain:** ties within 3 change nothing measurable (+1 chain, +1 false copy). Not worth a rule.
- **Q3: no gate below 0.99 is "not worse"** (my prediction of 0.95 / 0.90 was wrong). A wider gate is a trade: every step
  adds exact chains (up to +84) and loses precision (300-1,300 more transcripts per sample). The gate holds false copies
  flat; what grows is transcripts inside expressed places and, from 0.50 down, single-exon transcripts where no primary
  read lies (15 -> 296 on OR6737: the pseudogene artefact). Recall peaks at 0.50; at 0.10 it falls on two samples.
- Ungated within 10 (W10) is the worst choice for precision, yet 22 of its 38 multi-exon secondary-only transcripts on
  OR6737 are exact RefSeq chains: real copies with no primary read. They are not separable from the false ones here.

### Limits

Both truth samples are seen for lead tables (row 2002); the vote columns are new. One reference per sample. A "site" here
is a difference between two places of the reference inside the read, not a site fixed across haplotypes (row 2111) and
not confirmed by a second read. The planted sets have sample = reference, which favours precision claims. Part A's real
samples are scored on RefSeq chains, which cannot see a correct transcript of an unannotated copy.

### 8. Default since 2026-12-09 (user; row 2241, `PREREG_seed_mapq_ties_2026-12-09.md`); its mapping-quality cut was dropped the same day, see section 9

The main assembly reads only (a) primaries with mapping quality >= 20 and (b) every alignment of a read whose second
place is within 3 `ms` of its best, when the alignment is within 3 of that best. No other secondary; a primary under 20
without such a tie is left out. `--seed-ties strict` (`RUSTLE_SEED_MIN_MAPQ` 20, `RUSTLE_SEED_TIE_GAP` 3; 0 = exact
ties only). `--seed-ties all` is the default of sections 1-7 (arm W).

Against W: real reads keep 0.997-0.999 of the exact chains at +0.001 precision (OR6737, KB3781, WTC11 r1); planted
families find 580 v 587 of 609 copies, isoform recall 0.776 v 0.816, isoform precision 0.584 v 0.658. The user set
the default knowing the planted cost of row 2143.

### 9. Default of 2026-12-09, second change: no mapping-quality cut (rows 2242, 2243)

Seeding = every primary + every alignment within 3 ms of the read's best ms (`RUSTLE_SEED_MIN_MAPQ` unset = 0). The cut at 20 of section 8 dropped primaries of low quality that lead their second place by 4+ ms, the reads that reach a differing base; copies were then assembled from their tied shorter reads as parts of a model. Without the cut, on nine planted sets beyond the development one and five real samples: copies found and isoform recall equal to `--seed-ties all`, isoform precision 0.64 v 0.68, real exact chains 0.9992-0.9999 of `--seed-ties all` at 0.0005-0.001 higher precision. See `PREREG_false_copy_causes_2026-12-09.md` and `PREREG_seed_no_cut_confirm_2026-12-09.md`.

### 10. Default of 2026-12-09, third change: window 10 ms (user decision)

`RUSTLE_SEED_TIE_GAP` unset = 10 (3 in sections 8-9; `RUSTLE_SEED_TIE_GAP=3` gives the rule before). The user chose it
knowing row 2267 (`docs/PREREG_seed_gap_5_10_2026-12-09.md`): on the six planted sets the wider window finds 842 planted
isoforms against 838, with 125 false copies against 93 and isoform precision 0.702 against 0.783. Check on mouse + SIRV:
see the driver check of row 2268 (`docs/PREREG_one_read_cut025_2026-12-09.md`).

### 11. Default of 2026-12-10: window back to 3 ms (user decision)

User 2026-12-10: "10 is not useful". `RUSTLE_SEED_TIE_GAP` unset = 3 again. Every primary still seeds, whatever its
mapping quality or `ms` (`RUSTLE_SEED_MIN_MAPQ` unset = 0, row 2243); the window only decides which other alignments
of the same read seed too. Evidence against 10: row 2267 (no gain, more false copies) and the 12-sample comparison
page, where the 10 ms window gave from 53 fewer to 153 more correct transcripts than primary only (3 ms: 5 to 86
more on every sample), because the within-sample one-read score drops for the same chains (row 2276).
Driver check with every default of 2026-12-10 (job 4594871): mouse heart 13,066 / 21,613 (0.6045), SIRV 50 / 50;
mouse adrenal 14,324 / 23,576 (0.6076), SIRV 53 / 54 (the wrong chain is the old one). Driver tests 32 + 10 + 41 pass.
12-sample comparison page at 3 ms (round 6): default seeding against primary only gives 18 to 610 new loci and from 28 fewer to 97 more correct RefSeq transcripts per sample (10 ms: 53 fewer to 153 more), precision higher than at 10 ms on every sample. Still fewer on PPA_PR00251 (-28) and PAB_AG06213 (-9): the one-read step keeps fewer models under default seeding than under primary only on 11 of 12 samples (within-sample score, row 2276).

---

<!-- chapter 3: formerly docs/HAPLOTYPES.md -->

### 11b. Default of 2026-12-22: exact ties only (user decision, row 2584)

`RUSTLE_SEED_TIE_GAP` unset = 0: every primary seeds, and of a read with an exact `ms` tie every tied alignment
(`RUSTLE_SEED_TIE_GAP=3` gives the rule of section 11). Row 2584 compared the two through `all` and traced reads to the
individual's own genome on three individuals mapped to another genome (HG002 on CHM13, each orangutan cell line on the
other species): the alignments 1-3 `ms` under the best add 127 / 61 / 151 transcripts, real in 0.40 / 0.17 / 0.32 of the
ones the truth decides, where ordinary one- and two-read transcripts are real in 0.98-0.99. Planted sets: false copies
32 / 28 / 28 against 31 / 28 / 28, isoforms identical. Annotated family copies: OR6737 34 = 34, KB3781 28 = 28, HG002
22 = 22, A119b 120 against 119. Transcripts that rest on exact ties alone (layer `tied_only`) are real in 0.37-0.65 where
the truth decides; they stay, by the user's choice, and are the content of `PREFIX.copies.tied.gtf`. Runs made before
this date used 3.

### 11c. Opt-in: the known alleles of each copy (`RUSTLE_PANEL_PSV`, row 2604, 2026-12-22)

The reference carries one person's version of every copy, so another person's read of copy A can score best on the reference's copy
B. PSVs of the reference point to B as well (row 2601: 1,630 of 1,650 such reads have none against it). `RUSTLE_PANEL_PSV=1` compares
the read with the alleles of each copy seen at that copy's own position in a panel of haplotypes and moves the primary when another
copy explains it 99 times better; every stage then reads `PREFIX.panel_psv.bam`, and `PREFIX.panel_psv.tsv` lists the reads.

| reads, not tied | wrong primaries fixed | right primaries broken |
|---|---|---|
| simulated from four people outside the panel | 412 of 1,967 | 15 |
| real HG002, judged on HG002's own genome | 149 (136 at CCZ1B) | 3 |
| simulated from CHM13 itself | 9 | 5 of 36,204 |

It repairs about a fifth of the misplaced reads. The registered bar of 30 % FAILED, so it is not a default. Exact ties without a panel
difference stay ties. The table covers 1,458 human genes on CHM13 (`FASTA.panel_psv.tsv`; 1 = that file, or name another). To make one:

```
python3 tools/annot_expression.py alleles GENES.tsv GENOME.fa PANEL.txt OUT          # 12 haplotypes: about 40 min on 72 cores
python3 tools/panel_psv.py table GENES.tsv GENOME.fa GENOME.fa.panel_psv.tsv OUT.alleles.fa [...]
```

### 12. Standing answer: copies without a primary, and what a primary shows (rows 2516-2558, 2026-12-20)

This question returns often, so the argument, its tests and the wording are kept here. Samples: KB3781 (gorilla
fibroblast, the T2T individual), OR6737 (gorilla testis), A119b (human testis), HG002; numbers in that order where three
are given. Workspace folders `r2516_*`, `r2521_*`, `r2522_*`, `r2528_*`, `r2534_*`, `r2539_*`, `r2549_*`, `r2558_*` hold
PREREG.md and RESULT.md for each row.

**The two claims**

- A. Silent copies, pseudogenes and other paralogs can be found from places that only multi-mapped reads cover.
- B. Among tied multi-mapped reads the primary is a coin toss, so (B1) a copy can be transcribed without holding a
  primary, and (B2) a gene holding primaries is not thereby shown to be expressed.

**What is conceded**

- Among exact ties the primary is arbitrary: minimap2 orders equal scores by a hash of the read name (section 1).
- For a gene whose primaries are all tied with another locus, "has primaries" shows that the group of tied copies is
  expressed, not that this paralog is.

**What was tested**

| statement | test | result | row |
|---|---|---|---|
| the tie-break is a fair coin, read by read | gene pairs sharing >= 10 exactly tied reads: primaries on each side | both sides hold primaries in 0.971 / 0.977 / 0.993 of pairs; smaller side 0.488 / 0.460 / 0.465 of the primaries (CD99 X v Y 358 v 378, ZBED1 109 v 109) | 2558 |
| so a tied copy with reads and no primary is not expected (against B1) | pairs with every primary on one side; tied secondary records by what they lie on | 1 / 1 / 2 pairs, each a tag tie minimap2 resolves one way for every read (a spliced gene v its intronless copy); 0.992 / 0.824 / 0.952 of tied secondary records lie on bases that primaries cover | 2558, 2528 |
| places without primaries are not ties | places covered only by secondary alignments, by score difference | 13,096 / 13,216 / 10,024 places; tied (0-3 ms) 4 / 44 / 14, reaching 0 / 1 / 0 annotated genes; 0.92-0.96 are more than 200 ms below the read's best with about half of the read aligned | 2528 |
| reads do not originate at those places | the individual's own haplotypes (KB3781, HG002) | 4 of 9,221 and 0 of 3,569 judged places have >= 3 originating reads; no feature of the reads separates them (AUC 0.50-0.62) | 2534 |
| those places are not genes | repeat tracks on the aligned bases; RefSeq proteins, repeat-masked | interspersed repeat 0.848 / 0.800 / 0.848; protein hits at the rate of spans 1 Mb away (0.162 / 0.195 / 0.257 v 0.165 / 0.170 / 0.303) | 2539, 2549, 2549b |
| a transcribed copy would be found today | simulated transcription of every copy; `-p 0.001 -N 10000` v the sample setting | 99.76 % of reads traced to their origin, 357 of 357 and 49 of 49 unseen copies; the permissive setting adds records, never a copy | 2516, 2521, 2522 |
| "has primaries" over-calls few genes (B2) | genes with >= 3 primaries: primaries no other locus fits within 3 ms | >= 3 such primaries in 0.995 / 0.993 / 0.984 of genes; tied only 0.003 / 0.003 / 0.011 (CD99 X / Y, HSFY1 / 2, AMY1A, rRNA units), 0.89-0.96 of them with a tie partner that holds primaries | 2558 |
| the reads of an expressed gene mark its genomic copies but do not count them | places of the gene's other alignments (shared segment, Jaccard >= 0.10) v the `expansions` copies | exon-carrying copies reached 0.886 / 0.897 / 0.940, untranscribed ones 0.841 / 0.857 / 0.969 (post hoc; registered bars fail on intron-repeat copies); registered repeat on exon-carrying copies: reached 0.881 / 0.897 / 0.915, untranscribed 0.829 / 0.857 / 0.951 (hold); called places on a copy 0.17 / 0.16 / 0.37 (fails); number of places right for 0.55 / 0.54 / 0.73 of genes, dividing places into copies does not help (LRPAP1 10 loci, 10 places; TUBB8 7 copies, 27 places); on fresh genes the pooled reach fails (0.29-0.33, one gene with a repeat-borne exon holds 600+ loci), per gene every locus is reached in 0.80-0.85 of genes; places equal the loci for 0.43 / 0.43 / 0.29 of genes and overshoot the copy by a median 0.1-10 kb per side | 2562, 2562b, 2562c |

**What secondary alignments are good for**

They mark DNA homologous to a transcribed sequence: places reach 0.74 / 0.77 / 0.67 of annotated pseudogenes without
primaries (row 2528), and 10 / 39 / 15 places are full-length unannotated copies with an intact reading frame (an
elongin-A3 tandem array in the gorilla, processed copies of ribosomal protein genes in human; row 2549b). Whether such a
copy is a gene is decided on the DNA, and whether it is transcribed by primary alignments; the secondary alignments
show neither.

**Words to use**

- Individually expressed: >= 3 primaries that no other locus fits within 3 ms.
- Expressed as a group: primaries present, all tied with other paralogs; the paralog is not named.
- Place without primaries: homologous DNA; not a tie, not evidence of a gene, not evidence of transcription.
- Standing sentence: "The primary is a coin toss among ties, and ties are all accepted and reported per group. A coin
  toss gives every tied copy some primaries, so a locus with none is not a tie but a worse alignment, and by the
  individual's own haplotypes its reads do not come from there."

**Limits, and what would reopen this**

- Near-identical copies stay undecidable from the reference: within 50 ms the haplotype test judged 17 of 68 (KB3781) and
  4 of 232 (HG002) places. A truth that separates such copies would reopen the member-level question, not claim A.
- A tag tie that minimap2 resolves one way (spliced gene v intronless copy) is the one route to tied reads without a
  primary; it is 1-2 gene pairs per sample at >= 10 reads and inside the 4 / 44 / 14 tied places.
- Annotation is the truth for "gene"; two species, two tissues each; non-coding genes not tested by the protein row.
- Not a pipeline rule: the default (every primary seeds, plus secondaries within 3 ms; section 11) is unchanged.

**Rerun** (one node, minutes to an hour each; `-p 0.1` BAM and its score table)

```bash
X=bench/copies_truth
python3 $X/secondary_places.py run BAM BAM.as_table.tsv OUT --annot gorilla|human [--other OTHER.bam] [--dump 20]   # row 2528
python3 $X/origin_places.py OUT BAM REF.fa MAT.mmi PAT.mmi                                                          # row 2534
python3 $X/places_repeats.py OUT.places.tsv RMSK.bed SD.bed [SATELLITE.bed]                                         # row 2539
python3 $X/places_proteins.py blocks|repeats|proteins|mask|fasta|judge ...                                          # rows 2549, 2549b
python3 $X/tied_primaries.py run BAM BAM.as_table.tsv OUT --annot gorilla|human                                     # row 2558
```

## Introns or exons: which comparison each part uses (standing answer, row 2567, 2026-12-21)

Question: a transcript is an intron chain, so could parts that compare exons compare introns instead, and are both
views needed. Answer: both are needed, each where it already sits. No part gains from a swap.

| Part | What it compares | Where | Status of an intron version |
|---|---|---|---|
| Assembly; scoring against an annotation or another assembler | exact intron chain | `assemble`; `gffcompare` `=` / SQANTI classes | already introns |
| Locus (gene) formation | transcripts joined when they share an identical intron (chrom, donor, acceptor) | `collapse_loci_groups`, `src/family.rs`; then bridge regrouping | already introns (row 2127) |
| `copies`: read to locus | among overlapping loci, the one whose transcripts hold every intron of the read; then most exon bases | `pick_locus`, `tools/eq_classes.py`; `RUSTLE_LOCUS_BY_JUNCTIONS=0` = bases alone | already introns first (audit 2026-12-03) |
| `families`: edge between two loci | half of the exons of the locus with fewer exons match an exon of the other on one alignment record | `mcl_families --min-exon-share 0.5` (row 1593) | closed, four tests (below) |
| Single-exon transcripts, unspliced paralogs, shadow rule | exon overlap | `--polish-mono-shadow-ratio`; copies report with unspliced paralogs | no introns exist |
| Family scorer: copy to truth gene | most exon bases on the copy's strand, protein-coding first | `famtruth.map_copy`, `bench/denovo_eval` | tested in row 2567, bar not met (below) |

### Junctions for the family edge: the earlier tests

| Row | Test | Result |
|---|---|---|
| 926 (2026-09-20) | shipped edges split by shared junctions | >= 2 shared junctions 0.943 precise (50 of 53) against 0.888 without (158 of 178): right direction, small numbers; a flag at most |
| 1325 (2026-10-18) | exact structure test (alignment introns = junctions) on known families | GOLGA6L fails (2 of 18): copies split a long exon with short introns of their own, and indels of 18-252 bases come out of the aligner as introns. `--intron-chain carried` (extras allowed) repairs it; opt-in |
| 2036 (2026-12-01) | shared junctions as a score between loci already linked by exons, family against older relative | AUC 0.52 / 0.70 / 0.70 (A119b, HG002, WTC11), never above sequence identity |
| 2280 (2026-12-10) | share of a locus's junctions carried to its nearest locus, recent copy against older relative | AUC 0.965 / 0.994, but a fixed cut keeps only 0.795 of multi-copy loci on HG002, and it adds nothing to plain similarity |

An intron-share edge also cannot reach a paralog with one exon (retrocopies, processed pseudogenes, single-exon genes).

### Row 2567: the scorer's copy to gene mapping by introns

Arm: the truth gene that shares the most exact annotated introns with the copy (protein-coding first, as today); a
copy without a shared intron, and a tie, fall back to exon bases. Cached runs of row 2408 at the asm10 default; nothing
rerun. Bar written before the run: a candidate when precision or recall moves by >= 0.01 on two of three samples.

| Sample | Spliced copies that change gene | Precision / recall, exon bases | Introns first | Spliced copies without an exact annotated intron | Single-exon copies |
|---|---|---|---|---|---|
| A119b (CHM13 CAT) | 22 of 2,789 | 0.915 / 0.715 | 0.918 / 0.715 (130 false pairs for 134) | 1,519 (551 get a gene by exon bases) | 886 |
| WTC11 r2 (CHM13 CAT) | 5 of 471 | 0.788 / 0.419 | 0.800 / 0.425 (27 false pairs for 29) | 195 (36) | 334 |
| Mouse testis (GENCODE vM27) | 0 of 1,225 | 0.909 / 0.381 | identical | 612 (337) | 55 |

Bar not met (one sample of three, on two pairs); the exon-base mapping stays. The changed copies are mostly lncRNA or
pseudogene models overlapping another gene (`*.changes.tsv`). About half of the spliced family copies share no exact
intron with any annotated gene, and 4 % (mouse) to 41 % (WTC11) of the copies have one exon: with introns alone they would
have no gene.

Not checked: gorilla and HG002 (their truth files load through other functions); the four family-edge rows were not
repeated at the asm10 default.

```bash
cd bench/denovo_eval; source $W/r1662_edgemiss/env.sh; R=$W/r2567_intron_gene_map; P=$W/r2408_family_level/A119b/A10/x
python3 $R/imap.py --selftest
python3 $R/imap.py $R/chm13.exons.gff3 --wide-level eutheria --gtf $P.families.gtf $P.fam.copies.tsv   # row 2567; STAT lines on stderr
```

## The family graph (stage `graph`)

- **DEFAULT, last step of `all` (register row 2569, user 2026-12-21; `RUSTLE_GRAPH=0` = off, `=1` = required).** Needs
  seqwish and vg on PATH (pixi environment `graph`); without them `all` notes the skip and ends normally. One variation
  graph per family with copies, assembled transcripts, both haplotypes (from `PREFIX.hap.vcf`) and, after the opt-in stage
  `placed`, the placed sequences as paths; every stage's result joined onto it in `PREFIX.graph/FAMILY/` (`paths.tsv`,
  `reads.tsv.gz`, `family.gfa`, `family.sites.tsv`) and `PREFIX.graph/aggregate.tsv`. Nothing is computed again and no
  product of the run changes. Cost since 2026-12-21 (families side by side, `RUSTLE_GRAPH_JOBS` = workers, unset =
  every thread up to 8, a quarter of the threads above 32): A119b ~2 min, HG002 ~1 min on 72 cores; A119b 3 min on 8 cores,
  5 min on 4 (one family at a time: 18 / 6 min on 72 cores). On a laptop the memory limit is stage `flag`, not the graphs:
  `all` on 0.4-0.6 GB BAMs at 8 threads peaked at 25-27 GB, 13-14 with `--no-flag`, 15-17 with `--low-mem`, 7-10 with
  `--low-mem --no-flag`; `all` warns below 32 GB (20 with `--low-mem`) while flag is on. A family above 200 copies or a tool
  call over `RUSTLE_GRAPH_TIMEOUT` (600 s) keeps its tables in genome coordinates (`linear`).
- **The joins (one column per stage table, 2026-12-21; a missing or older table leaves its column `.`).** Copy rows carry:
  the copies stage's PSV / EM / array labels, `missing` (fired verdicts) and `missing_status` (the flag rows however they
  fired), `psv_clusters` (opt-in `--psv-clusters`, status counts), `candidates` (opt-in stage `candidates`, flagged/total
  by `nearest_locus`), `editing` (editing sites), `pseudogene` (places by expressed/silent), `relatives` (links),
  `sibling` (sibling transcripts), `repeat` (1), `eq_group` / `eq_em` (stage `eqclasses`), `isoform_use_p` /
  `isoform_use_call` and `hap_junction_calls` (stage `haplotypes`), `hom` (opt-in `RUSTLE_HAP_HOM`, filter counts),
  `psi_differs` (stage `psi` after `exonmap`) and `exonmap` (core/accessory/private column counts). Transcript rows carry
  `guided` (`dropped` when the `--guide` pass left them out). Read rows add `class` (stage `copies` read classes) and
  `em_share` (opt-in `RUSTLE_COPIES_SHARES=1`, the EM share at the primary copy). `aggregate.tsv` carries the family's
  `sd_context` (stage `sdcontext`). The support tier's `copies.layers.tsv` is a run-level summary and joins nothing per path.

## Haplotypes per gene, and comparing samples on them

### Current state (2026-12-10, register rows 2212-2215 and 2330-2332)

- **Stage `haplotypes`** is a default side product of `all` (user 2026-12-08; `RUSTLE_HAPLOTYPES=0` = off). It splits the
  reads of every gene outside the families into the gene's two haplotypes, without an annotation and without a
  variant caller, and tests isoform use and junction use between them.
- **Linkage rule since 2026-12-08 (user, row 2215):** a site joins a gene's haplotypes only when at least 0.8 of the
  reads linking it agree (`HAP_LINK_SHARE` unset = 0.8; `=0` = the rule before). Rows 2213 and 2214 were measured
  with the rule before; the numbers under "Evidence" say which rule each one comes from.
- **Phased variants and transcripts per haplotype (rows 2330-2332; DEFAULT with `--fasta`, user 2026-12-10;
  `RUSTLE_HAP_PHASED=0` = off; section 4):** the stage also writes a phased VCF, the callable regions and a transcript
  per haplotype (GTF + sequences). `PASS` sites are real heterozygous substitutions of the individual in 0.98-0.99 of
  the cases (six individuals of six species, judged on their own two assemblies), on the wrong haplotype in 0-16 of
  31,000-51,000, and hold 0.68-0.83 of the heterozygous substitutions in the callable regions. Substitutions only.
  The stage's five other products are unchanged by it.
- **One-copy regions (row 2574; OPT-IN `RUSTLE_HAP_ONECOPY=BED`):** a BED of the regions with one copy in this individual
  (chrX and chrY of a male outside the pseudoautosomal regions; CHM13 v2.0: `chrX 2394410 153925834`, `chrY 2458320 62122809`).
  A site that would be `PASS` or `lone` there gets FILTER `onecopy`: two groups of reads there are not two alleles. Nothing
  else changes (rows outside the regions are identical). On three male samples this removes 4 / 0 / 42 phased and 15 / 8 / 106
  unlinked claims (HG002, HG03050, A119b testis). The sites are not copy differences (the changed base is at another place of
  the genome for 16 of 175, 10 for a random base); in testis 101 of 148 are A>G / T>C, RNA editing in blocks the editing rule
  does not name. Y ampliconic genes stay without sites: their reads have mapping quality 0 and the stage needs 20 uniquely
  placed reads. The Python script has no such rule (refused with `HAP_DUMP`, `HAP_INDELS=1`, `RUSTLE_HAP_COLLECT_PYTHON=1`).
- **Unlinked sites as a second tier (row 2574, no switch):** FILTER `lone` = heterozygous, not phased. Real in 0.85-0.93 of
  cases on five held-out samples (HG002 0.854, gorilla 0.923, orangutans 0.884 / 0.910, bonobo 0.929) and 0.901 on HG03050,
  where counting them lifts recall from 0.693 to 0.795 at 0.971 pooled precision. Name the one-copy regions first on a male.
- **Sensitive settings (row 2577; OPT-IN `RUSTLE_HAP_SENSITIVE=1`):** a site needs its changed base on >= 4 reads (default 5)
  and on 0.15-0.85 of the covering reads (0.2-0.8), and a `third` block that is clean (no PASS site of the gene inside its span,
  every site pure, changed base on 0.3-0.7 of its reads, not all A>G) is `PASS`. Phased recall / precision, default -> sensitive:
  HG03050 0.694 / 0.981 -> 0.762 / 0.975, HG002 0.725 / 0.985 -> 0.782 / 0.976, gorilla 0.824 / 0.992 -> 0.863 / 0.986,
  Sumatran orangutan 0.829 / 0.992 -> 0.862 / 0.991, bonobo 0.683 / 0.983 -> 0.745 / 0.975, Bornean orangutan 0.750 / 0.988 ->
  0.811 / 0.984. Not a default: the pre-registered bars failed (the added sites are real in 0.83-0.92 of cases, bar 0.85 in 4 of 5;
  the clean `third` blocks 0.84-0.96, bar 0.93 in 4 of 5). Of the true sites the default misses, 0.56 have the rarer allele on
  1-4 reads and 0.18 show one allele only in the reads: those stay out of reach.
- **Read cap (row 2577; OPT-IN `RUSTLE_HAP_CAP=20000`, default 2000):** a gene with more records than the cap has its reads sampled
  down, which costs the thinly covered sites of deep genes. At 20,000 the phased recall rises on all six samples (HG03050 0.694 ->
  0.708, HG002 0.725 -> 0.763, gorilla 0.824 -> 0.831, Sumatran orangutan 0.829 -> 0.834, bonobo 0.683 -> 0.704, Bornean orangutan
  0.750 -> 0.758), precision falls by 0.002 at most, the added sites are real in 0.93-0.99 of cases; all three pre-registered bars
  hold. The report takes 49 s instead of 46 s on HG03050. With the sensitive settings as well: recall 0.76-0.87, precision 0.974-0.991.
  Judged inside the default run's callable regions only: the 4,000-28,000 extra rows a run writes outside them are not judged.
  Not helped by this: reads that overlap another gene (a rule that keeps reads whose intron spans the other gene lost recall, closed).
- **Homozygous rows (row 2424; OPT-IN `RUSTLE_HAP_HOM=1`, user 2026-12-14; needs `--fasta` and the family loci):**
  `utilities hom-rows` writes `PREFIX.hom.tsv` (substitutions on >= 0.9 of >= 10 primary bases in genes outside the families;
  FILTER `diverged` when the carrying reads' median `de` is >= 0.015, else `PASS`) and `PREFIX.hom.callable.bed`. Reads
  of another individual on this genome: `PASS` 0.995-0.996 real, recall 0.96-0.97; on the library's own genome the 9-19
  `PASS` rows per callable Mb are mostly heterozygous sites expressing one allele. Substitutions only; no other product changes.
- **Stage `hapcompare`** (by name only, not part of `all`) compares two samples on merged gene models.
- **Not part of the thesis objectives** (families-missing are about multi-copy families; this is about single-copy genes). The
  user wants it kept for later comparisons between tissues and species.
- Code: `bam_tables hap-report` (src/hap_report.rs; the driver calls it directly since 2026-12-19), `tools/hap_phase.py` (its switches and fallback), `tools/hap_compare.py`, `bench/copies_families/hap_truth.py` (judging
  against the parents' assemblies), driver functions `stage_haplotypes`,
  `all_haplotypes`, `stage_hapcompare` in `tools/rustle_pipeline.sh`; tests
  `haplotypes_reads_the_final_assembly_and_the_family_loci` and `hapcompare_reads_both_samples_on_merged_models` in
  `tests/pipeline_driver_dispatch.rs`; both scripts have `--selftest`.
- Study files (pre-registration, result, amendments): `PREREG_haplotype_isoforms_2026-12-08.md` (row 2212, the first
  design, failed), `PREREG_haplotype_phase_2026-12-08.md` (2213), `PREREG_haplotype_compare_2026-12-08.md` (2214),
  `PREREG_haplotype_followup_2026-12-08.md` (2215), `PREREG_phased_variants_2026-12-10.md` (2330),
  `PREREG_phased_blocks_2026-12-10.md` (2331), `PREREG_phased_dense_2026-12-10.md` (2332).

### 1. What the stage does

Input: the assembly (`PREFIX.final.gtf`, else `PREFIX.gtf`), the BAM, and `PREFIX.fam.loci.tsv` when the families ran.
The BAM must have `=` / `X` in its CIGARs (`minimap2 --eqx`); the stage refuses a BAM with `M`.

Per gene (a gene = the span of its transcripts; genes overlapping a family locus are left out; reads overlapping
another gene are left out):

1. **Reads.** Primary records with mapping quality >= 20. Genes with fewer than 20 such reads are skipped. Above about
   2,000 reads a fixed subset is taken (by a hash of the read name, so a rerun takes the same reads).
2. **Sites.** A position is a site when at least 5 reads carry the same substitution there, at least 12 reads cover
   it, and the substitution is on 0.2-0.8 of the covering reads. Insertions and deletions are not used.
3. **Links.** Two sites are linked by every read that covers both: +1 when the read carries the changed base at both
   or at neither, -1 otherwise.
4. **Phasing.** The deepest site starts haplotype 0. The site with the largest link score to the sites already placed
   joins next, on the side the score says, as long as the score is at least 3 **and at least 0.8 of its linking reads
   agree** (the second condition is the rule of 2026-12-08). Sites that never reach this stay out.
5. **Reads.** A read goes to the haplotype its phased sites vote for; a read with no phased site, or a tied vote,
   stays unassigned.
6. **Tests**, only where both haplotypes have at least 5 reads. Isoform use: chi-square on the reads per intron chain
   by haplotype, call at Bonferroni 0.05. Junction use: per intron, the reads using it of those spanning it, by
   haplotype, Fisher exact test, Benjamini-Hochberg, call at q < 0.05 and a difference in usage >= 0.3 (the test of
   longcallR, through `bench/asj_copies/asj_copies.py`).

The haplotype numbers 0 and 1 are per gene. They say nothing across genes and nothing about which parent is which.

#### Products

| file | content |
|---|---|
| `PREFIX.hap.reads.tsv.gz` | gene, read, haplotype (0 / 1); only assigned reads |
| `PREFIX.hap.genes.tsv` | gene, chrom, reads, haplotype0_reads, haplotype1_reads, phased_sites, isoform_use_p, isoform_use_call |
| `PREFIX.hap.junctions.tsv` | gene, chrom, intron_start, intron_end, used0, spanning0, used1, spanning1, p, q, difference, call |
| `PREFIX.hap.sites.tsv` | gene, chrom, position, changed_base, haplotype_of_changed_base (what `hapcompare same` matches on) |
| `PREFIX.hap.usage.tsv` | per intron on >= 3 reads: used, spanning, and the same per haplotype (what the differential test reads) |
| `PREFIX.hap.log` | one summary line |

#### Running it

```bash
bash tools/rustle_pipeline.sh haplotypes --bam reads.bam --fasta genome.fa --out PREFIX --bin ~/rustle_target/release --threads 72
```

Needs pysam, scipy and numpy in `RUSTLE_PYTHON`; without them `all` skips the stage and says so. Time: 308 s at 72
threads on gorilla KB3781 (5 M reads in genes). Inside `all` the stage reruns only when its tables are older than the
assembly or the family loci, so **a run made before 2026-12-08 keeps tables of the rule before until
`PREFIX.hap.genes.tsv` is removed.**

Switches read by `hap_phase.py` only (none of them is a pipeline default other than as stated): `HAP_LINK` (link score,
3), `HAP_LINK_SHARE` (0.8), `HAP_DUMP=1` (with `collect`: per read its vote at each phased site, the input of `sitecheck`), `HAP_INDELS=1`
(opt-in, register row 2407; needs the genome): insertions and deletions linked to a gene's haplotypes are added to
`PREFIX.hap.vcf` as `PASS` rows with INFO `INDEL`, phased in the gene's phase set (0.96-0.98 real on five individuals,
3-6 per 100 `PASS` substitutions), and `PREFIX.hap.fa` carries them inside the transcripts' exons (`PREFIX.hap.gtf`: attribute
`linked_indels`, reference coordinates). They come from the stage's own read pass (`bam_tables hap-collect --indels`,
register row 2412: no measurable cost); without the switch no product changes.

### 2. Evidence

Truth = the reads aligned to the maternal and to the paternal assembly of the same individual; the parent with fewer
differences wins; a read with equal differences has no truth. Samples: human HG002 (chr16-19) and gorilla KB3781
(autosomes). Neither was used to design the site rules of step 2; the linkage rule of step 4 was chosen on them.

| measure | HG002, rule before | HG002, rule now | KB3781, rule before | KB3781, rule now |
|---|---|---|---|---|
| reads on the right parent (of assigned reads with truth) | 0.993 | 0.995 | 0.998 | 0.999 |
| genes whose two haplotypes land on opposite parents | 1,213 of 1,243 (0.976) | 1,200 of 1,239 (0.969) | 6,799 of 6,859 (0.991) | 6,781 of 6,861 (0.988) |
| genes with both parents in the truth that get two haplotypes | 1,262 of 1,464 (0.862) | 1,266 of 1,464 (0.865) | 6,856 of 7,682 (0.892) | 6,862 of 7,682 (0.893) |
| reads assigned | 457,081 of 1,088,620 | 456,459 | 2,815,790 of 4,638,023 | 2,816,855 |
| isoform-use calls confirmed by the truth | 39 of 42 | 38 of 40 | 191 of 197 | 189 of 191 |
| junction calls confirmed by the truth | 43 of 45 | 41 of 43 | 358 of 400 | 352 of 385 |
| phased sites on the wrong side | 348 of 6,343 (0.055) | 3 of 5,010 | 421 of 38,407 (0.011) | 5 of 35,849 |

Rows 2213 (rule before) and 2215 (both rules, same reads and truth).

- **Why the rule changed (row 2215).** Between the three WTC11 replicates, 260 of 6,854 genes with two or more shared
  sites had a site phased opposite ways. These were single or scattered sites, hardly ever a block (0, 5 and 2 genes
  per pair), and the third replicate sided with either replicate equally, so no replicate was at fault (row 2214,
  amendment 1). A higher link score did not remove them (score >= 6: 0.032; >= 10: 0.025, against 0.038). The share of
  agreeing reads did: 0 of 6,326.
- **What the wrong sites cost before.** A wrong site moved a median of 4 reads (HG002) and 2 reads (KB3781), together
  0.37 % and 0.09 % of the assigned reads. The gain of the new rule is therefore small in reads and large in the site
  table that samples are matched on.
- **Costs of the new rule.** Slightly fewer genes with opposite parents (0.976 -> 0.969, 0.991 -> 0.988) and 2 + 6
  fewer confirmed junction calls.
- **Limit.** The rule was chosen among three arms on HG002, KB3781 and WTC11 themselves. No third sample with parents'
  assemblies exists here, so it has not been judged on a sample outside them. The ENCODE run below used it and all
  shared sites agreed there (1,558 of 1,558; 924 of 924), which is agreement, not truth.
- **Read level (row 2213, amendment 2, rule before).** Of the reads the truth can decide, 0.841 (HG002) and 0.914
  (KB3781) get a haplotype, and 0.993 / 0.998 of those are right.
- **The first design failed (row 2212):** clustering the reads of each isoform separately ties cluster and isoform by
  construction; purity 0.800. Phasing per gene across isoforms (row 2213) replaced it.

### 3. Comparing two samples: stage `hapcompare`

```bash
RUSTLE_HAPCOMPARE_WITH=PREFIX_B,BAM_B RUSTLE_HAPCOMPARE_MODE=same \
bash tools/rustle_pipeline.sh hapcompare --bam BAM_A --fasta genome.fa --out PREFIX_A --bin ~/rustle_target/release --threads 36
```

`PREFIX_B` must be an existing run (`PREFIX_B.final.gtf` or `.gtf`). Both samples are read again on **merged gene
models** (the genes of both assemblies, overlapping spans joined, strand ignored; family loci of either sample left
out), because gene ids are per assembly. Products: `PREFIX_A.hapcompare.tsv`, `.log`, `.models.gtf`, `.A.hap.*`, `.B.hap.*`.

- `RUSTLE_HAPCOMPARE_MODE=same` (one individual): the haplotypes of a gene are matched between the samples by their
  shared phased sites (same position and base); the table has the usage per haplotype per sample in one numbering.
- `RUSTLE_HAPCOMPARE_MODE=across` (default; two individuals): haplotypes are not matched; per junction, whether it is
  allele-specific in each sample, and the differential test.
- **Differential test:** Fisher exact on (using, spanning but not using) between the samples, junctions with >= 10
  spanning reads in both, Benjamini-Hochberg, call at q < 0.05 and a difference >= 0.3.

Quick validation (about 6 minutes at 36 threads): two WTC11 replicates in `same` mode. Expect `M1 matched` near 0.98
and `D1 differential pooled` at or near 0 (measured: 0.980 and 0 of 127,351, rule before).

For more than two samples the stage is the wrong tool: a junction's gene differs from pair to pair. Use
`hap_compare.py models` on all assemblies once, `hap_phase.py report MODELS.gtf BAM PREFIX THREADS FAM1,FAM2,... --extra`
per sample, then `hap_compare.py same | across | follow` on the prefixes (this is what the ENCODE run did).

#### What the comparisons showed

| comparison | result | row |
|---|---|---|
| WTC11 replicates (same individual, same cells) | haplotypes matched in 0.983-0.986 of genes; the differential test calls at most 21 of 82,344 (0.026 %); a junction call repeats in 0.79-0.98 of the cases the other replicate can test | 2214, rule before |
| gorilla testis OR6737 v fibroblast KB3781 | 1.4-1.7 % of junctions differ; **tissue and animal confounded** | 2214, rule before |
| ENCODE, lung v right atrium within a donor (two donors) | 1.8 % and 1.6 % of junctions differ | 2215 |
| ENCODE, donor v donor within a tissue | 1.6 % (lung) and 1.2 % (atrium) | 2215 |
| ENCODE, calls testable in all four pairs (1,330) | 238 follow the tissue, 149 the individual, 942 neither; by size of the difference 382 / 251 / 697 | 2215 |
| ENCODE, allele-specific calls | 0.71-0.96 repeat in the same donor's other tissue; 9 per tissue are shared between the donors | 2215 |
| ENCODE, haplotypes matched across a donor's tissues | 0.922 and 0.943 (unmatched genes share no site; shared sites all agree) | 2215 |
| human testis A119b v chimpanzee testis | 0.95 of human junctions placed on the chimpanzee genome, 0.41 of those used there; 6.0 % of shared junctions differ; **species and individual confounded** | 2215, rule before |
| allele-specific calls across species | 3 of 94 testable are allele-specific in both | 2215 |

How to read these, and how not to:

- A differential call between two samples is not sampling noise: the same test at the same depths calls nothing
  between replicates. It says nothing about the cause.
- **The tissue effect is not much larger than the individual effect** (lung against atrium, two donors; I predicted five
  to one and found 1.6 to 1). A pair of samples that differs in tissue AND individual, like the gorilla pair or any
  ape testis against its cell line, cannot be read as a tissue effect.
- "Individual" in the ENCODE result includes genotype, age, sex and everything that differs between the two donors'
  libraries (donor B has a third of the reads). 149 is an upper bound on what genotype explains.
- Most calls (942 of 1,330) are called in one pair only or mixed. With two donors and two tissues they cannot be attributed.
- Between species, placement uses two 200 bp windows at the intron ends (`minimap2 -c -x asm20 -s 40`; the preset's
  own score floor of 200 drops every imperfect window). How much of the 6 % is placement error was not measured.

### 4. Phased variants and transcripts per haplotype (default with `--fasta`, rows 2330-2332)

```bash
bash tools/rustle_pipeline.sh haplotypes --bam reads.bam --fasta genome.fa --out PREFIX --bin ~/rustle_target/release --threads 72
```

Default since 2026-12-10 (user) whenever `--fasta` is given, in the stage by name and inside `all` (`all` reruns the
stage on an older run that has no `PREFIX.hap.vcf`). `RUSTLE_HAP_PHASED=0` = none of the files below. The driver passes
the genome to `hap_phase.py report` as `HAP_FASTA`; the five products of section 1 are byte-identical either way.

| file | content |
|---|---|
| `PREFIX.hap.vcf` | every phased substitution. `GT` phased within a block (`PS` = the block's first site; left allele = haplotype 0 of the block), `AD` reads with the reference / changed base, `HC` the same per haplotype of the block, INFO `GENE`, `BS` (sites in the block), `HAP` (the block is the gene's two haplotypes of `PREFIX.hap.reads.tsv.gz`) |
| `PREFIX.hap.callable.bed` | per gene, where at least 12 used reads cover. Outside it the VCF says nothing; inside it a missing site means no heterozygous substitution was seen (see recall below) |
| `PREFIX.hap.transcripts.tsv` | per multi-exon transcript of a gene with two haplotypes: reads with exactly its intron chain, by haplotype |
| `PREFIX.hap.gtf`, `PREFIX.hap.fa` | a transcript per haplotype (`TID.h0`, `TID.h1`) that has at least 2 such reads, in genes whose own block is `PASS`; the sequence is the reference with that haplotype's bases at the block's sites |

**Blocks.** The gene's haplotypes are grown from its deepest site (section 1, step 4). Sites that do not link to that
block are grown into further blocks by the same rule; each block of two or more sites is its own phase set. Haplotype
0 of one block and haplotype 0 of another are unrelated.

**FILTER** (the first that applies):

| value | meaning | heterozygous in the individual's assemblies |
|---|---|---|
| `editing` | every site of the block, or the single site, is A>G on the transcript strand: edited against unedited reads | 0.07-0.26 |
| `dense` | a block of 5 or more sites at 10 or more per kb of covered sequence: a second sequence at the place (another copy of the gene, reads of another sample) | 0.37-0.68; 0.03 in the contaminated library |
| `third` | a further block inside the span of an earlier block: a third group of reads at one place | 0.58-0.91 (highest on the bonobo and the Bornean orangutan: the flag costs real sites there) |
| `lone` | a site that links to no other site; not phased (`GT 0/1`) | 0.84-0.93 |
| `PASS` | a block of two or more linked sites, none of the above | **0.98-0.99** |

#### Evidence

Truth: one window per gene aligned to the two assemblies of the same individual (`hap_truth.py`; maternal / paternal,
or primary / alternate). A site is judged where both assemblies cover it. Autosomes.

| individual | role | `PASS` sites heterozygous | on the wrong haplotype of their block | heterozygous substitutions in callable regions found as `PASS` (in the VCF, not `editing`) | the two sequences of a transcript nearer to different assemblies |
|---|---|---|---|---|---|
| Sumatran orangutan AG06213 | fresh for every rule (row 2332) | 43,151 of 43,481 = 0.992 | 0 of 43,146 | 0.829 (0.881) | 0.998 |
| bonobo PR00251 | fresh for every rule (row 2332) | 47,831 of 48,649 = 0.983 | 2 of 47,764 | 0.683 (0.861) | 0.996 |
| HG002, chr1-15 | fresh for blocks / `editing` / `third` (row 2331: 0.982), `dense` cut read off it | 31,775 of 32,190 = 0.987 | 2 of 31,739 | 0.731 (0.860) | 0.995 |
| gorilla KB3781 | seen | 35,458 of 35,753 = 0.992 | 0 of 35,446 | 0.824 (0.883) | 0.998 |
| Bornean orangutan AG05252 | fresh for row 2331 (0.974), `dense` cut read off it | 51,416 of 52,021 = 0.988 | 16 of 51,398 | 0.750 (0.864) | 0.996 |
| chimpanzee AG18354 | **library holds orangutan reads** | 19,063 of 20,544 = 0.928 | 5 of 19,036 | 0.700 (0.849) | 0.984 |

- Control: HG002 has one X. Outside the pseudoautosomal regions chrX carries 15.5 `PASS` sites per callable Mb against
  440 on chr1-15 (0.035 x). Before the flags (row 2330) 35 of the 63 sites there were in the X copy of one X / Y gene
  pair (reads of the Y copy).
- What the remaining false `PASS` sites are: editing sites inside a block that also has real sites, reads of a second
  copy below the `dense` cut, and real differences that the assemblies write another way (16-28 % of the "false"
  sites of the five clean libraries sit within 5 bp of a place where the two assemblies differ).
- What is missed (HG002 chr16-22, 10,872 heterozygous substitutions in callable regions): changed base on fewer than
  5 reads 1,007; changed base outside 0.2-0.8 of the reads 415 (one allele expressed far more); a site that links to
  nothing 558 (written as `lone`). The site rules of section 1 were not changed.
- The first form (row 2330: one block per gene, no flags) failed its bars: 0.974 true, 0.49-0.53 found on HG002.

#### How to read it, and how not to

- **Substitutions only.** No insertions or deletions, and no homozygous differences from the reference: the sequences
  of `PREFIX.hap.fa` are not the individual's transcripts, they are the reference with the phased bases.
- A transcript per haplotype says: at least 2 reads of that haplotype have exactly this intron chain. It is not a
  test; the tests are the isoform-use and junction calls of section 1.
- **The calls of section 1 in a gene whose own block is not `PASS` are not allele-specific calls.** On HG002, 39 of 293
  junction calls sit in genes whose own block is `editing` or `dense` (edited against unedited reads, or two copies),
  and 45 in genes that rest on one unlinked site. The VCF shows it: the sites with `HAP`, or the gene's single site.
  No column in the default tables says so yet.
- **A library with a large `dense` share is contaminated.** `dense` holds 0.32 of the block sites of
  `PTR_AG18354_lcl` against 0.03-0.06 in the five other libraries; the reads behind them fit the Bornean orangutan
  genome (0.31 differences per 100 bp; 2.62 on the chimpanzee's own). The flag takes most of those sites, not all.
- A truly hypervariable gene (HLA) is flagged `dense` too.
- **Row 2335 (`PREREG_phased_foreign_2026-12-10.md`):** the stage log warns when `dense` holds >= 0.15 of the block
  sites (prints for the chimpanzee library only). Opt-in `HAP_MAX_SUBS=0.01` leaves out reads with more substitutions
  than that share of their aligned bases: chimpanzee `PASS` 0.928 -> 0.967 (bar 0.98 FAILS), clean libraries
  unharmed (orangutan 0.992 -> 0.996, HG002 0.985 -> 0.988, under 0.01 of the reads lost). A contaminated library
  does not reach the level of a clean one. Accurate reads only. The 657 false sites left sit in 125 genes and their
  reads fit no ape genome (about 1 % from each): not foreign reads any more. The other chimpanzee library `PTR_mm`
  has a `dense` share of 0.025 (no warning; no truth for that individual).

### 5. Data

| sample | BAM (workspace `reads/`) | used for |
|---|---|---|
| HG002 | `HSA/HG002_kinnex.t2t.bam` (chr16-19) | truth, parents `r1776_hg002_room/{mat,pat}.mmi` |
| gorilla KB3781 fibroblast | `GGO/GGO_KB3781_fib_mm.bam` | truth, parents `copies_contested/haps/KB3781.{mat,pat}.mmi`; comparison |
| gorilla OR6737 testis | `GGO/GGO_mm.bam` | comparison |
| WTC11 r1, r2, r3 | `HSA/WTC11_r{1,2,3}_mm.bam` | replicate control |
| A119b testis, chimpanzee testis | `HSA/A119b.t2t.bam`, `PTR/PTR_mm.bam` | between species |
| ENCODE donor ENCDO856ZOJ lung / right atrium | `HSA/ENC_a1.bam` (ENCSR261GOA, ENCFF552NVU), `HSA/ENC_a2.bam` (ENCSR553SVP, ENCFF899MTI) | tissue v individual |
| ENCODE donor ENCDO520EJG lung / right atrium | `HSA/ENC_b1.bam` (ENCSR986WKB, ENCFF341BSQ), `HSA/ENC_b2.bam` (ENCSR435UUS, ENCFF242WRZ) | tissue v individual |

ENCODE files: PacBio Sequel II long-read RNA, downloaded 2026-12-08 from encodeproject.org, checksums verified
(`r2215_haplotype_followup/encode/dl/md5.txt`), mapped to CHM13 with the flags of `genomes/map_reads.sbatch`; reads are
oriented (GT-AG on the read strand 0.97-0.99). Run directories: `r2212_haplotype_isoforms`, `r2213_haplotype_phase`,
`r2214_haplotype_compare`, `r2215_haplotype_followup` (and `/encode`).

Rows 2330-2332: run directories `r2330_phased_variants`, `r2331_phased_blocks` (`foreign/` = the species check),
`r2332_phased_dense`; ape gene models and family loci from `r2054_ape_t2t_individuals`; assemblies
`genomes/TAG/haps/`, `r1776_hg002_room`, `copies_contested/haps`.

### 6. Open

- A column in `PREFIX.hap.genes.tsv` / `.junctions.tsv` for the class of the gene's own block (needs the genome).
- Insertions, deletions and homozygous differences in the VCF and the sequences.
- How much of `PTR_AG18354_lcl` is orangutan, and whether the `dense` blocks of the other libraries are foreign reads.

- The 0.8 rule on a sample outside HG002, KB3781 and WTC11 (only replicate agreement is possible; no third truth sample).
- Whether the junctions that follow the individual sit near a heterozygous site of that donor (genotype against batch).
- A second donor pair or tissue pair.
- Placement error of the cross-species comparison.
- X and Y were not judged against the truth.
- `hapcompare` for more than two samples (today by hand, see section 3).
- A whole `all` run with the stage inside was not repeated after the rule change; the stage itself was run end to end.

---

<!-- chapter 4: formerly docs/PERFORMANCE.md -->

## Pipeline performance: where the time goes and the switches that change it

Living document (started 2026-11-02). Every number here was measured on Fritz (Intel Xeon Platinum 8360Y, 72 cores, `singlenode`)
on A119b (human testis, CHM13) unless stated. Switches marked **identical** were checked to leave every product byte-identical.

### Where the time goes

Current (`all` on A119b, 72 threads, `audit/e2e0`, 2026-11-09; censat exclusion and SD damping on):

| stage | A119b wall | what dominates |
|---|---|---|
| assemble | 595 s | BAM inflate and record decoding (audit round 48: /anvme gives ~1 GB/s in total, a warm cache saves only ~25 s of a 200 s pass) |
| families | 465 s -> **385 s** (audit 22: minimap2 `-K 4G`, one query batch, identical) | all-vs-all minimap2 over locus spans: the index build (~90 s on ~3 threads) and the last batch's tail leave the node idle |
| assign | 549 s | the last region, `~xchrom~MCL13` (150 copies): read-star 123 s of its 150 s |
| index | 124 s, once per genome | minimap2 `-d`; shared next to the FASTA |
| flag scan | 283-314 s, peak 16.6 GB | BAM sweeps. Audit rounds 17-20: before them the old scan ran over 5 h on chr13 alone and hit the job limit |
| flag align + verdict | 41 s, peak 41 GB | the 12.3 GB splice index in memory |
| **`all` end to end, from scratch** | **1,328 s (22 min)**, `audit/e2e2` (1,572 s in e2e1, before the background flag scan of audit 39). The scan runs under families and assign only when assemble runs in the same call: a resumed run that skips assemble, or `--low-mem`, scans after assign (about +290 s) | assemble 397 (as_table cached; +~190 s once per new BAM), families 372, assign 475, index 0 (shared), flag 327. Every product identical to e2e0. Gorilla KB3781 with no extra env: 756 s |
| `all --low-mem` (gorilla KB3781) | 1,549 s, node peak 43.7 GB in families (audit 40); with the caps of audits 43 and 45 families ~25 GB node, flag align 24.9 GB RSS | the split index changes 7 of 16,467 flag rows, no verdict class; every other product identical. Families' minimap2 memory scales with threads (gorilla 38 GB at 72, 18 GB at 16, 14 GB at 8; `-K` 4G vs 500M changes it by 2 GB; PAF identical in all, audit 43), so since audit 43 `--low-mem` runs families on at most 16 threads (127 -> 219 s on gorilla), and since audit 45 flag's align too (43.6 -> 25.4 GB, 171 -> 203 s) |

History (2026-11-02, before the region threads, the censat exclusion and the window fixes):

| stage | A119b wall | what dominates |
|---|---|---|
| assemble (genome-wide, good seeding pool) | ~47 min per arm (32 threads, two arms on one node) | BAM decoding (register 983) |
| families | ~5 min | all-vs-all minimap2 over locus spans |
| assign | **10.75 h** | read-star minimap2 inside copy_assign: 92% of CPU (perf, 2026-11-02) |
| candidates (`candidate_copies`) | days genome-wide (pass A never finished on a 57-family panel) | one indexed BAM query per copy, ~0.85 GB read per query; phase 1 (clusters) over a family pool since r1506 (2.0x on the r1504 panel, identical) |
| assign on a sample without the chr13 hotspot (slim A119b chr17+19, r1503) | 33 min | the BAM window fetch: 89% of wall; a cross-chromosome family's copy windows decode ~1M records twice for ~3k kept reads (r1505, perf: 35% inflate, 14% record conversion) |

The assign stage's time is one chr13 region (5.2-110.7 Mb): 89 families with every copy in chr13:13.9-15.6 Mb hold 86% of the
unresolved rows, from ~30k reads that sit in a median 62 of those families each. Per family the read-star step aligns the
family's molecules against its copies' genomic loci (`-x splice`); on MCL1 (28,788 molecules x 23 copies) it is ~1,450 s at 8
threads, and the region's families ran one after another (`~/asg_prof/`, perf: 67% of CPU in minimap2 chaining `mg_lchain_dp`).

### Switches

| variable / flag | effect | measured | products |
|---|---|---|---|
| `RUSTLE_TIMING=1` | per-region and read-star timing lines in the copy_assign log | — | identical |
| `POOL_BAM_WINDOW=N` (default 20,000,000; `0` = whole contigs) | the seeding pool works on windows of contigs longer than 2 N, cut where no record crosses | pool pass: mouse 11.4 -> 7.3 s, human 26.7 -> 12.6 s | identical records |
| `READ_PROVENANCE_WINDOW=N` (default 20,000,000; `0` = whole contigs) | the provenance pass on windows, cut where no primary alignment covers | mouse 8.0 -> 3.6 s | identical |
| `RUSTLE_STAR_THREADS=N` (default 8) | minimap2 threads of the read-star step | MCL1 read-star 1,452 s (8) / 423 s (32) / 248 s (64); wall 1,754 / 723 / 852 s | **identical** (4 tables) |
| `RUSTLE_FAMILY_THREADS=N` (unset = auto: a region running ALONE gets cores / star threads, capped at its families; otherwise 1; `1` forces sequential) | a region's families in parallel, merged in family order (commit ddcd2e2d; auto 2026-11-02) | 9 chr13 hotspot families: 4,227 s sequential vs 1,664 s auto (2.5x). 57-family panel: auto fans out one region only; walls 555 / 649 / 885 s across reruns are read I/O noise (`reads_in_region` 83 s for 2 reads), so the panel cannot resolve +-20% | **identical** (hotspot 5 tables, panel 6 tables, every rerun) |
| `--region-threads N` / `RUSTLE_REGION_THREADS` | regions in parallel on plain OS threads (not a rayon pool: a worker blocked on a permit while holding others deadlocked, r1543 gw4) | r1543 genome-wide A119b at 8: 6,589 s vs 19,358 s sequential (2.9x) with family 4 x star 16 and budget 4M (gw7), peak 199 GB; these are the pipeline defaults since r1543 (`LOW_MEM=1` keeps 1); on 104 cores / 1 TB with star 24, budget 6M, `--threads 96`: 4,514 s, 217 GB (gw11); BAM staged on NVMe instead of NFS home (r1547 gw12): 6,228 s, fetch sum 7,799 vs 11,308 s, chr13 fetch stable at ~200 s instead of 189-868 s, wall gain only 361 s because chr13 detect (3,922 s) is the critical path | **identical** (6 tables, genome-wide gw6b) |
| `RUSTLE_REGION_READ_BUDGET=N` (binary default 2,500,000, pipeline default 4,000,000; active only with region threads > 1) | a region holds its BAM-index record estimate out of N permits from before its fetch until done; a region above N takes the pool alone | estimate within 0.6-0.85x of real counts; chr13 (3.34M est, 1.42M real) exceeds 2.5M so it runs alone at the tail: 935 regions done at 39 min / 48 GB, then chr13 4,576 s alone rising to 222 GB (its 94 families on 9 family threads are the memory, not the fetch); at 4M with family 4 x star 16 chr13 overlaps the rest: 3,957 s, node peak 199 GB, wall 6,589 s (gw7) | identical |
| `RUSTLE_EXCLUDE_SOFTMASK=0.9` (opt-in, register 1690) | assign skips families whose copies are mostly soft-masked (>= that share of exon bases lowercase in `--fasta`; `tools/softmask_families.py`). The BED-free route for genomes without a censat annotation: it takes satellite and transposon-class families, keeps the transition-zone families the censat BED removes, and does not take rRNA (for that: `tools/sequence_families.py PREFIX.fam.base.copies.fa RDNA.fa`, register 1691; since wired as `RUSTLE_EXCLUDE_FASTA`, next row) | A119b assign alone: 601 s against 346 s with the censat BED; 323 families skipped against 628; 5,788 assigned rows against 5,399; rows on families both keep 5,227 against 5,251 |
| `RUSTLE_EXCLUDE_FASTA=REF.fa` (opt-in, register 1691) | assign skips families whose copies are mostly covered (>= 50% of the copy) by minimap2 asm20 alignments to REF.fa (`tools/sequence_families.py`). For rRNA / rDNA families, which the soft mask does not reach: `tools/data/rdna_human.fa` (human 45S unit + spacer + 5S; also finds gorilla rDNA families) or `tools/data/rdna_human.masked.fa`. Joined with the BED and soft-mask lists; needs python3 and minimap2. | HG002 on its paternal assembly (row 1741, 2026-11-15, one run per arm at the driver's thread defaults on a 250 GB node): with the switch `assign` finished in 1,631 s at 31.5 GB (20 of 537 families skipped); without it the run was OOM-killed at 1,128 s with a 239.8 GB process. An older default run (2026-10-31, other binaries / settings) did complete, so this is one kill, not a limit; whether the memory comes from the rDNA families or from large families in parallel is not known. On that older run the listed families hold 18% of assignment rows and 0 assigned rows. Still opt-in. |
| `RUSTLE_SOLE_CANDIDATE=1` (opt-in, the default before 2026-11-13) | assign reports a contested molecule with exactly one candidate copy as `assigned` (`sole_candidate = 1`). Default now: `tied` (user ruling; registers 787 / 1656 / 1695). A119b: 5,784 assigned rows with the switch, 3,555 without; no other row changes. | |
| stage `repeatloci` (opt-in, rows 1698 / 1702) | `rustle_pipeline.sh ... repeatloci` writes `PREFIX.repeat_loci.tsv`: loci whose exons are >= 0.9 soft-masked or >= 50% covered by the rDNA unit (`RUSTLE_REPEAT_FASTA`). Marks only; no other product changes. | KB3781: 46 of 14,860 loci marked |
| assign defaults by machine (audit round 54) | `rustle_pipeline.sh` picks 24 regions and a 16M-record budget when the node has >= 48 cores and >= 128 GB and `RUSTLE_EXCLUDE_BED` or `RUSTLE_EXCLUDE_SOFTMASK` is set; otherwise 8 / 4M. Both variables still override. The rule tests only that an exclusion BED is set, not what is in it: it was measured with the T2T censat BED, and a BED that leaves the satellite families in should come with `RUSTLE_REGION_THREADS=8` | A119b assign alone, tables identical in every arm: 8 / 4M 484 s (34 GB peak), 16 / 8M 349 s (40 GB), 24 / 16M 286 s (40 GB), 36 / 32M 281 s (43 GB). Raising regions without the budget does little (16 / 4M 444 s, 24 / 4M 435 s) |
| assemble defaults by machine (audit rounds 50, 58) | 24 contigs swept at once under an 80M-record budget on a node with >= 48 cores and >= 128 GB, else 8 / 20M; inflate workers per reader scale with the cores (`RUSTLE_BAM_THREADS`, a quarter of the cores, 4 to 16) | A119b assemble alone, GTFs identical: workers 4 / 8 / 16 = 397 / 309 / 275 s; then contigs 8 / 16 / 25 = 291 / 237 / 212 s (9 / 11 / 13 GB per process) |
| flag in the background (audit round 55) | `all` runs the whole flag stage (scan, align, verdict) beside families and assign, unless `--candidates`, `--low-mem` or a first-run index build | A119b: 42 s no longer after assign |
| `RUSTLE_MMSEQS=PATH` (default `mmseqs` on PATH) | the mmseqs2 program of the families protein tier | — | identical |
| `RUSTLE_ABSENT_MMI=FILE.mmi` (default: the `--fasta` itself) | a pre-built minimap2 splice index for the absent-copy search of `copy_assign --absent-copies`, instead of indexing the genome per call | — | identical |
| `RUSTLE_ABSENT_MIN_CLUSTERS=N` (set by `copy_assign --absent-min-clusters N`) | the cluster floor of the absent-copy admission gate; the option is the way to set it | — | changes absent copies |
| `RUSTLE_READ_HOME_TABLE=TSV` (set by `tools/rustle_reassemble.sh`) | pass 2 of the re-assembly: each listed molecule (`read_name chrom start end`, 0-based) is assembled only at its home interval; set it only on the pass-2 assemble call | — | changes the assembly |
| `RUSTLE_AS_TABLE_SIDECAR=0` | `as_table` writes no binary `.asbin` beside the score table (copy_assign then parses the text) | slower load | identical |
| `MALLOC_ARENA_MAX=2` | glibc arena cap | RSS flat at 88 GB but ~8x slower (110 regions in 92 min vs 935). **Not a lever.** | — |
| slim BAM (`slimbam`, ratio 0.8) | drops secondaries no step reads | chr20: 12% fewer records; assemble 46 -> 36-44 s | assemble **identical**; assign **changes** (6 of 36 rows lost) |
| mm2-fast (`RUSTLE_MINIMAP2`, `~/tools_home/mm2fast/src/minimap2`, v2.24 + AVX-512) | accelerated chaining | MCL1 at 64 threads: read-star 299 s vs **256 s for our minimap2 2.30 default**; 2.30 with the `--max-chain-skip=1000000` mm2-fast requires takes 3,031 s, so mm2-fast only accelerates a setting we do not use. **Not a lever.** | **changes** (15,946 of ~31,800 assignment lines differ vs 2.30; statuses nearly equal) |

| multithreaded BAM reader (r1505) | regions >= 2 Mb only | 1.5x on multi-Mb regions, 3.5x slower on copy windows (seek restarts) | **identical** (5 tables) |
| `candidate_copies` phase 1 over a family pool (r1506) | clusters step parallel across families | clusters 385 -> 189 s, total 846 -> 646 s on the r1504 panel | **identical** (9 products) |
| `candidate_copies --molecules --min-ms-ratio 0.5` (r1513) | nets keep informative secondaries only | 447 vs 416 s on 40 families: nets are primaries-bound, no gain | **changes** (6 vs 3 reference-absent contigs) |
| flag scan, pass 2 one query over the fired loci (audit 17-19) | chr13 > 5 h -> 370 s; A119b chr20-22+X 823 -> 225 s | one BAM query per mixture-firing locus re-read the nested chr13 hotspot (4.4 TB read); per-span queries re-read the BAI coarse bins (84 GB for chr13's 9 GB) | **identical** (gorilla 8 contigs, A119b chr20-22+X, chr13 hotspot window) |
| flag scan, 30 Mb locus groups in parallel (audit 20) | whole-genome A119b 509 -> 283 s, peak 16.6 GB | one thread per contig left chr13 decoding alone; 10 Mb groups read 511 GB for 294 s | **identical** |

Threads multiply: region threads x family threads x star threads should not exceed the node's cores by much (the panel run at
8 x 8 x 8 was slower than 8 x 1 x 8). Memory genome-wide (250 GB node): eight heavy cross-chromosome fetches at once ~280 GB
(~64 KB per record live); the chr13 hotspot's detect alone climbs ~150 GB.

### `all` with the copies stage, 2026-12-06 (mouse testis ENCFF211PZS, 1.3 M reads, 64 threads; workspace `r2178_pipeline_speed`)

Where the time goes (about 480 s before): three all-vs-all minimap2 runs over locus spans (families 54 s, its extra
representatives 57 s, copies's multi-copy step 103 s on 30 k loci), the floor-1 assembly of the one-read stage (63 s), the
seeding-pool pass (25 s), the main assembly (18 s), the one-read tiers (35 s). Our own Python and Rust around them is small
(the supported-ends scan was 7.6 s, not the 63 s a first reading of the log gave it).

| change | wall | products |
|---|---|---|
| the two families runs side by side at half the threads each (`RUSTLE_FAMREPS_PARALLEL=0` or `--low-mem` = serial). minimap2 here: 54 s at 64 threads, 63 s at 32, 81 s at 21; PAF the same at any `-t` | families 124 -> 85 s | **identical** (70 files; four gzip tables by content) |
| earlyends, capstarts and the one-read tiers start once assemble is done, beside families and copies (not under `--low-mem`; the one-read tiers wait for the layered assembly's report first) | about -52 s after the last stage | **identical** |
| supported-ends scan on 5 Mb windows instead of whole contigs | 7.6 -> 6.4 s | **identical** |
| `all` end to end | about 480 -> 381 s; 363 s with the windowed one-read scans and the ORF search below; **333 s** with the early floor-1 assembly | **identical** (70 files, each time) |

Human check (WTC11 r2 on CHM13, `--gff` RefSeq, 64 threads, old driver of commit dd1fe485 against the new one on one node):
`all` 864 -> **666 s**, families 261 -> 181 s, 71 products **identical**.

Not a lever (measured the same day): making copies's third all-vs-all beside the two of families, through the PAF cache. Three
runs at a third of the threads take as long as the two saved (families 85 -> 183 s for about 100 s off copies), and the
warmed PAF was not even replayed (copies's loci FASTA had another key; cause not looked for once the arithmetic was known).

Python steps, profiled the same day (cProfile on the five largest: seeding pool, one-read chains, one-read tiers, ranked
tier, read classes; about 150 s of wall together). Their wall is the worker pools decoding the BAM, one task per contig;
the main process's own code is seconds: the shared GTF reader `oneread.models` 0.5 s on PREFIX.gtf and 1.4 s on the
floor-1 GTF (cProfile shows 4-5 s: it inflates Python-level loops 3-4 x, do not read its seconds as wall), the ORF
search `gtf_ptc.orf` about 2.5 s for 33 k chains, the table readers `pool_bam.load_best` and `eq_classes.load_loci` 2-3 s
each. Changed: `gtf_ptc.orf` visits only start and stop codons (2.4 x, held to the plain definition on 20,000 random
sequences in the self-test); `oneread.models` finds the id with `str.index` (10-25 %, same result on both GTFs). So no
bitset, roaring bitmap, interval tree, LRU or NumPy rewrite is applicable in these steps either: there is no lookup or
set operation of ours that costs wall. About twelve BAM passes per `all` are the Python side's cost.

The shared read scan of the one-read steps (`oneread._scan`) now takes 5 Mb windows in order instead of one contig per
worker (and `oneread.py` up to 16 workers instead of 4). Step walls on the same node, outputs **identical**: one-read
chains (`one_read_loci.py clean`) 23.3 -> 17.7 s, one-read tier (`oneread.py`) 17.6 -> 11.5 s, ORF tag (`gtf_ptc.py`,
run on PREFIX.gtf and PREFIX.final.gtf) 6.5 -> 4.2 s. Not converted: `one_read_loci.reads_with` (keeps the first two
reads of a chain, so windows need an ordered merge), `eq_classes.scan`, `pool_bam.work` (writes one BAM part per contig).

Human rerun with all of the above (WTC11 r2): `all` 864 -> **649 s**, 71 products **identical**, node memory peak 47 GB
(sampled every 5 s, the side products running beside families).

Not a lever (built and measured, then removed): one cached NumPy table per BAM of every spliced primary read's start, end
and intron chain (`BAM.chains.npz`, 107 MB for mouse testis), read by the supported-ends, one-read chains and one-read
tier steps instead of their own scans. Alone the table loads in 1-2 s against a 5-9 s scan at 64 workers, and the three
outputs were identical, but the steps did not get faster than with the windowed scans: chains 17.7 v 18.6 s, tier 11.5 v
11.7 s, ends 6.4 v 6.4 s. With windows the scan is no longer what these steps wait for (turning the arrays back into
chain tuples costs what the scan saved), so the cache buys nothing and leaves a file beside every BAM.

The floor-1 assembly of the one-read step starts beside the main assembly (`oneloci_f1_early`; default path of `all`
only, `RUSTLE_F1_EARLY=0` = off): assemble 135 -> **101 s**, `all` on mouse testis **333 s**, 70 products **identical**;
copies and the one-read tiers still take that floor-1 assembly as theirs.
Human WTC11 r2 with it: `all` 864 -> **570 s** (assemble 269 -> 177 s, families 261 -> 175 s), 71 products **identical**,
node memory peak 47 GB.

Not a lever (row 2185, `docs/PREREG_copies_alignment_reuse_2026-12-06.md`): copies's families run aligning only the loci the
families stage lacked and taking that stage's records for the rest (a wrapper around minimap2, opt-in). Products nearly the
same (one more rescued locus on each sample, copies transcripts and labels equal), but copies only 158 -> 152 s on mouse testis and
232 -> 187 s on human WTC11 r2 against a registered bar of -0.20: the union's index is built either way and the new loci
are aligned in both directions. Removed.

Not a lever (2026-12-06): the seeding-pool pass (`pool_bam.py`, 22 s on mouse testis) with its coverage counted in one
NumPy pass (`bincount`) instead of one array write per block: output identical, 22.6 / 20.7 s before against 22.2 / 23.2 s
after. The pass is the table load (3 s) plus two reads of the largest contig and the BAM writing; reverted.

### Speed and temporary-file audit, 2026-12-07 (ten rounds; workspace `audit_speed_2026-12-07`)

Ten read-only audit rounds on speed and on files left beside the prefix (driver assemble half, driver families / copies half,
Rust, bench scripts and helper drivers, side stages, copies tools, families timing, a census of every file a run leaves, the
gated all-vs-all, a review of the changes), every finding applied unless listed under "not applied" in
`docs/AUDIT_ROUNDS_2026-11.md`. Checked by `v.sbatch` (mouse testis, 64 threads) and `h.sbatch` (human WTC11 r2 on CHM13,
`--gff` RefSeq): the run of the committed driver against the changed one, every file beside the prefix compared byte for byte.

| sample | `all` wall | assemble | families | copies | files left | size left | products |
|---|---|---|---|---|---|---|---|
| mouse testis | 374 -> **253 s** | 101 -> 46 s | 89 -> 77 s | 183 -> 129 s | 161 -> 100 | 2.4 -> 0.96 GB | **identical** (72 compared, the 22 others are the removed intermediates) |
| human WTC11 r2 | 600 -> **449 s** | 171 -> 89 s | 179 -> 167 s | 249 -> 192 s | 163 -> 102 | 4.3 -> 1.7 GB | **identical** (73 compared, same 22 removed) |

What moved off the critical path (all default, none under `--low-mem`):

| change | where | gain (mouse / human) |
|---|---|---|
| the layered assembly's report (chain score, ptc tag) is run by the side job, beside families, on a hard link of the assembler's GTF (`RP_LAYERS_DEFER`, `PREFIX.final.base.gtf`, removed after) | assemble | 15 / 27 s |
| the floor-1 assembly starts before the seeding-pool pass, not after it | assemble | lets the three below pay in full |
| the one-read loci side file (`PREFIX.oneloci.gtf`) is written by the side job (`all_oneloci`) | assemble | 10 / 17 s |
| the read pre-flight runs beside the assembly and once, not again in the floor-1 run | assemble | 9 / 10 s |
| the supported ends are moved beside the one-read chains step (`RUSTLE_ENDS_PARALLEL=0` = one after the other) | assemble | about 7 s |
| the seeding pool is written at compression level 1 and indexed on all threads (it is removed after the assembly) | assemble | 5-6 s |
| `clean` looks up the lone read of its few hundred chains at each chain's first donor, not by a pass over every contig | assemble | 3-4 s |
| the unspliced paralogs' own alignment starts beside the families all-vs-all; their join runs beside the copy labels | families | 4-8 s |
| no unspliced-member tables in the two side runs (nothing read them) | families, copies | about 14 s of CPU, 6 files |
| the naming step of the merged counts (annotation parse) starts when `PREFIX.copies.gtf` exists; the annotation's attributes are split, not matched by a regex | copies | about 20 s with `--gff` / `--names` |
| the provenance pass of the support tag runs beside the read classes and takes its reads with a rival from the tie table, not from the 168 MB score table | copies | 9-11 s |
| the multi-copy step takes the candidates the one-read step already computed (a hard link) | copies | 3-4 s |
| `--guide`: guided runs before the side job starts, so it waits for the layered report only; `--names`: named GTFs are written by the side job | options | about 53 s and 30 s (estimated, not run) |

Files no longer left: the loci FASTA and gate table of all three families runs (mouse 0.9 GB, human 1.6 GB together),
the working files of the two side runs (`PREFIX.famreps.*`, `PREFIX.multicopy.d/u.*`, `cand.gtf`), the floor-1 run's
families input and small tables, `*.fam.unspliced.d`, the four header-only assign tables an `--assemble-only` run wrote,
two GTFs `support_tier.py` wrote for the driver to delete. The cached PAFs keep their names (hard links).
`RUSTLE_KEEP_INTERMEDIATES=1` keeps the loci FASTA, the gate table and `PREFIX.fam.unspliced.d` for the bench tools that read them.

Rust: the families PAF cache key no longer holds `-t` (a rerun on another thread count, or `famreps` by name, aligned
everything again; old entries miss once); the `.bai` is parsed once per process (`bam::shared_bai`; it was parsed per
contig and per polish chunk, about 230 times a human run); `candidate_copies` keeps no cache entry per family call.

Second pass of the same day (nine more rounds, the left-out items applied; list in `docs/AUDIT_ROUNDS_2026-11.md`): the
table above holds its numbers. What moved the wall time: the gene-naming step of the merged counts starts beside the EM
filter (copies 138 -> 130 s on mouse, 212 -> 198 s on human), earlyends and capstarts share one pass over the BAM, the
one-read ranking runs beside the admission. The run before it: mouse 269 s, human 484 s.

Later passes of the same day (third pass, closing round, a fresh series of ten explicit rounds; the table above holds the
final numbers, the second pass stood at 257 / 466 s):

| change | where | measured | products |
|---|---|---|---|
| the seeding pool works on 20 Mb windows of long contigs, cut where no record crosses (`POOL_BAM_WINDOW`) | assemble | pool pass mouse 11.4 -> 7.3 s, human 26.7 -> 12.6 s | identical records |
| the provenance pass works on 20 Mb windows, cut where no primary alignment covers (`READ_PROVENANCE_WINDOW`) | copies | mouse 8.0 -> 3.6 s (beside the read classes, so little wall) | identical |
| legacy `catalog`: projection alignments against the driver's splice index when a current one is on disk (`RUSTLE_PROJECT_MMI`; not under `--low-mem`) | catalog | 104 -> 28 s per call of 400 queries; the stage 63 -> 43 s on mouse | identical (PAF and the four tables) |
| a stopped `all` (signal to the process group) removes its time records, half-written alignments and `PREFIX.fam.unspliced.d` | driver | stop at 10, 25, 60, 150 s: no process, no temp file | — |
| `PREFIX.cache/paf` entries of earlier settings are pruned at the end of a whole `all` (`RUSTLE_CACHE_PRUNE=0` off) | driver | stale entry removed, live ones replayed; nothing pruned when every stage is skipped | identical |

Measured and not built (row 2203, 2026-12-07): a read table per BAM, primaries first and multimappers appended, read by
the pool, tie-table and read-class steps. Ceiling on mouse 12.3 s (pool pass 7.8, tie scan 4.2, read-class fetch 3.6,
minus the load), under its 15 s bar; the reference table was 2.6 GB against a 1.3 GB BAM.
Left by the user's decision of 2026-12-07: one all-vs-all shared by the three families runs (row 2185), one assembly
writing both GTFs. What remains on the wall time is minimap2 (about 170 of 253 s on mouse) and the assembler.

Measured and left alone: the gated all-vs-all of copies (90 s of its 130 s on mouse): at 64 threads 90 s wall for 3,317 CPU-s
(37 of 64 threads busy on average, 87 s system time), at 32 threads 124 s for 2,869 CPU-s (23 of 32), PAF identical at both. System time is
3%, so the global memo lock of the gate patch is not what holds it; the rest is minimap2's single-threaded parts and the
batch waiting for its longest query (the note of audit round 22). No change.

### Not levers (measured)

Caching alignments by copy sequence (all 590 hotspot copies are distinct); `-G 100k` and query dedup (§6w9: slower / 5.5%
duplicates); Roaring bitmaps and smarter comparisons in assemble (register 983: BAM iteration is the wall); NumPy / bitsets / LRU
caches in copy_assign (our own code is ~5 s of a ~1,450 s family; the rest is minimap2); mm2-fast (slower than minimap2 2.30's
default chaining heuristic on our read-star job, see the table).

Assign router (r1600, 2026-11-09): reading the BAM once and scheduling from exact counts was slower and bigger than the default (583 s vs 553 s; 58.5 vs 36.4 GB), tables identical. Dropped.
- **Where the BAM lives matters more than any switch (row 1741, 2026-11-15):** `assign` reading `hg002.pat.bam` from `~/work` stalled on three regions of 8-10 M records (under 1 MB/s, one thread in disk wait, 88 minutes without finishing). The same regions finished in the 27-minute run once the BAM was copied to the workspace (`/anvme/.../stage/`, copy 1,646 s for 131 GB). Stage the BAM on `/anvme` before a whole-sample `assign`.

### Open levers, by expected gain

1. Done: auto family threads (the hotspot runs alone at the tail and fans out); region threads + read budget + family 4 x star 16 (r1543, 2.9x genome-wide; remaining gap is chr13 starting late: budget held only at minute 29, then 3,957 s of detect; largest-first dispatch (gw8) did not help, 7,071 s: the threads race for the budget; a budget turnstile (gw9) serialised the big regions; scheduling is closed, 104 cores (gw10, star 24) 5,507 s identical; the next lever is a per-family read pilot with early exit: chr13's eight hotspot families align ~200k reads for ~120 assignments).
   Remaining gap to the 5,400 s bar is chr13 serialised after the rest (4,576 s); overlapping it needs its detect peak halved
   (family threads 4 x star threads 16, gw7 pending).
2. One read-star alignment per read per region, reused across families (the hotspot families' padded loci overlap heavily); may
   change products -> needs an identity check, a registration if not identical.
3. `candidate_copies` pass A from the sequential sweep (needed before the candidates lever can be tested at all).
4. One BGZF sweep per chromosome serving every family's light window pass in `copy_assign` (r1505: the 73 cross-chromosome families
   of the slim A119b run spend 1,427 s re-reading the same chr17/chr19 blocks; one multithreaded sweep of that BAM is ~240 s).
   Identical by construction if each window's records are bucketed in coordinate order. The multithreaded reader itself is used
   only on regions >= 2 Mb (1.5x there; 3.5x slower on windows, it restarts on every index seek).
5. Data-structure survey (2026-11-25; grep counts and a clippy pass with the performance and ownership lints, 110 hits in 134k
   lines; nothing measured, nothing changed). None of these is expected to move wall time (inflate and minimap2 are the bound);
   the gains are memory per record and type safety. In order of payoff:
   - `src/copy_assign_bin.rs:8861`: `primary.clone()` deep-copies the region's whole primary read pool under `--assemble-only`
     and the original is never used again (clippy `redundant_clone`). A move is a one-word change, identical by construction.
   - `chrom: String` in every read and locus struct (35 structs, 181 `chrom.clone()` / `to_string()` sites; pass 1 clones it per
     junction to probe a `BTreeMap<(String, (u64, u64)), u32>`) -> a `u32` contig id. Ids assigned in lexicographic name order
     keep every `BTreeMap` iteration order, so products can stay identical. Estimate: ~50 bytes and one allocation per
     `PrimaryRead`.
   - `lazy_reads` (`src/family.rs:50917`): the op list is cloned into a `Cigar` for `exons_from_cigar`, and the read name is
     allocated before the `Only(names)` filter. Two allocations per record; about ten lines; the test
     `lazy_and_buffered_readers_agree_on_clipped_reverse_tagged_records` covers it.
   - `cigar: Vec<(char, u64)>` (`AlignedRead`, `PileRead`): 16 bytes per op -> a `#[repr(u8)]` op enum + `u32` length, 8 bytes,
     with exhaustive `match` instead of `_ => {}`.
   - `Vec<Option<u8>>` for PSV alleles and observations (99 sites): 2 bytes per cell -> `Option<NonZeroU8>` or a base enum, 1 byte.
   - Strand held as `char`, `String`, `Option<String>`, `Vec<char>` and `u8` (68 sites) -> one enum. `(u64, u64)` and
     `(String, u64, u64)` tuples (about 440 and 121 sites) -> half-open interval newtypes with one overlap rule (the helpers mix
     closed and half-open today). Correctness, not speed.
   - Maps and sets keyed by `String` (322 sites; not classified into read names and other ids) -> interned ids or `read_name_hash`.
   - Rest of the clippy list (45 `push_str(&format!())`, 13 `a = b.clone()`, 13 by-value parameters only read, 9 `&mut Vec`
     where a slice does, 6 needless `collect()`): cosmetic. Rerun: `cargo clippy --lib --bins -- -A clippy::all -W clippy::perf
     -W clippy::redundant_clone -W clippy::needless_collect -W clippy::needless_pass_by_value -W clippy::ptr_arg`.
   - Not zero-cost, so not in this list: packing `seq` to 2 or 4 bits and keeping qualities only at PSV columns (the two vectors
     are the memory of a full read). Interval trees and rust-lapper: not a lever, the lookups that matter already use a sorted
     vector with `partition_point`.

### Python utilities in Rust (user goal 2026-12-11, register row 2346)

These steps were scripts and run as `utilities` / `annot_utils` subcommands, with the same output (checked on the bundled example, mouse testis and human WTC11; rows 2346-2348, 2352-2357). Since 2026-12-14 (user) the Rust command is the only route: the `RUSTLE_*_PYTHON` switches are gone, a script nothing else runs or imports is removed, and a binary without the command is an error (`rs_run` in the driver), not a fallback:

| step | Rust | script it replaced | the script today | measured |
|---|---|---|---|---|
| `orf_len` / `ptc` tags on `PREFIX.final.gtf` (`final_ptc`) | `utilities gtf-ptc IN.gtf GENOME.fa OUT.gtf` | `tools/gtf_ptc.py` | removed | human, 124,675 transcripts: 31.4 -> 7.2 s |
| stage `proteins`: reading frames and proteins | `rustle transcript-proteins --gtf GTF --clusters TABLE --genome FA --out OUT [--annotation GFF3] [--open-all]` | `tools/transcript_proteins.py` | removed | human, 27,099 transcripts: 14 -> 6 s; with an annotation ORFanage is nearly all of the time (150 -> 148 s) |
| stage `proteins`: protein families, with its own exact Smith-Waterman (the numbers of parasail 2.6.2) | `rustle protein-families PREFIX OUT [THREADS]` | `tools/protein_families.py` | removed | human, 11,854 proteins, 70 million pairs: 55 -> 44 s |
| stage `famgtf` with `RUSTLE_PROTEIN_MEMBERS` | `rustle protein-members PREFIX GENOME.fa PROTEINS.faa` | `tools/protein_members.py` | removed | human, 23,726 proteins: 7.3 -> 2.1 s |
| stage `bridge` | `rustle protein-bridge PROT.gtf PF STAGE.tsv UNION.tsv GENOME.fa OUT` | `tools/protein_bridge.py prep`, `table` | removed | human: 8 -> 5 s |
| read orienting in `map` for `ccs` and `ont-cdna` | `utilities orient-reads < in.fastq > out.fastq` | `tools/orient_reads.py` | removed | 400,000 nanopore cDNA reads: 10.6 -> 3.0 s |
| chain score filter on `PREFIX.final.gtf` (`final_chainscore`, stage `chainscore`) | `utilities chain-score MODEL GTF BAM FASTA OUT [THREADS [GTF2 OUT2]]` | `tools/chainscore.py apply` (+ `chain_rules_feat.py`, `chain_rules.py`) | kept: runs for a model that is not `frozen9` | human WTC11: 41.3 -> 15.2 s; mouse testis 21.0 -> 7.3 s |
| fraction rescue (`final_frac_rescue`) | `utilities frac-rescue BASE REASONS BAM FASTA FINAL MODEL OUT [THREADS] --cut --trunc5` | `tools/frac_rescue.py` | kept: runs for a model that is not `frozen9` | human 21.6 -> 15.8 s |
| strict seed pool (the default seeding rule) | `utilities seed-rule BAM TABLE OUT.bam --mode strict --mapq N --gap G [--repick]` (also `--mode two`) | `tools/seedrule_bam.py` | removed | human 25.7 -> 12.4 s; with `--repick` 39.7 -> 19.7 s (row 2356) |
| the other seed pools (`--seed-ties all`, `gated`; not the default) | `utilities pool-bam BAM TABLE OUT.bam --rule RULE` (every rule) | `tools/pool_bam.py` | kept: the default for these pools; Rust only with `RUSTLE_SEEDPOOL_PYTHON=0` | human `own` 23.8 -> 19.2 s (row 2356; 41 s before it) |
| end rescue (`final_end_rescue`) | `utilities end-rescue BASE REASONS BAM FINAL OUT [THREADS] [--fasta FA]` | `tools/end_rescue.py` | removed | human 27.1 -> 15.0 s |
| tied fragments (`RUSTLE_TIED_FRAGMENTS=1`, opt-in) | `utilities tied-fragments GTF BAM TABLE OUT --gap G` | `tools/echo_filter.py --fragments` | removed | human 40.9 -> 15.2 s |
| echo transcripts (the echo mode of the same script; no stage calls it) | `utilities echo-filter GTF BAM TABLE OUT [--gap --min --share --threads --fragments]` | `tools/echo_filter.py` | removed | human 47.4 -> 15.1 s |
| one-read chains a partner library carries (`RUSTLE_ONEREAD_PARTNERS`, opt-in) | `utilities one-read-promote RANKED STRICT OUT BAM...` | `tools/oneread_tier.py promote` | kept: `fit` | human 55.5 -> 18.8 s |
| one-read chains added to `PREFIX.gtf` | `utilities one-read-clean BASE FLOOR1 BAM FASTA OUT [THREADS [MIN_INTRONS [TABLE]]]` | `tools/one_read_loci.py clean` | kept: a library (`end_choice.py`, bench) | human 33.0 -> 23.3 s |
| one-read loci, the side file `PREFIX.oneloci.gtf` | `utilities one-read-loci BASE CAND BAM TABLE OUT [THREADS [supported]]` | `tools/one_read_loci.py` | kept: a library (`end_choice.py`, bench) | human 13.6 -> 12.6 s |
| admitted one-read chains `PREFIX.oneread.gtf` | `utilities one-read-admit DEFAULT FLOOR1 BAM FASTA OUT` | `tools/oneread.py` | kept: a library | human 25.8 -> 20.5 s |
| ranked one-read chains `PREFIX.oneread.ranked.gtf` | `utilities one-read-rank MODEL DEFAULT FLOOR1 BAM FASTA OUT [THREADS]` | `tools/oneread_tier.py apply` (`fit`: `utilities one-read-fit`, not identical) | kept: `fit` (the shipped model is its fit) | human 29.8 -> 18.6 s |
| ranked list `PREFIX.ranked.gtf` | `utilities ranked-list FINAL RANKED OUT [--tail-tables T0[,T1] | --tail GTF]` | `tools/ranked_list.py` | kept: a library (bench) | human 16.5 -> 3.6 s |
| one-read models at the score cut (`RUSTLE_ONEREAD_MIN_SCORE`) | `utilities one-read-cut ONE RANKED CUT OUT` | `tools/oneread_cut.py` | removed | under a second |
| candidates of the one-read loci and of stage `multicopy` | `utilities multicopy-candidates BASE FLOOR1 OUT [--mono]` | `tools/multicopy_rescue.py candidates` | kept: a library (`empty_place_bam.py`, bench) and the readable reference | seconds |
| stage `multicopy`: the candidates of families (`PREFIX.multicopy.gtf`, `.tsv`), then tie-adjusted counts and tie groups (`PREFIX.multicopy.groups.tsv`) (2026-12-14) | `utilities multicopy-select BASE CAND UNION.fam.copies.tsv OUT.gtf OUT.tsv`, `utilities multicopy-annotate GTF EQ.loci.tsv OUT.gtf GROUPS.tsv` (`src/multicopy_rescue.rs`) | `tools/multicopy_rescue.py select`, `annotate` | kept: a library (`empty_place_bam.py`, bench) and the readable reference | gorilla 1.2 -> 0.6 s and 2.1 -> 1.2 s; same files and stdout lines on five runs |
| the family report at the end of stage `copies` (`PREFIX.copies.families.tsv`, `PREFIX.copies.copies.tsv`) (2026-12-14) | `annot_utils family-report GTF FAM.copies.tsv OUT_PREFIX [--eq T] [--sequences T] [--psv T] [--read-class T] [--copy-label T]` (`src/family_report.rs`) | `tools/copies_family_report.py` | removed | gorilla 4.8 -> 1.7 s, human 12.6 -> 3.6 s; same files and stdout line on eight runs, every optional table |
| read pre-flight check at the start of `assemble` | `utilities check-reads BAM FASTA [N]` | `tools/check_reads.py` | removed | human 10.7 -> 6.4 s |
| the copy table with extra locus representatives, end of stage `families` (row 2391) | `annot_utils piece-merge`, `piece-attach`, `reps-table`, `copy-table-check` (arguments of the scripts) | `tools/piece_merge.py`, `piece_attach.py`, `reps_table.py`, `copy_table_check.py` | removed | seconds either way; same files inside three human runs |
| strict family table of stage `proteins`: identity groups, protein-tier tables, veto (row 2389) | `annot_utils family-tiers`, `protein-tier`, `veto-two-lines` (arguments of the scripts) | `tools/family_tiers.py`, `protein_tier.py`, `veto_two_lines.py` | removed | seconds either way; same files and log lines on human, mouse testis, gorilla |

Which Python is left on these steps: the Rust chain score handles the default `frozen9` model only (another model, and fitting, use the script). The seed pool commands index their BAM with `samtools index` (it must be on PATH). `pool-bam` knows every rule of `pool_bam.py` (row 2354) and gives the same records, but is slower than the script on large files (human 17-25 s -> 27-40 s),
so the driver uses it for the non-default pools only with `RUSTLE_SEEDPOOL_PYTHON=0`. The end rescue was compared on non-empty output in row 2354
(mouse 74, human 96 rescued chains). Row 2355: `seed-rule` also has `--mode two` and `--repick` (same records, same move list; the driver uses it for `RUSTLE_SEED_REPICK=1`;
slower than the script was on human, 40 -> 51 s). `utilities one-read-fit MODEL.json FEAT.tsv ...` is
`oneread_tier.py fit`, but NOT identical: its weights agree with the script's to 2e-10, not to the last bit (numpy's linear algebra
adds in another order). No stage calls the fit and the shipped model file is the script's.
Row 2357 ran the default `all` both ways (Rust commands against every `*_PYTHON=1` switch, which existed then) on SIRV, mouse testis, human WTC11 and gorilla
testis: the assembly, the final GTF, the admitted one-read models, the one-read loci and the pre-flight lines are the same bytes on all four.
The one-read ranking needed more than a port of the formula. The script scores with numpy's matrix product, which OpenBLAS
computes four columns at a time with fused multiply-adds, and the last one to three rows of each thread's share in another order. A plain
sum differs in the last bit, and on WTC11 that moved 40 of 52,097 near-tied chains in `PREFIX.oneread.ranked.gtf` (and so in
`PREFIX.ranked.gtf`). `one-read-rank` now adds in that same order (`one_read::blas_gemv`, thread count from `OPENBLAS_NUM_THREADS` /
`OMP_NUM_THREADS` or the cores of the process) and gives the script's bytes on all four samples. Limit: this is OpenBLAS's kernel for CPUs
with AVX-512; on another CPU or BLAS the script itself adds in another order, so there the two can differ in near-tied chains, and so can
the script between two machines. Still Python after the assembly: parts of the stages families, copies, counts and usage; the driver calls `bam_tables` and `annot_utils` itself (rows 2358-2375, 2389, 2391). Of their scripts these still run from the driver: `em_filter.py` (with `RUSTLE_COPIES_DROP=1`, `RUSTLE_COPIES_EM_WEIGHT=0`, `RUSTLE_COPIES_SHARES=1` or `RUSTLE_EM_ROUNDS`), `psv_labels.py column` (with a `PSV_*` setting) and `read_provenance.py` (when the near-tied reads must come from the score table).

**Testing the ports.** `tests/pipeline_ports.rs` runs `map` + `all --to assemble` (and `all`) on the bundled example and requires the products, each
Rust command called and no script of a ported step asked of Python (until 2026-12-14 a second arm with the switches gave the same bytes); it needs minimap2, samtools and python3 with pysam + numpy and is
skipped without them (`REQUIRE_PORT_TEST=1` makes the skip a failure; the name must not start with `RUSTLE_`, the resume-key test reads those).
The driver tests read the driver's path at run time. A shared cargo build folder can still serve a test binary built from another clone
(row 2355): give each session its own `--target-dir`, and before a commit run `cargo test --no-fail-fast` on `git archive` of the tree to be
committed in a build folder of its own.

### Would any step be better as a NumPy object? (user goal 2026-12-08: no)

Measured on human WTC11 r2 `all` (449 s), every Python process timed by a `python3` wrapper on the PATH (workspace
`audit_speed_2026-12-07`: `hw.sbatch DIR DRIVER_ROOT [BASE]`, wrapper `shim2/python3`; `PYPROF="a.py b.py"` adds cProfile
for those scripts; the plain wrapper leaves all products identical, the profiled run does not and is for reading only).

| script | wall, s | where the time goes (cProfile) |
|---|---|---|
| `one_read_loci.py` (2 calls) | 42 | reading-frame scan per chain (`gtf_ptc.orf`), GTF parsing, set building |
| `merged_counts.py` (2) | 31 | 29 s = `gtf_names.load_annot` parsing 4 M annotation lines; runs beside the EM filter, off the critical path |
| `oneread_tier.py` | 31 | waiting on child processes, GTF and table parsing, intron dinucleotides from the FASTA |
| `pool_bam.py` | 29 | worker processes reading BAM records; score table into a dict 1.6 s; imports 2 s |
| `oneread.py` | 26 | GTF parsing (`models`), worker scans of the BAM |
| `em_filter.py` | 20 | waiting on workers; the EM itself is already on arrays (4 s) |
| `chainscore.py` | 19 | waiting on children, GTF parsing, regex |
| others (`capg`, `read_provenance`, `check_reads`, `end_choice`, `psv_labels`, `read_class`, ...) | 5-14 each | BAM records, GTF text |

Answer: **no step is better suited to a NumPy object than what it has.** The loops over numbers are already arrays (the
EM in `eq_classes.em_weighted`, the pool's coverage depth, the chain-rule features, the tie table's scores). What is left
in Python is text (GTF attributes, tab tables, read names as dictionary keys), sequence scans, BAM record iteration in
pysam and waiting on minimap2 / samtools: none of it is arithmetic on equal-sized numbers, which is what an array speeds up.
The one object that could be an array, the per-read score table (1.6 M names -> scores, 1.6 s to load as a dict, 0.15 s
per million lookups), would save about 1 s per consumer and needs a second on-disk form with its own staleness check: the
same trade that failed in row 2203 and with `BAM.chains.npz`. Not built.
Found on the way, not NumPy and not on the critical path: `gtf_names.load_annot` spends 29 s of CPU parsing every
attribute of every annotation line; it finishes before its result is needed, so the wall time would not change.

---

<!-- chapter 5: formerly docs/DATA.md -->

## Datasets — what they are, where they came from, how to rebuild them

**No sequencing data is in this repository.** The aligned BAMs are 4–96 GB each. This file records the
provenance of every substrate a result in `docs/archive/2026-11/families_ledger.md` (the families ledger to 2026-10) depends on, precisely enough to rebuild it.
Paths under `/mnt/linuxdisk/...` are local to the laptop the early work was done on; treat them as labels. Since 2026-10 the work runs on the Fritz cluster: see the next section.

⚠ Two human Iso-Seq libraries are used and **they are not interchangeable** (register row 867). A result
quoted on one cannot be compared with a tool arm run on the other.

### Where things live on Fritz (2026-11-01)

| what | path |
|---|---|
| genomes | `~/data/chm13/chm13v2.0.fa`; `~/data/hg002/hg002.pat_chrM.fa` (DEFAULT since 2026-12-16: HG002 T2T Q100 paternal, names 1..22,X,Y + JAKCWS, + CHM13 `chrM`; without chrM the NUMTs took 1.2 M mitochondrial reads, register 2444ae; older runs used `~/data/hg002/hg002.pat.fa`, the same minus chrM); `~/work/jfim/rustle_data/genomes/GGO.fa` |
| Iso-Seq BAMs | `~/work/jfim/rustle_data/reads/`: `A119b.t2t.bam` (human testis, CHM13), `GCA_029281585.2_flnc_mm.bam` (KB3781 gorilla fibroblast), `GGO_mm.bam` (OR6737 gorilla testis) |
| chimp reads (unaligned) | `/anvme/workspace/v138da13-rustle/reads/PTR/PTR_8720-2.IS-60db2294331f.bam`: PacBio CCS read BAM (Eichler lab SMRT Link read groups), 2.8 GB, no `@SQ` lines and no index: map it to a chimp genome before any stage can read it. Located 2026-11-14; no chimp reference checked on disk. |
| chimp / bonobo T2T references (2026-11-15) | `/anvme/workspace/v138da13-rustle/genomes/{PTR,PPA}/`: `TAG.fa` (+ `.fai`; RefSeq NC_ names, PTR = GCF_028858775.2 mPanTro3-v2.1_pri, 24 chromosomes + MT; PPA = GCF_029289425.2 mPanPan1-v2.1_pri, 24 + 5 unplaced + MT), `TAG_genomic.gff` (RefSeq RS_2026_05; 41,564 / 38,541 gene+pseudogene), `cat.gff3` (T2T primates `CatRefConsensus_v3`, exon records on the NC_ names, same form as the gorilla one; 157,663 / 156,944 transcripts), sources and name map in `dl/`. Made by `genomes/fetch_primate.sh TAG ASSEMBLY GENOMEARK_ID` (md5 check, contig and length self-check). Aligned 2026-11-15 with the common minimap2 flags (2.30; `genomes/map_reads.sbatch`): `reads/PTR/PTR_mm.bam` (1,509,097 reads), `reads/PPA/PPA_mm.bam` (1,575,695 reads), both testis, sorted + `.bai`. Home links `~/reads`, `~/genomes`. |
| orangutan T2T references + reads (2026-11-15) | `/anvme/workspace/v138da13-rustle/genomes/{PPY,PAB}/` (same layout as PTR / PPA): PPY = Bornean, GCF_028885625.2 mPonPyg2-v2.1_pri (37,509 gene+pseudogene, CAT 155,236 transcripts); PAB = Sumatran, GCF_028885655.2 mPonAbe1-v2.1_pri (41,590; 155,425). Aligned with the common minimap2 flags: `reads/PPY/PPY_mm.bam` (4,200,083 reads, 99.45% mapped, 12.6M secondary records), `reads/PAB/PAB_mm.bam` (3,112,611 reads, 97.86% mapped, 10.1M secondary records). Default assemblies in workspace `pongo_asm/`; no rule has been scored on either sample. |
| orangutan coordinate map (2026-11-15) | `/anvme/workspace/v138da13-rustle/genomes/xmap/PPY_to_PAB.paf`: whole-genome `minimap2 -cx asm5 --cs` of PPY (query) on PAB (target), 3.16 Gb aligned at MAPQ 60 (33 min, 32 GB). `xmap/lift.sh MAP.paf QUERY.bed` lifts PPY intervals to PAB coordinates (`paftools liftover`, MAPQ 60, >= 50 kb blocks; intervals lifting to two places are dropped; column 4 = source interval). Self-check: of the RefSeq introns of PPY, lifted, 0.844 land exactly on a RefSeq intron of PAB; 98.8% of exons lift once. Also built: `PAB_to_PPY`, `PTR_to_PPA`, `PPA_to_PTR` (self-check 0.822 / 0.871 / 0.785); partial lifts are dropped too. Another pair: `sbatch -J QRY_to_TGT xmap/xmap.sbatch`. Sister-species tables: workspace `sister/` (`feat.*.tsv` with a chain key and the real 1-read-floor runs in `floor1/`, `sister.*.tsv`, `score.txt`, `starts/`). Summary: `docs/APE_SAMPLES_2026-11-15.md`. |
| satellite darklist for assign (2026-11-15, rows 1749 / 1750) | `~/data/denovo_eval/chm13v2.0_censat_v2.1.satellite_only.bed` (copy in the workspace, `annot_dl/censat.satellite_only.bed`): the `hsat*`, `hor`, `dhor`, `mon`, `bsat`, `gsat` and `rDNA` rows of the T2T censat v2.1 BED, 1,005 rows, 231.6 Mb. This is the value for `RUSTLE_EXCLUDE_BED` on CHM13. Made with `awk -F'\t' '{t=$4; sub(/[_(].*/,"",t)} t!="ct"&&t!="censat"' chm13v2.0_censat_v2.1.bed`. The whole BED (`chm13v2.0_censat_v2.1.bed`) is NOT a satellite list: its `ct` rows hold NBPF / POTE / GOLGA and its `censat` rows the TSPY / RBMY arrays; assign figures made with it before 2026-11-15 skipped those families. Since 2026-11-15 (user) it is also linked as the sidecar `~/data/chm13/chm13v2.0.fa.exclude.bed`, which `assign` uses when `RUSTLE_EXCLUDE_BED` is unset (`RUSTLE_EXCLUDE_BED=` = off). |
| interspersed repeats for the `members` filter (2026-11-26, rows 1956 / 1967 / 1968) | `~/data/denovo_eval/chm13v2.0_rmsk_interspersed.bed` (4,642,787 intervals: the SINE, LINE, LTR, DNA and Retroposon classes of the public CHM13 RepeatMasker track `chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed`; full track in the workspace, `r1956_place_classes/rmsk/rmsk.bed`). Linked as `chm13v2.0.fa.repeats.bed` beside the genome: stage `members` then leaves out places that are mostly repeat (`RUSTLE_MEMBERS_REPEATS=` empty turns it off). No such file for the gorilla genome. |
| HG002 Kinnex | DEFAULT since 2026-12-16 (user): `/anvme/workspace/v138da13-rustle/stage/hg002.pat_chrM.bam` (+ `.bai`, score table `.as_table.tsv`; link to `hg002_chrM_2026-12-15/`), on `hg002.pat_chrM.fa`, recipe `bench/denovo_eval/remap_hg002_chrM.sbatch`: same reads and flags, 1,218,595 primaries on chrM, spliced chains away from chrM unchanged (rerun 2026-12-16). Use the pair together; runs before 2026-12-16 used the BAM below. Before: `~/work/jfim/hg002_run/hg002.pat.bam` (aligned to the PATERNAL haplotype; 131 GB, 9 h to make, do not redo). `HG002_kinnex.t2t.bam` is CHM13-aligned and does not match the hg base run. Staged copy for `assign` since 2026-11-15: `/anvme/workspace/v138da13-rustle/stage/hg002.pat.bam` (+ `.bai`); the `~/work` copy stalled `assign` on its largest regions (row 1741) |
| HG002 truth | `~/data/hg002/genes.gff3`, `~/data/hg002/xref.tsv` (`DENOVO_HG002_GFF`, `DENOVO_HG002_XREF`; Ensembl 2022_07) |
| family truth | `~/data/denovo_eval/` (next-to-last section), CAT TSV `~/work/jfim/rustle_data/annotation/chm13v2.0_CAT_Liftoff.genes.tsv` |
| base runs | `~/runs/human_A119b/a1.*`, `~/runs/gorilla_KB3781/kb.*`, `~/runs/gorilla_OR6737/or.*`, `~/runs/hg002_kinnex/hg.*` (first three symlink into `~/work/jfim/runs/`); driver `tools/rustle_pipeline.sh` |
| PSV VCF report (register 1484) | `~/copies_ties_real/psv/or.psv60.*` |
| storage | big outputs under `$WORK` (`~/work`; group FILE quota full since 2026-10-31, so few big files), intermediates in node-local `$TMPDIR`, kept data on `$HPCVAULT`; `$HOME` 200 GB hard |

Bringing a file from another server (run on Fritz, inside `tmux`; big files go to the workspace, not home):
`rsync -avP user@other.server:/path/to/file.bam /anvme/workspace/v138da13-rustle/reads/` (`-P` resumes an interrupted transfer; no `-z` for BAM / gz).

### Reference genomes and annotations

| id | file | source |
|---|---|---|
| CHM13v2.0 | `chm13v2.0.fa` (3.1 GB) | T2T-CHM13 v2.0 |
| CHM13 RefSeq | `chm13v2.0_RefSeq_full.gff.gz` (118 MB) | RefSeq annotation of CHM13v2.0 |
| Gorilla | `GGO.fasta` | **GCF_029281585.2** (mGorGor1) |
| Gorilla RefSeq | `GGO_genomic.gff` (693 MB) | RefSeq annotation of GCF_029281585.2; 41,193 gene+pseudogene |

⚠ **Never use `Reference/HSA_genomic.gff`** — it drops 29.1% of loci. Use `chm13v2.0_RefSeq_full.gff.gz`.

Per-chromosome reference GTFs are built with the `utilities gff-to-gtf` subcommand (a stand-in for `gffread -T`,
which is not installed on the work machine; validated to reproduce gffread's `chr20_ref.gtf` transcript
count exactly, 4,574 = 4,574):

```sh
target/release/utilities gff-to-gtf chm13v2.0_RefSeq_full.gff.gz chr20 chr20_ref.gtf
target/release/utilities gff-to-gtf GGO_genomic.gff NC_073244.2 ggo_ref.gtf
```

### Iso-Seq libraries

#### 1. `human_testis.t2t.bam` — the six-chromosome panel (§6p8-§6q6)

Public human testis Iso-Seq. **Read names carry the ENA run accession: `ERR13885926`.** 188,864 records
on chr20.

```sh
minimap2 -ax splice:hq --eqx -Y -N 50 -p 0.1 --secondary=yes -t 8 \
         chm13v2.0.splice.mmi human_testis.fastq.gz | samtools sort -@4 -o human_testis.t2t.bam
samtools index human_testis.t2t.bam
# (this 2026-09 BAM was mapped without -uf; new BAMs use the -uf line the README gives, which is what the driver expects)
```
(minimap2 2.30-r1287, samtools 1.22.1. ⚠ no `-uf` — unlike the two libraries below.)

#### 2. `A119b.t2t.bam` — the deep human library the lab's tool arms use (§6q7)

96 GB, 68,026,217 alignment records, 9,841 unmapped; **1,104,846 records on chr20, ~6× library 1**.
PacBio movie `m64404e_240606_134033`; lab-internal, so ⚠**an accession still has to be filled in here
before anyone outside the group can rebuild it.** Pipeline: `ccs` → `skera split` → `lima` → `isoseq
refine --require-polya` (giving `A119b.flnc.bam`) → minimap2:

```sh
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes -t 28 chm13v2.0.fa - \
  | samtools sort -o A119b.t2t.bam ; samtools index A119b.t2t.bam
```
(minimap2 2.31-r1302. `A119b.flnc.bam` + its `.pbi` are what `isoseq collapse` needs for FL counts.)

#### 3. `GGO_mm.bam` — gorilla, the thesis substrate (§6q7)

11.7 GB. FLNC reads `GGO_OR6737.IS.8a36218d3f23-filtered.fastq` against GCF_029281585.2; 473,231 records
on `NC_073244.2`. ⚠**Accession to be filled in.**

```sh
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes GGO.fasta \
         GGO_OR6737.IS.8a36218d3f23-filtered.fastq -o GGO_mm.sam
samtools sort -o GGO_mm.bam GGO_mm.sam ; samtools index GGO_mm.bam
```
(minimap2 2.31-r1302.)

⚠ `GGO_ds.bam` is a **downsample** of a gorilla library and is NOT the same substrate as `GGO_mm.bam`.

### BAM tags and what the binaries read (2026-11-01)
All three working BAMs (`A119b.t2t.bam`, `GGO_mm.bam`, `hg002.pat.bam`) were made with the command above: `--eqx` (CIGAR `=`/`X`, so every
mismatch position and base is in the alignment; the MD and `--cs` tags would repeat it and are NOT added), `-Y` (soft clips, full query
in secondaries), `-N 50 -p 0.8 --secondary=yes` (the secondaries copies needs; `-p 0.8` is the `map` default since 2026-12-21, the commands above are the ones the runs of this chapter were made with, `-p 0.1`: every product agrees, rows 2390 / 2502, `docs/FAMILIES.md` "Are the `-p 0.1` BAMs needed?"). Tags present on every record: `NM`, `ms`, `AS`, `de`, `tp`,
`s1`, `cm`, `nn`, `rl`, `ts`; `s2` where a secondary chain existed. What reads what:
- `copy_assign` (assign stage): AS, CIGAR (and the 10-AS margin, `as_margin`).
- `copy_phasing` (copies bench binary): AS, NM, CIGAR, and since register 1483 `ms` (`--tie-ms W`).
- `bench/stgaps/stratify.py`: `de` (minimap2 `-c` PAF has no `dv`).
- Unused, more informative than MD for tie decisions: `de` (gap-compressed divergence of the aligned part; equal-`ms` records can differ),
  `s1` / `s2` (chaining score of the record and of the best rival chain, minimap2's own pre-alignment confidence, what sets MAPQ; independent
  of the splice-aware AS that register 1477 showed misranks retrocopies). Adding them is a scorer column first (pre-register, run once,
  report), not an aligner change. No re-alignment is needed for anything the pipeline does today.

### Comparison-tool outputs (not produced by this repo)

`~/Desktop/isoseq_upload/` (isoseq collapse, A119b + GGO_OR6737) and `~/Desktop/benchmark_collapse/`
(StringTie + FLAIR, both samples) hold cluster-produced, genome-wide transcript sets, with the exact
sbatch recipes beside them. §6q7 reuses these **as-is**. Their StringTie arms are 3.0.1.

### Layer-order / nested-lattice substrate (NPIP/TBC1D3, human CHM13, 2026-09-16)

`bench/layer_order/npip_tbc1d3.py` (library `lattice_common.py`) reproduces `bench/LAYER_ORDER_NPIP_TBC1D3.md` and
`bench/NESTED_LATTICE_NPIP_TBC1D3.md`. The results tree is `ROOT = /mnt/linuxdisk/home/juanfraitu/layer_order/npip_tbc1d3`
(`--root` / `LO_ROOT`). Every stage **overwrites** its outputs under ROOT, so reruns go to a copy. The off-repo
`light/scripts/` and `heavy/scripts/` built the input tables (see the README in each); this repo does not rebuild them.
The code reads the following.

| where | files | used by |
|---|---|---|
| `ROOT/light/work/refseq/` | `genes.tsv`, `exons.tsv`, `cds.tsv`, `gene_dbxref.tsv` (RefSeq CHM13 gene records) | every stage |
| `ROOT/light/work/P/` | `proteins.index.tsv`, `blastp.tsv`, `searched.txt` (§6ko protein layer) | corrected-tables, lattice-edges |
| `ROOT/light/work/D/`, `work/S1/` | `c15_17_22.e1.*`, `c16_19_20.e1.*` (`graph.tsv`, `loci.tsv`, `clusters.tsv`); `*.e1s.graph.tsv` | corrected-tables, lattice-edges |
| `ROOT/light/work/cat/` | `cat_genes_exons.tsv` (CAT v2.0 exon unions; the Soto gene-id mapping) | Soto mapping |
| `ROOT/light/` | `members.tsv`, `P.groups.tsv`, `P.members_status.tsv`, `P.edges.tsv`, `D.groups.tsv`, `D.edges.tsv`, `C.groups.tsv`, `C.supported_clades.tsv`, `truth_soto.tsv`, `truth_soto_families.tsv`; plus the `*.corrected.tsv` that corrected-tables writes | corrected-tables, layer-order, lattice-edges |
| `ROOT/heavy/` | `EXPR.counts.tsv`, `S2.genes.tsv`, `S2.edges.tsv` | expr-recount, corrected-tables, lattice-edges |
| `ROOT/integrate_slim/` | `P_N2_clusters.tsv`: a **frozen input**, written by the archived `lo_p_variants.py` (tag `notebook-2026-09-20`) with the off-repo `light/scripts/layer_protein_bounded.py` | layer-order |
| `ROOT/lattice/pre_correction_1712/` | `nodes.tsv` (optional; only for the "V identical to the 17:03 build" log line) | lattice-edges |
| `/mnt/linuxdisk/home/juanfraitu/families_falsemerge/` | `human2/genes.asm20.paf`, `human2/genes.regions`, `human2/guided.*`; `lit/aj_dev/refseq_e1.*`; `lit/aj_ho/refseq/{all.paf, nodes.tsv, nodes.tsv.names.tsv, e0.*, e1.*}` (the two E1 catalogs: gene-body PAFs, keys, E0/E1 loci and clusters) | corrected-tables, layer-order, lattice-edges, lattice-check-c2 |
| `winloci_data/` | `hgnc/hgnc_complete_set.txt`; `soto_replication/soto_gene_to_families.tsv`; `Reference/chm13v2.0_RefSeq_full.gff.gz` | truths, Soto mapping, expression |
| `_from_wsl/human_val/human_testis.t2t.bam` | the testis Iso-Seq library above (library 1) | expr-recount, lattice-expr |
| repo | `docs/lit_subclusters_npip_tbc1d3_truth.tsv`, `bench/soto/soto_famCN_S1C.tsv` | corrected-tables, Soto mapping |

Tools: `samtools` (on PATH); numpy and scipy (the scorers); the `mcl_port` Rust bin, called through `bench/lib.py`
(layer-order REFINE; `RUSTLE_MCL_PORT_BIN`); `bench/guided_pipeline.py` (`gene_body_chains`, lattice-check-c2);
`bench/truth.py` (`excluded`, `edges_from`, `pair_hsps`).

### Soto 2025 replication substrate (ledger §6ie–§6ip; `REPRODUCE.md` §5a)

`bench/soto/soto_replication.py` reads these. The in-repo inputs are `bench/soto/soto_famCN_S1C.tsv`,
`soto_parCN_S1E.tsv`, `acro_extra_anchors.tsv`, the frozen edge tables `shared_exons_2334_finalhuman.tsv` (SEDEF
walk) and `shared_exons_5154_exon_mapback.tsv` (Soto's exon map-back, 2026-09-29), and the frozen DEV / HELD-OUT
split `soto_split_2026-09-29.tsv`. They are enough for `genesets`, `cluster` (both rules), `dennislab`, `score` and
the S1C rung of `ladder`.

| where (`/mnt/linuxdisk/home/juanfraitu/winloci_data/`) | files | used by |
|---|---|---|
| `soto_replication/` | `final_human_clean.bed`: CHM13 v2.0 SEDEF, 34 columns, 88,756 rows. The user-supplied `final_human.bed` with its trailing header row stripped (§6ip) | `edges` |
| `soto_replication/` | `final_v1.bed`: CHM13 v1.0 native SEDEF WITH CIGARs (col 33), 34 columns, 151,759 rows, identity in col 21. User-supplied 2026-09-28; strip the trailing `#chr1 ...` header row to `final_v1_clean.bed` before use. `edges --native-v1` skips the v2.0->v1.0 liftover for this file (docs/archive/2026-09/SOTO_REPLICATION_STATUS_2026-09-28.md) | `edges --native-v1` |
| `soto_replication/` | `cat_v4.bed`: CAT v4 transcripts (CHM13 v1.0, 37 columns, gene id in column 19), the BED dump of the `cat_v4.bb` beside it (chr21 spot check: the same 2,912 records) | `edges`, `curate`, `famcn --interval` |
| `soto_replication/` | `sd98_v1.bed`: Soto's SD98 regions, the merged UCSC CHM13 v1.0 `sedefSegDups` track at `$24 >= 0.98` (817 autosomal regions, 97,797,568 bp; no chrX/Y) | `curate --sd98-bed`, `edges --exon-mapback`, `famcn --interval` |
| `soto_replication/` | `t2t-chm13-v1.0.fa.gz` (+ `.fai`, `.gzi`): the CHM13 v1.0 genome (no chrY), samtools-indexed; the exon map-back's query sequences and mapping target. A prebuilt default-parameter `minimap2 -d` index (7.4 GB, 86 s / 12 GB to build) is at `/mnt/linuxdisk/tmp/rustle_figures_dev/soto_reconcile/exon/idx/t2t_v1_default.mmi` (`--mm2-index`; scratch, regenerable) | `edges --exon-mapback` |
| `soto_replication/` | `soto_{1793,2334}_geneset.tsv` (hand-made before wave 7; `genesets` now derives the same gene/biotype sets from S1C), `shared_exons_1793_final.tsv` (§6if input to `dennislab`), and the frozen outputs `replicated_families_2334_{median,mean}_finalhuman.tsv`, `replicated_families_dennislab_{mean,median}.tsv` | checks |
| `soto_replication/` | `famcn_ours_all.tsv` (2026-08-01: our WSSD famCN of the 5,154 autosomal SD98 genes over their merged CAT v4 exons, first 10 SGDP tracks, CRLF line ends; = `famcn --interval exons --samples 10`) and `famcn_ours_allwssd.tsv` (2026-09-29, sha1 11daa3ce: columns `famCN`/`famCN_mad`/`n_samples` = 268 tracks over merged exons, `famCN_269` = the outlier kept, `famCN_sotoiv`/`n_sotoiv_rows` = Soto's interval, gene body ∩ SD98; = the paste of `famcn --interval exons --samples all`, `... --outlier ''` and `--interval sd98 --samples all`, byte-identical) | `cluster --pair-mad --famcn`, `ladder --famcn-ours` |
| `soto_wssd/` | 271 per-sample `*_wssd.bb` WSSD copy-number tracks (CHM13 v1.0) = the UCSC hub listing: 269 SGDP (`LP…`/`SS…`, LP6005442-DNA_A08 among them — the sample Soto's code drops) + `chm13_wssd.bb` + `hg38_wssd.bb`; fetched by the `fetch.sh` beside them (`BASE_URL` in the module) | `famcn --wssd-dir` |

Tools: scikit-learn (optional; a stdlib ARI is used when absent), numpy and scipy for `score` / `ladder`; pyBigWig (the
miniforge python) for `famcn --interval` (`bigBedToBed` serves only the `--intervals` mode); samtools and minimap2
2.30 for `edges --exon-mapback`.

#### Assembly parCN (`bench/soto/parcn_assembly.py`; `PREREG_soto_parcn_assembly_2026-09-29.md`, register 1171-1174)

| where | files | used by |
|---|---|---|
| `winloci_data/` | `chm13v2.0.fa` (soft-masked, `.fai`): the k-mer reference (chrY excluded at count time = v1.1 content); `Reference/chm13v2.0_RefSeq_full.gff.gz`: the 300 control genes | `regions`, `kmers`, `count --exclude chrY`, `edit-depth` |
| `winloci_data/` | `GCF_028858775.2_NHGRI_mPanTro3-v2.0_pri_genomic.fna` (chimpanzee), `GCF_028885625.2_NHGRI_mPonPyg2-v2.0_pri_genomic.fna` (orangutan): haploid primaries, counts x 2 | `count` |
| `~/gorilla_haps/` | `mat.fa`, `pat.fa` (mGorGor1 v2.0 haplotypes): counted separately, summed for the diploid famCN | `count` |
| `/mnt/linuxdisk/tmp/rustle_figures_dev/soto_parcn_asm/` (scratch; the 09-29 run) | `genomes/hg002v1.1.fasta.gz` (HG002 v1.1, MAT + PAT + chrM, 47 records); `work/regions.tsv`, `Q.u64` (17,538,361 canonical 30-mers), `pos.npz`, `cand{0,1,2}.u64`; `counts/{chm13noY,hg002,ggo_mat,ggo_pat,ptr,ppy}.i32` (exact counts per Q entry, the C counter `kc30`) and `counts/ed{0,1,2}.u32` (edit depth per candidate, `kn30`); `results_*.tsv`, `summary.json` | `analyze` (reads the counts as they are; `count` / `edit-depth` regenerate them, slowly) |

### Derived working substrates

Built under `/mnt/linuxdisk/home/juanfraitu/bakeoff/`, one directory per chromosome, each holding
`chrN.bam`, `chrN.fa`, `chrN_ref.gtf` and the tool arms:

| directory | library | note |
|---|---|---|
| `human_chr{20,11,7,14,5,9}` | `human_testis.t2t.bam` | the §6p8-§6q6 six-chromosome panel |
| `a119b_chr20` | `A119b.t2t.bam` | §6q7 human |
| `ggo_NC_073244.2` | `GGO_mm.bam` | §6q7 gorilla |

```sh
samtools view -@3 -b <library>.bam <contig> -o chrN.bam && samtools index chrN.bam
samtools faidx <genome>.fa <contig> > chrN.fa && samtools faidx chrN.fa
```

### DENOVOFAM truth files, re-downloaded on Fritz (2026-10-29)

`bench/denovo_eval/famtruth.py` reads them from the laptop paths unless `DENOVO_CAT_GFF`, `DENOVO_CAT_TSV`, `DENOVO_PARALOGS`
and `DENOVO_GGO_GFF` are set (plus `DENOVO_HGNC` for the HGNC gene groups). On Fritz they live in `~/data/denovo_eval/`:

| file | source | note |
|---|---|---|
| `chm13v2.0_gencode.genes.gff3` | `s3://human-pangenomics/T2T/CHM13/assemblies/annotation/chm13.draft_v2.0.gene_annotation.gff3` (4.0 GB), gene lines only | the loader reads only `gene` lines (`gene_id`, `source_gene`, `collapsed_gene_ids`) |
| `chm13v2.0_CAT_Liftoff.genes.tsv` | the cluster bundle (`rustle_data/annotation/`) | unchanged |
| `paralogs.tsv` | Ensembl BioMart, release 116, dataset `hsapiens_gene_ensembl`, attributes `ensembl_gene_id`, `hsapiens_paralog_ensembl_gene`, `hsapiens_paralog_orthology_type`, `hsapiens_paralog_subtype`, one query per chromosome (`~/data/denovo_eval/fetch_paralogs.sh`) | the laptop export (3.3M rows) was an earlier release; row counts may differ |
| `GGO_genomic.gff` | the bundle's `GGO_genomic.gff.gz`, decompressed | |
| `hgnc_complete_set.txt` | `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt` (2026-10-29) | `pairjudge.py`, `cdsseed.py` and `exon_rule_judge.py` read it from `DENOVO_HGNC` (laptop default `/mnt/linuxdisk/tmp/hgnc/`) |

### Docs archive

Closed studies: `docs/archive/2026-09/`, `docs/archive/2026-10/` (`merged/` removed 2026-11-08, see `MERGED_REMOVED.md`). `docs/archive/2026-11/` holds the verbatim pre-compaction copies (2026-11-01) of the ledgers, the register and the definition docs (`LEDGER_*.md`, `families_ledger.md`, `NEGATIVE_RESULTS_REGISTER.md`, `seeded_family_definition.md`, `copy_assignment_definition.md`, and the living docs); every ledger citation of a dataset above resolves there in full.

### Assembly products (2026-11-02)
`PREFIX.gtf` is the assembly the later stages read (families, assign); `PREFIX.families.gtf` is it without bridge transcripts (the
families input). `PREFIX.final.gtf` is the assembly to look at and compare with other tools: the same run plus the end layers
(single-exon models from end clusters, on by default since row 2603; median 5' ends and 3' UTR extension, opt-in; registers 1487-1489), produced by a parallel second run so the
families input is unchanged (registers 1490 / 1491; `docs/archive/2026-11/PREREG_assembly_ends_2026-11-01.md`). `RUSTLE_ASSEMBLY_LAYERS=off` skips it.
A fourth layer drops models whose intron chain is a strict sub-chain of another model (`--polish-subchain drop`, register 1498:
contained share 10.1% -> 5.4% vs RefSeq, complete matches -0.44%); `RUSTLE_FINAL_SUBCHAIN=off` keeps them.
Side files of `all` since 2026-11-14, read by no stage: `PREFIX.earlyends.gtf` (`PREFIX.gtf` plus nested early polyA ends, rows 1721 / 1722,
`RUSTLE_EARLYENDS=0` off) and `PREFIX.capstarts.gtf` (`PREFIX.gtf` plus nested starts with a capped read cluster, rows 1717 / 1720,
`RUSTLE_CAPSTARTS=0` off; not written for a library without cap G). `assemble` also runs `utilities check-reads`, a warnings-only check
for untrimmed polyA tails and unoriented reads. Summary: `ASSEMBLY_ENDS_2026-11-14.md`.
Ambiguity report (2026-11-15, descriptive): `tools/family_ambiguity.py BAM.as_table.tsv PREFIX.fam.copies.tsv OUT [SKIP.txt]` writes
`OUT.ambiguity.{families,copies}.tsv` (molecules with primary MAPQ < 10, exact AS tie, rival within 10 AS; `dark` = >= 10 molecules
and >= 0.9 MAPQ < 10). The same question on the read classes of stage `copies` (2026-12-07, descriptive, called by no stage):
`tools/family_read_classes.py PREFIX.copies.copies.tsv PREFIX.copies.merged_counts.tsv OUT.tsv` (reads, shared, contested, ambiguous share,
shared reads tied with a locus outside the family); to be folded into the family report (`annot_utils family-report`, `src/family_report.rs`) as columns later (user). A119b tables: workspace `ambiguity/a1.ambiguity.*` (`a1.nosat.*` there was made with the full censat
list and is stale). `tools/gtf_exclude_bed.py IN.gtf BED OUT.gtf` drops genes with >= half their exon bases in the BED; the
families stage calls it when `RUSTLE_FAMILIES_EXCLUDE_BED` is set (opt-in, row 1749).

SD label on family pairs (default side table since 2026-11-15, rows 1755 / 1756): `families` writes `PREFIX.fam.sdcore.tsv` when a
SEDEF BED with CIGARs is set (`RUSTLE_SDCORE=0` = off): one row per pair of copies of one family that share a SEDEF pair, `sd_core = 1`
when that pair holds both and aligns exon onto exon. Enriched for true pairs, not confirmed (HG002 0.795 true vs 0.627 for other family pairs).

Opt-in family graph view (2026-11-14): `tools/rustle_pipeline.sh exonmap --out PREFIX` after `families` writes
`PREFIX.fam.exonmap.{columns,map}.tsv` and `PREFIX.fam.exonmap.gfa/<family>.gfa` + `<family>.colours.csv` (one GFA 1.0 per
family: segment = exon column tagged `CL:Z:core|accessory|private` and `NC:i:` loci, one path per paralog locus; no sequence).
It is a view of the families (row 1595, `LEDGER_FAMILIES.md` last section); since 2026-12-14 the stage runs `annot_utils exon-map` and `exon-map-gfa` (`src/exon_map.rs`, byte-identical to the removed `tools/exonmap.py`).

### Single-exon models from end clusters (default since 2026-12-22, row 2603)
**What it is for.** Before this layer Rustle found few genes without introns: 0.09 to 0.37 of the expressed ones, StringTie 0.24 to
0.47. The layer brings it level with the other assemblers there. On by default since 2026-12-22 (user);
`RUSTLE_FINAL_END_LAYERS=none` gives the earlier `PREFIX.final.gtf`. Unset means `RUSTLE_FINAL_END_LAYERS=monomodel` and
`RUSTLE_MONO_RULE=fallback,either,nested,min200`; an empty `RUSTLE_MONO_RULE=` is the bare rule of register 1489. Runs made before that day
are assembled again when resumed: do not compare their single-exon counts with newer ones. "Default" in the table and text below
is the default BEFORE the change.

**What it does,** per contig and strand, in the run that makes `PREFIX.final.gtf` (`mono_models_floor` in `src/copy_assign_bin.rs`):
1. Unspliced primary reads that start within 50 bases and end within 50 bases of each other form a cluster; 3 reads are needed
   (`RUSTLE_MONO_MIN_READS`). The model runs from the median start to the median end.
2. A cluster touching an exon of a spliced transcript on its strand is dropped.
3. `either`: it is dropped when its 3' end is internally primed AND has no poly-A signal (without the word: when either is so).
4. `min200`: it is dropped under 200 bases, StringTie's default minimum (`-m 200`).
5. `nested`: it is dropped when it lies inside a longer cluster model (50 bases slack), whatever its read count: a piece of the same molecule.
6. `fallback`: the default's own single-exon models stay (under 20 kb) where no cluster model overlaps them.
Cluster models carry `mono_model "cluster"` and a `MONO_...` id. Only `PREFIX.final.gtf` changes; `PREFIX.gtf` and
the stages that read it (families, copies) do not see these models.

**How it was measured.** Genes: annotated single-exon genes and processed pseudogenes with 10 or more unspliced primary reads, so no assembler takes
part in the choice. Found = a single-exon model on the same strand, overlapping at least half of the gene and half of the
model. R = share of the genes found; P = share of a tool's single-exon models that match an annotated one. On par = R and P both at or above the median of
StringTie `-L`, FLAIR `--allow_paralogs` and IsoQuant `--use_secondary`. The bars were written down before the runs, and no
single-exon rule had been scored on these nine libraries. Cells are R / P.

| library | `min200` in the run | genes | default before | this setting | StringTie | FLAIR | IsoQuant | transcript precision, default -> setting | StringTie's |
|---|---|---|---|---|---|---|---|---|---|
| chimpanzee testis | no | 239 | 0.372 / 0.2924 | 0.665 / 0.2216 | 0.427 / 0.1320 | 0.741 / 0.0240 | 0.004 / 0.0435 | 42.1 -> 41.6 | 34.7 |
| bonobo testis | no | 231 | 0.286 / 0.3680 | 0.459 / 0.2275 | 0.290 / 0.1088 | 0.550 / 0.0263 | 0.000 / 0.0000 | 34.1 -> 33.9 | 27.9 |
| Bornean orangutan testis library | no | 451 | 0.231 / 0.0802 | 0.452 / 0.0750 | 0.392 / 0.0583 | 0.614 / 0.0119 | 0.004 / 0.0230 | 21.9 -> 21.5 | 16.4 |
| Sumatran orangutan testis library | no | 493 | 0.276 / 0.1270 | 0.400 / 0.0761 | 0.343 / 0.0783 | 0.497 / 0.0144 | 0.002 / 0.0606 | 26.9 -> 25.7 | 22.9 |
| gorilla KB3781 fibroblast | yes | 241 | 0.199 / 0.4354 | 0.523 / 0.2503 | 0.448 / 0.1155 | 0.631 / 0.0159 | 0.000 / 0.0000 | 39.5 -> 39.2 | 37.6 |
| chimpanzee AG18354 LCL | yes | 278 | 0.176 / 0.3156 | 0.500 / 0.1788 | 0.421 / 0.0449 | 0.590 / 0.0077 | 0.000 / 0.0000 | 38.7 -> 38.3 | 35.3 |
| bonobo PR00251 fibroblast | yes | 816 | 0.087 / 0.0642 | 0.206 / 0.0386 | 0.244 / 0.0086 | 0.303 / 0.0025 | 0.000 / 0.0000 | 25.1 -> 23.7 | 15.6 |
| Bornean AG05252 fibroblast | yes | 342 | 0.199 / 0.1441 | 0.415 / 0.1021 | 0.354 / 0.0215 | 0.538 / 0.0059 | 0.000 / 0.0000 | 35.1 -> 34.4 | 28.9 |
| Sumatran AG06213 fibroblast | yes | 248 | 0.250 / 0.5016 | 0.528 / 0.2512 | 0.472 / 0.1149 | 0.633 / 0.0207 | 0.000 / 0.0000 | 39.5 -> 39.2 | 38.3 |

On par on 8 of 9 (4 of 4 in the first test, 4 of 5 in the second; the bar was 3 of 4 and 4 of 5). `min200` was added between the
two tests; applied afterwards to the first four it loses no gene. Spliced intron chains are identical to the default's in all
libraries, wall time 0.97 to 1.05 x. Development samples (R / P, without `min200`): A119b 0.093 / 0.036 -> 0.396 / 0.043, HG002
0.098 / 0.253 -> 0.380 / 0.090, OR6737 0.301 / 0.330 -> 0.644 / 0.250. Spike-ins (mouse ES, cortex): wrong models 2 and 0 as in the
default, unspliced SIRVs found 20 and 19 of 23 (default 15 and 15). Single-exon copies of the Compara families on A119b: 9 -> 33 of
54 (StringTie 22, IsoQuant 28, FLAIR 43; length filter applied afterwards).

**What to know.**
- Most added models match no annotation: P is 0.04 to 0.25. They are not shown to be wrong, and not shown to be real.
- Transcript-level precision falls by 0.2 to 1.4 points on the nine libraries and by 1.6 on mouse ES (34.3 -> 32.7, StringTie 36.0).
- The median is a mild bar here: IsoQuant reports almost no single-exon model on these libraries. Against the mean of StringTie
  and FLAIR alone, R also misses on Sumatran testis (0.400 v 0.420).
- FLAIR finds more of these genes in every library, at 5 to 23 times lower P.
- It misses on bonobo PR00251 fibroblast. There 56 % of the genes called expressed have reads that do not outline the gene (ragged ends, another extent, the other
  strand; 20 % in the chimpanzee LCL), so 10 reads is a weak sign of expression in that library. The rule was not changed to pass it.
- Untested: together with `RUSTLE_UNSPLICED_BY_STRAND=1` (row 2517) or `RUSTLE_FAMILY_MEMBERS=1` (row 2605, family members only), and nanopore reads.

**Why earlier rows said no.** Rows 2378, 2379, 2382, 2386 compared such arms with Rustle's own default, not with other tools, and
row 2379's arm made 426 wrong spike-in models on mouse ES. All of those were pieces inside a longer cluster, which `nested`
removes. That arm's P was also too high: several pieces of one gene each counted as a correct model.

### Scoring any species (2026-11-02)
Scorer default since 2026-11-14: pairs of two annotation ids of one gene (same symbol, row 1530) are set aside
(`ignored_same_symbol`) in `pairscore.py` and `protedge_step0.py` without a switch; `PAIRSCORE_SAME_SYMBOL=count` restores the old
counting, and the last two columns `precision_raw` / `recall_raw` always give it.
`famtruth.py`, `pairscore.py`, `seqscore.py` load genes through `famtruth.load_genes`: `--species human` = CHM13 CAT (`DENOVO_CAT_GFF/TSV`);
presets `gorilla` (`DENOVO_GGO_GFF`) and `hg002` (`DENOVO_HG002_GFF` + `DENOVO_HG002_XREF`); any other name needs
`--annotation GTF|GFF3[.gz]` (format sniffed: GTF, Ensembl GFF3, RefSeq-style GFF3). `--ids symbol` (default) maps genes to human
Ensembl ids by symbol, so the human Compara table applies; `--ids own` uses the genes' own Ensembl ids with that species' Compara
paralogue export (`--paralogs`, any 4-column BioMart export) and `--level` as a comma list of taxa (`'Mus musculus,Murinae'`).
No script carries a machine path default: unset inputs exit naming the variable. Test: `bench/denovo_eval/test_famtruth_load.py`.

### Multi-sample runs (2026-11-02)
`tools/rustle_pipeline.sh all --bam a.bam,b.bam [--samples A,B] --fasta G --out PREFIX ...` (a comma in `--bam` hands the run to
`tools/rustle_samples.sh`; one BAM is unchanged). BAMs: same genome (@SQ), indexed, no shared read names. Products: PREFIX.pooled.bam,
the usual assembly / families on it, `PREFIX.samples/<S>.assign.*` per sample on the shared catalog (copy_assign
RUSTLE_SHARED_CATALOG=1: a copy silent in one sample is allowed), `PREFIX.counts.tsv` (transcript x sample read counts, a read
compatible with k transcripts adds 1/k; `utilities sample-counts`), `PREFIX.copy_counts.tsv` (copy x sample reads, abundance).
`pool` builds only the pooled BAM; `copy-table --samples A,B --out PREFIX` rebuilds the copy table. v1 refuses --candidates,
--legacy-catalog, --as-table, --to, --from and runs no flag stage. r1503 (A119b + HG002, chr17+chr19): pooled finds 29% more
exact RefSeq chains, chain precision 20.2 vs 22.0-25.9 alone: more sensitive, not more precise.

### copies contested tables and haplotype truth (2026-11-03)
Workspace `/anvme/workspace/v138da13-rustle/` (expires 2027-01-31; `ws_extend`): `copies_contested/{A119b.t2t,HG002_kinnex.t2t,GGO_mm,KB3781}.molecules.tsv` (`as_table` with columns 7-17: best/second/primary ms, MAPQ, splice shape, best-AS rival, positions; one `#as_table` line, no column row), `copies_contested/KB3781.records.tsv` (every primary and secondary record: name, secondary, chrom, pos, end, AS, ms, spliced; 34.8M records, 2.2 GB) and its by-name sort, `copies_contested/haps/KB3781.{mat,pat}.mmi` (Jim's haplotypes for `haplotype_truth.py`), runs `copies_mstie/` (r1509/1510/1514 assignments, `truth_all10/hits.tsv`, `*.strict_dump.tsv`), `copies_contested/r1511/`, `copies_pool/` (r1513 arms, `GGO.splice.mmi`). KB3781 fibroblast reads are Jim's (the mGorGor1 individual), so his haplotype assemblies are the read-level truth. Sbatch files and logs: `~/copies_contested/`.

### SEDEF SD calls on Fritz (2026-11-08; register 1580-1581, `--sd-damp-bed`)

All under `/anvme/workspace/v138da13-rustle/` (workspace expires 2027-01-31; `ws_extend`). SEDEF BEDs have 34 columns:
pair coordinates in 1-6, identity (`fracMatch`) in 21, CIGAR in 33, and a trailing `#chr1 start1 ...` header line, which
`SdPairs::from_bed_str` skips.

**Families default (user decision 2026-11-09):** SD damping is on whenever a genome's SEDEF BED is given:
`tools/rustle_pipeline.sh` with `RUSTLE_SEDEF_BED=<file below>` (factor `RUSTLE_SD_DAMP`, default 0.25; 1 = off), or with
the file linked as the sidecar `<FASTA>.sedef.bed`, used when the variable is unset (`RUSTLE_SEDEF_BED=` turns it off;
CHM13's is linked at `~/data/chm13/chm13v2.0.fa.sedef.bed`), or
`mcl_families --sd-damp-bed <file>` directly (`--sd-damp` defaults to 0.25 with a BED). `RUSTLE_SEDEF_BED=sdscan` (opt-in, 2026-12-16) uses the genome's own `utilities sd-scan` BED instead, for genomes with no SEDEF build (section below). Human CHM13 runs use
`final_human.bed`, gorilla runs `gorilla/final.bed`, HG002 runs `hg002pat/final.bed`.

**SD context label (row 2480, default 2026-12-18, user):** with the same BED, `all` runs stage `sdcontext` after `copies`
(`tools/sd_context.py`): each family gets `sd_borne` / `own_diagonal` / `tandem_array` / `no_unique_match` / `mixed` / `NA`
in `PREFIX.fam.sd_context.tsv` and as the last column `sd_context` of `PREFIX.copies.families.tsv`. A label only; no family
changes. No BED = the stage is skipped. `RUSTLE_SD_CONTEXT=0` turns it off, `=1` makes a missing BED an error.
Long-unit arrays (rDNA, the chrY TSPY array) are read as `tandem_array` by a second, 100 kb tandem window (row 2489, adopted
by the user 2026-12-18 although it failed one bar: bonobo TSPY, spread over ~13 Mb, reads `mixed`).

| genome | file | provenance |
|---|---|---|
| CHM13 v2.0 | `sedef_dl/incoming/sedef_send/final_human.bed` (88,756 pairs, md5 2cd7d079...) | user-supplied (croc 2026-11-07), SEDEF v1.1 `sedef.sh` defaults on soft-masked chm13v2.0.fa (Penn State Roar); `sedef_send/sedef_provenance.txt` |
| CHM13 v2.0 (UCSC) | `sedef_dl/chm13v2.sedef.bed` (83,516 rows; identity col 24, partner cols 10-12) | UCSC hub bigBedToBed; NOT the same call set as above (the native file is the one used) |
| gorilla mGorGor1 v2.0 (GCF_029281585.2, KB3781) | `sedef_dl/gorilla/final.bed` (253,029 pairs, md5 991ed343...) | user-supplied, SEDEF v1.1 on GGO.fasta; contigs match `~/work/jfim/rustle_data/genomes/GGO.fa` |
| HG002 paternal (`~/data/hg002/hg002.pat.fa`) | `sedef_build/hg002pat/final.bed` | built here 2026-11-08: SEDEF 1.1 (github vpc-ccg/sedef tag 1.1) rebuilt per node in `$TMPDIR`, `sedef_build/sedef_notime.sh` (= `sedef.sh` with `/usr/bin/time`, `--bar` and the awk command generation removed, and `grep -r`/`find` instead of globs over 264,714 seed logs); seeding 56 min on 72 cores; 41 align buckets OOM-killed at 72-way and rerun 8-way (`job_retry_killed.sh`, `job_resume.sh`). HG002 is soft-masked less than CHM13 (50 Mb slice 37% vs 59% lowercase). This build's rows carry one extra field and no header line: identity (`fracMatch`) is column **22**, CIGAR 34 (pair coordinates still 1-6). 714,007 pairs; 4 chr9-satellite candidates > 1-5 Mb dropped (row 1580 amendments 2-3) |

### sd-scan: the Rust SEDEF/BISER port (2026-12-16; branch `sdscan-v5`, built on Roar)
`utilities sd-scan --genome G.fa --out PREFIX --threads 8` -> `PREFIX.sd.bed` in SEDEF's 34-column format (CIGAR), plus
pairs / blocks / anchors / segments / families / duplicons; pipeline stage `sd` caches it per FASTA md5 + version key.
Stages: 2 kb window sketches (k 16, 256 hashes, >= 40 shared, k-mers > 1,000 copies skipped) -> chain per diagonal
(masked-only blocks within 15 kb kept) -> refine (SEDEF-like extension, same-diagonal piece merge, tandem cap 128,
pairs < 100 unmasked bases = `repeat`) -> **masked pass** (BISER's masked-space search; pairs < 1 Mb apart, copy-length
ratio < 2, mapped back to genome coordinates and appended; `--no-masked-pass` off) -> decompose.

| version | whole CHM13 BED vs SEDEF recall / precision | wall / peak (8 threads) | held-out damping (`mcl_families --sd-damp-bed`) |
|---|---|---|---|
| v5.2 | 0.733 / -- | 47 min after a byte-identical speed round | families lost 15/61/56/12 PASS |
| v5v (upper reach 15 kb) | 0.748 / 0.934 | 56 min / 58 GB | 15/55/53/12 PASS |
| **v6 masked pass (124a312a, default)** | **0.880 / 0.908** (gorilla 0.813 / 0.883) | **~60 min / 60 GB** | r2316 pairs together 0.9905; lost r2008 12, r2316 43, r2357 9 (bars 13/52/10) PASS |

User decisions 2026-12-16: masked pass default; `RUSTLE_SEDEF_BED=sdscan` opt-in (a4e277fe; checked on chrY only:
stage-sd BED identical to the direct run, cache hit on rerun); speed target 34 min / 48 GB closed at ~60 min / 60 GB.
Not run yet: `families` end to end with the switch. Logs `ws/sdscan_2026-12-15/SDSCAN5.md` (Roar; copy in group storage
`/storage/group/kdm16/default/jxi21/fritz/ws/sdscan_2026-12-15_roar/`, with HANDOFF.md, BEDs and frozen binaries).
Negative, step 0 of a genome-only k-mer copy-number repeat mask (`ws/kmask_2026-12-16/PREREG.md`): STOP on gorilla dev,
no setting passed (coding exons labelled dispersed >= 6% vs 2%, SD sequence >= 26% vs 5%, precision <= 0.70).

### Repeat and protein annotation for tie groups (2026-11-10; register 1607, 1611)
Under `/anvme/workspace/v138da13-rustle/annot/`:

| file | source | used by |
|---|---|---|
| `dl_rmsk/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed` | T2T CHM13 RepeatMasker | `tie_groups.py build ... RMSK_BED:0.5` (human) |
| `dl_rmsk_ggo/GGO.repeatMasker.bed` | UCSC GenArk `GCF_029281585.2.repeatMasker.out.gz`, converted (NCBI ships no `rm.out` for this assembly) | same, gorilla |
| `dl_gencode/gencode.v47.pc_translations.fa.gz` | GENCODE v47 protein translations | `bench/famcmp/protein_truth.py` -> `r1611/ens_map.tsv` (`DENOVO_GGO_ENS_MAP`) |

Run directories: `r1603/` (A119b arms, `recs.bam` 26.6 GB, `recs.slim.tsv`), `r1610/`, `r1611/` (gorilla OR6737). SEDEF files: see the section above.

### Placement rows 1642-1650: truth sets, references, tools (2026-11-12)
- **HG002 read-level haplotype truth** (new): workspace `r1644_hg002_unspliced/`: `mat.fa` (HG002.mat.cur.20211005,
  GCA_021951015.1, NCBI datasets download 2026-11-12; pat = `~/data/hg002/hg002.pat.fa`), `mat.mmi` / `pat.mmi`
  (`minimap2 -x splice:hq`), `hg.molecules.tsv` (extended `as_table` of `hg002.pat.bam`), `ms10.*` (37-family
  `copy_assign --tie-ms 10` panel), `truth/hits.tsv`, `dump.tsv` (slack-0 verdicts incl. OUTSIDE rows), `job.sbatch`
  (the whole recipe, 56 min on one node). About 31 GB.
- **KB3781 set as molecules**: `r1642_exonplace/{pof_panel,pof_heldout}.dump.tsv` (r1514 dumps + OUTSIDE rows; the
  decidable part is byte-identical to `copies_mstie/pof_*.strict3_dump.tsv`), `reads.fa` (2,989 reads).
- **References**: `r1643_multiiso/ref.fa` (per copy: catalog model, assembled transcripts on that locus, unspliced
  span); `r1647_kallisto/{kb,hg}.ref.fa` (the same + all other assembly transcripts named OTHER) with `{kb,hg}.idx`
  (kallisto k 63).
- **Tools**: kallisto 0.52.0 = `~/.pixi/detached-envs/rustle-7434162673922408322/envs/sqanti3/bin/kallisto` (accepts
  `-k 63`, has `bus --long`; no bustools: `kallisto_place.py` parses `output.bus` + `matrix.ec`); oarfish 0.11.0 added to
  the workspace `alnenv` pixi env; GraphAligner 1.0.20, seqwish, vg in the `graph` env (GraphAligner has no splice mode).
- Outputs per row: workspace `r1642_exonplace/`, `r1643_multiiso/`, `r1644_hg002_unspliced/`, `r1647_kallisto/`,
  `r1648_oarfish/`, `r1649_graph/`, `r1650_kallisto_or/`.

Cell-line Iso-Seq of the T2T individuals (2026-11-15 / 16; table and method in `docs/APE_SAMPLES_2026-11-15.md`): workspace `reads/{PPY/PPY_AG05252_fib,PAB/PAB_AG06213_fib,PPA/PPA_PR00251_fib,PTR/PTR_AG18354_lcl}_mm.bam` (+ `.bai`, `.as_table.tsv`), source FASTQ `STEM.flnc.fastq.gz` beside them, default assemblies `cellline_asm/STEM/`; bonobo PSU reads and the merged BAM `reads/PPA/PPA_PR00251_fib_{psu,all}_mm.bam`. Row 1759 outputs `r1759_cluster2/`.

---

<!-- chapter 6: formerly REPRODUCE.md -->

## Reproduce

What to install, what to run, and what number should come back. Substrate provenance is in
the chapter "Datasets" of this file; what each script is for is in its chapter "Scripts".

⚠ **This is not an assembler project.** The assembly-only mode below is the substrate the thesis
objectives stand on, not the contribution — see `README.md` and `docs/METHOD_PSEUDOCODE.md`.

⚠⚠ **`RUSTLE_JUNCTION_MAJORITY` default flipped to ON 2026-09-21** (register row 960;
`docs/archive/2026-11/LEDGER_FAMILIES.md:200 (IDEAL_CHROMOSOME_SIM_2026-09-21.md)` §10–11; `bench/CHR16_JUNCTION_MAJORITY_ARM.md`). A non-canonical
splice junction no longer discards an otherwise-canonical, well-supported transcript outright. Every
number quoted below that does NOT explicitly set `RUSTLE_JUNCTION_MAJORITY=1` in its own command (i.e.
most of §4's "Expected numbers") was measured under the OLD strict default and has not been re-run under
the new one — set `RUSTLE_JUNCTION_MAJORITY=0` to reproduce those numbers exactly.

### 1. Build

Follow README.md "Install": pixi is the only thing to install, the `full` environment brings Rust, the C compiler, minimap2,
samtools and the rest. `pixi run -e full build` puts the binaries in target/release/, where the driver looks;
`pixi run -e full test` runs the whole suite (outside pixi, tests that need minimap2 fail instead of passing silently).

On a WSL2 machine with a small VHDX, build onto the big disk instead:
```sh
export CARGO_TARGET_DIR=/mnt/<bigdisk>/rustle_target TMPDIR=/mnt/<bigdisk>/tmp
```

### 2. Third-party tools

None are vendored. The comparators (StringTie, gffcompare, BLAST, ...) are in the `bench` environment (`pixi shell -e bench`), FLAIR,
IsoCon and SQANTI3 in their own (`-e flair`, `-e isocon`, `-e sqanti3`).
⚠ `gffread` is not required — the `utilities gff-to-gtf` subcommand builds the per-chromosome reference GTFs.

### 3. Data

Nothing ships with the repo. Follow the chapter "Datasets" of this file to obtain a genome, its RefSeq annotation and one
aligned Iso-Seq BAM, then slice one chromosome:

```sh
samtools view -@3 -b <library>.bam chr20 -o chr20.bam && samtools index chr20.bam
samtools faidx <genome>.fa chr20 > chr20.fa && samtools faidx chr20.fa
target/release/utilities gff-to-gtf chm13v2.0_RefSeq_full.gff.gz chr20 chr20_ref.gtf
```

⚠ Two human libraries appear in the ledger and **their numbers are not comparable** (register row 867):
the six-chromosome panel uses `human_testis.t2t.bam`, the lab's tool comparison uses the ~6× deeper
`A119b.t2t.bam`. Our chr20 output is 658 transcripts on one and 5,844 on the other.

### 4. The assembly-only mode, and the polish

`--assemble-only` runs reads → skeletons → gate → loci → GTF and skips family detection and assignment
entirely. `--assembly-polish` adds the §6p8–§6q6 filters, which use **only** the emitted `reads "N"`
attribute — no reference, no annotation, so they are legal de novo.

```sh
# raw assembly (default: --assembly-polish none, byte-identical to the pre-polish emit)
target/release/copy_assign --assemble-only \
  --bam chr20.bam --fasta chr20.fa --region chr20:1-66210255 --out raw

# the shipped polish (2026-09-23 defaults: strict canonical junctions for the transcript product and the
# retained-intron filter at ratio 10 are ON by default under --assemble-only; both flags are shown explicitly)
target/release/copy_assign --assemble-only --assembly-junctions strict \
  --assembly-polish full --polish-isoform-fraction 0.02 \
  --polish-mono-shadow --polish-mono-quantile 0.82 --polish-ism-ratio 0.7 --polish-retained-ratio 10 \
  --bam chr20.bam --fasta chr20.fa --region chr20:1-66210255 --out polished

# ⭐ 2026-09-23 (§6zb): genome-wide in ONE process — the assemble-only path streams the BAM (no reads held,
# O(distinct chains) memory per contig) and polishes per contig, so no batch script is needed:
#   whole human A119b genome ≈ 2 GB peak; gorilla ≈ 1 GB. `--materialize-reads` restores the old path.
target/release/copy_assign --assemble-only --genome-wide \
  --assembly-polish full --polish-isoform-fraction 0.02 \
  --polish-mono-shadow --polish-mono-quantile 0.82 --polish-ism-ratio 0.7 --polish-retained-ratio 10 \
  --bam A119b.t2t.bam --fasta chm13v2.0.fa --out genome

# the 2026-09-22 output, byte-for-byte (majority-tolerated junctions, no retained-intron filter)
target/release/copy_assign --assemble-only --assembly-junctions majority --polish-retained-ratio 0 \
  --assembly-polish full --polish-isoform-fraction 0.02 \
  --polish-mono-shadow --polish-mono-quantile 0.82 --polish-ism-ratio 0.7 \
  --bam chr20.bam --fasta chr20.fa --region chr20:1-66210255 --out polished_0922

# high-recall levers (use on deep libraries; see the caveat below). Without the polish flags this is
# the raw high-recall arm; add them back for the polished one -- the two give very different counts.
RUSTLE_JUNCTION_MAJORITY=1 target/release/copy_assign --assemble-only --read-isoform-k 3 \
  --bam chr20.bam --fasta chr20.fa --region chr20:1-66210255 --out recall_raw

RUSTLE_JUNCTION_MAJORITY=1 target/release/copy_assign --assemble-only --read-isoform-k 3 \
  --assembly-polish full --polish-isoform-fraction 0.02 \
  --polish-mono-shadow --polish-mono-quantile 0.82 --polish-ism-ratio 0.7 \
  --bam chr20.bam --fasta chr20.fa --region chr20:1-66210255 --out recall_polished
```

#### Abundance and locus outputs (§6r5)

```sh
# add count-based cov + TPM to the GTF (default off; unset the GTF is byte-identical)
target/release/copy_assign --assemble-only --gtf-tpm ... --out run

# loci as BED, plus a one-to-one match against the annotation showing size agreement
target/release/utilities locus-bed run.gtf --out run --ref chr20_ref.gtf
#   run.loci.bed / run.ref_loci.bed / run.locus_match.tsv
```
**Since 2026-12-22 (row 2607, user) this holds for `PREFIX.gtf` only.** In `PREFIX.final.gtf` and `PREFIX.guided.gtf` the amounts come from
the BAM: `utilities gtf-tpm --bam` gives every primary read, a shortened one too, to the transcripts it fits (the EM of `sample-counts`) and
writes `count`, `cov` and `TPM = count / Σ count * 1e6`. `reads` stays the number of reads with the whole chain. `RUSTLE_GTF_COUNTS=0` = as before.

`TPM_i = reads_i / Σ reads * 1e6` — **not** length-normalised, because a long read is one molecule.
Measured against StringTie's TPM on chr20: count-based ρ 0.879, length-normalised 0.714. On chr20 our
median locus size ratio against the annotation is **0.994**, with 55.6% inside ±10% (StringTie 53.7%,
FLAIR 47.2%). Details: `bench/TPM_AND_LOCUS_BED.md`. Both tools are Rust binaries (§6r9), so nothing in this file needs Python.

Score any of them:
```sh
gffcompare -r chr20_ref.gtf -o cmp polished.gtf && cat cmp.stats
```

#### Expected numbers

**`human_testis.t2t.bam`, chr20** (188,864 records) — `polished` should give **658 mRNAs, 336 matching
intron chains, intron-chain 7.8/51.6, transcript 7.4/51.2**.

**`A119b.t2t.bam`, chr20** (1,104,846 records) — `polished` (2026-09-23 defaults) gives **5,522 mRNAs,
1,059 chains, 24.7/21.0, 23.2/19.2**; `polished_0922` gives 5,844 mRNAs, 1,064 chains, 24.8/19.9, 23.3/18.2
(`docs/archive/2026-09/PREREG_assembly_precision_levers_2026-09-23.md`: held-out gorilla precision 33.1 → 35.6 for −0.46% chains). `recall_raw` gives **20,699 mRNAs and 1,259 chains at 29.4/8.2** — past isoseq's
1,253 — while `recall_polished` gives 7,437 mRNAs and 1,101 chains at 25.7/16.4. Against the lab's arms
on the same BAM: StringTie 861 chains at 20.1/16.8, FLAIR 1,026 at 23.9/7.6, isoseq collapse 1,253 at
29.2/**3.0** from 64,384 transcripts.

**`GGO_mm.bam`, `NC_073244.2`** (473,231 records) — `polished` gives **4,063 mRNAs, 1,575 chains,
28.4/38.9, 26.6/38.8**, beating StringTie (1,374 at 24.7/37.0) and FLAIR (1,393 at 25.1/23.6) on every
metric. `recall_polished` gives **5,298 mRNAs, 1,688 chains at 30.4/31.9, 28.5/31.9 — which beats isoseq
collapse outright on every metric** (20,643 mRNAs, 1,655 chains at 29.8/9.0, 28.1/8.1).

Full tables: `bench/ASSEMBLY_POLISH.md`, `bench/LAB_DATASET_BAKEOFF.md`, `bench/SQANTI3_POLISH.md`.

⚠ **The polish is depth-sensitive.** `--polish-isoform-fraction` costs ~2 matching chains on the shallow
library and **65 on A119b chr20**; the mono floor and shadow rule are free on both. It was tuned on the
shallow library, and making it depth-aware is the top open item.

### 5. Family definition (the actual objectives)

```sh
# de novo family stage in ONE command (2026-09-23): loci from the assembled GTF, all-vs-all, MCL
# DEFAULT edge rule since 2026-11-09 (row 1593, what tools/rustle_pipeline.sh runs): exon sharing at inflation 2.0,
# plus --sd-damp-bed GENOME.sedef.bed when the genome has a SEDEF build (row 1580)
target/release/mcl_families --from-gtf run.gtf --fasta GENOME.fa --min-exonic-bp 1 --min-shared-exon-frac 0.0 --min-exon-share 0.5 --inflation 2.0 --out run.fam
# the coverage rule before 2026-11-09 (RUSTLE_FAMILY_EDGE_RULE=coverage), behind every family figure dated earlier:
target/release/mcl_families --from-gtf run.gtf --fasta GENOME.fa --min-exonic-bp 1 --min-shared-exon-frac 0.60 --out run.fam
#   (writes run.fam.loci.gff3 / .loci.fa / .loci.paf, then run.fam.clusters.tsv; the older two-step form:)
target/release/mcl_families --paf all_vs_all.paf --gff loci.gff3 --min-exonic-bp 1 --min-shared-exon-frac 0.60 ...
```
Score the resulting clusters against a family truth (sensitivity / precision / one-to-one bipartite F /
collapse — the standing reporting rule) with the native scorer, byte-identical to the retired
`bench/mode_family_score.py` including scipy's assignment tie-breaking:

```sh
target/release/family_score --clusters run.clusters.tsv --gff chr20_ref.gff --soto bench/soto/soto_famCN_S1C.tsv --chrom chr20 [--family NPIP]
```
⚠ `--min-shared-exon-frac` is **inert without `--min-exonic-bp 1`**. The RNA-level definition is
components of L3 at `w_98 >= 0.985`, with L4 (0.995) applied selectively; see
`docs/seeded_family_definition.md` §0★★ and ledger §6p0/§6p1/§6p5.

⚠⚠ **`--min-cov-shorter` default flipped 0 → 0.70 on 2026-09-29** (the user's decision; shipped opt-in in f2144faf,
register 1006/1014, `docs/archive/2026-09/PREREG_cov_shorter_adoption_2026-09-22.md`): a pair whose coverage of the LONGER locus fails
also passes at coverage ≥ 0.70 of the SHORTER locus's exonic length, with that coverage as its edge weight. Every
`mcl_families` number quoted in this file that does not name the flag was measured at 0 — **`--min-cov-shorter 0`
(driver `RUSTLE_MIN_COV_SHORTER=0`) reproduces it byte for byte** (proven on human_testis against a 3007c3d4 build).
Known regressions of the new default: NPIP in GUIDED mode, Soto F .833 → .800; semi-guided SD-region nodes, precision
.973 → .833 (register 1007/1009) — never use it with region nodes.

#### 5a. Soto 2025 family replication (concordance, not independent: register T15 / 858; ledger §6ie–§6ip)

The chain uses Soto's own famCN (S1C), CAT v4 genes and gene universe, so it measures **concordance** with Soto, and
the famCN leg is circular (register 858). In repo: `bench/soto/soto_famCN_S1C.tsv`, `soto_parCN_S1E.tsv`,
`acro_extra_anchors.tsv`, and `shared_exons_2334_finalhuman.tsv` (the frozen output of `edges`). Not in repo:
`final_human_clean.bed` (CHM13 v2.0 SEDEF, 88,756 rows, header stripped) and `cat_v4.bed` (CAT v4, CHM13 v1.0), under
`winloci_data/soto_replication/`.

```sh
S=bench/soto/soto_replication.py
python3 $S genesets --out-eligible g1793.tsv --out-full g2334.tsv
python3 $S edges --sedef final_human_clean.bed --geneset g2334.tsv --cat-bed cat_v4.bed \
    --extra-anchors bench/soto/acro_extra_anchors.tsv --out-shared shared.tsv        # 4,192 edges
#   (or skip it: bench/soto/shared_exons_2334_finalhuman.tsv is this step's frozen output)
python3 $S cluster --shared shared.tsv --geneset g1793.tsv --full-geneset g2334.tsv \
    --famcn bench/soto/soto_famCN_S1C.tsv --mad-statistic median --out rep_median.tsv
python3 $S score --predicted rep_median.tsv          # --truth defaults to bench/soto/soto_famCN_S1C.tsv
```
Expected (median / mean MAD): ARI **0.6959 / 0.6862**, exact 241/491 / 264/491, pair P/R/F1 0.841/0.595/0.697 /
0.906/0.554/0.687; bipartite MICRO 0.784/0.709 / 0.812/0.721, MACRO 0.731/0.718 / 0.770/0.739, undetected 99/491 /
88/491. `rep_{median,mean}.tsv` are byte-identical to the frozen `replicated_families_2334_{median,mean}_finalhuman.tsv`
(re-verified 2026-09-29; `genesets` + `cluster` + `score` for both statistics take about 4 s). `famcn` (WSSD famCN
at arbitrary intervals) needs pyBigWig (the miniforge python) or `bigBedToBed`; `score` uses scikit-learn's ARI when
importable (a stdlib one otherwise), numpy and scipy.

**Reconciled recipe (2026-09-29; `docs/archive/2026-09/PREREG_soto_reconciliation_2026-09-29.md`, register 1162-1166;
`docs/archive/2026-09/SOTO_REPLICATION_STATUS_2026-09-28.md` §1).** Two choices of Soto's *released code* — map SD98 exons back
(not regions) and gate each shared-exon pair by famCN MAD < 1 then grow families through coding genes (not the
component split) — close the gap to their Table S1C. Both are opt-in flags; the chain above is unchanged.

```sh
S=bench/soto/soto_replication.py; W=/mnt/linuxdisk/home/juanfraitu/winloci_data/soto_replication   # laptop path; elsewhere <winloci_data>/soto_replication (docs/DATA.md)
python3 $S genesets --out-eligible g1793.tsv --out-full g2334.tsv
bash tools/rlock.sh heavy python3 $S edges --exon-mapback --cat-bed $W/cat_v4.bed --sd98-bed $W/sd98_v1.bed \
    --genome $W/t2t-chm13-v1.0.fa.gz --threads 5 --out-shared exon_edges.tsv     # 12,231 edges; ~8 GB, 2-8 min
#   (--mm2-index IDX.mmi reuses a `minimap2 -d` index; or skip the step: bench/soto/shared_exons_5154_exon_mapback.tsv
#    is its frozen output, byte-identical on the 2026-09-29 re-run)
python3 $S cluster --pair-mad --shared bench/soto/shared_exons_5154_exon_mapback.tsv --geneset g1793.tsv \
    --full-geneset g2334.tsv --famcn bench/soto/soto_famCN_S1C.tsv --out pair_s1c.tsv --out-cover pair_s1c.cover.tsv
python3 $S score --predicted pair_s1c.tsv
python3 $S score --predicted pair_s1c.tsv --split bench/soto/soto_split_2026-09-29.tsv --half heldout --only pairs
```
Expected: ARI **0.9698**, exact **479/491**, pair P/R/F1 1.000/0.942/0.970, MICRO 1.000/0.980, MACRO 0.999/0.992,
undetected 0/491, 504 predicted families (158 genes in ≥ 2, `pair_s1c.cover.tsv`); held-out **0.9681**, 263/266
(DEV 0.9708, 216/225). The `gene_id`/`family_id` projection of `pair_s1c.tsv` over the 2,334 genes is byte-identical
to the frozen reconcile partition. This is concordance with Soto's tables (famCN, universe and curated list are
theirs; register 858 / 1085).

**The ladder** — what the copy-number gate buys on the same edges (register 1169 / 1170; quote exact families and
the ARI without FAM90A beside every famCN rung, the ALL-491 ARI moves ±0.035 on that one family):
```sh
bash tools/rlock.sh heavy /home/juanfra/miniforge3/bin/python3 $S famcn --interval exons --samples all \
    --cat-bed $W/cat_v4.bed --sd98-bed $W/sd98_v1.bed --wssd-dir /mnt/linuxdisk/home/juanfraitu/winloci_data/soto_wssd \
    --matrix famcn_matrix.npz --jobs 4 --out famcn_exons_268.tsv        # 269 tracks once, ~130 s, 0.6 GB; then instant:
/home/juanfra/miniforge3/bin/python3 $S famcn --interval sd98  --samples all --matrix famcn_matrix.npz --out famcn_sd98_268.tsv
/home/juanfra/miniforge3/bin/python3 $S famcn --interval exons --samples all --outlier '' --matrix famcn_matrix.npz --out famcn_exons_269.tsv
/home/juanfra/miniforge3/bin/python3 $S famcn --interval exons --samples 10  --matrix famcn_matrix.npz --out famcn_exons_10.tsv
python3 $S ladder --shared bench/soto/shared_exons_5154_exon_mapback.tsv --geneset g1793.tsv --full-geneset g2334.tsv \
    --famcn-ours $W/famcn_ours_allwssd.tsv --famcn-ours10 $W/famcn_ours_all.tsv \
    --split bench/soto/soto_split_2026-09-29.tsv --drop-family ID_356
```
Expected: `famcn_exons_268.tsv` = columns 1-4 of `$W/famcn_ours_allwssd.tsv`, `famcn_exons_269.tsv` column 2 = its
`famCN_269`, `famcn_sd98_268.tsv` columns 2 and 5 = its `famCN_sotoiv` / `n_sotoiv_rows` (the paste of the three is
byte-identical, sha1 11daa3ce), `famcn_exons_10.tsv` = `famcn_ours_all.tsv` modulo its CRLF line ends. Ladder (ARI all
/ DEV / HELD-OUT, exact, ARI without ID_356): sequence only 0.7307 / .6418 / .8693, 345, 0.7057; our famCN 10
samples exons 0.9198 / .9096 / .9317, 373, 0.9131; 268 samples exons 0.8855 / .9039 / .8610, 375, 0.9089; **268
samples, Soto's interval 0.9277 / .9227 / .9343, 411, 0.9251**; S1C 0.9698 / .9708 / .9681, 479, 0.9650. (Rungs 2-3
are 0.9197 / 0.8853 in the prereg, whose scorer ordered families sharing a smallest paralog by Python-set order;
the module's order is deterministic and equals the frozen reconcile output; exact counts are identical.)

**Assembly parCN** (`bench/soto/parcn_assembly.py`; `docs/archive/2026-09/PREREG_soto_parcn_assembly_2026-09-29.md`, register
1171-1174; QuicK-mer2 itself needs ~52 GB, register 1167). Both scripts of this recipe were removed 2026-12-14, nothing in the pipeline reached it; recover with `git checkout python-2026-12-14 -- bench/soto/parcn_assembly.py bench/soto/test_parcn_assembly.py`. From the frozen k-mer count tables (`docs/DATA.md`):
```sh
A=/mnt/linuxdisk/tmp/rustle_figures_dev/soto_parcn_asm
P=bench/soto/parcn_assembly.py
python3 $P analyze --regions $A/work/regions.tsv --q $A/work/Q.u64 --pos $A/work/pos.npz \
    --counts CHM13=$A/counts/chm13noY.i32 HG002=$A/counts/hg002.i32 GGO=$A/counts/ggo_mat.i32+$A/counts/ggo_pat.i32 \
             GGOmat=$A/counts/ggo_mat.i32 GGOpat=$A/counts/ggo_pat.i32 PTR=$A/counts/ptr.i32 PPY=$A/counts/ppy.i32 \
    --edit-depth $A/counts/ed0.u32,$A/counts/ed1.u32,$A/counts/ed2.u32 --out-prefix parcn_      # ~45 s, 1.6 GB
python3 bench/soto/test_parcn_assembly.py                                                        # 8 tests, ~6 s
```
Expected (`parcn_summary.json`, all 113 values equal to the frozen run): controls HG002 parCN = 2 for 297/299;
resolved 1,163/1,831; **Fixed 321/322 = 0.997** within 0.5 of S1E (mean statistic 0.994), Nearly-Fixed 408/629 =
0.649, Polymorphic 83/212 = 0.392, Spearman 0.414; H1 105/109 = 0.963, H2 105/132 = 0.795, H3 131/631 = 0.208,
H4 105/118 = 0.890; F-cal 0.617 / 0.886. Regenerating the counts (`regions` → `kmers` → `count --meryl --exclude chrY`
per genome → `edit-depth`) is heavy (a whole-genome meryl DB per assembly) and was not re-run; `count` and
`edit-depth` are verified against a brute force by the unit tests.

### 6. Before proposing anything

`docs/NEGATIVE_RESULTS_REGISTER.md` (870 rows) records what has already been refuted, with the reason.
`docs/archive/2026-11/families_ledger.md` (to 2026-10) and `docs/LEDGER_FAMILIES.md` are the running measurement record. Several claims in older sections are explicitly
retracted in later ones — the ledger is append-only, so **the latest section wins**.

### Known reproducibility caveats

- **Tool builds differ across the six-chromosome panel**: chr20's StringTie arm is 3.0.1, chr11/7/14/5/9
  are 3.0.3 (register row 870).
- **A second, broken FLAIR install can shadow a working one**; `flair collapse` then dies with
  `ModuleNotFoundError: No module named 'flair'`. Fix with per-script shims (§6q6).
- **`isoseq collapse` needs PacBio-style read names AND a relaxed `--min-aln-coverage`** together; with
  SRA-style names it silently skips every read (register row 865, itself a retraction).
- Two datasets (`A119b`, `GGO_OR6737`) still need public accessions filled into `docs/DATA.md`.

### Missing copies from RNA alone: flag, characterise, screen, hand to DNA (thesis missing; §6ze, 2026-09-23)

`docs/archive/2026-09/PREREG_missing_rna_only_2026-09-23.md`. One BAM (primaries with `de:f` and `--eqx`), a locus set, the primary
genome and its minimap2 splice index; optional annotation GFF (IG/TR screen), `--confirm` genomes (a
haplotype assembly: DNA confirmation) and `--foreign` genomes (another species: contamination screen).

```bash
# scan in contig batches (a laptop-sized foreground job each), then align once per genome
missing_copy_flag --bam READS.bam --fasta GENOME.fa --loci GENES.gff --gff GENES.gff --index x \
            --contigs chr1,chr2,... --out run_b1 --scan-only
missing_copy_flag --bam READS.bam --fasta GENOME.fa --loci GENES.gff --index GENOME.splice.mmi \
            --confirm pat=PAT.splice.mmi --confirm mat=MAT.splice.mmi --foreign human=CHM13.splice.mmi \
            --out run --from-scan run_b1,run_b2
```

Output `run.missing_copy.tsv` (one row per expressed locus; `class` ∈ divergent / structural / both — the structural
detector (exon-order rearrangements carried as ≥ 50 bp insertions, addendum 2) is on by default; verdict ∈
contamination / foreign_species / hypermutation / rna_editing / scattered / unannotated_paralogue /
reference_absent_candidate, plus
`expected_dna_depth_ratio` and per-genome confirmation) and `run.consensus.fa` (the hidden copy's spliced
consensus — the probe for a DNA k-mer/depth check). Positive control:
`bash bench/missing_posctl.sh REF_DIR OUT_DIR` (`sim.py missing-copy genomic ... chr20 40 d` at d = 0.02 and 0.01, seeds
1-5, CHM13 chr20 + RefSeq from NCBI, scored by `score.py missing-copy-control`; re-measured 2026-10-14 with stable seeds,
`docs/archive/2026-11/LEDGER_MISSING.md:1851 (PREREG_missing_copy_posctl_2026-10-14.md)`): **2%: 199/200 fired, 198 `reference_absent_candidate`, 197 confirmed;
1%: 91/200 fired, 88/90 confirmed; negative control (the extra copy's reads removed): 0/200 fired.** The earlier "40/40"
(one hash()-seeded run of the out-of-repo `simB.py`) is superseded by these numbers.

---

> **Moved documents (wave 4, 2026-09-23).** Files this document cites that were pruned from the working tree — `docs/families_investigations.md`, `docs/OBJECTIVES_AND_VERIFICATION.md`, `docs/missing_missing_copy_evidence.md`, `docs/NUMBERS.md`, `docs/ONE_METHOD.md`, `docs/METHOD_PSEUDOCODE.md`, `docs/OPEN_ITEMS_2026-09-09.md`, `docs/superpowers/` — are at git tag `notebook-2026-09-23` (`git checkout notebook-2026-09-23 -- <path>`) and in `~/Desktop/Rustle_attic/2026-09-23/` (see its `MANIFEST.tsv`). The citations above are provenance and were left as written.

> **Renamed bench scripts (wave 7, 2026-09-24).** The 21 top-level `bench/*.py` scripts became `bench/lib.py`
> (shared helpers) and three subcommand scripts: `bench/score.py` (scorers), `bench/sim.py` (simulators) and
> `bench/truth.py` (truth builders); `bench/guided_pipeline.py` and `bench/mcl_port.py` stay. Each new module's
> docstring maps old command -> new command, and the old files are at git tag `notebook-2026-09-24`
> (`git show notebook-2026-09-24:bench/<old>.py`). Every replaced scorer and the two hash-free simulators were checked
> byte-identical on recorded inputs; the copies/missing simulators (`sim.py copies`, `sim.py missing-copy`) now use stable
> seeds, so their reads differ from every earlier run.
> The 8 `bench/soto/*.py` Soto-replication scripts became `bench/soto/soto_replication.py` (subcommands `genesets`,
> `edges`, `cluster`, `dennislab`, `famcn`, `score`; §5a), checked byte-identical on the recorded inputs, and
> `bench/soto/rustlib.py` (0 importers) left the tree; both are at the same tag.
> The 12 `bench/layer_order/*.py` files became `lattice_common.py` (library) and `npip_tbc1d3.py` (one subcommand per
> stage; recipes in `bench/LAYER_ORDER_NPIP_TBC1D3.md` and `bench/NESTED_LATTICE_NPIP_TBC1D3.md` §11).
> `bench/README.md` has the full old-name → new-command table, including the names these scripts had before 2026-09-24.

### missing (advisor's definition): PSV clusters of the reads copies places on a family (2026-10-15)

`copy_assign --families F.copies.tsv --copies-fa F.copies.fa --no-as-tied-only --psv-clusters --out P` writes `P.psv_clusters.tsv`
(per host copy: each read cluster, `explained` by a copy / `unexplained` / `unlinked` / `unresolved`, its estimated divergence, linkage and
A->G fraction) and `P.psv_cluster_reads.tsv`. Held-out simulation (`docs/archive/2026-11/LEDGER_MISSING.md:4012 (PREREG_missing_psv_clusters_v2_2026-10-15.md)`):

```bash
pixi run bash bench/missing_unexplained/heldout_v2.sh OUT_DIR    # base seeds 61-63 + hard seeds 71-75, E0 / E2, the Rust product scored
```

Expected (`OUT_DIR/summary.txt`): absent copies >= 0.6% recovered **425/426**; control families with an unexplained cluster **0/152**;
spurious clusters 0; two or three missing sequences on one host separated 41/44; alleles labelled `allele_or_copy` 135/135, copies >= 2%
labelled `copy` 262/262; Rust = prototype on 16/16 runs.

---

### missing structure projection on simulated reference-absent copies (2026-10-14)

`candidate_copies` writes `<out>.structure.tsv` / `<out>.contigs.gtf`: each flagged candidate's exons, projected from its union's genome
alignment (spec `docs/superpowers/specs/2026-10-14-missing-structure-projection-design.md`). Held-out test
(`docs/archive/2026-11/LEDGER_MISSING.md:2173 (PREREG_missing_structure_projection_2026-10-14.md)`):

```bash
pixi run bash bench/missing_structure/heldout.sh OUT_DIR      # seeds 21-25 --strands, reads E0 / E2, Rust product scored, IsoCon beside
```

Expected (`OUT_DIR/summary.txt`): **S1 210/222 = 0.946 structure-correct (±5 bp)**, per scenario LOSS 30/30, GAIN 30/30, DUP 17/20,
SHUFFLE 16/20, TRUNC5 20/20, INTRON 19/20; **boundary recall / precision 0.995 / 0.995**; reconstruction exact (id x cov ≥ 0.999) 242/270
(IsoCon 256/270; the gap is the ≤ 1% copies, linked as alleles by design).

---

### Copy-assignment accuracy with read-level truth (thesis copies; §6zf, 2026-09-23)

```bash
python3 bench/sim.py copies CAT.copies.tsv CAT.copies.fa GENOME.splice.mmi run 20260923   # reads from every copy, mapped genome-wide
copy_assign --bam run.bam --fasta GENOME.fa --regions whole_chromosomes.txt --families CAT.copies.tsv --copies-fa CAT.copies.fa --out run_copies
python3 bench/score.py reads --catalog CAT.copies.tsv run run_copies      # OWN / PRIMARY / ANY readings, per divergence bin
```
Expected (human chr16 catalog `chr16_arm/on`, copies < 300 bp dropped): OWN 157/157 correct, 0 wrong, 1,088 abstain of 1,259 MAPQ-0 reads.
⚠ That run's per-copy read seeds came from Python's per-process `hash()` (wave-7 defect B2), so it cannot be regenerated
read for read; `score.py reads` reproduces the numbers exactly on the recorded run (`/mnt/linuxdisk/tmp/gw22/copies_sim/h16`,
`h16_copies`). `sim.py copies` now seeds with `stable_seed()`, so a fresh simulation draws different reads.
**Re-measured 2026-09-25 with the stable seed 20260925** (`python3 figures/make.py data fig4`, which runs exactly the
three commands above, mapping in 8 read-disjoint parts — `sim.py copies --parts 8`, identical records): human 28,453
reads, 1,263 MAPQ-0; OWN 163 correct, 0 wrong, 0 conflict, 1,084 abstain, 16 not scored; ANY 60 correct / 432 wrong /
156 conflict; `--union-certificate` 0 assigned (1,255 of the 1,263 tied reads have an NM-identical genomic twin; row 1103 measured all 990 scored molecules of the hash-seeded run). Gorilla
(`hom_c234`, 11,448 reads): 30 MAPQ-0, 0 assigned. Tables: `figures/data/fig4_assignability_upset.tsv`,
`fig5_assign_accuracy_bands.tsv`.

### The whole pipeline in one driver (2026-09-23)

```bash
tools/rustle_pipeline.sh all --bam READS.bam --fasta GENOME.fa --out run --index GENOME.splice.mmi --gff ANNOT.gff \
    [--confirm pat=PAT.splice.mmi --confirm mat=MAT.splice.mmi] [--foreign human=CHM13.splice.mmi] [--threads 4]
# stages, each also runnable alone: assemble -> families (mcl_families --from-gtf; its copy table run.fam.copies.* is what
#   assign reads since 2026-10-02) -> assign (copy_assign --families) -> flag (missing_copy_flag scan + align). OPT-IN:
#   candidates (candidate_copies + augmentation + patch realignment, between families and assign; `--candidates` runs it in
#   `all` and makes assign and flag use it; ruling R14: its first acceptance failed, docs/archive/2026-10/MISSING_CANDIDATES_ACCEPTANCE_2026-10-02.md (the re-run passed: A13, docs/archive/2026-10/MISSING_CANDIDATES_ACCEPTANCE_A13_2026-10-03.md), and
#   Amendment 14's no-deletion control failed, docs/archive/2026-10/MISSING_CANDIDATES_CONTROL_A14_2026-10-03.md).
#   LEGACY: catalog (gw_family_catalog), which `--legacy-catalog` builds in `all` and assign then reads (refused together
#   with --candidates). Products all carry the --out prefix.
# Intermediates are cached in run.cache/ in debug mode only (--debug, or RUSTLE_DEBUG=1, or an untracked file .rustle_debug in the
# repository root; --no-cache off; a plain clone writes no cache; --inspect turns debug mode on; stage sd then keeps its scan in run.sd.d): the catalog's collapsed representatives and every
# all-vs-all PAF, keyed by the binary, the BAM/FASTA and every upstream setting. A re-run that changes only the edge
# rule replays them (human chr16 catalog 358 s cold -> 0.9 s warm; gorilla families 225 s -> 0.6 s; byte-identical).
tools/rustle_pipeline.sh catalog --bam READS.bam --fasta GENOME.fa --out run --inspect   # + edge tables, collapse stats
tools/rustle_pipeline.sh cache-ls --out run                                               # what run.cache holds
# bridge-aware regrouping (bench/ASSEMBLY_POLISH.md 2026-09-29 addendum 3): f1v2 is THE DEFAULT since 2026-09-29 (the
# user's decision), so the line above already runs it. On the BAMs and best-AS tables of the 2026-09-25 runs, `assemble`
# writes the held-out products of docs/archive/2026-09/PREREG_f1_bridge_locus_2026-09-28.md (f1: gorilla OR6737, KB3781) and
# docs/archive/2026-09/PREREG_f1v2_readshare_2026-09-29.md (f1v2: human A119b, testis) byte for byte: run.gtf, the families input
# run.families.gtf and the side tables. Their FUSED counts are readthrough_eval `a.fused` on the latter.
RUSTLE_BRIDGE_REGROUP=f1 tools/rustle_pipeline.sh all --bam READS.bam --fasta GENOME.fa --out run ...   # the F1 arm
# THE PRE-FLIP PIPELINE, byte for byte (every driver number in this file dated before 2026-09-29 was measured this way; its
# assign ran on the legacy catalog, hence --legacy-catalog since 2026-10-02; assign on a catalog with cross-chromosome
# families differs since then, see `copy_assign --help`, --families):
RUSTLE_BRIDGE_REGROUP=off RUSTLE_MIN_COV_SHORTER=0 tools/rustle_pipeline.sh all --legacy-catalog --bam READS.bam --fasta GENOME.fa --out run ...
# OPT-IN (bench/ASSEMBLY_POLISH.md 2026-09-30 addendum 4): F1's bridges kept as UNITS of the families input instead of left
RUSTLE_BRIDGE_REGROUP=f1units RUSTLE_FAMILY_RELATIONS=1 tools/rustle_pipeline.sh all --bam READS.bam --fasta GENOME.fa --out run ...
# the GUIDED detector (annotation overlap; two assemblies: the list needs the ids of an assembled GTF, which are reproduced; .gz inputs are read;
RUSTLE_BRIDGE_REGROUP=off tools/rustle_pipeline.sh assemble --bam READS.bam --fasta GENOME.fa --out pass1
python3 tools/units_from_annotation.py ANNOT.gff pass1.gtf --report run.units.uncuttable.tsv --out run.units.list.tsv
RUSTLE_BRIDGE_REGROUP=f1units RUSTLE_BRIDGE_UNITS_LIST=run.units.list.tsv RUSTLE_FAMILY_RELATIONS=1 tools/rustle_pipeline.sh all --bam READS.bam --fasta GENOME.fa --out run ...
python3 bench/test_units_from_annotation.py                                                # the helper's 17 tests
```

#### Driver stages added in November 2026

`all` (above) also writes `run.earlyends.gtf` and `run.capstarts.gtf` after its last stage. The stages below are opt-in,
each run by name after `assemble` (the family ones after `families`), with the same `--bam --fasta --out` as the run they
extend; none changes `run.gtf` or any default product. Register rows and switches: the header of `tools/rustle_pipeline.sh`.

```bash
A="--bam READS.bam --fasta GENOME.fa --out run"
tools/rustle_pipeline.sh assemble $A --guide ANNOT.gtf   # + run.guided.gtf (r1622); `guided` alone rewrites it from run.gtf
tools/rustle_pipeline.sh siblings $A                     # run.sibling.gtf (r1628); after families
tools/rustle_pipeline.sh flairlike $A --threads 72       # run.flairlike.gtf (r1640; second minimap2 pass)
tools/rustle_pipeline.sh altends $A                      # run.altends.gtf: alt_tes attributes, no coordinate change
tools/rustle_pipeline.sh trunc5 $A --threads 72          # run.trunc5.gtf (r1677, r1692)
tools/rustle_pipeline.sh shiftdrop $A --threads 72       # run.shiftdrop.gtf (r1728-1739)
tools/rustle_pipeline.sh shortexons $A --threads 72      # run.shortexons.gtf + .side.units.tsv + .side.reads.tsv (r1753 / r1754 / r1757; table names since 2026-12-07)
tools/rustle_pipeline.sh earlyends $A --threads 72       # run.earlyends.gtf alone (r1721 / r1722); RUSTLE_EARLYENDS=0 off in `all`
tools/rustle_pipeline.sh capstarts $A --threads 72       # run.capstarts.gtf alone (r1717 / r1720); RUSTLE_CAPSTARTS=0 off in `all`
tools/rustle_pipeline.sh repeatloci $A                   # run.repeat_loci.tsv (r1698 / r1702); marks loci, drops nothing
tools/rustle_pipeline.sh exonmap $A --threads 72         # run.fam.exonmap.columns.tsv + run.fam.exonmap.gfa/ (r1595)
RUSTLE_SEDEF_BED=GENOME.sedef.bed RUSTLE_EXCLUDE_BED=SATELLITES.bed tools/rustle_pipeline.sh relatives $A   # run.fam.relatives.tsv (r1676 / r1737)
# assign skip lists: FASTA.exclude.bed is applied by default when present (RUSTLE_EXCLUDE_BED= off); opt-in: soft-masked families (r1690) and families covered by an rDNA unit (r1691)
RUSTLE_EXCLUDE_SOFTMASK=0.9 RUSTLE_EXCLUDE_FASTA=tools/data/rdna_human.fa tools/rustle_pipeline.sh assign $A
# back to the pre-November defaults: no extra locus representatives, sole-candidate promotion on
RUSTLE_FAMREPS=0 RUSTLE_SOLE_CANDIDATE=1 tools/rustle_pipeline.sh all $A
```

The opt-in stages other than `guided` run Python (`bench/`, `tools/`): `python3` with pysam on PATH, or `RUSTLE_PYTHON`.
These lines give the commands; the figures measured with them are in the register rows named, not repeated here.

### Tandem-copy simulations: what the aligner and the pipeline do with near-identical adjacent copies (§6zg, 2026-09-24)

```bash
python3 bench/sim.py tandem --fasta chr20.fa --gtf chr20_ref.gtf --out t --layout tandem --copies 2 \
    --sweep 0.9,0.95,0.98,0.99,0.995,1.0 --pipeline --bin target/release      # also --layout interleaved, --copies 3
```
Per read: same/other copy, cross-copy chain, MAPQ, AS tie; per condition: assembler transcripts (chimeric), catalog
copies, assignment. Expected (`docs/archive/2026-09/PREREG_tandem_copy_sim_2026-09-24.md`): 0 cross-copy chains below identity 1.0.

### Identity spectrum against Ensembl Compara (§6zh, 2026-09-24)

```bash
# truth: BioMart paralogue table for one chromosome (useast mirror), then the three edge tiers on the expressed loci
python3 bench/score.py spectrum --gtf chr16_assembled.gtf --ref chr16_ref.gtf --fasta chm13v2.0.fa --chrom chr16 \
    --compara compara_chr16.tsv --out chr16 --mmseqs mmseqs      # recall by Compara identity band, precision by ours
# the same truth at the FAMILY level: score a gw_family_catalog copies.tsv (transitive families, not direct edges);
# --universe fixes the recall denominator to the tier run's expressed pairs (§6zi, rows 1097-1098)
python3 bench/score.py pairs --members chr16.copies.tsv --genes chr16_ref.gtf --chrom chr16 \
    --truth compara:compara_chr16.tsv --universe chr16.truth_pairs.tsv     # numbers unchanged (byte-identical, wave 7)
# seeding loci with GOOD secondaries (rows 1060/1100): one pass over the BAM, then the assembler reads the table
as_table --bam reads.bam --out reads.molecules.tsv --threads 4          # 66 s / 0.8 GB on an 11.7 GB gorilla BAM
# opt-in near-tie report (2026-12-16), same pass, default outputs unchanged: per molecule d_as, d_ms (best - second),
# primary/rival identity (=/X of minimap2 --eqx, else NM), class exact|near (<= 10 AS or ms)|clear|single.
# Map with -N large (e.g. -N 10000 --eqx) so high-copy families keep their whole rival set; n_records shows a cap.
as_table --bam reads.bam --out reads.molecules.tsv --ties reads.ties.tsv
# Eichler-lab minimap2 settings (-N 10000 -p 0.3 --eqx; asm20 replaced by splice:hq for RNA reads) v the usual -N 50 -p 0.1,
# KB3781 whole sample (2026-12-17, bench/eichler_n10000/, prereg written before the run): EQUIVALENT FOR TIES. 0 reads at the
# cap (max 2,022 records; 22 > 1,001, so -N 1000 would cut some); tie set {exact, near} changed for 66 of 13,516,443 molecules;
# 114 primaries moved. Reads by best - second ms, usual / new: 0: 26,669 / 26,673; 1-10: 26,463 / 26,447; 11-50: 204,510 /
# 204,474 (204,448 in both, so the 11-50 band of row 2444's goal 5 would pick the same reads); > 50: 3,932,620 / 2,848,656.
# The only effect: 1.08 M weak multimappers (rival < 0.3 x best) drop to single, BAM 23.2 -> 16.8 GB. These settings report
# ties completely; they do not break them. Other individuals not run.
RUSTLE_GTF_SECONDARY=1 RUSTLE_GTF_SECONDARY_AS_RATIO=0.98 RUSTLE_GTF_SECONDARY_AS_TABLE=reads.molecules.tsv \
    copy_assign --assemble-only ...                 # the pipeline driver does this by default; --seed-pool primary|good|all picks the pool
                                                    # (primary = --no-seed-secondaries; all = RUSTLE_GTF_SECONDARY=1 with no ratio and no table)
                                                    # Behaviour change (2026-10-07): an exported RUSTLE_GTF_SECONDARY* of the shell used to reach the binary under
                                                    # --no-seed-secondaries; the driver now unsets all three for primary, and for all it sets RUSTLE_GTF_SECONDARY=1 and
                                                    # unsets the ratio and the table. The default and the legacy flags are otherwise byte-identical (stub-checked, and the
                                                    # default's products equal the 10-06 products; the regenerated human chr16 G98 equals them byte for byte).
                                                    # figures run-cache stamps made with a driver older than 2cf1eb32 re-run their stages once (the driver text is hashed).
# copy assignment with ONE certificate per tied read over every placement it touches (catalog copies across
# families + outside loci built from the genome); opt-in — on the chr16 truth sim it removes every foreign claim
# (844 -> 0) and every wrong row, and ties the reads whose tied partner is an identical genomic twin (row 1103)
copy_assign --families cat.copies.tsv --copies-fa cat.copies.fa --union-certificate --bam reads.bam --fasta ref.fa --out copies
# deep human libraries whose node set is dominated by unspliced Alu stubs (chr16: 85% single-exon copies, all-pair
# precision 0.27): RUSTLE_ER_COVERAGE_LONGER_FLOOR=0.30 doubles precision (0.53) for 8/103 pairs, but costs 24% of
# referee pairs on gorilla — opt-in, never the default (§6zj, row 1099)
```

### Publication figures (2026-09-25)

`figures/` builds the tidy tables of every figure of the paper (the figures are drawn in artifacts from them) with provenance headers (`figures/README.md`): gffcompare
intron chains (fig 1), SQANTI3 (fig 2), transcripts built from tied secondary alignments (fig 3), the copy-assignability
UpSet (fig 4), copy-assignment accuracy and the hard-locus benchmark (fig 5), family recall across the identity
spectrum (fig 6) and de novo vs guided family recovery (fig 7).

```bash
python3 figures/make.py data figN      # regenerate one figure's tables (foreground, cached; costs in figures/README.md)
python3 figures/make.py check          # every table present with provenance
```
Every number in `figures/captions/*.md` is read from `figures/data/*.tsv`.

---

<!-- chapter 7: formerly bench/README.md -->

## bench/ — the analysis scripts and per-topic reports

> 2026-12-14 (row 2410): 132 bench scripts that no stage, test or other script reached were removed. Lines below and in
> `docs/FAMILIES.md` may still name them; the files are at tag `python-2026-12-14` (`git show python-2026-12-14:PATH`).

**Script index 2026-10-05 (read this first).** bench/ + tools/ hold **93 scripts** (86 .py, 7 .sh; the wave-7 header
counts below are that wave's own). They are tiered — from "runs in the shipped pipeline" to "safe to ignore":

| tier | what | where |
|---|---|---|
| **1. SHIPPED PIPELINE** | called by `tools/rustle_pipeline.sh` / the binaries in a normal run | `tools/` (the files in the table below; the November 2026 stage helpers are named in the driver header) |
| **2. CORE LIBRARY** | the wave-7 scoring/simulation/truth hubs; most-cited scripts in the repo | `bench/` root, 9 files (table below) |
| **3. STUDY SCRIPTS** | one directory per study, each owned by a registered doc (named in each table); run only to reproduce that study | `bench/rna_allele/`, `bench/soto_m2/`, `bench/annotation/`, `bench/npip_read_pool/`, `bench/mechanism/`, `bench/rep_rule/`, `bench/layer_order/` |
| **4. ACCESSORY** | page builders, figure scripts, fixture generators; not part of any registered command | `figures/`, `tests/fixtures/` |

Rules of thumb: a path cited in a PREREG / the register / REPRODUCE.md is frozen — never move or rename it (86 of the
93 are). A script in tier 4 can be ignored unless you are rebuilding its one artifact. "Which `score.py`?" — there are
four, for four different analyses: `bench/score.py` (the wave-7 hub), `bench/rna_allele/score.py` (the RNA-allele
prereg's H-bar scorer), `bench/npip_read_pool/score.py` (the read-pool scorer), `bench/rep_rule/score.py` (the
representative-rule scorer). The same collision exists for `make_bam.py` (two independent fixture generators) and the
`truth_*` names; the owning doc in each table disambiguates.

### Tier 1 — the shipped pipeline (`tools/`)

| file | role |
|---|---|
| `rustle_pipeline.sh` | THE pipeline driver: `assemble\|families\|catalog\|assign\|merged\|flag\|all` (AGENTS.md §3; the opt-in `candidates` stage; the November 2026 opt-in stages are listed in the top-level `README.md`) |
| `rlock.sh` | the WSL2 job locks every heavy/light call runs under (`heavy`/`light`) |
| `mm2_shard.sh` | the one minimap2-sharding wrapper (PAF caches, long all-vs-alls) |
| `rustle_reassemble.sh` | the closed-loop pass 2 (`union → home → pass2 → g0`; figure 9's loop; cited by `figures/fig_loop.py` + `figures/captions/fig9.md`) |
| `utilities candidate-augment` | the `candidates` stage's augmentation (copies table + FASTA + regions + name-collision guard) |
| `candidate_augment.py.legacy` | frozen Python reference implementation, kept for provenance |
| `figures/protein_attach.py` | protein-family attachment (PREREG_protein_attach_2026-09-25) |
| `audit_cleanup_candidates.py` | the cleanup-candidate audit (ACTIVE_WORKING_SET; register r1046) |

### Tier 3 — study scripts (run only to reproduce their study)

#### `bench/rna_allele/` (26) — the RNA-only allele-count study and the missing candidates chain
Owning docs: `docs/archive/2026-10/PREREG_rna_allele_haplotype_count_2026-10-01.md`, `docs/RNA_ALLELE_*_2026-10-01.md`,
`docs/MISSING_CANDIDATES_*`, `docs/YAG_CHAIN_*`.

| file | role |
|---|---|
| `accept_missing_candidates.sh` / `.py` | the `missing_candidates` acceptance harness (ACC=a12\|a13\|a14\|a15h modes; the A13/A14/H re-runs of 2026-10-03/05) |
| `panel_to_copies.py` | `panel.json` → the copies table/FASTA the stage consumes (A12/A14/H inputs) |
| `merge_test.py` | Amendment 8's merge-rule test; also the A12/A13/A14/H arm-M scorer |
| `control_test.py` | Amendment 9's no-deletion control (candidate classification + arm-C score) |
| `link_test.py` + `iso_batch.sh` | Amendment 7's δ-linking test |
| `caller.py` | the RNA-only caller (library; imported by `excise_readout.py`) |
| `chrmap.py`, `genes.py`, `sets.py` | the frozen truth's chromosome map / gene / sets tables |
| `truth_classes.py`, `truth_lift.py` | truth classification and the lift to mat/pat |
| `refabsent_truth.py`, `refabsent_score.py` | Amendment 10's reference-absent truth + scoring |
| `excise_readout.py` | the 53-family excision panel |
| `heldout_prep.py`, `heldout_score.py` | the held-out panel build + score |
| `isocon_sim.py`, `isocon_score_sim.py`, `isocon_score_real.py` | the IsoCon comparator arms (sim + real) |
| `yag_test.py` | the Y-chain δ_Y runs |
| `rep_choice.py` | the representative-choice measure (which representative keeps the reads) |
| `score.py` | the prereg's H-bar scorer (role-cited, never named by path) |
| `align_driver.sh` | the alignment driver behind the frozen truth |

#### `bench/soto_m2/` (13 + 3 helpers + the page web) — the Soto-vs-ours meeting evidence (2026-09-30)
Owning docs: `docs/archive/2026-09/SOTO_M2_MEETING_EVIDENCE_2026-09-30.md`, `docs/PREREG_soto_*` / `PREREG_unit_cover*` /
`PREREG_our_homology*` / `PREREG_quasiclique_soto*`, `docs/archive/2026-11/LEDGER_GENERAL.md:26 (REGISTER_DRAFTS_machine2.md)`.

| file | role |
|---|---|
| `soto_m2_union.py`, `soto_m2_our_homology.py`, `soto_m2_families.py` | the union / homology / family tables |
| `soto_m2_duplicons.py`, `soto_m2_npip_fusion_duplicons.py`, `soto_m2_sedef_exonid.py` | duplicon analyses |
| `soto_m2_unit_cover.py`, `soto_m2_unit_cover_cn.py` | the unit-cover and its copy number |
| `soto_m2_loosen.py`, `soto_m2_audit.py` | the loosening arm and the audit |
| `soto_m2_cat_labels.py`, `soto_m2_gene_ends.py`, `soto_m2_sd_regions.py` | helpers for the page builders |
| `page/` (9 .py) | **accessory**: the meeting HTML page and its tabs (`build_page.py` is the entry; the rest are its import web) |

#### `bench/annotation/` (6) — the CAT/Liftoff v2.0 default-annotation re-run (2026-10-01)
Owning docs: `docs/archive/2026-10/ANNOTATION_CAT_DEFAULT_2026-10-01.md`, `docs/archive/2026-10/CAT_RERUN_PROTOCOL_2026-10-01.md`,
`docs/archive/2026-10/SQANTI3_CAT_2026-10-01.md`, `docs/archive/2026-10/HELDOUT_FAMILIES_CAT_2026-10-01.md`, `docs/archive/2026-10/CAT_RERUN_STEP5_PLAN_2026-10-01.md`.

| file | role |
|---|---|
| `cat_setup.py`, `cat_ref_gtf.py` | the CAT re-run setup and reference GTF |
| `sq3_cat_run.sh`, `gffcmp_cat_table.py` | SQANTI3 + gffcompare tables (the SQANTI3_CAT doc names these two) |
| `heldout_cat.py` | the held-out families arm (×7 doc mentions) |
| `cat_layer_order.py` | the CAT layer-order instrument (STEP5 plan) |

#### `bench/npip_read_pool/` (6) — `docs/archive/2026-10/NPIP_READ_POOL_2026-10-01.md`
`arm.sh` (the arms driver), `score.py` (the read-pool scorer), `cointoss.py`, `figdata.py`, `pagedata.py` (figure/page
data), `posthoc.py` (post-hoc readout; also cited by COPY_RECOVERY_TOOLS).

#### `bench/mechanism/` (5) — `docs/archive/2026-09/READTHROUGH_G50K_AND_LAST_EXON_2026-09-25.md`, `docs/archive/2026-09/ADVISOR_JACCARD_ANCHORS_2026-09-25.md`
`readthrough_rules.py`, `readthrough_eval.py`, `readthrough_tags.py`, `readthrough_combined.py` (the readthrough
machinery), `jaccard_anchor_test.py` (the advisor's anchor test).

#### `bench/rep_rule/` (2) — `docs/archive/2026-10/LOCUS_REPRESENTATIVE_RULE_2026-10-04.md`
`run.sh` (the R_M/R_J arms driver), `score.py` (the H3/Amendment-A-E scorer).

#### `bench/` root, post-wave-7 additions (5 + 2 tested)
| file | role |
|---|---|
| `copy_support.py` | the spliced-copy-support scorer (SPLICED_COPY_SUPPORT; Amendments A-E; register rows 1232-1244) |
| `npip_chains.py` | the chain-level CAT/RefSeq/read comparison (NPIP_CHAIN_COMPARISON, register 1239) |
| `loop_home.py` | the tied-read home loop (PREREG_tied_read_loop_2026-09-25; driven by `tools/rustle_reassemble.sh`) |
| `f1_bridge.py` | the frozen F1 port (cited with a frozen sha by `tests/copy_assign_bridge_regroup.rs`) |
| `family_container.py` + `test_family_container.py` | the family-container analysis; **20 unit tests** (PREREG_fusion_container_sim_2026-09-28) |

#### `bench/ranked_tiers/` (6) — the tiers of `PREFIX.ranked.gtf` and the two checks beside them
Owning docs: `docs/RANKED_TIERS_2026-12-04.md`, `docs/PREREG_table_tier_2026-12-04.md` (register rows 2126-2129).

| file | role |
|---|---|
| `tail_from_tables.py` | row 2126: the tier of `RUSTLE_RANKED_TAIL=1` against the tables of dropped transcripts |
| `tier_vs_rivals.py` | row 2129: the ranked list cut at each other tool's output size, without and with either third tier |
| `test_table_tail.py` | self-check of `tools/ranked_list.py --tail-tables` (run with python3; prints `ok`) |
| `frac_judge.py` | row 2127: rebuilds the assembler's locus rule; which chain each isoform-fraction drop was judged against |
| `frac_why.py` | row 2127: loci holding several final genes and the chains that link them (runs `frac_judge.py` first) |
| `split_genes.py` | row 2128: annotated genes split over several gene ids; join rules judged against the annotation (runs the first part of `frac_judge.py`) |

#### Tier 4 pointers
- `figures/` (20 .py, own `figures/README.md`): the figure builders; shared `figlib.py`; `test_lrc.py` (**7 unit tests**).
- `tests/fixtures/` (4): two independent `make_bam.py` fixture generators + `make_fixture.py` + `run_e2e.sh`.

### The wave-7 history (2026-09-24)

Wave 7 folded the **42** Python files that waves 5 and 6 had kept (21 top-level, 12 in
`layer_order/`, 9 in `soto/`) into the 9 core files below: 39 were removed, 6 are new and 3 were kept. Each replaced
command was checked byte-identical against the old script on its recorded inputs; the exceptions are listed under
"Where the output is not the old output".

**Where the old files are.** At git tag `notebook-2026-09-24` (`git show notebook-2026-09-24:bench/<old path>`; to rerun a
provenance command exactly, `git checkout notebook-2026-09-24 -- bench/<old path>`), and copied to
`~/Desktop/Rustle_attic/2026-09-24/` (its `MANIFEST.tsv` gives the replacement and the reason for each). Scripts retired
by earlier waves are at `notebook-2026-09-23b` (wave 5) and `notebook-2026-09-23c` (wave 6); older ones sit under
`archive/` at `notebook-2026-09-20` / `-19` (see "Finding a script or output a document names" in
`docs/ACTIVE_WORKING_SET.md`). The reports (`*.md`) are the per-topic records that the ledger and register cite; they
are not pruned.

Every script runs from any directory (`python3 bench/score.py pairs --help`). Each module's docstring repeats its part
of the old-name table. Only the standard library loads at import time. pysam, numpy, scipy, sklearn and pyBigWig load
inside the subcommands that use them.

### Python files (9)

| file | kind | subcommands / main exports | what it is for |
|---|---|---|---|
| `lib.py` | library | `rc`, `ov`, `merge`, `UF`, `pairwise`, `bipartite_items` (item level), `bipartite_families` (family macro), `pair_scores`, `translate_refseq` / `translate_phased`, `longest_cds`, `gene_biotypes`, `gene_key_names`, `gtf_attr`, `load_compara`, `read_referee`, `soto_gene_family`, `families_on`, `paf_identity` / `paf_coverage`, `cigar_introns`, `sam_lines` (streamed samtools), `mcl` (calls `mcl_port`); the read-count rule `aligned_blocks` / `reads_with_block_in` / `reads_overlapping_span` / `spanning_genes` | Shared helpers for `score`, `sim`, `truth`, `guided_pipeline` and `layer_order`. The read-count functions are the ones `docs/THESIS_OBJECTIVES.md` rules 12 and 13 prescribe. |
| `score.py` | CLI, 15 subcommands | `pairs`, `spectrum`, `heldout`, `referee`, `edge-gap`, `rna-ceiling`, `members`, `adjudicated`, `protein`, `eichler`, `reads`, `bakeoff-calls`, `bakeoff-compare`, `locus-reads`, `missing-copy-control` | Scorers: family, pair and copy-assignment scoring against the project's truths. |
| `sim.py` | CLI, 5 subcommands | `chromosome`, `missing-copy`, `tandem`, `copies`, `excise`; library `simulate_reads`, `write_fastq`, `stable_seed` | Read simulators, with the truth in the read names. |
| `famsim/` | package + CLI (`python3 bench/famsim`), 8 subcommands | `spec`, `make`, `verify`, `align`, `run`, `score`, `all`, `ladder`; modules `model`, `ops`, `template`, `chromosome`, `reads`, `verify`, `pipeline`, `evaluate`, `scenarios` | Controlled gene-family simulations that PROVE the condition they test (2026-10-02, `docs/archive/2026-10/FAMSIM_DESIGN_2026-10-02.md`, `bench/FAMSIM.md`): any gene from any annotated genome (or synthetic) planted as copies into an artificial chromosome with SNPs, indels, exon loss/gain/duplication/shuffle, inversions (exon, intron, whole), truncation, gene conversion, reference-absent and unexpressed copies, plus decoys; IsoSeq-like reads with the truth in the names; `verify.tsv` re-derives every planted condition from the products; `run` = the shipped minimap2 + driver stages (assemble, de novo and guided families, assign, flag); `score.tsv` per objective; `ladder` = the 22-rung identical → SNP sweep → structural progression. `famsim/test_famsim.py` = 16 stdlib unit tests. |
| `truth.py` | CLI, 4 subcommands | `nodes`, `adjudicated`, `protein`, `protein-referee`; library `excluded`, `pair_hsps`, `edges_from`, `load_genes`, `protein_edges`, `blastp_all_vs_all` | Truth builders. |
| `guided_pipeline.py` | CLI, flags only | `--workdir --gff --genes-gff-gz --genome --mmi --iqtree [--expected-units --reps --threads]`; library `gene_body_chains` (plus `merge`, `ov`, `rc`, `pairwise`, `bipartite`, re-exported from `lib`) | The guided families pipeline with the Addendum T fixes, on a leave-out of an annotated truth table. |
| `mcl_port.py` | library | `mcl(edges, inflation, prune, max_iter)` | Python MCL comparator. It is a thin shim over the bit-faithful Rust bin `mcl_port` (§6z3, r1047; `RUSTLE_MCL_PORT_BIN`). Since wave 7 its only importer is `lib.mcl` (its docstring's "eight bench scripts" is the wave-6 count). |
| `units_from_annotation.py` | CLI, flags only | `ANNOT.gff GTF [--contigs --replace-genes --label-prefix --report --out]`; library `read_genes`, `read_transcripts`, `cuts_of`, `run` | The GUIDED detector of `copy_assign --bridge-regroup f1units --bridge-units-list` (2026-09-30): every spliced transcript of an assembled GTF over >= 2 annotated same-strand genes is cut at the WIDEST intron between the genes (RefSeq `readthrough` records excluded; shared-exon and nested-gene transcripts go to a side report). On human A119b chr16 it writes exactly the annotation-overlap oracle list of `docs/archive/2026-09/PREREG_container_units_mechanism_2026-09-30.md` (253 transcripts, 256 cuts), byte for byte. Reads `.gz` annotation and GTF; with nothing to cut it writes a header-only list, notes it on stderr and exits 0 (`copy_assign` refuses that list: run without it). `test_units_from_annotation.py` = 10 stdlib unit tests (`python3 bench/test_units_from_annotation.py`). |
| `layer_order/lattice_common.py` | library | paths (`--root` / `LO_ROOT`), THE LEVEL TESTS (`tests`), `UF` / `components` / `truss3`, E1 catalogs (`catalog_context`, `catalog_keys`, `membership`), Soto mapping (`soto_load`, `soto_map_gene`), the EXPR read count (`count_reads`, `IntervalIndex`), clause-5 `c_tree`, scorers (`score_counts`, `score_lo`, `bip_jaccard`) | Library of the 2026-09-16 NPIP/TBC1D3 layer-order and nested edge-test lattice study. It keeps its name and old exports because the off-repo `LAT/corrections_pass2/*.py` import it by path. |
| `layer_order/npip_tbc1d3.py` | CLI, 11 stages + `all` | `expr-recount`, `corrected-tables`, `layer-order`, `lattice-edges`, `lattice-expr`, `lattice-levels`, `lattice-truth`, `lattice-filtration`, `lattice-check-c2`, `lattice-report`, `all [--with-check-c2]`; global `--root DIR` | Reproduces `LAYER_ORDER_NPIP_TBC1D3.md` and `NESTED_LATTICE_NPIP_TBC1D3.md` (L3 at 0.98, not the shipped 0.985). ⚠ The default root is the frozen results tree and every stage overwrites its outputs there, so point `--root` at a copy. It re-executes itself with `PYTHONHASHSEED=0`. Substrate: `docs/DATA.md`. |
| `soto/soto_replication.py` | CLI, 8 subcommands | `genesets`, `curate`, `edges` (`--exon-mapback`), `cluster` (`--pair-mad`), `dennislab`, `famcn` (`--interval exons\|sd98`), `score` (`--split`), `ladder` | Soto 2025 family replication. This is CONCORDANCE with Soto, not independent evidence (register T15/858). Headline since 2026-09-29 (register 1162): Soto's released code choices (exon map-back x per-pair MAD) give ARI 0.9698, 479/491 exact (held-out 0.9681); the literal recipe (§6ip, 0.6959 / 49.1%) is the unchanged default. Recipe: `REPRODUCE.md` §5a; substrate: `docs/DATA.md`. |
| `soto/parcn_assembly.py` (removed 2026-12-14, tag `python-2026-12-14`) | CLI, 5 subcommands | `regions`, `kmers`, `count`, `edit-depth`, `analyze` | Assembly parCN / famCN: QuicK-mer2's k-mer rule counted exactly in complete assemblies (HG002, CHM13, three apes), because QuicK-mer2 itself needs ~52 GB here (register 1167). Fixed genes 321/322 within 0.5 of S1E; Nearly-Fixed 0.649; human-vs-ape calls 0.963 / 0.795 / 0.890 (register 1171-1174). `test_parcn_assembly.py` = 8 stdlib unit tests against a brute force (`python3 bench/soto/test_parcn_assembly.py`). |

### Data tables (6)

| file | what it is |
|---|---|
| `soto/soto_famCN_S1C.tsv` | Soto 2025 Table S1C (gene → family, famCN), the Soto truth. Read by `soto_replication.py`, `score.py heldout --soto` / `referee` / `edge-gap`, the layer-order Soto mapping, and `family_score --soto` (REPRODUCE). |
| `soto/soto_parCN_S1E.tsv` | Soto 2025 Table S1E, with dual CHM13 v1.0/v2.0 coordinates: the liftover anchors for `edges` and `famcn`, and the parCN truth / regions of `parcn_assembly.py`. Wave 7 restored it from `cd37ccb0^` (wave 3 had archived it). |
| `soto/acro_extra_anchors.tsv` | Extra acrocentric liftover anchors (`--extra-anchors`, §6il). Restored from `cd37ccb0^` in wave 7. |
| `soto/shared_exons_2334_finalhuman.tsv` | The frozen §6ip `edges` output (4,192 shared-exon edges over 2,223 genes), so that `cluster` and `score` run from a clone. |
| `soto/shared_exons_5154_exon_mapback.tsv` | The frozen `edges --exon-mapback` output (2026-09-29; 12,231 edges over all 5,154 SD98 genes, sha1 d2d36db0; re-run byte-identical), so that `cluster --pair-mad`, `score` and `ladder` reproduce the reconciled numbers from a clone. |
| `soto/soto_split_2026-09-29.tsv` | The frozen DEV / HELD-OUT split of the 2,334 S1C genes (sha1 49bcbcfe; family-hash units of `PREREG_soto_losses_2026-09-29.md`; DEV 225 / HELD-OUT 266 families) for `score --split`. |

### Subcommands: what each was, and what it reproduces

| command | was | what it does | record |
|---|---|---|---|
| `score.py pairs` | `referee_band_score.py`; `identity_spectrum.py --catalog` | Pair-level family scoring. Recall is by annotated-mRNA identity band (`--bands paf:FILE`) or by Compara band; precision is over judgeable pairs. | register 1097-1098, 1101-1102 |
| `score.py spectrum` | `identity_spectrum.py` (tier mode) | Which edge tier (asm20 / sensitive k11 / protein) recovers which Compara paralogue pairs, by identity band, with the miss diagnosis. `--estimator de --coverage shorter_axis` is the builder's rule: a new arm, off by default. | §6zh, register 1096; REPRODUCE |
| `score.py heldout` | `heldout_family_score.py` | `mcl_families` clusters vs symbol-root truth (or `--soto`), per-family bipartite. `--exact-only` is the B4 fix, off by default. | register 966; `PREREG_heldout_families_2026-09-20` |
| `score.py referee` | `soto_vs_us_referee.py` | Ours vs Soto, both scored against the neutral protein referee. | register 934 (§6u5) |
| `score.py edge-gap` | `protein_edge_gap.py` | Does a protein-level edge close §6o8's no-edge gap? | `PREREG_protein_edges_2026-09-20`, `PROTEIN_EDGES_RESULT_2026-09-20` |
| `score.py rna-ceiling` | `rna_truth_from_protein.py` | A non-circular RNA-level truth from protein families, and the alignability ceiling it implies. | `DOMINANT_GAP_RESOLVED_2026-09-20` (§6t1) |
| `score.py members` | `member_completeness.py` | gffcompare `=` per universe gene. | register 1102 |
| `score.py adjudicated` | `adjudicated_truth.py score` | Catalogs vs the AK adjudicated two-annotation truth. | `PREREG_core_definition_2026-09-12` Addendum AK |
| `score.py protein` | `protein_families.py score` | Cross-annotation protein-family scoring by CDS overlap. | Addendum AN; ledger §6ko |
| `score.py eichler` | `eichler_compare.py` | The AS-margin assignment adapted from the Eichler lab's filter, compared with ours. | register 935-936; `EICHLER_COMPARISON_2026-09-21` |
| `score.py reads` | `copy_assign_read_truth.py score` | Copy assignment against per-read truth: OWN / PRIMARY / ANY readings, per divergence bin. Opt-in `--per-read OUT.tsv`: one row per scored read with its verdict under each reading (stdout unchanged). | §6zf; `PREREG_copies_read_truth_2026-09-23`; REPRODUCE |
| `score.py bakeoff-calls` | `copy_assign_tool_bakeoff.py calls` | Per-molecule copy calls derived from a tool's GTF. Opt-in `--tx-out OUT.tsv`: per in-copy transcript, the molecules whose chain it carries. | §6hz; `PREREG_tool_bakeoff_2026-09-08` |
| `score.py bakeoff-compare` | `copy_assign_tool_bakeoff.py compare` | Compares the per-tool calls on the hard (AS-tied) vs easy molecules. Opt-in `--tx-support LABEL=TX.tsv` (repeatable): the precision-side section (in-copy transcripts carrying >= 1 molecule / >= 1 hard molecule). | PREREG hard_locus_bakeoff (5ca5c7e4) |
| `score.py locus-reads` | `locus_reads.py` | The correct read count at a locus: reads with an aligned block inside it, not reads that splice over it. | THESIS_OBJECTIVES rules 12-13 (§6cm) |
| `score.py missing-copy-control` | (new, 2026-10-14) | `missing_copy_flag` on `sim.py missing-copy` reads, per planted gene: fired / `reference_absent_candidate` / confirmed and the funnel; driven by `bench/missing_posctl.sh` (five seeds at 2% and 1%, plus the template-only negative control). | `PREREG_missing_copy_posctl_2026-10-14`; REPRODUCE |
| `missing_fewread/world.py`, `missing_fewread/score.py` | (new, 2026-10-14) | `candidate_copies` on synthetic no-deletion / allele / erased-copy worlds (famsim via `unmapped_rescue/synth_world.build_world`): `world.py build OUT --seed S`, `world.py run OUT --variant E0|E3`, `score.py OUT VARIANT` classifies every flag by its reads' true sources (true / allele / M1 mixed / M2 pure-present). | `PREREG_missing_fewread_flags_2026-10-14` |
| `missing_structure/world.py`, `proto.py`, `score.py`, `isocon_cmp.py`, `heldout.sh` | (new, 2026-10-14) | missing structure projection: worlds with an absent copy (divergence ladder, exon loss / gain / dup / shuffle, truncation, resized intron, low expression; `--strands`), the frozen reference implementation (`proto.py`), Rust parity and scoring (`score.py parity|score|summary`), IsoCon 0.3.3 as the reconstruction comparator (`pixi run -e isocon`). | `PREREG_missing_structure_projection_2026-10-14` |
| `missing_unexplained/world.py`, `psvclust.py`, `score.py`, `parity.py`, `heldout.sh`, `heldout_v2.sh` | (new, 2026-10-15) | missing in the advisor's definition: worlds where an expressed copy or allele is absent from the GENOME (twins, unique hosts, 4-copy families, low expression, copy + allele, two absent copies, add-back, decoy); `copy_assign --families --flag-missing-copies [--no-as-tied-only]`; `psvclust.py` clusters each copy's reads by read-derived variant sites and calls the clusters no copy explains (v2: + the linkage test; the reference implementation of `copy_assign --psv-clusters`, `parity.py` checks the Rust product cluster for cluster); `world.py --design hard`: allele background, editing, conversion, 8-copy families, imbalance, isoforms, 5x error. | `PREREG_missing_unexplained_2026-10-15`, `PREREG_missing_psv_clusters_v2_2026-10-15` |
| `sim.py chromosome` | `ideal_chromosome_sim.py` | Ideal-chromosome read simulation (arms `ideal` / `trunc` / `rt`). | `PREREG_ideal_chromosome_sim_2026-09-21`; register 950 |
| `sim.py missing-copy` | `missing_copy_sim.py` | Missing-copy simulations with truth; modes `transcript` / `genomic` / `shuffled`. | `PREREG_missing_reference_bias_2026-09-23` (r1089), `PREREG_missing_rna_only_2026-09-23`; REPRODUCE positive control |
| `sim.py tandem` | `tandem_copy_sim.py` | Tandem / interleaved copy simulation; `--pipeline` also runs assembler, catalog and assignment. | §6zg, register 1095; REPRODUCE |
| `sim.py copies` | `copy_assign_read_truth.py sim` | Read-truth simulation from every copy of a catalog, mapped genome-wide. `--parts K [--max-parts-per-call M]` maps in K read-disjoint parts (identical records), resumable, so one call stays short. | §6zf; REPRODUCE |
| `sim.py excise` | `copy_assign_excision.py` | Removes copy X from a family, reruns `copy_assign`, and looks for the missing-copy signature. | PREREG adj/excise |
| `truth.py nodes` | `annotation_nodes.py` | Gene-level node tables from RefSeq / CAT / Ensembl. | Addenda AI/AJ/AK |
| `truth.py adjudicated` | `adjudicated_truth.py build` | Builds the AK two-annotation truth. | Addendum AK |
| `truth.py protein` | `protein_families.py build` | Protein-space multi-copy families. | Addendum AN; ledger §6ko |
| `truth.py protein-referee` | (new; inline before) | The protein referee as a `Gene Name` / `Family ID` table. | used inline by `referee`, `rna-ceiling`, `edge-gap` |
| `npip_tbc1d3.py expr-recount` … `lattice-report` | the 11 `layer_order/` scripts (table below) | One stage each; `all` runs both reproduce blocks in dependency order. | `LAYER_ORDER_NPIP_TBC1D3.md` §11, `NESTED_LATTICE_NPIP_TBC1D3.md` §11; registers 886, 887, 893, 1104 |
| `soto_replication.py genesets` | (new; the genesets were hand-made) | Derives the 2,334-gene and 1,793-gene genesets from S1C. | §6ip |
| `soto_replication.py edges` | `soto_replicate_from_sedef.py` | Steps 1-4: SEDEF CIGAR walk → shared-exon edge TSV. | ledger §6ie-§6ip |
| `soto_replication.py cluster` | `soto_cluster_from_shared.py` | Steps 5-6: components → famCN MAD split → families. | §6if-§6ip |
| `soto_replication.py dennislab` | `soto_cluster_dennislab_algorithm.py` | The Dennis-lab notebook algorithm (a parked arm). | §6if |
| `soto_replication.py famcn` | `famcn_from_wssd.py` | WSSD read-depth famCN at arbitrary v2.0 intervals. | §6ie, §6il, §6io |
| `soto_replication.py score` | `soto_score_against_truth.py` + `soto_bipartite_match_score.py` | ARI / exact / pair P-R-F1 (`--only pairs`) and bipartite family matching (`--only bipartite`) vs S1C. | §6ih-§6ip |
| `soto_replication.py edges --exon-mapback` | scratch `soto_reconcile/frozen/build_exons.py` + `build_exon_pairs.py` | Soto's released exon map-back (samtools faidx → `minimap2 -c --end-bonus 5 --eqx -N 50 -p 0.5` → same-strand ≥ 0.99 exon cover) → edge TSV; byte-identical to the frozen table. | `PREREG_soto_reconciliation_2026-09-29`; register 1162, 1166 |
| `soto_replication.py cluster --pair-mad` | scratch `soto_reconcile/frozen/recon_lib.py` `cluster_pair` | Soto's released family rule (per-pair MAD < 1, coding-gene closure, non-coding leaves = a cover; collapsed for scoring). | register 1162-1165 |
| `soto_replication.py score --split/--half`, `--drop-family` | scratch `soto_losses/frozen/lib.py` `score_half` | One half of the frozen split; a truth family removed (the FAM90A sensitivity). | register 1158, 1170 |
| `soto_replication.py famcn --interval exons\|sd98 --samples all` | scratch `soto_famcn269/{build_intervals,compute_matrix,write_table}.py` | Gene-level WSSD famCN over merged CAT exons or Soto's gene body ∩ SD98, every SGDP track minus their outlier, cached per-sample matrix; reproduces `famcn_ours_all{,wssd}.tsv`. | `PREREG_soto_famcn_allwssd_2026-09-29`; register 1168-1170 |
| `soto_replication.py ladder` | scratch `soto_reconcile_verify/v_ourcn.py`, `soto_famcn269/run.py` | Sequence only 0.73 → our famCN (10 / 268 samples; exons / Soto's interval) 0.92 / 0.89 / 0.93 → S1C 0.97, with exact families and the ARI without FAM90A. | register 1169, 1170 |
| `parcn_assembly.py regions` … `analyze` | scratch `soto_parcn_asm/{build_q,kc30.c,kn30.c,analyze}.py` | S1E regions + controls → 30-mers → exact counts per assembly (meryl or numpy; the C counters' tables are read as they are) → SPEC / FAM rule → parCN, famCN, clauses. | `PREREG_soto_parcn_assembly_2026-09-29`; register 1171-1174 |

### Old name → new command (every file wave 7 removed — and the 2026-10-05 retirements)

A document that cites one of these paths or names resolves here. The old file itself is at tag `notebook-2026-09-24`.
The arguments are unchanged unless the "note" column says otherwise.

| old path (as cited) | now | note |
|---|---|---|
| `adjudicated_truth.translate` (function) | `lib.translate_phased` | 0-based segments, honours the first segment's phase; `protein_edge_gap.translate` is `lib.translate_refseq` (1-based, phase ignored) |
| `soto_vs_us_referee.protein_referee` (function) | `truth.protein_referee` / `truth.py protein-referee` | now writes `PREFIX.families.tsv` (`Gene Name`/`Family ID`) instead of returning the dict only |
| `bench/adjudicated_truth.py build …` | `bench/truth.py adjudicated …` | `build` had raised `TypeError` in `mcl_port` since 21d6c5c9 (B13); now fixed, and equal to the numpy-era build byte for byte |
| `bench/adjudicated_truth.py score …` | `bench/score.py adjudicated …` | |
| `bench/annotation_nodes.py KIND GFF CONTIGS OUT` | `bench/truth.py nodes KIND GFF CONTIGS OUT` | |
| `bench/copy_assign_excision.py FAM X OUT` | `bench/sim.py excise FAM X OUT [--bam --fasta --bin --threads]` | the hard-coded BAM / FASTA / BIN became flags, with the old values as defaults |
| `bench/copy_assign_read_truth.py sim TSV FA IDX OUT SEED` | `bench/sim.py copies TSV FA IDX OUT SEED [--threads 4]` | ⚠ stable seeds (B2): the reads differ from every earlier run |
| `CATALOG_TSV=CAT bench/copy_assign_read_truth.py score P O` | `bench/score.py reads --catalog CAT P O` | `CATALOG_TSV` is still honoured |
| `bench/copy_assign_tool_bakeoff.py calls …` | `bench/score.py bakeoff-calls …` | |
| `bench/copy_assign_tool_bakeoff.py compare …` | `bench/score.py bakeoff-compare …` | samtools output is streamed (B6) |
| `bench/eichler_compare.py …` | `bench/score.py eichler …` | |
| `bench/heldout_family_score.py …` | `bench/score.py heldout …` | `--exact-only` (the B4 fix) is off by default |
| `bench/ideal_chromosome_sim.py …` | `bench/sim.py chromosome …` | |
| `bench/identity_spectrum.py …` (tier mode) | `bench/score.py spectrum …` | `--estimator nm_bl --coverage query_over_min` are the defaults (the old rule) |
| `bench/identity_spectrum.py --gtf x --ref REF.gtf --fasta x --chrom C --compara CMP --out O --catalog COPIES [--universe U] [--referee R] [--gff-genes G]` | `bench/score.py pairs --members COPIES --genes REF.gtf\|G --chrom C --truth compara:CMP\|families:R [--universe U]` | the unused `--gtf/--fasta/--out` were dropped (B8) |
| `bench/locus_reads.py BAM CHROM START END` | `bench/score.py locus-reads BAM CHROM START END` | |
| `bench/locus_reads.py::reads_with_block_in`, `::spanning_genes`, `::reads_overlapping_span`, `::aligned_blocks` | `bench/lib.py::` the same names | docstrings kept verbatim |
| `bench/member_completeness.py ARM REF UNI GFF CHROM LABEL` | `bench/score.py members --gtf ARM --ref REF --universe UNI --chrom CHROM --label LABEL` | the unused `GENES_GFF` was dropped |
| `bench/missing_copy_sim.py MODE GTF FA CHROM K DIV OUT SEED` | `bench/sim.py missing-copy MODE GTF FA CHROM K DIV OUT SEED [--threads 4]` | ⚠ stable seeds (B2) |
| `bench/protein_edge_gap.py …` | `bench/score.py edge-gap …` | library: `longest_cds` → `lib.longest_cds`, `translate` → `lib.translate_refseq`, `protein_edges` → `truth.protein_edges` |
| `bench/protein_families.py build …` | `bench/truth.py protein …` | library: `excluded`, `pair_hsps`, `edges_from`, `load_genes` → `truth.*` |
| `bench/protein_families.py score …` | `bench/score.py protein …` | |
| `bench/referee_band_score.py CLUSTERS LOCI.gff3 LABEL` (in `/mnt/linuxdisk/tmp/gw22/sec/` = `$S`) | `bench/score.py pairs --members $S/CLUSTERS --genes $S/ref/NC_073244.2.genes.gff --chrom NC_073244.2 --truth families:$S/ref/NC_073244.2.tsv --expressed $S/ref/NC_073244.2.expressed.tsv --bands paf:$S/ref/referee_mrna.paf --label LABEL` | the unused `LOCI.gff3` was dropped |
| `bench/rna_truth_from_protein.py …` | `bench/score.py rna-ceiling …` | the referee alone: `bench/truth.py protein-referee` |
| `bench/sim_reads.py` (`from sim_reads import simulate_reads`) | `from sim import simulate_reads` (`write_fastq` too) | |
| `bench/soto_vs_us_referee.py …` | `bench/score.py referee … [--threads 4]` | the old file raised `NameError` on every run from 8db314c7 on (B1); its `pair_scores` / `gene_names` → `lib.pair_scores` / `lib.gene_key_names` |
| `bench/tandem_copy_sim.py …` | `bench/sim.py tandem …` | |
| `bench/layer_order/lo_expr_recount.py OUT [--ignore IDS] EXTRA…` | `bench/layer_order/npip_tbc1d3.py expr-recount OUT [--ignore IDS] EXTRA…` | every stage takes `--root DIR` (default: the frozen tree) |
| `bench/layer_order/lo_corrected_tables.py` | `npip_tbc1d3.py corrected-tables` | `catalog_keys` / `membership` / `CATALOGS` / `LIT` → `lattice_common` |
| `bench/layer_order/lo_analysis.py` | `npip_tbc1d3.py layer-order` | `c_tree` / `bip_jaccard` / `f1` / `hgnc_all` / `soto_ok` → `lattice_common`; `score` → `lattice_common.score_lo` |
| `bench/layer_order/lattice_edges.py` | `npip_tbc1d3.py lattice-edges` | its head (exec'd by check_c2) → `lattice_common.catalog_context` |
| `bench/layer_order/lattice_expr.py` | `npip_tbc1d3.py lattice-expr` | |
| `bench/layer_order/lattice_levels.py` | `npip_tbc1d3.py lattice-levels` | `shortest_path` → `lattice_common.shortest_path` |
| `bench/layer_order/lattice_truth.py` | `npip_tbc1d3.py lattice-truth` | `c2` / `score` → `lattice_common.c2` / `score_counts` |
| `bench/layer_order/lattice_filtration.py [--l1 c2_loose]` | `npip_tbc1d3.py lattice-filtration [--l1 c2_loose]` | |
| `bench/layer_order/lattice_check_c2.py` | `npip_tbc1d3.py lattice-check-c2` | it had not run since 2026-09-19 (F2, F2b); `denovo_shared_def.ExonIndex` → `lattice_common.IntervalIndex` |
| `bench/layer_order/lattice_report_tables.py` | `npip_tbc1d3.py lattice-report` | `bfs_path` → `lattice_common.shortest_path` |
| `bench/layer_order/soto_map.py` (`load`, `map_gene`, `FIELDS`) | `lattice_common.soto_load`, `soto_map_gene`, `SOTO_FIELDS` | |
| `bench/soto/soto_replicate_from_sedef.py …` | `bench/soto/soto_replication.py edges …` | `--s1e` is optional (default `bench/soto/soto_parCN_S1E.tsv`) |
| `bench/soto/soto_cluster_from_shared.py …` | `soto_replication.py cluster …` | default `--mad-statistic mean` kept |
| `bench/soto/soto_cluster_dennislab_algorithm.py …` | `soto_replication.py dennislab …` | default `--mad-statistic median` kept |
| `bench/soto/famcn_from_wssd.py …` | `soto_replication.py famcn …` | the `--s1e` default is relative to the module, not the cwd |
| `bench/soto/soto_score_against_truth.py …` | `soto_replication.py score --only pairs …` | `--truth` is optional (default S1C) |
| `bench/soto/soto_bipartite_match_score.py …` | `soto_replication.py score --only bipartite …` | a plain `score` prints both |
| `bench/soto/soto_attach_noncoding_members.py …` | `soto_replication.py cluster --full-geneset …` | its `main()` was already superseded in §6ii (same partition); `attach()` kept |
| `bench/soto/soto_replicate_clustering.py …` | not replaced | its minimap2 map-back path was superseded by the SEDEF path (§6ie); `load_exons()` kept |
| `bench/soto/rustlib.py` | not replaced | 0 importers since wave 5; cited only as provenance of the frozen E_r mirror (`docs/seeded_family_definition.md`, register 1044, `denovo_pipeline.rs` doc comments) |
| `bench/annotation/cat_rekey_truth.py` | retired 2026-10-05 (script index) | zero references outside its own docstring; the CAT_RERUN_PROTOCOL describes step 1 by ruling only. Recover: `git show 7e9421bd:bench/annotation/cat_rekey_truth.py` |
| `bench/annotation/sq3_cat_table.py` | retired 2026-10-05 (script index) | superseded by `gffcmp_cat_table.py` (the SQANTI3_CAT doc names `gffcmp_cat_table.py` + `sq3_cat_run.sh`, never this). Recover: `git show 7e9421bd:bench/annotation/sq3_cat_table.py` |
| `bench/rna_allele/catalog.py` | retired 2026-10-05 (script index) | zero references of any kind (the prereg describes its role, never its path). Recover: `git show 7e9421bd:bench/rna_allele/catalog.py` |

**Earlier names of the same code.** Older documents cite some of these scripts by names they had before wave 7. Three
of those names never sat at a notebook tag; read them with `git show 8db314c7:bench/<name>`. A run older than the tag
used the code at its own commit, so check out that commit to reproduce it exactly.

| cited as | became | now |
|---|---|---|
| `bench/copies_read_truth_sim.py`, `bench/copies_read_truth_score.py` (tag `notebook-2026-09-23c`) | `copies_read_truth.py sim` / `score` (wave 6), then `copy_assign_read_truth.py` (publishing names, 2026-09-24) | `sim.py copies` / `score.py reads` |
| `bench/copies_read_truth.py` (commit 8db314c7) | `copy_assign_read_truth.py` | `sim.py copies` / `score.py reads` |
| `bench/tool_bakeoff.py` (`notebook-2026-09-23c`) | `copies_tool_bakeoff.py calls` (wave 6), then `copy_assign_tool_bakeoff.py calls` | `score.py bakeoff-calls` |
| `bench/hard_locus_bakeoff.py` (`notebook-2026-09-23c`) | `copies_tool_bakeoff.py compare`, then `copy_assign_tool_bakeoff.py compare` | `score.py bakeoff-compare` |
| `bench/copies_tool_bakeoff.py` (commit 8db314c7) | `copy_assign_tool_bakeoff.py` | `score.py bakeoff-calls` / `bakeoff-compare` |
| `bench/copies_excision.py` (`notebook-2026-09-23c`) | `copy_assign_excision.py` (a pure rename) | `sim.py excise` |
| `bench/missing_sim_copies.py` (commit 8db314c7) | `missing_copy_sim.py` | `sim.py missing-copy` |
| `/mnt/linuxdisk/tmp/gw22/missing/simB.py GTF FA K DIV OUT SEED` (out of repo; chr20 hard-coded) | — | `sim.py missing-copy genomic GTF FA chr20 K DIV OUT SEED` |
| `bench/neighbourhood_jaccard.py` (`notebook-2026-09-23c`) | retired in wave 6; its `gene_names` was inlined into `soto_vs_us_referee.py` | `lib.gene_key_names` (the analysis itself is only at the tag) |
| `bench/guided_min.py` (`notebook-2026-09-23c`) | retired in wave 6; its `load_genes` was inlined into `annotation_nodes.py` | `truth.nodes_load_genes` (the pipeline itself is only at the tag) |

### Where the output is not the old output

- **`sim.py copies` and `sim.py missing-copy` draw different reads from every earlier run (B2).** The old scripts
  seeded their per-copy and per-gene RNGs with Python's `hash(str)`, which is salted per process, so no earlier run
  could be reproduced read for read (PYTHONHASHSEED 0 and 1 gave different reads). They now seed with
  `sim.stable_seed()`. Two runs give the same output, and with the old seeding restored under a fixed
  PYTHONHASHSEED the new code equals the old code byte for byte. The numbers measured on the old runs (REPRODUCE's
  copies read-truth "Expected" line, the missing-copy 40/40 positive control) must be re-measured, not compared read for read.
- **`npip_tbc1d3.py` pins `PYTHONHASHSEED=0`.** Seven layer-order outputs break ties by set iteration order (N1). The
  pinned rerun equals the old code under seed 0; the frozen 2026-09-16 files carry an unrecorded seed's tie order (the
  same rows and numbers, some in a different order).
- **`score.py pairs`** breaks two ties that the old scripts left to string-hash order by a fixed rule. On every
  recorded input the old output was the same under PYTHONHASHSEED 0 to 3, and the new output equals it.
- **`score.py spectrum`**: the mmseqs `t3.m8` is identical as a set, not line for line (multi-threaded line order).
- **Scoring disagreements between the old scripts were not unified.** Each subcommand keeps its own script's rule,
  under a distinct name (`bipartite_items` vs `bipartite_families`, `translate_refseq` vs `translate_phased`,
  `protein_edges` vs `edges_from`, the per-script member→gene rules). A better rule exists only behind a flag
  (`spectrum --estimator/--coverage`, `heldout --exact-only`).

### Orphan READMEs (4)

They describe outputs, or exporter scripts, that earlier waves archived; the files they describe are not in the tree.

| file | title |
|---|---|
| `mechanism/demo/README.md` | V4c — identity-gradient frontier demo |
| `soto/dna_graphs/README.md` | Soto DNA variation graphs -- all families |
| `soto/family_definition_graphs/README.md` | Rustle family-definition graphs |
| `soto/member_similarity_graphs/README.md` | Compact family-member similarity graphs |

### Reports (80)

| report | title | last change |
|---|---|---|
| `ASSEMBLER_WIDENING.md` | Assembler read-isoform widening + single-exon strand — vs `docs/PREREG_assembler_widening_2026-09-18 | 2026-09-18 |
| `ASSEMBLE_ONLY_MODE.md` | `--assemble-only`: the assembler product, with none of the all-vs-all work | 2026-09-19 |
| `ASSEMBLY_POLISH.md` | Assembly polish: matching StringTie in `--assemble-only` mode (§6p8, 2026-09-19) | 2026-09-23 |
| `CHIMERA_POLICY.md` | `--chimera-policy` — measured against `docs/archive/2026-09/PREREG_chimera_policy_2026-09-18.md` (md5 57f578ff0c4e2e | 2026-09-18 |
| `CHR16_JUNCTION_MAJORITY_ARM.md` | The chr16 arm `build_spliced_seq_with` demands before `RUSTLE_JUNCTION_MAJORITY` can be a default | 2026-09-18 |
| `CHR20_ASSEMBLER_COMPARISON.md` | Chr20 assembler comparison: ours vs StringTie vs FLAIR (gffcompare + SQANTI3) | 2026-09-16 |
| `CLUSTERING_OPERATOR_BAKEOFF.md` | Clustering-operator bakeoff on the L2 copy graph — DESCRIPTIVE, development families only | 2026-09-18 |
| `COPY_ASSIGNMENT_AND_GATE.md` | Copy Assignment And Gate (consolidated) | 2026-09-01 |
| `CROSS_SPECIES_NPIP_CONJUNCT.md` | Agent 3 of 4 — the certificates | 2026-09-17 |
| `DEFINITIONS_FORMAL.md` | Five Concepts, Four Baselines: Paralog, Segmental Duplication, Multi-Copy Gene Family, Expansion, an | 2026-08-14 |
| `DENOVO_PIPELINE.md` | Denovo Pipeline (consolidated) | 2026-09-01 |
| `FALSE_NEGATIVES.md` | False negatives: what the pipeline misses, and why | 2026-08-26 |
| `FAMILY_CERTIFICATES_NPIP_TBC1D3.md` | Family certificates on NPIP and TBC1D3: where each family is an exact connected component, and with  | 2026-09-17 |
| `FAMILY_DEF.md` | Family Definition (consolidated) | 2026-09-01 |
| `FAMILY_LEVELS_AND_RELATED.md` | Family Levels (RNA/DNA/Protein) & Related Methods (consolidated) | 2026-09-01 |
| `FEX_SWEEP_LORO.md` | Raising `--min-shared-exon-frac` from 0.30 to 0.60 — leave-one-region-out validated | 2026-09-18 |
| `GAP_CLOSED_FRACTION.md` | Gap-closed fraction: read-isoform widening and evidence-based admission floors, measured relative to | 2026-09-17 |
| `GATE_CENSUS_NPIP.md` | Where pass-1 skeletons die, and why the "ceiling" was not a depth limit | 2026-09-18 |
| `GENOME_WIDE_BAKEOFF_2026-09-22.md` | Genome-wide `--assemble-only` bakeoff: ours vs StringTie vs FLAIR | 2026-09-23 |
| `GFFCOMPARE_CHR20_2026_09_19.md` | gffcompare on chr20: ours vs StringTie vs FLAIR, with today's assembly settings | 2026-09-19 |
| `GTF_SECONDARY_POOL.md` | `RUSTLE_GTF_SECONDARY` — admitting secondary alignments into the `--gtf` read pool | 2026-09-18 |
| `IDEAL_WIDENING_K5.md` | Read-isoform widening at k = 5 on the idealized simulated substrate (agent 1 of 2) | 2026-09-17 |
| `ISOSEQ_FLAIR_MECHANISMS.md` | isoseq collapse and FLAIR: as comparison arms, and as mechanisms (§6q6, 2026-09-19) | 2026-09-19 |
| `JUNCTION_AND_READTHROUGH_RULES.md` | Adopting the two proposed definition changes: what each form costs, and why none of them is adoptabl | 2026-09-17 |
| `JUNCTION_MAJORITY_CHR16.md` | Splitting the `build_spliced_seq` bucket — and the chr16 arm the code asked for | 2026-09-18 |
| `LAB_DATASET_BAKEOFF.md` | Against the lab's own isoseq / StringTie / FLAIR runs (§6q7, 2026-09-19) | 2026-09-19 |
| `LATTICE_RULE_STRENGTHENERS.md` | Strengthening the DNA levels of the nested edge-test lattice: five strengtheners, swept, on NPIP and | 2026-09-17 |
| `LAYER_ORDER_NPIP_TBC1D3.md` | Layer order for NPIP and TBC1D3 (human T2T-CHM13): protein P, DNA catalog E1 ("D"), subfamily clades | 2026-09-24 |
| `LOCUS_ASSEMBLY_NPIP.md` | Locus assembly at NPIP — measured against `docs/archive/2026-09/PREREG_locus_assembly_2026-09-18.md` (md5 02237f9d6d | 2026-09-18 |
| `LOCUS_WIDTH_GAP.md` | Locus formation (node width and composition) vs annotated gene records — agent 1 of 2 | 2026-09-17 |
| `MERGED_LOCI_LAYER.md` | The MERGED-LOCUS layer: real fusions recorded as dual membership, outside the partition | 2026-09-19 |
| `NESTED_LATTICE_NPIP_TBC1D3.md` | Nested edge-test lattice on NPIP and TBC1D3 (human T2T-CHM13) | 2026-09-24 |
| `NODE_CUT_RULE.md` | The NODE CUT rule — measured against `docs/archive/2026-09/PREREG_node_cut_2026-09-18.md` (md5 2af3393070d6c2ded8db3 | 2026-09-18 |
| `NO_READTHROUGH_COUNTERFACTUAL.md` | A world with no readthroughs: it does not rescue the family definition, and on real data it cannot b | 2026-09-18 |
| `NPIP_DISHUCK_TRUTH_CHECK.md` | NPIP subfamily truth checked against Dishuck et al. 2025 | 2026-09-16 |
| `NPIP_IDEAL_EXPRESSION.md` | Agent 2 of 3 — certificates on the idealized synthetic substrate, plus the RNA-structure conjunct | 2026-09-17 |
| `NPIP_MEMBERSHIP_RESCORE.md` | NPIP membership re-run of the shared-junction conjunct t_J (k = 2, δ = 0) | 2026-09-17 |
| `NPIP_NODE_LADDER.md` | NPIP node ladder: annotated DNA nodes → de novo shared-definition nodes (human CHM13, 2026-09-17) | 2026-09-17 |
| `NPIP_NODE_RESCORE.md` | NPIP node arms re-scored: SCORER v2 (one-to-one copy mapping) + GATE v2 (agreement with guided A1) | 2026-09-17 |
| `NPIP_PER_MEMBER_METRICS.md` | NPIP per-member precision / recall / bipartite matching — human CHM13 (2026-09-16) | 2026-09-16 |
| `NPIP_PER_MEMBER_WHOLECHR16.md` | NPIP per-member metrics on whole-chr16 catalogs, with single-exon mapping variants — human CHM13 (20 | 2026-09-17 |
| `NPIP_READ_GROUP_NODES.md` | NPIP read-group nodes vs shipped de novo nodes (human CHM13, 2026-09-17) | 2026-09-17 |
| `NPIP_SIM_CEILING.md` | NPIP algorithmic-ceiling simulation — vs `docs/archive/2026-09/PREREG_npip_sim_2026-09-18.md` (md5 17be6b031092b79b3 | 2026-09-18 |
| `PERFORMANCE_AND_IO.md` | Performance And Io (consolidated) | 2026-07-09 |
| `PRECISION_LEVERS_CHR20.md` | Getting more transcripts, or better precision — measured on chr20; and what `-R`/`-Q` actually do | 2026-09-19 |
| `READ_ISOFORM_LOCUS.md` | Read-isoform locus and node-admission floor, pre-registered — agent 1 of 2 | 2026-09-17 |
| `RNA_LEVEL_DEFINITION.md` | An RNA-level family definition scored against RNA-DERIVED truth | 2026-09-18 |
| `SOTO_AS_A_REFINEMENT.md` | Are Soto's families a REFINEMENT of ours? (each Soto family inside one of ours) | 2026-09-18 |
| `SOTO_BENCHMARK.md` | Soto benchmark — RNA copy recovery on the human segmental-duplication catalog | 2026-07-16 |
| `SOTO_FAMILY_LOCUS_FIDELITY_2026-09-22.md` | How faithfully does each Soto family's genes get reproduced by our de novo loci? | 2026-09-22 |
| `SQANTI3_POLISH.md` | SQANTI3 on the polished `--assemble-only` output (§6q5, 2026-09-19) | 2026-09-19 |
| `STRAND_ASYMMETRY_AND_REALISTIC_SIM.md` | Strand fix for the shared-definition node set: four variants on two substrates (agent 1 of 2) | 2026-09-18 |
| `STRAND_V4_SCORER_V3.md` | SCORER v3 + genome-wide family panel: V1 / V3 / V4 on S-IDEAL, U00, U20, U40 (agent 1 of 2) | 2026-09-18 |
| `TBC1D3_GUITART_TRUTH_CORRECTION.md` | TBC1D3 subfamily truth corrected from Guitart 2024 Fig 6B/6C | 2026-09-16 |
| `THEORY.md` | Theory (consolidated) | 2026-09-01 |
| `TPM_AND_LOCUS_BED.md` | TPM in the GTF, and a locus BED that shows how close our loci are to the annotation (§6r5, 2026-09-1 | 2026-09-19 |
| `V4_GORILLA_TIEBREAK.md` | V4 on real gorilla data — the tiebreak (agent 1 of 2) | 2026-09-18 |
| `V4_HELDOUT_NOISE_CALIBRATED.md` | V4 on held-back substrates, with the leader rule's noise floor measured and the family clause calibr | 2026-09-18 |
| `V5_RETIRE_PLACEHOLDER.md` | Verification (independent recompute) — agent 2 of 2 | 2026-09-18 |
| `VALIDATION_AND_STATUS.md` | Validation, Reviews & Objective Status (consolidated) | 2026-09-01 |
| `mechanism/consolidation_divergences.md` | Consolidation divergences (deliverable B) | 2026-07-21 |
| `families_expanded_family_audit/README.md` | Expanded families known-family purity audit | 2026-08-19 |
| `families_fresh_emission_validation/README.md` | families fresh-emission validation | 2026-08-19 |
| `families_gene_family_audit/README.md` | families typed gene-family audit | 2026-08-19 |
| `families_golga2_subfamily_audit.md` | GOLGA2 versus GOLGA6/8: family or false merge? | 2026-08-26 |
| `families_outgroup_rooting_poc/README.md` | families single-outgroup rooting proof of concept | 2026-08-19 |
| `families_provenance_witness_prototype/README.md` | families duplication-provenance witness prototype | 2026-08-19 |
| `soto/MEETING_2026_08_04.md` | families status: what is established, what was refuted | 2026-08-04 |
| `soto/bam_tie_signals.md` | BAM signals for multimapper ties: what AS can't do, what `de` fixes, and what's still unused | 2026-08-14 |
| `soto/candidate18_classification.md` | SD classification of the 18 "no-Soto-homology" RNA candidates | 2026-08-22 |
| `soto/coordinate_version_check.md` | Coordinate-version check: Soto BED vs the A119b BAM (CHM13 v1 vs v2) | 2026-07-23 |
| `soto/dna_ceiling_rna_subset.md` | The T2T DNA graph is the 100% ceiling; RNA is a faithful subset | 2026-07-23 |
| `soto/dna_vs_rna_mode.md` | DNA vs RNA, one engine: reproducing Soto's families from the genome vs from transcripts | 2026-07-27 |
| `soto/exon_homogenized_nonexon_signal.md` | Exon-homogenized copies carry recoverable non-exon signal — PPIAL4 (ID_431) | 2026-07-21 |
| `soto/gate_robustness.md` | Soto gate robustness — do the readthrough / mis-chain gates distort detection? (2026-07-23) | 2026-09-01 |
| `soto/merge_quality_analysis.md` | Over- and under-merging in the DNA family partition — diagnosis and levers | 2026-09-01 |
| `soto/nonexon_rescue.md` | Non-exon-signal rescue POC — 24 K=0-bearing Soto families | 2026-07-21 |
| `soto/precision_recall_audit.md` | Soto precision/recall audit — current binary (2026-07-23) | 2026-07-23 |
| `soto/soto_sensitivity_precision.md` | Soto per-family sensitivity / precision — updated 2026-07-21 | 2026-07-21 |
| `soto/tied_seed_eval.md` | Tied-secondary seeding — Phase-1 benchmark result (2026-07-22) | 2026-07-23 |

---

<!-- chapter 8: formerly figures/README.md -->

## Tables of the publication figures

The measurements behind the figures of the Rustle paper. The figures themselves are drawn in artifacts from these
tables; the matplotlib rendering (`make.py plot`, `out/`) was removed on 2026-12-05. Every plotted number lives in a small tidy table under `data/`, with a
provenance header (generator, git commit, date, and each input file with its size and mtime). The
tables are all a figure needs, on any machine; they regenerate from the raw inputs with one command.

```bash
python3 figures/make.py list                  # what each figure claims and which tables it reads
python3 figures/make.py check                 # every table present with provenance
cp figures/inputs.example.tsv figures/inputs.local.tsv   # then edit the paths for this machine
python3 figures/make.py data figN             # regenerate one figure's tables from the raw inputs (see below)
python3 figures/make.py data fig2 --set fig2_arms=rustle,stringtie   # override one input key for a call
python3 figures/make.py data fig4 --recorded  # figures 4-7: tabulate the recorded development runs (light) into data_recorded/
python3 figures/make.py samples --verify      # the sample registry, resolved; files, indexes and contig names checked
python3 figures/make.py runs --dry-run        # the genome-wide run queue, every sample x stage, with estimated cost
python3 figures/make.py runs --sample chimp_PTR --stage assemble   # run one genome-wide stage (HEAVY; cached)
python3 figures/make.py runs --sample chimp_PTR --stage catalog    # bounded call: exit 75 = run the same command again
python3 figures/make.py runs --sample S --stage ST --restamp PROOF.tsv   # re-stamp a stale stage from a cmp proof (no run)
```

### Requirements

Python 3 (built with 3.14) with numpy, pysam and scipy; on PATH: samtools, minimap2, gffcompare;
mmseqs and blastp only for the supplementary protein material (the translated-search comparator of fig. 6s-protein,
the protein-homology secondary references when requested, and the manual protein step of fig. S-P); SQANTI3 5.5 in its
own conda env (`sqanti3_env`, `sqanti3_dir`); the Rust binaries (`bin`; the `families` stage needs a `mcl_families`
that writes the copy table, `--help` naming `<out>.copies.tsv`).

### Layout

| file | role |
|---|---|
| `figlib.py` | style (7 pt sans, 89/183 mm widths, editable PDF text), the validated tool palette, tidy-table IO with provenance, the UpSet helper, `run`/`fresh`/`work_dir` for cached heavy steps |
| `samples.tsv`, `samples.py` | the sample registry (6 samples, 4 species; cells name keys of the inputs file) and the genome-wide run cache (`make.py samples`, `make.py runs`; see below) |
| `assembly.py` | shared provisioning for the assembly figures (and the transcript-mode wording, `MODE_DENOVO_METHODS`, `GUIDED_NA`): our assembler in both seeding configurations from the run cache (`${work}/runs/<sample>/<sample>.gtf`, `<sample>.primary.gtf`), every arm and the annotation restricted to the evaluation contigs, gffcompare runs and parsers (`${work}/assembly/<species>/eval_<contigs>/`) |
| `_sqanti.py`, `_copies.py`, `_families.py`, `_families_recovery.py`, `_liftoff.py` | helpers of figures 2, 4-5, 6, 7 and 8 (`_liftoff.copy_pairs` / `pair_families`: the Liftoff copy-pair family reference of figs 6s, 7 and 8) |
| `_lrc.py`, `test_lrc.py` | %LRC (LRGASP long-read coverage: the share of each model's exonic length under primary aligned read bases), a reporting metric only, no figure reads it: `python3 figures/_lrc.py union|score|tables --sample ID` (cached under `${work}/lrc/`; docs/archive/2026-09/PREREG_lrc_metric_2026-09-29.md); `python3 figures/test_lrc.py` |
| `fig_*.py` | one module per figure: `META`, `build(cfg, data_dir, force)`, `plot(data_dir, out_dir)` |
| `captions/<fig>.md` | caption, claim, provenance and caveats of each figure |
| `inputs.example.tsv` | every raw input the builders read (this machine's paths), and every optional key as a `# key<TAB>value` comment; copy to `inputs.local.tsv` |
| `data/` | the plotted tables (21 tables, all rebuilt 2026-09-25 from the current binaries; `data_recorded/` holds `--recorded` tables and is not tracked) |

### Rules every figure follows

- **Species are never pooled.** Gorilla (OR6737 testis, GGO reference) and human (A119b, CHM13 v2.0) are separate
  panels; every read-derived table has a `species` column.
- **Apples-to-apples comparisons, one mode per panel.** The tool comparisons of figures 1-3 are annotation-free
  (de novo) on every side: Rustle assemble (reads + genome), StringTie 3.0.1 `-L` without `-G`, FLAIR 3.0.1 collapse
  without annotation (`flair correct` skipped), IsoSeq collapse 26.2.0, all run on the same BAMs (checked in
  `benchmark_collapse/run_stringtie.sbatch` and `run_flair.sbatch`). Every tool-comparison figure prints that mode on
  its first line and in its caption. Annotation-guided tool runs (StringTie `-G`, FLAIR with the annotation) are
  registered per sample (`samples.tsv` columns `stringtie_guided_gtf`, `flair_guided_gtf`; empty today) and are
  scored by the same code into separate tables and figures (`fig1g_guided`, `fig2g_guided`, `fig3g_guided`) that
  build only when such a GTF exists; until then the figures say "guided comparison: not available (guided
  StringTie/FLAIR GTFs not supplied)". Rustle has no annotation-guided transcript assembly, so the guided figures
  have no Rustle row (docs/archive/2026-09/PREREG_guided_transcript_comparison_2026-09-25.md). Figure 7 compares Rustle's two
  FAMILY modes with each other (Rustle-internal, not a tool comparison); figure 8 compares Rustle's guided locus
  search with Liftoff like for like and scores the de novo loci against Liftoff as a reference. "Mode" always
  names its level (transcript, family, locus): GLOSSARY *Modes*.
- **One family definition, external references.** Rustle's families are its ONE default de novo family definition
  (user decision 2026-09-25): reads → loci seeded with secondary alignments within 2% of the best score → one
  representative per locus (its "positional exon sum") → families (`tools/rustle_pipeline.sh families` =
  `mcl_families --from-gtf`, exon-sum ≥ 0.60, MCL 2.8). Copy assignment (figs 4–5) consumes the same families through
  the stage's copy table (`<id>.fam.copies.tsv`). The `gw_family_catalog` copy catalog (`catalog` stage) is legacy:
  kept runnable, scored only as a labelled comparison. Protein is not in the default: the manual extra-sensitive step
  (`figures/protein_attach.py`) has its own supplementary figure (S-P). Main family figures use external references only
  (Ensembl Compara, Soto 2025 labelled not independent, Liftoff copies); the translated protein search and the
  protein-homology families appear only in supplementary figures, labelled comparator / secondary.
- **Same contigs for every method.** Figures 1-3 score every method genome-wide on every contig the sample's
  annotation covers (human: all but chrM, which CHM13 RefSeq does not annotate); the current human tables are still
  chr20-22 until the rebuild (each caption's Status box). Figures 4-8 name their scope.
- **Rustle's arm is the shipped pipeline** (`tools/rustle_pipeline.sh assemble`, loci seeded with secondary
  alignments within 2% of the molecule's best alignment score). "Rustle (primaries only)" is the same run with `--no-seed-secondaries`.
- **Palette** (validated for colour-vision deficiency on all pairs): Rustle blue, StringTie orange, FLAIR aqua,
  IsoSeq violet; primaries-only Rustle is hatched blue. Series are always labelled, never identified by colour alone.
- **Heavy steps run in the foreground, one at a time**, cached under `work` (default `/mnt/linuxdisk/tmp/rustle_figures`).
  Every step is cached, so re-running an interrupted `make.py data figN` resumes where it stopped. Never run
  `data all --force` (`--force` recomputes a figure's own steps; the genome-wide assemblies are recomputed only by
  deleting them).

### Samples and genome-wide runs

`samples.tsv` lists every sample; its cells are `${key}` references into the inputs file, which holds every machine path.
Numbers from different samples or species are never pooled; `id` names the sample in every table that has one.

| id | alias | species | tissue | reference | BAM records | lab baselines |
|---|---|---|---|---|---|---|
| `human_A119b` | `human` | human | unknown (the notes disagree) | T2T-CHM13 v2.0 | 68.0 M | StringTie, FLAIR, IsoSeq |
| `human_testis` | | human | testis (ENA ERR13885926) | T2T-CHM13 v2.0 | 9.1 M | none |
| `gorilla_OR6737` | `gorilla` | gorilla | testis | mGorGor1 GCF_029281585.2 | 10.7 M | StringTie, FLAIR, IsoSeq |
| `gorilla_KB3781` | | gorilla | fibroblast cell line (the reference individual) | mGorGor1 GCF_029281585.2 | 34.9 M | none |
| `chimp_PTR` | | chimpanzee | unknown | mPanTro3 GCF_028858775.2 | 4.0 M | none |
| `orangutan_PPY` | | orangutan | unknown | mPonPyg2 GCF_028885625.2 | 16.9 M | none |

Registry columns beyond the paths: `stringtie_gtf` / `flair_gtf` / `isoseq_gff` = the lab's annotation-free runs
(A119b and OR6737 only); `stringtie_guided_gtf` / `flair_guided_gtf` = annotation-guided runs of the same tools,
`-` for every sample until the user supplies them (a path, or a `${key}` of the inputs file). There is no Rustle
guided column: Rustle has no annotation-guided transcript assembly.

`make.py runs` runs every stage of `tools/rustle_pipeline.sh` GENOME-WIDE on the whole BAM of each sample, into
`${work}/runs/<sample>/` with the driver PREFIX `<sample>` (`assemble_primary`, `families_primary`:
`<sample>.primary`); the driver's `PREFIX.cache/` stays on in debug mode (`RUSTLE_DEBUG=1`). Stages: `assemble`, `assemble_primary`
(`--no-seed-secondaries`), `families` (THE default de novo family definition on `<sample>.gtf`, with its copy table
`<sample>.fam.copies.tsv` / `.fa` that copy assignment consumes), `families_primary` (the same on the primaries-only
assembly; OPTIONAL: only the supplementary fig. 6s-seeding reads it), `catalog` (LEGACY copy catalog, `--piecewise`;
no main figure needs it), `assign` (it reads the families' copy table since 2026-10-02, so it needs `families`; the
legacy catalog only with the driver's `--legacy-catalog`, not passed here; the driver's opt-in `candidates` stage, ruling
R14, is not a run-cache stage), `index` (a splice minimap2 index, only where none exists: chimpanzee, orangutan)
and `flag` (`--gff` = the sample's annotation, `--confirm` = the gorilla haplotype assemblies). A stage is skipped while its stamp `<stage>.key` matches the current key (BAM/FASTA/index/
annotation fingerprints, sha1 of the binaries, the driver's code hash, minimap2 version, `RUSTLE_*` environment,
upstream key); every run appends wall time and peak RSS to `<stage>.time`. It refuses to start while another heavy
process runs (one heavy run at a time); it does not take the machine lock itself, so wrap every call in
`flock -w 900 /mnt/linuxdisk/tmp/rustle_heavy.lock`. `--dry-run` prints the queue with an estimated wall time and peak
RSS per stage and the recorded runs each estimate rests on. Figure code reads the products with
`samples.product(cfg, sample, stage, name)` (a path; runs nothing) and never runs a stage implicitly.

**Bounded calls (exit 75 = run the same command again).** `catalog` builds its representatives one piece per unit
(`--piecewise`; a contig, or read-free sub-ranges of about 1 M records) within `catalog_budget_s` (420 s) per call,
then merges them in a later call. `families`, `families_primary` and `catalog` run their genome-wide minimap2
all-vs-all through `tools/mm2_shard.sh` (set in the child's environment; `runs_mm2_wrapper`): one shared index, query
shards mapped one at a time, each call bounded by MM2_SHARD_BUDGET_S (`runs_mm2_budget_s`, 480 s) and a deadline
(`runs_call_budget_s`, 560 s after the call starts). The shards concatenate to the single-run PAF byte for byte (cmp
on chr16 for both binaries), so the wrapper is not part of the stage key. `make.py runs` exits 75 when a call made
progress and work remains (pieces, the merge, shards, or `--max-stages` reached), and fails when an all-vs-all made no
progress in a whole call (one shard or the index does not fit the budget; raise the budget for that call).

**Re-stamping without a run.** When the binaries or the driver change but a stage's outputs provably do not,
`make.py runs --sample S --stage ST --restamp PROOF.tsv` writes the new stamp without running the stage. PROOF.tsv lists
`product<TAB>NAME<TAB>CACHED_PATH<TAB>FRESH_PATH` for every product of the stage (FRESH = made by the current code,
e.g. in a scratch PREFIX) and optionally `command<TAB>how FRESH was made`. It is refused unless the stage is stale only
through code fields (binaries, driver code, minimap2 build, or an upstream key whose stages are all fresh), every
product is listed once, every FRESH file is newer than the current binaries, and every pair is byte-identical (size and
sha1 computed at re-stamp time). The proof (path, sha1, text, per-product sha1, the old digest and the fields bridged)
is recorded in the stamp (`restamped`) and appended to `<stage>.restamp.log`.

The two assemblies figures 1-3 used (`${work}/assembly/{gorilla,human}/rustle*.genome.*`) were moved into the run
cache on 2026-09-25 (same inodes; the old names are symlinks) and adopted without re-assembly.

### Figures

| fig | module | shows | tables |
|---|---|---|---|
| 1 | `fig_intron_chain.py` | annotation-free comparison: gffcompare intron-chain sensitivity / precision of Rustle (both configurations), StringTie, FLAIR, IsoSeq collapse; sensitivity by read support; paired test on the >= 2-read stratum. Supplementary `fig1s_samples` (Rustle on all six samples), `fig1g_guided` (annotation-guided tools only, when registered) | `fig1_gffcompare`, `fig1_support`, `fig1_paired`; `fig1_samples`, `fig1_guided` |
| 2 | `fig_sqanti.py` | SQANTI3 structural categories, rules-filter PASS and FSM counts, same GTFs, annotation and mode as figure 1. Supplementary `fig2s_samples`, `fig2g_guided` | `fig2_sqanti_categories`, `fig2_sqanti_filter`, `fig2_sqanti_subcategories`; `fig2_samples_*`, `fig2_guided_*` |
| 3 | `fig_secondary.py` | annotated chains recovered by tie fraction of their reads; transcripts only reachable through secondary alignments within 2% of the best score; one example locus (annotation-free methods). Supplementary `fig3g_guided` | `fig3_ref_tie`, `fig3_bins`, `fig3_gain`, `fig3_example`; `fig3_guided_bins` |
| 4 | `fig_assignability.py` | per-read fate of simulated reads (MAPQ > 0, tied, decisive site, assigned, correct), one bar per sample; supplementary UpSet grid `fig4s_assignability_upset` | `fig4_assignability_upset` |
| 5 | `fig_assign_accuracy.py` | copy-assignment fraction assigned and fraction correct by identity band vs the aligner; hard-locus benchmark on real reads vs the annotation-free tools; supplementary `fig5s_margin_rule` (the alignment-score margin rule) | `fig5_assign_accuracy_bands`, `fig5_hard_locus`, `fig5_hard_locus_transcripts`, `fig5s_margin_rule_*` |
| 6 | `fig_family_spectrum.py` | the default de novo families across the protein-identity spectrum of Ensembl Compara pairs (a direct nucleotide alignment vs the families; precision against Compara); human samples. Supplementary `fig6s_seeding` (loci seeded with secondary alignments vs primaries only, each through the families stage, vs Compara ≥ 90% and Liftoff copy pairs; development: gorilla chr20 vs protein-homology families, secondary) and `fig6s_protein` (the translated protein search as a comparator, chr16) | `fig6_gw_*` (genome-wide) or `fig6_chr16_*` (development); supplementary `fig6s_seeding`, `fig6s_protein_tiers`, `fig6_gorilla_*` |
| 7 | `fig_family_recovery.py` | family recovery of Rustle's two FAMILY modes (de novo = the default definition, guided = the same rule on the annotation; Rustle-internal, not a tool comparison) against Compara families (primates), Soto 2025 (not independent), the NPIP set and Liftoff copy pairs (every species; de novo only): pairwise and one-to-one bipartite sensitivity / precision / F, per-family outcomes. Supplementary `fig7s_protein_homology` (protein-homology families, secondary) | `fig7_gw_*` (genome-wide) or `fig7_summary`, `fig7_per_family` (development) |
| 8 | `fig_loci.py` | loci in the Liftoff framework: Liftoff's self-lift (`-copies`) as the annotation-guided locus baseline, Rustle's guided search like for like, de novo loci, the default families (legacy catalog rows kept as a comparison) and missing-copy flags scored against it | the tables `fig_loci.py` lists (`fig8_*`) |
| 9 | `fig_loop.py` | the closed loop: tied reads assigned among the default families' copies (union test), given to their copy, re-assembled (`docs/archive/2026-09/PREREG_tied_read_loop_2026-09-25.md`; captions/fig9.md) | the tables `fig_loop.py` lists |
| S-P | `fig_protein_supp.py` | the manual extra-sensitive protein step (not the default) scored against Compara and Liftoff (`docs/archive/2026-09/PREREG_protein_attach_2026-09-25.md`; captions/figS_protein.md) | `figS_protein_*` |

The per-figure captions (claims, panels, n, provenance, caveats) are in `captions/`.

### Build order and cost: the genome-wide queue (2026-09-25, 4 threads, this WSL2 box)

Every heavy call runs in the foreground under the machine lock, one at a time, <= 10 min and <= 20 GB:
`flock -w 900 /mnt/linuxdisk/tmp/rustle_heavy.lock <command>`; if the lock is not acquired, skip and try later. Every
step is cached, so a repeated call resumes. "Repeat" = run the same command again while it exits 75. Costs are
measured (wall / peak RSS from `<stage>.time` and the phase-2 reports) unless marked "est.".

#### 1. Pipeline runs per sample (`make.py runs`; order chimp_PTR, human_testis, orangutan_PPY, gorilla_OR6737, gorilla_KB3781, human_A119b)

| step | command | cost per sample (measured unless est.) |
|---|---|---|
| assemble | `make.py runs --sample S --stage assemble` | first run adds the best-AS table (`as_table`, one pass over the BAM: A119b 544 s). Re-run with the table present: A119b 452 s / 2.6 GB, KB3781 169 s / 1.5 GB, PPY 96 s / 1.3 GB, OR6737 79 s / 1.3 GB, PTR 49 s / 0.9 GB, testis 30 s / 0.8 GB |
| assemble_primary | `--stage assemble_primary` | A119b 418 s / 2.0 GB, KB3781 156 s, PPY 91 s, OR6737 75 s, PTR 37 s, testis 22 s (all <= 1.2 GB except A119b) |
| index | `--stage index` (chimp, orangutan only) | done: PTR 182 s / 20.6 GB, PPY 438 s / 20.8 GB; nothing may run beside it |
| catalog | `--stage catalog`, repeat until exit 0 | pieces: PTR 26 pieces, 857 s over 4 calls; testis 25 pieces in 1 call (~110 s); PPY 31 pieces of 74-259 s / 2.8-5.9 GB each, 3-4 per call (~50 min); A119b about 80 pieces of 60-120 s (1.5-2.5 h est.; chr1 cut into 6 pieces, largest 83 s / 5.8 GB; the chr13 rDNA piece cannot be cut below 4.78 M records: 110 s / 11.1 GB). Then the merge + the k11 all-vs-all of the representatives through the wrapper: PTR 45,488 reps (118 Mb), 12 shards in 3 calls (~9 + 9 + 4 min; last call 250 s / 1.2 GB); testis 17,541 reps (17 Mb), 22 s / 0.26 GB. Larger samples (OR6737, PPY, KB3781, A119b) est. from the dry-run: 0.5-6 h each |
| families | `--stage families`, repeat until exit 0 | THE default family definition, needed by figs 4–8 (with its copy table: a `mcl_families` that writes it). NEVER RUN GENOME-WIDE (est.): the all-vs-all of the de novo locus bodies, locus FASTA A119b 1,980 MB, OR6737 1,010, PPY 1,004, KB3781 877, PTR 791, testis 324 MB; chr2 alone (163 MB) took 416 s, time roughly quadratic per contig (dry-run range 14 min-17 h per sample). The wrapper builds one asm20 index per sample first (2 Gb target: est. ~5 min / 5-6 GB; if it does not fit one call the stage fails as "no progress": raise `runs_mm2_budget_s` for that call) |
| families_primary | `--stage families_primary`, repeat | OPTIONAL (only the supplementary fig. 6s-seeding reads it; no main figure): the same on the primaries-only assembly; about the same cost again (est. 4-31 h over six samples); queue it last or skip it |
| flag | `--stage flag` | est. 10-28 min / 13-19 GB in ONE process (scan 8-25 min + 1 min per index): over the 10-min rule; needs a per-contig scan in `missing_copy_flag` or the user's approval for one longer foreground run |
| assign | `--stage assign` | not read by any figure (figs 4-5 run their own copy assignment); est. 6 min (PTR)-5 h (A119b) in one process: skip unless needed |

`make.py runs --dry-run` prints the live queue with these estimates; a stage's `.time` replaces its estimate once it
has run.

#### 2. Figure tables (`make.py data figN`; after the runs each figure needs)

| step | command | cost (est. from the phase-2 reports unless measured) |
|---|---|---|
| fig1 | `make.py data fig1 --set figs_budget_s=360`, repeat | 30-55 min in 5-9 calls: gffcompare of every method (human IsoSeq collapse 107 s / 5.1 GB measured), exact-chain read support per contig (human 11-23 min) |
| fig2 | `make.py data fig2 --set fig2_part=samples --set figs_budget_s=300`, repeat; then without `fig2_part` | 573 SQANTI3 calls, 12.7-25.2 h in total (< 3 GB per call); the Rustle-on-every-sample part first (3-5 h) |
| fig3 | `make.py data fig3 --set figs_budget_s=360`, repeat | 20-45 min: human per-transcript counts 17-40 min (67.6 M records, I/O-bound) |
| fig4, fig5 | `make.py data fig4 --set copies_samples=S`, repeat, one sample at a time; then `data fig5` | needs the sample's catalog. Simulation ~5 min (human), then one mapping part per call (~8 min; human 35-57 parts at 15-16 GB; ape and gorilla parts 19-21 GB, run alone), then one copy_assign shard per call. Experiment B (fig. 5c, A119b and OR6737): A119b 4-10 h, OR6737 1-2 h in family shards. The margin-rule supplement (fig5s) reuses these runs |
| fig6 | `make.py data fig6`, repeat | Compara (done, release 116); the human samples' spectrum T1/T2 all-vs-all through the wrapper (0.3-5 h, T3 never run genome-wide); needs `families` (human samples). Supplement fig6s-seeding: `primary_counts_gw` (one BAM pass per human sample over every gene record, est. 5-40 min), `families_primary` if run, the Liftoff tables of fig8; protein-homology families only with `--set fig6s_protein_homology=1` (not built by default) |
| fig7 | `make.py data fig7`, repeat | de novo families from the `families` stage; guided families per species through the wrapper (human 3-45 h, each ape 1-20 h, est.); Compara shared with fig6; Liftoff rows after fig8's self-lift and read support; protein-homology families only with `--set fig7_protein_homology=1` (supplement) |
| fig8 | `make.py data fig8 --set fig8_budget_s=540`, repeat | Liftoff self-lift per genome, one call per block of records (human 36 calls first); reads the runs' `assemble`, `families` (copy table), `flag` and, when present, the legacy `catalog` products (captions/fig8.md). Run it before `data fig7` / `data fig6` so their Liftoff rows exist |
| check | `make.py check`, then `python3 figures/fig_*.py summary` for the caption numbers | seconds to minutes |

When a guided StringTie/FLAIR GTF is registered, `make.py data fig1|fig2|fig3` also builds the guided tables
(`fig2_part=guided` builds only those); nothing else changes.

---

<!-- chapter 9: formerly tests/fixtures/bridge_units/README.md -->

## bridge_units fixture: the units execution against its dev prototype

A synthetic PLAIN GTF (the shape `copy_assign --assemble-only --bridge-regroup off` writes: one `gene_id` per
junction-sharing component) with every case the unit split and the scoped native regroup must get right. The
`expected.*` files are the products of the dev prototype, not of this repository's Rust; the tests assert that the Rust
output equals them (after removing the attributes the prototype does not write: `fusion_locus`, `fusion_gene`,
`fusion_detector`, `fusion_evidence`).

| file | what it is |
|---|---|
| `plain.gtf` | 27 transcripts in 10 genes (see the cases below) |
| `cuts.tsv` | the list of the 5 transcripts to cut and their introns (`--bridge-units-list`; also the prototype's cut file) |
| `expected.units.gtf` | prototype `units2.py --regroup scoped --attach units --mode oracle --cuts cuts.tsv --label list:cuts.tsv` (9fea69a1) |
| `expected.units.tsv` | its units table (`expected.units.gtf.units.tsv`; the Rust table has no `oracle_label` column and ends with `evidence`) |
| `clusters.tsv`, `loci.tsv` | hand-written families products over the loci of `expected.units.gtf` (clusters MCL0..MCL5 and one fold) |
| `expected.relations.tsv`, `expected.members_by_locus.tsv` | prototype `relations.py --detector list:cuts.tsv` (d90a33da) on the above |

`s_f0.5.plain.gtf`, `s_f0.5.cuts.tsv`, `s_f0.5.expected.units.gtf`, `s_f0.5.expected.units.tsv` are the same test on REAL gorilla
loci: 34 transcripts of 6 `gene_id`s of the fusion simulation's f = .5 plain assembly (the four genes that hold an F1 bridge, three on
`-` and one on `+`, and the two smallest others), the four bridges F1 found (`R.cuts.tsv` of the units study), and the prototype's
scoped output for them (`units2.py ... --label f1`; its table's `label` column differs from ours by construction).

Cases (gene: what it tests): `g1` (+, m = 1, a third exon-disjoint component `g1.nat3`, a second isoform), `g2` (-, m = 2: units
in transcription order, genomic right to left), `g3` / `g4` (a single-exon unit attaches to the untouched gene `g4`'s piece,
which keeps its RG3 name; `g4` also holds an exon-disjoint piece `g4.rg2`), `g3` / `g5` / `g6` (a single-exon unit with equal
overlap on two transcripts goes to the lower line: `g5`), `g8` (untouched gene whose two strands share a junction: RG3 splits it,
the native rule would not), `g9` (untouched, a single-exon transcript overlapping a spliced one), `g10` (+, m = 3), `g11` (contig
`c2` with `g1`'s coordinates: the junction key holds the contig).

Regenerate: `make_fixture.py` (scratch), then the two prototype commands above. The prototype scripts live in the scratch
directory `container_units_v2/lib/` of the 2026-09-30 units study (`docs/archive/2026-09/PREREG_container_units_v2_dev_2026-09-30.md`).


## Stages, binaries and the record (the README's reference sections until 2026-12-11)

Moved here unchanged when `README.md` became a page for new users.

### What it does

| stage | what | where |
|---|---|---|
| **family definition** | multi-copy gene families from the reads and the genome — de novo (reads only) and guided (annotation), with the goal of closing the gap between them | `docs/FAMILIES.md`, `mcl_families`, `gw_family_catalog` |
| **copy assignment** | each AS-tied multimapping read (a rival alignment within 10 AS of its best) to one of its very similar copies, or abstention: PSVs, junctions and divergence, never a 1/k split. A read minimap2 placed clearly is not copies's | `docs/copy_assignment_definition.md`, `copy_assign --families` |
| **missing copies** | expressed copies the reference does not contain (diverged or with rearranged exons): detect, characterise, screen, and hand copy number to DNA | `docs/archive/2026-11/MISSING_STATUS.md`, `docs/archive/2026-09/PREREG_missing_rna_only_2026-09-23.md`, `missing_copy_flag` |

In the thesis record these are objectives families, copies and missing; the ledger, register and pre-registrations use those
labels. `docs/FAMILIES.md` states them in full.

### Build, test, run

```bash
cargo build --release          # binaries in target/release/, where the driver looks (real numbers always come from --release);
                               # `pixi run -e full build` does the same (a CARGO_TARGET_DIR elsewhere: pass --bin DIR/release to the driver)
cargo test --release           # ~1,600 tests; fixtures are in tests/fixtures and src/testdata
cargo test --profile dev-opt   # the iteration loop: full suite in minutes (opt 2, no LTO; see AGENTS.md §4)
```

Run the whole pipeline on one sample (one run directory, every stage resumable; `--to`/`--from STAGE` stop or start part way):

```bash
tools/minimap2_gate/build.sh               # once: minimap2-gate (minimap2 2.30 + exon gate) into ~/.local/bin; without it families is ~5x slower
tools/rustle_pipeline.sh all --bam reads.bam --fasta genome.fa --out run/s1 --threads 72
```

Needs `minimap2` (2.30) on PATH (or `RUSTLE_MINIMAP2`); the driver checks before the first stage. The BAM must be indexed,
minimap2 `-ax splice:hq -uf --eqx -Y -N 50 -p 0.8 --secondary=yes` (`-p 0.1` before 2026-12-21, equally accepted; `docs/PIPELINE.md`), and the FASTA must carry a `.fai`. Two
sidecars are shared by every run when their directory takes files: `BAM.as_table.tsv` (else `--as-table PATH`) and
`FASTA.splice.I8G.mmi` (not for a FASTA under $HOME: there each run builds `PREFIX.splice.mmi` unless `RUSTLE_INDEX_DIR` names a shared directory). A119b (96 GB BAM, CHM13) runs in 22 min from scratch on 72 cores; `docs/PIPELINE.md`.

`docs/PIPELINE.md` (chapter 6) is the recipe book: every shipped number, the command that produces it, and the expected
output. `docs/PIPELINE.md` lists the BAMs, genomes and annotations those recipes read (large inputs live outside
the repository). The `//! **STATUS:**` line of each module of `src/family.rs` says whether it is reachable at defaults, opt-in, or
used only by a side binary (a test requires the line).

Main binaries (`src/`; one more is not a pipeline stage: `copy_phasing`; `semisec`, `semifam`, `slimbam` and `readthrough_filter` were removed 2026-12-17 and the `family_gfa` stub 2026-12-19, nothing ran them; `annot_utils exon-map-gfa` writes the family GFA): the pipeline stages — `copy_assign` (`--assemble-only --genome-wide`
streams a whole BAM into loci and isoforms; `--families` is the copy assignment; `--flag-missing-copies` the
pairwise missing-copy test), `mcl_families` (family definition; `--from-gtf` runs the de novo stage from an
assembled GTF in one command, with the copy table the assignment consumes), `gw_family_catalog` (the LEGACY copy
catalog, assigned only with the driver's `--legacy-catalog`), `candidate_copies` (the opt-in candidates stage: candidate
copies absent from the reference, from each family's reads), `missing_copy_flag` (missing copies from RNA), `as_table` (one pass over a BAM → each molecule's genome-wide best alignment score; the pipeline's assemble stage seeds loci with the tied secondaries it names, `--no-seed-secondaries` to opt out) — the `utilities` binary (11 subcommands: the converters `mcl-port`, `locus-bed`, `gff-to-gtf`, `parcn`, and `guide`, `sd-scan`, `candidate-augment`, `sample-counts`, `end-artifacts`, `window-depth`, `psv-discover`), plus the standalone comparator `family_score`.
`tools/rustle_pipeline.sh assemble|families|copies|candidates|catalog|assign|merged|flag|all` runs any stage, or all of them (`all` =
assemble, families, copies, flag since 2026-11-22: `copies` extends the assembly to the multi-copy families with the near-tied multimappers, labels every locus and writes a per-family report, docs/FAMILIES.md; the per-read `assign` stage is legacy and runs only when called by name); `merged` is the genome-wide entry point (assemble + families + assign on the families copy table, byte-identical, resumable — bench/MERGED_PIPELINE.md), with the shipped defaults (since 2026-09-29 these include bridge-aware regrouping,
`copy_assign --bridge-regroup f1v2`, and the containment escape `mcl_families --min-cov-shorter 0.70`; since 2026-10-02
`assign` reads the families' copy table, the legacy catalog only with `--legacy-catalog`, and `candidates` — missing candidate
copies from each family's reads, `candidate_copies` — is OPT-IN, `--candidates`, because its pre-registered acceptance failed:
`docs/archive/2026-10/MISSING_CANDIDATES_ACCEPTANCE_2026-10-02.md`; the re-run acceptance passed on 2026-10-03, but its no-deletion control failed
and the default flip was reverted the same day, `docs/archive/2026-10/MISSING_CANDIDATES_CONTROL_A14_2026-10-03.md`; on a full BAM one batch of 50
families did not finish in a 10-minute call, spec §9b, R23; the driver runs every family in one call, only the binary's `--families` batches, so its peak memory exceeds that batch's 10.7 GB). `RUSTLE_BRIDGE_REGROUP=off RUSTLE_MIN_COV_SHORTER=0 ... --legacy-catalog` is
the earlier pipeline, byte for byte except `assign` on a catalog with cross-chromosome families (2026-10-02, `copy_assign
--help`, `--families`) — `docs/PIPELINE.md` (chapter 6) §5 and its driver section, `bench/ASSEMBLY_POLISH.md` addendum 3). `bench/` holds the
Python files behind the record's analysis commands, among them the library `lib.py`, the subcommand scripts `score.py`,
`sim.py` and `truth.py`, `guided_pipeline.py`, `mcl_port.py`, and the `layer_order/` and `soto/` chains
(`docs/PIPELINE.md` (chapter 7) lists each one, and maps every retired script name to its current command); `tools/` the pipeline
driver and the cleanup-audit script.

#### Stages added in November 2026

`all` now also writes two side files after its last stage, each a copy of `PREFIX.gtf` with extra models and nothing
removed: `PREFIX.earlyends.gtf` (`RUSTLE_EARLYENDS=0` turns it off) and `PREFIX.capstarts.gtf` (`RUSTLE_CAPSTARTS=0`;
refused, and reported, on a library without a usable cap G). `families` and `assign` use extra locus representatives
(`famreps`, `RUSTLE_FAMREPS=0` off; needs `python3`). `families` also writes `PREFIX.fam.unspliced.tsv` and
`PREFIX.fam.mingled.tsv`: unspliced loci that are intronless copies of a spliced gene, placed in that gene's family
(`RUSTLE_UNSPLICED_MEMBERS=0` off; the other family tables are unchanged; `docs/FAMILIES.md`). Two sidecars next to the FASTA change the defaults when present:
`FASTA.sedef.bed` turns on SD damping in `families` and the `PREFIX.fam.sdcore.tsv` side table (`RUSTLE_SEDEF_BED=` off,
`RUSTLE_SDCORE=0` off), and `FASTA.exclude.bed` makes `assign` skip the families inside it (`RUSTLE_EXCLUDE_BED=` off).
Everything else below is opt-in, runs only when named, and leaves
the default products untouched:

| stage | product | register |
|---|---|---|
| `assemble --guide G.gtf` / `guided` | `PREFIX.guided.gtf` | 1622 |
| `siblings` | `PREFIX.sibling.gtf` | 1628 |
| `flairlike` | `PREFIX.flairlike.gtf` | 1640 |
| `altends` | `PREFIX.altends.gtf` | 1660 |
| `trunc5` | `PREFIX.trunc5.gtf` | 1677, 1692 |
| `shiftdrop` | `PREFIX.shiftdrop.gtf` | 1728-1739 |
| `chainscore` | `PREFIX.chainscore.gtf` (`PREFIX.gtf` without multi-exon chains below the fixed cut of the frozen chain score; default since 2026-11-16: the same chains are also removed from `PREFIX.final.gtf`, `RUSTLE_CHAINSCORE=0` = off) | 1677, 1760, 1761, 1769. Default weight file since 2026-11-18: `chainscore_r1769.json` (fitted on 11 samples of six species, cut 0.055); `RUSTLE_CHAINSCORE_MODEL=r1677` = the earlier one. |
| `shortexons` | `PREFIX.shortexons.gtf` (its tables are `PREFIX.shortexons.side.*` since 2026-12-07: `PREFIX.shortexons.reads.tsv` means the MAIN assembly was repaired; default reassembly after reads that skip an exon of <= 15 bp are rewritten through it; needs room for a second copy of the BAM while it runs). `RUSTLE_END_EXONS` (rows 2420 / 2431, here and in the repair of `assemble`; DEFAULT 2 since 2026-12-15, user; 0 = off): an END exon of 6-34 bp that minimap2 soft-clips or runs into the intron is placed at the one splice-flanked site within 20 kb that the read's end bases spell exactly (>= 2 reads per intron); the read gets the intron and the exon; table `PREFIX.shortexons.ends.tsv`. `RUSTLE_END_EXONS=2` (row 2431, the default) = the same with >= 3 reads for introns >= 5 kb; `=1` = row 2420 without that floor | 1746, 1753, 1754, 1757, 2420, 2431 |
| `oneread` (since 2026-11-20 also a last step of `all`; `RUSTLE_ONEREAD_TIER=0` = off) | side files, read by no other stage: `PREFIX.oneread.gtf` (one-read chains with every junction in another read and a clean reading frame) and `PREFIX.oneread.ranked.gtf` (every one-read chain the default lacks, scored; a ranking, not a filter), and `PREFIX.ranked.gtf` = one ranked list in three tiers (`list_tier`): the transcripts of `PREFIX.final.gtf`, the one-read chains, and since 2026-12-04 the multi-exon chains a rule removed, each with `dropped_by "RULE"`, read from the assembler's tables at no extra assembly (`RUSTLE_RANKED_TAIL=0` = two tiers; `docs/PIPELINE.md`). With `--partners A.bam,B.bam` (other libraries of the species): `PREFIX.oneread.promoted.gtf`, appended to `PREFIX.final.gtf` with `oneread_promoted "1"`. `RUSTLE_ONEREAD=1` also appends the strict tier; `RUSTLE_ONEREAD=0` keeps `final.gtf` free of one-read models. Costs a second assembly at a floor of one read (A119b: 27 min at 36 threads) | 1766, 1806, 1808 |
| `assemble --names ANNOT` / `names` | `PREFIX.named.gtf`, `PREFIX.final.named.gtf` (the same models with the annotation's gene and transcript names as attributes; independent of `--guide`) | none |
| `eqclasses` | `PREFIX.eq.classes.tsv`, `PREFIX.eq.loci.tsv` (sets of loci the alignment score does not separate; per locus the reads placed only there, the maximum with every tied read, an EM count between the two) | none |
| `famwise` | `PREFIX.famwise.families.tsv`, `.tx.tsv`, `.classes.tsv`, `.reads.tsv`, `.gtf` (transcripts joined across loci by tied molecules, each molecule counted once; per transcript a count range and a status; reporting only) | none |
| `bridge` | `PREFIX.bridge.copies.tsv` (gene-family table plus loci without a protein of their own, placed by a translated search; needs `proteins`) | 2297 |
| `psi` | `PREFIX.psi.tsv` (PSI of each intron among the introns sharing its donor or acceptor, with the range tied reads allow); after `exonmap` also `PREFIX.fam.psi.tsv` (the same junction across the copies of a family, with added rows for copies whose junction the stage's read floors dropped or that never use it, and the columns `silent`, `n_eligible`, `range_lo`, `range_hi`, `gap`) and `PREFIX.psi.introns.tsv` | none |
| `repeatloci` | `PREFIX.repeat_loci.tsv` | 1698, 1702 |
| `exonmap` | `PREFIX.fam.exonmap.columns.tsv` + one GFA per family | 1595 |
| `graphcmp` | `PREFIX.fam.graphcmp/` (per family a variation graph, copy-to-copy junction table, junctions carried to each copy) | 2249 |
| `xlift` | `PREFIX.xlift.lifted.gtf` (the assembly on another species' genome, `--target`), `PREFIX.xlift.lift.tsv`, `PREFIX.xlift.lift.introns.tsv`; with `--target-gtf` `PREFIX.xlift.xcmp.{junctions,transcripts,summary}.tsv` (each lifted junction shared / lacks / not judged / no site); per-gene variation graphs of the two species: `tools/xlift.py graphs`; read-checked calls `xlift.py compare --bam` (driver: `--target-bam BAM`), exon boundaries checked by a spliced alignment `--boundary A.gtf,A.fa,B.fa` (driver: `--boundary`; register 2536b), worked example `test_data/xlift_example/run.sh`, every placement of a gene `lift --copies`, several source species in one estimate `xlift.py merge` (register 2530); with `--families` one cross-genome transcriptome variation graph per family of `PREFIX.fam.copies.tsv` (`PREFIX.xlift.famgraphs/FAMILY/`: copies, the lifted target places and every isoform as paths, haplotypes from `PREFIX.hap.vcf` exact-tied - the HAP paths are in g2g.tsv and in famgraphs.paths.tsv (kind `hap`), so graph_tree's closest-path pooling rides the copy or its closer phased haplotype, whichever matches best across the panel); `isoforms.tsv` = each isoform x each target place, `carried.tsv` = each PSV / ALLELE / MIXED site x each target place, `places.tsv` = the lifted places with identity), `PREFIX.xlift.famgraphs.tsv`; with `--species SPECIES.tsv` one graph per family spans a whole panel, and `tools/graph_tree.py FAMGRAPHS --out OUT` averages the per-family path sharing into a genome-wide neighbor-joining tree (`OUT.tree.nwk`, `OUT.matrix.tsv`, per-family RF agreement in `OUT.families.tsv`; `--bootstrap B | --jackknife B [--keep F]` = locus resampling over the families (with / without replacement), branch labels on `OUT.tree.nwk`, counts in `OUT.bootstraps.tsv` / `OUT.jackknife.tsv`; the Rust binary `graph_tree` (src/graph_tree.rs) is byte-identical, seeded replicates included, and the script hands off to it when found) | 2526 |
| `relatives` | `PREFIX.fam.relatives.tsv` | 1676, 1737 |

Since 2026-12-09 two defaults of `assemble` differ from every earlier run (rows 2241-2244, user decisions):
the main assembly is seeded on every primary alignment plus every alignment within 3 `ms` of the read's best
(3 until the evening of 2026-12-09; the user widened it knowing row 2267)
(`--seed-ties strict`, `RUSTLE_SEED_TIE_GAP`; `--seed-ties all` = the rule before; `docs/PIPELINE.md`
sections 8-9; opt-in `RUSTLE_SEED_REPICK=1` re-places a tied read where the clear reads are, section 12, no measured gain), and `PREFIX.final.gtf` also holds the chains the isoform-fraction rule dropped whose chain score is at least
0.2, tagged `rescued "frac"` (`RUSTLE_FRAC_RESCUE=0` off; +0.2% to +1.4% exact annotated chains at 0.000 to 0.022 lower
precision on five samples, SIRV set unchanged; `docs/PREREG_frac_rescue_2026-12-09.md`). A third default of the same day (row 2255, `RUSTLE_END_RESCUE=0` off): chains the
sub-chain or retained-intron rule dropped are kept when their own reads end like an isoform of their own (an end at
least 20 bp inside any intron of the containing chain with 5 or more reads ending together, or 8 or more reads that
start and end together); tags `rescued "ends_ism"` / `"ends_ret"`; 3 to 5 more SIRV isoforms per library with none
wrong, at most 0.003 lower precision (`docs/PREREG_end_rules_sirv_2026-12-09.md`); a 3' end inside the intron
followed by 12 or more A in the next 20 genome nt is taken as internal priming and not kept (row 2262,
`docs/PREREG_end_rescue_internal_priming_2026-12-09.md`; `RUSTLE_END_RESCUE_PRIMED=1` keeps them). A fourth default
(row 2268, `RUSTLE_ONEREAD=0` off): one read is enough for a model that passes rule S3b with a one-read score of 0.25 or
more (`docs/PREREG_one_read_cut025_2026-12-09.md`; +0.1% to +1.7% exact chains, precision +0.002 to -0.002). `grep -v 'rescued "'` gives the
final GTF of before both.

Opt-in, off by default (row 2517, 2026-12-19): `RUSTLE_UNSPLICED_BY_STRAND=1` clusters unspliced reads separately per
read strand, so that overlapping single-exon genes on opposite strands are not pooled into one model on the majority (or
placeholder `+`) strand. On A119b / HG002 Kinnex: annotated single-exon coding genes modelled 68 -> 90 / 39 -> 48,
single-exon precision 0.033 -> 0.049 / 0.227 -> 0.260, fewer single-exon models, multi-exon transcripts identical.
The shadow rule is ON by default: a single-exon model is dropped when it overlaps an exon of a spliced transcript on either
strand, or lies anywhere over a spliced transcript of its own strand, introns included;
`RUSTLE_POLISH_MONO_SHADOW=0` turns it off. It was off by default for a few hours on 2026-12-23 (eedd54a7) and went back on
(user, row 2610): on A119b, off gave 31,000 more single-exon models in `final.gtf` for 43 more annotated ones (815 -> 858),
transcript precision 19.6 -> 16.9 %, 814 -> 1,276 families at no better agreement with Compara, and 5.9 -> 3.2 M reads for
the haplotype stage, which skips a read that overlaps a second gene. Four more libraries: 1.25 to 3.0 times the models.
Also default since 2026-12-23 (user, row 2609; `RUSTLE_MONO_PRIMED_CONTIG_END=0` = before): the run of A that ends a
reference sequence is not internal priming (spike-in contigs that end in their poly-A tail; mouse heart ERCCs 5 -> 38 of 42).
A fifth default (2026-12-15, user, row 2427; `RUSTLE_FINAL_ENDS=0` off, `3` or `5` one end only): each end of a spliced
model of `PREFIX.final.gtf` moves to the most extended end that enough reads with its chain reach, instead of the most
extended read (tag `ends_moved`; chains unchanged). LRGASP cDNA-PacBio: full matches with both ends at the annotated ends
0.26 -> 0.45 (WTC11) and 0.29 -> 0.45 (mouse ES), known models with a 5' end at an annotated start or CAGE peak 0.78 -> 0.94,
spliced SIRV precision 0.95 -> 0.98; simulated reads: wrong ends 377 -> 324 (human, bar not met), 190 -> 62 (mouse).
A sixth default (2026-12-19, user, row 2511; `RUSTLE_LONG_INTRON_RIVAL=0` off; needs samtools, skipped with a warning without it): a BAM mapped with `-G 400k` reaches many real
introns over 200 kb (row 2415: +82 to +219 exact annotated chains) but, where a gene family sits in a cluster, also lets a read
jump from one copy's exon to a neighbouring copy's. Such an intron is dropped (with the transcripts that carry it) when half or
more of its primary reads have another alignment within AS 10 that has no intron over 200 kb (unspliced or a shorter splice);
list in `PREFIX.long_introns.tsv`. Mouse ES: 67 of 143 unannotated long introns, none of 41 annotated; held out (WTC11, mouse
heart, simulated species, apes): 0-3 per sample, 1 annotated of 99 on WTC11, no correct chain.
A seventh default (2026-12-22, user, row 2605; `RUSTLE_FAMILY_MEMBERS=0` off; needs mmseqs and minimap2, skipped with a warning without them): `PREFIX.final.gtf`
also holds a model for each paralog of a gene family that has reads but no transcript, when its reading frame aligns to that of another transcribed locus (tags
`rescued "family"`, `family_like`; the same models alone in `PREFIX.family_members.gtf`). Detectable paralogs found on five ape samples 0.916 -> 0.972;
transcript-level precision 0.6 to 1.4 points lower, which failed the bar set beforehand; 1 to 5 minutes. Rule, tables, limits and rejected ideas:
`docs/FAMILIES.md`, "Paralogs that have reads but no transcript".

Since 2026-11-16 the transcript lines of `PREFIX.final.gtf` also carry `orf_len` and `ptc` (`ptc "1"` = the longest ORF
stops more than 50 nt before the last junction; a tag, nothing is dropped; `RUSTLE_PTC=0` off; register 1766).

The `ptc` tag assumes a whole transcript. For partial ones (2026-12-19, helper, not a pipeline step):
`utilities gtf-nmd IN.gtf GENOME.fa > OUT.tsv` (Rust; `tools/gtf_nmd.py` is the reference, same bytes) gives a three-state call (`nmd` / `no` / `unknown`, plus `no_orf`). It
uses the CDS lines of IN.gtf where there are any (stage `proteins`, ORFanage), else a frame that may run off either end.
Check on the human testis assembly, CDS-based call as truth, open-frame mode: with the 3' exon cut off, the `ptc` rule
calls 81,072 of 102,969 non-NMD transcripts NMD, the helper 4,310 (85,418 `unknown`); with the 5' exon cut off it makes
1,139 wrong `no` calls on NMD transcripts against 3,018. On whole transcripts the `ptc` rule is the more precise of the
two (0.919 against 0.876 of NMD calls right): prefer CDS lines.

The header of `tools/rustle_pipeline.sh` has each stage's inputs and switches; `docs/LEDGER_FAMILIES.md` (update 2026-11-15)
has the verdicts. Several of these stages run Python scripts under `bench/` and `tools/` and need `python3` with pysam.

### The record

- Seven Markdown files in all: `README.md` and `AGENTS.md`; `docs/WALKTHROUGH.md` (running the pipeline, differential usage, the container);
  `docs/PIPELINE.md` (products, haplotypes, multimappers, performance, data, reproduce, scripts); `docs/FAMILIES.md` (the
  thesis subject); `docs/NEGATIVE_RESULTS_REGISTER.md`; `bench/FALSE_NEGATIVES.md` (a test reads it).
  The switch table is printed by `python3 tools/env_switches.py`; module status is the `STATUS` line in `src/family.rs`.
- `docs/NEGATIVE_RESULTS_REGISTER.md` — every study, one row each, with its bars and outcome; check it before proposing anything.
- The living documents in `docs/` carry the current state of each topic. Ledgers, pre-registrations and other working
  notes are not in the repository (see "Pruned material").

### Pruned material

Earlier documents, run outputs and retired scripts are not deleted: tracked files are at the git tags
`notebook-2026-09-19`, `notebook-2026-09-20`, `retired-modules-2026-09-20`, `notebook-2026-09-23`,
`notebook-2026-09-23b`, `notebook-2026-09-23c` and `notebook-2026-09-24` (`git checkout <tag> -- <path>`), and
everything moved out of the working tree sits in `~/Desktop/Rustle_attic/` with a manifest per wave.

Since 2026-12-11 the repository holds the living documents only. The pre-registrations, step-0 notes, dated studies,
archive, plans and old result dumps that the register rows and code comments cite by name are at the tags
`notebook-2026-12-11`, `-11b`, `-11c` and `-11d`: `git show notebook-2026-12-11:docs/PREREG_x.md`, or `git checkout notebook-2026-12-11 -- docs/archive`.

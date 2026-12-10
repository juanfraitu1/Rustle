# PREREG rows 2293, 2294: how far nucleotide alignment reaches before protein is needed: smaller minimap2 seeds for the family stage's all-against-all (2026-12-10)

## Current state
Registered after the code (switch `RUSTLE_FAMILY_SEED`, unit test; `bench/denovo_eval/stage_seed.py --selftest`) and
before any run of any arm on level A or on a sample. A plumbing run on mouse testis may follow this commit (exit codes
and file sizes read, no score). Nothing below "Outcome" is filled in.

## Why
User goal 2026-12-10: measure how far nucleotide alignment can reach before protein is needed. The multi-copy stage
aligns locus spans all against all with `minimap2 -x asm20` (k 19, w 10) and misses relatives at 80-85 % identity
(row 2104); the protein tier takes those. The question is where the hand-over lies and whether a smaller seed moves
it. A failed bar is reported as failed; no rule is changed after looking.
Read first (done): row 2271 (looser seeds for the family GRAPH, closed on the globin graph: the graph joins identical
bases only, so that is another question), row 2021 (a bare look-alike threshold is not a family), row 2228 (ways of
building families), the closed classes of the stage (other aligners, gate / edge relaxations, other clusterings,
thresholds: none is touched here), `docs/PREREG_ceiling_expression_2026-12-10.md` (level A; the stage table alone
reaches 0.522 there).

## Arms (fixed)
The stage's call as it is, `minimap2 -x asm20 -c -X -N 50 -p 0.1 --secondary=yes` (k 19, w 10), against the same call
with `-k 15 -w 10`, `-k 13 -w 7`, `-k 11 -w 5` after the preset. Everything else is unchanged: exon gate, identity
>= 0.70, exon share 0.5, SD damping, MCL 2.0, extra representatives (their own all-against-all takes the same seed).
Switch: `RUSTLE_FAMILY_SEED=K,W` read by `mcl_families` (`src/family.rs`, `family_seed_args`); unset = the same
command line and the same cache key, so byte-identical. **Candidate: k 15 w 10.** The other two are description and
run at level A only.

## Why k 15 (stated before the run; `stage_seed.py kmers`)
Expected exact k-mers shared by two 1,200-base coding sequences, mismatches independent, (1,200 - k + 1) x identity^k:

| k | w | 90 % | 80 % | 70 % | 60 % | minimizers kept at 80 % (x 2 / (w + 1)) |
|---|---|---|---|---|---|---|
| 19 | 10 | 159.7 | 17.0 | 1.3 | 0.1 | 3.1 |
| 15 | 10 | 244.2 | 41.7 | 5.6 | 0.6 | 7.6 |
| 13 | 7 | 302.0 | 65.3 | 11.5 | 1.6 | 16.3 |
| 11 | 5 | 373.4 | 102.2 | 23.5 | 4.3 | 34.1 |

At 80 % identity the default seed leaves about three minimizers in a coding sequence, the edge of what a chain needs;
k 15 leaves seven or eight at the same sampling. At 70 % (the stage's own identity floor) k 15 has about one and only
k 11 has enough, at a cost in time and in seeds inside repeats. Real mismatches cluster at third codon positions, so
real counts are lower than these. k 15 is the smallest change that should cover the range down to 80 %.

## Development (stated as such): level A of row 2284, four arms
Every curated transcript as the assembly (`r2284_ceiling_expression/A`). Per arm, STAGE TABLE ALONE
(`x.fam.copies.tsv`, `pairscore.py --level eutheria`): recall of pairs duplicated within primates (of 4,070) and
before (of 1,342), unrelated false pairs (row 2290's recount, `short_proteins.py row`), largest family (rows), wall
time of the stage. No bar.

## Confirmation (row 2294): the thirteen samples of row 2240, default against k 15 w 10
a1, hg, HSA, wtc1, wtc2, wtc3, GGO, or, kb, testis, adrenal, cortex, heart. Both arms are run now with one binary and
one driver from each sample's assembly (`PREFIX.gtf`, `PREFIX.families.gtf`; the SEDEF BED of the sample's own run),
so the default arm is today's stage, not row 2240's stored table. Bars for the candidate, stage table alone:
- D1: pair recall higher by 0.020 or more on at least seven samples and lower on none.
- D2: unrelated false pairs (row 2290's recount) <= 1.10 x the default's on every sample.
- D3: largest family (rows of the stage table) <= 1.10 x the default's on every sample.
- D4, does it add to the two tiers: with the protein tier on top, recall higher by 0.005 or more on at least seven
  samples. The protein tier is row 2240's default (`SAMPLE.sim80.pf.all.tsv`, unchanged); the gene-family table is
  rebuilt from it and each arm's stage table with `protein_tier.py`. shortcut: the proteins themselves are not
  re-derived per arm (their units name stage loci of the earlier run).
  Stated: of the known pairs the smaller seed gains in the stage table, the share the default's two tiers already have.

## Description (no bar)
- What only nucleotides can reach: gene pairs an arm puts in one stage family that the default does not, by the truth
  classes of row 2021 (`chm13.related.relations.tsv`: recent paralogue, same source, pseudogene and parent, older
  paralogue, read-through, no listed relation) and how many have a gene that is not protein-coding. Human only
  (level A and the six human samples).
- The same four seeds on exon sequences alone, level A: row 2021's test (`lookalike.py`: one joined-exon sequence per
  locus, repeats masked, `-N 200 -p 0.05`, alike = 30 % of the shorter and 200 bases); recent relatives alike by
  class, alike pairs that are relatives, time.

## Consequence (fixed now)
If D1-D3 hold: the switch stays opt-in and is reported as a candidate; the default stays the user's call. If any of
D1-D3 fails: the switch is removed from the source (or left in a bench script) and seed size for the stage is closed
in the register. D4 says whether it matters for the two tiers; it does not decide the switch.

## Cost (before the run)
Stage wall today 2-10 min per sample at 72 threads. Confirmation: 26 stage runs, four at a time at 12 threads, about
3 node-hours. Level A: four arms and the exon test, about 1.5 node-hours (k 11 is the unknown). Scoring 0.5. Estimate
5 node-hours on two nodes; I stop and report at 10.

## Predictions (mine)
- Level A, stage alone (default 0.522): k 15 +0.01 to +0.03, k 13 +0.02 to +0.05, k 11 +0.03 to +0.06; almost all of
  it within primates; pairs duplicated before primates gain under 0.02 at every seed, because the identity floor and
  the exon-share rule bind, not the seed.
- D1 FAILS: +0.020 on fewer than seven samples (row 2104: the pairs the stage misses have complete models at 0.80-0.86
  identity and share almost no exon; asm20 already aligns many of them and the gates drop them).
- D2 HOLDS, D3 HOLDS (gates and MCL unchanged). D4 FAILS: the two-tier recall moves by under 0.005 on most samples;
  0.7-0.9 of the gained pairs are already in the default's two tiers.
- Gained links: mostly pseudogene and parent or pairs with a non-coding gene; that is the part the protein tier
  cannot have.
- Exon sequences: older paralogues alike stay under 0.05 at every seed; pseudogene and parent rise from about 0.55.
- Time: k 15 1.2-2 x, k 13 2-4 x, k 11 3-8 x.

## Not done by this row
No default changed. `protein_families.py`, `transcript_proteins.py`, `silent_copies.py`, `graph_compare.py` and the
advisor page are not edited. No gate, clustering or other aligner is varied (closed classes).

## Outcome
Run 2026-12-10 (workspaces `r2293_stage_seed`, `r2294_stage_seed_confirm`; 3.5 node-hours against an estimate of 5).

### Current state
**D1 FAILS, D2 FAILS, D3 FAILS, D4 FAILS. The switch `RUSTLE_FAMILY_SEED` is removed (patch kept in
`r2293_stage_seed/seed_switch.patch`); seed size for the family stage is CLOSED. No default changed.**

Development, level A (every curated gene expressed; truth 5,412 pairs: 4,070 duplicated within primates, 1,342 before):
| seed | pairs found | within primates | before | unrelated false pairs | largest family | two tiers | time |
|---|---|---|---|---|---|---|---|
| k 19 w 10 (default) | 2,827 (0.522) | 2,793 (0.686) | 34 (0.025) | 74 | 45 | 4,587 | 511 s |
| k 15 w 10 (candidate) | 2,811 (0.519) | 2,774 (0.682) | 37 (0.028) | 74 | 45 | 4,580 | 1,422 s |
| k 13 w 7 | 2,822 (0.521) | 2,785 (0.684) | 37 (0.028) | 74 | 45 | 4,586 | 2,020 s |
| k 11 w 5 | 2,816 (0.520) | 2,782 (0.684) | 34 (0.025) | 74 | 45 | 4,580 | 1,076 s |
The candidate gains 7 truth pairs (all 7 already in the two tiers) and loses 23.

Confirmation, thirteen samples, candidate k 15 w 10 against the default (the default arm's stage and union tables are
identical to the stored ones of row 2240 on all thirteen):
- D1 (stage recall +0.020 on seven, lower on none): +0.020 on 0 of 13; largest gains +0.011 (gorilla, mouse testis);
  lower on the orangutan (0.266 to 0.259). FAILS.
- D2 (unrelated false pairs <= 1.10 x): 1.32 x on HG002 (22 to 29). FAILS on one sample; 1.00-1.06 elsewhere.
- D3 (largest family <= 1.10 x): 1.60 x on mouse testis. FAILS on one sample; 1.00-1.09 elsewhere.
- D4 (two tiers +0.005 on seven): FAILS. The two-tier table of the CANDIDATE arm is not valid as built: the stored
  protein table names its units by the default stage's family numbers, which a rerun stage renumbers, so the printed
  candidate two-tier recalls are not used. The valid statement: of 193 truth pairs the smaller seed gains across
  the samples, 172 (0.89) are already in the default two tiers; the 21 left are at most +0.003 on any sample.
- Time: 1.7-2.6 x the default per sample.

Description:
- Stage pairs gained that are no truth pair: almost all join a non-coding locus with no listed relation (HSA: 3,164
  of 3,169 gained gene pairs; WTC11: 58-80 of 63-89). Pseudogene and parent: 0-1 gained per sample.
- Exon sequences alone (row 2021's test, level A): older paralogues alike 0.009 at every seed (1,036 to 1,150 of
  121,689); recent paralogues 0.954 to 0.958; pseudogene and parent 0.592 to 0.607.
- Identity reached (exon-sequence alignments, one pass, not a committed script): 95 % of the pairs found are at 0.78
  identity or more with the default, 0.77 / 0.75 / 0.72 with k 15 / 13 / 11; pairs found 9,552 to 9,681 (+1.4 %).
- Descriptive seeds k 13 w 7 and k 11 w 5 were run at level A only.

### In plain words
- Up to what divergence do nucleotides find a copy: down to about 78 % identity over the exons (95 % of what is found
  lies above it). That covers 0.95 of recent paralogues, 0.6 of pseudogene and parent pairs and under 0.01 of older
  paralogues.
- What a smaller seed buys and costs: it reaches alignments 1 to 6 points lower in identity, but those are 1.4 % more
  pairs and the stage's gates remove most; recall moves by -0.007 to +0.011, at about twice the time and with more
  links to unrelated non-coding loci. The seed is not what limits the stage.
- Where protein must take over: below roughly 75 to 80 % nucleotide identity, that is for nearly every pair duplicated
  before the primates (stage 0.025, two tiers 0.62 at level A).

### Three sentences for the advisor page (not put on the page by this row)
Nucleotide alignment of transcripts finds copies down to about 78 % identity: 95 % of recent paralogues, but under
1 % of older ones. Smaller minimap2 seeds (k 15, 13, 11 in place of 19) do not change that: recall moves by at most
0.011 on thirteen samples, at twice the run time, and nine in ten of the pairs gained are already found through
protein. Below about 75 to 80 % nucleotide identity the protein tier is needed, and no seed setting replaces it.

### Predictions
Level A gain +0.01-0.03 for k 15: WRONG (-0.003); k 13, k 11: WRONG (none). D1 fails: right. D2, D3 hold: WRONG (one
sample each). D4 fails: right. 0.7-0.9 of gained pairs already in the two tiers: right (0.89). Time 1.2-2 x: WRONG
(1.7-2.8 x). Older paralogues alike under 0.05 on exon sequences: right (0.009). Pseudogene and parent rising from
0.55: barely (0.592 to 0.607).

### Recommendation
Keep asm20's seed. Do not offer seed size for the stage again. What lies between the tiers is measured in row 2295
and tested as a translated search in rows 2296 / 2297.

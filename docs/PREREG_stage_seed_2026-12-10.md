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

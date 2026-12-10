# PREREG row 2304: haplotype-aware family graphs, HG002 first (2026-12-10)

Registered before any graph was built or any site counted. Tool `bench/pan_graph/hap_graph.py` (new, self-test passes),
workspace `~/ws/r2304_hap_graph`. User goal of 2026-12-10 (the advisor doubts that the variation graphs are useful).

## Current state
RUN 2026-12-10 (jobs 4595036 + 4595077, 5 min each). Criteria 1, 2, 3 HOLD; criterion 4 FAILS (not judged on panel B with the registered truth; judged and failing with the wider truth of amendment 1). By the stop rule: the graph carries haplotypes, no gain for assignment; no extension to HPRC or the apes. See "Outcome".

## Why
The family graphs hold one sequence per locus, so every bubble is a difference between copies. A bubble between two
copies (PSV) and a bubble between the two haplotypes of one copy (allele) look alike; only the path names tell them
apart. The per-copy test (`RUSTLE_O2_PSV`, row 2206) reads the REFERENCE copies' bases: on HG002 only 0.60 of its
supported places had a read originating there. Question: does a graph that also holds the individual's two haplotypes
label the bubbles rightly, do reads follow the haplotype paths, and does the label change the per-copy test.

Already known (not repeated here): rows 2031-2033 (haplotype copies as spliced paths, O3: not specific), row 2111
(fixed against haplotype-only sites from 17 other haplotypes: a safe namer, no better placement), row 2133 (the same
on the graph: a better PSV finder, not a better placement). New here: the individual's OWN haplotypes, whole loci, the
bubble label checked against published calls, and the per-copy test of the stage as the baseline.

Seen before registering: the copy and place tables of row 2085 (status counts: maternal 970 RIGHT / 347 ARRAY / 175
UNDEFINED, paternal 869 / 382 / 141), copy spans, and the number of baseline carrying reads per candidate family
(input of the panel rule). Not seen: any graph, bubble, site count, call comparison or read at a site.

## Build, fixed here
- Reference CHM13; haplotypes HG002 maternal and paternal (hg002v1.1, `r2031_hap_family/{mat,pat}.fa`). Copies and
  places: the tables of row 2085 (`hchm / hmat / hpat.copies.tsv`, `hmat2chm / hpat2chm.cp.tsv`).
- Per family every copy is cut whole (its span, introns included, no flank) from its genome. Path names:
  `CHM13#0#PLACE`, `HG002#1#PLACE` (maternal), `HG002#2#PLACE` (paternal). A haplotype copy takes a place when its row
  is RIGHT at copy level and no other copy of that haplotype claims the place. Every other haplotype copy keeps its own
  name (in the graph, no place) and is listed with its status; a place without a copy on a haplotype is listed as
  missing.
- Graph: `psv_colors.build` unchanged (minimap2 asm20 all against all, best record per ordered pair, seqwish).
- Bubble: a site of `psv_colors.site_colors` at its defaults (substitutions of equal length, ultrabubbles of
  `vg snarls`, no folded repeat). Label over the places: PSV = every place has one allele and two places differ;
  allelic = some place has two alleles and the one-allele places agree; mixed = some place has two alleles and the
  one-allele places differ.
- Reads stay where they are: the CHM13 BAM of HG002 (`reads/HSA/HG002_kinnex.t2t.bam`), read at the reference path's
  coordinates of a bubble.

## Panel, fixed here
Candidates: families of `hchm.copies.tsv` outside the 32 of row 2102, with 2-30 CHM13 copies, no copy span above
200 kb on any of the three genomes, and at least one place with both haplotypes placed (278 families), in the order
of sha256 of the family id (`r2304_hap_graph/candidates.tsv`).
- **Panel A** (criteria 1-3): the first 24.
- **Panel B** (criteria 1-4): the candidates with >= 30 baseline carrying reads (`r2219_o2_o3_attainment/hg.carry.tsv`
  on loci overlapping the family's CHM13 copies): F354, F400, F243, F209, F378, F80, F351, F288, F310, F260, F391.
- If a criterion is NOT JUDGED on its panel (counts below), the next 24 candidates in the order are added for
  criteria 1-3, once; criterion 4 has no extension (reported also on the 32 seen families of row 2102 that pass the
  size rule, marked as seen, no bar).

## Criteria and bars (the thresholds are mine; the user set the goal without numbers)
1. **Sound.** (a) every path spells its input exactly: all of them. (b) every haplotype copy is placed or listed, and
   every place without a haplotype copy is listed: by construction, counts reported. (c) placed haplotype paths with
   >= 10 shared bubbles: nearest (fewest differing bubbles, ties count) to their own CHM13 copy among the family's
   CHM13 copies in >= 0.90.
2. **Bubbles classified.** Truth: GIAB HG002 v4.2.1 (GRCh38; calls from read mapping, not from this assembly),
   heterozygous single-base calls inside its confident regions; graph sites carried to GRCh38 with UCSC
   `hs1ToHg38.over.chain`. Graph heterozygous site = a single-base bubble where the maternal and paternal path of a
   place differ. PRECISION (site is a published heterozygous call with the same two bases) >= 0.90; RECALL (published
   call inside the places that have both haplotypes placed is such a site) >= 0.80. Judged with >= 100 graph sites
   inside the confident regions.
3. **Reads follow haplotypes.** Primary records of HG002 over a place; a read with >= 2 heterozygous sites of that
   place where it carries one of the two bases FOLLOWS when all are one haplotype's. Share following >= 0.90 and
   >= the shuffled-allele expectation (mean of 2^(1-k)) + 0.25. Judged with >= 200 such reads. Reported: primaries
   with mapping quality >= 20; read bases that are neither allele.
4. **It adds something.** Per-copy test of the stage (`psv_labels.py`, rule 3) on the row 2219 run of HG002, whole
   genome, twice: as it is, and with every mismatch at a base where the place varies among its paths (CHM13, maternal,
   paternal: allelic or mixed at that place) not read. Carrying reads on loci overlapping panel B's CHM13 copies,
   judged by read origin (decidable reads of `r2252_supported_origin/hg/reads.tsv`, then `r1785_truth_repair/hg/reads.tsv`;
   right = an origin placement overlaps the carried locus). 4a: wrong carrying reads fall by >= 20 % and right ones by
   <= 5 %; or 4b: right carrying reads rise by >= 5 % at no lower share right. Judged with >= 200 judged baseline
   carrying reads. The unmasked run must reproduce `hg.carry.tsv` of row 2219 (56,021 lines) or the comparison is void.

Stop rule (the user's): 1 or 2 fails = stop. 3 holds and 4 fails = "carries haplotypes, no gain for assignment", no
extension to HPRC or the apes. All four hold = pre-register the wider build on a second individual.

## Predictions (mine)
1 holds (1c about 0.95). 2: precision about 0.95 holds, recall 0.80-0.90 holds narrowly; under a fifth of the panel's
bases lie in the confident regions, so it may be not judged on panel A alone. 3 holds narrowly (0.90-0.95; reads of
another copy with their primary here are the risk). 4 FAILS: wrong carrying reads fall by 5-15 %, right ones by 1-3 %
(row 2111's hand check: substitutions already vote for the true place; the wrong calls came from deletions).

## Limits
The individual's own assembly is the best case (an upper bound for a panel that lacks the individual). The truth of
criterion 4 comes from the same two assemblies as the mask (not independent; criterion 2's truth is). New carrying
reads under the mask are judged only when they are in the two truth tables. A third of the haplotype copies have no
copy-level place and stay outside the labels. One record per ordered pair in the build: a locus with a large
rearrangement is aligned in part. Substitutions only. GIAB v4.2.1 leaves out most segmental duplications. One
individual, one tissue.

## Outcome (2026-12-10)
Job 4595036 built 79 graphs (75 s) and gave criterion 1; two faults of the tool voided the rest (the heterozygous
sites were not read from the site table, the masked run did not start). Fixed in `hap_graph.py`, no rule touched;
job 4595077 re-ran those steps on the same graphs. The unmasked per-copy test reproduces row 2219 (56,021 lines).

| criterion | panel | result | bar | |
|---|---|---|---|---|
| 1a paths spell their input | A (24 families) | 206 of 206 | all | HOLDS |
| 1b placed / listed / missing | A | 110 placed, 26 listed, 30 missing | reported | |
| 1c placed haplotype path nearest to its own copy | A | 104 of 105 = 0.990 | 0.90 | HOLDS |
| 2 precision against GIAB v4.2.1 | A | 527 of 528 = 0.998 | 0.90 | HOLDS |
| 2 recall | A | 527 of 589 = 0.895 | 0.80 | HOLDS |
| 3 reads follow one haplotype | A | 1,473 of 1,496 = 0.985, shuffled 0.360 | 0.90 and +0.25 | HOLDS |
| 4 carrying reads right / wrong | B (11 families) | 161 / 23 -> 162 / 22 | 4a or 4b | NOT JUDGED (184 judged, bar 200) |

Bubbles, panel A: 7,887 = 6,691 PSV, 1,129 allelic, 67 mixed. Of 1.01 Mb in places with both haplotypes placed,
0.89 Mb lie in GIAB's confident regions (I predicted under a fifth: wrong, these families are mostly outside the
excluded duplications). Criterion 3 at mapping quality >= 20: 0.986; read bases that are neither allele 7 of 8,488.

Reported, no bar:
- Panel B: 1c 35 of 35; criterion 2 precision 148 of 167 = 0.886, recall 148 of 225 = 0.658 (the families with many
  tied reads are the ones where the graph's heterozygous sites agree less with the published calls); criterion 3 0.968.
- A + extension (48 families; not needed, A was judged): precision 0.974, recall 0.825, criterion 3 0.989.
- The 24 seen families of row 2102 that pass the size rule: 1c 171 of 193 = 0.886 (under the bar); criterion 4 on
  760 judged carrying reads 646 / 114 -> 627 / 110 (share right 0.850 -> 0.851): both arms fail.
- The mask is small: 534 bases on panel B, 3,582 on the seen families. It moves few reads: panel B loses 71 carrying
  reads and gains 153, almost none of them in the truth tables (3 and 3 judged).

Predictions: 1, 2, 3 hold as predicted (3 higher than my 0.90-0.95); 4 not met as predicted, but smaller than I said
(wrong carrying reads fall by 4 %, not 5-15 %).

## Reading
A family graph with the individual's two haplotypes as extra paths does tell copy differences from allele
differences: its heterozygous sites are the published ones (0.998 / 0.895) and reads follow the haplotype paths
(0.985 against 0.360). It does not change read-to-copy assignment: where the per-copy test is wrong, the cause is not
a reference base that the individual's own haplotype lacks. Not tested: a graph without the individual's own
assembly; indels; the 150 new carrying reads of panel B (not in a truth table).

## Amendment 1 (2026-12-10, after the outcome): criterion 4 with the tie-resolved origin truth
Chosen after seeing "not judged", so post hoc: the origin table of row 2256 (`r2256_supported_origin_ties/hg.reads.tsv`,
tied origins resolved at the bases that distinguish the haplotype places) is read before the two registered tables.
Rule, bars, runs and carrying reads unchanged (`r2304_hap_graph/amend1.txt`).
- Panel B: 560 judged carrying reads (bar 200): right / wrong 529 / 31 -> 529 / 30. 4a FAILS, 4b FAILS. **Criterion 4 FAILS.**
- Seen families: 2,213 judged: 2,017 / 196 -> 1,964 / 184 (share right 0.911 -> 0.914): both arms fail.
The 150 new carrying reads of panel B stay unjudged (they are in no origin table); even if all were right, right
carrying reads would rise only where they cannot be checked, so 4b is not claimed.

Living document for rows 2304, 2305, 2306, 2311: `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`.

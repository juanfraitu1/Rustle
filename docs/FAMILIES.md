# Multi-copy gene families: objectives, definitions, benchmarks

> Python scripts named below (`bench/...`, `figures/...`, `tools/NAME.py`) are not in the tree since 2026-12-24: the pipeline's are commands
> of `rustle` (`rustle --help`), the studies' are at the tag `python-2026-12-23` (`git show python-2026-12-23:PATH`).

**Terms (user 2026-12-22).** A **paralog** is any member of a family (genes, pseudogenes and gene fragments alike). A **copy** is a paralog with another paralog of its family so similar that reads start to confuse the two: >= 0.995 identity over >= 0.8 of the shorter, as a locus or as a transcript (row 2608). A **group** is a set of copies that reads cannot tell apart; its reads are counted for the group. A sequence the reads carry and the genome lacks is a "read-only sequence" until it is labelled allele or extra copy. File, column and stage names are unchanged: the label value `member` and the stage `members` mean paralog. Register rows keep the wording of their day.

Consolidated 2026-12-11 from the documents named in the last column: each is one chapter here, text unchanged, headings one level down. Register rows, code comments and older text cite the former file names; search this file for the name. Each chapter opens with its own `Current state` block.

Not carried over (2026-12-11): the per-read copy assignment documents (`copy_assignment_definition.md`, `METHOD_read_assignment.md`; that form of objective 2 was replaced on 2026-11-22, chapter 7), the graph-comparison study that changed no default (`GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md`, register rows 2135-2137) and the formal definitions of August (`bench/DEFINITIONS_FORMAL.md`, superseded by chapters 1-3).

| chapter | title | what it answers | formerly |
|---|---|---|---|
| 1 | Thesis objectives — the current three | the three objectives and their status | `docs/THESIS_OBJECTIVES.md` |
| 2 | The seeded multi-copy family: definition, properties, certificate | the family definition | `docs/seeded_family_definition.md` |
| 3 | Protein and RNA: the reading frame of a copy, a protein per transcript, and the two family rules compared | the two tiers: multi-copy family and gene family | `docs/PROTEIN_AND_RNA_FAMILIES.md` |
| 4 | How gene families, segmental duplications and duplicons fit together (2026-12-05) | how families, segmental duplications and duplicons fit together | `docs/NESTING_FAMILY_SD_DUPLICON.md` |
| 5 | Unspliced paralogs of gene families (2026-11-30, register 2008, 2009, 2013) | intronless copies of spliced genes | `docs/UNSPLICED_MEMBERS_2026-11-30.md` |
| 6 | Multi-copy mode: assembling the copies of known gene families | assembling the copies of known families | `docs/MULTICOPY_MODE.md` |
| 7 | copies: known gene families across tools, on planted and real reads | known families across tools, planted and real reads | `docs/COPIES_FAMILY_BENCHMARK.md` |
| 8 | Family copies across six apes: copy ages and splicing by lineage | family copies across six apes | `docs/PAN_FAMILY_SPLICING.md` |
| 9 | Haplotypes on the family variation graphs, and what they do for assignment and expression | haplotypes on the family variation graphs | `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md` |

---

<!-- chapter 1: formerly docs/THESIS_OBJECTIVES.md -->

## Thesis objectives — the current three

Compact version (2026-11-01). The verbatim full text is `docs/archive/2026-11/THESIS_OBJECTIVES.md`; every `## ` heading below
keeps its exact text and ends with a pointer to the archive line. Thesis model: the **variation graph** is the proposal's family
model; linear alignment is the implementation, and any member-discovery step (minimap2 all-vs-all, sketch) feeds the graph,
it does not replace it.

### STATUS 2026-12-08: attained as restated, or blocked by what (rows to 2219; `PREREG_copies_missing_attainment_2026-12-08.md`)

| | verdict | blocked by |
|---|---|---|
| **families** | ATTAINED as restated (two tiers, user 2026-12-06) | nothing measured; three wording decisions of row 2201 and the choice of headline sample await the user |
| **copies** | Benchmark part ATTAINED on today's defaults. The per-copy label `supported` is NOT attained on real reads | no truth covers the reads the label rests on: the 0.60 of step 2 is withdrawn (row 2219 amendment 2: all 19 + 155 "silent" supported loci are truth-blind, their carrying reads are absent from the row-1785 table, which was built from reads on annotated Compara paralogs only, amendment 3; `METHOD_read_assignment.md`, last section). `supported` on real reads is UNTESTED. Next step, proposed: origin of the carrying reads themselves on the parents' assemblies (about 900 reads KB3781, 22,000 HG002) |
| **missing** | ATTAINED as restated ("detects, not specific") for the ABSORBED stratum only | the ORPHANED stratum has no figure on real reads: all 98 removed copies were absorbed (row 2219 amendment 1), its detector `candidates` is opt-in and not rerun, its only figures are simulated (2026-08-19). Recall of the default stage `flag` is not measured. Anything stronger (a call that is probably a copy) is closed: second individual of the same tissue fails (row 2194) |

**families, one de novo family definition at the RNA level.**
- Claimed: two tiers. Multi-copy family (stage `families`: minimap2 `asm10` all-vs-all of locus spans since 2026-12-14, row 2408; `RUSTLE_FAMILIES_PRESET=asm20` = before; the numbers below are asm20, exon-share edge
  `--min-exon-share 0.5`, MCL 2.0, row 1593) = recent copies, coding or not. Gene family (stage `proteins`, opt-in) =
  coding relatives of every age.
- Opt-in, variation-graph alignments (rows 2445 / 2448): `RUSTLE_FAMILY_EXTRA_PAF=PATH` adds PAF records to the stage's own minimap2
  records, `=only:PATH` uses them instead; every gate and MCL unchanged. Records read out of the seqwish family graph
  (`bench/pan_graph/graph_paf.py`, then `paf_rescore`) for minimap2's own pairs MATCH the default over MCL inflation 1.2-6.0
  (HG002 mixed, A119b within 0.02), do not beat it, and stop short at the high-recall end; not a default.
- Numbers: pair precision / recall against Compara (row 2104): A119b 0.848 / 0.763, HG002 0.749 / 0.425, WTC11
  0.71-0.74 / 0.45-0.50, gorilla 0.28 / 0.44-0.52. Recent pairs: stage 0.57-0.93, protein 0.53-0.85; old pairs: stage
  0.03-0.11, protein 0.53-0.76 (row 2201, fixed units).
- Not claimed: that RNA families are near-identical copies (0.26 of pairs under 0.90 identity); that the reading frame
  tells coding from pseudogene (row 2120); the protein tier as "the old tier"; the identity tier as a definition (row
  2163). One array can carry a headline (HG002: USP17L, rows 2114 / 2119).

**copies, known multi-copy families across tools, and what a read says about a copy.**
- Claimed (planted reads, row 2219 on today's defaults = seeding on `ms` plus every exact tie, row 2204): the output of
  `all`, read with its `copies_status` labels, finds as many copies as before and more isoforms than the other genome-based
  tools (isoform recall 0.81 against 0.59-0.82 at 60 reads per copy, 0.68 against 0.18-0.31 at 3), with 2-3 false units
  where half the copies are silent against 8-39 for StringTie / FLAIR / IsoQuant / Bambu. Real reads: annotated copies
  with a spliced model 126 of 133 on A119b (StringTie 107), 36 of 49 on OR6737 (28): copies modeled, not copies shown
  expressed.
- Claimed with a limit: the per-copy test at distinguishing bases (`RUSTLE_COPIES_PSV`, row 2206): `supported` is right
  0.98-0.99 on planted reads; an expressed copy is called `not_carried` in 0 of 75 (KB3781) and 1 of 418 (HG002).
- NOT claimed: `supported` on real reads: untested (the 0.604 of row 2219 on KB3781 and HG002 measured the truth table's
  reach, not the label; amendment 2). The raw `PREFIX.copies.gtf` without its labels (25 / 176 / 24 false units in the
  half-silent sets). **Exact ties**: unresolvable, the aligner's coin toss. **Leads of one or two sites**: do not assign
  and must not seed ungated; three or more sites assign (row 2204). "Sequences", never "copies" or "which copy", among
  copies the reference cannot separate (row 1927). "Rustle assigns reads better than minimap2" (rows 2094-2101).
  Read agreement at family sites (the 0.8 rule of row 2215 inside families): untested, proposal only.

**missing, copies the reference lacks.**
- Stage `placed`, conditions and worked examples in one place: chapter "Missing copies: stage `placed`" below (row 2478). Synthetic families: an absent
  copy >= 1 % away with >= 20 reads called 8 of 9, its reads all moved, nothing called with the copy present; PPY cell
  line against its alt haplotype: 2 of 10 missing copies found, 3 of 35 placed sequences are missing copies.
- Claimed: detection only. On gorilla KB3781 with copies removed from the reference, rule L (linked sites, stage `placed`,
  opt-in) calls 52 of 125 removed copies (0.416) and 105 of 2,446 groups where nothing was removed (0.043; by depth of
  the group 20-99 primaries 0.040, 100-499 0.024, 500+ 0.066), row 2219 on today's defaults; HG002 0.023 (row 2194).
  A119b carries at least three CT47A sequences CHM13's array lacks (row 2210).
- By stratum (row 2219 amendment 1): every removed copy with >= 10 reads was ABSORBED (98 of 98; rule L calls 43); none
  ORPHANED. Default stage `flag` on KB3781 with nothing removed (upper bound of its false-flag rate): 10 of 631 loci in a
  family (0.016), 74 of 15,562 other loci (0.005).
- Second individual as a filter (OR6737, other animal and tissue): confirms 33 of 52 removed-copy calls and 28 of 105
  nothing-removed calls; kept calls 157 -> 61, removed-copy share 0.33 -> 0.54, copies found 0.416 -> 0.264.
- Opt-in, not a claim: the second-individual label (`RUSTLE_PLACED_SECOND_BAM`, rows 2186 / 2190): confirms 15 of 19
  removed copies against 5 of 16 in another animal and tissue, FAILS in the same tissue (0.42 against 0.33, row 2194).
- NOT claimed: **copy against divergent allele** (the mark is "a copy or an allele the reference lacks", rows 2010,
  2083, 2183); completeness; copy number (a DNA quantity, row 1594); **non-T2T genomes** (1 of 32 / 0 of 37, row 1504);
  **exon gains** (`copy_phasing` 2.3 %, blind detector precision 0.110, rows 1694 / 1711); the ORPHANED stratum on real reads; recall of
  the default stage `flag`.

### Borrowing information across the copies of a family: everything that was tried (2026-12-25)
The question: can the reads or the structure of one copy help to assemble or count another? It was tested in thirteen forms between October and
December 2026, nearly all with a rule written before the run. Two are in use, one is an opt-in report, one gives a small and consistent gain that missed its bar, the others failed.
All numbers are from the register rows named.

| what is borrowed | row | outcome | why |
|---|---|---|---|
| a relative as second evidence for a transcript seen in one read, at a place without a model | 2605 | **in use** (default by the user's decision; its precision and run-time bars failed) | finds 6-12 % more genes (below) |
| near-tied reads of the family build models at its other copies (`copies.gtf`) | 1911, 1918, 1980 | **in use**, in a separate file with labels | at copies thinned to 3 reads the true chains recovered double (0.09 -> 0.20, 0.10 -> 0.21), the share right falls (0.91 -> 0.50, 0.94 -> 0.57) |
| amounts: the use of a splicing choice shrunk toward the relatives (empirical Bayes) | 2630 | FAILS its bar; small gain on 9 of 9 libraries | a quarter of the copies differ from their relatives by more than 0.30 |
| structure: a relative's models projected onto a copy | 1519 | FAILS | projected models rarely right; most fell in one satellite region |
| structure: a projected chain accepted with one read of the copy's own | 1627 | STOPPED at step 0 | 13 of 173 right |
| one assembly for all copies | 1479 | FAILS | recall 11.3 -> 12.7, precision 14.0 -> 8.5 |
| single-exon models admitted on family membership | 1919 | FAILS | membership does not pick out real single-exon genes |
| read support counted over the family, in the coordinates of its graph | 1944 | STOPPED at step 0 | 3 of 54 annotated chains recovered |
| isoforms shared by several copies | 1822 | FAILS | 2 -> 2 of 2: no room for a gain on that sample |
| introns carried through the graph to a copy, from the nearest or from every near-identical one | 2282, 2286-2289 | one rule held on HG002, not confirmed on mouse; closed | for 0.79-0.88 of the missed introns no other expressed copy has the intron |
| reads of the other copies as error background or as extra depth for a variant | 2217, 2218 | FAILS | recall rises, precision falls beyond the bar |
| one isoform reported once with its possible loci (stage `famwise`, a report), joined by shared reads; pieces of transcripts counted too | 1796, 2632 | the report holds (row 1796) and is opt-in; it joins copies when half of the smaller one's reads are shared (default since 2026-12-25); counting pieces FAILS, removed | a tied piece mostly fits several isoforms at every copy: 39 and 413 reads gained on two samples |
| how many introns of a one-read transcript agree with the relative's | step 0, 2026-12-25 | FAILS | clear on one of three samples, and holds 0.30 of the correct ones (bar 0.60) |

**What the step in use adds** (2026-12-25, descriptive; `final.gtf` with and without the models tagged `rescued "family"`, against RefSeq):

| | A119b testis | ENCODE b1 | gorilla OR6737 testis |
|---|---|---|---|
| models added | 7,142 | 2,168 | 3,744 |
| genes that had no model | 1,346 | 1,460 | 1,802 |
| spliced models equal to a RefSeq chain, added | 297 | 730 | 424 |
| share of all spliced models that equal one | 0.221 -> 0.215 | 0.694 -> 0.664 | 0.387 -> 0.373 |

The family does the choosing, not only a lower threshold: among chains at empty places with a reading frame of 100 amino acids or more and two or more
introns, those it keeps equal a RefSeq chain 0.386 against 0.181 (ENCODE b1) and 0.146 against 0.053 (OR6737) for the others. Part of the others were left
out for reasons unrelated to families.

**Borrowing amounts (row 2630).** The same splicing choice was read in every copy of a family (tables of row 1802, 11 libraries, six species). Copies with 60
or more reads were thinned to 3, 5, 10 and 20; the reads left out are the truth. Mean absolute error of the estimated share, choices used in 5-95 % of
the family's reads, 9 libraries not used for learning, 2,483 copies:

| reads kept | the copy's own reads | shrunk toward all genes | shrunk toward its relatives | relatives / all genes [95 % interval] |
|---|---|---|---|---|
| 3 | 0.134 | 0.119 | 0.109 | 0.916 [0.896, 0.935] |
| 5 | 0.106 | 0.098 | 0.090 | 0.926 [0.909, 0.942] |
| 10 | 0.076 | 0.073 | 0.070 | 0.965 [0.950, 0.979] |
| 20 | 0.056 | 0.056 | 0.055 | 0.983 [0.971, 0.995] |

The bar at 5 reads was 0.90 or less against all genes on 7 of 9 libraries (reached on 2) and 0.75 or less against the own reads on 7 of 9 (reached on none;
pooled 0.853). The relatives were better than all genes on 9 of 9. They hurt where copies differ by more than 0.30 (1.17 x the error of the own reads at 10 reads).
Nothing was built.

**What may be said.** Relatives are useful as a second line of evidence that a weak transcript is real, and they carry some information about amounts at copies with few
reads. **Not claimed:** a family-wise assembly in which copies complete each other's transcripts, or a several-fold gain. Exact knowledge of every read's
origin would itself give 1.04 x the RefSeq chains of tied regions on real reads (row 1794) and 1.25 x on simulated families (row 1798; 0.95-1.07 x with
corrected read lengths, row 1809). **Limits:** RefSeq counts a real transcript it lacks as wrong; no test used matched short reads or protein data.
Scripts: `bench/family_borrowing/`; runs: workspace `r2630_borrow_amounts`, `famwise_effect_2026-12-25`.

### Against other assemblers at family genes (row 2394, 2026-12-13)
**Assembly at multi-copy family genes against other assemblers (row 2394, 2026-12-13).** At family genes Rustle makes
fewer merged and incomplete models than StringTie, IsoQuant and FLAIR at the same number of exact intron chains:
against StringTie on 12 of 12 real samples and 6 of 6 simulated sets, against IsoQuant on 11 of 12 and 5 of 6, against
FLAIR (ranked by its reads per isoform) on 12 of 12; and on two truths taken from the sample's own assembly (HG002:
215 v 596, 62 v 150, 276 v 968; gorilla KB3781 with CAT: 33 v 117, 15 v 48, 51 v 111). It finds at least as many
family genes as StringTie (a tie on RefSeq truth, ahead on the gorilla's second annotation) but fewer exact chains
than FLAIR on most samples. FLAIR's extra chains with 10 or more of its reads have two causes: Rustle's isoform-
fraction rule removes them as isoforms under 2 % of their locus (51 % over 12 real samples, 15-69 % per sample; about
18 other chains go with each exact one), or only one read carries the full chain (33 %, 18-77 %; FLAIR also counts
partial reads). Not claimed: more family genes than StringTie in general, more exact chains than FLAIR, the fraction
rule as the one main cause, or fewer errors than IsoQuant without the equal-recall condition. Workspace
`r2394_family_claim_tests/REPORT.md`.

### SUPERSEDED: status text of before 2026-12-08 (kept unchanged: "Current state (2026-11-03)" and "STATUS 2026-10-11" below; the objectives table between them stands)

### Current state (2026-11-03)

- **2026-11-23, rows 1922-1927 (near ties between identical copies):** nothing inside one read overrules minimap2 (its wrong calls are exact ties; rows 1922, 1923). Evidence across reads does: IsoCon's statistical test, ported to the genome alignments of Rustle's tied groups (`recurrence_test.py`, opt-in `RUSTLE_COPIES_SEQUENCES=1`), counts the distinct sequences expressed among copies the reference cannot separate, exact in 0.80 of cells on unseen planted seeds against 0.48-0.57 for IsoCon itself (row 1926). Sequences, not copies (row 1927: alleles). `COPIES_FAMILY_BENCHMARK.md`, section "Copies the reference cannot separate".
- **2026-11-23, row 1921:** the provenance test of the `copies` labels now has the alignment scores inside its EM (default, user; `RUSTLE_COPIES_EM_WEIGHT=0` = before); row 1920 (single-exon models from primaries) not built.
- **State 2026-11-23:** the copies replacement is committed (074557f7, e4e9f288, 48994b67) and confirmed complete by the user; its default (extension + provenance labels) is validated on planted reads by pre-registered rules (rows 1911, 1918); what holds and what does not is the table at the top of `COPIES_FAMILY_BENCHMARK.md`.
- **copies REPLACED (user, 2026-11-22, register 1903):** copies is no longer per-read copy assignment. copies = how completely and correctly each tool reports the copies and isoforms of known multi-copy families, measured on planted reads of known origin (`bench/copies_families/`) and on real samples against the annotation (`rustle pair-score --tools`). Method, results and wording: `COPIES_FAMILY_BENCHMARK.md`. In the driver, `all` runs the stage `copies` where it ran `assign`: by default (user, 2026-11-22) the multi-copy extension with near-tied multimappers + provenance labels (`PREFIX.copies.gtf`), then the family report; `RUSTLE_COPIES_EXTEND=0` = report only; `assign` is in no plan of `all` and runs only when called by name. The `assign` stage, `copy_assign`'s assignment mode and the haplotype truths below are LEGACY: kept and runnable, no longer the objective's method or evidence. Every copies line below this one describes the legacy objective.
- **families default (unchanged):** `rustle_pipeline.sh families` = `rustle mcl-families --from-gtf --min-exonic-bp 1 --min-shared-exon-frac 0.60`, minimap2 `-x asm20` all-vs-all of locus spans, MCL 2.8, pair rule `exact-mcl`, representative = most-reads, built from the unlayered `PREFIX.gtf`. Assembly defaults since 11-01/02: `--polish-tss rescue` (r1485) and the sub-chain drop in `PREFIX.final.gtf` (r1498); the end layers E3-E5 passed alone but failed the families non-regression (r1490/1491) and stay opt-in. Every family rule of 2026-10-29..11-02 FAILED or stays opt-in (r1469-1476, 1492-1497; fused-loci annotation-guided cut PASS as recommended opt-in, r1495).
- **copies scope restated (user, 2026-11-03):** only reads minimap2 could not place: runner-up within 10 on `ms` (any AS) minus the K = 0 wall; exact ties on both scores are the aligner's coin toss and nothing decides them; the AS-gap class is out. Default binary still judges exact AS ties; `--tie-ms 10` (guard on by r1542, 2026-11-05) is the measured configuration: panel 284/2 vs primary 280/6 (r1509, slack-0 truth), held-out 129/22 vs 125/26 after the guard (r1514); on 151 decidable held-out molecules copies beats the primary 5 to 1. Without the guard 77% of held-out assignments were reads from uncatalogued parent genes (r1510 FAIL). Prohibition stands: defend copies on abstention and correctness, never "better than minimap2" at scale.
- **Other aligners for copies's set (2026-11-12, r1642-1650; `LEDGER_COPIES.md` last section):** re-aligning near-tie reads to copy sequences with minimap2 does not beat the primary (r1642-1644 FAIL); exact long k-mer compatibility with a one-locus rule (lr-kallisto, r1647) is precise (1-2% wrong) and complements copies only when reads and reference are one individual; on HG002 reads against CHM13 it keeps 4% reach and no gain over the primary (r1651 FAIL); abundance EM (oarfish, r1648) equals the primary. **copies across individuals (r1651 side finding, registered as an copies error 2026-11-12):** `--tie-ms 10` on HG002 reads against CHM13 is 170 right / 175 wrong at slack-0 haplotype truth; moves off the primary's locus 2 / 121; three families hold 171 of the errors: next copies work = a move guard and a per-family fit check; path compatibility on a family graph equals the k-mer rule read for read (r1649 STOP). No default changed.
- **Secondaries:** informative down to ms ratio 0.5 (r1511); a gene graph from multimappers is not a family-discovery method (r1512 FAIL); the per-locus pool is (r1513: 6 vs 3 reference-absent contigs, opt-in).
- **Assembly side:** FAMASM FAIL (r1479); IsoCon WORSE both classes (r1478); SQANTI single-copy: StringTie, FLAIR, IsoCon worse (r1482); SQANTI3 filter and own end-artifact rules lose too many exact matches (r1499-1502).
- **missing:** detection only; `candidate_copies` opt-in; informative-secondary pool better on quality, no speed gain (r1513); non-T2T genomes not served (r1504); exon-level reach closed as a stated limit 2026-11-14 (r1416-1420, r1694: `copy_phasing` fires on 2.3% of read-visible exon gains; r1711: blind exon-sequence detector FAIL, precision 0.110); SPDYE1's hidden copy found by no shipped arm (r1700); short-read allele vs copy closed as simulation-only (r1710).
- **Addendum 2026-11-16 (assembly, register 1742-1757):** no default changed. Retained-intron filter stays at 10 (r1745, user); exons of <= 15 bp are dropped by minimap2 (r1746) and repaired by the opt-in stage `shortexons` (r1753 / r1754 / r1757), which is not a default because it also adds wrong new chains; summary `docs/SHORT_EXONS_2026-11-16.md`.
- **State on 2026-11-15 (register to 1741):** no default rule of families, copies or missing changed after 2026-11-13. Changes since the block above: `--sd-damp 0.25` default with a SEDEF BED (r1580, 11-09); exon-sharing edge default in families (r1593); extra locus representatives (`famreps`) default in families and assign (r1662, 11-13); sole-candidate promotion in `copy_assign` opt-in everywhere (user, 11-13); `earlyends` and `capstarts` default side files of `all` (11-14). Assembly levers, tool matching, family sharing for assembly, further SD uses and non-minimap2 placement are closed (ledger updates of 2026-11-15); the opt-in stages are listed in `README.md`. Open: population-haplotype graph paths for copies (needs the cross-individual truth gate replaced, r1659); a blind proxy for read-origin purity in missing; the pipeline-shape targets of `LEDGER_FAMILIES.md` NEXT TARGETS (`--skip STAGE`, one entry point, archive feature); species-agnostic clean-up of shipped scripts.
- **Spent samples (held-out use):** KB3781, OR6737, A119b, HG002. Experiments end ~early January 2027, then GitHub and species-agnostic scripts.

### Objectives table (2026-09-25 / 2026-10-19 restatements)

| # | objective |
|---|---|
| **families** | One default de novo family definition at the RNA level (restated 2026-09-25, user decision): IsoSeq reads -> loci from primary + secondary alignments scoring >= 98% of the best (`rustle_pipeline.sh assemble`) -> one representative per locus (positional exon sum of the most-read transcript) -> `families` stage (rule above; edge needs >= 300 bp at >= 70% identity, >= 30% of longer locus exonic length, one exon-to-exon record over >= 60% of the smaller locus; families of >= 2 loci). Pair rule `exact-mcl` default (2026-10-13), `weight-blind` opt-in. copies consumes the same families via `<id>.fam.copies.tsv`. Judged against external references only: Ensembl Compara, Soto 2025 (not independent), Liftoff. The closed loop (tied reads given to their copy, then a second assembly) failed its bars (registers 1345, 1346) and is gone. Superseded 2026-09-05 SD-core definition kept in the archive for provenance. |
| **copies** | **From 2026-11-22: the family benchmark across tools on planted and real reads (`COPIES_FAMILY_BENCHMARK.md`).** Legacy text: Only AS-tied multimapping reads (rival within 10 AS, adapted Eichler filter, user 2026-10-19): assign to a copy on PSVs, junctions, divergence, or abstain. Contested set = AS near-ties, not MAPQ-0. No 1/k. 2026-10-10: same certificate assigns reads to haplotypes (ASJ as sub-result). |
| **missing** | Detect + flag expressed paths not explained by reference copies, stratified by whether orphaned reads have anywhere to go; FPR per stratum; completeness never claimed. Amendment 48 (2026-10-09): success = detection; placement is DNA's job. 2026-10-15: missing extends copies (PSV clusters, `rustle copy-assign --families --no-as-tied-only --psv-clusters`, opt-in). 2026-10-19: missing feeds copies (`bench/missing_graph/samplecopy.py`); phased data never an input (register 1333). |

ASJ is DROPPED as an objective (cut for time), de-scoped not retracted; back as an copies sub-result 2026-10-10. "missing" has meant
three things in this repo's history (EM, ASJ, reference-absent copies): resolve the scheme before quoting a number.
(full: archive/2026-11/THESIS_OBJECTIVES.md:1)

### ⭐ STATUS 2026-10-11 — where each objective stands (read before the 2026-08-23 scoreboard below)

Each objective attained in its restated, bounded form; none unconditionally. Genome-wide rescoring PAUSED 2026-10-11.
- **families:** default families A119b 2,150 / 9,907 loci, testis 342 / 1,115, chimp 396 / 1,343, gorilla KB3781 326 / 918
  (unchanged under `exact-mcl`; `weight-blind` would give A119b 2,218 / 10,043). Fig. 8: 131 of 148 Liftoff copy pairs share a
  family (88.5%). Hierarchy: 215 of 400 Soto families exactly one expansion. Not claimed: hierarchy-aware Soto eval (r1277, E2
  failed 0.488 vs 0.255), Soto as refinement (r1281-1282, T1b failed), de novo Liftoff analogue (r1286), guided G1 (r1287,
  0.887 < 0.90). Liftoff pairs null PASS (r1284: 75/91, 12/12, 4/4 vs decoys 0.121, 0.102, 0.012), bar weak. Not adopted:
  template copies (r1285), strongest-edge reassignment (r1288, precision 0.734 -> 0.688). Limit: bipartite F about 0.63;
  RNA edge recall ceiling 0.052 human / 0.229 gorilla; own duplicon units not adopted (r1263).
- **copies:** haplotype test KB3781 discordance 0.0010 dev / 0.0014 held-out (bar 0.005), 636 ASJs in 286 genes; excision
  abstention AUC 0.80, MAPQ 0.49; hard-locus bakeoff 0.858 vs IsoSeq 0.732, FLAIR 0.473, StringTie 0.441, reverses on the
  contested stratum (0.692 vs 0.813, r1112). Limit: real check is on haplotypes, not paralogs.
- **missing:** erased copies 80.1% reads rescued, 0.07% wrong joins; assembly-truth recall 0.566 paternal (56 / 99), 0.646
  maternal; 2,559 candidates exported (`bench/unmapped_rescue/missing_export.py`); structure projection 210/222, boundary 0.995;
  PSV clusters 425/426 simulated, 0/152 intact flagged; real reads not claimed (r1294, 4 of 12 held out, bar 0.70).
  About 4 in 5 KB3781 flags are other apes' transcripts.
- **missing reach 2026-10-25 (r1416-1420):** CN differs in 44.8% of 5 kb SD windows between the reference's haplotypes (upper bound;
  WGS-confirmed core 3.0%, exon differences 6.3% of families); breakpoint groups (1417) and certified tier (1418) fail
  held-out; 41.9% of exon gains leave >= 2 reads only the extra sequence explains (1420, control 14%). Open, not claimed.
- **missing RESTATED (2026-08-19):** original target not achievable. Excision: ORPHANED 33.3% (92.7% reads unmapped), ABSORBED
  64.2% (1.75x depth). Strata: unique/unmapped works (M <= 6.4); paralogous/unmapped vacuous (π = 0.0286); paralogous/depth S2
  partial (TPR 0.2703 / FPR 0.0200; 45.78% of positives below 0.01 divergence). STON1+GTF2A1L n = 1, p = 0.055, UNCONFIRMED.
  Do not quote the 8/9/9-vs-5/6/8 haplotype deficit (does not reproduce).
(full: archive/2026-11/THESIS_OBJECTIVES.md:22)

## ⭐ SCOREBOARD — what is WON, what is DEAD, what is OPEN

Last updated 2026-08-23; superseded where it conflicts by the STATUS block above. Most families rows describe the legacy
`gw_family_catalog` (E_r, γ), not the default. (full: archive/2026-11/THESIS_OBJECTIVES.md:98)

### INDEX

Map of the 11 sections below; titles carry the verdicts, no derived tags (an auto-derived tag scored 11/22 = 50%).
(full: archive/2026-11/THESIS_OBJECTIVES.md:106)

### ⚠⚠ THE META-LEDGER — the failure modes that keep recurring

| # | failure mode | scar |
|---|---|---|
| 1 | Denominator conditioned on the prediction | killed 7 findings, 4 headlines in a week (0.8984 was base rate 0.9086) |
| 2 | A control can be broken too | gate control discarded 66% of evidence |
| 3 | Match null on SIZE distribution / COMPOSITION, not count | hapcnv floor 0.1512 vs signal 0.0278 |
| 4 | Judge node/edge changes on the emitted PARTITION | failed 3x end-to-end |
| 5 | T8: offline re-derivation is a hypothesis generator, never a test | 4 offline-proxy errors |
| 6 | argmax is not counting; record `-p` and `-N` | MAPKBP1 1/1 at -p 0.8, 9/8 at -p 0.1 |
| 7 | Never pool human and gorilla; state the unit | |
| 12 | A read that splices over a locus is not evidence for it; use `bench/lib.py::reads_with_block_in` | NPIPP1 inflated 3.4x (1,151 = 71.6% spliced across) |
| 13 | Ask what gene spans an oversized locus (`bench/lib.py::spanning_genes`) | SNX29 100.0%, PDXDC1 99.9% |
| 14 | Exemplars are not a measurement | 10-200x became 2.2x |
| 15 | Validated only where developed is not validated; name the held-out substrate | NPIP 26/26 -> 24/26 on human chr16+18 (r760) |
| 9 | Pre-declaring a confound protects only against that one | length vs exon structure |
| 10 | A parameter change makes an old number look unreproducible | reproduces at `RUSTLE_GATE_MIN_READS=3` |
| 11 | "Pure restriction" true of one layer, false of another | 29 copies created |
| 8 | Substrate provenance | shipped catalog from OR6737 testis, not KB3781 |
(full: archive/2026-11/THESIS_OBJECTIVES.md:126)

### families — define a multi-copy gene family topologically at the RNA level

Read first: default = `families` stage; most results here measured on the legacy E_r / γ catalog or opt-in definitions.
- **WON:** cross-species prereg test PASSED 5/5 (coverage clause; refused a default, §6bv); self-overlap defect 0/4,176 on
  the current path (3 contigs only, not genome-wide); shipped catalog 627 families / 2,019 copies (gorilla); E_r relation
  transports across animal and tissue (87.06% edges, ARI 0.9707 without largest component); orientation guard 28 -> 3 spurious
  edges; false-merge 2/150 = 1.33% at floor 3 (3/150 = 2.00% at floor 2; human specificity bound); false-omission 9/162 = 5.6%
  (gorilla, never pool); reach 22/40 = 0.5500; identity clause never binds 0/728; DNA = RNA partition 7/7; per-rep exon arrays.
- **DEAD:** relaxing canonical junctions (2 of 2,847 reps); fixing the coverage hole (no threshold exists); reads as third
  source (AUC 0.1259); R5 repeat gate (breaks P1); `min_shared_gmult` as admission (VETO only); density / Fiedler / min-cut
  (AUC 0.36 / 0.35 / 0.35); shared-exon pooling (8.29%); `RUSTLE_LOCUS_EXON_UNION` (-20 recall points);
  `--single-copy-baseline`; facility location / bipartite matching BANNED; `RUSTLE_SHARED_EXON` refuted §4w;
  `RUSTLE_ER_REPEAT_GATE` refuted §4x (NPIP 12/31 -> 7/31); lowering E_r coverage floor refuted §5c.
- **OPEN:** definition gaps 2026-09-05 (new definition accepted; old opt-in); positive stratum is the binding constraint
  (NPIP labels 21 of 678); seeded discovery 23/23 expressed NPIP vs 13/23 (n = 1 family, a demonstration); footprint nodes
  18/31 vs 12/31 (offline, T8); oracle ablation: definition owns 3%, node construction 58% (30/31 with perfect nodes);
  scale-free coverage denominator (41/494 = 8.30%, superseded catalog); stub defect real, not fixable by rep choice
  (E_r upgrade 0/215; `RUSTLE_SPLICED_REP` regressed chr7 F1 0.570 -> 0.411); orientation guard largest loss channel
  (167 = 0.1471); hierarchy NO-GO (§4m, legacy E_r); strand placeholder resolved, `RUSTLE_READ_STRAND` opt-in, line CLOSED;
  blob 480/2,019 = 0.2377; completeness deficit has no known repair.
(full: archive/2026-11/THESIS_OBJECTIVES.md:150)

### copies — assign a read to a copy, or abstain

Domain: AS-tied reads only (user 2026-10-19), `fastset --copies-scope tied --as-slack 9`; one genome first (CHM13). Fewest-edit
rule round 23 PASS (r1338): of 7,450 reads tied within 10 AS, 2,045 placed right, 0 wrong (v17 430 / 0); the rest keep a set
(2.02 -> 1.73 copies) holding the true copy.
- **WON:** abstention TPR 0.5066 / FPR 0.0280, AUC 0.7995; MAPQ at chance (AUC 0.4944); contested set = AS near-ties
  (21.75%) not MAPQ-0 (0.0004); τ = ln((1-p)/p), P(misassign) <= 1e-3; per-read argmax optimal given copy set; families -> copies is a
  conditioning (14/104,147 = 0.013%).
- **DEAD:** reassignment as headline (1.96%, never claim "better than minimap2"); EM changes 0/3,081; votes -> likelihood
  identical 16/16; winnowmap identical; λ / density / capacity predictors; structural-anchor truth (29/29 rejected); C5
  stays OFF (p = 0.2685).
- **OPEN:** `n_decisive = 0` floor is correct abstention; one excision panel only; whole-sample yield 2026-10-31 (HG002
  17,805 of 141,265; A119b 4,331 of 212,176) is a catalog-completeness + 1-10 AS near-tie problem. Later: r1481 copies LEVERS
  arm U FAIL on the panel, arm C open, r1483 `--tie-ms` FAIL stays opt-in, r1484 PSV VCF report.
(full: archive/2026-11/THESIS_OBJECTIVES.md:292)

### missing — detect + flag reference-absent copies (**completeness never claimed**)

- **WON:** excision positive control (162 two-copy families); two fates ABSORBED 64.2% / ORPHANED 33.3%; signature = unmapped
  reads, not clipping; S2 TPR 0.2703 / FPR 0.0200; sensitivity set by divergence (0.4500 vs 0.0588); DNA instrument FP 0/817;
  nobody has found a reference-absent copy from transcriptome data. Depth caller for ABSORBED (simulation) TPR 0.4248 / FPR
  0.0000, 0.7333 below 0.01 divergence (FPR not a real-data figure).
- **DEAD:** unmapped reads in paralogous stratum (π = 0.0286, vacuous); haplotype route (Jaccard 0.5263, CMH p = 0.5749);
  larger-compartment premise (~1.1x at best); missing as families+copies residual (degenerates at |C|=1); depth residual; DNA-side collapse
  detection (0 at 816/817, underpowered by construction).
- **OPEN:** STON1+GTF2A1L n = 1, p = 0.055; 45.78% of positives below divergence line; n >= 3 excision panel (6/43 = 13.95%
  below de 0.01, wrong regime); larger compartment for the DNA side.
- **CLOSED 2026-12-07 (rows 2010, 2186, 2194):** missing copies from RNA reads by linked sites + a second individual:
  the rule finds 0.47 of removed copies but 0.17 of its calls are real, and a same-tissue individual confirms real and false
  calls alike (0.42 against 0.33). "Detects, not specific"; no step built. `PREREG_missing_same_tissue_2026-12-06.md`.
(full: archive/2026-11/THESIS_OBJECTIVES.md:338)

### ⚠ DROPPED — allele-specific junctions (ASJ)

Cut 2026-08-07 for time; the only objective the 2026-06-25 audit rated ATTAINED; de-scoped, not retracted.
(full: archive/2026-11/THESIS_OBJECTIVES.md:374)

---

**Older five-objective scheme (pre-2026-08-07, provenance only).** Claim: assemble isoforms of individual paralogous copies;
the variation graph (`--vg`) shares evidence across copies; an EM assigns ambiguous reads. Status key: ✅ done · 🔄 partial · ⛔ blocked.

### families — Formally define a multi-copy gene family in the VG  ✅

Family = connected component of the read-multi-mapping graph (splice-graph generalization) with M (>= 2 copies), H (shared
backbone), X (>= 2 expressed), I (graded identifiability). `classify_family` shipped (`src/rustle/vg.rs`), validated on 14 known
families. Fresh purity challenge 2026-08-16: 124/133 loci, 72/75 named targets re-emitted, 69/75 in the modal family; GOLGA2
typed as broad-family outgroup. Deferred: nested `RECENT_COPY` subfamily; provenance-model / outgroup rooting PoC
(`bench/families_outgroup_rooting_poc/`, `UNROOTED`). Open: §9 split-range quantification.
(full: archive/2026-11/THESIS_OBJECTIVES.md:388)

### copies — Recover copies that primary-only assembly misses  🔄 capability shown · ⛔ no validated real-data recovery

Secondary-covered copies StringTie drops; ~93 expressed_real_copy vs ~89 pure_spillover of 846 candidates (classification,
unreproducible from committed state). DAZ3 is a RETRACTED false positive (cov 4.04, abstains). Masked-copy recovery test not done.
(full: archive/2026-11/THESIS_OBJECTIVES.md:444)

### missing — Assign ambiguous reads to the right copy (the EM)  ✅ synthetic

Fingerprint-EM on ΔNM (T=2 decisive; ΔNM=0 non-identifiable); synthetic read-to-copy 100% / 100%. Real-data validation thin.
(full: archive/2026-11/THESIS_OBJECTIVES.md:467)

### Isoforms — Assemble each copy's distinct isoforms / structural variants  ✅ synthetic (capability) · 🔄 real-data

Synthetic Sn/Pr 100/100 (baseline also 100/100: non-regression only). Benchmark 2026-06-03: gffcompare cannot discriminate;
copy attribution 100% (id 0.97, 5/5 seeds), abstains at identical copies; overconfident at 1-SNP (dec_acc 0.44 at dec_frac 0.75).
(full: archive/2026-11/THESIS_OBJECTIVES.md:477)

### Shared evidence — Share evidence across copies via the graph  🔄 partial · ⛔ one blocker

Junction channel `lambda_j` inert in the EM. FAMASM (r1479) FAILED held-out: multi-copy recall +1.4 pt on HG002, precision
14.0 -> 8.5; sharing helps assignment, not assembly, at this certificate strength. Intra-bundle splitter blocker was a mirage
(GOLGA6L7 antisense-silent); real gap = paralog bundles rejected / partially assembled.
(full: archive/2026-11/THESIS_OBJECTIVES.md:495)

### Cross-cutting honest gaps

Most scores synthetic; 93/89 rate unreproducible; DAZ3 retracted; GOLGA6L7 splitter unsolved; default de novo headline held
at 95.6 / 90.5. Cited pruned docs are at git tag `notebook-2026-09-23` and `~/Desktop/Rustle_attic/2026-09-23/`.
(full: archive/2026-11/THESIS_OBJECTIVES.md:517)

---

<!-- chapter 2: formerly docs/seeded_family_definition.md -->

## The seeded multi-copy family: definition, properties, certificate

Compacted 2026-11-01. The verbatim pre-compaction text is `docs/archive/2026-11/seeded_family_definition.md`
(every entry ends with its line there); git history has every version. Numbers measured on CHM13 (human) and
NHGRI_mGorGor1-v2.0 (gorilla); scripts in `bench/crossspecies/`. Anything not measured is **OPEN**.

### Current state (2026-11-03)

- **Shipped default = §0★ unchanged**: reads → loci (`rustle copy-assign --assemble-only`, secondaries at AS ≥ 0.98 x best,
  `--bridge-regroup f1v2`) → most-reads representative, positional exon sum → `rustle mcl-families --from-gtf
  --min-exonic-bp 1 --min-shared-exon-frac 0.60` (asm20 all-vs-all, ≥ 300 bp at ≥ 70%, cov ≥ 0.30 longer or ≥ 0.70
  shorter, MCL I 2.8, nucleotide only) → copy table `PREFIX.fam.copies.tsv/.fa` for copies. Module status:
  `denovo_pipeline.rs`, `family_detect.rs` SHIPPED-DEFAULT; `fam_from_gtf.rs` OTHER-BINARY (`rustle mcl-families --from-gtf`);
  `family_hierarchy.rs` (`--emit-hierarchy`) OPT-IN, annotation only.
- **Opt-in / proposed, not default**: legacy `gw_family_catalog`; protein attach (`figures/protein_attach.py`, manual);
  `RUSTLE_SHARED_DEFINITION` (§0★★); nested lattice and certificates (§0★★★, PROPOSED); representative variants.
- **Family-rule experiments 2026-10-29..11-01 (register 1469-1480), defaults unchanged:**
  - 1469 U1 intron-column lift edges: FAIL on HG002 (pair F 0.411 < 0.413, precision 0.415 < 0.478); opt-in.
  - 1470 DISPERSION (drop families on >= 4 chromosomes): FAIL on A119b and OR6737.
  - 1471 SKETCHFAM (FracMinHash families replacing minimap2): FAIL (A119b pair F 0.783 -> 0.561, TSPY 34/34 -> 0/34).
  - 1472 SEMIGUIDED (de novo + confirmed `semisec` candidates): PASS on both held-outs; not the default.
  - 1473 REPRULE-2 (representative = reads x (junctions+1)): FAIL on HG002 B1 (NPIP 11 -> 10).
  - 1474 REPRULE-3 arm S (edge weight saturated at 0.95): FAIL; split is from missing cross records, not weights.
  - 1475 CHAIN-GATE `--chain-gate 3`: FAIL (KB3781 precision 0.341 -> 0.321; HG002 NPIP 11 -> 10); opt-in only.
  - 1476 LOCUS-ABSORB: dev gate recall missed by 0.002 (0.729 vs >= 0.731); not adopted.
  - 1479 FAMASM multi-copy assembly mode: FAIL on HG002 (multi recall 11.3 -> 12.7 but multi precision 14.0 -> 8.5); not adopted, prototype `bench/stgaps/`.
  - 1480 protein reconciler on de novo families (A119b, descriptive): NULL; mainstay losses are assembly/nucleotide
    losses, not protein drift.
- **Families input (2026-11-02, r1490/1491/1498):** families are built from the unlayered `PREFIX.gtf`; the assembly's end layers (median 5' ends, 3' UTR extension, single-exon cluster models) passed their own held-out but cost pair precision 0.726 -> 0.700 / recall 0.741 -> 0.714 on A119b through the families stage, so they live in `PREFIX.final.gtf` only. Annotation-guided fused-loci cut PASS (r1495, recommended opt-in); shared-exon split FAIL (r1496/1497); readthrough structural rule FAIL (r1492); CAT truth split below bar (r1494).
- **Open**: held-out precision/recall of lattice levels L1-L3 / P1 (§0★★★.6); de novo node extent (H1) remains the
  dominant error (§4, §4a); reach bound §4a.

### INDEX

Original map of 14 sections; titles carry the verdicts (auto-derived tags scored 11/22 and were removed). Family vs
SD / duplicon / expansion terminology: `docs/archive/2026-11/LEDGER_GENERAL.md:432 (TERMINOLOGY_FAMILY_SD_DUPLICON_EXPANSION_2026-10-07.md)`.
(full: archive/2026-11/seeded_family_definition.md:9)

### 0★. THE SHIPPED DEFAULT (2026-09-25, user decision) — ONE DE NOVO FAMILY DEFINITION AT THE RNA LEVEL

**What ships, stated once.** Everything below this section (§0★★★, §0★★, §1★ and the older sections) is design
history, proposals or opt-in machinery; where it says "current definition" it means the design reference of its date.
The default is:

1. **Reads → loci.** `tools/rustle_pipeline.sh assemble`: `rustle copy-assign --assemble-only --genome-wide
   --assembly-junctions strict` + the polish flags, from primary alignments plus secondary alignments scoring ≥ 98% of
   the read's genome-wide best alignment score (`RUSTLE_GTF_SECONDARY_AS_RATIO=0.98` with the `as_table` best-AS
   table; register 1060). Since 2026-09-29 the assembly ends with the bridge-aware regrouping `--bridge-regroup f1v2`
   (the user's decision; `bench/ASSEMBLY_POLISH.md` addendum 3): a readthrough transcript that is the only link
   between two read-proven pieces of its `gene_id` and carries fewer reads than each becomes a `fusion_of` relation,
   and the pieces split. A locus is one `gene_id` of `PREFIX.families.gtf`, the assembled GTF without those bridges
   (`RUSTLE_BRIDGE_REGROUP=off`: one `gene_id` of `PREFIX.gtf`, the 2026-09-25 rule).
2. **Locus → representative: the positional exon sum.** The locus's representative is the transcript with the most
   reads (ties: the longer span). Its exon coordinates come from the reads; its bases from the genome ("exon-sum:
   the reference bases at the candidate's exon ranges", `docs/archive/2026-09/PSEUDOCODE_2026-09-08.md`). Loci whose exon unions
   overlap are folded into one node.
3. **Representatives → families.** `tools/rustle_pipeline.sh families` = `rustle mcl-families --from-gtf --min-exonic-bp 1
   --min-shared-exon-frac 0.60`: all-vs-all of the loci's genomic spans (`minimap2 -x asm20 -c -X -N 50 -p 0.1
   --secondary=yes`); an edge needs ≥ 300 bp at ≥ 70% identity, coverage ≥ 0.30 of the longer locus's exonic length
   — or, since 2026-09-29, ≥ 0.70 of the SHORTER locus's exonic length, which is then the edge's coverage weight
   (`--min-cov-shorter 0.70`, the §6x4 containment escape, register 1006/1014; the user's decision;
   `--min-cov-shorter 0` = the 2026-09-25 rule; known regressions: NPIP-guided Soto F .833 → .800, semi-guided
   precision .973 → .833, register 1007/1009) —
   exonic bases on both sides, and one record joining exons to exons over ≥ 60% of the smaller locus's exonic length
   (`annotation_families.rs`); Markov clustering, inflation 2.8; families of ≥ 2 loci. Nucleotide only.
4. **The same families feed copy assignment.** With `--emit-units` the stage writes the copy table
   `PREFIX.fam.copies.tsv/.fa` (one copy per paralog locus: its representative's exons and spliced exon sum, in the
   contract `rustle copy-assign --families` reads; `docs/archive/2026-09/PREREG_families_copy_table_2026-09-25.md`). copies assigns tied reads
   among the copies of these families.
5. **Guided mode** (Fig. 7): the same family rule on the annotated gene and pseudogene bodies. The thesis goal is to
   reduce the difference between the two modes.

**Not the default.**
- `gw_family_catalog` (the `catalog` stage: primaries only, span-aware POA collapse, exon-sum k11 E_r edges,
  γ-quasi-clique) is **LEGACY**: kept runnable and scored only as a labelled comparison.
- **Protein** is an **optional, manually invoked extra-sensitive step** (`figures/protein_attach.py`;
  `docs/archive/2026-09/PREREG_protein_attach_2026-09-25.md`): for families with disconnected or strongly diverged paralogs it
  attaches missing loci at the protein level to ONE existing family, never merges families, never runs by default;
  it appears only in a supplementary figure. `rustle gw-family-catalog --protein-tail` stays an opt-in of the legacy catalog.
  The §0★★ clause-3 "miniprot fallback" is a label idea from the ledger, not code.
- `RUSTLE_SHARED_DEFINITION` (§0★★ clause 4 leaders), the SD-core certification, the nested lattice (§0★★★) and the
  representative variants `RUSTLE_LOCUS_EXON_UNION` / `RUSTLE_LOCUS_UNION_MIN_TX` / `RUSTLE_COTHREAD_REP` are opt-in
  or proposed (register rows 303, 1041, 1055, 393/484/841 for the representative variants).
- **The closed loop** (families → union-certificate assignment of tied reads → each assigned read given to its copy
  → re-assembly) was a pre-registered pass-2 experiment (`docs/archive/2026-09/PREREG_tied_read_loop_2026-09-25.md`), never part of the
  definition. Its second round failed on both tests (registers 1345, 1346); the scripts were removed 2026-12-24.

**How it is judged** (`docs/archive/2026-09/PREREG_genome_wide_families_2026-09-25.md`, Amendment 1; `figures/README.md`). External
references only in the main figures: Ensembl Compara (human; pairs by protein-identity band in Fig. 6, families at
Primates in Fig. 7), Soto 2025 (labelled not independent: the 0.60 threshold was chosen against it, register 903),
Liftoff copies (the self-lift's record / extra-copy pairs, every species; Figs 7 and 8). The annotation's
protein-homology families are a secondary reference of the supplementary figures only (fold-level families, mostly
outside the nucleotide regime: register 1101).

(full: archive/2026-11/seeded_family_definition.md:34)

### 0★★★. NESTED EDGE-TEST LATTICE (2026-09-16) — PROPOSED: nesting theorems proven, T3 conditional, precision OPEN; a design, not the default (§0★)

User-approved design (2026-09-16). Every level = connected components of ONE evidence graph under nested edge tests,
so nesting is a theorem at every level including the expression view. Motivation: (1) "every RNA family lies inside one
DNA family" holds for components, not for clause-4 leaders (6-node counterexample: reads A 100, B 50, C 10, D 5, E 4,
U 0; edges A–B, A–U, U–C, B–C, C–D, D–E; expressed-only leaders {C, D} cross two DNA families) or MCL; (2) independently
built layers are not nested (0.521 of E1 DNA-family pairs are protein-family pairs; 0.253 the other way, §6ko AN-2).
Cost of L0 = JOIN: on Soto TBC1D3 REFINE F 1.000 vs JOIN 0.818 / 0.643. Spec
`docs/superpowers/specs/2026-09-16-family-layer-order-design.md`; `bench/LAYER_ORDER_NPIP_TBC1D3.md`;
`LO/` = `/mnt/linuxdisk/home/juanfraitu/layer_order/npip_tbc1d3/`; random-instance checks
`LO/lattice/proofcheck_math/lattice_bruteforce{,2}.py`. (full: archive/2026-11/seeded_family_definition.md:90)

#### 0★★★.1 Objects

- **Nodes V = copies** (guided: annotated gene bodies + candidate loci; de novo: read-supported loci at gene level).
  Fixed within a run; NOT fixed across runs (de novo extents are read-derived; guided widths depend on seeds), so any
  cross-node-set statement (T3(b), T2 across samples in de novo) needs a **frozen** node set. Readthrough exclusion
  rule proposed, OPEN (would drop NPIP paralog PKD1P6-NPIPP1).
- **Evidence A**: DNA genome-alignment records (spliced transcript `-x splice -uf`, gene body `-x asm20`), blastp HSPs
  (guided only), SEDEF calls (carried, unused by tests). A DNA record links u→v when its target is off u's locus and
  touches v (exon block on v's exons, or gene body). sx(r) = min exon bases of u, v in r. R_D(e) = DNA records of e.
- **E = every pair with ev(e) ≠ ∅**; one graph for all levels.
- **Tests** (monotone form):
  - **t_D**: an exon record (identity ≥ 0.80 over ≥ 0.50 of the transcript) or a gene-body chain (pooled identity
    ≥ 0.80, ≥ 0.50 of the shorter body, target span on ≥ 1 exonic base); sense condition when both spliced. Shipped
    `gene_body_chains` is greedy with pooled identity and NOT monotone (203 of 5,000 random instances lose the edge).
  - **t_P**: both nodes carry a protein (longest annotated CDS, ≥ 10 aa, r2 biotype rule); union of HSPs at e ≤ 1e-5
    covers ≥ 0.30 of the longer protein. Shipped `protein_families.edges_from` (greedy by bitscore) NOT monotone (399 of
    5,000). L0 is guided-only.
  - **f_ex(e)** = max over R_D of sx(r) / min exonic length (adapted from `min_shared_exon_frac`, which uses E1 records only).
  - **w_98(e)** = max identity over one record with sx(r) ≥ 0.30 x min exonic length (single-record SD98 reading;
    gap-excluded identity chosen in the NPIP/TBC1D3 run).

| level | name | test | note |
|---|---|---|---|
| L0 | superfamily (guided-only) | t_P ∨ t_D | withdrawn as a level by §0★★★.7 |
| L1 | family | t_D | clause 2 |
| L2 | shared-exon unit | t_1 ∧ f_ex ≥ 0.30 | adapted from §6ks, §6kt |
| L3 | ≥ 0.985 identity unit (not the subfamily) | t_2 ∧ w_98 ≥ 0.985 | raised from 0.98 on 2026-09-19 (§6p0): NPIP vs Dishuck Iso-Seq F 0.833 (vs 0.222 at 0.98); 0.999 refuted |
| L4 | subfamily (Iso-Seq group), applied selectively | t_3 ∧ w_98 ≥ 0.995 where the L3 group subdivides (≥ 2 parts of ≥ 2 nodes) | new 2026-09-19 (§6p5); TBC1D3 specificity 0.000 → 0.750 at no recall cost |

L2/L3 names are not "SD"/"subfamily": L2 also holds for retrocopy–parent pairs; clause 5 stays the subfamily
definition. Constants: t_D 0.80/0.50; t_P 1e-5, 0.30, 10 aa; t_2 0.30; t_3 cut and its 0.30; expression reads ≥ 3;
de novo read-locus nodes ≥ 3 unique reads, exon depth ≥ 2. Levels G_k = (V, E_k), groups π_k = components.
Expression view X = expressed copies, groups = comp(G_k[X]); counts: any-overlap (lattice) or u ≥ 3 (MAPQ ≥ 1,
`bench/interval_expression.py`). (full: archive/2026-11/seeded_family_definition.md:128)

#### 0★★★.2 Theorems

- **Lemma 0**: F ⊆ F′ ⇒ comp(F) ≤ comp(F′); comp(F ∪ F′) = join; comp(F ∩ F′) ≤ meet (can be strict). So L0 = join of
  protein and DNA components.
- **T1** levels nest; **T1′** all levels form one laminar tree; **T2** expression view nests at every level
  unconditionally (comp(G_{k+1}[X]) ≤ comp(G_k[X]) ≤ π_k|X); pooled views (full vs expressed across levels, nested
  samples at different levels, two incomparable samples) are NOT laminar (718 / 3,764 of 14,410 random draws). Zero
  violations on data are a code check, not evidence.
- **T3** (more information only merges or only splits; no copy moves). Hypotheses H1 fixed node content, H2 pairwise
  evidence, H3 monotone tests (holds for t_D exon disjunct, f_ex, w_98; fails for shipped body chains and t_P).
  (a) stronger tests ⇒ splits only (no hypotheses). (b) more copies (H1, H2) or more homology (H1-H3) ⇒ merges only.
  (c) more expression on one graph ⇒ merges only.
- **Counter-hypotheses**: 1 non-fixed node content; 2 evidence depending on other nodes (blastp E-value vs db size,
  `-N`/`-p`, best-hit tests, tie order); 3 non-monotone tests (greedy HSP, greedy chains, pooled identities);
  4 group-dependent grouping (leaders, MCL, split systems, seed neighbourhoods); 5 unique-read expression
  (TBC1D3P1-DHX40P1: 72 any-overlap, 0 unique reads); 6 monotone third-node filters (triangle support = 3-truss,
  4-truss, bridge removal) keep T1-T3. (full: archive/2026-11/seeded_family_definition.md:265)

#### 0★★★.3 Filtration view: thresholds are cuts, not definitions

Sweeping one field w over base test b gives nested partitions = the single-linkage dendrogram; bottleneck h(u, v) from
a maximum spanning forest; 1 − h is a pseudo-ultrametric (ties at 1.0 common: 2,946 of 82,491 E1 identities). T3(b)
and T2 extend to the whole dendrogram. Each constant is a named cut of a sweep; report h per pair and merge heights.
Two-field sweeps have no single dendrogram. Carlsson & Mémoli (JMLR 2010) uniqueness applies only to a derived metric
space. (full: archive/2026-11/seeded_family_definition.md:434)

#### 0★★★.4 Where the existing groupings sit (none is a lattice level; all stay report-only)

§6ko protein MCL families, MCL guided catalogs/truths (0.70/0.30), guided seed neighbourhoods, clause-4 leaders,
clause-5 split system, spec JOIN/REFINE: none is components of a monotone edge test; all report-only. Each leader family
lies inside one level-k group of its graph. Layer-order study: P vs D order undetermined (of 9 variants 6 D > P,
2 P > D, 1 tie); T2 precondition held for all 30 refinement pairs. (full: archive/2026-11/seeded_family_definition.md:472)

#### 0★★★.5 The cost, stated first: components chain

Components (closest measured L1) have the best recall and the lowest precision (expressed-guided R_G / P_G):

| substrate | nodes | components | bridge-split | triangle leaders | one-hop leaders |
|---|---|---|---|---|---|
| gorilla hold-out, AB2 nodes | 2,431 | AB2 0.5088 / 0.3100 | — | — | AC1 0.3401 / 0.5806 |
| gorilla hold-out, + read-locus nodes | 2,664 | AC2 0.6950 / 0.3001 | 0.6100 / 0.3023 | AD2b 0.6046 / 0.4191 | AC3 0.4170 / 0.5365 |
| gorilla fresh (§6kd) | 2,853 | AC2 0.2273 / 0.3767 | 0.1240 / 0.5172 | 0.1983 / 0.6761 | AC3 0.1942 / 0.7015 |
| human chr15/17/22 (§6ke) | 6,220 | AC2 0.1606 / 0.1718 (F 0.522) | — | 0.0723 / 0.6822 (F 0.558) | AC3 0.0425 / 0.7248 |

Chaining is real (AB2 largest component 85 loci over 16 guided clusters); bridge removal failed (P_G 0.3023); L0 on
plain §6ko is degenerate (TBC1D3 component ≥ 4,522 genes); approximate (t_P ∧ aa ≥ 0.50) ∨ t_D still joins NPIPA1 and
TBC1D3 (1,017 genes, 7-hop path); guided mode loses "never chains" (approximate L3: 14-node NPIPA + PKD1P + readthrough
component; readthroughs removed → NPIPA 7-node component). L3's cut sits near paralog divergence (median p-distance
NPIP 0.0190, TBC1D3 0.0103). Precision options: (i) stricter pairwise tests / L2 (§6ks Soto F 0.831 → 0.881, never on
de novo: OPEN); (ii) triangle filter (dissolves every 2-copy family); (iii) leaders report-only; (iv) readthrough node
rule (not scored). (full: archive/2026-11/seeded_family_definition.md:490)

#### 0★★★.6 Status

PROVEN: Lemma 0, T1, T1′, T2, T3(a), T3(b) under stated hypotheses, T3(c). Not met by shipped code: H3 for t_P and
body chains, H2 for t_P, H1 in de novo. L0 withdrawn (§0★★★.7). **OPEN: precision/recall of L1-L3.** NPIP/TBC1D3
descriptive run (`bench/NESTED_LATTICE_NPIP_TBC1D3.md`): L0 group 5,764 genes; L1 341 / 97; L2 142 / 24; L3 55 (25) /
11 (11); Soto in-group pair precision L2 0.187 / 0.392, L3 0.259 / 1.000; run used approximations (greedy t_P, catalog
all-vs-all t_D). Held-out not run: reserved human chr8/9/10/11 and a new gorilla contig set; name each level's truth
first, never score a level against a truth built with its own conjunct. Until then §0★★ clause 4 (triangle leaders)
stays the confirmed de novo grouping; no code changes. Audit notes reconcile 2,426 / 2,300 / 1,017 component sizes to
denominator and v-exon/strand variants. (full: archive/2026-11/seeded_family_definition.md:568)

#### 0★★★.7 AMENDMENT (2026-09-17, user-approved direction): TWO PARALLEL STACKS REPLACE THE L0 JOIN; CERTIFICATES ARE THE REPORTING UNIT

PROPOSED; no code changes. (a) Join dropped: it puts NPIP in a 358-node component, TBC1D3 in 5,450. (b) DNA stack
L1/L2/L3 (both modes) and protein stack P1 = t_P (guided only; P2 = t_P ∧ aa ≥ θ not adopted); a family claim names its
stack. (c) Meet M = t_P ∧ t_D is a floor: no non-member for either family, but NPIP in 6 parts, TBC1D3 in 4.
(d) **Certificate**: h_join(S) = max boundary edge weight, h_split(S) = bottleneck of S's maximum spanning tree; S is an
exact component for cuts in (h_join, h_split]; a family claim needs a non-empty interval containing the level's cut,
reported as the margin. (e) t_P qualifies only with fixed `-dbsize` and union cover; then **the 21 NPIP proteins are an
exact P1 component for cover cuts in (0.128250, 0.840580]** (first certified family statement); TBC1D3 fails (exact only
in (0.688525, 0.900000]; 5,275 proteins at the shipped cut). (f) No DNA level certifies either family; a 320-row
strengthener sweep never made NPIP's margin positive (boundary held by co-duplicated neighbours at identity 1.000:
CLN3, EIF3CL, LOC100190986, LOC124907830/845, LOC128966632); F rose while no certificate appeared, so F is not an
isolation guard. (g) Open: held-out precision/recall, monotone body disjunct, readthrough node rule, no de novo protein
stack. Evidence `bench/FAMILY_CERTIFICATES_NPIP_TBC1D3.md`, `bench/LATTICE_RULE_STRENGTHENERS.md`.
(full: archive/2026-11/seeded_family_definition.md:652)

##### 0★★★.7c Shared-junction diagnostic (opt-in, never a default, not part of any shipped cut)

Witness record must carry ≥ k of the query copy's junctions onto the target's (δ bp); monotone (0 violations in 63,408
cells); only k = 2, δ = 0 has evidence. Cost is arm-dependent: annotated junctions cost nothing (NPIP outside 96 → 10),
read junctions break NPIP in two, de novo structure breaks NPIP into 5-6 and TBC1D3 into 8-10. Never certifies NPIP
(h_join 0.999363 vs h_split 0.971665). "Guarded" variant REFUTED. `bench/JUNCTION_AND_READTHROUGH_RULES.md`.
(full: archive/2026-11/seeded_family_definition.md:704)

##### 0★★★.7d Cut windows are reported, not acted on

Non-empty certificate intervals that miss the shipped cut are CUT WINDOWS, not grounds for a rule change. On record at
L3 under §0★★★.7c: four Dishuck groups exact in (0.997129, 0.997680] (the conjunct adds three; B15 already exact in the
baseline: never quote four gains); NPIPB exact in (0.980559, 0.983454], missing 0.98 by 0.000559. Needs a held-out
prereg. (full: archive/2026-11/seeded_family_definition.md:727)

##### 0★★★.7e Readthrough node rule (opt-in, measured, not adopted)

A readthrough record is dropped when it contains ≥ f of another node's exonic bases: f = 0.50 / 0.80 / 0.90 / 1.00 drops
178 / 128 / 92 / 20 of 209; no NPIP/TBC1D3 paralog dropped (PKD1P6-NPIPP1 survives). Invisible alone (NPIP h_join stays
1.000000); a containment rule only sees nodes (PDXDC2P-NPIPB14P survives). (full: archive/2026-11/seeded_family_definition.md:742)

### 0★★. DESIGN DEFINITION — ONE COPY GRAPH FOR BOTH MODES AND BOTH LEVELS (2026-09-14; opt-in `RUSTLE_SHARED_DEFINITION`, NOT the shipped default: §0★)

Design reference of 2026-09-14 (formerly titled "CURRENT DEFINITION"); clause 4 ships only as opt-in
`RUSTLE_SHARED_DEFINITION`; clause-3 miniprot fallback is not code. Nodes are genomic intervals, edges are homology on
assembly sequence, RNA decides which intervals are nodes and how far they extend, RNA never decides an edge.
1. **Node = a copy** at gene-body width with exon structure. Guided: annotated genes + chain-first candidate loci (§6js).
   De novo: read loci consolidated to gene level before edges; read-locus nodes (≥ 3 unique reads, exon depth ≥ 2)
   recover 43/58 node-less expressed loci, missing-node pairs 219 -> 61 (§6ka).
2. **Edge**: EXON edge (spliced transcript on v, identity ≥ 0.80 over ≥ 0.50) OR GENE-BODY edge (identity ≥ 0.80, ≥ 0.50
   of the shorter body); the union is required (NPIP held by gene bodies, AMY by coding sequence; §6jo, §6jq, §6jr).
3. **Edge labels = mechanism** vs the parent: GENOMIC (≥ 1 kb shared non-exonic non-repeat sequence; SD 9/9 vs retro
   0/5), RETROCOPY (introns lost at junctions; 8/8 fresh, 0/10 SD false calls), UNRESOLVED. Poly(A)/TSD reported only.
4. **Family = triangle-supported leader neighbourhood** (§6kd): leader by read support, + unassigned neighbours +
   copies adjacent to ≥ 2 of that star. Fresh gorilla R_G 0.198 vs 0.120, P_G 0.676 vs 0.537 over LCS union. Not a
   lattice level (read-order dependent); stays the confirmed de novo grouping until §0★★★.6 is measured. Superseded
   wording: family = connected component (γ = 0.20 dropped; components chain, P_G 0.310).
5. **Subfamily** = cluster of a supported pairwise-compatible split system (ML tree, SH-aLRT > 75, exon and intron;
   NPIPA|B 10/10); split-dominance estimator inadequate (73 vs 85); conflict index reported (NPIP/TBC1D3 ~0.36, AMY 0.015).
6. **DNA vs RNA**: RNA graph = DNA graph induced on expressed copies (reads ≥ 3), so every RNA family lies in one DNA
   family (components only; not leaders). Gap classes: (a) MISSING NODE, (b) MISSING EDGE (both de novo errors),
   (c) UNEXPRESSED BRIDGE (level difference). §6jz: missing edges 126 -> 60; missing nodes 219 pairs (29.6%) dominant.

Known exposures: 0.80 / 0.50 / 1 kb constants remain; subfamilies not in the Rust catalog; de novo instantiation
untested on a held-out substrate. (full: archive/2026-11/seeded_family_definition.md:755)

### ⚠⚠ TIER NOTICE — READ BEFORE QUOTING ANY NUMBER IN THIS DOCUMENT (2026-08-10)

Every `E_r` number is a statement about ONE alignment tier. SHIPPED = `minimap2 -c -X --no-long-join -t N -k 11 -w 5`
(`ER_TIER_FLAGS`, `denovo_pipeline.rs`); PANEL = `minimap2 {-x asm20 | -k 11 -w 5} -c --eqx -N 200 -p 0.02` (no `-X`,
old `bench/crossspecies/` scripts). On byte-identical FASTA the partition differed on 4/14 panels, edge count on 10/14.
FIXED 2026-08-10: one `ER_TIER_FLAGS` / `er_tier_command()` mirrored in `bench/soto/rustlib.py`; X.4 added
`er_sensitive_only()` / `er_primary_tier()` for both call sites and `<prefix>.rule.tsv`; parity =
`diff <prefix>.rule.tsv <prefix>.refine.rule.tsv`. Superseded 2026-08-13 (O-3): the shipped-default diff is one line on
the substrate axis (families swaps substrate, copies refine unions one in), empty on every other knob; never "the same rule".
Scope: all-vs-all only; seed→genome pass unchanged. Resolved 2026-08-11: §2 numbers are SHIPPED-tier; P2 moved by one
edge (gorilla NPIP c = 0.4989); P4b RNA 338 → 260 edges; `E_RNA ⊂ E_DNA` is panel-specific (fails on 80-node
`families_closure`: 33 RNA-only of 481; 1 of 33 joins two DNA components). §3b's N0 table is at a third tier, OPEN.
(full: archive/2026-11/seeded_family_definition.md:846)

#### Coverage form (defect M1), fixed the same day

`c` was `(qend-qstart) / min(qlen,tlen)` (exceeded 1.0 on 21/255 records, max 1.142). Now the numerator's axis follows
the denominator: `qlen ≤ tlen ? (qend-qstart)/qlen : (tend-tstart)/tlen` (bounded, symmetric). Cost on the 25-region
gorilla control panel: 1 region changes (HERC2 gains a true third copy, identity 0.9940), 0 edges lost, 2 gained,
single-copy controls 0/7. (full: archive/2026-11/seeded_family_definition.md:915)

### 0. What the definition must survive

Three forms of arbitrariness to close, each by a measured property: (1) annotation-dependence (seed choice),
(2) threshold-dependence (γ), (3) circularity (evaluation consuming the labels that produced the answer).
(full: archive/2026-11/seeded_family_definition.md:936)

### 1★. THE OBJECT, RESTATED — ONE OBJECT AT TWO LEVELS (2026-08-14)

> **A multi-copy gene family is a connected block of the graph whose nodes are genomic intervals and whose edges are
> contiguous, high-coverage homology computed on assembly sequence. RNA determines which intervals are nodes and how far
> they extend. RNA does not determine an edge.**

Restatement only; §1 stays normative. (full: archive/2026-11/seeded_family_definition.md:949)

#### 1★.1 Why this is one object and not two

RNA node bases come from the assembly, so DNA vs RNA is one relation over two node extents (S_g vs S_x). A contiguous
genomic window cut to the RNA node's length reproduces the DNA edge set (351 edges, symmetric difference 0, 91/91):
contiguity, not length, separates levels; the single-record requirement IS the contiguity requirement.
(full: archive/2026-11/seeded_family_definition.md:961)

#### 1★.2 What graph class a family actually is — measured, and it is NOT one class

`families_closure` panel (7 families, 80 nodes, CHM13, shipped tier): density 0.348-1.000 (median 0.864), λ 1-6; NPIP λ 5,
TBC1D3 2, MAGEA 6, GSTM 2 (complete), RABL2 1, APOBEC3 1, HERC2 1 (density 0.348). Retracts "families are complete
graphs" as the reason γ is inert; γ = 0.20 is still inert (margin 0.148); HERC2 would split at γ = 0.40. What ships is
the connected component; γ is a hairball floor load-bearing only blind (`ER_CC` 0.3000 below null 0.3408).
(full: archive/2026-11/seeded_family_definition.md:978)

#### 1★.3 The DNA↔RNA relation, measured on the same nodes

|E_dna| / |E_rna| / shared 526 / 481 / 448; RNA-only 33 (6.9%); 1 of 33 joins two DNA components (APOBEC3); partition
equality 6/7; DNA edges retained 448/491 = 0.9124. Restates "RNA-only edges = 0" as panel-specific. Numbers on the
post-2026-08-11 rule (NPIP RNA 339, not stored 346). (full: archive/2026-11/seeded_family_definition.md:1006)

#### 1★.4 ⚠ TWO CANDIDATE FRAMINGS TESTED AND REJECTED — record these, they look right

(a) "DNA quasi-clique, RNA components": REFUTED, inverted (RNA denser in 4 of 7 because RNA sheds nodes). (b) "RNA family
= k-core of DNA family": NOT ESTABLISHED; pooled AUC 0.7668 was a Simpson artefact; within-family sign test p = 0.8125.
Do not put it in the definition. (full: archive/2026-11/seeded_family_definition.md:1031)

#### 1★.5 ⭐ WHAT THE GRAPH THEORY DOES BUY: λ AS A CERTIFICATE, NOT A DEFINITION

SHIPPED 2026-08-14: every emitted family carries edge connectivity λ (Stoer–Wagner, `family_split::edge_connectivity`):
at λ ≥ 2 no single record's loss splits the family. λ = 1 set {RABL2, APOBEC3, HERC2} = every historically fragile
family. Not a membership criterion: a 2-copy family has λ = 1 necessarily (`cut_certified = false` is not a defect flag;
test `certificate_two_copy_family_is_always_lambda_one`). λ says nothing about biological reality, missing copies (missing)
or assignability (copies). (full: archive/2026-11/seeded_family_definition.md:1049)

#### 1★.6 What the restatement concedes — state these first

1. RNA cannot be shown to add edges in general (1 of 481); the joint object is a property (§P4c). 2. The node set is an
input (245/245 blind lost edges fail COVERAGE). 3. Reach bounded by divergence: 22/40 = 0.5500 [0.3983, 0.6929] on chr1
(Fisher p = 0.6090; §4a). 4. Families are not one graph class. (full: archive/2026-11/seeded_family_definition.md:1086)

### 1. Definition

(Normative design definition of 2026-08-09 for the families catalog; the shipped de novo default today is §0★.)
(full: archive/2026-11/seeded_family_definition.md:1099)

#### ⭐⭐ 1.0 THE OPERATING ASSUMPTION (stated 2026-08-12, `/home/juanfra/winloci_scratch/families_minann/FAMILIES_MINIMAL_ANNOTATION.md`)

> **families assumes the genome, a minimal annotation, and reads aligned to that genome.** "Minimal" is bounded on three
> channels: INTERVAL, SYMBOL, FAMILY. **families's task is to supply the copy relation, for paralogs the annotation never
> named.** It is not to discover loci ab initio.

- Granted: M1 coverage divides by the shorter sequence, so an edge needs ONE well-delineated endpoint (122/122; 4 exact
  nodes of 27 recover 79 of 80 pairs).
- CONCEDED permanently: the fully annotation-free claim (row families.13). Detection was fine (0/27 loci absent; chr1 capture
  120/162 = 0.7407); delineation bound (blind nodes median 5.97x too long; 245/245 lost edges fail COVERAGE; 152/152
  reproduced).
- Annotation requirement (chr1, 40 families): interval completeness gain present at c = 1.00, gone by c = 0.50, +0.0000
  at c ≤ 0.25 (knee in (0.50, 1.00], not located, OPEN); boundary error ±2 kb costs nothing, cliff at 5 kb (false-merge
  0.0806 → 0.5000, Fisher p = 2.7e-11). The rule is STARVED, not broken (pairs 277 → 58 → 8 → 2, fire rate 0.12-0.18).
- Does not buy: τ = 0.50 headline gain +0.1000 [+0.0000, +0.2250], P = 0.0635, NOT significant; surviving claim m ≥ 3
  stratum 5/22 vs 0/22; dispersed families 0/8 (rule never fired); below ~0.75 identity = all-singletons floor; chr1 not
  genome-wide; robustness to a WRONG annotation untested, OPEN. (full: archive/2026-11/seeded_family_definition.md:1101)

**The definition (rewritten 2026-08-09).** The edge rule has one operative constant, `c`. Fix a genome `G` and a tier `T`.

> **Node set.** `V` = loci proposed from the data alone (read-supported loci from `pass1_skeletons` → `assemble_gate`,
> or under `--from-genome` duplicated genomic loci). `V` depends on no seed and no annotation.
>
> **Substrate `S`** (a term of the definition, added 2026-08-13): `S_x(v)` exon-sum or `S_g(v)` genomic span.
> `E_r(S_x)` and `E_r(S_g)` are different relations (244 human reps: |E_x| = 696, |E_g| = 1575, shared 630, ARI 0.4702);
> numbers under different substrates never sit side by side.
>
> **Support relation.** `E_r` = pairs `{u,v}` for which **some single alignment record** between `S(u)` and `S(v)` at
> tier `T` covers at least `c` of the shorter. (Code also checks identity ≥ τ; it behaves as `cov ≥ c`.)
>
> **Family.** Blocks of the γ-quasi-clique refinement of the connected components of `(V, E_r)`; the blocks PARTITION
> `V` (`family_split.rs:477`, only splits).
>
> **Seed — a QUERY, not a term.** `F(s)` = the block containing `s`; `F(s') = F(s)` for every `s' ∈ F(s)`. P1 is a
> theorem about a partition.
>
> **Certificate — emitted, never decided (2026-08-14).** Each family is emitted as `(B, λ(B))`, edge connectivity on
> the emitted copies; `λ ≥ 2` = no single record's loss splits it. Never a membership term (2-copy families have λ = 1).

Emission ≠ definition: only blocks with ≥ `--min-copies` (default 2) distinct loci are written. `<out>.families.tsv`
carries `n_edges`, `density`, `lambda`, `cut_certified` (λ computed after `distinct_locus_reps`; multi-record pairs are
one edge; `NA`, never `0`, on paths without an `E_r` graph and under `--refine`).

| symbol | shipped | measured role |
|---|---|---|
| `c` | 0.50 of the SHORTER locus | OPERATIVE, the only one (plateau claim later REFUTED, see below) |
| `S` | families catalog `S_x` (`homology_genomic_span` OFF); `refine` `S_x ∪ S_g` (gated, family-local) | OPERATIVE; the axis on which the two call sites differ |
| `T` | `minimap2 -c -X --no-long-join -k11 -w5` | fixed input, now defined once |
| `τ` | 0.60 (`sensitive_identity`) | INERT on [0, 0.65] |
| `γ` | 0.20 (`RUSTLE_GENOME_GAMMA`) | INERT on seeded real families (0.148 below sparsest, HERC2 0.348); load-bearing blind |
| `β`, `d` | 5 kb, 10 kb | not in the shipped pipeline (seeded probe's node leg); operative where they exist |

#### Why each demoted constant is demoted (and what remains free)

- **τ = 0.60 INERT**: 634,502-record census min identity 0.6430 (0.6582 above the coverage floor); τ = 0 gives identical
  edge sets; first bite at 0.70; 99 adversarial pairs never below 0.6469. Divergence exits through coverage, not
  identity. Empirical, not a theorem (negative-scoring secondaries exist; every AS > 0 record has identity ≥ 0.6822).
- **γ = 0.20 INERT**: can only bind on |C| ≥ 3 below γ; β/d panel min density 0.4722 (panel-only; do not cross-quote
  with 0.348). Inert is not harmless: GOLGA8 blob (0.210) rejected, SPDYE+PMS2P (0.660) admitted. 0.20 ships (other docs
  said 0.40 / 0.30 / γ_core 0.13).
- **β, d NOT DEMOTED, operative node-construction choices**: β 0 → 30 kb gives 73 → 45 nodes (−38%), deletes read-
  supported paralogs (MAGEA1, GSTM3 ...); APOBEC3A is a cut vertex (1 of 35 cells). Not in the shipped definition; the
  shipped node leg's constants (RNA `pass1_min_reads = 2`, `min_terminal_support = 2`, `GATE_MIN_READS = 3`; DNA
  `min_identity = 0.90`, `min_block = 1,000 bp`, `max_locus_span = 3 Mb`) must be quoted with any node set. WITHDRAWN
  2026-08-11: blind purity numbers 0.136 / 0.237 not quotable.
- **c = 0.50 OPERATIVE**: sweep of 27 values on the 25-region gorilla panel + 15/15 paralog panel; pre-M1 byte-identical
  interval [0.50, 0.60]; below it families are invented (0.10: 7/7 single-copy controls emit), above it paralogs lost
  (0.65 GSTM). **CORRECTION 2026-08-11**: post-M1 the interval is [0.48, 0.60]; on 35 gene-tight windows the widest
  interval containing 0.50 is (0.4721, 0.5000], 0.50 on the upper boundary; row 1.7 records the plateau sweep as
  **REFUTED**. Defensible, not optimal (0.50 recall 6/15 with 1 false merge; 0.60 4/15 with 0). 0 of 1,383 cross-family
  edges at the operating point; absolute-bp floors refuted (5,000 / 2,000 / 500 bp per substrate). Scale-dependent (§1a).
  M1 coverage form fixed 2026-08-10 (+0.22 to +2.29 bite points, 1 region of 25 changes). Do not change `c`.
- **T** unified 2026-08-10 (`er_tier_flags_appear_as_a_literal_exactly_once_in_the_source`); panel minimum 0.4722 and
  the APOBEC3 RNA edge exist only under the panel invocation.
- Other code constants: panel node constructor `blocklen ≥ 1,000 bp`, `nmatch/blocklen ≥ 0.80`, 2 kb span floor;
  `RUSTLE_COVERAGE_SPLIT` default 0.0 (off). (full: archive/2026-11/seeded_family_definition.md:1244)

#### The seed: what changed, and what `--seed` now is

The old seeded `V(s)` FAILS strict seed-invariance on human NPIP (19 seeds → 4 distinct `F(s)`, 64 of 171 pairs agree,
37.4%); `V(s)` inherits the seed's length; the seed never acts through the edge rule (contribution 0); seeding from
single-copy SDHA yields a false 14-copy family. Hence `V` is seed-free and P1 is a theorem. `--seed <chrom:start-end>`
on `gw_family_catalog` is a **projection over the emitted catalog** (byte-identical run plus `<out>.seed.tsv`; reports
the block by max overlap; `ABSTAIN_NO_OVERLAP`; use `--min-copies 1` to separate singleton from no locus;
`src/rustle/vg_family/seed_projection.rs`, `tests/gw_family_catalog_seed_projection.rs`). RABL2 demo: two seeds on
different paralogs return the identical 5-member component. Withdrawn: the `bench/crossspecies` seeded probe computes
the same object (MAGEA4 1 vs 9; GSTM3 0 vs 4; HERC2 164 vs 2). asm20 tier retired 2026-08-07 (`RUSTLE_ER_SENSITIVE_ONLY`
default true; 0 unique edges on genomic, 1 on spliced). One definition since 2026-08-09: `refine_families_exon_sum` is
OPT-IN (`--refine`) on the homology catalog, default only for `--window-catalog` / `--cross-chrom`; flip cost zero at
shipped defaults (0 of 50 files), conditional on defaults. Annotation supplies `s` only.
(full: archive/2026-11/seeded_family_definition.md:1446)

#### 1a. ⚠⚠ `c` IS SCALE-DEPENDENT — the edge SUBSTRATE is a free parameter of the definition

- **§1.1 What the binary emits (O-2, 2026-08-13)**: families catalog `homology_edges_all_reps_pooled` = `S_x` exon-sum,
  global swap (`homology_genomic_span` OFF); `refine_families_exon_sum` (`copy_assign`, conflict catalogs) = `S_x ∪ S_g`,
  gated family-local addition only for copysets the exon-sum core leaves disconnected. The shipped families `E_r` is the
  exon-sum ("RNA") relation. Genomic span stays OFF on unresolved sign (recall 0.1490 → 0.1780; precision 0.8501 →
  0.9876 not robust: 40.7% up / 39.4% down). Union fires only on co-location windows (`--cross-chrom` 288 edges added,
  11/26 partitions moved) and lands on the DNA-only partition (0/26 differ). Load-bearing case: gorilla SHARP `CAFAM0`
  (exon-sum coverage 0.0480 → 0 edges; genomic 1.0000 → 1 edge; 339 reads). Identity never fails; coverage is the only
  failure mode. `E_r` not invariant to node naming (8 of 260 = 3.1%).
- `c = 0.50 of min` is a completeness filter, not scale-invariant. 61-node human panel, pair-bite (SHIPPED, M1-fixed):
  genomic span 8.52%, pooled exons 28.83%, single rep transcript 31.33% (PANEL 4.47% / 7.57% / 34.36%); 0 cross-family
  edges everywhere. Median 0.50·min demand 6,338 / 3,548 / 876 bp. 28.31% vs 5.71% were the two tiers; quotable gap
  3.81x. Second 59-node panel M1: pooled exons 7.62% → 26.62% (3.49x, not 4.66x); quote levels, not ratios; "panel
  series not monotone" withdrawn.
- It is the LENGTH, not the splicing (truncated genomic bites harder, 61.70%). A coverage fix reaches at most 56% (81 of
  144 lost edges die on coverage, 63 have no record). Headroom 0.30 (genomic) vs 0.10 (rep). Only pair-level bite may be
  quoted. 5 of 7 families change partition with substrate.
- Recordable: `RUSTLE_ER_EDGE_DUMP=<prefix>` → `params.tsv` (`substrate_median_len_bp`,
  `coverage_floor_median_bp_demand`, `coverage_form`, derived `mm_args_sensitive`). MAGEA example: 875 vs 2,017 bp
  (2.31x) from the flag alone. (full: archive/2026-11/seeded_family_definition.md:1541)

##### Why this is documented rather than changed

- Genomic span as default: residual moves into locus boundaries (10 of 56 RNA loci span > 1 DNA copy), mixed gorilla
  result (HERC2 gain, GSTM loses 2, MAGEA fragments), ~450x cost. Not shipped.
- Absolute aligned-base floor: **REFUTED, do not re-propose** (safe N 5,000 / 2,000 / 500 bp, 10x spread).
- Union-of-records coverage `RUSTLE_ER_SUM_COVERAGE=1`: **REMOVED FROM THE CODE 2026-09-24** (r1097; ≥ 90% band
  0.903 → 0.806); recover from tag `notebook-2026-09-24`.
- Documenting first removed an undeclared free parameter without changing any number (D1 closed 2026-08-09).
(full: archive/2026-11/seeded_family_definition.md:1725)

### 2. Properties

(full: archive/2026-11/seeded_family_definition.md:1773)

#### P1 — Seed-invariance (the anti-arbitrariness property)

> **Claim.** For all `s' ∈ F(s)`, `F(s') = F(s)`.

Since the §1 rewrite P1 is a THEOREM about the partition of a seed-free `V`. The panel below measures the retired
seeded probe (tier not applicable: seed→genome pass only). Seeded probe: **HOLDS ON MEMBERSHIP; boundaries are not
invariant**: 19/19 NPIP seeds recover all 19 genes and the identical gene set; |F(s)| 26 or 27; interval Jaccard median
0.963, min 0.256 (NPIPB8, shortest seed, boundary effect). Membership is seed-invariant; locus extent inherits the
seed's extent. (full: archive/2026-11/seeded_family_definition.md:1775)

#### P2 — γ-independence

> **Claim.** If `F(s)` has induced density `d`, then `F(s)` is a γ-quasi-clique for every `γ ≤ d`.

Shipped tier 2026-08-11: human NPIP 27 nodes, 351 edges, d 1.000 (5.00x margin at γ 0.20; complete graph, so vacuous);
gorilla NPIP 25 nodes, 260 edges, d 0.867 (4.33x), one edge lost to a 0.0011 coverage near-miss (0.4989). Node sets are
tier-invariant by construction. (full: archive/2026-11/seeded_family_definition.md:1827)

##### Recomputed 2026-08-10 at BOTH tiers, on the §1a 61-node panel (`families_fix_copies_audit/fix/s1a/`)

Genomic span: shipped d NPIP 0.926, MAGEA 0.939, HERC2 0.700 (min margin at γ 0.20 3.50x); partition differs by tier on
APOBEC3 and GSTM. Rep transcript: NPIP 0.569 (comps 24,1,1; γ 0.40 margin 1.42x shipped vs 1.09x panel), HERC2 no
family. (full: archive/2026-11/seeded_family_definition.md:1870)

##### The component-density DISTRIBUTION, both tiers, three substrates (2026-08-11, `dens_both.py`)

20 family x substrate cells (`families_closure`, human): **γ = 0.20 inert under both tiers and both coverage forms in all 20
cells.** γ = 0.40 binds on one component per tier, not the same one (PANEL HERC2 genomic d 0.3485; SHIPPED HERC2
pooled exons 0.3333 M1): a γ = 0.40 verdict is not tier-portable. Tier changes partition on 4 of 20 cells.
(full: archive/2026-11/seeded_family_definition.md:1898)

##### P2 on families OTHER than NPIP, at the shipped tier (2026-08-11, `multifamily_p1p4.py`)

Shipped d: PCDHB 0.6684, TUBA 1.0000, TBC1D3 0.6511, GOLGA 0.6106 (panel 0.3078: second γ = 0.40 flip, opposite
direction; edge Jaccard 0.4831); NBPF OPEN (do not fill from panel archive). TBC1D3/GOLGA node counts inflated by a
seed-set `startswith` defect (TBC1D30/31/32, antisense records), not a definition failure. Conclusions: γ 0.20 margin
≥ 2.84x everywhere; γ 0.40 margins tier-dependent; tier changes partition on 2 of 7 families.
(full: archive/2026-11/seeded_family_definition.md:1939)

#### P3 — Non-circular recovery

> **Claim.** Paralogs recovered were not supplied.

Tier-invariant by construction. Human: 1 seed in, 19/19 annotated NPIP genes out, one component of 27 (8 loci overlap no
NPIP gene). Gorilla: the annotation names exactly one NPIP gene; 25 loci (36 of 37 overlapping symbols are `LOC…`);
validated against human annotation: 23/25 loci with a qualifying edge (median identity 0.956), all 19 human NPIP genes
hit. (full: archive/2026-11/seeded_family_definition.md:1985)

#### P4 — Substrate convergence

> **Claim.** `F(s)` computed from the genomic substrate and from the RNA substrate agree.

Probe→genome pass (tier n/a), human: RefSeq NPIPB11 transcript 9/19 genes, 21 loci; IsoSeq read-supported exons 19/19,
27 loci; genomic span 19/19, 27 loci. RNA and the T2T genome converge; annotation is the outlier.
(full: archive/2026-11/seeded_family_definition.md:2004)

#### P4b — DNA graph vs spliced-RNA graph, same node set

Original table (RNA 338/351, Jaccard 0.963, 0 RNA-only) was PANEL tier with coverage aggregated over records, NOT the
shipped rule (relabelled 2026-08-10). (full: archive/2026-11/seeded_family_definition.md:2025)

##### The 27-node set AT THE SHIPPED TIER + SHIPPED single-record rule (2026-08-11) — this row is now CLOSED

DNA 351, RNA 260, shared 260, DNA-only 91, RNA-only 0, Jaccard 0.741; one component either way. 91/91 DNA-only are
coverage misses at identity 0.9709-1.0000 (max coverage 0.4989). Quote 0.741, not 0.963. Containment is not panel-
robust (80-node `families_closure`: 33 RNA-only of 481); quote "only 1 of 33 joins two DNA components" (§1★.3). Diagnostic
defect fixed: earlier "no alignment record at all" lines from `graph_vs_graph_report.py` are void.
(full: archive/2026-11/seeded_family_definition.md:2054)

##### The same comparison at the SHIPPED tier + SHIPPED single-record rule (2026-08-10)

61-node panel totals: DNA 408, RNA 263, shared 250, DNA-only 158, RNA-only 13 (NPIP 7, MAGEA 4), Jaccard 0.594,
partition same 3/7. A qualification of P4b ("zero RNA-only under every rule tested" applied only to 2026-08 rules).
Aggregated coverage adds DNA edges about as fast as RNA edges at the shipped tier.
(full: archive/2026-11/seeded_family_definition.md:2091)

#### P4c — IS THE DNA/RNA JOINT OBJECT DEFINITIONAL? **NO — IT IS A PROPERTY** (closed 2026-08-13)

Verdict `/home/juanfra/winloci_scratch/families_joint/FAMILIES_JOINT_VERDICT.md`; tested definition in
`docs/families_investigations.md#the-joint-dna-rna-family-definition-retracted` (§9). **Report the DNA/RNA relation as a
PROPERTY of this definition, never as a clause of it.** Joint partition = DNA-only on 0 of 5 disagreement families
(an entailment, re-quoted by O-2: under the shipped gated-union rule 2/5 and 2/7 at rep-transcript substrate); κ label
Fisher p = 0.40 (n = 6 cannot reach 0.05); RNA-only nodes 24 → 8 of 362 Soto paralogs at the shipped tier (quote 8;
predicted direction of the tier correction REFUTED: DNA 351 → 349). Ceiling 13 of 362 (3.6%), all 13 with a DNA
paralog at 1 − de ≥ 0.9703: "loci RNA sees and DNA cannot" is EMPTY. RETRACTED, do not quote: the 2026-07-25 "DNA 90.3% /
RNA 84.5% / union 97%" (banned `nmatch/blocklen` metric). RNA column of the re-derivation is INHERITED. 27-node
redundancy null has power zero (complete graph); on 61-node NPIP RNA's losses are not random (p ≈ 2 × 10⁻⁴; NPIPB5 RNA
degree 0/25). The 91 lost edges are about CONTIGUITY: a contiguous genomic window of the RNA node's length recovers
91/91 (symdiff 0). An `E_r` edge needs at least ONE endpoint contiguous over the shared region.
Spec defect: the binary uses three substrates (refine `E_x ∪ E_g` additive tier default ON; catalog genomic span
default OFF); O-4 kept both defaults (catalog flip rejected on unresolved sign; contamination sign flips with truth).
O-3 fixed the certificate (`core_substrate`, `additive_genomic_tier`, refine DATA rows incl. `n_edges_genomic_tier_added`;
row X.2 re-quoted: diff is one line). `families ⊥ copies` is false at the node on the default catalog path
(`distinct_locus_reps` uses `reads_distinguish` and `conflict.min_reads`); `E_r` itself is clean.
(full: archive/2026-11/seeded_family_definition.md:2119)

#### ⭐ RESOLVED 2026-08-13 — SCOPED, MEASURED AND MONITORED, NOT REMOVED

families decides membership by **SEQUENCE alone, EXCEPT** for a co-located same-strand pair of reps the junction-asymmetry
rule did not settle (true K = 0 case, junction-less overlapping reps), where the unique-mapper count decides. Not removed
(re-introduces known over-merges); not to be "fixed" by intron-chain comparison (isoforms). Measured inert
(`RUSTLE_LOCUS_AUDIT=1`): read leg decided 0 of 15 / 0 of 94 pairs, 0 firings on chr1. Monitored by an unconditional
`[families-perp-copies] WARNING` line. Guard `homology_catalog_never_touches_the_conflict_graph` now derived from imports,
transitive, `DISCLOSED_EC_USES` ledger (adding to it is a thesis edit). "The RNA graph" is not one object (rep transcript
263 vs pooled exons 316 edges; 4 of 7 partitions differ); only "intersection damages HERC2" survives both. Joint object:
necessary to state missing, inert for copies (K ± 1 moves 0 of 7,691 reads). What to adopt is a SUBSTRATE decision (+176 true /
+13 false edges at id ≥ 0.90, precision 0.908 → 0.916 on 540 reps). Do not quote RNA density 0.547 / 0.698.
(full: archive/2026-11/seeded_family_definition.md:2288)

#### Variation graph: RETRACTED (2026-08-08)

The "single ~16.1 kb minigraph path" was the reference echoed back (`inserted 0 events`); the path/sub-path account of
`E_RNA ⊂ E_DNA` is withdrawn. The cassette result stands on the pairwise block analysis. Intron bubbles need a
base-level `vg construct`. (full: archive/2026-11/seeded_family_definition.md:2363)

#### On lowering the identity floor below 0.80

The sensitive tier is already 0.60. Within-family density sweeps (0.80 → 0.698 ... 0.50 → 0.997) cannot justify a lower
global floor (tautology: no negatives); genome-wide id 0.70 gave one 776-copy hairball.
(full: archive/2026-11/seeded_family_definition.md:2381)

#### None of P1–P4 uses read conflict — on purpose

> **`E_c` is a held-out test of `E_r`, not a term in it.**

Dense `E_c` inside a family confirms; dense `E_c` between families warns of a split (NBPF–NOTCH2NL, NPIP–SULT1A).
Feeding `E_c` into `E_r` would be training on the test set (families ⟂ copies as measurement discipline).
(full: archive/2026-11/seeded_family_definition.md:2392)

### 3. The certificate (and why it is not the definition)

`E_c`, the read-conflict relation (pairs of loci a read cannot be placed between), is reported **alongside** the
family, never inside it.

> ⚠ **`E_c` must never enter `E_r`.** families (identify, support) and copies (assign, ambiguity) are independent by
> construction; using read conflict to build families destroys the K=0 argument.

Its honest form is **abstention**. Human NPIP, 21,775 reads: 64.6% on > 1 NPIP gene, all 171/171 gene pairs linked.
Specificity on `human_testis.t2t.bam` (10 families, 135 genes, 1,312 within-family pairs):

| shared-read threshold | within-family linked | between-family linked | enrichment |
|---|---|---|---|
| ≥1 | 72.2% | 1.1% | **67×** |
| ≥3 | 69.6% | 0.4% | **179×** |
| ≥10 | 63.2% | 0.2% | **326×** |

Per family at ≥ 3: NPIP 171/171 (replicated in A119b and testis), NBPF 91/91, PCDHB 80%, TBC1D3 42%. Every
between-family link is a known co-duplication (NBPF–NOTCH2NL, NPIP–SULT1A). Within-family coverage is a lower bound
set by expression. (full: archive/2026-11/seeded_family_definition.md:2410)

#### Certificate claims C1–C3 (properties of the EVIDENCE, not of the definition)

- **C1 completeness**: fraction of paralog pairs linked by a shared read (NPIP 171/171); a lower bound, never a failure
  claim alone.
- **C2 specificity**: within-family linkage must exceed between-family by a margin that grows with the threshold (67x /
  179x / 326x).
- **C3 abstention semantics**: a link records that the aligner could not separate two loci; an abstention, not a merge
  instruction. (full: archive/2026-11/seeded_family_definition.md:2457)

### 3a. THE THREE USES OF MULTIMAPPING — keep them apart

| # | use | object | side | role |
|---|---|---|---|---|
| **N0** | **presence**, `sec_frac(locus)` | per-locus **scalar** | **families** | proposes candidate NODES |
| **C** | **conflict**, shared reads between loci | pairwise **relation** on a built family | held out | certifies the family |
| **K** | **copy number**, χ(H) of the conflict graph | pairwise relation, then a colouring | **copies** | lower-bounds the number of copies |

> **The one-line rule: a scalar over loci may build the graph; a relation between loci may only test it.**

K (`max(n_loci, χ(H)) ≤ true copy number`) and N0 are never one quantity. (full: archive/2026-11/seeded_family_definition.md:2471)

### 3b. N0 — Multimapper PRESENCE as a node signal (OFFICIAL STAGE)

Promoted to a named stage 2026-08-07: the only annotation-free node signal measured to work. Purity 0.136 / 0.237
WITHDRAWN 2026-08-11.

> **`sec_frac(locus)` = secondary records / (primary + secondary) records overlapping the locus.**

Stage contract: INPUT an aligned read set (no annotation, seed, catalog); OUTPUT ranked candidate intervals (candidates,
not loci; `E_r` filters next); GUARANTEE nothing pairwise is emitted. (full: archive/2026-11/seeded_family_definition.md:2492)

#### ⭐⭐⭐ 3b-0. THE BLIND / SEED-FREE ROUTE, MEASURED END TO END (2026-08-12) — read this before the N0 table below

Human, `A119b.t2t.bam`, shipped tier; verdict `/home/juanfra/winloci_scratch/families_blind/FAMILIES_BLIND_VERDICT.md`.
**Status: OPEN, with a measured ceiling and a named mechanism.**

> **Without a seed the method still FINDS the loci but cannot DELINEATE them, and the failure goes through exactly one
> clause of `E_r`.**

- Finding: 0/27 loci absent (one gene family; no TBC1D3: the "NPIP + TBC1D3" scope line is withdrawn); genome-wide
  38,130 nodes; chr1 gene_capture 120/162 = 0.7407. Delineation: median 5.97x too long, 14/27 FUSED.
- Mechanism: 6/251 seeded edges survive; 245/245 losses = identity passes, coverage < 0.50 (third substrate with that
  signature). TRIM 250/251 is an oracle ceiling; FILL is a tautology check.
- chr1 score (scope achieved chr1 only; shipped `-k 11` tier is NOT SCOPE-INVARIANT, `mid_occ` from the whole index):
  SEEDED 22/40 = 0.5500 (m ≥ 3: 5/22); BLIND ER_QC 18/40 = 0.4500 (m ≥ 3: 1/22, ARI 0.0467); BLIND ER_CC 12/40 = 0.3000
  below its null 0.3408; singletons 17/40. γ = 0.20 binds blind (contamination 0.7473 → 0.0976), inert seeded.
- Tried and failed: read-through filter REFUTED (0 of 6,824 links removed; read min-cut median 12, max 273); mis-chain
  gate does not clear null (p = 0.1534); depth split 178/251 NOT QUOTABLE (constant picked against truth; random-cut
  control 152/251; nulls must be size-matched).
- Works: junction-chain split (no new constant, `MIN_READS = 3`) 119/251 = 0.4741, p = 0.0011, FUSED 14/27 → 0/27,
  extent 5.97x → 1.89x. Oracle ladder: perfect split 29/251 (fails null), boundary only 170/251: **SPLITTING IS NOT THE
  LEVER; THE BOUNDARY IS, to about ±1 kb.** One well-delineated endpoint suffices (79 of 80 pairs).
- Exposures 1-10: panel truth is the seeded pipeline's own output (concordance, not accuracy); scope windows truncate
  reads (14.68%); blind survival significantly BELOW chance (p(≥ 6) = 0.9644); denominator conditioned on output; no
  precision term; chr1 clustering caveat (later withdrawn by §4a.1); min()-coverage forgives fragmentation REFUTED but
  survival non-monotone in extent; "27 loci in one component" useless (39 nodes); human only; 0.136 / 0.237 stay withdrawn.
- To close: K-ladder chr1..chr3 all-vs-all (~1.2 h + ~2.5 h); re-score panel against GFF; a seed-free BOUNDARY rule.
  Will not close it: node filters, read-dropping filters, `c` sweeps. (full: archive/2026-11/seeded_family_definition.md:2502)

#### N0 measured, seed-free and annotation-free (5 chromosomes, fixed parameters)

**Third tier, human, OPEN**: scripts ran `-x asm20 -k11 -w5 -c --eqx -N 200 -p 0.02` with `nmatch/blocklen ≥ 0.60`.
Scripts fixed 2026-08-11 (`rustlib.py`, `*.er.paf`, `*.partition.tsv`); table superseded, not refreshed (cells are
oracle-selected `max(comps)`). On byte-identical `sec_frac` node sets the aligner moves ~13x more edges than the metric
(+446 / −129), partition changes on 6/6 chromosomes; all 129 tier-lost edges lost on COVERAGE. Panel-tier table: purity
0.279 (GOLGA8) to 0.857 (GOLGA6L); SPDYE 15/17 at 0.833; NPIP 18/19 at 0.556; families come out as components (chr16
157 candidates → 78 components). (full: archive/2026-11/seeded_family_definition.md:2664)

#### N0's two failure modes — one fixable, one not

(1) Fixed candidate budget (engineering): chr2 got 97 candidates, ID_65 0/7 despite `sec_frac` 0.84-0.93; scale N to
duplicated content. (2) Co-duplicated families, not fixable by a threshold: chr7 SPDYE + PMS2P merged at density 0.660;
chr15 GOLGA8 blob at 0.210 rejected.

> ⟹ **N0 solves node DISCOVERY, not family SEPARATION.**

(full: archive/2026-11/seeded_family_definition.md:2732)

#### What N0 does not do

Does not replace the seed (purity 0.56 seed-free vs 1.000 seeded on NPIP); does not measure copy number (K, copies); does
not define edges, and must never. (full: archive/2026-11/seeded_family_definition.md:2750)

### 3c. Multimapper PRESENCE — supporting measurements

`sec_frac` is a per-locus scalar ("is this locus duplicated"), a node question. chr16 A119b, 81 loci: duplicated median
0.94 (n 24), single-copy 0.05 (n 57); AUC plateau 0.94-0.98 over 11 of 15 labellings (0.9786 peak post hoc; the plateau is
the claim). SULT1A1 lowest positive (0.417) and no DNA paralog. Evidence for node selection, not a node builder; no cut
proposed. Multimapper WIDTH does not work (adjacent copies identical footprints; do not retry). MAPQ=0 is the wrong
proxy (evidence is in secondary records; minimap2 emits no NH tag). (full: archive/2026-11/seeded_family_definition.md:2756)

### 4. Known exposures (state these first, do not wait to be asked)

- PDXDC1 is a genuine false positive; human precision 19/27 = 0.70 to 25/27 = 0.93.
- Gorilla returns 25 NPIP loci vs published ~17. Unresolved.
- **Node extent, not homology, is the recurring failure** (coverage only; gorilla 207 kb tandem merge).
- Two-definition defect survives in `rustle copy-assign --homology-primary` (refine runs unconditionally); not measured.
- `c` scale-dependent, substrate a free parameter (§1a; 6,338 vs 876 bp); unchanged by M1. M1 denominator defect CLOSED
  2026-08-10.
- τ and γ cannot bind; β/d are node constants (§1).
- `T` two invocations CLOSED 2026-08-10 (B1); backlog cleared 2026-08-11 (P2, P4b recomputed); §3b N0 table still third
  tier, OPEN.
- **Over-merge mode still UNTESTED (D4)**; next panel must be paralog pairs.
(full: archive/2026-11/seeded_family_definition.md:2800)

### 4a. ⭐⭐⭐ REACH — THE BOUND, AND WHAT SETS IT (2026-08-14)

Verdict `/home/juanfra/winloci_scratch/families_dispersed/FAMILIES_DISPERSED_VERDICT.md`; human CHM13 chr1, RefSeq, shipped tier;
denominators W = 73 / WC = 460 / X = 12,508 fixed before any method.
- **THE BOUND**: families recovers **22 of 40 = 0.5500 [0.3983, 0.6929]** chr1 multi-copy families; chr1 representative by
  composition (16/40 vs 157/432, Fisher p = 0.6090).
- **Set by DIVERGENCE, not dispersal**: median protein identity ≥ 0.50 → 9/14 edge-bearing; below → 1/26. At matched
  divergence the coordinate stratum has no effect (p = 0.3714).
- Failure: dispersed families fire 0/73 [0.0000, 0.0500]; not aligner tuning (seed census 3/73 vs clustered 207/460;
  57/73 never get a record at any of 20 settings); aligned pairs span 126-312 bp, max coverage 0.0856. Homology exists
  (protein SW 70/73 at E < 1e-3; median protein identity 0.2809).
- Thesis sentence: families reaches recently duplicated families (~55%), not anciently duplicated ones (1 of 26 below 0.50
  protein identity; 0 of 73 dispersed pairs); boundary set by divergence, not moveable by any nucleotide aligner.
(full: archive/2026-11/seeded_family_definition.md:2851)

#### 4a.1 What is WITHDRAWN or RESTATED by this pass (retractions travel together)

1. WITHDRAWN: "chr1 80.0% clustered vs 36.3%" (two different rules; matched 40.0% vs 36.3%, p = 0.6090); delete the
   "0.4500 biased upward" caveat. 2. RESTATE "0 of 8 dispersed" as "1 of 24 genome-wide-dispersed" (clustered 9/16 vs
   dispersed 1/24, p = 0.000333; makes families look worse, publish with 1). 3. "dispersed" → "anciently diverged" (window
   sweep 14 → 0). 4. No effective identity floor: 71 of 73 pairs produce no record. 5. Identity never the failure mode
   (seventh substrate); protein identity anti-informative (cross 0.3111 > within 0.2809). 6. Coarse truth key over-merges
   this stratum (fine dispersed denominator 27). 7. `div_strata` medians are genome-wide. (full: archive/2026-11/seeded_family_definition.md:2915)

#### 4a.2 The three routes that were tried, and why the definition does not change

- **More sensitive nucleotide engine: DEAD.** Best `S09_k7w1_max` 14/73 with 1,172 cross-family, recovery 0.6500 →
  0.2500; `N_splice_k9w3` 48/73 with 40.7% of all cross pairs. Every gain is a gap-spanning artefact (M1′ takes W to 0).
- **Protein: DIAGNOSTIC, not definition.** 34/73 with 634 cross-family (95.6% OR↔OR), largest component 39 > 20, P3
  FAILS; hand-deleting OR↔OR may NOT re-score P3; coding-only; 29/73 domain-level; tautology exposure.
- **Shared coding-intron position + phase: clears all four bars but DEFERRED.** 5/73, ΔX_new 0, recovery 0.5500 →
  0.6250, dispersed-only ablation +0.0250; deferred (unswept representative policy fails P1; needs retained introns;
  annotation-dependent). Its +0.1000 gain WITHDRAWN. (full: archive/2026-11/seeded_family_definition.md:2954)

#### 4a.3 Limits of §4a, before being asked

n = 8 families / 73 pairs (family instrument nearly powerless); no orthogonal truth (RefSeq description strings);
superfamilies, not duplication classes; human chr1 + RefSeq only; divergence explanation partly circular (non-circular
form p = 0.3714); chr1 divergence representativeness OPEN; "no nucleotide engine" bounded to this seed shape and 20
settings. (full: archive/2026-11/seeded_family_definition.md:3004)

### 5. Three false-positive filters that were tried and failed

1. Expected-copy-number prior per species: premise false, and an oracle.
2. Seeding with the mRNA instead of the genomic span: human recall 19/19 → 9/19.
3. Coding fraction as a per-locus certificate: runs backwards (annotated NPIP median 0.080 vs 0.443); "no coding
   sequence = flank" withdrawn. (full: archive/2026-11/seeded_family_definition.md:3022)

---

> **Moved documents (wave 4, 2026-09-23).** Files this document cites that were pruned from the working tree — `docs/families_investigations.md`, `docs/OBJECTIVES_AND_VERIFICATION.md`, `docs/missing_missing_copy_evidence.md`, `docs/NUMBERS.md`, `docs/ONE_METHOD.md`, `docs/METHOD_PSEUDOCODE.md`, `docs/OPEN_ITEMS_2026-09-09.md`, `docs/superpowers/` — are at git tag `notebook-2026-09-23` (`git checkout notebook-2026-09-23 -- <path>`) and in `~/Desktop/Rustle_attic/2026-09-23/` (see its `MANIFEST.tsv`). The citations above are provenance and were left as written.

---

<!-- chapter 3: formerly docs/PROTEIN_AND_RNA_FAMILIES.md -->

## Protein and RNA: the reading frame of a copy, a protein per transcript, and the two family rules compared

### Current state
(2026-12-05) Closed for now; nothing here is a default. One session, 2026-12-04 to 12-05, four register rows
(2117, 2120, 2123, 2125) and three descriptions. What stands:
- **Continuity works as bookkeeping.** `rustle transcript-proteins` (driver stage `proteins`, opt-in) writes the
  coding region of every transcript as CDS lines under its own id, the protein under the same id, and
  `frame_source` (annotated / sibling / open_frame / none). About a minute per species.
- **It is not a label and not a family rule.** An open frame does not separate coding copies from pseudogenes
  (row 2120); a full-length protein per protein-supported copy is not delivered for a long gene (row 2123).
- **The protein family rule and the RNA family rule differ in what they can see, not only in age** (wording of
  2026-12-07, last section): the protein rule finds coding relatives of every age, the RNA rule recent copies, coding or
  not. Families that only one rule finds do differ by age
  (row 2125): pairs joined only by the protein rule do not align as DNA (0.911); RNA families the protein rule
  cannot see are copies without a coding gene (0.89 of their protein-less loci). Numbers of section 3 are those on the
  fixed units (row 2201, 2026-12-07); the pre-fix ones are in the SUPERSEDED sections of the two PREREG documents.
- Page: artifact "Protein rule or RNA rule", https://claude.ai/artifact/BKjWGN4jc7ua5Gzue1sLsW
  (private to the user; source `bench/pan_graph/protein_rna_page.html`).

### The question
A reviewer doubted that most groups find multi-copy families with proteins and asked how CAT works; the user then
asked whether proteins could be one more layer of Rustle, proposed a codon graph with the 64 x 21 translation
matrix, asked for an easy continuity between RNA and protein, and last for a page that argues the RNA-based
definition from numbers. The earlier protein layers stay closed: rows 1589, 1590 (protein edges), 1480 (protein
merge), miniprot paralog recovery, 1442 (CDS seeds).

### What others do (checked 2026-12-04; CAT README, Yoo 2025 Supplementary Note VIII pp. 65-70, Makova 2024 Methods)
- CAT places genes by DNA: transMap through the Cactus alignment, a paralog filter on alignment score, Liftoff for
  genes placed in another neighbourhood. Protein is optional inside CAT (exonerate hints, a miniprot mode). The
  T2T ape run: `--augustus --augustus-pb --liftoff --miniprot`, projecting GENCODEv35 from CHM13.
- The multi-copy FAMILIES of the same papers are defined on protein: all-against-all blastp of the longest
  protein per gene, 50 % identity (Makova: over 35 % of the length), transitive closure.
- Not checked: the CAT source of the Liftoff and miniprot modes; the Nature main-text Methods.

### Tools (all in the repository)
| file | does | needs |
|---|---|---|
| `bench/pan_graph/codon_graph.py` | reading frame of each paralog of a family graph in the frame of its nearest coding paralog; classes through T; `--pairwise` takes the shared positions from minimap2 locus against locus; `score TAG` pools one species | a graph of `family_splicing.py`, `copy_age.py` output |
| `rustle transcript-proteins` | CDS lines + protein + `frame_source` per transcript | gffread; with an annotation orfanage, miniprot |
| `tools/rustle_pipeline.sh proteins` | the same as a driver stage -> `PREFIX.proteins.{gtf,faa,tsv}` | `--bam --fasta --gff`, `PREFIX.fam.clusters.tsv` |
| `bench/pan_graph/yoo_proteins.py` | best protein per copy of Yoo Table VIII.38 | the tool's output for PTR, PPA, GGO |
| `rustle protein-families` | Yoo's rule on our proteins, against the RNA families | blastp, or nothing with `PF_ALIGN=sw` |
| `bench/pan_graph/rule_ages.py` (removed 2026-12-14, nothing in the pipeline reached it; recover with `git checkout python-2026-12-14 -- bench/pan_graph/rule_ages.py`) | DNA identity of paralog pairs by group | minimap2, pysam |

ORFanage 1.2.0 is not in `pixi.toml`: `pixi global install -c conda-forge -c bioconda orfanage` puts it in
`~/.pixi/bin`. blastp is in the `bench` environment, miniprot and gffread in `default`, minimap2 in `graph`.
pysam is in `default` only: put `default/bin` FIRST on PATH (the first job of row 2125 died on this).

```
export PATH=$HOME/.pixi/bin:$HOME/Rustle/.pixi/envs/default/bin:$HOME/Rustle/.pixi/envs/bench/bin:$PATH
rustle transcript-proteins --gtf RUN.gtf --clusters RUN.fam.clusters.tsv --genome G.fa \
        --annotation ANNOT.gff3[.gz] --out OUT --threads 72            # OUT.gtf OUT.faa OUT.tsv
rustle protein-families OUT PF 72                            # PF.{all,no_open}.tsv PF.units.tsv PF.blastp.tsv
python3 bench/pan_graph/rule_ages.py OUT PF.no_open.tsv G.fa ANNOT.gff3[.gz] AGES 72     # AGES.pairs.tsv (script removed, see the table)
```
`frame_source`, first that applies: `annotated` = ORFanage carries the CDS of an overlapping annotated gene;
`sibling` (family transcripts only) = miniprot `-S` of the family's annotated proteins on the transcript, first
ATG to the stop of the stop-to-stop window that holds most of the hit; `open_frame` = longest ATG-to-stop of at
least 100 aa; `none`. A transcript is in a family when it overlaps a locus of the clusters table by half of the
shorter of the two.

### Results in order

#### 1. Reading frame on the family graph (step 0, then rows 2117 and 2120)
Step 0, seven families of row 2087 (seen, the rule was set on them): coding copies 178 intact / 21 broken,
pseudogenes 6 / 28, Gnomon "low quality protein" 14 / 33. Three corrections made while looking: the reference is
the nearest other coding paralog, not one human frame; bases out of phase, not the count of frameshift events;
half a base charged for an indel inside an exon (a tandem repeat folded by the graph gave a false insertion).

**Row 2117** (`PREREG_codon_frame_2026-12-04.md`; unseen GOLGA8, GOLGA6L, NPIP): FAILS as not runnable. The
graphs were built (25 / 38 / 48 min), the frame step finished for none in the remaining time. The graph folds the
repeats: most visits of one node by one path, median / maximum: NPIP 222 / 4,524, GOLGA6L 305 / 1,716, GOLGA8
135 / 360, against TBC1D3 36 / 104. I had predicted an accuracy failure, not a cost failure.

**Row 2120** (`PREREG_codon_pairwise_2026-12-04.md`; `--pairwise`, same claims, 67 s). Human paralogs, RefSeq label:
| claim | bar | result | | predicted |
|---|---|---|---|---|
| H1 coding copies intact | >= 0.80 | 37 of 52 = 0.71 | FAILS | fails: right |
| H2 pseudogenes broken | >= 0.70 | 6 of 14 = 0.43 | FAILS | holds: wrong |
| H3 not comparable | <= 0.20 | 2 of 68 | holds | holds: right |
NPIP carries H1 (9 intact / 10 broken). Eight curated pseudogenes keep the full frame of their nearest coding
copy open (GOLGA6FP, GOLGA8CP / DP / EP, PKD1P1, PKD1P3-NPIPA1, PKD1P4-NPIPA8, PKD1P5-LOC105376752). On the seven
seen families the pairwise mode gives the graph mode's call for 286 of 293 paralogs. A first pairwise version
(coding sequence alone, `-x splice`) slid exon ends by a base or two and was dropped before registering.

#### 2. A protein on every transcript (row 2123, `PREREG_transcript_proteins_2026-12-04.md`)
Human testis run of row 2087 (development; RefSeq projected on CHM13): ORFanage alone gives a CDS to 0.67 of the
transcripts outside a family and 0.30 of the 20,504 inside one. Of the 14,324 without: 2,808 share a locus with
a transcript that has one, 4,519 sit in a family with a coding locus elsewhere, 6,997 in a family with none.
With the tool: annotated 6,180, sibling 3,104 (median 0.77 of the sibling's protein length), open frame 5,241
(median 139 aa: many will be chance frames), none 5,979. Apes (own RefSeq annotation), family transcripts GGO /
PPA / PTR: annotated 3,737 / 2,455 / 2,374, sibling 496 / 337 / 349, open frame 405 / 363 / 281, none 470 / 440 / 480.

Truth: Yoo Table VIII.38, chimpanzee, bonobo, gorilla; 27 copies marked `***` or `XXX`; `full` = at least 0.90
of the longest human RefSeq protein of the row's gene.
| claim | bar | result | | predicted |
|---|---|---|---|---|
| P1 marked copies with a full protein | >= 0.50 | 7 of 27 = 0.26 | FAILS | fails at 0.30-0.50: below my range |
| P2 unmarked at most half as often | | 2 of 74 = 0.03 | holds | holds: right |
| P3 marked copies with a transcript | >= 0.60 | 7 of 25 = 0.28 | FAILS | holds: wrong |
LRPAP1 (357 aa) 7 of 9; JMJD7-PLA2G4B / PLA2G4B 0 of 18. **Why** (looked at afterwards, 17 copies with a
transcript): at 14 the longest annotated protein of the copy is itself under 0.90 of the 1,012 aa human
read-through protein (86 to 891 aa; most PLA2G4B-like, 706 to 789), so the bar could not be met there. Against
the copy's own annotated protein 7 of 17 of ours reach 0.90; of the other 10, 6 transcripts do not span the
annotated one and 4 span it but end the frame early. The sibling route added one full copy (LRPAP1-3).

#### 3. The two family rules compared (description, then row 2125, `PREREG_rule_ages_2026-12-04.md`)
Protein rule as run here: one protein per unit (without `open_frame`), blastp e <= 1e-5, edge = at least 50 %
identity with the alignment over at least 35 % of the longer protein, single linkage.

**A flaw and its correction.** The first unit was "a locus of an RNA family, or a gene_id outside them". The
assembly holds many genes under several gene_ids, so a gene made a family with itself: 8 of 20 sampled
"protein-only families" (ZMYM2, RLN2, MRAP2, FOXO1, AKAP3, ANKRD17, ZNHIT6, TTYH2). Units are now transcripts
that share coding bases on one strand. **The first figures (2,672 protein families outside the RNA families, pair
agreement 0.76; addendum of the row 2123 document) are superseded by the table below.** The correction was
written into row 2125 as amendment 1 before its result was read.

On the fixed units (row 2201; a second unit flaw, row 2199, is corrected too; `r2201_protein_tier_fixed/{HSA,GGO}.b.pf.log`):

| | human | gorilla |
|---|---|---|
| RNA families with two or more transcribed loci | 843 | 422 |
| ... fewer than two loci with a protein (the protein rule cannot see them) | 521 | 89 |
| ... comparable: all protein loci linked / some / none | 210 / 50 / 62 | 201 / 47 / 85 |
| pairs of one RNA family, both with a protein, in one protein family | 2,030 of 2,682 = 0.76 | 1,015 of 1,393 = 0.73 |
| protein families | 2,027 | 1,892 |
| ... wholly outside the RNA families | 1,740 | 1,595 |
| ... inside one RNA family / one plus outside genes / joining several | 135 / 115 / 37 | 125 / 156 / 16 |
| largest protein family (units) | 402 | 384 |

**Row 2125 on the fixed units** (row 2201 amendment 1), human, up to 20 random pairs per family (seed 0), identity of the two spliced transcripts (minimap2 asm20, at least 200 columns):
| group | pairs | aligned at all | at 0.90 or more |
|---|---|---|---|
| both rules | 1,031 | 0.952 | 0.694 |
| protein only | 5,043 | 0.089 | 0.053 |
| RNA only, two proteins that do not link | 282 | 0.571 | 0.394 |
| RNA only, a locus without a protein | 2,568 | 0.738 | 0.591 |

A1 holds (0.053, bar <= 0.25; 0.911 of the protein-only pairs do not align at all). A2 FAILS (0.694, bar >= 0.75).
A3 holds (0.886 of the protein-less RNA-family loci overlap no annotated protein-coding gene). All three verdicts
as recorded, as predicted.

**Forty families read by hand.** Forty families redrawn on the fixed units (row 2201, amendment 3; `sample.py`, seed 0, `r2201_protein_tier_fixed/sample/sample.txt`;
names, protein lengths, blastp hits), read 2026-12-07:
- 20 protein-only families: 20 real old paralog pairs or triplets (PXDN / PXDNL, HSPH1 / HSPA4 / HSPA4L, PHB1 / PHB2,
  EAF1 / EAF2, SMARCD1 / 2 / 3, INTS6 / INTS6L, ADGRL1 / 2 / 3, LNX1 / LNX2, U2AF1 / U2AF1L4, CD151 / TSPAN11, GCA / SRI,
  LRP5 / LRP6, MACF1 / DST, TBC1D15 / TBC1D17, KCTD2 / 5 / 17, EIF1 / EIF1B, ABCD1 / ABCD2, S100A2 / A4 / A6, ZCCHC12 /
  ZCCHC18, CACNA2D3 / CACNA2D4; 50 to 92 % protein identity). None is one gene with itself. In one (CACNA2D4) the gene
  lies under two units that share no coding base; they do not link to each other, both link to CACNA2D3.
- 20 RNA families whose proteins do not link: 12 hold a truncated copy whose protein matches at 76 to 98 % identity but
  covers under 35 % of the longer protein (8 named pseudogenes: CD177P1, PMS2CL, SUZ12P1, AMZ2P1, PARGP1, ANAPC1P2,
  RABGEF1P2, the GLUD1 pseudogene; also PRDM7 against PRDM9), 7 show no protein similarity (DND1P1, a 30 aa and a 36 aa
  protein, DISP1 with RAB40A, TOGARAM1 with ERVW-1: unrelated genes or a link outside the coding sequence), 1 is a real
  paralog pair under the 50 % identity floor (BEX2 / BEX4, 38 %).

### What may be said, and what may not
- May: on the same assembled transcripts the protein rule and the RNA rule agree on about three quarters of the
  pairs both can judge; the protein rule adds old paralog families (9 of 10 pairs beyond a DNA aligner; 20 of 20 families read by hand); the RNA
  rule adds copies without a coding gene, which a protein rule cannot see by construction.
- May not: "RNA families are near-identical copies" (A2 failed: 0.26 of the pairs both rules join are below
  0.90); "the frame tells coding from pseudogene" (row 2120); "every protein-supported copy gets its protein"
  (row 2123); anything about families silent in testis.
- The age argument is partly circular for the RNA-only groups (the RNA rule is built on DNA similarity); A1 is
  the claim that carries information. "No alignment" means below roughly 0.75 to 0.80 identity, not a measured age.

### Not checked
- One tissue, two species. One HSP per protein pair (no chaining of HSPs).
- A copy truncated in the genome was not separated from a transcript that is partial.
- Why 0.43 of the unlinked and 0.26 of the protein-less RNA pairs do not align as spliced transcripts although
  they share an RNA family (link through another transcript, another part of the locus, or a chain of paralogs).
- The 15 broken coding copies and 8 open-frame pseudogenes of row 2120 against their annotated proteins.
- The hand reading is one reader's classification (redrawn on the fixed units 2026-12-07).
- The driver's test suite was not run after adding stage `proteins` (syntax check and one real run on bonobo).
- The page was published without a rendered check.

### CORRECTION 2026-12-07 (row 2199): single-transcript genes had no unit
`protein_families.py` (now `rustle protein-families`) gave a unit only to transcripts overlapping another transcript's coding pieces (since 56cf8e72).
Every protein-tier number first written here between 2026-12-05 and 2026-12-07 was computed without genes that have one
coding transcript; all are replaced by the fixed-unit numbers (row 2201). Fixed: old-pair recall of the blastp tier 0.243 / 0.406 -> 0.757 / 0.747 (WTC11 r2 / r3), of the
isoform-only layer 0.198 / 0.359 -> 0.709 / 0.702, related share 0.97-0.99. The strict table (row 2170) was rerun in row 2201 (below).

### Isoform-only protein layer (rows 2195 / 2196, 2026-12-07; `docs/PREREG_isoform_protein_layer_2026-12-06.md`)
`rustle transcript-proteins --open-all` (longest open frame of every transcript, no annotation) + `PF_ALIGN=sw` (exact
Smith-Waterman of every pair, no blastp) give the protein families at 0.02-0.06 less old-pair recall than annotated frames + blastp (fixed units, thirteen samples); related share 0.90-0.98 on ten samples, 0.36 on the three deepest (one LINE-1 driven family, row 2201).
`protein_graph.py` writes a graph per protein family with every node tied to its codon. A 30 % identity floor, counting
conservative changes as agreement, BLOSUM45 and PAM250 do not reach older paralogs without unrelated pairs.
Reading outside proteins against a family's graph (row 2198) gains no old pair and recruits domain sharers.

### Do not redo
Protein similarity as a family edge or merge (rows 1589, 1590, 1480); the frame call as a per-copy label in
repeat-rich families (row 2120); the frame on the folded family graph with only a faster chain (row 2117: the
anchors are ambiguous, not just many); a gene_id as the unit of a protein family.

### Open, if taken up again
A column "frame open / not" in the unit table of rows 2107 / 2110 (description only). The same comparison on a
second tissue. The 521 RNA families without two proteins split into "no coding gene in the family" and
"coding parent with protein-less copies".

### Where things are (workspace `/anvme/workspace/v138da13-rustle`, index `RUNS_INDEX.md`)
| directory | holds |
|---|---|
| `codon_graph_step0_2026-12-04/` | step 0 tables of the seven seen families |
| `r2117_codon_frame/` | the three six-ape graphs `g_{GOLGA8,GOLGA6L,NPIP}/` (reusable), no frame tables |
| `r2120_codon_pairwise/` | `{GOLGA8,GOLGA6L,NPIP}.tsv`, `seen/` |
| `orfanage_step0_2026-12-04/` | ORFanage alone on human |
| `transcript_proteins_dev_2026-12-04/` | `HSA.{gtf,faa,tsv}` (development run) |
| `r2123_transcript_proteins/` | `{PTR,PPA,GGO}.{gtf,faa,tsv}`, `yoo_copies.tsv`, `stage_test/` (driver stage on bonobo) |
| `protein_families_step4_2026-12-04/` | `HSA2.*`, `GGO2.*` = corrected units (USE THESE); `HSA.*`, `GGO.*` = first units, superseded; `sample.txt` |
| `r2125_rule_ages/` | `HSA.pairs.tsv`, `HSA.paf` |
Inputs: the six uniform testis runs of row 2087 (`r2087_pan_family_splicing/TAG/evidence.gtf`,
`g.fam.clusters.tsv`, `species.tsv`); Yoo's table `yoo_2025_supp/table_VIII.38.tsv`.
Commits: 9000efca, 069871b8 (2117); d635f3bf, b2dcec24 (2120); 351e8b55, faca3e8b, f690bfba (2123, stage);
38bdd37a, a4bbf207, 8c7bec34, 56cf8e72 (2125, corrected units).

### The protein layer in vg (row 2200, 2026-12-07)
On the fixed units, all 374 codon graphs of WTC11 r2 are valid in vg. 55 of 144 stage families gain older relatives as
paths. vg places a held-out recent copy on its family's graph (30 of 32) but not a held-out old paralog (41 of 268):
the graph holds old paralogs, the protein alignment finds them. Graph recruiting adds 0.03-0.04 old-pair recall and
loses 0.07-0.10 of related share; not adopted. Details: `docs/PREREG_isoform_protein_layer_2026-12-06.md`.

### Default without an annotation (user 2026-12-07)
Stage `proteins` without `--gff` now runs the isoform-only layer: the longest open frame of every transcript
(`RUSTLE_PROTEINS_OPEN_ALL=0` = family transcripts only, the form of row 2173) and
exact Smith-Waterman (`rustle protein-families`) in place of blastp (`PF_ALIGN=blastp` or `sw` forces one). With `--gff` nothing
changes (annotated frames, blastp). The unit fix of row 2199 applies to both.

### Row 2201 (2026-12-07): every protein-tier number rebuilt on the fixed units
Full table of old against new and the per-claim verdicts: `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`. In short:
old-pair recall of the protein tier is 0.53-0.84 on human and gorilla with annotated frames (0.24-0.61 before the fix), and
the isoform-only layer is 0.02-0.06 below. Six rulings change: K3 of row 2165 now holds; K4 of row 2165, N1 of row 2173,
F1 / F4 of row 2171 and U4 of row 2174 now fail (the strict table flags about twice as many loci and costs more recall).
New limit of the isoform-only default: on deep samples (A119b, HG002, human testis) open frames inside LINE-1 copies chain
1,530-4,180 units into one family (related share 0.36); with family transcripts only this does not happen, at an old-pair
recall of 0.04-0.21. No default was changed; the decisions are listed in the PREREG.

### Wording of the two tiers (2026-12-07, after K4 of row 2165 failed on the fixed units; user: "let's improve the old wording")
Old wording, no longer used: "stage = the recent tier, protein tier = the old tier".
New wording:
- **Multi-copy family** (stage; DNA similarity of the transcripts): recent copies, coding or not. It does not reach old
  relatives.
- **Gene family** (protein rule): coding relatives of every age. It finds recent coding copies nearly as often as the
  stage and old paralogs that the stage cannot; it does not see a copy without a protein.
- The two differ in what they can see (DNA of any transcript against protein), not only in age. What only the protein
  rule joins is old; what only the stage joins is mostly copies without a protein.
Measured on six human samples (fixed units, annotated frames + blastp; `r2201_protein_tier_fixed/*.{ape,old}.txt`):
| pairs | stage | protein rule | either |
|---|---|---|---|
| recent (duplicated within the apes) | 0.57-0.93 | 0.53-0.85 | 0.83-0.96 |
| old (simiiform to Eutheria) | 0.03-0.11 | 0.53-0.76 | 0.59-0.81 |
Do not say: "the protein tier is the old tier", "the stage is the young half of the gene family".

### Row 2293 / 2294 (2026-12-10): how far nucleotides reach, and smaller seeds for the stage
The stage's all-against-all was rerun with smaller minimap2 seeds (k 15 w 10, k 13 w 7, k 11 w 5 in place of asm20's
k 19 w 10), everything else unchanged. At level A recall stays at 0.52 for every seed; on the thirteen samples the
candidate k 15 w 10 moves recall by -0.007 to +0.011 at about twice the time, and 0.89 of the pairs it gains are
already in the gene family; all four bars fail and seed size is closed (`docs/PREREG_stage_seed_2026-12-10.md`).
The measured line: nucleotide alignment finds copies down to about 78 % identity over the exons (0.95 of recent
paralogues, 0.6 of pseudogene and parent pairs, under 0.01 of older paralogues); below roughly 75 to 80 % the protein
rule has to take over, whatever the seed.

### Rows 2295-2297 (2026-12-10): a translated search from the gene family to loci without a protein
Of the 825 truth pairs both tiers miss at level A, 318 have a protein on one gene only, and 353 pseudogene and parent
pairs share no family (`docs/PREREG_missed_bridge_2026-12-10.md`). A bridge was tested: every protein of the gene
family, and its reverse as a decoy, aligned with miniprot to the transcripts of loci that have no protein unit and no
stage family; a locus joins the family of its best protein above the best reversed score
(`rustle protein-bridge`; the bars of rows 2297 / 2299 were scored by `tools/protein_bridge.py` of commit c0ec2010; `docs/PREREG_protein_bridge_2026-12-10.md`). On thirteen samples it attaches
32-406 loci, 134 of 139 judged ones to their listed parent's family, with unrelated pairs and the largest family
within 1.06 x; recall of coding pairs rises by 0.005 on three samples only. It is an opt-in bench tool for frameless
loci, not part of either tier and not a default.

### Rows 2299 / 2300 (2026-12-10): whole frameless multi-copy families and the gene family
The bridge skips loci that sit in a stage family. A rule for whole families was tested: a stage family in which no
locus has a protein joins a gene family when two or more of its loci attach and 0.80 of them point to the same one
(`docs/PREREG_family_bridge_2026-12-10.md`). On thirteen samples 26 of 767 such families join; recall, unrelated
pairs and the largest family stay within the bars, but too few join to measure how often the tie is right, and the
rule is not wired. Most frameless multi-copy families have no protein relative. What still separates the two tiers
at level A (815 of 5,412 pairs) is mainly proteins under 100 amino acids (367), a frame taken from a neighbour (128)
or lying in repeats (72), and the protein rules themselves (244).

### Row 2303 (2026-12-10): how far each tier reaches, by divergence
Level A, 5,412 truth pairs, each with a nucleotide identity (longest curated transcripts) and a protein identity
(longest annotated proteins) taken from outside the pipeline (`docs/PREREG_spectrum_2026-12-10.md`).
| nucleotide identity | >= 0.95 | 0.90-0.95 | 0.85-0.90 | 0.80-0.85 | 0.75-0.80 | 0.70-0.75 | 0.60-0.70 | < 0.60 |
|---|---|---|---|---|---|---|---|---|
| found by the stage | 0.94 | 0.71 | 0.67 | 0.34 | 0.26 | 0.25 | 0.08 | 0.04 |
| found by the two tiers | 0.96 | 0.98 | 0.94 | 0.84 | 0.89 | 0.92 | 0.81 | 0.64 |

| protein identity | >= 0.90 | 0.80-0.90 | 0.70-0.80 | 0.60-0.70 | 0.50-0.60 | 0.40-0.50 | 0.30-0.40 | < 0.30 |
|---|---|---|---|---|---|---|---|---|
| found by the two tiers | 0.97 | 0.91 | 0.94 | 0.93 | 0.96 | 0.82 | 0.56 | 0.09 |

The stage falls with nucleotide identity in every step; the gene family holds above 0.90 down to 0.50 protein
identity and is lost under 0.30. Of the pairs missed at 0.60 protein identity or more, 86 % are missed for the frame
call (a protein under 100 amino acids, a neighbour's frame), not for divergence.

### Rows 2301 / 2302 (2026-12-10): annotated reading frames in the protein tier
Frames from the annotation (ORFanage) plus open frames, against open frames alone
(`docs/PREREG_annotated_frames_2026-12-10.md`). As registered the candidate FAILS its recall bar on six human
samples, because the driver's `--gff` path links proteins by blastp and the rule before 2026-12-09; the pairs it
loses (GAGE, PAGE, TAS2R, SIGLEC) are lost at that link, not at the frame. Post hoc, with today's link rule, the same
frames find more on every sample (recall +0.009 to +0.039; level A 4,587 to 4,712 of 5,412 pairs, 121 of the gain
are proteins under 100 amino acids) with unrelated pairs and the largest family unchanged. A candidate awaiting a
registered confirmation on unseen samples; no default changed.

### Status 2026-12-10: how far each tier reaches and what bridges them (rows 2293-2303)
One day's rows in one place; each has its own pre-registration with the full outcome.

| row | question | answer | state |
|---|---|---|---|
| 2293 / 2294 | smaller minimap2 seeds for the family stage | no gain (2,827 pairs at k19, 2,811-2,822 below) | CLOSED, switch removed |
| 2295 | is there a gap between the tiers | yes: 825 missed pairs, 248 with a protein on both genes | measure |
| 2296 / 2297 | translated search (miniprot) for loci without a frame | precise (134 of 139 in the parent's family), adds few pairs; recall bar fails | opt-in stage `bridge` |
| 2299 / 2300 | whole frameless multi-copy families through the bridge | 26 of 767 families join; adds almost nothing | not wired |
| 2301 / 2302 | annotated reading frames | fail as registered; post hoc under today's link rule +0.009 to +0.039 recall on six human samples at no cost | candidate, unconfirmed |
| 2303 | is recognition a predictable function of divergence | yes on both axes; misses at low divergence are the frame call | measure, thesis tables |

What can be said (level A, sample = reference):
- Spliced nucleotides find a related pair at 0.94 when 95 % identical, about two in three from 85 to 95 %, one in
  three to four from 70 to 85 %, hardly ever below 70 %.
- The gene family (protein) holds above 0.90 down to 50 % protein identity, 0.82 at 40-50 %, 0.56 at 30-40 %, lost
  under 30 %.
- What is not predictable from divergence is the frame call: proteins under 100 amino acids (367 missed pairs) and
  frames taken from a neighbouring gene (128).

Defaults: none changed by these rows. Known inconsistency found on the way: with `--gff` the stage `proteins` links
by blastp and the rule before 2026-12-09 (`pf_align` in `tools/rustle_pipeline.sh`), not by the default of
2026-12-09 (exact alignment, similar positions 50, MCL 2.0, score floor 80); `PF_ALIGN=sw` with `--gff` gives
today's rule. The one candidate for a default is that path linking by today's rule (then annotated frames are a
gain); it rests on a post hoc result on human samples and needs a registered confirmation on gorilla and mouse.
Two traps for anyone repeating this: `annot_dl/refseq.gff3.gz` is an older RefSeq than level A's models (NCBI's own
file is in `r2303_spectrum/ncbi/`), and the committed `tools/protein_families.py` lags the working copy
(repeat filter uncommitted by another session), so protein-tier runs must snapshot the working copy.

### Row 2321 (2026-12-10): annotated frames under today's link rule on gorilla and mouse
The post hoc candidate of rows 2301 / 2302 (`--gff` + `RUSTLE_PROTEINS_OPEN_ALL=1` + `PF_ALIGN=sw`) on the seven
samples those rows did not use (`docs/PREREG_frames_confirm_2026-12-10.md`). Recall rises on all seven (+0.015 to
+0.059; 586 pairs gained, 431 of them through proteins under 100 amino acids; 14 lost), the largest family holds,
but the unrelated false pairs rise 1.47 x on mouse testis (zinc-finger genes), which fails the registered bar.
CLOSED as registered: no driver patch, `--gff` keeps its behaviour, the setting stays opt-in. No default changed.

### Row 2326 (2026-12-10): are the "unrelated" pairs superfamily pairs?
Measure, registered before the domain search (`docs/PREREG_superfamily_pairs_2026-12-10.md`,
`bench/denovo_eval/superfamily_pairs.py`): two genes sharing a Pfam domain (clan where one exists, Pfam 39.0,
`hmmsearch --cut_ga` on the longest annotated protein) are a superfamily pair. Controls hold: truth pairs share a
domain 0.999-1.000 of the time, random pairs 0.015-0.022. On mouse testis 3,668 of 4,088 unrelated pairs added by
annotated frames (row 2321) are superfamily pairs (0.897; C2H2 zinc finger 2,926, KRAB 2,619): U1 HOLDS. With
superfamily pairs set aside the unrelated count is small everywhere (mouse testis 349 of 8,401), and the bar of
1.10 x still FAILS on mouse testis (349 > 761) and human HSA (9,009 > 9,974): U2 FAILS. On human and gorilla
testis only a third of the new unrelated pairs are superfamily pairs. Row 2321 stays closed; no default changed.

---

<!-- chapter 4: formerly docs/NESTING_FAMILY_SD_DUPLICON.md -->

## How gene families, segmental duplications and duplicons fit together (2026-12-05)

User /goal: "determine how to fit nicely the definitions of gene families, segmental duplications and individual
duplicons as graphs or other nesting units". This document is the determination. It builds on the terminology note
of 2026-10-07 and the opt-in hierarchy of 2026-10-09 (`rustle mcl-families --emit-hierarchy`, `src/family_hierarchy.rs`;
archive `docs/archive/2026-11/LEDGER_FAMILIES.md:2850`, `LEDGER_GENERAL.md:432`) and on the unit graph + copy table of
rows 2107 - 2130. New here: one description run on the stored hierarchy table (section 2). Nothing was changed in
any stage.

### 1. Answer
**They do not nest as a tree, and no choice of thresholds makes them.** Families live on the GENE axis, SDs and
duplicons on the SEQUENCE axis; the two axes cross. What fits all three is **one graph of duplicon nodes on which
every other object is a path or a set of paths**, with a table (copies x genes) as its flat view.

| object | axis | in the graph | in the table | kind |
|---|---|---|---|---|
| **duplicon** | sequence | a NODE (one ancestral piece of sequence) | a column atom | partition of duplicated sequence |
| **SD block** (a place) | sequence | a WALK through nodes at one genome place | a ROW | places; SD pair = two walks sharing a run |
| **paralog locus** (a gene copy) | gene | the part of a walk under its exons = its duplicon string | a CELL (row x gene) | |
| **gene family** | gene | a SET of paralog walks that share at least half of their exon nodes | a COLUMN (one gene of the unit) | PARTITION of loci (the stage decides it) |
| **unit** | both | a run of nodes that recurs across places and carries paralogs of >= 2 families | the column SET of one table | cover |
| **expansion** | both | the places carrying one unit (one maximal signature), labelled by lineage | a row CLADE | cover; needs an outgroup |
| **fusion locus** | gene | a paralog walk through nodes owned by two families | a cell spanning two columns | relation between two families |
| **superfamily** | gene | connected component of the family graph before MCL | several columns | partition above the family |

Rules that hold:
- Only two relations are strict nestings: paralog ⊂ family ⊂ superfamily (by construction) and duplicon ⊂ SD block
  (a block is made of duplicons). Everything else is an INCIDENCE (many to many) and must be stored as one.
- The family stays a partition and is decided on the gene axis (shared exons). SD, duplicon, unit and expansion
  ANNOTATE it and never decide membership (rows 676, 677, 817, 818, 997: every attempt failed).
- The link between the axes is one small relation: paralog x duplicon (which nodes lie under which exons). Units,
  expansions and fusion loci are all read from it.

### 2. Why not a tree: measured (description; `bench/pan_graph/nesting_check.py` on
`docs/hierarchy_results/ours.hierarchy.members.tsv`: CHM13 v1.0, 1,709 paralogs, 380 families, DupMasker + SEDEF)
| if the levels nested, then ... | measured |
|---|---|
| a gene would be one duplicon, or a duplicon one gene | 855 of 1,709 paralogs carry two or more duplicons (median 2, up to 21); 25 carry none |
| a duplicon would stay inside one family | of 800 duplicons carried by >= 2 paralogs, 313 (39%) are in two or more families |
| a family would sit in one SD block | 47 of 380 families do; 181 sit in two blocks, 152 in three or more |
| an SD block would hold one family | 130 of 322 blocks do; 192 hold two or more (132 hold three or more) |
| "shares a duplicon" would define the family | direct sharing covers 0.909 of family pairs but only 0.758 of sharing pairs are one family (0.834 one superfamily); chained, the components reach 140 paralogs and 0.332 |
| co-duplicated genes would be rare | 196 pairs of families occur together in >= 3 SD blocks (118 families); 1,189 pairs in >= 2 |
| a paralog would belong to one expansion | 112 paralogs are shared fragments of several; 319 fusion loci, 156 foreign-only paralogs |

Already known and consistent (2026-10-09): SEDEF pairs chain 93.5% of paralogs into one component, and direct
member-to-member SD links still chain 89.6%: "the SD" cannot be a container. Soto's families sit at the expansion
level (215 of 400 identical to one expansion), inside our families for 78%, inside superfamilies for 87%.
Rows 739 / 740: nested duplicon levels are real (DAZ: 2 copies share 69.7 kb, 4 share 61.3 kb) and "the largest
level that still carries the transcribed exons" selects the family there once fragments are grown to whole loci.

### 3. What each object is built from today
| object | built by | output | status |
|---|---|---|---|
| family, superfamily | `families` stage (minimap2 of locus spans, exon sharing, MCL) | `PREFIX.fam.copies.tsv`, `.fam.clusters.tsv` | default |
| SD block, SD pair | SEDEF track, or driver stage `sd` (sedef-rs) | BED | external track is the source; own SDs not adopted (V1) |
| duplicon | DupMasker (human only) | BED | own duplicon units not adopted (rows 1263, 1280) |
| paralog x duplicon, expansion, fusion locus | `rustle mcl-families --emit-hierarchy` | `.hierarchy.{members,nodes,edges}.tsv` | opt-in, annotation only |
| unit graph, copy x gene table | `bench/pan_graph/blocks_units.py` (`unitrows`, `famrows`) | per-unit graph and table | kept by the user 2026-12-04; `famrows` default keeping rule of row 2121 |

The two December products are the graph and the table of section 1 for one unit at a time, with rows taken from
the genome (so unannotated copies are rows too). The October hierarchy is the same incidence genome-wide, with
duplicons from DupMasker instead of from the unit's own alignment.

### 4. What is NOT settled
- **No duplicon source outside human.** Both own-duplicon attempts failed their bars; for apes the node set of the
  graph exists only per unit (the unit graph's own nodes), not genome-wide.
- **The unit has no genome-wide caller that passed.** Row 2107's unit rule works on annotated paralogs (row 2108:
  12 of 12 published calls) and is not judgeable on stage families. The 196 recurring family pairs above are a
  count from SD blocks, not validated units.
- **The duplicon-node graph has not been built as one object.** Section 1 is a data model backed by the incidence
  tables; whether one genome-wide graph is buildable at a usable size is untested (rows 2117, 2130: family graphs
  fold repeats and fail the size bars for old families).
- Section 2 is CHM13 v1.0 with annotation paralogs, not the current stage on reads, and one genome.

### 5. What may be said
"A gene family is a partition of gene copies decided on exons. Segmental duplications and duplicons describe the
sequence those copies sit in. The two do not nest: half of the genes span several duplicons, 39% of shared
duplicons cross family boundaries, and 60% of SD blocks hold more than one family. We therefore keep the family as
the object and attach SD block, duplicon, unit and expansion to it as incidences; drawn as a graph, duplicons are
the nodes and copies, genes and units are paths through them."

### 6. Do not redo
SD or duplicon structure deciding family membership (676, 677, 817, 818, 997); SD pair components or SD complexes
as a container (trivial: 93.5%, 89.6%); own duplicon units from self-alignment (1263) or sedef-rs (1280); a yes / no
"in a block" label (2107 part 1); block identity as age (2107 part 4).

### 7. Tested on the current stage (rows 2140, 2141; 2026-12-05)
- **Row 2140, headline FAILS on size, direction holds.** With the hierarchy run on today's family runs (families
  byte-identical): spliced paralogs with >= 2 duplicons 0.439 / 0.513 / 0.373 (A119b, HG002, WTC11 r1); shared
  duplicons crossing families 0.404 / 0.331 / 0.197; SD blocks with >= 2 families 0.431 / 0.365 / 0.217; duplicon-
  sharing pairs in one family 0.642 / 0.814 / 0.696. The crossings are on every sample; their size shrinks with the
  number of expressed families. Section 2 stands for the genome and for deep samples, not as a per-sample constant.
- **Row 2141, headline FAILS.** The hierarchy's fusion label does not mark the partner genes behind the stage's
  false pairs (PKD1, USP6, GCC2, MTPAP unlabelled); it marks 5 - 55% of false pairs and 13 - 21% of true ones.
- Consequence for section 1: the model is a way to STORE the three objects together; it is not, with DupMasker
  nodes, a way to find partner genes. No driver stage is proposed.
- Track note: DupMasker in CHM13 v1.1 coordinates (Zenodo 5501711), usable on v2.0 for chr1 - 22 and X; now at
  `r2140_nesting_on_stage/track/`.

**SD fit of the RNA families (2026-12-16, pre-registered, five samples, three species; register 2456-2460).** With no SD input to
the family step, 61-87 % of paralogs lie in a SEDEF SD, against at most 30 % for randomly shifted SDs and
4-6 % for other loci of matched expression (11-20x). In the typical family every pair is the two sides of one SD
row, but pooled over pairs this fell below the 0.80 bar on WTC11 (0.63) and A119b (0.69): a few large families are
not SDs (dispersed many-copy families; the chr13 HSat1A satellite array). RNA finds 41-66 % of expressed SD loci.
Tie groups (loci joined by exactly tied reads) lie in SDs for 0.74-0.97, mostly at >= 99 % identity: they mark
recent duplications, but their size follows expression, not copy number. Read-supported non-reference sequences
are no more SD-prone than other tied loci.

---

<!-- chapter 5: formerly docs/UNSPLICED_MEMBERS_2026-11-30.md -->

### 8. Does Rustle find expansions? (row 2495, 2026-12-18; rows 2459, 2110)
**No as a count, yes as the expressed copies.** An expansion is a genome event; RNA sees only the copies that are
expressed. Tested on gorilla against Yoo 2025's own catalogue (Table XXI.82 lineage-specific SDs, Table VIII.38 expanded
copies), KB3781 fibroblast and OR6737 testis, descriptive:

| | KB3781 | OR6737 |
|---|---|---|
| assembled family loci in gorilla-specific SDs (2 % of the genome) | 0.25 (12x) | 0.31 (15x) |
| families with >= 2 assembled loci in gorilla-specific SDs | 39 | 85 |
| Yoo LRPAP1 copies with a family locus | 8 of 10 | 9 of 10 |
| Yoo MAPKBP1 / JMJD7-PLA2G4B / SPTBN5 copies with a family locus | 12 of 27 | 8 of 27 |
| loci with only tied reads; share in gorilla-specific SDs (v loci with clear reads) | 41; 0.17 (0.26) | 110; 0.21 (0.32) |

- **Loci held only by exactly tied reads do not count expansions.** They sit less often in lineage-specific SDs than other
  family loci at every depth, none of Yoo's 37 copies is held by ties alone (PSVs place their reads), the number moves 2.7x
  with tissue, and the largest groups are rDNA units (as on HG002: 326 of 343) and X / Y ampliconic copies. Row 2459: tie-group
  size follows expression, not copy number. Ties mark recent identity, not lineage.
- **Yoo copies without a family locus are mostly silent:** in fibroblast 16 of 17 have fewer than 3 primary reads.
- **What may be said:** "Rustle recovers the expressed copies of lineage-specific expansions from RNA alone, and its gene
  families are 12-15x enriched in them; the expansion itself is defined in the genome." Not "Rustle counts / detects
  expansions". Limits: one genome, two tissues, no bar; the other apes of Table XXI.82 not run.
- **Counting the expansion from DNA: stage `expansions` (row 2506, 2026-12-19, opt-in).** The copy search of Ren 2026 /
  Guitart 2024 / Ma 2026 (gene body -> minimap2 asm20 -N 10000) on the sample's own genome, hits >= 0.90 identity and
  >= max(1 kb, 0.10 x gene) merged into copies, each copy with the exons it carries (`full` >= 0.90 of the gene, `partial`,
  `no_exon` not counted). `RUSTLE_EXPANSIONS_GENES=MAPKBP1,TBC1D3 tools/rustle_pipeline.sh expansions --fasta G --gff A
  --out P` (about 2 min per genome); `RUSTLE_EXPANSIONS_MIN_ID=0.80` reaches older copies. Against Yoo's gorilla copies
  (Table VIII.38): recall 0.906, precision 0.980; against Ren's CHM13 TBC1D3 / NPIP / GOLGA8 genes: recall 0.923. The
  partial-class bar failed as registered (the truth length of HGFAC; see `r2506_dna_expansions/RESULT.md`). Gorilla
  MAPKBP1 = the ancestral gene + 7 partial copies on chr1; CHM13 NPIPA1 = 2 full + 21 partial copies (exons 19-28, the
  shared NPIPA / NPIPB half). Misses: copies under 0.90 identity (DOK7, one MAPKBP1).
  Rows 2508-2510: minimap2 `-p 0.001` (Ma 2026) is the stage default since row 2509 (recall 0.649 -> 0.758 on 486 unseen
  Ren clusters, precision 0.959 -> 0.912; `RUSTLE_EXPANSIONS_P=0.3` = Ren's setting, which drops small partial copies).
  A 0.80 identity floor finds more (held out +0.17 / +0.04 recall) but costs precision, also with a cover + exon rule
  (row 2510: TEST precision 0.923 -> 0.727, mostly DUX4 D4Z4 array units); it stays a switch, nothing ships for it.
  Rows 2514 / 2515 / 2518: since 2026-12-19 a record under the identity floor is no longer dropped whole. Its stretches
  whose 1 kb windows all reach the floor count as hits, and a copy that needs such a stretch must carry >= 1/3 of the
  gene's exon bases (Ren 2026's one third). On Ren's held-out half recall 0.778 -> 0.843, precision 0.923 -> 0.915, +10 s;
  on the ape genomes against Yoo's table recall 0.881 -> 0.990, precision 0.831 -> 0.840. `RUSTLE_EXPANSIONS_SEGMENTS=0`
  = before. Using found copies as new queries (3 rounds) fails precision and time with or without the guard: it follows
  duplicons shared between unrelated genes (ARL17B, LRRC37B, NBPF); not in the tool.
  Row 2519: a class `repeat` for copies that are >= 0.8 soft-masked (BRD7: 312 "copies" are one 6 kb repeat inside the
  gene) FAILS: the mask also covers tandem repeats and removes the families that are tandem arrays (DUX4, FAM90A1,
  NBPF15; 130 of 892 Ren genes lost). Not in the tool; 2 of 900 Compara queries show the problem. Intronless
  (processed) copies are rare in the output (9 of 1,440 entries on Ren's genes).

- **Partial copies located from the reads: stage `partialcopies` (rows 2614 / 2616 / 2617, 2026-12-23, opt-in).** The reads of a named
  gene are aligned again so that places using only a part of the read are kept, then the sample's own reads say which of those pieces are
  exons of another transcript. `RUSTLE_PARTIALCOPIES_GENES=HERC2,GTF2IRD2B tools/rustle_pipeline.sh partialcopies --bam B --fasta G --gff A
  --out P`. Table `P.partialcopies.tsv`: one row per place (`piece_bp`, `gene_reads`, `sample_reads`, `edge_reads`, `exon`, annotated genes).
  - Why a separate alignment: when a read has two places within 10 % of each other, minimap2 re-scores its hits with a mismatch penalty of
    up to 25 and drops the low ones. Diverged partial copies of duplicated genes are lost at any `-p`; `-s 0` keeps them (row 2616).
  - Genes not used to set the rules, human testis / gorilla testis / gorilla fibroblast: planted pieces of 1-8 exons found 0.96 / 0.94 / 0.95
    (0.49 / 0.47 / 0.46 at `-p 0.1`); 0.97 of the human places lie on a known copy or in a segmental duplication; pieces the usual search
    misses that are spliced exons 41 of 107 / 57 of 379 / 45 of 231, positions moved by 20-50 kb 4 of 338 / 3 of 1,239 / 1 of 702.
  - Reading limits: a place is homologous sequence, not a gene and not a copy count; most are annotated loci; pieces under 100 bp of
    non-repeat sequence are given up; near-identical copies are undercounted (MAPQ >= 20); which sequence is the older one is not tested;
    an unmasked genome gives mostly repeats (the stage warns). Mapping is 8-15 times slower per read: for named genes only
    (21 human genes 9 min, 41 gorilla genes 7 min on one node). Gorilla MAPKBP1: its 8 partial copies on another chromosome, none an exon there.
- **Copies the annotation does not have, genome-wide: stage `unannotated` (row 2621, 2026-12-24, opt-in).** Every coding
  transcript of an annotation (or of the sample's own assembly) is aligned spliced to the genome; a place off all known exons
  that keeps two exon junctions of its source is reported, spliced or intronless, with identity, extent, reading frame and reads.
  `tools/rustle_pipeline.sh unannotated --fasta G --gff A --out P [--bam B]`, about 1.5 minutes per primate genome on 72 threads.
  Tables `P.unannotated.tsv`, `P.unannotated.gtf`; `RUSTLE_UNANNOTATED_MODELS=assembly` searches with `P.final.gtf` and, when
  stage `graph` was run, with the family graphs. Unlike `expansions` it needs no gene names and reads transcripts, not gene bodies.

  | test (held out) | result | bar |
  |---|---|---|
  | planted copies at <= 10 % divergence found (seeds 2, 3) | 873 of 960 = 0.909 (whole genes 0.96, intronless 0.99, partial 0.78) | 0.90 holds |
  | hidden recent paralogs found (half of one transcript) | 192 of 267 = 0.719 | 0.80 FAILS |
  | hidden pseudogenes found | 2,150 of 5,114 = 0.420 | 0.33 holds |
  | places on a gene or pseudogene of the full human annotation | 0.859 (same places moved 50 kb: 0.02); half of the bases on it: 0.66 | 0.80 holds |
  | the same in gorilla / chimpanzee, RefSeq's pseudogenes hidden | 0.664 / 0.647 | 0.80 FAILS |
  | transcribed planted copies called expressed / silent ones | 0.848 (0.963 of those found) / 0 of 663 | 0.90 FAILS / 0.05 holds |
  | family graphs: complete copies of two joined members / false `complete` | +0.088 / +0.054; copies found +0 | +0.05 / 0.02 FAILS |

  - Places the annotation lacks: CHM13 435, gorilla 2,871, chimpanzee 3,125. In the apes 0.84 / 0.81 of the places tested have a human
    locus, and that locus is an annotated gene or pseudogene in 0.875 / 0.860 (moved 50 kb: 0.155 / 0.147): most are real
    copies that RefSeq has not annotated there, chiefly processed pseudogenes. This check was made after the results (post hoc).
  - Few are transcribed: with >= 3 testis reads and outside known genes 16 (human), 22 (gorilla), 31 (chimpanzee). SAY "unannotated
    copies of known genes", not "new genes".
  - Not found: two-exon pieces (one junction), copies beyond about 15 % divergence, copies of non-coding genes (`--noncoding`: 0.005
    of such places were annotated), copies absent from the genome (stages `flag`, `placed`).
  - The graph walk gives a better identity for a copy joined from two members (nearer the truth in 155 of 220); it finds no copy
    that single transcripts miss, as in row 2103.
  - Rerun: `rustle unannotated-bench hide | plant | score`.
- **Which expansions only the DNA shows (row 2520, 2026-12-19).** Stage `expansions` on each genome, every copy labelled
  from the testis run of that species (row 2316's runs: human A119b on CHM13, gorilla OR6737, chimpanzee, bonobo).
  m / e / u = modelled by Rustle / expressed (>= 3 primary reads) but not modelled / unexpressed. Copies other than
  the gene itself.

  | family (query) | human | gorilla | chimpanzee | bonobo |
  |---|---|---|---|---|
  | MAPKBP1 | no copy | 8 partial: 0 / 2 / 6 | 10 partial: 2 / 4 / 4 | 6 partial: 2 / 2 / 2 |
  | SPTBN5 | no copy | 9 partial: 0 / 7 / 2 | 12 partial: 0 / 4 / 8 | 13 partial: 0 / 7 / 6 |
  | PLA2G4B | no copy | 8 full: 7 / 1 / 0 | 6 full: 1 / 4 / 1; 6 partial: 3 / 3 / 0 | 5 full: 0 / 5 / 0; 4 partial: 0 / 4 / 0 |
  | LRPAP1 | not queried | 7 full: 6 / 0 / 1; 16 partial: 15 / 0 / 1 | no copy | no copy |
  | DOK7 | no copy | 2 full: 1 / 1 / 0; 19 partial: 1 / 3 / 15 | no copy | no copy |
  | HGFAC | no copy | 7 full: 0 / 1 / 6 | no copy | no copy |
  | TBC1D3 | 10 full: 10 / 0 / 0 | not queried | (TBC1D3B) 3 full: 3 / 0 / 0; 5 partial: 2 / 2 / 1 | not queried |
  | NPIP | (NPIPA1) 2 full: 2 / 0 / 0; 51 partial: 40 / 11 / 0 | (NPIPB11) 17 partial: 1 / 12 / 4 | (NPIPB2) 102 partial: 54 / 30 / 18 | (NPIPB2) 143 partial: 29 / 74 / 40 |
  | GOLGA8 | (GOLGA8A) 1 full: 1 / 0 / 0 | not queried | (GOLGA8A) 1 partial: 1 / 0 / 0 | not queried |

  Of 473 copies, 181 are modelled, 177 have reads but no model, 115 have no reads: 62 % are shown by the DNA only.
  The ape-specific expansions are the clearest case. Gorilla MAPKBP1: 8 partial copies (30-32 of 34 exons), none
  modelled, six with 0-1 reads. Gorilla HGFAC: 7 full copies, none modelled. Gorilla DOK7: 15 of 19 partial copies
  silent. SPTBN5: 34 partial copies in the three apes, none modelled. Human TBC1D3 in testis is the opposite: all 10
  full copies modelled, as in row 2505.
  Reading limits: a partial copy inside another gene inherits that gene's reads and models (most NPIP partial copies lie
  in PKD1P6-NPIPP1 / PDXDC1 loci, so "modelled" there is not evidence for the copy); "not queried" = no gene of that
  name in the annotation, not absence; GOLGA8A reaches one other copy on CHM13 because the family is older than the
  0.90 floor (query each paralog); one tissue and one individual per species. Tables: `r2520_expansions_dna_rna/`.

- **Trees of the copies: `rustle ren-trees` and stage `trees` (rows 2554 / 2555, 2026-12-20, opt-in).** The tree part of
  Ren 2026 in one command: `build` (their MAFFT, trimAl and IQ-TREE commands), `root` (outgroup
  = first present of MFA SSY PAB PPY GGO PTR PPA, human tips kept), `prune` (tips with a very long terminal branch),
  `cut --mode ref` (their code: one clade per CHM13 gene), `cut --mode var` (their Methods and Guitart 2024: largest
  clades with at most 1.5 x 15.3 SNVs per 10 kbp between paralogs; bootstrap <= 90 and small groups flagged, because the
  paper settles those by hand), `date` (time of the MRCA of the human copies, strict clock scaled to the split from an
  outgroup), and three comparisons: `compare` (Robinson-Foulds distance of two trees on their shared tips), `clades`
  (pair precision / recall of two clade tables), `mono` (is each clade of a table one branch of a tree). Tips of
  different releases are paired by sample, contig and reciprocal overlap >= 0.5.
  Checked on the 17 families of row 2450 that have a tree (18 human haplotypes): `root` and `cut --mode ref` give the
  trees and clade tables of their R script exactly, and `clades` gives row 2450's score to the digit (pair precision
  0.522, recall 0.948 against their published tables). `cut --mode var` on the same trees: 0.801 / 0.903 (TBC1D3 0.49
  -> 0.88, NBPF 0.12 -> 0.97, GOLGA8 0.40 -> 0.80 precision; SRGAP2 falls to 0.68 because SRGAP2B and SRGAP2D are
  within the threshold). A description on a panel already used, no bar. Not in the paper and therefore ours: the
  long-branch cut-off (10 x the 90th percentile, and never within allelic variation) and the clock in `date` (on SRGAP2 the order of the duplications is
  right, the times depend on the outgroup: 5.7 / 4.4 / 2.6 with macaque at 25, 2.7 / 2.1 / 1.3 with chimpanzee at 6.4).
  The hand curation of low-bootstrap clades and their minimum of 100 copies per group (596 haplotypes) cannot be ported.
  As a stage: `tools/rustle_pipeline.sh trees --fasta COPIES.fa --out PREFIX` (the copies of one family, named
  SAMPLE_hN_CONTIG_START-END, with one outgroup copy; MAFFT, trimAl and IQ-TREE 2 on PATH), or `RUSTLE_TREES_TREE` +
  `RUSTLE_TREES_MSA` for a finished tree. It builds, roots, removes long tips and cuts; `RUSTLE_TREES_CALIB=MFA=25` adds
  the times, `RUSTLE_TREES_TRUTH=CLADES.tsv` scores the groups against another table. Products `PREFIX.trees.*`. Run
  on RBM8A / RBM8B from the sequences (43 copies, under 5 minutes): groups equal Ren's table. Never part of `all`.
  Reporting units (row 2556, pre-registered): with `RUSTLE_TREES_GENES=GENES.bed` each group becomes a unit in
  `PREFIX.trees.units.tsv`: its reference genes (one = single, several = paragroup, none = a group the reference
  lacks), its copies per haplotype of the panel, the share of haplotypes with exactly one copy (Ren's copy number
  score) and, with `RUSTLE_TREES_COUNTS` + `RUSTLE_TREES_GTF` of a run on the reference, the reads on its genes.
  Against Ren's curated tables on the 17 families: copies per haplotype agree in 0.910 of cells (bar 0.90, holds);
  which reference genes share a unit agrees with precision 0.750, recall 0.917 (bar 0.90, FAILS): at 18 haplotypes
  the cut merges genes the curation keeps apart (NPIPA3 with NPIPB3-6, six TBC1D3 genes). So the copy numbers per
  unit can be used; the unit borders are not the curated paragroups. A119b testis: 63 of 67 single units and all 19
  paragroups expressed; Rustle's merged features (loci sharing reads) lie inside one unit in 0.55 (A119b) and 0.78
  (HG002) of cases, so reads are shared more widely than the tree separates.
  From the genomes (row 2557, pre-registered): `RUSTLE_TREES_MANIFEST` (sample, assembly FASTA) + `RUSTLE_TREES_REF` +
  `RUSTLE_TREES_REGIONS=chr:a-b,...` search the family's reference genes in every assembly (Ren's minimap2 command,
  identity >= 0.90 over >= 0.90 of the gene), cut the copies out and run the steps above. On 21 assemblies the copies
  equal those of Ren's own workflow (precision 1.000, recall 0.954; bar 0.95 holds). The groups equal his for RBM8A /
  RBM8B and not for TBC1D3 (0.879 / 0.558 against 0.880 / 0.943 on his alignment; bar FAILS): whole gene bodies split
  finer than his intron alignment, so for core-duplicon families give the stage an intron-only FASTA. About 1.7 min
  per assembly per family for the search.
  Introns only, and one index for all families (row 2561, pre-registered, both opt-in): `RUSTLE_TREES_INTRONS=ANNOT.gtf`
  (or GFF3; exon lines on the reference) keeps of each copy only its introns: the reference region minus the exons of
  any transcript, carried to the copy through the alignment that found it (a region without annotated exons, such as
  the retrocopy RBM8B, is kept whole). `RUSTLE_TREES_INDEX_DIR=DIR` builds one minimap2 index per assembly and uses it
  for every later family: same copies, search 0.33 of the time (33 s instead of 99 s per assembly), at about 25 min of
  building once and 8.8 GB per assembly. Groups against Ren's tables with introns: TBC1D3 0.885 / 0.947 (whole genes
  0.879 / 0.558; holds), RBM8 exact, GOLGA8 0.868 / 0.546 against 0.796 / 0.639 on his alignment (recall under the
  floor, bar FAILS): more precise, split finer. His cut to the region shared by the CHM13 genes is not ported.
  Tree from the copies' variation graph (rows 2571 / 2572, pre-registered, both FAIL, closed; nothing in the stage):
  minimap2 + seqwish graph of the copies, columns read from the graph, neighbour joining. With substitutions from
  `vg deconstruct` (row 2572) RBM8 is exact, GOLGA8 0.494 / 0.513 and TBC1D3 0.495 / 1.000 against the stage's
  0.868 / 0.546 and 0.885 / 0.947: the graph shows 0.30 and 0.65 of the substitutions MAFFT's alignment shows.
  `vg deconstruct` does write a valid VCF of the copies against the CHM13 copies (workspace `r2572_snarl_trees`).
  FOR LATER, not tested as a rule (user 2026-12-21): neighbour joining (p-distance) on the stage's own MAFFT alignment
  in place of IQ-TREE. A control of row 2571 without a bar, on three families the stage's rules had already seen
  (`r2571_graph_trees/gtree.py --nj`, products `m_*`). Pair precision / recall against Ren's clade tables:

  | family | `var` cut, IQ-TREE | `var` cut, neighbour joining | `ref` cut, IQ-TREE | `ref` cut, neighbour joining | splits that differ |
  |---|---|---|---|---|---|
  | RBM8 | 1.000 / 1.000, 2 groups | 1.000 / 1.000, 2 groups | 1.000 / 1.000 | 1.000 / 1.000 | 0.91 (inside the two clades) |
  | GOLGA8 | 0.868 / 0.546, 43 groups | 0.899 / 0.628, 32 groups | 0.678 / 0.729 | 0.419 / 0.982 | 0.50 |
  | TBC1D3 | 0.885 / 0.947, 12 groups | 0.885 / 0.948, 11 groups | 0.838 / 0.986 | 0.495 / 1.000 | 0.48 |

  What it would and would not replace:
  - The variation groups (`var.tsv`) stay close: TBC1D3 nearly the same, GOLGA8 cut into fewer groups (not the same table).
  - The one-group-per-reference-gene cut (`ref.tsv`) gets clearly worse (precision 0.68 -> 0.42, 0.84 -> 0.50): it
    follows the branching order, and neighbour joining joins genes IQ-TREE keeps apart.
  - The trees differ in about half their splits (normalised Robinson-Foulds, last column); no bootstrap values, so
    the low-support flags of the group tables are gone; the dates (`RUSTLE_TREES_CALIB`) were not compared.
  - Time: IQ-TREE is about half the stage, not most of it (TBC1D3 29 of 54 min, GOLGA8 11 of 34 min; the copy search
    and MAFFT stay).
  So at most a fast mode that writes the variation groups only, never a replacement of IQ-TREE. Before even that: a
  pre-registered test on families the stage has not seen, with the dates compared.

## Unspliced paralogs of gene families (2026-11-30, register 2008, 2009, 2013)

### Current state
Default since 2026-11-30 (user). Stage `families` now also writes, for every run, which unspliced loci are intronless
copies of a spliced gene and a second family table in which they sit in that gene's family. The tables the stage wrote
before are unchanged. `RUSTLE_UNSPLICED_MEMBERS=0` turns it off. Nothing downstream reads the new tables yet (open).

### Why
The families stage aligns locus spans. A processed pseudogene or retrogene meets its spliced parent exon by exon, with
the parent's introns between, so the two rarely end up in one family: of the annotated related single-exon / spliced
pairs, 0.04 (A119b) to 0.11 (WTC11 r2) shared a family.

### The rule (`rustle unspliced-members`)
- A locus whose transcripts are all single-exon is aligned (`minimap2 -x asm20 -c -N 50`) to the joined exons of the
  most-reads transcript of every spliced locus.
- It becomes a paralog when one alignment runs across >= 2 exon junctions with the intron absent (no insertion or
  deletion >= 10 bases within 15 bases of the junction), at identity >= 0.80, and the two loci do not overlap.
- Each unspliced locus joins ONE spliced locus (most junctions, then identity) as a leaf, so two families are never merged.
- A locus the stage had in another family of >= 2 loci moves to its spliced gene's family (user, 2026-11-30).

### Products
| file | content |
|---|---|
| `PREFIX.fam.unspliced.tsv` | one row per joined unspliced locus: place, spliced locus, junctions, identity, family, `joined` / `moved`, `from_family` |
| `PREFIX.fam.mingled.tsv` | family, paralog, kind (`family_copy`, `spliced_locus`, `unspliced_member`), `families_stage_id`; new families are named `UM_<spliced locus>` |
| `PREFIX.fam.copies.mingled.tsv` | `PREFIX.fam.copies.tsv` with the unspliced paralogs: a row takes its family of the mingled table, a paralog the stage table lacks gets a row (its locus as one exon). The copies report reads it since 2026-12-14 (row 2409; `RUSTLE_COPIES_UNSPLICED=0` = the stage table alone) |
| `PREFIX.fam.unspliced.d/` | the loci table and the alignments, kept |
| `PREFIX.fam.unspliced.log` | the one-line count |

`PREFIX.fam.copies.tsv` still pairs row by row with `PREFIX.fam.copies.fa` (byte-identical on WTC11 r2). The step runs
twice per `families` call (once in the `famreps` pass). WTC11 r2: 148 of 541 unspliced loci joined 125 spliced loci, 21
moved; families of >= 2 loci 176 in the stage table, 280 in the mingled table.

### Evidence
Row 2008, against the pseudogene-parent truth (CHM13 samples), A119b / WTC11 r1 / WTC11 r2. BOTH BARS FAILED as registered:

| | A119b | WTC11 r1 | WTC11 r2 | bar |
|---|---|---|---|---|
| attachments | 256 | 119 | 148 | |
| judged related | 0.597 | 0.697 | 0.738 | 0.80 |
| the same, pseudogenes with no parent in the truth set aside (post hoc) | 0.80 | 0.89 | 0.91 | |
| related pairs reached (before: 0.039 / 0.080 / 0.111) | 0.382 | 0.954 | 0.991 | 0.50 on A119b |

Row 2009: a containment edge beside it adds nothing (precision down, A119b reach 0.382 -> 0.393); a more sensitive
alignment preset lifts A119b reach only to 0.42. One junction instead of two adds 648 attachments on nothing annotated.

Row 2013, the check for the default (`bench/copies_truth/retro_judge.py`): each joined locus is aligned to every spliced
annotated transcript; RIGHT = the gene of its spliced locus is the best-scoring gene or within 0.98 of it. All three
claims held (bar 0.80):

| sample | used for the rule | right |
|---|---|---|
| A119b | yes | 210 of 242 (0.868) |
| WTC11 r1 | yes | 114 of 118 (0.966) |
| WTC11 r2 | yes | 145 of 146 (0.993) |
| HG002 on its own paternal genome | no | 49 of 51 (0.961) |
| HG002 on CHM13 | no | 109 of 112 (0.973) |
| OR6737 (orangutan) | no | 112 of 122 (0.918) |
| KB3781 (gorilla) | no | 36 of 39 (0.923) |

Pseudogenes with no parent in the truth: 126 of 138 right (0.913, the three rule samples pooled). Moved loci: 87 of 89, and 7 of 7 on HG002's own genome.

### Limits
- The judge uses the same kind of evidence as the rule (sequence alignment). It tests the CHOICE of gene, not that the
  locus is transcribed as a copy of it.
- A119b is the weakest sample, in reach (0.38) and in the judge (0.868).
- Small counts: KB3781 39, HG002 on its own genome 51. That run has no SD table, so its family table is not comparable.
- Not explained: 55 loci join on HG002's own genome against 112 on CHM13.

### Open (user)
Whether `assign` and the family scoring should read `PREFIX.fam.mingled.tsv` (the copies report does, row 2409). A driver test for the switch.

Pre-registrations: `PREREG_retro_edges_2026-11-30.md`, `PREREG_containment_edges_2026-11-30.md`,
`PREREG_unspliced_members_judge_2026-11-30.md`. Workspaces `r2008_retro_edges`, `r2009_containment_edges`,
`r2013_unspliced_members_judge`.

---

<!-- chapter 6: formerly docs/MULTICOPY_MODE.md -->

### Pseudogenes without reads (opt-in stage `pseudogenes`)
The rule above needs reads at the pseudogene. `tools/rustle_pipeline.sh pseudogenes --fasta G --out PREFIX` points it at
the genome instead (register rows 2418 / 2419): the joined exons of each spliced locus's five most-read transcripts are
aligned unspliced (`minimap2 -x asm20`), a place crosses >= 2 exon junctions cleanly at identity >= 0.80, overlapping
places are one cluster named for the best-matching transcript. Products: `PREFIX.pseudogene_places.tsv` (every place,
`expressed` or `silent`, with its parent locus) and `PREFIX.pseudogene_places.gtf` (zero-read models of the silent ones;
a separate layer, never the assembly).

| | A119b | WTC11 r2 | HG002 |
|---|---|---|---|
| parent right | 0.914 | 0.946 | 0.925 |
| places on an annotated pseudogene | 0.927 | 0.940 | 0.934 |
| silent annotated processed pseudogenes of expressed parents found | 0.418 | 0.420 | 0.361 |

Limits: human samples only; about six in ten annotated processed pseudogenes are not reached (cause not examined);
unprocessed pseudogenes are paralogs of the ordinary families. Transcripts of the whole family find no more than the
parent's own (row 2418), so no family graph is used. 2-3 minutes per sample on 68 threads, 20 GB.

With `RUSTLE_PSEUDOGENES_READS=1` and `--bam` (opt-in, register rows 2423 / 2430) the stage also reads the BAM: a
secondary that runs straight through >= 2 of its read's primary introns points at a retrocopy; such places are kept with
>= 10 reads and every secondary under 0.7 of its primary's `ms` (near-tie hits name the wrong parent: right parent 0.05
at >= 0.8). `PREFIX.pseudogene_places.reads.tsv` lists them; silent ones the transcript layer lacks join the GTF
(evidence `pseudogene_reads`). The rule was chosen on A119b and judged on four other samples:

| | WTC11 r1 | WTC11 r3 | WTC11 r2 | HG002 |
|---|---|---|---|---|
| silent processed pseudogenes found, layer -> layer + reads | 0.418 -> 0.636 | 0.408 -> 0.631 | 0.420 -> 0.646 | 0.361 -> 0.569 |
| added places on an annotated pseudogene | 0.926 | 0.910 | 0.927 | 0.917 |
| added places, parent right | 0.927 | 0.924 | 0.927 | 0.889 |

It needs every secondary (`-N 50 -p 0.1`): 0.93-0.97 of these places come from records more than 10 `ms` under the
primary, which a slim BAM drops. The same reading of secondaries does NOT find silent parents of an expressed
pseudogene or silent spliced copies (row 2423: 0.001-0.37 of such places on an annotated gene).

### Relations in one GTF, protein paralogs, retrocopy links in the graph (opt-in, 2026-12-16; no register row yet)
Test bed without reads: the RefSeq annotation of CHM13 as the assembly, with NCBI's pseudogene -> parent table, Compara
pairs, Liftoff copies and an MMseqs2 sequence standard for pairs with no curated truth (the first recall truth for
non-coding pairs); a development and a held-out tenth by relation component. At the defaults the mingled table holds
lncRNA pairs at 0.83-0.95 and pseudogene -> parent pairs (pseudogene >= 300 bases, parent not a small RNA) at 0.33-0.43;
the missed pseudogenes are mostly old copies with no nucleotide alignment to the parent, not copies spanning too few junctions.

| opt-in piece | what it does | evidence |
|---|---|---|
| `tools/rustle_pipeline.sh famgtf` | `PREFIX.relations.gtf`: family_id, family_size, member_kind, parent_locus, retrocopies on every transcript of a family locus (`RUSTLE_FAMGTF_MEMBERS_ONLY=1`: family loci only) | driver test |
| `RUSTLE_PROTEIN_MEMBERS=PROTEINS.faa` with `famgtf` | unspliced loci that joined nothing take the gene of their best protein (`miniprot -S`, above the best reversed protein, cover >= 0.35) -> `PREFIX.fam.protein_members.tsv` | annotated proteins: held-out 0.326 -> 0.429, whole annotation 0.408 -> 0.510, pseudogene pairs supported 0.941 -> 0.936 |
| `rustle graph stage ... --retro PREFIX.fam.unspliced.tsv` | an unspliced paralog is tied to its parent exon by exon, so its path follows the parent's junctions (`retro.tsv`) | paralogs following >= 2 junctions: held-out 101 of 107, A119b de novo 72 of 79; without it 0 |

Limits. The protein search needs TRUSTED proteins: with the longest open frame (>= 100 residues) of each spliced de novo
locus (A119b) only 0.40 of the judged joins are supported, the bad ones from short frames of non-coding transcripts;
`--min-protein 250` lifts that to 0.79 (held-out half of the loci 0.774, bar 0.80: fails) and keeps +0.030 recall.
On the same run the `--retro` links hold: 72 of 79 paralogs follow >= 2 junctions of one parent transcript.
On HG002, never looked at before, the floored search fails outright (22 of 32 judged joins supported, recall +0.011):
closed for open-frame proteins. There the `--retro` links hold again (25 of 27) and the relation GTF passes its check
(every line a line of the assembly, family loci = the table, parent links mutual). miniprot prints only hits within 0.99 of a protein's best score; lifting that
(`RUSTLE_PROTEIN_MEMBERS_ARGS="--outs 0.2 --max-hits 1000"`) raised held-out recall to 0.474 but a quarter of the new
joins on the development panel are unsupported. Tried and failed their bar: smaller seeds for the unspliced step, one
junction with a cover condition, cover alone (+0.028 on held-out, bar 0.03, 0.95 of its joins supported). No default changed.

## Multi-copy mode: assembling the copies of known gene families

### Current state
(2026-11-23, evening) The mode is the copies stage of the default pipeline (user, 2026-11-22; committed 074557f7; the
labels' EM carries the alignment scores since e09fbf02; the sequence count of row 1926 is an opt-in):

```
tools/rustle_pipeline.sh all --bam B --fasta G --out PREFIX          # assemble (--seed-pool good), families, copies, flag
tools/rustle_pipeline.sh copies  --bam B --fasta G --out PREFIX          # the same step alone, after assemble + families
```

Stage `copies` runs stage `multicopy` (near-tie secondaries seed the family copies, floor-1 rescue inside families ->
`PREFIX.multicopy.gtf`, rescued transcripts tagged `multicopy_rescue "1"`, `PREFIX.multicopy.tsv`), then the provenance
labels (`copies_status` expressed / shared / homology_only from the EM over the tied reads; nothing dropped) ->
`PREFIX.copies.gtf`, `PREFIX.copies.em.tsv`, then the family report `PREFIX.copies.families.tsv`, `PREFIX.copies.copies.tsv`.
`RUSTLE_COPIES_SEQUENCES=1` (opt-in, register 1926) adds `PREFIX.copies.sequences.tsv` and the report column `tied_sequences`
(IsoCon's test ported to the genome alignments of the tied reads; sequences, not copies: alleles count).
`RUSTLE_COPIES_EXTEND=0` turns the extension off; `RUSTLE_COPIES_DROP=1` drops the homology_only loci; `RUSTLE_COPIES_EM_WEIGHT=0`
puts the labels back on the counts-only EM (default since 2026-11-23, register 1921: scores inside the EM); `PREFIX.gtf` is never
changed. `multicopy` can still be called alone; with `RUSTLE_MULTICOPY_EQ=1` it also writes tie-adjusted counts and
`PREFIX.multicopy.groups.tsv` (see "Counts and tie groups"; inside `copies` that step is off, the labels replace it).
Validation and every planted number: `COPIES_FAMILY_BENCHMARK.md`.

On the named multi-copy families (mainstays + Y-ampliconic) it models more annotated copies than StringTie, FLAIR and
IsoQuant on six testis samples, at StringTie's junction precision or better. It was confirmed on four samples it was not
designed on (row 1867). Whether a copy modeled from tied reads is expressed: the mode gives the tie group and its range of
expressed copies; the base-level verdicts are still a standalone script.

Goal this serves: `GOAL_multicopy_families_2026-11-19.md`. Pre-registrations with every number:
`PREREG_family_benchmark_2026-11-20.md`, `PREREG_family_by_age_2026-11-21.md`, `PREREG_family_by_family_2026-11-21.md`,
`PREREG_copy_evidence_2026-11-21.md`, `PREREG_multicopy_mode_2026-11-21.md`, `PREREG_copy_psv_2026-11-21.md`.

### What the mode does
1. **Near-tie secondaries seed loci** (`assemble --seed-pool good`): besides primaries, a secondary alignment within 2% of
   the molecule's best alignment score (AS) can start a locus. `assemble` on its own seeds from primaries only (row 1812).
2. **Rescue of copies no two reads agree on** (stage `multicopy`: `rustle multicopy-candidates`, `multicopy-select`, `multicopy-annotate`; `tools/multicopy_rescue.py` is the readable reference):
   - assemble again with the read floor at 1 (`PREFIX.multicopy.d/f1.gtf`);
   - take its spliced transcripts at places `PREFIX.gtf` leaves empty on that strand;
   - run the families stage on `PREFIX.gtf` + those candidates;
   - keep a candidate only when its locus is a copy of a family of >= 2 loci.

Switches: `RUSTLE_MULTICOPY_F1=FILE` reuses a floor-1 GTF of the same BAM and seeding pool. `RUSTLE_MULTICOPY_GATE`
(unset = 0) = 1 adds the pooling-guard bypass of row 1866: 2.4 x the candidates on OR6737, not judged for this mode.

### Counts and tie groups (row 1871)
Identical copies each get the same transcripts, and the assembler's `reads` counts the same molecules at each of them
(72 at each of three TSPY10 copies). The stage therefore runs `rustle eq-classes` (= `tools/eq_classes.py`) on its GTF (ties on minimap2's `ms`,
exact band; `RUSTLE_EQ_WINDOW` for the wide band; `RUSTLE_MULTICOPY_EQ=0` skips the step) and adds per transcript:

| attribute | meaning |
|---|---|
| `reads_placed` | molecules whose best record is at this locus alone |
| `reads_max` | placed + every molecule tied here |
| `reads_em` | tied molecules shared out by EM; sums to the molecules of the group |
| `reads_tieadj` | `reads` x `reads_em` / `reads_max` of the locus (an approximation per transcript) |
| `tie_group`, `tie_group_loci` | the group of loci the reads do not separate, and its size |

`PREFIX.multicopy.groups.tsv`: per group its loci, placed and tied molecules, `min_expressed` (loci with >= 2 placed
molecules, at least 1) and `max_expressed` (all), and the paralogs with their counts.

- A119b: 679 groups, 2,234 loci, between 1,798 and 2,234 expressed. OR6737: 213 groups, 540 loci, 374 to 540.
- TSPY on A119b: one group of 39 chrY loci (29 annotated copies, all 14 IDENTICAL ones), 165 molecules; `reads_em` sums to
  164.7, `reads_max` to 1,443; expressed copies 8 to 39.
- The EM gives 0.0 to a copy with no placed molecule when a tied partner has some (the three identical TSPY10 copies).
  That is one end of the range 0..`reads_max`: quote the group's range, not `reads_tieadj`, for such copies.
- The registered count check failed as written (0.55 of my reference count: it included 79 molecules that score better
  elsewhere); the conservation inside the group is post hoc.
- Cost: 47 min on A119b (the stage goes from 7 to 54 min), 2 min on OR6737.

**Is the EM share right? Tested where the origin is known** (rows 1873, 1874; `PREREG_tied_truth_2026-11-21.md`).
Measure: over tied reads, the mean share a rule gives the copy the read came from.

| test | EM (current) | equal split | |
|---|---|---|---|
| real A119b reads cut in pieces that become tied (297,936) | 0.507 | 0.396 | EM, in 184 of 244 groups |
| planted, every copy 60 reads | 0.279 | 0.337 | equal split |
| planted, one copy 600, others 20 | 0.313 | 0.320 | none |
| planted, half the copies silent | 0.305 | 0.338 | none |

No rule wins by the registered decision: EM stays. With half the copies silent, EM calls 10 of 63 silent copies
expressed and 6 of 70 expressed copies silent; the equal split 25 and 0. Neither identifies a silent identical copy.
The planted count fell outside [`reads_placed`, `reads_max`] for 4-8 of 133 copies (by a few reads): the range is a
guide, not a guarantee.

**Other near-tie cases** (row 1875, planted reads). Gene + processed pseudogene (150 genes, 417 pseudogenes): under `ms`
no read of a gene ties with a silent pseudogene and none is called expressed; under AS 3.1% tie and 1-5 are called.
Tandem pairs tie three times as often as dispersed pairs (0.29-0.31 of reads against 0.10); no alignment runs across
two copies.

**Known flaw, fix proposed, not applied** (rows 1875, 1877). `eq_classes.py` pools every tied record that lies on no
locus into one EM paralog `outside`, which takes tied reads from real copies (any copy the assembly lacks plays that
part). With one `outside` paralog per class: real pieces 0.507 -> 0.542, scenarios 0.279 -> 0.340, 0.313 -> 0.365,
0.305 -> 0.376; expressed copies called silent 15 -> 4, 15 -> 5, 6 -> 1. The tool also feeds stage `eqclasses`: the
change waits for the user.
- These ties are on `ms`; the OWN / TIE ONLY classes below are on AS. They need not agree copy by copy.

**Aligner settings `-p 0.9 -N 1000` change no paralog** (row 1885, `PREREG_minimap_p09_n1000_2026-11-22.md`): on planted
family reads and on the family reads of A119b and OR6737 the same copies are reached and modeled as with `-p 0.1 -N 50`,
with 16-80% of the secondaries. Whole OR6737 (row 1888): only 1.8% of the usual BAM's secondaries are near-tie; `-N 1000 -p 0.5`
keeps 99.7% of them in a 7.0 GB BAM (usual 11.7), `-p 0.8` 98.3%, `-p 0.9` 92.7%, `-p 0.95` 76.7%; named copies, family pairs and
intron chains are those of the usual BAM up to `-p 0.9`. Run directly (row 1894): `-N 50 -p 0.8` gives the usual named copies and
family pairs with 8% of the secondaries (BAM 5.8 GB). Two-pass alignment (`--write-junc`, `--pass1`) changes nothing measurable
and cannot be combined with `--eqx`. `-Y` already puts the sequence in secondary records. The mapping recipe is unchanged (the user's call; one sample).

**Slim mapping mode** (row 1902): `sbatch --export=ALL,MAP_MODE=slim -J TAG genomes/map_reads.sbatch READS` maps with
`-p 0.8 -G 400k` instead of `-p 0.1` (since 2026-12-19, user after rows 2502 / 2503 / 2511; 2026-12-14 to 12-18: `-p 0.7 -G 400k`, those
BAMs erased; before: `-p 0.8`, 200k) and writes `reads/TAG/TAG_slim.bam`. Since 2026-12-19 the sample BAMs on Fritz are slim; the
`-p 0.1` ones are kept as `*_p01.bam`. Row 2502: every default product of `all` agrees >= 0.992 with the `-p 0.1` BAM (OR6737, PTR_mm),
0 exact chains lost; only the opt-in silent-member layers need `-p 0.1`. At `-p 0.8`: 8% of the secondaries, 98.5% of the near-tie
ones, half the BAM, the same named copies, family pairs and transcripts on OR6737. `-G 400k` (longest intron 400 kb; minimap2's default 200k) gains exact
annotated chains +82 / +219 / +95 on WTC11 r2 / OR6737 / PTR_mm and reaches annotated introns > 200 kb (5 -> 129, 9 -> 308,
5 -> 194) at 1.05 x the mapping time; of the long introns in `final.gtf` 0.85 / 0.57 / 0.74 are annotated (row 2415). `--eqx` is kept: assembly, families and this mode do not
read =/X, but stage `flag` (PSV tallies of the missing-copy test) and the base-level copy test do. Do not use a slim BAM for
work that needs low-scoring secondaries: the join census of row 1881, and finding silent paralogs (row 1909: with
`-p 0.1` an expressed gene's reads reach 292 of 417 silent processed pseudogenes, with `-p 0.8` 20).

**The aligner's cap of 50 secondaries is not a limit here.** A119b: 367,525 molecules (1.7%) reach the cap; 8,896 of them
(2.4%) have all records within 2% of the best AS, none on a named-family copy; 81% have at most 5 near-tie records.

### Joins between tandem copies (row 1881, `PREREG_tandem_joins_2026-11-21.md`)
- Near-tied alignments do not join tandem copies more often than ordinary ones on A119b: 0.078% of near-tie records at
  2,319 tandem pairs cover both genes, 0.74% of untied primaries; ordinary neighbours 0.23%.
- On planted reads with no readthrough, secondaries do join loci (3.5% of molecules have such a secondary; primaries
  1-2 reads), and Rustle writes 1 and 0 joined transcripts with secondaries, 0 with primaries; StringTie 0.
- A119b, distinct transcripts joining a tandem pair: Rustle 13 (primaries), 15 (secondaries), StringTie 49.
- Known error of the mode: `DN_chr5_17456902_1`, one 113 kb single-exon model over the TAF11L array (946 reads), made
  by near-tie secondaries covering an array of single-exon copies end to end. Open.

### Why each half is there
| finding | row | number |
|---|---|---|
| With primaries only Rustle models fewer named copies than StringTie | 1859 | A119b 93 against 107 of 110 |
| The loss is at seeding, not at a filter | 1861 | copies flat across stages (91 -> 93; with secondaries 122 -> 123) |
| Secondaries recover the youngest families, by an amount that falls with age | 1858 | A119b pair recall: human-specific 0.588 -> 0.853, great ape 0.667 -> 0.733, Old World monkey 0.540 -> 0.573, older 0.223 -> 0.216 |
| Genome-wide, secondaries cost family-pair precision | 1858 | A119b 0.841 -> 0.650, OR6737 0.271 -> 0.090 |
| Some copies have own reads and no transcript: every read on a different intron chain | 1863, 1865 | 13 of 14 such copies; PLA2G4B 22 reads, 22 chains |
| The one-read tiers do not fix it; floor 1 everywhere costs junction precision | 1865 | 1-2 of 14 copies; A119b 0.49 -> 0.39 |
| Floor 1 only at empty places fixes it | 1865 (post hoc), 1867 | 11 of 14 copies; confirmed on unused samples |
| Genome-wide the rescued transcripts are rarely annotated, hence the confinement to families | 1867, 1869 | chain precision 0.03-0.10 against 0.18-0.37; confinement keeps 9-11% of them and 83 of 90 copies |

### Result on the named families
Copies with a spliced transcript / junction precision (share of introns on annotated exon boundaries).
Families: human `MAINSTAYS` + `YAGS` on A119b, `GGO_MAINSTAYS` on OR6737 (the families of `rustle pair-score --tools`), the nineteen
of both lists found in each ape RefSeq GFF by symbol or description (`r1867_multicopy_judge/targets.py`).

| sample | Rustle, primaries only | Rustle, secondaries | mode (stage) | StringTie | FLAIR | IsoQuant |
|---|---|---|---|---|---|---|
| chimp testis | 94 / 0.81 | 129 / 0.81 | 155 / 0.76 | 121 / 0.73 | 89 / 0.70 | 81 / 0.80 |
| bonobo testis | 86 / 0.79 | 139 / 0.77 | 177 / 0.72 | 126 / 0.74 | 86 / 0.70 | 95 / 0.79 |
| Bornean orangutan testis | 165 / 0.77 | 176 / 0.74 | 182 / 0.73 | 173 / 0.66 | 165 / 0.50 | 158 / 0.81 |
| Sumatran orangutan testis | 135 / 0.79 | 174 / 0.75 | 187 / 0.73 | 167 / 0.70 | 152 / 0.55 | 129 / 0.80 |
| the four together | 480 / 0.785 | 618 / 0.760 | 701 / 0.732 | 587 / 0.699 | 492 / 0.561 | 463 / 0.801 |
| A119b, human testis (development) | 93 / 0.57 | 123 / 0.49 | 126 / 0.49 | 107 / 0.47 | 98 / 0.35 | 85 / 0.65 |
| OR6737, gorilla testis (development) | 25 / 0.61 | 27 / 0.58 | 34 / 0.66 | 28 / 0.59 | 23 / 0.55 | 23 / 0.56 |

Rows 1859, 1861, 1867, 1869. The largest gains over StringTie are TSPY, RBMY and NPIP. Behind StringTie: TBC1D3 on bonobo
and Sumatran orangutan, GOLGA8 on bonobo, by one or two copies.

### Is a modeled copy expressed
A secondary alignment places one read on every near-identical copy, so "modeled" is not "expressed". Two standalone
scripts on the named families (not in the stage):

**By alignment score** (`r1863_copy_evidence/ev2.py`, `tiegroups.py`; row 1863). A copy is OWN (>= 2 spliced molecules
score best there alone), TIE ONLY, or BORROWED (its reads score better elsewhere). A119b, mode's assembly: 85 OWN,
38 TIE ONLY, 9 BORROWED; expressed copies between 88 and 123. TSPY 6 to 32: the same ~200 molecules lie on every copy.
OR6737: all 36 OWN. Fifteen copies found with primaries only are TIE ONLY too: any tool reporting them rests on the
aligner's arbitrary primary.

**By bases that distinguish the copies** (`r1870_copy_psv/psv.py`; row 1870). Per copy: reads that match it at a base
where they mismatch every other family copy they align to (support), the reverse (contradiction), and copy pairs no
shared read tells apart (identical). Calibration on A119b: 81 of 85 OWN copies are SUPPORTED (95%); OR6737 29 of 36.
The 38 TIE ONLY copies: 7 SUPPORTED (BPY2B, CT47A5, CT47A6, HSFY1, HSFY2, two XAGE1A), 14 IDENTICAL (all TSPY: no
sequence-based method can separate them on these reads), 17 not needed (12 TSPY, CT47A1-4, XAGE1B). All copies:
88 SUPPORTED, 14 IDENTICAL, 19 not needed, 2 unresolved.

These are read-derived paralogue-specific positions, not a PSV catalogue: only positions under reads, substitutions only,
never checked against an alignment of the copies. "Not needed" is not proof of absence (TSPY2 has 12 own reads by score
and lands there).

### StringTie and secondary alignments
CORRECTED 2026-11-25 (`docs/MULTIMAPPERS_ACROSS_ASSEMBLERS_2026-11-25.md`): in long-read mode StringTie DROPS secondary and
supplementary alignments before its splice graph (`rlink.cpp:713`); they only move bundle boundaries, which is why on chimp
testis the output differs slightly (62,418 transcripts with them, 62,494 without, 61,268 shared; named families identical;
row 1870), and on planted reads not at all. FLAIR, IsoQuant and bambu were checked the same day, in source and by running:
none uses a secondary alignment; all four give the same assembly with and without them.

### Planted truth across tools (`COPIES_FAMILY_BENCHMARK.md`; rows 1917, 1918, reads with ragged ends)
- Isoforms: Rustle reproduces the most of the genome-based tools at every coverage (0.82 against 0.66-0.82 at 60 reads
  per copy, 0.67 against 0.31 at 3; gorilla's own families 0.96-0.98 against 0.85-0.94).
- Copies: near-tie secondaries add expressed copies only at about 3 reads per copy (the mode 125 of 133, StringTie 95);
  from 5 reads up every tool reaches them. On copies with ordinary introns Rustle finds 267 of 267; it misses
  single-exon models and lift-over models with non-canonical introns.
- False copies: taking every near tie gives 24 false units with half the copies silent, the other tools 9-16, the mode
  with the EM test 3. The default labels instead of dropping: 86-92 units available against 75-76, 0-2 expressed units
  mislabelled.
- The earlier planted numbers (rows 1903-1911) were made with reads whose ends coincide, which Rustle counts as
  duplicates; they are superseded for Rustle against other tools.
The table of real samples above counts copies modeled; it does not show them expressed.

### Wording
Supported, real samples: "On known multi-copy families Rustle's multi-copy mode has transcripts at more annotated copies
than StringTie, FLAIR or IsoQuant run on the same alignments (701 against 587 for StringTie over four ape testis
samples), at equal or better junction precision. Within Rustle the gain comes from near-tie secondaries seeding loci."
Supported, planted reads: the three statements of `COPIES_FAMILY_BENCHMARK.md` (most isoforms; fewest false copies with the
provenance test; most paralogs available with labels), and copies gained at about three reads per copy.

Not supported:
- "more expressed paralogs" / "the extra copies are expressed": give the label (`copies_status`), the tie-group range or the
  base-level verdicts.
- "Rustle finds more copies" in general: on planted reads only at very low coverage.
- "Rustle by default with primaries only": on real samples it is behind StringTie on these families (480 against 587).
- "StringTie uses secondaries" (this file said so until 2026-11-25): in long-read mode it drops them before building; they only move bundle boundaries. Say "none of the four comparison assemblers uses a secondary alignment as evidence".
- "better families than every tool genome-wide": row 1855 failed its bar on OR6737 recall (0.320 against StringTie 0.353),
  and with primaries only StringTie leads the human-specific pairs on A119b (0.658 against 0.588, row 1857).

### Limits
- A copy counts with any spliced transcript mapped to it, complete or not; annotated copies only.
- The rescued transcripts are single-read chains: 3-7% of their intron chains are in RefSeq.
- The four ape samples judged the unconfined candidate (row 1867) and then checked the confined stage (row 1869): the final
  code has no sample it has not seen.
- The expressed-or-not scripts ran on A119b and OR6737 only; reference copies are CHM13's, not the sample's; indels unscored.
- A119b and OR6737 were development samples for the family definition and for this mode.

### Tried and not adopted
- `RUSTLE_MULTICOPY_MONO=1` (row 1919, opt-in, off): single-exon models of a floor-free run kept only as copies of a
  family of >= 2 loci (`multicopy_rescue.py candidates --mono`, driver env `RUSTLE_POLISH_MONO_QUANTILE`). Planted
  gorilla: expressed single-exon copies 101 -> 119 of 147 (FLAIR 146). Real OR6737: the 728 rescued models are on an
  annotated exon 13% of the time against 56% for the default's single-exon models. Family membership does not pick out
  real single-exon genes. `PREREG_mono_family_rescue_2026-11-23.md`.
- Pairwise decisive-read verdicts (`tools/copy_verdicts.py`, row 1904): 42 -> 40 false copies; the joint EM test is used.
- Restoring the single-exon models a primaries-only assembly passes (row 1920, `multicopy_rescue.py mono_primary`):
  closes the planted gap (119 of 147 against 98), but real libraries have almost nothing to restore (OR6737 one model;
  A119b 224, 6 annotated). Not built. The single-exon gap to FLAIR on planted reads is a benchmark figure.
- Overruling minimap2's choice from the read itself (rows 1922, 1923): its wrong calls are exact ties identical in
  every tag; error-aware re-scoring moves nothing on KB3781 and harms HG002. Closed.
- A variant counter of my own (`sample_psv.py`, row 1924) and running IsoCon on the tied groups (`isocon_groups.sh`,
  row 1925): superseded by the ported test of row 1926.

### Open
- The sequence count (`RUSTLE_COPIES_SEQUENCES=1`) on real reads: HiFi errors, no truth; alleles against copies (row 1927);
  a sample that lacks or gains a copy.
- Isoform precision with near-tie secondaries; strongly supported non-canonical junctions; the EM test's one to two
  units and its brittleness at two-read loci on real data.
- One unused real testis sample for the final code; the extension's run time on human (A119b three pools: 2.4 h).
- Known error: `DN_chr5_17456902_1`, a 113 kb single-exon model over the TAF11L array made by near-tie secondaries (row 1881).

### Alignment scores inside the EM (row 1921, 2026-11-23): confirmed, small, the default
The default EM of the labels is counts-only: the `ms` scores decide which loci a read is exactly tied between, and a read
with a unique best is placed outright. `rustle em-label --weighted 1` makes every alignment within 10 `ms` a candidate with
weight exp(-gap) and lets abundance x weight share the read. On planted human families it removes one silent unit wrongly
labelled `expressed` per run on average (five seeds 23 -> 21 mislabelled silent units, three unseen seeds 12 -> 9) and
changes no expressed unit, the 10-fold unequal-expression scenario included; gorilla unchanged. A softer weight (T = 5)
demotes real expressed units and is rejected. What it does not touch: silent units labelled `shared`, which are exact
ties over the whole read. DEFAULT of stage `copies` since 2026-11-23 (user); `RUSTLE_COPIES_EM_WEIGHT=0` = the counts-only EM
(benchmark runner: `COPIES_EM_WEIGHT`). Planted results quoted before this date used the counts-only EM.
On real gorilla OR6737 (no truth) it changes 18 of 18,868 `expressed` loci to `homology_only`, all with 1-4 reads; a
locus with exactly two reads and a similar relative one substitution away is where it is brittle.
`PREREG_weighted_em_2026-11-23.md`.

### Sequences among copies the reference cannot separate (row 1926, opt-in)
`RUSTLE_COPIES_SEQUENCES=1` runs `rustle recurrence-test` on the stage's assembly, BAM and score table:
loci joined by exactly tied reads form a group; its tied reads are read at loci of the group, split by intron chain;
differences from the reference that recur are candidate sequences; IsoCon's statistical test (reads carrying every
separating variant, per-read error probabilities, Raghavan's bound, iterative merge at 0.01) decides which are real.
-> `PREFIX.copies.sequences.tsv` and the column `tied_sequences` of the report. On planted samples with per-copy variants
the count is exact in 0.80 of (unit, isoform) cells on unseen seeds, against 0.57 for IsoCon on the same groups and
0.50 for the best constant; with no variants it never over-counts. It counts sequences: two alleles of one copy are two,
and on a planted heterozygous sample the count is exact on haplotypes in 0.53 of cells and over-counts copies in 140 of
199 (row 1927); it never says which copy. Real OR6737: 392 sequences at 194 loci, 116 of 379 families.
Real samples with both haplotypes (rows 1928-1931): the non-reference sequences are in the individual's own DNA for
476 of 648 on HG002 (0.735; 0.15 nowhere; hypervariable loci such as the immunoglobulin lambda locus are not tested and
are listed in `PREFIX.copies.sequences.skipped.tsv`) and 52 of 107 on KB3781 (0.49; 0.44 nowhere, unexplained and specific to
that sample). Read the column as recurrent sequences with that confirmation rate, not as copies. On a deep human
library the test adds about an hour.
`PREREG_isocon_port_2026-11-23.md`.

### One floor-1 assembly for two stages (row 1937, default since 2026-11-24)
The multi-copy stage takes its candidates from a one-read-floor assembly made WITH the pooling-guard bypass
(`RUSTLE_MULTICOPY_GATE` unset = 1; 0 = before), which is the run the one-read tiers make. Whichever of the two stages
runs second reuses the other's GTF when the recorded settings are equal (`RUSTLE_F1_SHARE=0` = no sharing). Judged on
planted reads (units and labels unchanged; the extra rescued silent units are all `homology_only`) and on OR6737 /
KB3781 (annotated copies 34 -> 37 and 27 -> 28 at equal junction precision; rescued loci 445 -> 1,688 and 161 -> 514).
Saves one whole-genome assembly per sample (about 1.9 h of 5 on HG002). `PREREG_shared_floor1_2026-11-24.md`.

### One pass for the tie-based steps (`rustle tie-table`, 2026-11-24)
The labels and the sequence test both need, for every read with a second alignment within 10 `ms` of its best, the loci
its alignments fall on. That pass over the BAM is now made once, by whichever step runs first, and written as
`PREFIX.copies.ties.tsv.gz` (read, locus, `ms` gap to the read's best, best `ms`, and since 2026-12-07 `primary` = 1 on the
locus of the read's primary alignment: table v4, older tables are rebuilt) with `PREFIX.copies.ties.tsv.gz.placed.tsv`
(per locus, the reads placed there with no rival); both steps take `--ties FILE`, and a table made from other inputs
is ignored and rewritten. The pass stops when the score table's header records another BAM size than the BAM given
(`bam_bytes`; 2026-11-25, after a shared table was overwritten for a reduced BAM). Outputs unchanged (workspace `tie_table_2026-11-24`): labels identical without the table,
while writing it and when reading it, and identical to the stage's earlier tables on OR6737 and KB3781; sequences
identical. Time: labels 142 s (OR6737) / 269 s (KB3781) when they make the pass, 8 s / 7 s when they read the table; the
sequence test 6 s / 11 s reading it, against 157 s / 282 s when it made its own pass.

### Which transcripts a primary alignment carries (default tag, 2026-11-25, register 1952)
Stage `copies` tags every transcript line of `PREFIX.copies.gtf` with `support "primary"` (at least one primary alignment has its
intron chain; for a single-exon transcript, lies inside it) or `support "tied_only"` (none: the transcript rests on
near-tied secondary alignments alone). Nothing is dropped. `RUSTLE_COPIES_SUPPORT=0` switches it off. It costs the provenance
pass over the BAM and writes that stage's tables (`PREFIX.provenance.*`); tool `rustle support-tier`.
Why (row 1952, three fresh planted seeds): at 60 reads per copy the `tied_only` transcripts are 0% exact (0 of 364) and
the `primary` ones have isoform precision 0.80-0.82 at the same recall (whole mode 0.65; FLAIR 0.73-0.77); at 3 reads the
`primary` ones keep 0.59-0.61 isoform recall at 0.81-0.84 precision and the `tied_only` ones add 13-15% of the exact
isoforms at 0.42-0.48. On gorilla OR6737 2,455 of 73,173 transcripts are `tied_only`. Junction precision at annotated
copies cannot tell the tiers apart (a paralog's isoform laid onto a copy has that copy's junctions): do not use it to
argue that `tied_only` transcripts are expressed.

**DEFINITION CHANGED 2026-11-26: contested primaries no longer count; see "The layers without contested primaries" at the end of this file. The numbers in this section are for the definition before.**

**Three layers and their products (user 2026-11-25).** The same step also writes `primary_reads "N"` (primary alignments
that carry the chain) and `layer`: `primary` (N >= 2: stands without tied reads), `tied_support` (N = 1: tied reads lifted
it over the read floor), `tied_only` (N = 0). Products:
- `PREFIX.copies.primary.gtf`: the primaries-only product (layer `primary`). On planted reads it reproduces a primaries-only
  assembly (82 / 69 / 72 exact isoforms at 3 reads per copy against 83 / 70 / 72) without a second run.
- `PREFIX.copies.tied.gtf`: what the near-tied multimappers add (layers `tied_support` and `tied_only`, tagged). At 3 reads per
  copy `tied_support` doubles the exact isoforms (+60 to +74 at precision 0.72) and `tied_only` adds 22-24 at 0.45; at 60
  reads per copy the two hold nothing correct.
- `PREFIX.copies.layers.tsv`: per layer the transcripts, loci and labels, the loci each tied layer adds, and what happens to
  the near-tied reads (in which layer's transcript their primary sits, or why no transcript carries them). Gorilla OR6737:
  of 16,275 near-tied reads 64% sit in a `primary`-layer transcript, 4% in a tied layer, and 25% are carried by no
  transcript (unspliced with no model there, under the read floor, non-canonical junction). Since 2026-11-25 the table
  also looks each such read up at its TIED places (the tie table of the stage): a read whose tied alignment sits at
  another assembled locus is listed apart, and the last two rows give the reads carried at NO tied locus and their share,
  which is the unexplained part (OR6737: 1,523 of 16,275, 9.4%; the primary of a tied read is the aligner's arbitrary
  choice, so counting by the primary alone overstated it at 25%). Described the same day
  (`docs/PREREG_support_tier_2026-11-25.md`, last section): 55% of those have their TIED alignment on an assembled transcript
  elsewhere, leaving 11% of near-tied reads carried at no tied place; the unspliced ones without a model are mostly single
  reads tied between intronic or unannotated places, plus one clear class, intronless copies of ribosomal-protein genes
  tied with their spliced parent (207 reads).

### The EM's share of each tied read (opt-in, 2026-11-25)
`RUSTLE_COPIES_SHARES=1` (or `rustle em-label --shares FILE.tsv.gz`, with the weighted EM) writes `PREFIX.copies.shares.tsv.gz`: one
row per tied read and candidate locus with the `ms` gap and the share of the read the EM gives that locus (shares of a
read sum to 1). OR6737: 14,364 tied reads, 35,088 rows; labels and GTF unchanged by the option. A share is how the EM
divides a read between loci it cannot tell apart, not where the read came from.

### Where each read went (opt-in stage `provenance`, 2026-11-23)
`tools/rustle_pipeline.sh provenance --bam B --fasta G --out PREFIX` (after `assemble`; uses `PREFIX.copies.gtf` when it is
there) writes, with `rustle provenance`:
- `PREFIX.provenance.reads.tsv.gz`: one row per primary alignment: the transcript the read supports and how (exact;
  exact after a junction replacement, old > new; a shorter read of one transcript; a piece of several; unspliced; none
  and why), whether the short-exon repair rewrote it, whether it is a near-tied multimapper, its gene's `copies_status`, and
  for a tied read the sequence it supports.
- `PREFIX.provenance.transcripts.tsv`: the reads behind every transcript by kind, beside the assembler's own count.
- `PREFIX.provenance.family_reads.tsv.gz`: the rows of multi-copy families and near-tied reads.
It is RECONSTRUCTED from the BAM and the assembly: the assembler keeps no per-read record. Exact: the alignment, the
match to a transcript, the rewrite, the tie flag, the label, the sequence. Inferred from the outcome: junction
replacements, and the reason a chain gave no transcript (non-canonical junction; under the read floor; "removed by a
later rule", not resolved further). A tied read is never given a copy of origin.
Check against the assembler's read counts (assemblies from primary alignments; workspace `provenance_2026-11-23`):
planted human families 260 of 267 transcripts equal, all within 10%; gorilla OR6737 55,061 of 68,847 equal (0.80),
67,267 within 10% or one read (0.98), 219 with no read found. OR6737, 4.4 M reads: 0.69 exact, 0.015 exact after a
replacement, 0.035 a shorter read of one transcript, 0.062 a piece of several, 0.055 unspliced, 0.145 none. About one
minute on 72 threads.

### The polishing rules in Python (`tools/polish_rules.py`, 2026-11-24; removed 2026-12-14: the assembler's own `PREFIX.polish_reasons.tsv` below is the exact table, the script is in git history)
A line-by-line port of the assembler's polishing routine (`polish_drop_set_with`, `src/copy_assign_bin.rs`), written to
be read: one short block per rule, in the assembler's order (sub-chain collapse `ism`, single exon inside a spliced span
`ism_mono`, single-exon read floor `floor`, `overlap`, isoform fraction `frac`, retained intron `ret`), and a table naming
the rule that removed each transcript. `RUSTLE_ASSEMBLY_POLISH=none` makes `assemble` write the transcripts before the
rules (it also switches off junction snapping, the 5' rescue and junction replacement, which the assembler refuses
without its polishing: the file is the transcripts BEFORE snapping).
Parity, those steps off on both sides (workspace `polish_parity_2026-11-24`): planted sets 267 = 267 and 301 = 301
transcripts kept; gorilla OR6737 every rule's count equal to the assembler's (sub-chain 58,333; floor + overlap 28,772;
fraction 28,907; retained 2,392), the kept sets equal but for 92 single-exon transcripts removed by the internal-priming
test, a separate rule that needs the reads. One fact the port brought out: the assembler applies its per-gene rules
BEFORE it regroups genes (ids ending `.rgN`, `.fusN`); the script judges each transcript in the gene it had then.
Against a normal run (snapping, spliced share, rescue, replacement on): 70,124 of its 70,181 transcripts are kept by the
Python rules too, which keep 1,566 more.
With the provenance script's options `--unpolished U.gtf --reasons R.tsv` (removed 2026-12-24) the reads whose chain "passed the floor but has no
transcript" get the rule by name: on OR6737 108,044 of 121,013 such reads (frac 96,115; ret 10,928; ism 1,001); 12,969
stay "removed by a later rule". These reasons come from the rules applied before snapping, so they are close, not
exact.
**Exact reasons from the assembler (2026-11-24, user: rebuild the shared binary).** `rustle copy-assign --polish-reasons FILE`
writes one row per transcript the polishing removed (name, contig, strand, exons as they stood when the rules ran,
reads, rule: `spliced_share`, `ism`, `ism_mono`, `floor`, `overlap`, `frac`, `ret`, `mono_primed`, `collapsed_or_other`).
The assemble stage asks for it as `PREFIX.polish_reasons.tsv` (`RUSTLE_POLISH_REASONS=0` = no table; a binary without
the option is detected and left alone) and stage `provenance` reads it. No other output changes: `PREFIX.gtf` and
`PREFIX.final.gtf` byte-identical on a planted set and on OR6737. OR6737: 118,353 removed transcripts, their counts
per rule equal to the assembler's log (sub-chain 58,440; floor + overlap 28,642; fraction 26,782; retained 2,375; plus
spliced share 1,134, internal priming 89, other 891). Provenance with it: of the reads whose chain passed the floor
and has no transcript, fraction 93,534, retained 10,868, spliced share 4,568, sub-chain 943; 11,103 remain unnamed
(their chain was never a transcript: merged by snapping, or removed before the rules).

### Where things are (Fritz workspace `/anvme/workspace/v138da13-rustle`)
| row | directory | what |
|---|---|---|
| 1855 | `r1847_family_benchmark` | one family definition on five tools' GTFs |
| 1857 | `r1857_family_by_age` | recall by duplication age |
| 1858 | `r1858_seed_pool_families` | primaries only against near-tie secondaries |
| 1859 | `r1859_family_by_family` | named families, five tools |
| 1861 | `r1861_multicopy_mode` | stage-by-stage diagnosis, `why.py` |
| 1863 | `r1863_copy_evidence` | own / tie / borrowed, tie groups |
| 1865 | `r1865_multicopy_oneread` | one-read tiers, the post hoc rescue |
| 1867 | `r1867_multicopy_judge` | four unused ape testis samples |
| 1869 | `r1869_multicopy_stage` | the driver stage, confined |
| 1870 | `r1870_copy_psv` | base-level copy evidence, StringTie with and without secondaries |
| 1871 | `r1871_multicopy_counts` | tie-adjusted counts, tie groups, the cap of 50 secondaries |
| 1873 | `r1873_tied_truth_clip` | EM against equal split on real reads cut in pieces (`parents.py`, `score.py`) |
| 1874 | `r1874_tied_truth_sim` | the same on planted reads (`sim.py`, `calls.py`) |
| 1875 | `r1875_tied_truth_cases` | gene + pseudogene, tandem and dispersed pairs (`plan.py`, `cases.py`) |
| 1877 | `r1877_outside_unpooled` | one no-locus paralog per class (`score_unpool.py`) |
| 1881 | `r1881_tandem_joins` | joins between tandem copies in reads, assemblies, planted reads |
| 1885 | `r1885_minimap_p09_n1000` | minimap2 -p 0.9 -N 1000 against the usual settings |
| 1894 | `r1894_minimap_two_pass` | two-pass minimap2, recipe -N 50 -p 0.8 (`arm.sbatch`, `junc.py`, `compare.sh`) |
| 1888 | `r1888_multimapper_limit` | OR6737 realigned whole at four values of -p (`arm.sbatch`, `stats.py`, `compare.sh`) |
| 1903 | `r1903_copies_family_benchmark` | copies benchmark, seven tools on planted reads (old reads); driver checks |
| 1904-1905 | `r1904_copy_verdicts`, `r1905_em_filter` | pairwise verdicts; the EM provenance test |
| 1906-1908, 1911 | `r1906_yag_cases`, `r1907_copies_replication`, `r1908_depth_sweep`, `r1911_label_validation` | units, IsoCon, replication, depth, labels (old reads) |
| 1909, 1910, 1913-1915 | `r1909_silent_members`, `r1910_member_discovery`, `r1913_members_real`, `r1914_read_relatedness`, `r1915_members_blocks` | silent relatives, the paralog layer |
| 1916-1918 | `r1916_isoform_loss`, `r1917_ragged_reads`, `r1918_rerun_ragged` | the read-end artefact and the corrected reruns |
| - | `annot_related` | relatedness annotation of CHM13, NCBI gene_group |

### Which rules use multi-mapping reads: the state on 2026-11-25
Two bands are in use. They are different thresholds on different scores and must not be mixed in wording.

| use | band | status |
|---|---|---|
| Seeding the assembly (stage `assemble` in `all`, pool `good`) | secondary AS >= 0.98 x the read's best AS | default |
| Tie table, labels by the EM, `support` / `layer` tags (stage `copies`) | secondary `ms` within 10 of the primary's | default |
| Distinct sequences among tied copies (`RUSTLE_COPIES_SEQUENCES=1`) | `ms` within 10 | opt-in |
| Relatives list (stage `members`, with `RUSTLE_MEMBERS_REPEATS`) | >= 0.9 of the best score | opt-in; a list of relatives, never paralogs |

Every other rule tried on the secondaries was not adopted:

| rule | row | why not |
|---|---|---|
| Pool `ms` within 10 for seeding | 1942, 1942b | more precise, fewer copies; did not confirm on unused samples |
| Pool of exact `ms` ties only | 1951, 1958 | helps only at high depth; loses true transcripts at 3 reads |
| Pool with the intron allowance | 1953 | harmless on real data, adds nothing correct |
| Pools at 0.95 and 0.90 of the best AS | 1959 | adds transcripts with no read of their own |
| Anchored pools at 0.9 (another session) | 1961 | planted: safe with the intron condition, no true transcript gained; real arms unfinished when this was written |
| Per-read re-placement, error-aware re-scoring | 1922, 1923 | nothing inside one read decides a tie |
| A MAPQ filter | `coin_toss_2026-11-25` | removes every copy that has an identical twin |
| Paralogs or silent copies from secondaries | 1915, 1955-1957, 1960 | secondaries mark homology, not membership or expression |
| Ties from a graph instead of secondaries | 1943-1945 | the graph gives the places, not the band |
| Label `processed_copy_of` (intronless against spliced, >= 0.9) | 1962 | 13.8% of places on a processed copy on A119b, reach 5.4% |
| Seeding in two steps: uniquely placed primaries first, tied reads conditioned on them | 1963 | the unique core has no made-up copy but a third of the isoforms; the conditioned second step loses 3-5 true isoforms and removes almost no made-up copy |

Census behind row 1962 (OR6737, workspace `multimapper_rules_2026-11-25/census.or.txt`, a description on one sample):
105,396 of 4.40 million reads have a secondary at 0.9 or more of the primary's `ms` (7,076 ties, 9,194 within 10,
89,126 below that). Three more patterns were counted and none is a rule: a join of two RefSeq genes has a tied or
near-tied alternative that stays in one gene for 198 of 14,652 reads (1.4%; so read-throughs are not a mapping
ambiguity), an alternative chain inside the same locus exists for about 440 reads, and of 236 tie-partner places on no
RefSeq exon 10 are in the CAT annotation.

#### Two products side by side: unique primaries, and the near-tie pool (2026-11-25, description)
Workspace `two_products_2026-11-25` (job 4509336, `run.sbatch` is the recipe). Product 1 = primary alignments with
mapping quality 1 or more, no secondaries (`samtools view -b -F 0x100 -q 1`, then `assemble --seed-pool primary`; the
assembler has no mapping-quality option). Product 2 = today's assembly with the 0.98 pool. Mapping quality 0 removes
the exact ties only; near ties that are not exact stay in product 1.

| planted sets, seeds 1967-1969 | unique primaries | all primaries | near-tie pool 0.98 | multi-copy mode |
|---|---|---|---|---|
| all expressed, 60 reads: exact isoforms of 239 (precision) | 108 (0.86-0.89) | 195-197 (0.81-0.83) | 197 (0.65-0.66) | 197 (0.65-0.66) |
| half silent, 60 reads: exact isoforms (precision) | 56-57 (0.85-0.89) | 102-106 (0.62-0.65) | 103-105 (0.42-0.49) | 103-105 (0.42-0.49) |
| half silent: silent copies with a transcript, of 63 | 0 / 0 / 0 | 23 / 25 / 24 | 44 / 47 / 39 | 45 / 48 / 40 |
| all expressed, 3 reads: exact isoforms (precision) | 44-47 (0.90-0.96) | 70-83 (0.92-0.95) | 137-148 (0.77-0.82) | 162-168 (0.73-0.76) |
| all expressed, 3 reads: expressed copies found, of 133 | 47-50 | 73-82 | 110-113 | 128 |

Real OR6737: 11,291 of 4,409,946 primaries have mapping quality 0 (0.26%; 42% in the planted sets). Transcripts 68,640
(unique primaries), 68,847 (all primaries), 70,181 (pool 0.98), 71,443 (mode). Annotated copies of the four named
families modelled / junction precision: 25 / 0.61, 25 / 0.61, 27 / 0.58, 34 / 0.66.
Reading: on planted families product 1 has no made-up copy and about half of the isoforms; on a real sample it is the
all-primaries assembly within 0.3%, because exact ties are rare there. The near ties earn their place at low depth
(3 reads per isoform: 2 to 3 times the exact isoforms of either primaries product).

#### The depth effect on real reads (row 1964, 2026-11-26)
OR6737 and KB3781 downsampled to 5 / 10 / 25%, truth = the full-depth primaries-only assembly
(`PREREG_real_downsample_2026-11-26.md`). The 0.98 pool adds 0.3-0.5% confirmed chains at every depth, and 0.52 / 0.51
of what it adds is confirmed at 5%, 0.29 / 0.30 at 25% (primaries themselves: 0.90-0.92). The mode adds 2.8% / 1.2% at
5% and 1.0% / 0.5% at 25%, a third to a sixth of it confirmed. The planted "two to three times the isoforms at 3 reads"
is a statement about multi-copy families, not about a whole sample.

#### The layers without contested primaries (default since 2026-11-26, user)
The primary alignment of a read with a rival within 10 `ms` was placed by the aligner's tie-break. It no longer counts
as primary support: `primary_reads "N"` is the number of UNCONTESTED primaries that carry the chain, the new attribute
`contested_primaries "M"` holds the ones set aside, and the layers follow N as before (`primary` N >= 2, `tied_support`
N = 1, `tied_only` N = 0). A transcript that only contested primaries carry is now `tied_only` and is written to
`PREFIX.copies.tied.gtf`. Since 2026-12-14 (user, row 2402) every transcript also carries `own_chain_reads "N + M"`: the primary
alignments at the copy that show exactly its intron chain, contested or not. At thinly covered copies (reads thinned to 3
per copy, gorilla OR6737 / KB3781, truth = the copy's full-depth assembly) transcripts with `own_chain_reads` >= 1 are the
copy's own 0.64 / 0.68 of the time and keep 0.94 / 0.90 of the true chains the mode finds; with 0 they are a relative's
about six times in seven. A tag, nothing is dropped; gorilla and one depth only. The assembly itself is unchanged: same transcripts, other tags. Tool
`rustle support-tier` (with `--reads`, as the stage calls it); check in workspace
`contested_primaries_2026-11-26` (job 4509358; self-tests and `cargo test` pass).

| | layer `primary` before | layer `primary` now |
|---|---|---|
| OR6737: transcripts / loci | 68,657 / 19,097 | 68,121 / 18,860 |
| OR6737: tied_support / tied_only transcripts | 1,133 / 1,653 | 874 / 2,448 |
| OR6737: annotated copies of the four named families (junction precision) | 25 (0.58) | 21 (0.59) |
| planted, half silent, 60 reads: made-up units | 8 / 11 / 6 | 0 / 0 / 0 |
| planted, half silent, 60 reads: exact isoforms (precision) | 102-105 (0.64-0.65) | 32-34 (0.81-0.92) |
| planted, all expressed, 60 reads: exact isoforms (precision) | 196-197 (0.81-0.83) | 65 (0.83-0.88) |
| planted, all expressed, 3 reads: exact isoforms (precision) | 69-82 (0.93-0.95) | 25-31 (0.86-0.97) |

What this changes in the wording: on a real sample 0.37% of the primaries are contested and the `primary` layer loses
536 transcripts and 237 loci (0.8% and 1.2%). In multi-copy families the layer is now the part no tie-break touched:
no made-up copy on planted reads, and a third of the isoforms. The tied layers are no longer "almost all wrong": at 60
reads `tied_only` held 0 exact isoforms of 58 before and holds 130 of 224 now (seed 1967), because true isoforms of
copies with an identical twin sit there. Row 1952's sentences about the tied layers describe the definition before.

#### The rescue with a read of its own (DEFAULT since 2026-12-21, user; `RUSTLE_RESCUE_OWN_READ=0` = before; rows 2573 / 2582)
The one-read rescue is the only place of `all` that still seeds with the pool AS >= 0.98 x best. Traced to HG002's own
genome, 0.29 of its transcripts are real (401 of 1,395 the truth decides); 0.16 of those only the AS pool adds; on planted
reads none of 272 is an exact isoform. Seeding the rescue with `ms` within 3 (`all --seed-pool own`) is not enough (0.64).
Since that date a rescued transcript stays in `PREFIX.copies.gtf` only when at least one uncontested primary read shows
its chain (`primary_reads` >= 1); the rest go to `PREFIX.copies.rescue_unsupported.gtf`. Since 2026-12-22 the rule is applied before the read classes, the PSV column and the merged counts, so those tables, `PREFIX.copies.layers.tsv`, `PREFIX.copies.em.tsv` and the report columns `psv_label`, `reads_shared`, `reads_contested` do not count the moved loci (a moved locus is no place for a read); the tables of stage `provenance` and the tie table still list them. Then 0.81 of the kept ones are
real (ordinary two-read transcripts at family loci: 0.80 by the same truth), the rescue adds no false copy on planted
reads, and of the annotated copies the rescue gains it keeps 6 of 6 on KB3781, 8 of 10 on OR6737, 2 of 9 on A119b and
3 of 21 on HG002. A second individual (a Sumatran orangutan's reads on the Bornean orangutan genome, truth on its own
genome) repeats it: 0.41 of all rescued transcripts real, 0.78 of the kept ones (ordinary two-read transcripts 0.79),
0.30 of the ones moved out. A third (the Bornean orangutan's reads on the Sumatran genome): 0.21 of all rescued real, 0.67
of the kept ones (ordinary two-read transcripts 0.84), 0.11 of the ones moved out. The registered bar (0.90) is met in no
individual, and a stricter cut (own read leading by more than 100 `ms`) failed on the third (0.80). The moved
transcripts are kept in their own file for inspection. Runs made before this date keep them.

#### The group of a rescued transcript (DEFAULT since 2026-12-22, user; `RUSTLE_RESCUE_GROUP=0` = off; rows 2591 / 2592)

A rescued transcript that stays in `PREFIX.copies.gtf` carries `rescue_group "GENE,GENE"`: the assembled, not rescued loci
under the other alignments of the reads that show one of its junctions (`.` = none). `PREFIX.copies.rescue_groups.tsv` has
one row per rescued transcript. Read it as "this locus or one of its group is expressed". Read origins on the individual's
own genome, five individuals mapped to another genome: the locus alone is right for 0.64-0.81 of these transcripts, the
locus or its group for 0.92-0.96 (bonobo on chimpanzee and chimpanzee on bonobo, not used before: 0.960 / 0.959 against
0.787 / 0.644). The written groups use every read of the transcript and are a little larger than the measured ones (median
1 / 3 other loci on those two samples, measured 0 / 2). For the rescued transcripts without a read of their own the
group claim fails its bars (0.81-0.90, row 2591); they stay in `PREFIX.copies.rescue_unsupported.gtf` without a group.
One pass over the BAM (`rustle rescue-group`, 4-40 s on BAMs of up to 40 GB).

### Counts per gene and per merged gene (default product of `copies`, 2026-12-06; user)
`PREFIX.copies.merged_counts.tsv` (`rustle merged-table`, mmquant's table; `RUSTLE_COPIES_MERGED_COUNTS=0` = off). A read counts
for the gene of its primary alignment. Only a SHARED read (an identical alignment at another locus, `read_class.py`) is
counted for the merged gene `A--B`; a contested read stays with its primary and is tallied in `reads_contested`. A score
band is not the criterion (user 2026-12-06: a place within 10 of the best score is no reliable sign of ambiguity). With
an annotation (`--gff` or names) a locus takes the name of the annotated gene sharing most of its exon UNION, so rows are
comparable between samples (`rustle merged-join`). Since 2026-12-07 a read of the tie table without a class counts at
the locus of its primary (column `primary`); before, a read whose primary is on no locus was counted at its secondary's,
and about 1,600 reads per sample at several loci were not counted.

### Counts per group of near-identical copies (default product of `copies`, 2026-12-23; user; rows 2613, 2615)
`PREFIX.copies.group_counts.tsv` (`rustle group-counts`; `RUSTLE_COPIES_GROUP_COUNTS=0` = off): one row per group. A group = members of one family
whose transcripts are linked at >= 0.99 identity over >= 0.8 of the shorter (an indel counts as one difference). Every primary read counts once, for the
group of the member holding at least half of its bases. **This is the amount to report for copies this similar**; it needs no annotation and no panel.
Columns: `copies`, `reads`, `family_reads`, `share` (of the family), `loci`. Units within 10 % of a known amount (planted reads, four apes, copies with a
partner >= 0.995 identical):

| counted as | reads of the genome's own individual | reads of another haplotype |
|---|---|---|
| each copy alone | 0.33 | 0.18 |
| split where >= 2 PSVs separate the copies | 0.91 | 0.60 |
| groups (this table) | 0.95 | 0.82 |
| each copy, only reads that lead by >= 10 (expressed copies) | 0.23 | 0.16 |

`RUSTLE_COPIES_EXPRESSED=1` (opt-in) adds `clear_reads`, per copy in the order of `loci` the reads that lead by >= 10 over every other place, and `expressed`,
the copies with >= 3 of them. Such a copy was truly expressed in 975 of 1,002 cases on the reads' own genome, in 349 of 426 on another haplotype: firm only when
the genome is the sample's own. About 6 in 10 expressed copies have no such read, so a missing mark says nothing and the number is not an amount.
The opt-in table below differs: it groups every locus tied reads touch and leaves a read that fits several groups at the family; it was not judged in these rows.

### Expression of families (opt-in, `RUSTLE_COPIES_CLUSTERS=1`, 2026-12-21; user; row 2587)
`PREFIX.copies.family_expression.tsv` (`rustle family-expression PREFIX`, no pass over the BAM): reads and CPM per family and per
group of near-identical copies (spliced sequence >= 0.99 identical). Every read counts once. The rule is the merged counts' one: only
identical places are ambiguous, a contested read stays with its primary. A read whose places span groups counts for the family alone
(`unresolved`). `reads_clear` = no near-tied place outside the row (the 10-point lead of Guitart 2024 between groups, adapted to one
reference), a lower bound. A group of N loci says "one of N". Planted reads (three seeds; equal, half silent, one copy four times the others):
families within 10 % in 147 of 147 rows; groups in 0.83 of 385 (bar 0.85 FAILS; nearly all misses are undercounts); single loci by
primary 0.57. Planted reads equal the reference: real reads are harder. CPM is per million reads at any locus of the run.

After stage `placed` the table also has one row per sequence the reads carry and the genome lacks (level `read_only`): a copy OR an allele.

### Families between samples (`rustle family-compare`, 2026-12-22; user; row 2588)
Loci, families and read-only sequences are defined once on the pooled reads; every sample's BAM is counted on them. After the pooled
run: `rustle family-compare PREFIX design.tsv OUT_DIR [--contrast B:A]`; design.tsv = `sample condition bam [covariate ...]` (all commands: head of `src/bam_tables/family_compare.rs`). Products: `counts.tsv`, `family.tsv` (fold change of the family, optional covariates such as the donor), `shares.tsv` (share of each
group and read-only sequence inside its family, with `seen_in`).
- Planted (3 seeds, 3 v 3, read errors 0.1 %, no tied copies): counts exact, 15 of 15 family changes and 11 of 11 share switches called, no false call.
- ENCODE, lung v right atrium, two donors: 7 of 180 families, 0 with swapped labels; with the donor as covariate 35 and 0.
- Read-only sequences seen again in the donor's other tissue 0.97, in the other donor 0.89: the planned margin (0.15) FAILS, many are shared by
  both donors. At HLA-C each donor has its own (1,801 reads v 1; 608 v 4): alleles. One seen in a single person is genotype, not expression.

### Is a read-only sequence an allele or an extra copy? (2026-12-22; user; row 2589: tried, NOT added)
Looked up in both assembled haplotypes of 30 other people: own locus = allele, a place CHM13 lacks = extra copy, otherwise undecided.
- A given label is right (HG002 24 of 24, all alleles; copies removed by hand 35 of 35 calls), but only 0.63 of HG002's sequences get one and
  only 0.40 of the removed copies are recognised (bar 0.60). HG002 on CHM13 has no true extra copy to judge the claim on.
- "Best match at another place" is not enough for "extra copy": the place is often a locus CHM13 has too (FAM86C2P, KRT16P1): an allele of that locus.
- Examples: allele = HLA-C `PLACED_13`, own locus in 12 of 12 haplotypes that carry it. Extra copy = the ZNF302-region copy taken out of CHM13 by
  hand, 58 of 58. Undecided = HG002 `PLACED_36` (chr2:91.81 Mb), in no haplotype. A trap: haptoglobin `PLACED_2`, 1,715 bp more inside HP (fits
  the HP2 allele), a segment and not a gene copy.
- So a `read_only` row stays "a copy OR an allele". Main cause of the misses: `placed` writes the exon differences into the relative's introns.
- The between-sample comparison holds with near-identical copies (0.5 %, 0.2 %, identical) and 0.5 % read errors: family counts 378 of 378, read-only
  counts 330 of 342 after a mend (one sequence found at two identical copies is now one row; before, its reads were dropped).

### Allele or extra copy, looked up by exons only (2026-12-22; user; row 2590: HOLDS; opt-in `RUSTLE_PLACED_PANEL`)

**Question.** A read-only sequence (`PLACED_i`) is a sequence the reads carry and the genome lacks. Is it an allele of a locus the genome has, or a copy the genome lacks?

**Why row 2589 fell short.** It searched the genomic form of the sequence in other people's assemblies. Stage `placed` writes a copy's exon differences into the introns of its relative, so the true copy, which has introns of its own, matched only in pieces (recall 0.40).

**Method (workspace `r2590_exon_labels/`: `exons.py`, `judge.py`, `panel.sbatch`, `chain.sh`).**
1. Query = the spliced sequence: the exon blocks of the cluster read that covers most linked sites (CHM13 bases), with the cluster's linked substitutions written in.
2. The query is searched in 60 assembled haplotypes of 30 other people with `minimap2 -x splice:hq` (introns are free). A hit carries the sequence when it covers >= 0.8 of the linked sites and matches >= 0.9 of those.
3. Each hit's place is carried to CHM13 through 200 kb flanks (`minimap2 -x asm5`). The place is the sequence's own locus, another CHM13 locus, or a place where CHM13 has nothing. A missing piece inside the sequence's own locus span counts as the own locus (the haptoglobin HP2 case).
4. One vote per haplotype (best hit). `allele` = >= 0.8 of the votes at a locus CHM13 has; `extra copy` = >= 0.8 at a place CHM13 lacks; at least 2 votes; otherwise `undecided`.

**Data.** HPRC Kinnex RNA of lymphoblastoid cell lines, three people drawn at random (seed 2590) from 197 with RNA and both haplotypes on disk and no earlier use: NA20503 for development; HG00658 and NA20752 judged once. The rule was frozen after NA20503 with no constant changed (`frozen.md5`). Two arms per person: whole CHM13, and CHM13 with one expressed copy per family set to N (about 50 copies; a sequence whose reads sat on a removed copy is a true `extra copy`). Truth elsewhere: where the cluster's reads land on the person's own two haplotypes.

**Result (HG00658 + NA20752 pooled; plan and bars written before the reads were looked at).**

| bar | result |
|---|---|
| M1 labels right >= 0.90 | 58 / 59 = 0.983 holds |
| M2 sequences labelled >= 0.60 | 89 / 143 = 0.622 holds narrowly (0.74 and 0.50 per person) |
| M3 `extra copy` calls right, whole CHM13 | cannot be judged (0 calls, 1 true) |
| M4 `extra copy` calls right, removed copies >= 0.80 | 17 / 17 holds |
| M5 removed copies called `extra copy` >= 0.60 | 17 / 18 = 0.944 holds |
| M6 gain over the genomic query >= 0.10 | 0.944 v 0.778 (14 / 18): +0.167 holds |

Development person NA20503: right 26 / 26, labelled 30 / 40, removed copies 12 / 13 (genomic query 9 / 13). The copies of row 2589 searched again with the exon query, 10 haplotypes, after they had been judged (no bar): 77 / 82 v 33 / 82. Known sequences on the full panel: both HLA-C sequences `allele` (7 / 7 and 12 / 12 votes), haptoglobin `allele` (30 / 30).

**Examples.** `extra copy`: the removed USP6 copy (chr17:5.03 Mb, HG00658), 60 of 60 haplotypes; SRGAP2B (NA20752), 34 of 34. `allele`: AMZ2P1 (chr17:65.8 Mb, HG00658), 57 votes at its own locus and 3 at another. `undecided`: NA20752's removed CCL3L1 copy (26 votes for a place CHM13 lacks, 8 for the own locus: a copy-number-variable gene).

**Where it stays silent.** Of the 50 undecided sequences on whole CHM13, 38 are in no panel haplotype, and 28 of those are not in the person's own two haplotypes either: for these no lookup in assemblies can give a label. Only 2 are undecided because the votes disagree.

**Limits.**
- 18 removed-copy sequences in the two judged people.
- Removed copies are copies nearly every person has. A rare copy gets few votes: the one true extra copy on whole CHM13 (a U2 sequence, chr17:44.1 Mb, NA20752) was in 7 haplotypes, 6 of them at a known locus, and was called `allele`.
- On whole CHM13 nearly every truth is `allele`, so calling everything `allele` scores the same on M1.
- M2 fails on NA20752 alone. Cell lines only. Rule and truth share the step from a haplotype to CHM13.

**In the pipeline (opt-in, user 2026-12-22).** `RUSTLE_PLACED_PANEL=PANEL.txt rustle_pipeline.sh placed ...` (one haplotype FASTA of other people per line) runs `rustle placed-label` after the stage and writes `PREFIX.placed.labels.tsv`: sequence, locus, span, sites, votes (same, other, new, no_place), label. Unset = nothing changes. Run through the driver on HG00658 with the 60 haplotypes: the 71 labels equal the judged ones (2 differ by a vote).

**Run it again.** `sbatch -J r2590P person.sbatch P` (map, families, placed, both arms), then `bash chain.sh P` (queries, panel, truth, labels), then `python3 judge.py score P ...`. Every label with its votes: `all_labels.tsv`.

### Near-identical copies are counted as a group: the Y ampliconic genes (2026-12-22; user; row 2596; `rustle annot-expression`)

**Decision (user 2026-12-22).** No per-copy PSVs from Iso-Seq reads. Reads carry exons only; where the exons of two copies are identical no read can choose, and where they differ the difference is often not fixed across people (annotated NPIP copies in 60 haplotypes: the closest pairs have no difference that holds in every haplotype). The result for such copies is the count of their group.

**Units from the annotation, not from the assembly.** The assembler splits these families (HSFY over five assembled families, TSPY over three), and reads tied across the split were counted at the family level or nowhere. `rustle annot-expression genes` takes the annotated genes of the named families (by name or description, on one chromosome when given); `count` reads the BAM. No assembly is read.

**Group.** Genes of one family linked by either rule: (1) their exon sequences align over >= 0.8 of the shorter at >= 0.99 identity; (2) no read can tell them apart: the gene's transcript (and its 3' 70 %) mapped to the genome like a read has a place with the same `ms` on the other gene. Rule 2 is needed because annotated transcripts of two copies often differ in extent while the genome under them is the same. Human chrY (CHM13): 158 genes, 57 groups; 81 pairs have identical exons.

**Counting** (the rule of the family expression table). A read belongs to the gene its primary alignment covers and to every place with the same `ms`. One group: the group gets it. Several groups of one family: the family alone. A place on no listed gene or in another family: counted nowhere, tallied `tied_outside`. A near-tie (rival within 10 `ms`) stays with its primary.

**Measured** (plan and bars written first; the grouping rule 2 was added after rule 1 alone failed, and judged once on new seeds).

| check | result |
|---|---|
| human testis A119b: reads counted for the family only | 22 / 4,433 = 0.005 (rule 1 alone 0.024; assembled loci about 0.11) |
| human testis: reads counted nowhere | 18 / 4,451 = 0.004 |
| simulation, 3 new seeds, known amounts: group counts within 10 % | 116 / 118 = 0.983 (rule 1 alone 0.831) |
| simulation: family totals within 5 % | 24 / 24 |
| simulation: reads counted for no family | 0.006 |
| simulation: near-tied read (no equal place), primary on the true gene | 0.964 (chance 0.21) |
| simulation: read with an equal place, primary on the true gene | 0.346 (about chance, as it must be) |

On the testis sample 3,301 of 4,451 YAG reads have an equal place on another copy: the tied reads are most of the expression of these genes. Largest groups: HSFY1 / HSFY2 1,805 reads, DAZ1-4 915, six RBMY1 genes 881, five CDY genes 189.

**Six species, testis, each on its own T2T genome** (ape genes from the RefSeq descriptions on the Y chromosome; reads per million). Expression rises with the number of annotated genes over the species: six families judged, summed Spearman rho +1.98, permutation p 0.038 (HSFY +0.78, RBMY +0.71, CDY +0.54, TSPY +0.43, DAZ 0.00, VCY -0.49). Weak evidence: six species that are not independent, one donor each, donor not the assembled individual, orangutan tissue unconfirmed, gene counts not curated copy numbers. Table: workspace `r2596_yag_groups/RESULT.md`.

**Copies under another name, and groups that hold across people (rows 2597, 2598).** (1) An annotated gene outside the list joins a family and group when a paralog's whole transcript and its own score within 10 `ms` on each other (whole transcripts only: PKD1P6 came into NPIP through a part it shares with AC138969.1): on chrY four TSPY pseudogenes under clone names (AC010141.1, AC007322.1 and two more) join, the TSPY group that was counted low is exact on new seeds, and all 127 groups are within 10 %. (2) NPIP shows why the reference alone is not enough: with reads made from three people's real alleles the CHM13 groups fail (17 / 27 groups within 10 %; a near-tied primary is on the true gene 0.55-0.60, chance 0.29-0.35), because a person's sequence at the place of one paralog often reads as another paralog of CHM13 (NPIPB7 as NPIPB6 / NPIPB8). `genes --alleles` links paralogs when >= 2 alleles of other people map best to the other one; with groups from 54 haplotypes, three other people give 22 / 23 groups within 10 % (CHM13-only groups on the same reads 22 / 28), family totals 3 / 3. NPIP: 18 -> 13 groups (NPIPA5 / A7 / A8 merge, NPIPB6 / B7 / B9 / B10P merge). The alleles are built by `rustle annot-expression alleles GENES.tsv GENOME PANEL.txt OUT` (each gene searched in each haplotype, the hit at the gene's own place, exons cut out of the haplotype so its indels are kept). With such alleles the test is harder: groups from 27 people give 16 / 19 on three new people (row 2599, fails 0.90; reference-only groups 16 / 30); groups from the whole panel on disk (578 haplotypes, 9 groups) give 18 / 18 on three further people, where the 30-person groups give 19 / 20 and the reference-only groups 23 / 27 (row 2600; an easier draw of people). Family totals were within 5 % in every test. For NPIP: the family total is the firm number, the panel groups the usable finer level, per-paralog counts are not reliable (a near-tied primary is on the true paralog 0.43-0.78). Open: 2.8 % of the NPIP reads of the testis sample are counted nowhere; they tie with unannotated sequence at chr16:21.32-21.40 Mb, which a list of annotated genes cannot hold.

**Limits.** Simulated reads carry no library bias. No PRY gene was found in the apes (pattern or annotation gap, unchecked). The tool is not a stage of the driver.

**Run it.** `rustle annot-expression genes ANNOT GENOME OUT --chrom chrY` then `rustle annot-expression count OUT.genes.tsv BAM OUT`; other families: `--families FILE` (family, name pattern, description pattern; Perl patterns).

### Copy label (default side table of `families`, 2026-12-06; user)
`PREFIX.fam.copy_label.tsv` (`rustle copy-label`; `RUSTLE_COPY_LABEL=0` = off) and the report columns `copy_label`
(`PREFIX.copies.copies.tsv`) and `copies_alike` (`PREFIX.copies.families.tsv`). Paralog = any locus of a multi-copy family; copy =
a paralog with another paralog of its family very similar as a locus or as a transcript (coverage >= 0.8 of the shorter at
identity >= 0.995, user 2026-12-22; 0.90 before, so older runs label more copies; `RUSTLE_COPY_COVER`, `RUSTLE_COPY_IDENTITY`). Labels `copy`, `copy_locus`, `copy_transcript`, `member`.
Last column `tandem_gap` (2026-12-12, row 2385): bases from the locus to the nearest other paralog of its family on the
contig (0 = they overlap, `.` = none on the contig). "Tandem" is read off this column; no model and no fixed bar.
Opt-in `RUSTLE_COPY_PARTNER_PSV=1` (`copy-label --psv`; row 2611, 2026-12-23) adds `psv_partner`, `psv`, `psv_indel`: the paralog of the family with
the fewest PSVs to this one, and the PSVs and indels between their transcripts (same two bars, but an indel counts as one difference, so a pair can
have a `psv` without the label `copy`; `.` = no such paralog). minimap2 charges 5 points per PSV, so `psv` 0 = most reads tie (count the group), 1 = a
lead of about 5, >= 2 = a read covering two of them can lead by 10. It describes the reference: on another person's reads a lead of 10 between such
copies is right in 0.857 (0.994 when a PSV that holds across people agrees). It moves no read.
The identity bar is where reads start to confuse paralogs (row 2608, 211,698 simulated reads from the 3,529 family loci of a testis run): with a partner below 0.97 a read has an equal or near-tied place on another locus 0.017 of the time, at 0.97-0.99 0.053, at 0.99-0.995 0.122, at 0.995-0.999 0.295, at >= 0.999 0.876. The simulation gives each paralog random differences; real alleles can carry the partner's bases (NPIP), so the real edge may lie lower. The cover bar (0.8) is untested. Glossary: `docs/REFERENCE.md`.

### Coverage along the locus in the EM of the labels (opt-in tool, row 2205, 2026-12-07; NOT a candidate)
`tools/em_filter.py --coverage 2` (not in `rustle em-label`; with `--weighted`; model in `coverage_term.py`, oarfish's coverage term on
loci): a tied read's candidate at a locus whose reads pile on one part of it is down-weighted. Not wired into the driver.
Tested on 18 planted sets against today's labels (`docs/PREREG_coverage_term_2026-12-07.md`): shadow labels on silent
units fall 36 -> 27, but expressed units called `homology_only` rise 28 -> 59. A silent copy that tied reads reach is
covered over its whole length like its partner (AUC 0.669), so partial coverage is not what marks a shadow copy here.
`coverage_term.py GTF BAM AS_TABLE OUT.tsv` alone writes a per-locus table (segments, alignments, covered, cv).
Row 2207 (`docs/PREREG_coverage_isoform_real_2026-12-07.md`): `--coverage-profile isoform` (one profile per transcript)
loses as many true units (28 -> 59). Mean share of a tied read at its true place, today / per locus / per isoform:
planted 0.562 / 0.581 / 0.582, real HG002 (1,022 reads, truth by place) 0.526 / 0.475 / 0.514. The term helps on planted
reads and harms on real ones. Closed for the labels.

---

<!-- chapter 7: formerly docs/COPIES_FAMILY_BENCHMARK.md -->

## copies: known gene families across tools, on planted and real reads

### Current state
(2026-11-23, evening) copies was replaced on the user's word (register 1903) and confirmed complete as it stands (2026-11-22).
It is no longer per-read copy assignment (`assign`, `copy_assign`'s assignment mode; record in `LEDGER_COPIES.md`, kept as
dormant code that runs only when called by name). copies asks, for every assembler on the same alignments: **which copies and
isoforms of known multi-copy families does it report, and are they the expressed ones?**

- **Default pipeline.** `tools/rustle_pipeline.sh all` = assemble, families, **copies**, flag. Stage `copies` extends the assembly
  to the multi-copy families with the near-tied multimappers (stage `multicopy`), labels every locus by a provenance
  test (`copies_status` expressed / shared / homology_only; nothing is dropped) -> `PREFIX.copies.gtf`, `PREFIX.copies.em.tsv`, and
  writes the per-family report `PREFIX.copies.families.tsv`, `PREFIX.copies.copies.tsv`. `RUSTLE_COPIES_EXTEND=0` = report only;
  `RUSTLE_COPIES_DROP=1` drops the homology_only loci; since 2026-11-23 (register 1921) the test is an EM with the alignment
  scores inside (candidates within 10 `ms`, weight exp(-gap)), `RUSTLE_COPIES_EM_WEIGHT=0` = the counts-only EM of before;
  opt-in `RUSTLE_COPIES_SEQUENCES=1` (register 1926, needs `--fasta`) adds `PREFIX.copies.sequences.tsv` and the report column
  `tied_sequences`: the distinct sequences the tied reads show among copies the reference cannot separate;
  since 2026-11-24 (register 1937) the extension's one-read-floor assembly is the one-read tiers' (with the guard bypass;
  `RUSTLE_MULTICOPY_GATE=0` = before, `RUSTLE_F1_SHARE=0` = no sharing): 3-4 x the rescued loci on real samples, all labelled;
  a failure of the extension leaves the report on `PREFIX.gtf` and the
  stage still succeeds. `PREFIX.gtf` is never changed. `assign` is in no plan of `all`.
- **Validation.** Planted reads of known origin, opt-in stage `copies_bench` and `rustle copies-bench` (planting is the
  validation, not a per-run step: user).
- **Committed** through e09fbf02 / 8d114f37 / 674888f2 (2026-11-23); rows 1925-1927 and the `tied_sequences` opt-in follow.

What holds, on planted reads with ragged ends (rows 1917, 1918) unless said:

| claim | status |
|---|---|
| Rustle reproduces the most isoforms of the genome-based tools | holds at every depth: 0.82 against 0.66-0.82 at 60 reads per copy, 0.67 against 0.31 at 3; gorilla 0.96-0.98 against 0.85-0.94 |
| Near ties add expressed copies | only at about 3 reads per copy (125 of 133 against StringTie 95); no lead from 5 reads up |
| Taking every near tie is wrong | 24 false units (half silent); ignoring them leaves 9-16 for every tool |
| The EM provenance test fixes that | 3 false units; recently diverged silent copies called 1 against StringTie 9 |
| Labels make more paralogs available, accurately | 86-92 units against 75-76; 0-2 expressed units mislabelled; ten seeds and gorilla |
| Rustle finds every copy with ordinary introns | 267 of 267 (IsoCon 245) |
| Rustle finds the most copies overall | does NOT hold: it misses single-exon models and lift-over models with non-canonical introns |
| Low-scoring secondaries reveal silent relatives | holds on planted reads (70-81%); as a paralog list on real data not usable yet |
| Alignment scores inside the EM help | small, confirmed: mislabelled silent units 35 -> 30 over eight seeds, no expressed unit lost (row 1921, default) |
| minimap2's wrong calls can be overruled from the read | does NOT hold: 12.6% of reads are on the wrong unit, 96.5% of those are exact ties identical in every tag; error-aware re-scoring moves nothing (rows 1922, 1923) |
| Recurrence across reads counts the expressed copies the reference cannot separate | planted: yes; real reads: the non-reference sequences are in the individual's DNA for 0.75 on HG002 and 0.49 on KB3781 (rows 1929-1931); holds when the sample carries its own variants: IsoCon's test ported to Rustle's tied groups is exact in 0.80 of cells (IsoCon itself 0.48-0.57, best constant 0.50), control never over-counts (row 1926, opt-in `RUSTLE_COPIES_SEQUENCES=1`) |
| That count is a count of copies | does NOT hold: with two alleles per copy it over-counts copies in 140 of 199 cells and is exact on haplotypes in only 0.53 (row 1927) |

The first eight rows are on planted reads where the sample equals the reference; the last four use `copies-bench plant --private`
(per-copy variants) or real reads with own-haplotype truth.

### How to run
```
tools/rustle_pipeline.sh all     --bam B --fasta G --out PREFIX     # ... families, copies, flag
tools/rustle_pipeline.sh copies      --bam B --fasta G --out PREFIX     # extension + labels + family report
tools/rustle_pipeline.sh copies_bench [--gff ANNOT.gff3.gz] --bam B --fasta G --out PREFIX   # planted benchmark (opt-in)
tools/rustle_pipeline.sh members --bam B --fasta G --out PREFIX     # relatives through all secondaries (opt-in)
tools/rustle_pipeline.sh provenance --bam B --fasta G --out PREFIX  # where each read went (opt-in; MULTICOPY_MODE.md)
```
`copies_bench` with `--gff`: the named human families (`DENOVO_CAT_TSV` = the gene table of the CHM13 annotation); without: the run's own families, any
genome. The pieces:
```
rustle copies-bench plant ANNOT.gff3.gz GENOME.fa DIR [--seed N --reads 60 --isoforms 2 --scenarios E,D,S --ragged 20]
rustle copies-bench plant --from-run PREFIX.gtf PREFIX.fam.copies.tsv GENOME.fa DIR
tools/run_tools.sh DIR SC GENOME.fa OUT [THREADS]      # one BAM, every tool, score.tsv, units.tsv, reads.txt
rustle copies-bench score DIR SC [--families] LABEL=GTF ...       # copy and isoform recall / precision
rustle copies-bench units DIR GENOME.fa ; rustle copies-bench units-score DIR SC [--families F1,F2] LABEL=GTF ...
rustle em-label ASSEMBLY.gtf BAM AS_TABLE OUT --ties TIES.tsv.gz [--drop]   ; label_score.py DIR SC LABELLED.gtf OTHER=GTF ...
bench/copies_families/isocon_arm.sh DIR SC GENOME.fa OUT ; rustle copies-bench tied-share LOCI.gtf BAM AS_TABLE TRUTH.tsv OUT
```
Scenarios: E every copy `--reads`; D one copy 10 x, the others a third; S half the copies of a family silent.
`run_tools.sh` runs FLAIR, IsoQuant, bambu when `COPIES_FLAIR_PATH`, `COPIES_ISOQUANT_MANIFEST`, `COPIES_BAMBU_MANIFEST` are set
(Fritz values in any `r19xx/*.sbatch`). Self-tests: the unit tests of `src/bam_tables/copies_bench.rs` and of `src/family_report.rs` (the family report, `rustle family-report`),
`tools/member_discovery.py`, `tools/copy_verdicts.py --selftest`.

### Rules for reading a planted result (each learned the hard way)
- **Ragged ends.** Until row 1917 the full-length reads of a transcript shared both ends; Rustle counts coordinate
  duplicates once toward its 2-read floor (row 1850) and lost a third of the minor isoforms (found 32% with one distinct
  start-end pair, 99.6% with two). `copies-bench plant` trims 0-20 bases off each end by default. Rows 1903-1911 are superseded for
  every Rustle-against-other-tool number; their findings on false copies, the EM test and the labels repeated.
- **Units.** Copies whose planted isoforms are identical form one unit (133 human copies = 108 units; TSPY 35 -> 20):
  no read separates them for any method. Count false calls by unit; count recall per copy when the question is
  availability (a read that fits several identical loci belongs to all of them: user).
- **Transcript classes.** 18 of the 133 human copies come from lift-over models with non-canonical or zero-length
  introns that real reads mostly do not show (3 of 18 on A119b), 9 are single-exon. Give the canonical class beside
  totals.
- **Family-only BAMs distort quantile rules.** Rustle's single-exon floor is the 0.82 quantile of the multi-exon read
  counts of the contig; where tied reads count at every copy it reaches hundreds of reads.
- **Sample = reference.** No private variant, no copy the reference lacks; a scenario, not a mimic (rows 1797, 1809).
- Fresh seed for every confirmation; a seed that has been looked at is development data.
- **A sample that differs** (`copies-bench plant --private RATE`, `--het RATE`; rows 1924, 1927): per-copy variants and a second
  allele per copy. Without them reference-identical copies give identical reads and nothing about them can be measured.
- **Recall is not a count.** "IsoCon reproduces 66 of 67 units" (row 1924) scored whether each true sequence appears
  among its candidates; as a count of sequences it is right in about half of the cells (truncated and spurious
  candidates, row 1925). Say which of the two a number is.
- **A favourable test set.** Row 1926's registered test seeds gave 0.91, three further unseen seeds 0.80. When the test
  beats the development rate, add seeds and quote the lower figure.
- **Run a new default once on a real sample before committing.** Planted copies have tens of reads; real libraries are
  full of two-read loci (the threshold artifact of row 1921 only showed on OR6737).

### Results on planted reads, ragged ends

#### All tools (row 1917; copy recall / isoform recall / isoform precision)
| tool | human named families, all expressed | human, half silent | gorilla own families, all expressed |
|---|---|---|---|
| Rustle, primaries only | 0.970 / 0.820 / 0.800 | 0.957 / 0.806 / 0.592 | 0.978 / 0.982 / 0.950 |
| Rustle mode (all near ties) | 0.970 / 0.824 / 0.629 | 0.957 / 0.815 / 0.449 | 0.959 / 0.964 / 0.909 |
| mode + EM test | 0.962 / 0.820 / 0.641 | 0.943 / 0.798 / 0.576 | 0.956 / 0.960 / 0.912 |
| StringTie | 1.000 / 0.669 / 0.773 | 1.000 / 0.661 / 0.582 | 0.883 / 0.848 / 0.973 |
| FLAIR | 0.992 / 0.816 / 0.741 | 1.000 / 0.734 / 0.532 | 0.999 / 0.942 / 0.958 |
| IsoQuant | 0.940 / 0.590 / 0.815 | 0.914 / 0.565 / 0.569 | 0.841 / 0.814 / 0.984 |
| bambu | 0.970 / 0.745 / 0.622 | 0.957 / 0.710 / 0.458 | 0.888 / 0.902 / 0.728 |

On gorilla at 30 reads per copy Rustle with primaries only is slightly ahead of the mode (the secondaries add noise
there); with secondaries its isoform precision is the weak point on the human set.

#### Depth (row 1918, seed 1918; expressed copies of 133, isoform recall in brackets)
| reads per copy | Rustle primaries | Rustle mode | mode + EM | StringTie | FLAIR | IsoQuant | bambu |
|---|---|---|---|---|---|---|---|
| 3 | 81 (0.34) | 125 (0.67) | 120 (0.65) | 95 (0.31) | 45 (0.18) | 79 (0.31) | 80 (0.32) |
| 5 | 115 (0.60) | 128 (0.74) | 117 (0.67) | 121 (0.52) | 107 (0.43) | 110 (0.48) | 114 (0.51) |
| 10 | 129 (0.73) | 129 (0.80) | 127 (0.79) | 132 (0.64) | 126 (0.64) | 125 (0.57) | 128 (0.69) |
| 20 | 129 (0.80) | 129 (0.82) | 127 (0.81) | 132 (0.66) | 131 (0.78) | 126 (0.60) | 129 (0.70) |

Half silent at 3 reads: expressed copies found the mode 67 of 70 with 22 false units, mode + EM 52 with 0, StringTie 39
with 1.

#### Units, recently diverged copies, IsoCon (row 1918, seed 1919; half silent: 62 expressed units, 46 silent)
| tool | units found | false units | unit precision | silent copies 1-5 edits from an expressed one, called |
|---|---|---|---|---|
| Rustle, primaries only | 60 | 11 | 0.845 | 5 |
| Rustle mode | 60 | 24 | 0.714 | 17 |
| mode + EM test | 60 | 3 | 0.952 | 1 |
| StringTie | 62 | 13 | 0.827 | 9 |
| FLAIR | 62 | 16 | 0.795 | 13 |
| IsoQuant | 57 | 9 | 0.864 | 5 |
| bambu | 59 | 11 | 0.843 | 5 |
| IsoCon | 62 | 12 | 0.838 | 8 |

Y-ampliconic families (25 expressed units): mode + EM 23 with 3 false, StringTie 25 with 8, IsoCon 25 with 9.
Expressed copies found by the class of the planted transcript (three scenarios pooled):

| class | copies | Rustle | StringTie | FLAIR | bambu | IsoQuant | IsoCon |
|---|---|---|---|---|---|---|---|
| canonical introns | 267 | 267 | 267 | 264 | 267 | 262 | 245 |
| single exon | 22 | 17 | 20 | 21 | 17 | 12 | 22 |
| non-canonical or 0-length intron | 47 | 40-42 | 47 | 47 | 41 | 41 | 46 |

IsoCon has no model of introns, so splice-site and single-exon rules cannot remove a copy: that is its whole lead. On
ordinary copies it finds fewer, merges copies one edit apart, and is the weakest tool when expression is uneven
(115 of 133 copies). Its reference-free side is not exercised here.

#### Labels, the default (rows 1911, 1918)
Five fresh seeds with ragged ends, half silent: units with a transcript 92 / 90 / 88 / 91 / 86 against 75-76 for the best
other genome-based tool; expressed units labelled `homology_only` 0-1 (1-2 with all copies expressed); silent units with
a transcript labelled `homology_only` 0.91, 0.81, 0.79, 0.91, 0.82. Gorilla OR6737's own families: 860 units available
against FLAIR 725; 1 of 664 expressed units mislabelled; 193 of 196 silent ones labelled right. Validated by its
pre-registered rule twice (row 1911 on the old reads, row 1918 on the corrected ones).
With all copies expressed the labelled extension has 104 of 108 units, StringTie and FLAIR 108.

#### What a tied read can decide (row 1904 step 0, old reads; not re-run)
Exact ties are 41% of planted reads; the primary sits on the true copy for 31-41% of them; fewest edits single out the
true copy in 19 of 3,309; the legacy `assign` stage assigns 1 of 3,125. Near ties (rival 1-10 `ms` below) are 96-99%
right as placed. So the decision is per copy, not per read. Pairwise decisive-read verdicts (`tools/copy_verdicts.py`)
fail (42 -> 40 false copies): a silent copy that matches two expressed copies at different places is refuted by
neither. The joint EM test (`rustle em-label`) is what works.

### Silent relatives and the paralog layer
**Low-scoring secondaries carry them** (row 1909, planted): a silent locus reached by >= 2 reads of its expressed relative.

| silent loci | n | within 2% of the best | any score | slim mapping `-p 0.8` |
|---|---|---|---|---|
| processed pseudogenes, from their gene's reads | 417 | 7 | 292 (70%) | 20 |
| genes, from their pseudogenes' reads | 150 | 1 | 122 (81%) | 13 |
| silent copy of a tandem pair | 150 | 49 | 141 (94%) | 84 |
| silent copy of a dispersed pair | 128 | 10 | 96 (75%) | 53 |

**The layer** (`members`, `tools/member_discovery.py`; rows 1910-1915): for every assembled locus the places its reads'
secondaries also align to (>= 5 reads, AS >= 0.3 of the best), a place = hits whose aligned blocks overlap.
- Planted (row 1915): 6-9% of control genes without relatives get a place; 93-95% of places on a known relative or
  annotated pseudogene; 75-77% of recent paralogues, 38-50% of pseudogenes reached.
- Real human A119b (row 1915; 54 min, 7.6 GB with `--as-table`, `--exclude` satellites): recent paralogues 64%,
  pseudogenes 56%, controls 12%, but 48% of places on a relative or pseudogene and 46% on no annotated exon; as gene
  pairs 0.23 precision / 0.74 recall. NOT usable as a paralog list on real data. Places still chain (median 122 kb).
- Read-derived relatedness that works: the `families` stage, 0.82 / 0.82 against Compara on A119b; union with the
  cross-mapping links 0.27 / 0.92; agreed by both 0.82 / 0.64.
- Old paralogues are out of scope: their reads place uniquely and they are separate loci (user).
- Rows 1910, 1913, 1914 (places merged by span) and 1912 (gorilla, same rule) are superseded.
**Relatedness as annotation**: `bench/denovo_eval/related_gtf.py ANNOT.slim.gff3.gz NCBI_gene_group.gz OUT` ->
workspace `annot_related/chm13.related.gtf` (`related_group`, `paralogs_recent`, `pseudogene_parent`, `gene_group`,
`copy_of`) and `.relations.tsv` (recent paralogues 4,696, older 133,398, pseudogene parents 12,826 from NCBI Gene + 245
by name, copies of one source gene 19,006). No public GTF carries this. NCBI has pseudogene parents for human only
(gorilla 7). The two largest groups are snRNA copies, not families.

### Aligner settings (rows 1885, 1888, 1894, 1902)
Only 1.8% of the secondaries of a `-p 0.1` BAM are near ties. `-N 50 -p 0.8` (the slim mapping mode, with `-G 400k` since
2026-12-14; `MAP_MODE=slim` of the workspace's `genomes/map_reads.sbatch`) gives the same named copies, family pairs and
transcripts on gorilla OR6737 with 8% of the secondaries and half the BAM. It is NOT equivalent for silent relatives
(table above). `-N 25` would cut near ties of families with more than 25 copies. Two-pass alignment changes nothing and
cannot be combined with `--eqx`; `--eqx` stays (stage `flag` and the base-level copy test read =/X); `-Y` already
writes the sequence in secondary records.

### Are the `-p 0.1` BAMs needed? (asked 2026-11-22, 2026-12-13, 2026-12-19, 2026-12-21)
**Short answer: no, not for anything that corrects or uses the primary.** The sample BAMs are mapped `-N 50 -p 0.8 -G 400k`
(slim) since 2026-12-19. The `-p 0.1` files are kept as `*_p01.bam` only for two opt-in layers and for reruns (below).

**The argument.** `-p` is minimap2's lowest allowed ratio of a secondary's chain score to the primary's. A read can only be
moved to another copy, or shared with it, when that copy fits about as well as the primary: the seeding pool is every
primary plus the records within 3 `ms` of the read's best, and the per-read PSV test decides only among records within about
10 `ms` (row 2444). A record 200 `ms` under the best is another gene or a repeat, not a candidate for the read.

**What a `-p 0.1` BAM holds, and what `-p 0.8` keeps of it** (same reads, both `-G 400k`; follow-up to row 2502, 2026-12-21,
rule written first: >= 0.99 kept within 10 `ms` and >= 0.95 within 50; it holds on both samples):

| secondary records, by `ms` under the read's best | OR6737: records | share | kept at `-p 0.8` | PTR_mm: records | share | kept at `-p 0.8` |
|---|---|---|---|---|---|---|
| 0 (exact tie) | 11,734 | 0.2% | 0.995 | 11,955 | 0.5% | 0.996 |
| 1-3 | 1,302 | 0.02% | 0.991 | 1,125 | 0.05% | 0.992 |
| 4-10 | 15,119 | 0.2% | 0.993 | 12,346 | 0.5% | 0.996 |
| 11-50 | 57,675 | 0.9% | 0.964 | 33,277 | 1.4% | 0.969 |
| 51-200 | 213,027 | 3.4% | 0.774 | 112,754 | 4.6% | 0.745 |
| more than 200 | 5,941,359 | 95.2% | 0.037 | 2,276,881 | 93.0% | 0.046 |
| **within 10** | 28,155 | 0.5% | **0.9935** | 25,426 | 1.0% | **0.9961** |
| within 50 | 85,830 | 1.4% | 0.973 | 58,703 | 2.4% | 0.981 |

Of the records `-p 0.8` drops, 99% lie more than 215 / 180 `ms` under the best (OR6737 / PTR_mm) and half lie more than
1,416 / 1,330 under. So `-p 0.1` stores 93-95% records that no rule reads, and the band a rule can act on is 0.5-1% of the file.

**Products.** Every default product of `all` agrees with the `-p 0.1` BAM (row 2502, OR6737 + PTR_mm; row 2390 the same
without `-G`): exact intron chains lost 0 of 25,128, primaries moved <= 0.005%, families 367 = 367 and 343 -> 341,
`supported` copies 247 -> 248 and 161 = 161, haplotype VCF, missing-copy flag, PSV label, copy label and read class
0.992-1.000, merged counts 0.9999-1.0000. `all` is not faster (0-5%); the gain is disk and mapping time (0.45-0.5 x).

**Which `-p`?** No `-p 0.7` BAM is on disk, so each `-p` was predicted from the `-p 0.1` BAM: a secondary is kept when
`s1`(secondary) / `s1`(primary) >= `-p`. The predictor was checked on the BAMs that exist (`-p 0.8`, `-p 0.3`): 0.989-0.999
of the predicted-kept records are kept and 0.985-0.997 of the predicted-dropped are dropped.

| `-p` | secondaries kept (OR6737 / PTR_mm) | of those within 3 `ms` | within 10 | within 50 |
|---|---|---|---|---|
| 0.95 | 2.3% / 3.3% | 0.978 / 0.986 | 0.965 / 0.976 | 0.888 / 0.892 |
| 0.9 | 4.0% / 5.3% | 0.993 / 0.995 | 0.985 / 0.992 | 0.947 / 0.954 |
| **0.8 (the sample BAMs)** | 7.3% / 9.7% | 0.996 / 0.998 | 0.994 / 0.998 | 0.975 / 0.982 |
| 0.7 | 11.0% / 13.2% | 0.998 / 0.999 | 0.997 / 0.999 | 0.987 / 0.990 |
| 0.6 | 16.5% / 17.6% | 0.999 / 0.999 | 0.999 / 0.999 | 0.993 / 0.995 |
| 0.5 | 23.4% / 23.4% | 0.999 / 0.999 | 0.999 / 0.999 | 0.997 / 0.997 |
| 0.3 | 44.4% / 42.0% | 0.9995 / 0.999 | 0.9996 / 0.999 | 0.9995 / 0.999 |

- `-p 0.7` is not a big BAM: about 6.0 GB against 5.8 GB on OR6737 and 2.2 against 2.1 GB on PTR_mm (+4%, estimated from
  the record counts and the sizes of the `-p 0.8` and `-p 0.3` BAMs; `-p 0.1` is 11.4 and 4.6 GB). It keeps about 90 more
  of the 28,155 records within 10 `ms` on OR6737 (0.9937 -> 0.9968) and one point more of those within 50.
- Nothing measured depends on that difference: the products already agree at `-p 0.8`. `-p 0.7` is the safer choice when a
  sample is mapped once and the 11-50 `ms` band may matter later; it is not worth remapping 31 samples for.
- Above 0.8 the near ties start to go (`-p 0.9` loses 0.8-1.5% within 10, `-p 0.95` 2.4-3.5%; whole-sample remaps of row 1888
  measured more, 7% and 23%, with a looser near-tie definition). The cut is on the chain score, which is not `ms`, so a
  record 3 `ms` under the best can have a clearly lower chain score. Do not go above 0.8.
- 0.05-0.1% of the records within 10 `ms` are not kept at any `-p` (two mapping runs differ by that much).

**What still needs `-p 0.1`.**
- Opt-in stage `members` (row 1909): relatives of a locus through all of its reads' alignments. Places kept at `-p 0.8`:
  0.28 / 0.32 (row 2502).
- Opt-in pseudogene read places (`RUSTLE_PSEUDOGENES_READS=1`, rows 2423 / 2430): 0.93-0.97 of the places come from
  records more than 10 `ms` under the primary; kept at `-p 0.8`: 0.00.
- Are the pseudogene places needed, and do other assemblers find them? (row 2566, 2026-12-21; A119b / HG002 / WTC11 r2.)
  They are annotated processed pseudogenes of expressed parents with no Rustle locus ("silent"). No assembler finds
  them: a model of their own on the silent set has StringTie 0.004 / 0.001 / 0.000, IsoQuant 0.012 / 0.000 / 0.001,
  FLAIR 0.021 / 0.005, Bambu 0.002 / 0.000 (bar <= 0.05). None could: 0.010 / 0.002 / 0.000 of them hold 5 or more
  primary reads (0.050 / 0.015 / 0.008 hold one). The transcript layer finds 0.42 / 0.36 / 0.42 of them without any BAM
  (it aligns the assembled parent to the genome); the read rule lifts that to 0.61 / 0.57 / 0.65 and is the only part
  that needs `-p 0.1`. Of the 532 / 772 / 926 it adds, 4 / 1 / 1 have a model in any other tool. So these places are
  genomic copies without reads of their own: an annotation product, not transcripts, and no result of the thesis rests
  on them. For transcribed processed pseudogenes all tools are low: a model of their own on 10,918 annotated ones has
  FLAIR 0.041 / 0.014, IsoQuant 0.019 / 0.003 / 0.001, Rustle 0.011 / 0.003 / 0.003, StringTie 0.008 / 0.003 / 0.001,
  Bambu 0.004 / 0.001. Limit: on A119b (testis) 5-15% of the silent set lies under exons of longer transcripts of the
  other tools where Rustle has no locus (reads run across the pseudogene; 0.2-2.6% on the other two samples).
  Workspace `r2566_pseudogenes_vs_assemblers/RESULT.md`.
- Both read homologous DNA, which the genome alone gives (rows 2528, 2534, 2539, 2549: such places are 0.92-0.96 more than
  200 `ms` under the best and 0.70-0.76 on no annotated gene or pseudogene; as a detector precision 0.23-0.30).
- Reruns of base runs and score tables made on the `-p 0.1` BAMs (rows 2520-2558 name them).
- Stage `placed` does NOT need it: it aligns the reads of the called loci itself.

**Verdict (2026-12-21).** `-p 0.1` is not necessary. Its two consumers do not carry a result: the pseudogene read places
are genomic copies without reads (row 2566, above), and `members` reads the same far records (rows 2528-2549: homologous
DNA, not transcription). Everything that corrects or shares a read works inside 10 `ms` of the best record, and `-p 0.8`
or `-p 0.7` keeps 0.994-0.999 of that band.

**Could every `-p 0.1` BAM be replaced by one `-p 0.7` BAM?** Yes. What it takes:
- One file set instead of two: about 190 GB (`-p 0.7`, estimated +4% over the 183 GB of `-p 0.8`) in place of 505 + 183 GB.
- Mapping: the remap of all samples to `-p 0.8` on 2026-12-19 took under an hour per sample on one node (21 logs: 8.6 h
  together, longest 0.8 h); the slim BAMs hold every read, so they can be the input.
- What breaks: score tables (`BAM.as_table.tsv`) and base runs are tied to the BAM they were made on; rows 2520-2558 name
  the `_p01.bam` files, and the default products of 2026-12-19 onward were made on `-p 0.8`. After a remap those reruns
  give near-identical, not identical, output (products agree 0.992-1.000 between `-p 0.1` and `-p 0.8`).
- The two opt-in layers (`members`, pseudogene read places) stop working on the sample BAMs; they would need their own
  `-p 0.1` mapping of the reads they are asked about.
- The cheaper route: keep the `-p 0.8` BAMs that exist and only retire the `-p 0.1` files. It frees the same 505 GB with
  no mapping and no rerun; the price against `-p 0.7` is 0.1-0.3 points of the records within 10 `ms` (about 90 records
  on OR6737), on which no product was seen to depend.
- History: the slim recipe was `-p 0.8` (row 1902), `-p 0.7 -G 400k` from 2026-12-14, and `-p 0.8 -G 400k` again since
  2026-12-19 (user, after rows 2502 / 2503 / 2511).
- Public recipe (user 2026-12-21): `map` and the documented minimap2 command use `-p 0.8`; `RUSTLE_MAP_P=0.1` gives the old
  mapping. The BAMs on Fritz were all kept (`*_slim.bam` and `*_p01.bam`); none was deleted or remapped. `-G` is not part
  of the public recipe (row 2503: per species).

**On Fritz.** 31 `*_p01.bam` = 505 GB; the slim BAMs = 183 GB. A slim BAM holds every read, so a `-p 0.1` BAM can be made
again from it (OR6737: 71 min on 72 cores, 60 GB). A119b, HG002 and both gorilla `-p 0.1` files are hard-linked three
times (the shared folder): removing one name frees nothing. Nothing was deleted (2026-12-21). Limits: two samples, both ape
testis Iso-Seq; the `-p` table is a prediction, not seven remaps. Tables and scripts: workspace `r2502_p03_G400k/bands/`
(`RULE.txt`, `bands.py`, `ratio.py`, `*.bands.tsv`, `*.ratio.tsv`).

### Result on real samples (rows 1859-1869; annotated copies with a spliced transcript / junction precision)
| sample | Rustle, primaries | Rustle, secondaries | mode | StringTie | FLAIR | IsoQuant |
|---|---|---|---|---|---|---|
| four ape testis samples together | 480 / 0.785 | 618 / 0.760 | 701 / 0.732 | 587 / 0.699 | 492 / 0.561 | 463 / 0.801 |
| A119b, human testis | 93 / 0.57 | 123 / 0.49 | 126 / 0.49 | 107 / 0.47 | 98 / 0.35 | 85 / 0.65 |
| OR6737, gorilla testis | 25 / 0.61 | 27 / 0.58 | 34 / 0.66 | 28 / 0.59 | 23 / 0.55 | 23 / 0.56 |

Copies modeled, not copies shown expressed. The planted depth sweep is the likely reason for the lead: real samples
hold many copies at a few reads, where near ties seed loci that primaries leave under the floor.

### Wording
- Supported: "On planted reads of known multi-copy families Rustle reproduces more isoforms than StringTie, FLAIR,
  IsoQuant or bambu at every coverage; used with its provenance test the near-tied multimappers give the fewest false
  copies of any tool, and labelling instead of dropping makes the most paralogs available with their evidence."
- Supported with its condition: "near ties recover expressed copies at about three reads per copy."
- Supported since rows 1922-1926: "A read exactly tied between copies carries no information of its own; variants that
  recur across reads do, and with IsoCon's test on its own alignments Rustle counts the distinct sequences expressed
  among copies the reference cannot separate." Always "sequences", never "copies", and never "which copy".
- Not supported: "Rustle finds more expressed copies" in general; "the extra copies on real samples are expressed";
  "reads can be assigned to their copy of origin" for exact ties; any paralog list from `members` on real data.
  Also not supported: "Rustle solves the near-tied multimappers"; "minimap2 is blind to substitutions or indels" (it is
  not, rows 1922 / 1923); "IsoCon solves it" as a count (row 1925).
- The position implemented: a found paralog stays available (label, not drop); every paralog being
  expressed when one is, is not claimed (row 1870: CT47A1-4 on A119b have 125-131 reads and none supports them at the
  bases that distinguish them).

### Single-exon copies (row 1919, `PREREG_mono_family_rescue_2026-11-23.md`)
Tried: floor-free single-exon models kept only as copies of a family of >= 2 loci (`RUSTLE_MULTICOPY_MONO=1`, opt-in).
Planted gorilla own families, expressed single-exon copies found: the mode 101 -> 119 of 147 (FLAIR 146, Rustle
primaries 124, StringTie 0); with the EM test 8 silent ones called against FLAIR's 11. Real OR6737: the 728 rescued
models are on an annotated exon 13% of the time, the default's 534 single-exon models 56%, StringTie's 51%, FLAIR's
14,850 22%. Family membership does not select real single-exon genes; not proposed. FLAIR's lead on planted single-exon
copies is bought with tens of thousands of unannotated single-exon models on real data.

**Restoring the primaries' single-exon models (row 1920, 2026-11-23): not built.**
Adding to the mode the single-exon models a primaries-only assembly passes closes the planted gap (119 of 147 against the
mode's 98 and the primaries' 120; silent called 5 against FLAIR's 10) but on real libraries there is almost nothing to
restore: one model on OR6737, 224 on A119b of which 6 are annotated (0.027, bar 0.058: the registered claim fails).
The single-exon gap to FLAIR on planted reads is a benchmark figure, not lost genes. `PREREG_mono_family_rescue_2026-11-23.md`.

### Alignment scores inside the EM (row 1921, 2026-11-23): confirmed, small, the default
The default EM of the labels is counts-only: the `ms` scores decide which loci a read is exactly tied between, and a read
with a unique best is placed outright. `rustle em-label --weighted 1` makes every alignment within 10 `ms` a candidate with
weight exp(-gap) and lets abundance x weight share the read. On planted human families it removes one silent unit wrongly
labelled `expressed` per run on average (five seeds 23 -> 21 mislabelled silent units, three unseen seeds 12 -> 9) and
changes no expressed unit, the 10-fold unequal-expression scenario included; gorilla unchanged. A softer weight (T = 5)
demotes real expressed units and is rejected. What it does not touch: silent units labelled `shared`, which are exact
ties over the whole read. DEFAULT of stage `copies` since 2026-11-23 (user); `RUSTLE_COPIES_EM_WEIGHT=0` = the counts-only EM
(benchmark runner: `COPIES_EM_WEIGHT`). Planted results quoted before this date used the counts-only EM.
On real gorilla OR6737 (no truth) it changes 18 of 18,868 `expressed` loci to `homology_only`, all with 1-4 reads; a
locus with exactly two reads and a similar relative one substitution away is where it is brittle.
`PREREG_weighted_em_2026-11-23.md`.

### Copies the reference cannot separate (rows 1922-1927)
- minimap2's wrong calls on planted reads (12.6% of reads on the wrong unit) are exact ties whose candidates are
  identical in every tag (row 1922); error-aware re-scoring moves nothing on KB3781 and harms HG002 (row 1923). Nothing
  inside one read decides; evidence across reads can.
- `copies-bench plant --private RATE` plants per-copy variants (the sample differs from the reference). On it IsoCon reproduces
  the distinct expressed sequences of reference-identical copies (66 of 67 units, row 1924); a counter of my own failed.
- Hybrid `isocon_groups.sh` (row 1925): IsoCon on the tied reads of each Rustle group, no truth in the pooling. As a
  COUNT of expressed copies per isoform it is exact in 57% of cells (IsoCon with truth pools 48%, best constant 50%),
  control 80% with nothing over-counted. Useful where copies are silent, worse than "every copy" where all are
  expressed. Passed its registered claims; not wired. Real-data obstacle: heterozygous variants.
- **IsoCon's logic ported (row 1926):** `recurrence_test.py` takes IsoCon's test (reads carrying every separating
  variant, per-read error probabilities, Raghavan bound, iterative merge) and applies it to the genome alignments of
  each tied group, split by isoform. Count of expressed sequences exact in 80% of cells on three unseen seeds (91% on
  the registered test seeds), against 57% for IsoCon run on the same groups, 48% for IsoCon with truth pools and 50% for
  the best constant; control 43 of 44 and 46 of 46 with nothing over-counted. Needs no IsoCon install. Not wired.
  Untested on real errors, heterozygous variants and real data.
- **Wired, opt-in:** `RUSTLE_COPIES_SEQUENCES=1` on stage `copies` -> `PREFIX.copies.sequences.tsv` (group, loci, locus read at,
  sequence, reads, alleles, p, isoform) and the column `tied_sequences` of both report tables.
- **Heterozygous copies (row 1927, `PREREG_het_alleles_2026-11-23.md`):** with a second allele per copy the sequence
  count is exact against the true haplotypes in 0.53 of cells (0.36 where most copies are weakly expressed), and read
  as copies it over-counts in 140 of 199 cells. Pairing sequences of balanced support reaches 0.54 against copies,
  below "every copy of the unit" (0.65) except where copies are silent. The 0.80 of row 1926 is for homozygous copies
  at about 30 reads per sequence. Alleles against copies needs the sample's genome.
- **Real reads against the sample's own haplotypes (row 1928, KB3781, `PREREG_real_haplotypes_2026-11-23.md`):** kept
  sequences are pure (175 of 178) and the count agrees with the haplotypes at 126 of 147 loci x isoforms, but that is
  because most loci show one sequence: of 54 pairs of sequences at one locus the haplotypes confirm 5. The unconfirmed
  patterns are recurrent substitutions with a DNA-like spectrum in neither haplotype; what they are is open. On real
  data a `tied_sequences` of 2 or more is unverified.
- **What the unconfirmed sequences are (row 1929, `PREREG_mosaic_check_2026-11-23.md`):** not mosaics of two tied copies
  (their mismatches are mismatches at every tied locus) and not amplified duplicates (independent ends). Looked up
  site by site on the read's best haplotype hit, 47 of 108 non-reference sequences on KB3781 are in the animal's DNA
  and 47 are not. The unconfirmed half is open; the animal's genomic reads would decide.
- **A lower-scoring origin does not explain them (row 1930):** with the haplotype candidate list opened wide, 5 of the 60
  unconfirmed sequences are explained by one lower-ranked place; 47 are in neither assembly anywhere the read aligns.
  Final count on KB3781: 52 of 107 non-reference sequences in the animal's assembled DNA, 8 partly, 47 not.
- **HG002 (rows 1931, 1933; the second sample with both haplotypes):** with the hypervariable guard, 476 of 648
  non-reference sequences are in the individual's assembled DNA (0.735), 74 partly, 98 nowhere (0.15), against 0.44 on
  the gorilla. (Before the guard: 517 of 689, 0.14.) The pair measure of row 1928 is too coarse and is withdrawn; quote the
  site-by-site lookup. On HG002 a recurrent non-reference sequence among tied copies is real three times out of four.
- **Why the gorilla looked worse (2026-11-24):** 29 of its 47 unexplained sequences are at CD99 in the pseudoautosomal
  region, where the maternal and paternal assemblies carry one identical sequence while the reads show several (the
  male's two alleles, not phased by the assembly); 8 more at one X-linked repeat. Without those two loci KB3781 has
  0.79 in the DNA and 0.15 unexplained, as HG002. On both samples about three quarters of the recurrent non-reference
  sequences are confirmed and about 15% are not.
- **Hypervariable loci are not tested (`--max-patterns 1000`, default):** an isoform with more than 1,000 distinct
  variant patterns (HG002's immunoglobulin lambda locus: 26,776 tied reads, 4,922 patterns) is listed in
  `PREFIX.copies.sequences.skipped.tsv`. Rearranged, mutated loci are not copies; that one isoform also took 43 of 47 minutes.
- **IsoCon's quality model (row 1933):** neither form is better than the error counts on the two samples with truth;
  options `--qual isocon|phred`, off.
- **Correlation clustering as the candidate step (row 1932):** stopped at development; on spent seeds it equals the
  folding on every count and is slightly below on purity. The impurity comes from reads that cover no separating
  site, which no clustering objective resolves. `--cluster cc` stays as an option, off.
Pre-registrations: `PREREG_minimap_wrong_calls_2026-11-23.md` (1922), `PREREG_error_context_2026-11-23.md` (1923),
`PREREG_sample_psv_2026-11-23.md` (1924), `PREREG_isocon_groups_2026-11-23.md` (1925), `PREREG_isocon_port_2026-11-23.md`
(1926), `PREREG_het_alleles_2026-11-23.md` (1927).

### Open
- The four human copies and the single-exon class Rustle misses: single-exon copies inside families; the HSFY2-type
  fragments; whether a strongly supported non-canonical junction should pass (GOLGA6L2, GOLGA8Q on real reads).
- Isoform precision with near-tie secondaries (0.63 against 0.74-0.80).
- The EM test's cost of one to two units; the unit of `members` on real data (links per source and target locus
  instead of connected places) and what its unannotated half is.
- Copies the reference cannot separate: the sequence count on REAL reads (HiFi errors, no truth); alleles against
  copies (row 1927); a sample that lacks or gains a copy (not planted yet); which copy a sequence belongs to (not
  answerable from RNA reads when the copies are identical in the reference).
- The EM labels on real samples have no truth; the weighted EM is brittle at two-read loci (row 1921).
- Gorilla pseudogene parents (no public table).

### History (superseded numbers, kept in the pre-registrations)
| row | what | fate |
|---|---|---|
| 1903 | seven tools on planted named families, old reads | superseded by 1917 for Rustle against other tools |
| 1904, 1905 | pairwise verdicts fail; EM test halves false copies, copy-level bars fail | stands; unit-level in 1906 / 1918 |
| 1906 | units, divergence, IsoCon, old reads | superseded by 1918 part 2 |
| 1907 | EM test replication, dropping form | superseded by the label form (1911, 1918) |
| 1908 | depth sweep, old reads | superseded by 1918 part 1 (lead only at 3 reads) |
| 1911 | labels validated, old reads | repeated in 1918 part 3 |
| 1910, 1912-1914 | paralog layer with span-merged places | superseded by 1915 |
| 1916 | the isoform loss traced to coinciding read ends | the correction |

Pre-registrations: `PREREG_copies_family_benchmark_2026-11-22.md` (1903), `PREREG_copy_verdicts_2026-11-22.md` (1904, 1905),
`PREREG_yag_cases_2026-11-22.md` (1906-1908, 1911, 1916-1918), `PREREG_silent_members_2026-11-22.md` (1909),
`PREREG_member_discovery_2026-11-22.md` (1910, 1912-1915), `PREREG_tied_truth_2026-11-21.md` (1873-1877),
`PREREG_tandem_joins_2026-11-21.md` (1881), `PREREG_minimap_p09_n1000_2026-11-22.md` (1885, 1888, 1894),
`MULTICOPY_MODE.md` (the mode itself). Workspace `/anvme/workspace/v138da13-rustle/r19NN_*`, one directory per row;
`annot_related/` for the relatedness annotation.

---

<!-- chapter 8: formerly docs/PAN_FAMILY_SPLICING.md -->

## Family copies across six apes: copy ages and splicing by lineage

### Current state

(2026-12-10) Rows 2284 / 2285 (`PREREG_ceiling_expression_2026-12-10.md`). The ceiling with every gene expressed:
every curated RefSeq transcript as the assembly (level A) and 10 simulated reads per transcript through the assembler
(level B). The gene-family table joins 0.848 of the known pairs at level A (within primates 0.922, before 0.621;
bars 0.90 / 0.95 fail), level B stays within 0.044 of it (holds), A119b reaches 0.855 among its expressed genes; 0.93
of the pairs A119b misses have an unexpressed gene. Missed at level A: proteins under 100 amino acids (0.46), a
neighbour's protein (0.16), score floor (0.14). Graphs of 60 level A families: 0.52 of older relatives share a junction
with a relative, 0.95 of the carried junctions are used, a locus with a carried junction always has a relative as
nearest (153 of 153). No default changed.
(2026-12-10) Row 2278 (same file, addition). The same rules on 124 copies of 46 fresh HG002 families that the sample
does not express (found in the genome, curated RefSeq truth): protein re-splicing 0.574 / 0.237 against the graph's
0.395 / 0.330; bar fails again, closure stands. Both routes are much weaker there than on expressed copies with
hidden transcripts; four in five of these loci carry only a non-coding curated model.

(2026-12-10) Row 2277 (`PREREG_protein_resplice_2026-12-10.md`). Protein re-splicing from one source copy against
junctions carried through the graph, on 154 fresh HG002 families (342 copies with their transcripts hidden, curated
RefSeq truth): 0.789 / 0.440 against 0.617 / 0.601; more precise, fewer introns, bar fails; the same on WTC11 and on
five six-ape families never used (PRAMEF, FAM90A, FAM72, NOTCH2NL, OPN1: 0.788 / 0.316 v 0.757 / 0.417 on 499
silent copies). Route CLOSED, nothing built. Older relatives in the selective-link graphs use 0.922 of the junctions
carried to them (744 of 807); 0.23 of their junctions are carried at all.

(2026-12-10) Row 2275 (`PREREG_selective_links_resplice_2026-12-10.md`). `PAN_CODON_LINKS=unaligned` (links only for
pairs of loci without a DNA alignment record): on the 47 family graphs of this page junctions carried to the nearest
copy 15,423 to 14,740 (all links: 7,657), silent-copy recall 0.438 to 0.398 (bar fails), precision 0.733; on two
samples' own gene families it keeps the gain (A119b 98 of 209 relatives, HG002 112 of 212). Still not for the
multi-copy family graphs. Re-splicing isoforms of spliced copies on silent copies without the graph
(`bench/pan_graph/resplice.py`, minimap2 splice + miniprot): the registered rule (one source copy by matching bases)
gives 0.492 / 0.629 against the graph's 0.739 / 0.438, precision bar fails; post hoc, the protein route from the
graph's nearest copy gives 0.854 / 0.439. Nothing adopted.

(2026-12-10) Row 2274 (`PREREG_codon_links_real_2026-12-10.md`): protein alignments written codon by codon into the
graph (`PAN_CODON_LINKS=1`, opt-in; proteins = open reading frames of the transcripts given, score floor 80). On a
real sample's own gene families (A119b, 60 families) the relatives the DNA graph leaves apart share a junction with
their family: 4 to 100 of 209; named joined pairs in one HGNC group 107 of 111, unrelated 0 of 7,111. On the 47
six-ape family graphs of this page they do harm: junctions carried to the nearest copy 15,423 to 7,657, silent-copy
recall 0.438 to 0.270 (protein and DNA alignments of the same two copies disagree by a few bases, the graph folds at
the exon ends). Opt-in, not a default, not for the multi-copy family graphs.

(2026-12-09) Rows 2260, 2261, 2263, 2264 (`PREREG_graph_folding`, `PREREG_junction_by_position`, `PREREG_near_ends`, `PREREG_graph_objection`, all 2026-12-09; objection: "the graph loses information"). With its paths a family graph spells back every input sequence (27 graphs) and keeps >= 0.992 of aligned pairs. Read by nodes it does lose: a copy passes one graph base more than once at 0.01-0.60 of its bases, and a junction held as a pair of nodes is then merged or lost. Two opt-in rules hold junctions by position on the copy's own path: `graph_compare.py --by-position` and `--near-ends` (an intron end = the exon's end base or the next base inward), and `PAN_JUNCTIONS=position | near` for `gene_graph.py`'s junction table. Headline figures, old and new: **splicing follows the lineage (row 2087, seven families): 0.639 with node pairs (424 / 240), 0.622 by position (407 / 247), 0.644 with near ends (419 / 232)**; **copies of a family splice alike (row 2249, four families): 0.821 node, 0.822 by position, 0.820 near ends; on sixteen unseen families 0.823 / 0.826 / 0.824**. On those sixteen the node rule shows 5,415 of the copies' 8,969 own junctions; silent copies against hidden models: precision 0.757 / 0.741 / 0.742, recall 0.437 / 0.448 / 0.457. Stated limits: of the junction pairs the graph joins beyond direct alignment, 0.598 of a sample are the same site by local alignment on the eleven seen graphs (bar 0.90 fails); JMJD7-PLA2G4B must be built on the 57 copies of its unit (the 358-member graph collapses onto 109 one-base nodes because 301 listed paralogs belong to another family). Node pairs remain the default. Row 2265 (`PREREG_near_direct_2026-12-09.md`, 20 more unseen families): `--near-direct` (two bases per end, nothing joined through a third copy) holds its five bars, but its additions beyond direct alignment are the same site only in repeat-built families (DAZ); on the eleven first graphs 0.294. **Recommended rule: by position** (own junctions 4,000 v 2,989; silent-copy recall 0.477 v 0.453 at precision 0.734 v 0.734 on that panel); the two-base rules stay opt-in.

(Since 2026-12-24 these are `rustle graph g2g / g2s / stage / junctions`, source `src/graph/`; `PAN_JUNCTIONS` is gone: `junctions.node.tsv` is the node table, `rustle graph junctions DIR OUT --near-ends` the other.) **DEFAULT 2026-12-09 (user):** junctions are held by position. `graph_compare.py` (g2g, g2s, stage, so the opt-in `graphcmp` stage too) and the `junctions.tsv` of `gene_graph.py` use it without a flag; `--node-pairs` / `PAN_JUNCTIONS=node` give the node rule back, the node table is still written as `junctions.node.tsv`. `--near-ends` / `PAN_JUNCTIONS=near` stay opt-in; `--near-direct` is removed (no better than `--near-ends`). `gene_graph.py`'s summary has a new last column `folded` (share of the loci's bases on a node the same locus passes more than once). Checked: both self-tests; on AMY, DAZ, POTE, GAGE the default equals the stored `--by-position` output and `--node-pairs` / `--near-ends` their stored outputs byte for byte; `folded` equals `graph_information.py` on five families. Consequence: `family_splicing.py` now reads the position table, so row 2087's lineage figure is 0.622 by default (0.639 with `PAN_JUNCTIONS=node`).

(2026-12-05) GOAL OF 2026-12-04 CLOSED BY THE USER'S READING (question dialog, 2026-12-05). Criterion 1: reach 908 of 991 (0.916) on 42 unseen families (with the floor of row 2160; 902 before). Criterion 2: met by not counting; the copy count holds paralogs and rows confirmed by name, the 1,632 candidates stay in the table, flagged, outside the count, and are stated as UNVERIFIED (five evidence lines closed: rows 2146, 2151, 2152, 2158, 2161). Criterion 3: met on Yoo's table VIII.38 (97 of 104 matched, 22 of 135 extra), which the rules were designed on; the independent X / Y copy counts of Makova 2024 fail the bars (0.795 not below, 0.688 close, Spearman 0.794 with the floor of row 2160) and are a STATED LIMIT (causes: no annotated ape paralog, large tandem arrays). Criterion 4: all paralog transcripts in every graph; recent expansions 1.02 to 1.47, CGB (1.59) and GOLGA2P (1.68) named exceptions. Say it this way; never 'validated against independent counts'.

(2026-12-05) Row 2161 (`PREREG_reciprocal_place_2026-12-05.md`): a row's own sequence aligned to another genome, passing when its best place is a counted family row. Not a measure: paralogs pass at 0.845 (bar 0.90) and flagged partners at 0.812 (bar 0.20 at most). Nothing is read from the candidates; they stay listed, not counted.

(2026-12-05) Row 2160 (`PREREG_short_queries_2026-12-05.md`): the copy table dropped every alignment under 1,000 columns, so a gene shorter than that never got a row in another genome. Floor is now min(1,000, 0.8 x query length): CXorf51 rows in the apes equal the published counts in 5 of 5 cells, reach of H3C 0 -> 3 of 4 and VCY 2 -> 13 of 14, longer families unchanged. Counting candidates at identity >= 0.95 on the X: 114 of 138 cells not below the published count (plain 109), close 103 both ways; bars fail, not adopted.

(2026-12-05) DEFAULT (user): `blocks_units.py famrows` now runs the form of row 2155 (`@clean@units@own@host@mutual`) without switches; `FAMILY@plain` gives the old behaviour. It prints, per genome, the copy count and the count of copies with a protein-coding gene (also `counts` in claims.json). Candidates stay listed, not counted; partners stay flagged; CGB and GOLGA2P are named exceptions to the size bar. Correction of the same day: the job scripts of rows 2153, 2155 and 2157 dropped the backslashes of the name expressions, so confirmed whole rows were not counted; reruns in the prereg docs (reach, joins, transcripts unchanged; Makova counts C1 0.767, C2 0.670, C3 0.787, all fail).

(2026-12-05) Row 2158 (`PREREG_coding_count_2026-12-05.md`) and the Y copy-by-copy look (in `PREREG_makova_counts_2026-12-05.md`): published Y copy places lifted to our sequences: 224 of 241 on a counted row; 99 of the 117 counted Y rows without a published copy are annotated pseudogenes. Counting only rows with a protein-coding gene, judged on the X: close in 106 of 138 cells (0.768), not below in 95 of 138, Spearman 0.798: all three just fail. What remains is missing copies (SPANX, GAGE arrays; BPY2, CXorf51 without a named paralog in the other apes), not surplus ones.

(2026-12-05) Row 2157 (`PREREG_makova_counts_2026-12-05.md`): counted rows of 31 X and Y families (form of row 2155) against the published copy counts of Makova et al. 2024 (tables S36 / S37), a truth never compared before. Fails: our count not below the published one in 128 of 176 cells (0.727), close in 119 of 176 (0.676), Spearman 0.800. 13 families agree in every species. Short where the other apes have no named paralog (BPY2: the two published copies per African ape are candidate rows), in arrays (SPANX, GAGE) and by reach (VCY); over by pseudogene copies (CDY, RBMY). Counting candidates too does not repair it (0.837 / 0.652): candidate rows are a mix of true copies and other sequence.

(2026-12-05) Row 2156 (`PREREG_yoo_copies_2026-12-05.md`): the 49 tables of row 2155 against Yoo's per-copy gene sheets 35 and 40. Both claims fail on a thin base (31 of 38 Yoo ape rows on a counted row, all 38 on a row of some kind; 57 of 89 counted rows without a Yoo row): the sheets list a subset of copies and are not a per-copy truth for families. Table VIII.38 stays the only one. Same doc: H3C and FAM197Y have reach zero because their paralogs are human-only (reach 0.958 without them); UGT1A is one shared-exon locus per genome; CGB unresolved.

(2026-12-05) Row 2155 (`PREREG_like_copy_2026-12-05.md`): paralog definition by a like copy, opt-in `@mutual` (a paralog is a seed, or its gene span and another paralog's cover half of each other in the same direction). Form `@clean@units@own@host@mutual` on 42 unseen families: reach 902 of 991, one row of 3,539 with two paralogs, all 2,701 paralog transcripts in the graphs, 27 paralogs left out, 66 of 1,057 paralogs set aside; graph within 1.5 x the longest row in both strict recent expansions (MAGED4, TMEM185) and five mostly recent ones. Yoo (design data): 97 of 104, extras 22 of 135. Limits: two strict recent expansions; reach zero in H3C and FAM197Y. Not the default.

(2026-12-05) Row 2153 (`PREREG_member_support_2026-12-05.md`; user rulings of 2026-12-05: host gene models are not copies, candidates listed-not-counted is acceptable, all families in scope with a paralog definition resting on literature or similarity / coverage). Form `@clean@units@own@host@support` on 35 unseen families: reach 0.909, no row with two paralogs, hosts 0.048 hold; transcripts fail in one graph (APOBEC3 76 of 77); size bar 4 of 6 new recent expansions (CGB 1.99, FAM41 1.54). `@support` (seed, family name, or mutual half cover of transcripts) sets aside 0.27 of listed paralogs and removes six copies Yoo lists: not a sensible paralog definition in this form, not adopted. `@host` behaves. Yoo extras examined: 4 of 29 were a scorer defect (blank gene cells), 25 of 139 with `@blank`.

(2026-12-05) Row 2152 (`PREREG_cat_names_2026-12-05.md`, `cat_names.py`): CAT gene names (`dl/cat.bed`, five non-human genomes) on the rows of seventeen tables. Both claims FAIL: paralog rows where CAT speaks are called family 148 of 260 (0.569); candidates resolved 92 of 1,886 (4 family, 88 other). CAT confirms the clean families fully (SMN, CTAG, C4, F8A, H2AB, DMRTC1, RHOXF2) and not the ones with candidates (GOLGA2P, PKD1P, FRG1, NOMO), where it names annotated paralogs differently too. Four evidence lines for candidates are closed (query identity, best gene, CAT exons, CAT names).

(2026-12-05) Row 2151 (`PREREG_cat_support_2026-12-05.md`, `cat_support.py`): the CAT annotations of the five non-human genomes (exon lines, no names) as independent evidence for candidate rows. FAILS as a measure: only 222 of 501 paralog rows carry a CAT exon (none in REXO1L, XKRY). Where CAT does speak, candidates are supported as often as paralogs (70 of 157 against 102 of 233), so the candidate rule probably undercounts copies there. Do not re-offer CAT exon lines as evidence; a CAT file with gene names would be a different test.

(2026-12-05) Row 2150 (`PREREG_host_models_2026-12-05.md`; opt-in `famrows FAMILY@clean@units@own@host`): a paralog that the other genomes' rows touch but do not reach is a host gene model (no own row, not in the graph paralog set). On five new recent expansions (F8A, H2AB, DMRTC1, XKRY, RHOXF2) all four claims hold (graphs 1.02-1.27 x longest row, 124 of 124 transcripts, reach 0.901), but the switch flagged nothing there, so it is untested; the size bar now holds on 9 of 11 unseen strict recent expansions without it. Whether a host gene model is a copy remains the user's decision.

(2026-12-05) Row 2147 (`PREREG_candidate_rows_2026-12-05.md`; `famrows FAMILY@clean@units@own SECOND NAME_REGEX`): a whole row without a paralog is counted only with a family-named gene on it, otherwise listed as `candidate` (not counted, not in the graph). Twelve new families: reach 0.933, no row with two paralogs, all paralog transcripts in the graphs. Size bar on five strict recent expansions FAILS (3 of 5; GOLGA2P 2.48, ARHGAP11 1.59, both with mixed paralog lists). Yoo with human seeds: 95 of 101 matched, extra rows 29 of 139 (0.209, bar 0.20 fails). 1,856 candidates (1,669 REXO1L), 120 with a transcript, unchecked. Not the default. Two repairs tried on seen families and dropped before registration (same doc): a host-gene-model flag (flags 807 of 2,362 paralogs) and a best-gene-of-the-other-genomes test for candidates (calls only 198 of 273 paralog rows family). Do not re-offer either in this form.

(2026-12-05) Rows 2132, 2134, 2146 (`PREREG_unit_queries`, `PREREG_own_places`, `PREREG_shown_by_sequence`, all 2026-12-05; `famrows FAMILY@clean@units@own`, `famgraph`): three panels of new families (7, 10, 11). Final table: a genome's own paralogs keep their annotated spans as rows, other queries add rows beside them; gene models over several copies get no row. Row 2146 on eleven unseen families: reach 355 of 391, rows with two paralogs 0 of 773, rows without a paralog set aside or shown 342 of 342 (names only 0.719; the sequence test is weak), paralog transcripts in the graph 989 of 989, the one strict recent expansion (NOTCH2NL) 1.43. Not the default; `@clean`, `@units`, `@own` are switches.
(2026-12-05) Row 2130 (`PREREG_graph_from_rows_2026-12-04.md`, `blocks_units.py famgraph`): one graph per family from the counted rows of row 2124's tables. Paralog transcripts as paths: CTAGE 264 of 264, FAM90A 214 of 214, ANKRD20A 109 of 110, SPDYE 277 of 283 (bar 0.99 in every family fails on SPDYE). Graph against the longest row: FAM90A 1.01, CTAGE 1.29, SPDYE 2.65, ANKRD20A 3.41 (bar 1.5 for recent expansions fails).
(2026-12-04) Row 2124 (`PREREG_clean_table_2026-12-04.md`, `famrows ... @clean@auto`, goal of 2026-12-04): fusion partners flagged, rows given a kind (paralog / partner / piece / whole / fragment; copy count = paralog + whole), Yoo scored. Unseen CTAGE, SPDYE, FAM90A, ANKRD20A: reach 498 of 515 holds; 250 of 301 rows without a paralog are set aside or confirmed (holds), but only 14 of 48 whole rows are confirmed by a family name (fails); 94 of 785 rows hold two paralogs (fails, FAM90A: one 27 kb gene model over several units). Yoo: 99 of 101 gene rows found; 142 of 248 counted rows have no Yoo row (128 from JMJD7-PLA2G4B's 358-member list). Spacing rule (`@auto`) not adopted.
(2026-12-04) DEFAULT of the copy table (`blocks_units.py famrows`), user decision, reach first: rows are kept by the rule of row 2121 (a longer candidate takes the place of the one row it overlaps); `@nogrow` gives the rule of row 2114. Price: joined rows in tight tandem units (USP17L, CT47A), weaker age per row. Sixteen families: 1,778 of 1,855 paralogs reached (old rule 1,712).
(2026-12-04) Row 2122 (`PREREG_keep_cap_2026-12-04.md`): two bounded forms of the longer-row rule (cap at 1.5 x the query's span; two-pass against the old rule's rows) on GAGE, USP17L, PMS2. Neither holds all three claims, so `@grow` stays the reach rule (user ranks reach first). Every growing rule joins USP17L's tandem units (0 to about 120 of 860 rows). Sixteen families: paralogs reached old 1,712, grow 1,778, cap 1,777, two-pass 1,762 of 1,855.
(2026-12-04) Row 2121 (`PREREG_keep_longer_2026-12-04.md`, `famrows ... @grow`): a candidate longer than the one kept row it overlaps takes its place. All three claims hold (unseen ANKRD36 + PRAMEF 358 of 365 paralogs reached, 16 of 400 rows with two paralogs; NBPF + NUTM2 140 to 166 of 180) and reach passes 0.90 in all thirteen families, but CT47A's tandem copies get joined (14 of 32 rows) and age per row falls in NPIP (0.85 to 0.60). Not the default. Row 2118 addenda: the bonobo NPIP no-gene rows are pieces of the arrays; the 30 touching no exon are partial copies (1 holds a whole transcript).
(2026-12-04) Row 2118 (`PREREG_core_order_2026-12-04.md`, `famrows ... @corelong`): core exons with candidates kept in the plain order. Repairs NPIP (132 of 152 paralogs, as plain; other-gene rows 143 to 90; all 14 human no-gene rows are NPIP genes in GENCODE) and is nowhere worse than plain on eleven families, but the registered bars fail on the unseen NBPF + NUTM2 (reach 0.800 under every rule about alike) and on the NPIP count. Not the default.
(2026-12-04) Row 2116 (`PREREG_core_exons_2026-12-04.md`, `famrows ... @core`): keeping rows on the exons a paralog shares with its subfamily does not remove the surplus rows on two unseen families (POTE + RGPD: 281 against 274 rows without a paralog; 2 of 131 other-gene rows named). The foreign sequence is in the paralog list: row 2082's rule counts 16 actin genes as POTE and RANBP2 as RGPD. Not adopted; opt-in switch.
(2026-12-04) Row 2115 (`PREREG_surplus_rows_2026-12-04.md`): the rows of row 2114 without a paralog (707 of 1,440) are mostly not family copies. Only 82 of 307 rows on another gene carry the family name and 37 of 77 human no-gene rows are a GENCODE gene of the family (both claims fail): gene-span queries carry neighbouring duplicated sequence and the foreign half of fusion paralogs (PKD1, USP32). Clean in CT47A, XAGE, SPATA31.
(2026-12-04) Row 2114 (`PREREG_member_rows_2026-12-04.md`, `blocks_units.py famrows`): the copy table with every annotated paralog of the six genomes as query. On four families not aligned before (GOLGA8, GOLGA6L, CT47A, XAGE) all four claims hold: 440 of 470 paralogs lie in a row built without their own genome, 34 of 975 rows hold two separate paralogs, human unannotated rows are GENCODE genes (36 of 40; gorilla 1 of 18), age per row AUC 0.708. NPIP 132 of 152, SPATA31 71 of 73, TBC1D3 84 of 89 (description). Rows outnumber paralogs two to one; the surplus is unchecked.
(2026-12-04) Rows 2112, 2113 (`PREREG_tbc1d3_rows_2026-12-04.md`, `PREREG_median_query_2026-12-04.md`): the copy table
with one own-copy query. Longest frame picks a fusion gene (USP6); the median paralog works for TBC1D3 but one query
finds only its subfamily in NPIP / SPATA31 (97 of 225). Age per row from nearest-row identity: AUC 0.88-0.94.

(2026-12-04) Row 2110 (`PREREG_unit_rows_2026-12-04.md`): the copy x gene table of a unit with rows built from the
genome (`blocks_units.py unitrows`, `r2110_unit_rows/rows_*/rows.tsv`) matches 100 of 104 gene rows of Yoo Table
VIII.38 and holds the unannotated copies; fragments under half a gene and age per row are open.

(2026-12-04) Row 2108 (`PREREG_annotation_units_2026-12-04.md`): units called on ANNOTATED paralogs return the
published units and nothing else (12 of 12, 0 of 450); unit graphs with per-copy tables for MAPKBP1 + SPTBN5 +
JMJD7-PLA2G4B and LRPAP1 + DOK7 + HGFAC (`r2108_annotation_units/unit_*/units.tsv`). The user keeps the unit graph
and its table (2026-12-04).

(2026-12-04) Row 2107 (`PREREG_blocks_units_2026-12-04.md`): four ways to couple duplicated blocks with the
all-against-all and the graphs; only the per-unit graph with its per-copy table helps (`blocks_units.py unit`,
`r2107_blocks_units/unit_graph/units.tsv`); block labels, the unit caller and block identity as age fail their bars.

(2026-12-04) Row 2103 (the family graph aligned back to the genome against single sequences,
`PREREG_graph_places_2026-12-04.md`) was run and is documented below ("Row 2103"): the graph finds no paralog that single sequences miss. Open: the
candidate places on no annotated exon are unchecked.

(2026-12-03) PARKED by the user after rows 2082 and 2087. A panel result, not a genome-wide one. Scripts, both
pre-registrations and this file are uncommitted.

**Question.** For the known multi-copy families: when did each copy arise on the ape tree, does it have a transcript,
and does a copy splice like its counterpart in another species (its lineage) or like the other copies of that species?
This is the pan-transcriptome reading of the family work: the same families, copy by copy, in six apes, on one
variation graph per family. The graph is a coordinate system; no read is aligned to it.

**Data.** Human A119b (CHM13), gorilla OR6737, chimpanzee, bonobo, Sumatran and Bornean orangutan; testis, one
individual each (human has 8-20 x the reads of the others). RefSeq annotations (human: the Liftoff projection).
Six uniform pipeline runs (assemble + families + copies, no SEDEF BED): workspace `r2087_pan_family_splicing/TAG/g.*`;
`evidence.gtf` = `g.copies.gtf` without the transcripts labelled `homology_only`.

### What was built (`bench/pan_graph/`, each with `--selftest`)
| script | does |
|---|---|
| `copy_age.py` | paralogs of a family in six annotations BY SEQUENCE (ape copies are `LOC` genes: symbols find nothing); class of each copy from its nearest copy in its own and in every other species: `single`, `specific` (younger than every split), `shared` (older than the split from the species listed), `unresolved`; assembled transcripts per copy |
| `family_splicing.py` | one graph per family (`gene_graph.build`): every copy's locus a path, its evidence transcripts paths on it, a junction = a graph edge; junction similarity of two copies over the junctions whose site both have |
| `lineage_junctions.py` | lineages by reciprocal nearest copies; the junctions a lineage uses in >= 2 species where another spliced copy of the same species has the site unused, with intron coordinates |
| `graph_places.py` | row 2103: a family's paralogs searched in a genome three ways (paralog isoforms, paralog loci one at a time, the family graph with GraphAligner), scored against the annotation with one species hidden; lists called places on no annotated exon |

### Results
**Row 2082, copy ages** (`docs/PREREG_copy_age_2026-12-03.md`; 11 families + 6 single-copy controls).
- First run FAILED the control gate (4 of 6): one multiple alignment of the longest transcripts mixes isoforms.
  Amendment 1 (pairwise distance): controls 5 of 6 follow the species tree, the four known gorilla expansions are
  `specific` in gorilla (4 of 4).
- Human copies `specific`: TBC1D3 9 of 12, NPIP 24 of 27, GOLGA8 28 of 33 (the last two against my prediction).
  Unresolved 15% of 1,223 multi-copy paralogs.
- MAPKBP1, SPTBN5 and JMJD7-PLA2G4B (Yoo 2025's gorilla expansions) are multi-copy in chimpanzee and bonobo too.

**Row 2087, splicing by lineage** (`docs/PREREG_pan_family_splicing_2026-12-03.md`; seven families of <= 100 copies:
CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3).
- Graph gate: 2,536 of 2,638 used junctions (0.961) have their site on the same nodes in the nearest spliced copy.
- P1 HOLDS: a copy is more similar in splicing to its nearest copy in another species than to that species' other
  copies in 424 of 664 comparisons with a difference (0.639; 58 equal). TBC1D3 232 / 146, SPATA31 141 / 63,
  SPTBN5 24 / 4, MAPKBP1 18 / 15, CT47A 8 / 8, LRPAP1 1 / 4. Post hoc, one vote per copy: 111 / 36.
- Transcript at `specific` copies 0.78, at `shared` + `single` 0.87 (seven human mainstays).
- Junction list (`graphs/lineage_junctions.tsv`): TBC1D3 55 of 221 junctions (26 beyond an orangutan pair),
  SPATA31 17 of 80 (9). Candidates to show after a look in a browser: the main TBC1D3 lineage in six species
  (human chr17:38911551-38912978), the SPATA31C1 lineage in five (human chr9:100068714-100073253), USP6 in six
  (human chr17:5023460-5023736).

**Row 2103, the family graph aligned back to the genome** (`docs/PREREG_graph_places_2026-12-04.md`; the seven
families of row 2087 and the six controls; annotations only, no reads).
Question: can the graph find paralogs a single sequence does not (a walk may switch between copies), so that
unannotated paralogs could be found with it? Test: for each species in turn its annotated paralogs are hidden, and the
paralogs of the other five are the queries (isoforms; loci) or the graph. A gene is found when one alignment record
covers half of its exon bases.

| arm | hidden paralogs found (295) | precision (genes) | control orthologs found (36) |
|---|---|---|---|
| I, paralog isoforms, spliced (row 2038's route) | 280 | 0.698 | 36 |
| L, paralog loci one at a time | 289 | 0.666 | 36 |
| G, family graph, GraphAligner on the regions a locus touches | 262 | 0.695 | 27 |

- Gate: G is below the 30 controls registered (it loses FOXP2 in 5 species, CFTR in 2, BRCA2 and MLH1 in 1 each):
  GraphAligner returns a long locus as several records. The two recall claims are therefore about this route.
- C2 FAILS (graph against loci -0.092 of the hidden paralogs, bar +0.05), C3 holds (precision +0.029), C4 FAILS
  (graph 18 paralogs behind the isoforms). Found by the graph and by neither other arm: 0. Found by the graph and
  not by loci: 1; the reverse: 28 (TBC1D3 14, SPATA31 5, SPTBN5 4, MAPKBP1 3, LRPAP1 2).
- Loci find more than isoforms (against my prediction): 8 of 14 gorilla LRPAP1 copies are missed by the isoforms.
- Hiding one paralog only (the same species' other copies stay): isoforms 287, loci 292 of 295.
- Outsider genes (I 121, L 145, G 115) are mostly relatives by description that failed row 2082's paralog rule
  (X antigen paralog 3-like and 5-like, ubiquitin carboxyl-terminal hydrolase 6-like, USP32, CT47C1, TBC1
  domain paralog 29); L and G add neighbours inside the duplicated segment (FAM106C-like, SRP68-like,
  HEATR6-like, EHD4). The precisions are lower bounds.
- With every paralog as query (the use case), called places on no annotated exon: isoforms 82 (27 with an assembled
  transcript of row 2087's runs), loci 30 (12), graph 322 (25; mostly fragments). `out/candidates.tsv`. Checked: see "When resumed", item 0.
- Rows 2282 / 2283 (2026-12-10, `docs/PREREG_testis_truth_confirm_label_2026-12-10.md`, `testis_truth.py`): junctions carried through a family
  graph to copies a cell line does not express, judged by a tissue that expresses them (testis A119b), are right 0.345 of the time on
  HG002 (83 copies; bar 0.60 FAILS) and 0.336 on WTC11, against a ceiling of 0.72 / 0.86 for the cell line's own introns and 0.73
  on expressed copies with hidden transcripts; with the curated model added as truth, 0.50. A carried junction labelled `confirmed`
  when the isoform DNA or protein route from the same source agrees is only +0.020 more precise (bar +0.10 FAILS; the DNA route
  confirms 96% of them), `alone` is right one time in four; the label is closed and nothing was built. The wrong confirmed
  junctions are mostly the source copy's alternative splicing at sites the target also uses, not misplacements.
- Rows 2286 / 2287 (2026-12-10, `docs/PREREG_trusted_carried_junctions_2026-12-10.md`, `trusted.py`): a carried junction called `trusted`
  (source and target >= 0.95 identical, both sites canonical on the target, carried by two expressed copies or from the source's most
  expressed isoform) is right 0.848 of the time on HG002's 83 unexpressed copies against 0.211 for the rest, holding 0.615 of the
  correct ones (development bar holds; the identity cut was read off HG002). On WTC11 0.647 against 0.292, holding 0.482 (under the
  bar). On mouse heart / cortex / adrenal against testis the graph carried only 25 junctions to 91 unexpressed copies (18 right), so
  the rule is not confirmed; nothing built, rule closed. Identity does the work; five in six wrong junctions have intact sites.
- Rows 2288 / 2289 (2026-12-10, `docs/PREREG_missed_introns_ledger_2026-12-10.md`, `missed_introns.py`): every intron that carrying from the
  nearest copy misses has a cause (A1 holds, none left as "other"). Four in five (0.79-0.88) are introns no other expressed copy of the
  family has at that place; one in eight belongs to another expressed copy than the nearest; the graph itself (an end not identical, a
  shifted site) loses 0.03-0.08. So no rule could find more than 0.65 / 0.74 of an expressed copy's introns from the sample's own
  copies (the graph finds 0.57 / 0.66) and 0.38-0.39 of an unexpressed copy's testis introns (0.27 / 0.31). Carrying from every copy
  at >= 0.95 identity adds 0.03 recall at -0.04 precision (bars fail); the nearest copy stays the rule, nothing built.
- **Row 2292 (2026-12-10), neighbourhood in place of alignment strength: CLOSED.** A relaxed protein rule for loci within 100 kb (open frame of 50 amino acids, 40 % similar positions, half of the longer protein, score floor from reversed neighbours) links neighbours 12-100 times as often as loci on different chromosomes, so position carries information. As a family rule it fails: unrelated pairs rise above 1.10 x on eight of thirteen samples (up to 1.28), and with every gene expressed it finds 7 of the 249 nearby missed pairs (1.5 % of the ceiling's gap). `bench/pan_graph/neighbour_links.py`, `docs/PREREG_neighbour_links_2026-12-10.md`.

### What may and may not be said
- Row 2103: "on a seven-family panel a single paralog sequence finds 95-98% of another ape's annotated paralogs, and
  aligning the family graph to the genome with GraphAligner finds none that the single sequences miss". Not: "a
  graph cannot find more" (the graph arm failed its control gate; no aligner made for long genome-to-graph
  alignments was tried; the families are young). Of the candidate places, say: "two unannotated, expressed copies in bonobo
  (MAPKBP1, TBC1D3), not yet looked at in a browser"; the human ones are all in the GENCODE / CAT set.
- "On a panel of seven families": two families (TBC1D3, SPATA31) give 582 of the 664 comparisons.
- The sequence-defined TBC1D3 family contains USP6 (one copy per species). Without USP6 the TBC1D3 share is 0.61.
- `specific` is a different age in each species (orangutan: younger than the Sumatran - Bornean split); do not
  compare shares of `specific` between species. Two orangutans satisfy ">= 2 species" trivially.
- Nearest copy = ortholog, no reconciliation; gene conversion makes old copies look young (unchecked).
- Junction use is binary, one individual and one tissue per species; annotated copies only.
- CT47A's graph is smaller than one locus: tandem units inside a locus fold onto each other.
- Intron coordinates of the list are not checked by eye.

### Rerun
Workspace `r2087_pan_family_splicing`: `labels.sbatch TAG` (human 2 h 20, others 20-33 min), then `splicing.sbatch`
(copy ages 3 min, seven graphs 12 min), then
`lineage_junctions.py species.tsv age graphs TBC1D3,SPATA31 > graphs/lineage_junctions.tsv`.
A new family list: edit `families.tsv` (family, seed species, regex on symbol or description).
`graph_places.py` (row 2103): workspace `r2103_graph_places`, `sbatch run.sbatch`; the alignments are kept, so a
rerun rescoring takes 4 min (9 min from nothing). The sequence step needs the default environment's Python (pysam);
seqwish runs inside each fold's own folder.

### When resumed
0. Row 2103's candidates were checked (`bench/pan_graph/candidate_check.py`, `out/candidates.checked.tsv`; the
   pre-registration's follow-up): human 18 of 18 are in the second annotation; of 58 ape places in neither
   annotation 2 are close, expressed, family-spliced copies (bonobo MAPKBP1 `NC_073262.2:15313562-15329908`,
   bonobo TBC1D3 `NC_073268.2:26755362-26762145`). Left: these two in IGV, and the 13 silent close copies. Do not re-offer the graph-to-genome
   alignment itself without another aligner or older families.
1. Two examples in IGV with the reads of two species each (visualization-workflow).
2. The four big families (NPIP, GOLGA8, GOLGA6L, JMJD7-PLA2G4B): the pairwise step of the graph is quadratic.
3. Gene conversion check and a real reconciliation before a branch is quoted for a copy; copies the annotation
   lacks (seeds aligned to the genomes).

---

<!-- chapter 9: formerly docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md -->

## Haplotypes on the family variation graphs, and what they do for assignment and expression

### Current state (2026-12-10, register rows 2304, 2305, 2306, 2311, 2313, 2318, 2322, 2324)

- **Question:** the family graphs compare copies with each other, so their bubbles are
  differences between copies (PSVs). How can they also keep haplotypes and errors; are the graphs useful at all; and
  would IsoCon / Strainy-style clustering overcome what they cannot do.
- **A family variation graph carries haplotypes when they are put in as paths** (row 2304). With HG002's maternal and
  paternal loci beside the CHM13 loci, a bubble is a PSV, an allele or mixed from the path names alone; the
  heterozygous sites are the published ones and reads follow the haplotype paths. Errors are never in the graph: they
  stay in the read alignments.
- **It does not help read-to-copy assignment, and cannot** (rows 2304, 2305). Not reading allele sites in the per-copy
  test changes nothing. Of the reads tied on CHM13, 0-4 % are decidable only with haplotype bases; half sit where
  even the individual's own assembly cannot be matched to single reference copies. Haplotype-aware assignment is
  CLOSED (the user's stop rule); no method was designed.
- **IsoCon-style clustering gives a count of expressed sequences per group of copies, not an answer for the arrays**
  (rows 2306, 2311). The count is stable on three samples; what a non-reference sequence is, is not. The existing
  opt-in `RUSTLE_COPIES_SEQUENCES=1` stays opt-in.
- **No default changed. Nothing is wired.** New tools: `bench/pan_graph/hap_graph.py`, `bench/copies_families/expressed.py`.
- All thresholds in the four rows are mine: the user set the goals without numbers.

### What was built (row 2304)

1. Copies and places: the tables of row 2085 (`hchm / hmat / hpat.copies.tsv`, `hmat2chm / hpat2chm.cp.tsv`).
2. Every copy of a family is cut whole (introns included) from CHM13 and from HG002 maternal and paternal (hg002v1.1).
3. Path names `CHM13#0#PLACE`, `HG002#1#PLACE`, `HG002#2#PLACE`. A haplotype copy takes a place only when its row is
   RIGHT at copy level and no other copy of that haplotype claims the place. Every other haplotype copy stays in the
   graph under its own name and is listed; a place without a haplotype copy is listed as missing. Nothing is forced.
4. Graph: `psv_colors.build` unchanged (minimap2 asm20 all against all, best record per ordered pair, seqwish).
5. Bubble: substitution site of `psv_colors.site_colors` (ultrabubble of `vg snarls`, no folded repeat). Over the
   places: **PSV** = every place has one allele and two places differ; **allelic** = some place has two alleles and the
   one-allele places agree; **mixed** = some place has two alleles and the one-allele places differ.
6. Reads are not aligned to the graph: they are read at the reference path's coordinates from the CHM13 BAM (RNA reads
   are spliced, GraphAligner is not).

Families: 278 candidates outside the 32 of row 2102 (2-30 copies, no copy over 200 kb, a place with both haplotypes),
in hash order. Panel A = first 24; panel B = the 11 with >= 30 carrying reads; extension = the next 24; 24 of the 32
seen families pass the size rule and are reported without bars. 79 graphs in all.

### Evidence

#### Row 2304: does the graph carry haplotypes (`docs/PREREG_hap_graph_2026-12-10.md`)

| criterion | panel | result | bar | |
|---|---|---|---|---|
| paths spell their input exactly | A | 206 of 206 | all | HOLDS |
| placed haplotype path nearest to its own copy | A | 104 of 105 = 0.990 | 0.90 | HOLDS |
| heterozygous sites v GIAB v4.2.1, precision | A | 527 of 528 = 0.998 | 0.90 | HOLDS |
| the same, recall | A | 527 of 589 = 0.895 | 0.80 | HOLDS |
| reads with >= 2 heterozygous sites follow one haplotype | A | 1,473 of 1,496 = 0.985 (shuffled 0.360) | 0.90, +0.25 | HOLDS |
| per-copy test, allele sites not read: right / wrong | B | 161 / 23 -> 162 / 22 (184 judged, bar 200) | -20 % wrong or +5 % right | NOT JUDGED |
| the same with the tie-resolved truth of row 2256 (amendment 1, post hoc) | B | 529 / 31 -> 529 / 30 | same | FAILS |

Panel A: 7,887 bubbles = 6,691 PSV, 1,129 allelic, 67 mixed; 110 haplotype copies placed, 26 listed, 30 places
missing a haplotype copy. Weaker where the reads are: on panel B precision 0.886, recall 0.658; on the seen families
the nearest-copy check is 171 of 193 = 0.886 and the per-copy test moves 2,017 / 196 -> 1,964 / 184.
GIAB v4.2.1 is the one truth here that does not come from the HG002 assembly.

#### Row 2305: how much could haplotypes help (`docs/PREREG_hap_prize_2026-12-10.md`)

Class of every read the tie table lists at >= 2 loci, all of them places of one family graph:

| set | tied reads | reference bubble inside the read | only the haplotypes differ | undecidable | unknown |
|---|---|---|---|---|---|
| 55 unseen families (the bar) | 2,478 | 0.439 | 0.000 | 0.004 | 0.556 |
| 24 seen families | 13,598 | 0.474 | 0.040 | 0.010 | 0.476 |

- `unknown` = no bubble separates the reference copies inside the read AND a tied place has no haplotype copy placed
  at copy level (arrays: F260, F3, F66). This class was added in the pre-registration.
- Bar: the middle class >= 0.10. FAILS. Of the 538 middle-class reads only 73 carry a base that points to one place
  (9 of 13 judged right).
- Wrong against right carrying reads (204 v 2,505): best haplotype hit on a copy without a copy-level place 0.858 v
  0.544; crosses a mixed bubble 0.632 v 0.337; place nearer to another copy 0.015 v 0.043; none of the three 0.103 v
  0.365. Bar 0.30 at 2 x: NO CAUSE DOMINATES. The frequent causes mark the hard families, not the wrong reads.
- Rows 2044 and 2256 were checked first and do not hold this count (2044: 91 % of the reads undecidable on HG002's
  own haplotypes are identical in both copies over the read).

#### Row 2306: sequences per group of copies (`docs/PREREG_expressed_sequences_2026-12-10.md`)

`expressed.py` on the table of the sequence test: copies C, sequences S (in the isoform that shows the most), and
`at_most_copies` (S <= C) / `alleles_suffice` (C < S <= 2 C) / `more_than_two_per_copy`. HG002, row 2219 run.

| bar | result | |
|---|---|---|
| non-reference sequences on neither haplotype <= 0.20 | 65 of 464 = 0.140 | HOLDS |
| count equal to the haplotypes' >= 0.80 | 472 of 549 = 0.860 | HOLDS |
| `unknown` reads of row 2305 on a kept sequence >= 0.60 | 862 of 7,852 = 0.110 | FAILS |
| groups holding them: on neither haplotype <= 0.20 | 33 of 125 = 0.264 | FAILS |
| groups holding them: count equal >= 0.80 | 129 of 143 = 0.902 | HOLDS |

226 groups: 216 / 7 / 3; 328 sequences on 1,565 copies. The statement that can be made is "at most S of the C copies'
sequences are expressed".

#### Row 2311: is the sequence count fit to be a default (`docs/PREREG_sequences_default_2026-12-10.md`)

| bar | sample | result | |
|---|---|---|---|
| stage finishes, step <= 20 % of the wall | mouse testis (C57) | 7 s of 468 s; report column present | HOLDS |
| groups with a non-reference sequence <= 0.15 | mouse testis | 64 of 275 = 0.233 (in any cell of the group: 70 = 0.255) | FAILS |
| groups with more sequences than copies <= 0.05 | mouse testis | 4 of 275 = 0.015 | HOLDS |
| non-reference sequences on neither haplotype <= 0.20 | gorilla KB3781 | 31 of 70 = 0.443 | FAILS |
| count equal to the haplotypes' >= 0.80 | gorilla KB3781 | 116 of 127 = 0.913 | HOLDS |

Looked at after the outcome (no bar, post hoc):
- Gorilla: 28 of the 31 sequences on neither haplotype are at two loci of the X chromosome (NC_073247.2 at 11.9 Mb:
  20, plus 4 partly; at 62.2 Mb: 8). Everywhere else 3 of 38 = 0.079. The working notes already recorded on
  2026-11-25 that the gorilla's 0.44 sat at two X loci (CD99 in the pseudoautosomal region, where the assemblies hold
  one sequence and the male has two alleles, and X:62.25 Mb). The 62.2 Mb locus matches; whether 11.9 Mb is the CD99
  locus was NOT re-checked here. So the failure is the same two loci as before, not a spread property of the sample.
- Mouse: not a Y-chromosome effect. 124 of the 275 groups are on chrY, 21 of them with a non-reference sequence;
  off chrY 43 of 151 = 0.285. 39 of the 64 groups keep no reference sequence in their largest cell. What they are:
  see "Open items, checked".

### What may be said, and what may not

- Say: a variation graph of a family holds copies, alleles and, through read alignments, errors; with the individual's
  haplotypes as paths its allele sites agree with published calls at 0.998 / 0.895 and reads follow the haplotype
  paths at 0.985.
- Say: this is the best case (the individual's own assembly); a panel without the individual knows less (rows 2033,
  2111).
- Say: for arrays the unit that can be reported is the set of tied copies; "at most S of the C copies' sequences are
  expressed" holds in 216 of 226 groups on HG002.
- Do not say: that the graph, haplotype paths or clustering improve read-to-copy assignment. Rows 2102, 2111, 2133,
  2304 and 2305 say they do not.
- Do not say: that a non-reference sequence of the sequence test is a variant of the individual. On an inbred mouse
  a quarter of the groups show one.
- Do not say: "0.44 of the gorilla's sequences are unexplained" without the two X loci (0.079 elsewhere, post hoc).

### How to run it again

Environment: `PATH=$E/default/bin:$E/graph/bin` with `E=~/.pixi/detached-envs/rustle-7434162673922408322/envs`.
- Row 2304: `~/ws/r2304_hap_graph/run.sbatch`, then `rerun.sbatch` (5 min each). `hap_graph.py panel | build | sites |
  truth | phase | mask | labels | carry`; SPEC = `SAMPLE#HAPLOTYPE=GENOME.fa,COPIES.tsv[,PLACES.cp.tsv]`.
- Row 2305: `~/ws/r2305_hap_prize/run.sbatch` (5 min). `hap_graph.py tied | hits | causes`.
- Row 2306: `~/ws/r2306_expressed_sequences/run.sbatch` (12 min). `expressed.py SEQUENCES.tsv OUT.tsv`.
- Row 2311: `~/ws/r2311_sequences_default/run.sbatch` (8 min).
- Both scripts have `--selftest`.

### Files

| what | where |
|---|---|
| graphs, paths, listing, site tables per family | `~/ws/r2304_hap_graph/g/FAMILY/{graph.gfa,loci.fa,paths.tsv,listing.tsv,sites.tsv,near.tsv}` |
| per-copy test with and without the mask | `~/ws/r2304_hap_graph/{base,mask.B,mask.seen}.*`, `amend1.txt` |
| class of every tied read | `~/ws/r2305_hap_prize/tied.{U,S}.tsv` |
| causes per carrying read, best haplotype hits | `~/ws/r2305_hap_prize/causes.*.tsv`, `hits.tsv` |
| sequences and per-group statement, HG002 | `~/ws/r2306_expressed_sequences/hg.sequences.tsv`, `hg.expressed.tsv` |
| mouse run with the opt-in, gorilla lookup | `~/ws/r2311_sequences_default/mm/x.*`, `kb/result.txt`, `kb/where.tsv` |
| GIAB HG002 v4.2.1 (GRCh38), chain hs1 -> hg38 | `~/ws/giab_hg002_v4.2.1/` |

### Faults and deviations, on the record

- Row 2304, first job: two faults of `hap_graph.py` voided criteria 2-4 (the heterozygous sites were not read from the
  site table; the masked run did not start). Fixed, no rule touched, steps re-run on the same graphs.
- Row 2304, criterion 4: not judged with the registered truth; amendment 1 chose a wider truth after seeing that.
- Row 2305 rewrote the site tables of row 2304 with one more column (`turned`) and `near.tsv`; bubble counts identical.
- Row 2311 was first registered as 2307; another session had taken 2307-2310 minutes earlier. The first job was
  cancelled before any result, the row renumbered.
- Row 2311: the registration said the failing samples would be named in the driver's header. The driver is a shared
  file and was not touched; the note is here and in the pre-registration.
- `expressed.py` counted an isoform across the loci the reads are read at (an isoform index belongs to one locus).
  Found while checking the open items, fixed (self-test extended), the three statement tables recomputed: no verdict
  changes. Before / after: HG002 215 / 8 / 3 and 463 sequences -> 216 / 7 / 3 and 328; mouse 66 of 275 -> 64 of 275;
  gorilla 114 sequences -> 109. The old figures stay in the pre-registrations under SUPERSEDED.
- I told the user on 2026-12-10 that the gorilla's 0.44 "was never resolved". That was wrong: N4 of
  The working notes record the two X loci. Corrected the same day.

### Limits

One individual with an assembly (HG002), one tissue each. Substitutions only: indels can separate copies too, so
"a reference bubble inside the read" is a lower bound. The assignment truth comes from the same two assemblies as the
haplotype paths. A third of the haplotype copies have no copy-level place and stay outside the labels. One record per
ordered pair in the graph build: a locus with a large rearrangement is aligned in part. GIAB v4.2.1 leaves out most
segmental duplications (0.88 of panel A is covered, less on the read-rich families).

### Open items, checked (2026-12-10, post hoc, no bar; `~/ws/r2311_sequences_default/posthoc.py`)

1. **The gorilla locus at X:11.9 Mb IS CD99.** RefSeq gene CD99 lies at NC_073247.2:11,949,041-11,999,977; the locus
   read at is `DN_NC_073247.2_11949031_10` (20 sequences on neither haplotype, 4 partly). The second locus is
   LOC101146541 at 62,249,484 (8). Both are the loci N4 named on 2026-11-25. Elsewhere 3 of 38 = 0.079.
2. **What the mouse's non-reference sequences are** (103 sequences in all cells; an inbred animal, so none is an allele):

   | kind | sequences | reads |
   |---|---|---|
   | two or more linked sites | 58 (0.56) | 682 |
   | one homopolymer insertion or deletion, nothing else | 18 (0.17) | 144 |
   | one substitution, not A>G | 16 (0.16) | 288 |
   | one substitution, A>G or T>C (editing-like; the fold needs two) | 6 (0.06) | 109 |
   | another insertion or deletion only | 5 (0.05) | 52 |

   More than half carry linked differences and sit in gene families whose other paralogs are outside the tied group:
   histone H2ac23 (228 and 144 reads), ribosomal-protein and other processed pseudogenes (Gm12033, Rpl39-ps,
   Rpl7a-ps12), Enox1 / Gm10132. They are sequences of a copy that is not one of the group's places (another family
   paralog, or a copy GRCm39 lacks); without an assembly of the animal the two cannot be told apart. About a sixth
   are single homopolymer indels, the usual sequencing artefact. The haplotypes stage finds two haplotypes in 79 of
   4,403 genes on this animal, so it is inbred as assumed.
3. **Where the array reads are that the test does not reach** (HG002, the 7,852 `unknown` reads of row 2305):

   | where | reads |
   |---|---|
   | on a kept sequence | 862 (0.110) |
   | tied exactly, their loci in a tested group, on no kept sequence | 3,641 (0.464) |
   | tied within 10 but not exactly: outside the test, which reads exact ties | 3,340 (0.425) |
   | tied exactly, no kept sequence in the group | 9 (0.001) |

   So two things keep them out, about equally: the test's scope (exact ties only), and reads that enter a tested
   group but support no kept sequence (the test sets aside a read whose pattern fits several longer sequences, and
   sequences with one read). How the 0.464 splits between those two was not measured.
4. **A default that reports only the count.** Nothing has to be built: the report already takes one column from the
   test, `tied_sequences` (the count per copy and family); the alleles and read names stay in the side table
   `PREFIX.copies.sequences.tsv`. Without `--fasta` the stage says so and skips the step. Switching the opt-in on IS the
   count-only default. For it: the count agrees with the haplotypes' at 0.86 (HG002) and 0.91 (gorilla), almost no
   group exceeds its copies, 7 s on mouse and 63 s on HG002. Against it: the count includes sequences that are not
   in the animal at that place (mouse above), a sixth of them plain homopolymer indels; sequences without a
   substitution were never looked up on a haplotype (41 on HG002, 14 on the gorilla). The decision is the user's.

### Still open

Checked as row 2313 (`docs/PREREG_sequence_followups_2026-12-10.md`, `~/ws/r2313_sequence_followups/checks.py`):
- **A. How the 0.464 splits (row 2313):** intron chain fits several longer chains 3,175 of 3,641 (0.872); in a
  sequence with one read 439 (0.121); variant pattern fits several sequences 24 (0.007). The reads are set aside at
  the split by isoform, before any sequence is compared.
- **B. Folding run-length insertions / deletions (row 2313): NOT a candidate.** It removes 51 of 1,435 sequences on
  HG002 and raises the count agreement a little (472 -> 480 of 549; gorilla 116 -> 117 of 127), but the mouse stays
  at 53 of 275 = 0.193 (bar 0.15), and the premise (such sequences are not in the DNA) is not shown: by the window
  lookup 0.180 are on neither haplotype on HG002, 0.706 on the gorilla (not judged, see C).
- **C. Sequences without a substitution (row 2313): NOT JUDGED.** The window lookup failed its own validity bar
  (same class as the site lookup in 382 of 464 = 0.823, bar 0.85). Unjudged figures, upper bounds: on neither
  haplotype 10 of 41 on HG002, 10 of 14 on the gorilla.

#### Row 2318: a sequence test that keeps partial reads (`docs/PREREG_partial_reads_2026-12-10.md`)

`recurrence_test.py --partial-reads` (opt-in): reads whose intron chain fits several isoforms are grouped by chain and
tested on the span they cover with the reads of those isoforms; rows with isoform `P<n>`.

| bar | result | |
|---|---|---|
| `unknown` reads on a row >= 0.40 | 3,191 of 7,852 = 0.406 (was 0.110) | HOLDS |
| on neither haplotype <= 0.20, all groups / array groups | 107 of 1,046 = 0.102 / 44 of 308 = 0.143 | HOLDS |
| count agreement share not lower | HG002 0.860 -> 0.785, gorilla 0.913 -> 0.874 | FAILS |
| new lookup valid >= 0.85 | 430 of 464 = 0.927 | HOLDS |
| sequences without a substitution on neither haplotype <= 0.20 | HG002 8 of 41, gorilla 9 of 14; pooled 0.309 | FAILS |
| cost <= 900 s | 91 s | HOLDS |

It reaches the array reads and its sequences are in the DNA (rows from partial reads: 0.072 on neither haplotype),
but the cells of partial reads over-count (112 of 412) and a quarter of their sequences mix two real ones. Not a
candidate for the count. The lookup for any allele (`~/ws/r2318_partial_reads/lookup2.py`) is valid.

Left open after that:
- The over-count of the cells of partial reads: the existing rows are untouched (their agreement stays 472 of 549
  and 116 of 127); one visible cause is rows with the same alleles in one cell (56 surplus rows in 33 of 419 cells on
  HG002). The user allowed that second design: row 2322 below.
- The gorilla's sequences without a substitution (9 of 14 on neither haplotype).

#### Row 2322: second design, rows with the same alleles joined (`docs/PREREG_partial_joined_2026-12-10.md`)

The user lifted the stop rule of row 2318 once. `--partial-reads joined`; the design was chosen after row 2318's
numbers were seen. Reach 0.407, on neither haplotype 0.104 / 0.145, cost 93 s: hold. Count agreement HG002 761 of
963 = 0.790, gorilla 154 of 175 = 0.880: FAILS again (joining removes 71 of 2,620 rows). Last design.
**Closed as:** a sequence test on partial reads reaches 0.41 of the array reads and reports sequences that are in
the DNA (0.07 of its own rows on neither haplotype), but it cannot count them: its cells over-count in 107 of 414.
Usable to say WHICH sequences are expressed in an array, not HOW MANY.

#### Row 2324: third design, compatible sequences joined (`docs/PREREG_partial_compatible_2026-12-10.md`)

Allowed by the user after row 2322; chosen after two outcomes and a look at the over-count (1,144 of 1,735 row pairs
in cells of partial reads were one copy and haplotype split in two). `--partial-reads compatible`: sequences that
agree at every site both cover become one row; one that fits several disagreeing ones is set aside.

| | plain (2318) | joined (2322) | compatible (2324) | bar |
|---|---|---|---|---|
| reach of the `unknown` reads | 0.406 | 0.407 | 0.351 | >= 0.40 |
| on neither haplotype, all / array groups | 0.102 / 0.143 | 0.104 / 0.145 | 0.119 / 0.187 | <= 0.20 |
| count agreement, HG002 | 0.785 | 0.790 | 0.813 | >= 0.860 |
| count agreement, gorilla | 0.874 | 0.880 | 0.880 | >= 0.913 |
| partial rows that are one real sequence | 0.773 | 0.785 | 0.861 | none |

**"Sequence test for the arrays" is CLOSED** (the goal's stop rule: reach failed). Reach and count agreement trade
against each other; no design meets both. The switch keeps its three modes in the tool, unwired.

## Soto replication in Rust (2026-12-15): driver stage `soto`, binary `soto`, SEDEF runner

**What it is.** Soto et al. 2025's SD98 gene families (Cell 188:5363; the reconciled recipe of
`bench/soto/soto_replication.py`) as a Rust binary (`src/soto.rs`) and a no-BAM driver stage that runs on any annotated
genome: SD98 regions (SEDEF identity >= 0.98, both sides, merged) -> SD98 genes (>= 1 exon fully inside a region) +
the explicit curation rule -> Soto's exon map-back (`minimap2 -c --end-bonus 5 --eqx -N 50 -p 0.5`, same-strand >= 99 %
cover) -> per-pair famCN MAD < 1 families grown through coding / unprocessed genes (a cover, collapsed for the table).
Concordance with Soto, not an independent replication (register T15 / 858: famCN is part of their definition).

**Parity with the Python (checked 2026-12-15, CRLF aside).** Byte-identical: `genesets`; `curate` (5,154 SD98 genes,
1,864 eligible, 72 dropped -> 1,792; eligible / full / dropped tables, both `--full-source`); `edges` (12,231 edges =
`bench/soto/shared_exons_5154_exon_mapback.tsv`, 103 s on 32 threads, minimap2 2.30); `cluster` with S1C famCN and
`--no-cn-gate`, both cover tables; `famcn --interval sd98|exons` on 10 WSSD tracks (pyBigWig Python against
bigBedToBed Rust; numpy's pairwise summation copied); `score` (ARI, exact, pair P/R/F1; four variants); `ladder` (with
`--split` and `--drop-family ID_356`; our 268-track table: sequence only 0.7307 / 345, exons 0.8855 / 375, Soto's interval
0.9277 / 411, S1C 0.9698 / 479); `famcn-intervals` = `famcn --intervals` with the S1E v2.0 -> v1.0 liftover (61 lifted
intervals with the acrocentric anchors; 6 refused near a regime switch). Ported 2026-12-16 (user): `nesting` (with our
268-track table, and without the full geneset at grid 0.5,1,3), `dennislab` (median and mean, TSV and log), and the
bipartite matching of `score` (`--only bipartite|all`; Rust's default stays `pairs`, so the stage's score.txt is
unchanged): byte-identical on runs A, B, C, a held-out `--drop-family ID_356 --show-worst 20` variant and the dennislab
families on the eligible-only universe. The matching is scipy's linear_sum_assignment step for step (a unit test pins
scipy 1.18.1's choices on tie-heavy matrices). The Python `nesting` printed set order in two places (pieces of an
exception, ties of the split table), which changed with PYTHONHASHSEED; both are now sorted, in Python and Rust alike.
Not ported (Python only): the SEDEF-CIGAR edges path, the component-split `cluster`, streaming WSSD tracks from UCSC,
`curate --out-features`.

**Inputs of the human replication:** `bench/soto/fetch_inputs.sh DIR` (login node): CHM13 v1.0, CAT v4 as BED, Soto's SD98
regions from the hub's SEDEF track (reproduces their 817 regions / 97,797,568 bp exactly), the 271 WSSD tracks,
bigBedToBed. On Fritz: workspace `soto_inputs/`.

**Runs** (workspace `soto_rust/`, `tools/rustle_pipeline.sh rustle soto --fasta t2t-chm13-v1.0.fa --gff cat_v4.bed --out P`;
`RUSTLE_SOTO_SD98_BED=sd98_v1.bed` and `RUSTLE_SOTO_TRUTH=bench/soto/soto_famCN_S1C.tsv` in all three):

| run | genes | famCN | ARI | exact | pair P / R |
|---|---|---|---|---|---|
| A headline (`RUSTLE_SOTO_GENESETS=s1c RUSTLE_SOTO_FAMCN=S1C`) | S1C | S1C | 0.9698 | 479 / 491 | 1.000 / 0.942 |
| B (`GENESETS=s1c RUSTLE_SOTO_WSSD_DIR=wssd`) | S1C | ours, Soto's interval, 268 SGDP | 0.9277 | 411 / 491 | 0.976 / 0.884 |
| C fully native (`RUSTLE_SOTO_WSSD_DIR=wssd`) | curation rule, every SD98 gene | ours | 0.9241 | 398 / 491 | 0.975 / 0.879 |

A = the Python headline; B = the Python ladder's rung "our famCN, 268 samples, Soto's interval" to four decimals (so `famcn`
holds on all tracks, not only the 10 of the byte check); C uses S1C only to score. Wall: A 2 min, B 6 min (famCN 4 min,
cached in `PREFIX.soto.famcn.matrix`), C 2 min with that cache, 32 threads.

**Other genomes.** Without `RUSTLE_SOTO_SD98_BED` the regions come from the genome's SEDEF table (`RUSTLE_SEDEF_BED` or
`FASTA.sedef.bed`). No ape genome on Fritz has one (2026-12-15); make it with `tools/sedef/run_sedef.sh GENOME.fa OUTDIR`
(upstream SEDEF at a pinned commit + `tools/sedef/sedef_sh.patch`, the align-bucket retry with the > 5 Mb guard; writes
`OUTDIR/genome.sedef.bed`, NOT the `GENOME.fa.sedef.bed` sidecar: the driver reads that by default, so linking it there
changes every later run on the genome; set `SEDEF_SRC` to a clone made on a login node). Without a SEDEF table,
`RUSTLE_SEDEF_BED=sdscan` takes Rustle's own scan instead (next section: it runs, but does not reproduce SEDEF's SD98
genes; the old "recall about 0.40" of V1 / V1b predates scan v6). Upstream SEDEF at this commit writes its own layout (align_length in column 14, so fracMatch
is column 22 and the CIGAR 34, no filter_score); the published tables (CHM13, `sedef_dl/gorilla`) have fracMatch in 21.
`soto regions`, `rustle sd-core` and `tools/sdcore.py` tell the two apart from the first row. Full-size check
(gorilla KB3781, 72 cores, 1 h 26 min, 5 align buckets OOM-killed and retried by the runner): 252,784 SD rows, every one
at the coordinates of a row of the published `sedef_dl/gorilla/final.bed` (253,029 rows); SD98 regions 1,591 / 194.2 Mb
against 1,583 / 196.3 Mb; stage `soto` gives the same 301 families from either table. Yeast (SCE): SEDEF 43 s, 1,635
SD rows; stage `soto` with the SCE GTF (`RUSTLE_SOTO_X=none RUSTLE_SOTO_SKIP=Mito`): 84 SD98 regions, 233 SD98 genes,
489 edges, 29 families (sequence only).
Gorilla (KB3781 genome, RefSeq GFF3, SEDEF `sedef_dl/gorilla/final.bed`, `RUSTLE_SOTO_X=NC_073247.2
RUSTLE_SOTO_SKIP=NC_073248.2,NC_011120.1`; workspace `soto_rust/ggo/`, 2 min on 32 threads): 1,583 SD98 regions (165.8 Mb),
3,457 SD98 genes, 1,687 eligible, 10,906 edges, 301 families sequence only; the largest joins 236 genes (ARHGEF7, FOXD4L1,
KANK1, ...), the over-merge the human sequence-only rung shows (ARI 0.73). RefSeq names pseudogenes `pseudogene`, which
Soto's eligibility grep (`protein_coding|unprocessed_pseudogene`, GENCODE terms) does not match: on RefSeq only coding genes
are eligible. Without WSSD tracks for a species the famCN gate is off (`--no-cn-gate`): Soto's copy-number split then needs a famCN table
(`RUSTLE_SOTO_FAMCN`). Name the X chromosome (`RUSTLE_SOTO_X`) and the skipped ones (`RUSTLE_SOTO_SKIP`) on RefSeq-named
genomes, whose chromosomes are not called chrX / chrY / chrM.

### Genome-only path: `soto` on sd-scan's SDs (rows 2523, 2523b, 2523d, 2523e, 2529; 2026-12-19/20)

**Recipe** (genome + annotation, no SEDEF table): `RUSTLE_SEDEF_BED=sdscan tools/rustle_pipeline.sh rustle soto --fasta G.fa
--gff ANNOT --out P` (stage `sd` scans once, BED-only mode, cached by the FASTA's md5: 12 min gorilla, 16 min CHM13 v2.0 on
72 threads). Two fixes made it run at all (pushed 55e9b13c): the driver's `sdscan_bed` called `say` before it existed in
the no-BAM stages (exit 127), and `soto`'s GTF reader now takes the name and biotype from gene lines when exon lines
lack them (Liftoff / CAT GTFs gave 0 eligible genes).

**The genome must be soft-masked.** sd-scan seeds through uppercase bases; on Soto's hub FASTA of CHM13 v1.0 (no lowercase
at all) it was killed for memory at 250 GB. Stage `sd` now refuses a genome over 200 MB with < 1 MB lowercase in its first
100 MB (`RUSTLE_SD_ALLOW_UNMASKED=1` scans anyway). The human test bed is therefore CHM13 v2.0 (`chm13v2.0.fa`, masked)
with `annot_related/chm13.related.gtf` (v2.0 coordinates, the same CHM13_G / LOFF_G ids as S1C) and run C's famCN by gene
id (`RUSTLE_SOTO_FAMCN=soto_rust/runC/c.soto.famcn.tsv`): with the SEDEF sidecar this reproduces the v1.0 fully native
run (ARI 0.9225 v 0.9241).

**Result (row 2523, FAIL).** Scored against S1C on CHM13 v2.0, only the SD source differing:

| SD source | eligible genes | ARI | exact | pair P / R |
|---|---|---|---|---|
| SEDEF + famCN | 1,923 | 0.9225 | 397 / 491 | 0.974 / 0.876 |
| sd-scan + famCN | 2,147 | 0.8790 | 355 / 491 | 0.866 / 0.894 |
| SEDEF, sequence only | 1,923 | 0.7318 | 335 / 491 | 0.587 / 0.977 |
| sd-scan, sequence only | 2,147 | 0.7218 | 308 / 491 | 0.579 / 0.964 |

sd-scan's SD98 regions cover 0.746 of SEDEF's SD98 bases (0.089 outside). Against each genome's SEDEF-driven families
(sequence only): gorilla pair P 0.669 / R 0.929, chimpanzee 0.811 / 0.995.

**Why (rows 2523b, 2523d).** Of 327 genes eligible only with sd-scan, 290 lie where SEDEF has the same SD at 0.90-0.98.
Cutting sd-scan rows at long indels does not help (row 2523b arm: gorilla P 0.669 -> 0.712, chimpanzee 0.811 -> 0.812).
Re-aligning both callers' rows with minimap2 (asm20, `--eqx`): sd-scan's fracMatch matches the independent aligner (median
-0.0003, within 0.005 on 177 / 217 rows); SEDEF's published fracMatch reads lower than minimap2 on 0.92 of its rows
(median 0.002); 94 of the 134 largest-class genes have both callers between 0.97 and 0.99. sd-scan's identity is not
inflated: the extra SD98 genes are threshold rows, and SEDEF's number is the low one. SD98 as Soto defines it is
SEDEF's fracMatch.

**Calibrated cut (row 2529, FAIL).** Since SEDEF reads lower, SD98 from sd-scan rows >= 0.98 + d: on CHM13 every d in
0.002-0.008 lowers ARI (0.872 at 0.002 to 0.858; precision up to 0.950, recall and cover fall faster); TEST at d = 0.002:
gorilla pair P 0.669 -> 0.684, chimpanzee 0.811 -> 0.872 (bar +0.10 fails both). The callers disagree row by row near
0.98, not by a constant offset: to reproduce Soto's SD98 genes use SEDEF (`tools/sedef/run_sedef.sh`); sd-scan's SD98
set is a different, self-consistent one (its identity matches an independent aligner).

**What makes SEDEF read lower (row 2523e, 2026-12-20).** Not the formula: SEDEF's `stats` computes fracMatch as matches /
columns with a base on both sides (split only at >= 100 N, pieces >= 900 columns), exactly sd-scan's number. The aligner:
SEDEF fills its chains with KSW2 (match 5, mismatch -4, gap open 40, extend 1), and so prefers mismatches, which fracMatch
counts, to small indels, which it leaves out. With SEDEF's scoring on the same coordinates, sd-scan's rows read 0.0019
lower and SEDEF's own rows come back unchanged (median 0.0000). The rest of the per-gene gap (median 0.0136) is SEDEF
reporting a different, longer and lower row over the gene. Because the extra genes sit on the threshold, SEDEF's scoring
would move 146 of 283 of them below 0.98. Since the aligner explains the offset, the sd-scan-as-SEDEF line is closed
(user's goal rule): Soto's SD98 comes from SEDEF; no sd-scan identity variant is planned.

**sd-scan made like SEDEF (rows 2542 / 2542b, FAIL, 2026-12-20; user reopened the line).** Arm S realigns every sd-scan
row in [0.97, 0.99) with SEDEF's scoring (banded KSW2; it reproduces SEDEF's own rows within 0.002 on 0.828). Arm SN also
drops rows nested inside a longer row of the same pair (0.64-0.80 of sd-scan's SD98 rows are such pieces; SEDEF 0.036).
Against each ape's SEDEF-driven families (sequence only; base gorilla P 0.669 / R 0.929 / cover 0.776, chimpanzee 0.811 /
0.995 / 0.884): S gorilla 0.679 / 0.912 / 0.771, chimpanzee 0.903 / 0.989 / 0.871; SN gorilla 0.700 / 0.884 / 0.718,
chimpanzee 0.932 / 0.976 / 0.813. Neither passes (precision +0.10 with recall and cover held, both apes). The identity is
now SEDEF's; what is left is where each caller ends its rows. On gorilla one 286-gene LOC family carries 16,052 of the
19,911 extra pairs. S is the closest version; it stays a workspace script (`r2542_sdscan_sedef_scoring/rescore.py`).

**sd-scan seeds + SEDEF's own alignment (row 2542c, PASS, 2026-12-20).** What reproduces SEDEF is SEDEF's chaining and row
ends, not a better identity: sd-scan's rows written as SEDEF's seeds, then SEDEF's `align` and `stats` (its search, most of
its 8-12 h, skipped). CHM13 v2.0 ARI 0.9194 against S1C (SEDEF 0.9225), pair P / R 0.974 / 0.871 (SEDEF 0.974 / 0.876),
0.926 of SEDEF's SD98 bases; against each ape's SEDEF-driven families gorilla P / R 0.977 / 0.978 (cover 0.819), chimpanzee
0.992 / 0.991 (0.926). About an hour on 72 cores after the scan. Opt-in, one switch: `RUSTLE_SEDEF_BED=sdscan-sedef` (any stage that reads the SD
BED, e.g. `soto`; the table is cached beside the scan; since row 2552 it runs the Rust port below, no SEDEF install). By hand
with SEDEF's binary:
`rustle_pipeline.sh sd --fasta G.fa --out P` (sd-scan, cached; the BED is `$(cat P.sd.prefix).sd.bed`), then
`SEDEF_SEEDS=$(cat P.sd.prefix).sd.bed tools/sedef/run_sedef.sh G.fa OUT`, then `RUSTLE_SEDEF_BED=OUT/genome.sedef.bed ... soto`.
SEDEF's align jobs can run out of memory at 72 at a time on large candidates; run_sedef.sh reruns the died ones at J / 9.

**SEDEF's align + stats ported into Rust (row 2552, PASS, 2026-12-20).** `rustle sd-sedef --genome G.fa --seeds S.bed
--out OUT.bed` is a line-by-line port of SEDEF e603a5c `align bucket` / `align generate` / `stats generate` (seed extension
and merge, k = 11 anchors, segment-tree chaining, KSW2 fills, refine, side extension, N-run splits, the report filters and
34 columns; KSW2's SSE recurrence as vectorized Rust). On sd-scan's seeds its table is SEDEF's, row for row: CHM13 44,349 /
44,349 rows identical (all columns as text), gorilla 85,522 / 85,522, chimpanzee 87,136 / 87,136; KSW2 CIGARs 2,436 / 2,436.
So the Soto numbers above hold without SEDEF. 9-13 min per ape genome, 98 min for CHM13 on 72 threads; memory up to 220 GB
(SEDEF's data structures, the largest windows at once). SEDEF quirks kept on purpose (one shaped the chains: an anchor's
uppercase flag is a `bool`, not a count). `RUSTLE_SEDEF_BED=sdscan-sedef` runs it; `RUSTLE_SEDEF_RUNNER="bash
tools/sedef/run_sedef.sh"` runs SEDEF's own binary instead. Not a default (the user's call).

### Genome with no gene annotation (row 2535, FAIL, 2026-12-20)

`soto` needs genes. Two stand-ins for a missing annotation were tried with SEDEF's SDs, sequence only, each projected onto
the real annotation for scoring (`r2535_soto_unannotated/`):
- **LIFT**: a related species' annotation lifted with `minilift lift --copies` (copy identity 0.90, chosen over 0.95 and
  no copies on CHM13).
- **RNA**: Rustle's own assembly of long RNA reads (testis), transcripts joined into genes by exon overlap, biotype
  protein_coding when an ORF reaches 50 codons.

| genome | source | ARI | pair P / R against the annotated run |
|---|---|---|---|
| CHM13 v2.0 | annotation (`chm13.related.gtf`) | 0.7318 (v S1C) | - |
| CHM13 v2.0 | LIFT from chimpanzee RefSeq | 0.6183 (v S1C) | 0.812 / 0.301 |
| CHM13 v2.0 | RNA, A119b | 0.0447 (v S1C) | 0.059 / 0.022 |
| gorilla | LIFT from CHM13 | 0.2547 (v annotated run) | 0.893 / 0.149 |
| gorilla | RNA, OR6737 | 0.0199 (v annotated run) | 0.844 / 0.010 |

Neither reaches the bars (ARI within 0.05 of the annotated run, pair recall >= 0.85), so there is no `RUSTLE_SOTO_GENES`
switch: the stage needs a real annotation (or a CAT / Liftoff one made for that genome). An RNA assembly has no gene at
0.56 (CHM13) and 0.70 (gorilla) of the annotation's SD98 family genes, and in testis an rDNA unit with long ORFs forms a
127-gene family. A lifted annotation reaches most genes but splits their families (precision 0.81-0.89, recall
0.15-0.30).

**Genome-only famCN gates (row 2523, FAIL).** Without WSSD tracks, two genome-only stand-ins for Soto's copy-number gate:
shared-exon identity >= 0.98 (TEST ARI 0.875) and twice the median exon copy count in the assembly (0.772), against
sequence only 0.881 and WSSD famCN 0.899 on the TEST half of S1C families (md5-parity split; the giant over-merged family
fell in DEV, so the split was unbalanced). Prototype `r2523_soto_genome_only/gates.py`, not ported.

### Why `rustle sd-scan` misses SEDEF's SDs (diagnosis 2026-12-16, gorilla, no fix yet)

`bench/sedef/stage_recall.py` measures, pair by pair, the share of SEDEF's SD bases (`sedef_dl/gorilla/final.bed`,
>= 1 kb) that each sd-scan stage still links to the partner copy. Default sd-scan (scan v3), identity >= 0.90 / >= 0.98:
candidates 0.711 / 0.854, blocks 0.673 / 0.838, pairs 0.635 / 0.796, ok pairs 0.580 / 0.761, segments 0.536 / 0.741.
The first stage loses most. Two seeding rules cause it:
- `min_shared` 40 of a 256-value sketch sits near identity 0.92 at k = 16 (expected shared ~ 256 c/(2-c), c = id^16):
  candidate recall 0.58 for identity 0.90-0.95, 0.85-0.87 above 0.98.
- `max_postings` 200: in repeat-rich windows the bottom-256 sketch fills with repeat k-mers that the cap discards. SD98
  candidate recall by soft-masked share: < 0.5 masked 0.974, 0.5-0.9 0.769, >= 0.9 0.550; copy number has no effect
  (0.84-0.86 in every bin).

Seeding arms (scratch build `sdscan_diag/build`, environment overrides, seed stage only; SD98 / all >= 0.90 candidate
recall; candidates): default 0.854 / 0.711, 3.1 M; `max_postings` 2,000 0.983 / 0.909, 79 M; `min_shared` 20 0.902 /
0.822, 6.2 M; both 0.993 / 0.961, 145 M (>= 0.9 masked 0.986, 1-5 kb 0.971). Both rules together explain the seed loss;
the cost is 25-47 times the candidates for the chain and refine stages, whose own losses (another 0.11-0.18) are not yet
diagnosed. sd-scan's defaults and status are unchanged. After seeding, SD98 loses 1.6 points at chaining, 4.2 at
refinement (same-chromosome same-strand copies worst), 3.5 at the ok filter and 2.0 at decomposition; keeping the
refined pairs marked `repeat` (< 100 unmasked bases per joined group, SEDEF's own `--uppercase` rule) would recover
2.7 of the 3.5 (0.761 -> 0.788), precision not measured. The refinement loss follows the largest indel in SEDEF's
alignment, not the 400 bp `refine_max_gap` cut: SD98 points lost blocks -> pairs by largest indel < 100 bp 1.3,
100-400 6.0, 400-2,000 5.8, >= 2,000 3.8; pairs with a >= 2 kb indel (63% of SD98 bases) already reach the blocks at
only 0.773. sd-scan's refinement and chaining handle gapped SDs worse than SEDEF's alignment; which rule does it is
not yet isolated (`sdscan_diag/gap.py`).

SEDEF tables for the T2T apes (`tools/sedef/run_sedef.sh`, one 72-core node each, 2026-12-15/16; workspace
`sedef_<SP>/out/genome.sedef.bed`, upstream layout; NOT installed as `FASTA.sedef.bed`, opt-in through
`RUSTLE_SEDEF_BED` by the user's decision):

| genome | wall | SD rows | SD98 regions | SD98 bp | align buckets retried after OOM | candidates dropped > 5 Mb side |
|---|---|---|---|---|---|---|
| GGO | 1 h 26 min | 252,784 | 1,591 | 194.2 Mb | 5 | 3 |
| PTR | 1 h 42 min | 249,503 | 1,596 | 140.5 Mb | 0 | 2 |
| PPA | 2 h 54 min | 259,272 | 1,737 | 167.1 Mb | 110 | 14 |
| PPY | 7 h 52 min | 251,173 | 1,432 | 152.2 Mb | 587 | 132 |
| PAB | 6 h 27 min | 256,882 | 1,410 | 154.9 Mb | 477 | 111 |

Every bucket finished after the retry; the orangutans lose their > 5 Mb candidates (`align.dropped_over_max.log`),
which SEDEF cannot align at that size (row 1580); a larger node or SEDEF_MAX_SIDE would be needed to keep them.

Orangutan retry (user 2026-12-16, `tools/sedef/sedef_bigmem.sh` on a 2 TB `spr2tb` node, 16 at a time): PPY 130 of 132
dropped candidates aligned (2 h 5 min), PAB 109 of 111 (1 h 44 min); the 2 + 2 failures (sides 14-17 Mb) stop inside
SEDEF with `vector::_M_default_append`, not from memory. Second tables `sedef_<SP>/out_big/genome.sedef.bed` (the first
ones untouched, every old row kept): PPY 251,173 -> 271,373 rows, SD98 152.2 -> 233.5 Mb in 1,404 regions; PAB
256,882 -> 275,903 rows, SD98 154.9 -> 236.2 Mb in 1,344 regions. The added PPY SD98 (81.3 Mb, 137 pieces, largest
8.3 Mb) is 79% soft-masked: mostly long repeat arrays, not gene-bearing SDs (repeat classes not checked). Neither table
is installed as a default.

## Missing copies: stage `placed`, when it works, worked examples (register 2478)
Copies the reads carry and the reference lacks.

### Current state (2026-12-17, register 2478)
Stage `placed` is the pipeline's missing-copy step. It is **opt-in** and never part of `all`. It finds clusters of reads at a
family locus that agree with each other and differ from the reference, writes each one into a placed sequence of its own,
and realigns the locus's reads. It gives the reads of a missing copy a place: on every test with a known missing copy,
0.89-1.00 of that copy's reads went to its placed sequence. It does **not** tell a missing copy from a second allele. On a
real individual most placed sequences are alleles. Read every row of `PREFIX.placed.tsv` as "a sequence this reference
lacks": a copy **or** an allele.

### Running it
```
tools/rustle_pipeline.sh all --bam S.bam --fasta G.fa --out run/x          # or at least assemble + families
tools/rustle_pipeline.sh placed --bam S.bam --fasta G.fa --out run/x
```
Needs `PREFIX.fam.copies.tsv`, the run's score table, minimap2, samtools, python3 + pysam. Cost: OR6737 4 min (87 GB peak:
the whole-genome index), PPY cell line 8 min on 72 threads, HG002 on CHM13 21 min.

Products: `PREFIX.placed.fa` (the placed sequences `PLACED_i`), `PREFIX.placed.bam` (the called loci's reads realigned to
genome + placed sequences), `PREFIX.placed.reads.tsv.gz` (read, placed sequence, lead in ms), and `PREFIX.placed.tsv`, one
row per placed sequence:

| column | meaning |
|---|---|
| `subkb`, `linked_sites`, `cluster_reads` | the cluster: substitutions per kb its reads carry together, how many sites, how many reads |
| `on_contig`, `lead_gt10` | of its reads, how many now sit on the placed sequence, and how many of those lead every other place by > 10 |
| `pull`, `call` | share of the locus's OTHER reads that move there; `apart` (< 0.01), `pulls_locus`, `alone` (< 20 other reads) |
| `equidistance` | median over the cluster's reads, before placing: differences where the read sits / differences at its best other place. A missing copy's reads sit about as far from where they landed as from the next place (rows 2471, 2475). `0` = no other place (the relative is beyond aligner reach) |
| `clip_excess` | the cluster reads' median clipped share minus the locus's other reads': a copy >= 5 % away, or one whose ends differ |
| `junction_novelty` | share of cluster reads using a junction under 2 % of the other reads use: a copy with a different structure |
| `hallmarks`, `rule_c` | how many of the three signs pass row 2471's cuts (clip >= 0.00127, novelty >= 1, equidistance >= 0.562); `rule_c` yes = 2 or 3 |

The copies stage marks such reads too: after `placed`, `PREFIX.copies.read_class.tsv.gz` has a `placed_sequence` column
and the copies report has `reads_on_placed` (register 2154).

### When it works and when it does not
| condition | what happens | evidence |
|---|---|---|
| copy >= 1 % from its nearest relative in the reference, >= 20 reads, HiFi-grade reads, copy in a family | found most of the time; its reads move to the placed sequence | synthetic 8 of 9 (row 2478); planted gorilla 0.96 at >= 5 % (row 2471) |
| copy 0.5 % from its relative | found about a third of the time; looks like an allele | synthetic 1 of 3; planted 12 of 34 (row 2471) |
| copy with fewer than 20 reads | not called (rule L's read floor) | synthetic LOW 0 of 3; planted 20-read copies 2-11 of 34 (row 2471) |
| reads of the missing copy split into many small sequences (real reads, several isoforms, partial reads) | each piece is under 20 reads; not called | PPY: 6 of 8 searched missing copies (row 2478) |
| copy outside every family (no relative assembled as a paralog) | never searched | PPY: 2 of 10 (row 2478) |
| copy present in the reference | nothing called | synthetic 0 of 21 families (row 2478) |
| a second allele the reference lacks (0.4 % or more) | called like a copy | synthetic 1 of 3 (row 2478); real individuals: most calls (below) |
| a copy whose differences span the whole transcript (tens of sites) | can be merged back into its relative by the sequence test (support must match at every site) | synthetic f10 (row 2478) |
| noisy reads (1.6 % errors, LRGASP simulation) | one sequence per locus; nothing found | row 2471, part 2 development |
| no relative in the genome at all (whole sex chromosome) | reads unmapped or clipped; not this stage's case | row 2475 |
| mitochondrial reads | placed sequences on the mitochondrial contig (heteroplasmy, NUMTs): ignore them | PPY 4 of 35 (row 2478) |

Once a sequence is placed, its reads are assignable on any reference: 0.89 on HG002's own assembly (row 2020), 0.925 on
CHM13 (row 2083), 1.00 synthetic, 0.97 planted (2471). Contigs cut wider than the missing part also pull resident
reads of shared sequence (real add-back 0.105, row 2476).

### Examples
**1. Synthetic, runnable here (`test_data/missing_copy_example/run.sh OUT 8`, under a minute on 16 threads).**
21 families, made once (the inputs are in the folder). In each, copies A and B are in the reference and a third sequence is expressed but left
out. One read set is aligned twice: to the reference without the copy, and to the one with it (the control).
`run.sh` writes one row per family and a summary (seed 2478):

| scenario | absent copy called | its reads on the placed sequence | calls with the copy in the reference |
|---|---|---|---|
| copy 0.5 % from A | 1 of 3 | 1.00 where called | 0 |
| copy 1 % | 3 of 3 | 1.00 | 0 |
| copy 2 % | 3 of 3 | 1.00 | 0 |
| copy 5 % | 2 of 3 (f10 missed: see below) | 1.00 where called | 0 |
| copy 5 %, 15 reads | 0 of 3 | - | 0 |
| second allele 0.4 % | 1 of 3 | 1.00 | 0 |
| nothing missing | 0 calls | - | 0 |

Why f10 was missed: the sequence test merged the copy (69 reads) into A's sequence at 75 differences with p = 1.0: of the 18 reads covering all 75 sites only 1 matches the copy at every one (the others miss one or two), and IsoCon's placement factor for 75 positions (~1e167) outweighs the read bound (1e-135). The test assumes close neighbours; the more diverged a copy, the less exact support it keeps (also row 1986's unexplained 'most diverged copies missed most'). Row 2483 tested support by 90 % of the sites: no change (synthetic 5 of 6 both, KB3781 37 of 79 both): the test also needs reads that cover every differing site, and few do when the sites span the transcript. Row 2484 let reads count that cover 90 % of the sites: diverged synthetic copies split off (10 -> 11 of 12) but no call changes on KB3781 (37 of 79 both). Stated limit, with one more: a read chain that is a piece of two longer chains is dropped as ambiguous, so two one-read chains can remove a whole isoform from the test (row 2484, synthetic f20). Letting only chains with >= 3 reads make others ambiguous (row 2486) changed no synthetic call and made real cells so large the test ran out of memory: closed. Divergence counted per kb of the locus's exons instead of the genome span (row 2490: two PPY copies of 92 and 31 reads failed only because introns diluted them) finds more removed copies on KB3781 (37 -> 42 of 79, false calls equal) but also calls a 0.4 % synthetic allele and finds none of PAB's 11 missing copies: closed. Why PAB is 0 of 11 (step 0 after row 2490): 7 of the 11 copies' reads sit uniquely on a locus that is no family in PAB's own assembly. With the copy gone from the reference its relative stands there alone, so the families stage makes no family of it, and `placed` searches family loci only (836 of 17,449 loci). On a real individual the search space loses most missing copies first. Searching every locus (row 2494) reaches them but finds none: the largest (U7891) forms a 60-read cluster of only its own reads, and rule L still misses it at 0.13 substitutions per genome kb. Meanwhile the placed sequences grow from 72 to 932, nearly all alleles: closed. Every locus with exonic divergence (row 2496) finds 1 of 21. PAB's two largest copies differ from their relative at 3.4 and 3.9 substitutions per exonic kb, the same level as the 555 alleles placed next to them: closed. On a real individual a missing copy this close to its relative is not told from an allele by its reads on one reference.

**2. Copies removed by hand, real reads (rows 2020, 2083, 2471).** Here the truth is exact. On HG002, with 98 copies of its
own paternal assembly removed, 0.89 of a removed copy's reads went to its placed sequence. On CHM13 (a foreign reference)
the share was 0.925. On the own assembly 38 of 45 removed copies' sequences were `apart` (24 of 184 null clusters); on
CHM13 only 33 of 78 `apart` sequences were removed copies. On
gorilla KB3781, rule L calls 0.42 of removed copies, at a null rate of 0.04 of untouched groups (row 2219). Rule C raises the
share of calls that are real copies from 0.28 to 0.63, and keeps 0.61 of them (row 2471).

**3. A real individual against its other haplotype (row 2478, PPY_AG05252_fib on its pri assembly).** The truth is the 10
loci whose sequence the pri haplotype lacks and the alt haplotype holds (row 2475). The stage placed 35 sequences in
8 min. Two of the 10 missing copies were among them: U1640 (twice; equidistance 1.03 and 1.15, `rule_c` yes once) and U4578
(0.48). The other 33 placed sequences are 15 alleles, 7 ambiguous haplotype differences and 10 with no haplotype unit
(4 mitochondrial). At equidistance >= 0.9, 2 of 6 placed sequences are missing copies
(post hoc); the other four are artefacts or an allele.

**4. What the reads of a missing copy look like (row 2475).** The same reads, aligned to a genome with and without the
copy, on 396 planted gorilla copies and 16 real orangutan loci (pri against alt):
- Without the copy, its reads stay mapped, land on the nearest relative and keep their mapping quality. They carry the
  copy's divergence as linked substitutions (AUC 1.00 planted, 0.91 real). They are equidistant (0.84 / 0.99).
- Adding the copy moves 100 % of its reads and 0 % of the resident ones.
- Clipping marks only copies >= 5 % away. Junction novelty marks only a different structure.

**5. Copy or allele, from RNA alone (row 2612, 2026-12-23; a test, nothing wired).** Known copies removed from the genome, reads realigned.
- **X and Y of a male, away from the pseudoautosomal regions: yes.** One allele there, so a second sequence is a second copy. Two orangutans not used to
  set the rule: 0 of 63 loci called where nothing was removed (227 of 1,543 on autosomes at the same cut); 10 of 28 loci holding a removed copy's reads
  called, 9 of 13 away from the chromosome ends (that split is post hoc).
- **Autosomes, RNA of several people: mostly.** A copy everyone carries shows both sequences in nearly every person. HG002 with 80 copies removed, 8 other
  donors: 31 of 44 removed-copy clusters called, 31 of 36 calls right, 5 of 178 nulls called; the bar on nulls where HG002 itself shows both sequences
  fails (5 of 37, bar 0.10). 23 of the 80 copies are called; most of the rest never form a usable cluster.
- **Autosomes, one person: no way found** (rows 2010, 2181, 2194, 2476).
- No natural missing copy is shown: all positives were removed by hand. How to repeat: `RETRY.md` in workspace `r2612_copy_or_allele`.

### What may be said
- Claimed: a sequence the reference lacks is found when it is distinguishable (>= 1 %, >= 20 reads, in a family). Its reads
  then get a place of their own, on the individual's own reference and on another's.
- Not claimed: that a placed sequence is a copy rather than an allele (exceptions with evidence: example 5; otherwise closed: second individual row 2194, graph forms
  2251-2266, frozen hallmark detector row 2476: on the T2T orangutans' own haplotypes, PPY + PAB pooled, it finds 9 of 20 missing copies and 9 of 126 calls are copies; most other calls are reads that fit the other haplotype better, i.e. real haplotype differences); completeness (2 of 10 on PPY); copy number (a DNA quantity, row 1594);
  the missing copy's own transcript models (a model on `PLACED_i` follows the nearest known copy, row 2073).
- The hallmark columns rank; they do not decide. Equidistance >= 0.9 is the strongest sign seen on real reads (2 of 2 found
  copies at the top on PPY; post hoc, one individual).

## Paralogs that have reads but no transcript: `RUSTLE_FAMILY_MEMBERS` (row 2605)

### Current state
OFF by default since 2026-12-28 (user's decision: disabled until it works; `RUSTLE_FAMILY_MEMBERS=1` turns it on, `dna` = the form inside the called families). It was the default
from 2026-12-22. Why it is off (rows 2665, 2667, twelve libraries): 30,273 of the 31,137 models it adds rest on one read (`dna`: 637 of 675), 0.13 of these equal RefSeq against 0.31 of
the main assembly, and neither intron support, nor the main assembly's one-read test, nor its score separates the good ones. The step adds to `PREFIX.final.gtf` one or two models for each paralog of a gene family
that has reads but got no transcript. It raises the share of detectable paralogs found from 0.82-0.96 to 0.95-1.00 on 12 samples and
lowers transcript-level precision by 0.6 to 1.4 points on the seven where precision was measured. That fails the bar set beforehand (0.5 points), and the
run-time bar fails on half of the samples: the test did not pass it, the user made it the default knowing both costs. It does not find paralogs without reads.

**The added transcripts are called candidate members** (user, 2026-12-28). A similar locus elsewhere is the evidence for adding them, not proof that the two are one gene
family: where a protein identity is given, half are at 0.43 or less, and 5,517 of 31,137 are below 0.30, where two genes may share only a domain (row 2663). The tag
`rescued "family"` and the file names stay as they are.

### Why paralogs were missed
Example: RAB6C and RAB6D, intronless relatives of RAB6A, have 58 and 67 reads over at least half of the gene in testis (A119b; 56 and 66 of them unspliced) and got
no transcript of their own. The causes, traced gene by gene:

| cause | example |
|---|---|
| the rules for single-exon models (support floor, removal next to a spliced transcript, internal priming) drop the unspliced model | RAB6C |
| the unspliced reads of both strands were pooled and the model put on the wrong strand | RAB6D |
| every read has a different intron chain, so no chain has two reads | KRT31 (6 reads) |
| one non-canonical intron makes the assembler leave out the whole read | FAM86B1 |

These rules are right genome-wide: one read, or a pile of unspliced reads, is weak evidence by itself. The step uses a second piece of evidence, a
transcribed relative. Before this, `PREFIX.ranked.gtf` already held a chain for 622 of the 626 spliced Compara paralogs with 3 or more full reads (A119b);
they were known and filtered out.

### The rule
`rustle family-members`, run by `assemble` (and `all`) after the ranked list.

1. **Candidates.** Multi-exon chains of tiers 2 and 3 of `PREFIX.ranked.gtf`; chains of 3 or more primary reads that hold a non-canonical intron; models
   from unspliced primary reads: 3 or more reads with both ends within 50 bp, or with the 3' end within 50 bp, or that all contain one reading frame.
2. **No model there yet.** No transcript of `final.gtf` covers half of the candidate on its strand; and the candidate is not another isoform (it does not
   contain half of a spliced transcript, nor share an intron with one that covers half of its reading frame).
3. **A transcribed relative.** At least half of the candidate's longest reading frame (80 amino acids or more) aligns to that of another transcribed locus
   (mmseqs). A chain may instead align over half of its spliced sequence (minimap2); one seen in one read then needs two introns, one of them at the same point in
   the relative. The relative of a one-read chain must be a gene of `final.gtf`, unless both places have 3 reads. Soft-masked frames or alignments do not count.
4. **Unspliced candidates must be whole intronless copies.** The alignment covers half of both frames, the frame is a quarter of the model or more, and no
   exon is shared with a spliced transcript (0.8 of both frames when one is shared outside the frame); or 0.8 of both frames align and the relative is a
   spliced gene of `final.gtf`, however long the untranslated ends.
   **Since 2026-12-28 (user, row 2663) only candidates of three or more exons take part**, so rule 4 and the unspliced models of rule 1 apply only with
   `RUSTLE_FAMILY_MIN_EXONS=1` (`2` = all spliced ones). The relative may have any number of exons.
5. **Best of its place.** One chain and one unspliced model per place: most reads (counted up to 3), then most bases aligned to the relative.
6. **Not a fragment** (default since 2026-12-28, user, rows 2657 and 2659; `RUSTLE_FAMILY_FRAGMENTS=1` keeps them). The chosen model is left out when one of its exons
   holds a whole intron of a spliced transcript of `final.gtf` on its strand (PDPK1), or when its introns are a consecutive part, or all, of that transcript's (POTEE). On
   twelve libraries 3,188 of 47,096 added transcripts go; of the RefSeq intron chains the step adds 11 of 4,383 are lost, of the genes only it covers 45 of 17,092.
   The same holds with `RUSTLE_FAMILY_MEMBERS=dna`.

Every candidate member says how similar it is to its relative (`family_like`): `family_dna_identity` (gaps counted once) over `family_dna_aligned` of its bases, from
the minimap2 alignment of the two spliced sequences, and `family_protein_identity` when the reading frame found the relative. Without `family_dna_identity` the two
do not align as DNA. The step's log counts them by band. Read the identity together with the aligned share: 0.95 over 0.10 of a transcript is one shared piece.
A limit of 0.90 on the identity was tested and not adopted (row 2661): closer relatives match RefSeq less often.

`all_reads_tied "1"` (row 2664) marks a candidate member when every read on its exons fits another place equally well or better (minimap2 `ms`, over all alignments of the
read). At least one of those copies is expressed; the reads do not say which. It is a label: the transcript stays and is counted. Which alignment is the primary is not
looked at, because the aligner's choice between equal copies is arbitrary: a rule that asks for a primary read would mark some of these copies and not others. No label
does not prove the opposite: a lead of one point of `ms` is enough to go without it, and one sequencing error can give that. A BAM without `ms` tags gets no labels.

`shares_family_locus "1"` (row 2666; only with `RUSTLE_FAMILY_MEMBERS=dna`, where the family is known) marks a candidate member when two or more of its exons overlap
exons of another locus of its own family on the same strand, as a transcript read through two neighbouring copies does. A locus with half of the bases of the shorter
one in common is the candidate's own place and does not count as another. It is a label: nothing is dropped, because such a transcript can be the only one on one of the two genes.

### Running it
```bash
tools/rustle_pipeline.sh assemble --bam READS.bam --fasta GENOME.fa --out PREFIX                           # the default, without the step
RUSTLE_FAMILY_MEMBERS=1 tools/rustle_pipeline.sh assemble --bam READS.bam --fasta GENOME.fa --out PREFIX   # with the step
```
| | |
|---|---|
| needs | `mmseqs` and `minimap2` on PATH, `--fasta`, the ranked list. Without them the run stops. The genome's repeats should be soft-masked |
| reads | oriented cDNA reads (Iso-Seq). The read strand is taken as the transcript strand. A contig where the splice sites of more than 1 in 10 spliced reads contradict that gets no candidates built from reads, so unoriented cDNA only gets the chains of the ranked list |
| writes | the models in `PREFIX.final.gtf`, tagged `rescued "family"` and `family_like "RELATIVE"`; the same models alone in `PREFIX.family_members.gtf`; `PREFIX.family_members.log` |
| changes | nothing else: existing transcripts stay, only `cov` / `TPM` are recomputed; off = byte-identical output (both checked on WTC11) |
| time | 79-132 s on five ape samples, 250 s on HG002, 314 s on A119b, 72 threads, 5 GB of memory on HG002: 0.17-0.39 of the assembly's own time (bar 0.25, missed on 4 of 8 samples), measured on the Python script. `rustle family-members` (2026-12-24, the same output): 83 s on A119b (script 300 s), 24 s on gorilla OR6737 (82 s) |
| take them out | `grep -v 'rescued "family"'` leaves their exon lines; drop the transcript ids of `PREFIX.family_members.gtf` instead |

`PREFIX.ranked.gtf` is written before the step, so it keeps the added chains in tiers 2 and 3. The `families` stage does not read the added models: the family
tables do not list them (with `dna` they do).

### Family-wise assembly inside the called families: `RUSTLE_FAMILY_MEMBERS=dna` (opt-in, row 2642)
Relatives by DNA alone, after the families are called. Reads of older relatives already map to one place (98.8 to 99.8 % at MAPQ >= 20 in four samples), those of
DNA-similar loci less often (64 to 98 %), so only the second kind belongs to this step.

1. `assemble` adds nothing. Stage `families` calls the families as always.
2. A left-out transcript (the candidates above) is proposed when half of its spliced sequence and at least 300 bp align to another transcribed locus
   (minimap2 `asm20`), more than half of that not soft-masked. An unspliced one needs 3 reads and half of the relative too.
3. The families stage runs once more on all loci with the proposed transcripts among them. One that shares a family with a locus elsewhere is added.
4. Called families keep every member. The added transcript joins the family most of its partners are in, or forms a new one (`MCLW0`, ...) with partners that had none.

```bash
RUSTLE_FAMILY_MEMBERS=dna tools/rustle_pipeline.sh all --bam READS.bam --fasta GENOME.fa --out PREFIX
```
The added transcripts are in `PREFIX.final.gtf` (`rescued "family"`, `family_id`), alone in `PREFIX.family_members.gtf`, and in `PREFIX.fam.copies.*`, which the
copy labels and stage `copies` read. `RUSTLE_RELATIVE_RESCUE=1` then also runs the step of the default for places still empty: reading frames, mostly older
relatives, tagged `rescued "relative"`, alone in `PREFIX.relative_rescue.gtf`, in no family table.

A transcript added by either form of the step carries `primed "1"` when it looks internally primed: unspliced, and the genome signature of the next paragraph. It is a
label: on twelve libraries 2,969 of 5,052 unspliced ones of the default step have it, 0.32 of them on a RefSeq gene against 0.60 of the others. Leaving them out of the
default step failed its bar (row 2652): 338 of 769 matches of single-exon RefSeq transcripts would go. To see them: `grep 'primed "1"' PREFIX.final.gtf`.

`RUSTLE_FAMILY_PRIMED_DROP=1` (opt-in, row 2649) leaves out added transcripts that look internally primed: unspliced, the 20 genome bases after the 3' end A-rich
(12 A or 6 in a row), no `AATAAA` / `ATTAAA` 10 to 35 bases before it. They go to `PREFIX.family_members.primed.gtf`; the family tables keep their loci.

| against no step | A119b | HG002 | gorilla OR6737 | gorilla KB3781 |
|---|---|---|---|---|
| family genes gained, `dna` / `1` | 51 / 175 | 16 / 77 | 7 / 49 | 2 / 15 |
| share of exact RefSeq transcripts, points, `dna` / `1` | -0.04 / -0.59 | -0.04 / -0.67 | -0.11 / -1.37 | -0.04 / -0.70 |
| family pairs, recall before -> `dna` | 0.670 -> 0.720 | 0.331 -> 0.479 | 0.121 -> 0.165 | 0.134 -> 0.149 |
| family pairs, precision before -> `dna` | 0.915 -> 0.901 | 0.825 -> 0.838 | 0.647 -> 0.682 | 0.692 -> 0.625 |

It FAILED the bars set beforehand (half of the genes that `1` gains; half of the added transcripts on annotated genes; A119b pair precision at most 0.010
lower), so it is not the default. Pairs are recent copies (apes and monkeys) on protein-coding genes; the gorilla figures rest on 13 to 22 pairs.

### How it was measured
**Paralogs scored:** 419 Compara families, the hand-picked families of the benchmark, and the 362 genes of 80 Soto families: 1,716 human genes. In the apes, the RefSeq genes
with the same symbols. **Detectable:** 3 or more primary reads in the gene's sense direction, each with half of its bases in the gene's exons and covering half of
them. Direction matters: over NPIPP1, 1,169 of 1,320 reads are antisense.

**Found, two rules.** *Original:* for a one-exon gene, a one-exon model on its strand with half of each covered by the other; for a spliced gene, a spliced model assigned to
it. *Wider, added during the work:* also a model on its strand that covers half of the gene's exons and has half of its own bases there (or, spliced, is assigned to it). It was added because genes such as
OR4N4 are annotated with one exon while 584 of their 620 reads are spliced. All tools are scored with the same rule.

Share of detectable paralogs found, wider rule. FLAIR is run with `--allow_paralogs`.

| sample | detectable | default | with the step | StringTie | FLAIR | transcript precision (%) | use |
|---|---|---|---|---|---|---|---|
| A119b testis | 807 | 0.876 | 0.971 | 0.939 | 0.963 | 21.0 -> 20.4 | development |
| HG002 cell line | 384 | 0.888 | 0.961 | 0.919 | 0.964 | 28.3 -> 27.5 | development |
| WTC11 r2 | 251 | 0.884 | 0.968 | | | | its missed genes were read before the last version |
| ENCODE lung, donor 1 | 207 | 0.889 | 0.966 | | | | unseen |
| ENCODE atrium, donor 1 | 199 | 0.879 | 0.980 | | | | unseen |
| ENCODE lung, donor 2 | 203 | 0.867 | 0.995 | | | | unseen |
| ENCODE atrium, donor 2 | 126 | 0.817 | 0.968 | | | | unseen |
| gorilla testis OR6737 | 196 | 0.867 | 0.954 | 0.923 | 0.939 | 38.6 -> 37.2 | totals of the version before were seen |
| gorilla fibroblast KB3781 | 134 | 0.955 | 0.978 | 0.970 | 0.985 | 39.5 -> 38.8 | same |
| bonobo fibroblast PR00251 | 110 | 0.927 | 0.991 | 0.955 | 0.982 | 25.4 -> 24.4 | same |
| Bornean orangutan fibroblast AG05252 | 109 | 0.917 | 0.963 | 0.917 | 0.972 | 35.3 -> 34.5 | same |
| Sumatran orangutan fibroblast AG06213 | 127 | 0.937 | 0.984 | 0.913 | 0.953 | 39.7 -> 38.9 | same |

Empty cells were not measured.

| pooled | default | with the step | StringTie | FLAIR |
|---|---|---|---|---|
| five apes, wider rule | 619 / 676 | 657 (0.972) | 632 (0.935) | 651 (0.963) |
| five apes, original rule | 604 | 638 (0.944) | 620 (0.917) | 639 (0.945) |
| four ENCODE samples, wider rule | 638 / 735 | 719 (0.978) | | |
| four ENCODE samples, original rule | 609 | 683 (0.929) | | |

What can be said: more than StringTie under both rules; level with FLAIR. "More than FLAIR" holds on the apes under the wider rule only.

**Together with the single-exon models from end clusters** (row 2603, a default since the same day; every run above is without it). Found = share of detectable paralogs;
precision = transcript level, in %. Within a sample all four columns have the same seeding: tied alignments too for A119b, HG002 and OR6737 (as stage `all` runs), primary
alignments only for WTC11 (as `assemble` on its own runs).

| sample | found: neither / row 2603 only / this step only / both | precision: neither / row 2603 only / this step only / both |
|---|---|---|
| A119b | 0.876 / 0.913 / 0.971 / 0.976 | 21.0 / 20.1 / 20.4 / 19.6 |
| HG002 | 0.888 / 0.911 / 0.961 / 0.969 | 28.3 / 27.4 / 27.5 / 26.7 |
| OR6737 | 0.867 / 0.913 / 0.954 / 0.964 | 38.6 / 38.4 / 37.2 / 37.0 |
| WTC11 r2 | 0.884 / 0.904 / 0.968 / 0.968 | 61.9 / 60.7 / 60.5 / 59.3 |

The step still adds paralogs on top (single-exon ones on A119b: 50 -> 65 of 72) and costs 0.6 to 1.4 points there, slightly less than alone. The two defaults together cost 1.4 to 2.6 points.

**The added models.** "Right" = the model is assigned to, or covers half of, an annotated gene on its strand. This asks whether a gene is there, not whether the chain is
exact.

| | added | spliced, right | unspliced, right |
|---|---|---|---|
| A119b | 7,804 | 0.87 (default's own: 0.88) | 0.31 (default's own: 0.04) |
| HG002 | 4,648 | 0.86 | 0.28 |
| five apes | 2,021-4,550 | 0.81-0.89 | 0.12-0.57 |

### What is still missed
- **Too few reads anywhere: 459 of the 1,716.** Seven human samples together find 1,243 (0.724); of the 914 detectable in at least one, 900 (0.985). Largest groups of the
  459: USP17L (53), TAF11L (45), beta-defensins (23), FAM90A (18), PRAMEF and interferon alpha (11 each), keratin-associated and late cornified envelope genes. The two lung and
  two heart samples together added 30.
- **Detectable but missed on A119b: 23 of 807.** Most have 3 to 10 reads; some have no relative with a similar reading frame (DDTL, whose locus here is antisense to DDT), or
  sit in a transcript that runs through several genes (UPK3BL2, NPIPB14P, AC105052.1). For 4 of the 23 a model holds the whole reading frame but too little of the
  annotated gene to count (EIF5AL1, which has long untranslated ends).

### Tried and rejected
| idea | result |
|---|---|
| nucleotide similarity as the evidence for unspliced models | 0.00-0.03 right without protein support, at any read count (A119b) |
| read count as the evidence for unspliced models that match only another candidate | with 20 or more reads, 0.09-0.12 (A119b) and 0.08-0.10 (HG002) lie in an annotated intronless gene, against 0.40-0.59 when the relative is a spliced gene of `final.gtf` |
| intact copies whose frame lies in an exon of a spliced transcript | 0.05-0.14 right |
| relatives found only in the genome, not transcribed | best class 0.63-0.66 right, but 3 paralogs for about 440 models |
| listing paralogs without reads by searching the genome with the found proteins (miniprot, A119b) | 1,164 found + 299 located of 1,716 = 0.853 (bar 0.95); 0.49 of the 16,987 places on an annotated gene (bar 0.50); families silent in the tissue have no protein to search with |

Rows 1919 and 2493 failed on a similar idea because their unspliced candidates were wide piles of overlapping reads, not models with the reads' own ends.

### Open
- Most added chains rest on one read; the precision above is the price of the default.
- The `families` stage could read the added models; not tested.
- Precision and the other assemblers on WTC11 and the ENCODE samples: not measured.

Scorers, per-gene tables, the four frozen versions and the pre-registration: workspace `r2605_family_members` (`RESULT.md` there maps the files).

## A haplotype panel as one variation graph per family, and what the graph stage reads from it (rows 2583-2586, 2593, 2594)

Ren et al. 2026 give the copies of each SD gene family cut from hundreds of haplotype assemblies: a set of sequences, not a
graph. `rustle graph panel build` turns one family into one variation graph (minimap2 to the CHM13 copies, seqwish in one
batch), with one path per distinct sequence. Nothing is lost: every path spells its input exactly (119 of 119 families; 100
unseen families, 2.76 Gb of copies, are 6.4 Mb of graph). `rustle graph panel sites` reads the substitutions of each copy's
haplotypes off the graph (`X.sites.vcf`, `X.cover.bed`).

How a table read off a graph is checked: against substitutions counted straight from the alignments, never against an
earlier build (`direct.py` in the workspace of row 2586). Two things the check found and the reader now handles:

- A repeat inside one copy folds onto itself in the graph. The reader compares a sequence with its copy base by base between
  nodes they share that the copy's walk passes once; a tandem-repeat stretch of the copy (a run of repeated nodes longer than
  20 bases) is declared unread, cover 0.
- A substitution next to another difference has no pair of shared flanks of its own; the base-by-base comparison reads it.

On the 119 families: sites no alignment has 0.12 % / 0.19 %, substitutions unread outside declared stretches 2.2 % / 4.0 %
(100 unseen / 19 development families).

Switches of stage `graph` (all opt-in, user 2026-12-22):

| switch | effect |
|---|---|
| `RUSTLE_GRAPH_SITES=1` | `sites.tsv`, `family.sites.tsv`: ALLELE rows only (row 2595) |
| `RUSTLE_PANEL=DIR` (with the above) | `family.panel_sites.tsv`: how many panel sequences carry the sample's base at each phased site (HG002 134 / 139, A119b 283 / 294 of covered PASS sites are panel alleles; `editing` sites 0 / 19) |
| `RUSTLE_GRAPH_PSV=near` (with the first) | PSV rows between copies >= 0.99 identical, read base by base between shared nodes; an allele at such a position is MIXED |
| `RUSTLE_GRAPH_PSV=anchor` / `bubble` | PSV rows between any two copies (row 2594) / the rows before 2026-12-22 |

When a comparison between two paralogs is certain (row 2595). Panel graphs, 5,397 pairs of CHM13 copies, differences
read off the graph against an exact alignment (edlib): at >= 0.99 identity 99.3-100 % of the graph's differences are confirmed
and 98-99.6 % of the exact substitutions are read; at 0.98-0.99 it is 96 % / 89 % and falls from there. On the stage's own
family graphs (A119b, HG002) the same rule fails even at >= 0.99: 93-94 % confirmed, and minimap2's own pair alignment agrees
with edlib at 92-94 % only; nine tenths of the disagreement is in five families, three of them with over 100 copies. So no
PSV row is written by default, and a PSV between copies under 0.99 identical is not needed to tell the copies apart.

Terms: PSV = the copies differ; allele = haplotypes of one copy differ; mixed = a haplotype carries another copy's base.

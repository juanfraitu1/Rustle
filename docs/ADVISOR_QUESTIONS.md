# The advisor's standing questions — and what the codebase can answer

Compact, current version (2026-11-01). Verbatim previous text: `archive/2026-11/ADVISOR_QUESTIONS.md`; every entry ends with a pointer to it. `r####` = row of `NEGATIVE_RESULTS_REGISTER.md`. Audience: Stefan Canzar, who assumes a good number is luck or overfitting until shown otherwise; open with the discipline, then evidence, then concessions.

## The questions of November 2026, with today's answer (state 2026-11-25)

Since 2026-11-22 O2 is the family benchmark (how completely and correctly each tool reports the copies and isoforms of known
multi-copy families), not per-read assignment; the sections below this one predate that. Each entry: the question as he
puts it, the answer in one line, the numbers, where they come from, and how to show it. Longer text: `docs/MULTICOPY_MODE.md`,
`docs/O2_FAMILY_BENCHMARK.md`. Wording rules: "reads with primary / secondary alignments"; say which score (`ms` first, AS
beside it); "sequences", not copies, for the sequence count; copies are MODELED, not shown expressed.

| # | Question | Answer in one line | Source |
|---|---|---|---|
| N1 | Near-tied multimappers are a gap no tool uses well. Does Rustle solve it? | Not per read (nothing in one read decides); across reads it uses them in three measured ways. | rows 1921-1926 |
| N2 | What is a near tie, and why 0.98 x AS and not `ms`? | Two rules exist; a pool on `ms` within 10 is more precise but loses copies on the deepest sample, so AS 0.98 stays. | rows 1942, 1942b |
| N3 | IsoCon separates near-identical sequences. Port its logic. | Ported; exact count of expressed sequences in 0.80 of cells where IsoCon itself reaches 0.57. | rows 1926-1933 |
| N4 | Are those sequences real? | About three quarters are in the individual's own DNA, about 15% are not. | rows 1930, 1931, 1933 |
| N5 | DuploMap assigns by PSVs, so do we. Winnowmap, VACmap, other minimap2 settings? | None places the tied reads; reasons measured per tool. | rows 1844, 1936, 1938, 1940 |
| N6 | If one family member is found, the others must be available. | They are kept and labelled, never dropped. | rows 1905-1918 |
| N7 | A silent gene should be found through its expressed pseudogene, and back. | Its reads reach 70-81% of the silent relatives; that shows homology, not expression. | rows 1909, 1825 |
| N8 | Do the unresolvable ties make wrong transcripts? | Taken as they come, yes (24 false units); with the labels, 3. | rows 1917-1918 |
| N9 | What is new against StringTie, FLAIR, IsoQuant, bambu? | At multi-copy genes, the most correct chains on 9 of 12 samples with tied secondaries; most isoforms on planted reads; and a table none of them makes: where the copies of a family splice one junction differently, checked against the sites and the reads' origin. | rows 1941, 1917, 1802-1804 |
| N10 | Where did each read go? How did reads become transcripts? | One file per run, and the removal rules in readable Python with exact parity. | stage `provenance`, `tools/polish_rules.py` |
| N11 | Is correlation clustering (Strainy) the better way? | Tried twice for assignment, no gain; it helps for detection and cleaning. Evidence, limits and five open tests: `docs/CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`. Side by side with IsoCon's clustering and Winnowmap on the truth by place (row 2102): none beats the primary on both CHM13 and HG01106 paternal; Winnowmap's gain on HG01106 is one family (HLA-DRB) and it loses the same reads on CHM13; named with the truth the clusters pass on CHM13 only, so the missing step is naming a group's place, not grouping. `docs/PREREG_three_methods_2026-12-04.md`, page https://claude.ai/artifact/Ne7kkhKm3rD7hGnNsKRqfj | rows 1823, 1932, 2010, 2040, 2041, 2102 |
| N12 | Is this luck or overfitting? | Rule fixed before each run, unseen seeds or samples, failures recorded (mine included). | register |
| N19 | A family-wise assembly should borrow information across copies. | It does, at thin copies: twice the isoforms recovered (planted 0.35 -> 0.72, real 0.09 -> 0.20), at about half the precision there. | row 1980 |
| N21 | Borrow across the family to correct sequencing errors, or to cluster reads by them. | Tested for the sequence count: an error background taken from the rest of the family marks real sequences more often than false ones (22% vs 16%); not a filter. | row 2071 |
| N22 | The own genome is not always there: is a close assembly enough? | For a human, yes: another human's assembly places 97-99.5% of family reads where the own genome does (nine assemblies), failures in a short list of families. In apes true where the other genome holds the copy (99.0-99.5%), not as an overall rate. | rows 2076-2093; `docs/METHOD_read_assignment.md` |
| N18 | The Eichler rule tells you quickly which copy a read came from. | Run as the paper describes it: 99% decided on the individual's own haplotypes; the same TBC1D3 reads are ties on one reference in 96%. | rows 1954, 1969, 1972 |
| N17 | Can multimappers just below the ties seed real loci? | Only as support for an isoform the locus's own reads show; +14 to +24 annotated isoforms a sample. | rows 1961, 1965 |
| N16 | Use more multimappers: lower the threshold, or all the ties. | Neither helps: wider pools add transcripts with no reads of their own; exact ties only loses true ones at low depth. | rows 1958-1960 |
| N15 | Multimappers are very useful for finding silent copies. | They reach them, rarely through near ties, and cannot tell them from other homologous places (AUC 0.68). | row 1955 |
| N14 | Start from the 10-AS rule as the baseline. | It is right where it fires (99.9%) and fires on about 10% of our near ties; the secondaries worth anything are the exact ties. | row 1954 |
| N13 | How do the other assemblers treat multi-mapping reads? | None of the four uses a secondary alignment as evidence (read in their source, and run); Rustle uses the near-tied ones and says which models rest on them. | `docs/MULTIMAPPERS_ACROSS_ASSEMBLERS_2026-11-25.md` |
| N23 | Chains with little support should be in the output too. | They are: three labelled tiers in one file, 1-11% annotated against 23-61% for the strict set; removable by one filter. | rows 2126-2129 |

### N1. Does Rustle solve near-tied multimappers?
- **Per read: no, and no tool can.** On planted reads minimap2's primary is at the wrong copy for 12.6% of reads; 96.5% of those are exact `ms` ties whose candidate alignments are identical in AS, edit distance and clipping (row 1922). Re-scoring with the error context moves 0 of 20,656 reads on KB3781 and breaks 39 / fixes 4 on HG002 (row 1923). minimap2 is not blind to substitutions or indels (splice:hq: match +1, mismatch -4, gap 6 + 1 per base); it ranks on `ms` and breaks exact ties by a hash.
- **Across reads: yes, in three ways.** (a) *Building:* tied secondaries seed the copies; at 3 reads per copy 125 of 133 planted copies are found against StringTie 95 and Rustle on primaries 81; from 5 reads up there is no lead. (b) *Labelling:* an EM over the tied reads with the alignment scores inside it (default) says per copy `expressed`, `shared` or `homology_only`; mislabelled silent units 35 -> 30 over eight seeds, none lost (row 1921). (c) *Counting:* IsoCon's test on the tied reads counts the distinct expressed sequences among copies the reference cannot separate (N3).
- **Say:** "Rustle uses near-tied reads to build, label and count; it does not assign a tied read to a copy." **Show:** `PREFIX.o2.gtf` (attribute `o2_status`), `PREFIX.o2.em.tsv`, `PREFIX.o2.ties.tsv.gz` (per tied read, the loci it can sit at with the `ms` gap).

### N2. What is a near tie; why 0.98 x AS and not 0.8 x AS or `ms`?
- Two rules: the assembler's seeding pool (a secondary alignment helps build when its AS >= 0.98 x the read's best AS) and the near tie of the labels, the EM and the sequence test (`ms` within 10 of the best; 0 = exact tie). An intron costs about 24 on AS and nothing on `ms`, the score minimap2 ranks by.
- Wider on AS (0.8) was tested and rejected: the additions are 1-16% correct and 70-75% of loci on secondaries alone are shadows (rows 1767, 1773).
- `ms` instead (row 1942): pool = `ms` within 10 keeps planted units, labels and isoform recall and raises isoform precision (+0.012 mean, lower in two of three half-silent sets); real junction precision 0.67 -> 0.70 (OR6737) and 0.63 -> 0.68 (KB3781) with the annotated copies kept; a quarter fewer rescued loci. `ms` >= 0.98 x best is not better. On real BAMs the pools are small: AS 0.98 admits 1.8% of secondary alignments, `ms` within 10 0.5%.
- **Confirmation on unused samples (row 1942b): not confirmed.** A119b keeps its 127 annotated copies with junction precision 0.49 -> 0.51; HG002 drops from 37 to 34 copies (0.45 -> 0.47). On all four real samples the `ms` pool is more precise (+0.02 to +0.05) and rescues about a quarter fewer loci: a precision / recall trade. The pool stays AS 0.98; the stricter one is available as a filter. **Show:** `docs/PREREG_ms_seed_pool_2026-11-24.md`; `bench/o2_families/pool_bam.py IN.bam TABLE OUT.bam --rule msgap:10`.

### N3. IsoCon's logic, ported
- `bench/o2_families/recurrence_test.py` is IsoCon 0.3.3's test (support = reads carrying every separating variant; per-read error probability from the read's own errors, homopolymer-aware; Raghavan bound; correction for placement; merge at 0.01), applied to the genome alignments of each group of tied loci, per intron chain.
- Planted samples with per-copy variants, unseen seeds: the count of distinct expressed sequences is exact in 0.80 of cells; IsoCon run on the same groups 0.57; IsoCon with the true read pools 0.48; best constant 0.50; the control without variants never over-counts (row 1926).
- **Limits:** with two alleles per copy the count is exact in 0.53 of cells and over-counts copies in 140 of 199 (row 1927): it counts SEQUENCES, and alleles cannot be told from copies without the individual's genome. IsoCon's base-quality model and correlation clustering as the candidate step were both tried and are not better (rows 1933, 1932). Hypervariable loci (HG002 immunoglobulin lambda: 4,922 patterns) are skipped and listed.
- **Show:** `RUSTLE_O2_SEQUENCES=1` -> `PREFIX.o2.sequences.tsv`, column `tied_sequences` of `PREFIX.o2.copies.tsv`.

### N4. Are the sequences real?
- Each recurrent non-reference sequence was looked up site by site in the individual's own maternal and paternal assemblies. HG002: 476 of 648 in the DNA (0.735), 98 nowhere (0.151). KB3781: 52 of 107 (0.49) and 0.44 nowhere, but 29 of the 47 unexplained are at CD99 in the pseudoautosomal region, where the assemblies hold one sequence and the male has two alleles, and 8 at one locus at X:62.25 Mb; without those two loci 0.79 / 0.15.
- Ruled out as the cause of the rest: sequencing-error context, RNA editing, chimeric molecules, PCR duplicates, a lower-ranked true origin (rows 1929, 1930). **Open:** the 15%, and the X:62.25 Mb locus. **Show:** workspace `r1931_hg002_sequences/explain.py`.

### N5. Other aligners and settings
- **DuploMap** (PSVs per read): the 36 decidable TBC1D3 reads have a median of 79 reliable PSVs under them but 3 between its two best copies; 34 of 36 touch no unique sequence (its anchor step); 29 of 36 come back in pieces (no intron model). PSVs per read fail for every method, ours included (rows 1777, 1778, 1783); PSVs across reads work per copy (row 1870).
- **Winnowmap:** 605 right against minimap2's 639 of 711 decidable near ties (HG002 on CHM13); in satellite arrays its measured gain is confidence, not placement (27 against 30 wrong of 2,000 reads; row 1938).
- **VACmap:** no splice model; worse than the primary on every arm, penalties tuned (row 1936).
- **minimap2 settings:** 32 cells of a one-at-a-time sweep; none avoids the ties (3,513-5,046 exactly tied reads against 3,684) and none decides them (40-54 wrong of 600 against 47) (row 1940). Say "no setting of the grid".
- **A graph of the copies instead of secondary alignments** (row 1943, OR6737, step 0): aligning each transcript to the genome once names the places on OR6737 (95.5% of the tied secondary records, 370 of 445 rescued copies; on A119b, with its large arrays, only 60%) but not which reads are near-tied there (0.61 predicted in the band, 0.78 with the read's own bases; bar 0.90). Re-aligning the reads at those places would touch 31% of all reads. `vg mpmap`, the one splice-aware graph mapper (built for short reads), does align Iso-Seq reads to family graphs and gives the same copy as GraphAligner on 536 of 536 reads, 27 extra reads on six families, and does not finish the largest family (row 1945). A graph does not place reads better either (rows 1544, 1649, 1777). Assembly in the graph's coordinates (row 1944): a one-read chain kept when a sibling has the same chain of exon columns reproduces 3 of the 54 annotated chains the rescue step finds. **Say:** the graph is the model and the shared coordinates between copies, not a replacement for the alignments.
- **The part no parameter can change:** 4,249 of 7,770 near ties on HG002 tie on its own haplotypes too. **Show:** page "Why Winnowmap does not untie multi-copy reads" (artifact 688f0fe1-...), `docs/WINNOWMAP_AND_FAMILY_TIES_2026-11-18.md`.

### N6. The other members must be available
- Nothing is dropped: every transcript keeps a label. Planted, by pre-registered rule: 86-92 units available against 75-76 for the next tool; 0-2 expressed units mislabelled; 79-91% of the silent units that get a transcript are labelled `homology_only`. Real samples: 701 annotated copies modelled against StringTie's 587 over four ape testis samples at junction precision 0.732 against 0.699.
- **Concede:** available is not expressed (CT47A1-4: 125-131 reads each, none supports them at a distinguishing base; row 1870), and labels on real samples have no truth.

### N7. Silent genes through their pseudogenes
- Planted (row 1909): a gene's reads reach 70% of its silent processed pseudogenes; pseudogenes' reads reach 81% of their silent gene; almost never as near ties (the copies differ too much). Real HG002 (row 1825): 51 places are reached only by near-tied secondaries; 6 hold reads truly from them (CBWD4P, NUDT4P2, POTEB, LRRC37A4P), each dominated by another copy's reads.
- **Say:** the relative is reachable and reported; its reads are the other copy's. The slim mapping mode (`-p 0.8`) loses this evidence (20 of 292), which is why the default keeps `-p 0.1`.

### N8. Do unresolvable ties make wrong transcripts?
- Planted, half the copies silent, false units: every near tie taken 24; other tools 9-16; Rustle's mode with the EM labels 3; recently diverged silent copies called 1 against StringTie 9. Known error: one 113 kb single-exon model over the TAF11L array (row 1881). Isoform precision with secondaries is the weak point (0.63 against 0.74-0.80 for StringTie / FLAIR).

### N9. What is new against the other assemblers
- Planted isoforms at 60 reads per copy: Rustle 0.82, FLAIR 0.73-0.82, bambu 0.70-0.75, StringTie 0.66, IsoQuant 0.59; at 3 reads 0.67 against 0.31 (rows 1917-1918).
- Real, multi-copy genes only, 12 samples (row 1941): more precise than StringTie and FLAIR on 12; most correct chains on 9 with tied secondaries (on 1 with primaries only; the registered bar was 10); secondaries add 4-29% correct chains there against 0.1-1.0% genome-wide.
- A table no other tool makes (rows 1802-1804, `docs/PREREG_crosscopy_splicing_2026-11-18.md`; stage `psi`, `PREFIX.fam.psi.tsv`): one junction read across the copies of a family. Ten samples on five ape genomes, judged with bars fixed before: where two copies differ in using a junction and also in its splice-site strength, the two agree in direction in 0.756 [0.703, 0.803] of 283 cases (every genome above 0.5); on HG002 the reads behind the differences are the copies' own (0.997 placed right against the haplotype assemblies) and 52 of 53 differences hold from those reads alone. The junctions themselves are emitted equally by Rustle, StringTie and FLAIR (0.96-0.98; IsoQuant 0.80, bambu 0.51): the new thing is the table, not extra transcripts. **Do not say** the site change causes the difference (agreement in direction only), nor that Rustle finds junctions the others miss.
- **Do not say** "more expressed copies" or "better than all others". bambu and IsoQuant under-call; they do not invent transcripts.

### N10. Where each read went
- `rustle_pipeline.sh provenance` -> `PREFIX.provenance.reads.tsv.gz` (per read: its transcript, exact or partial, junctions replaced old>new, short-exon rewrite, near tie, label, sequence, and when no transcript carries it the reason), `PREFIX.provenance.transcripts.tsv`, `PREFIX.provenance.family_reads.tsv.gz`. OR6737: 0.69 of reads are an exact chain of a transcript; 0.80 of transcripts equal the assembler's own read count.
- Why a chain was removed is exact: the assembler writes `PREFIX.polish_reasons.tsv` (rule per removed transcript). The rules themselves are readable in `tools/polish_rules.py` (fuzzy, ism, ism_mono, floor, shadow, frac, ret, in the assembler's order), equal to the Rust on every rule's count on OR6737.
- How the EM divided each tied read: `RUSTLE_O2_SHARES=1` -> `PREFIX.o2.shares.tsv.gz` (read, locus, `ms` gap, share; OR6737 14,364 tied reads). A share is a division between loci the read cannot tell apart, not an origin.
- **Inferred, marked so in the file:** junction replacements.

### N11. Correlation clustering
- For phasing reads of a locus against HG002's haplotype truth: no improvement (row 1823). As the candidate step of the sequence test: equal counts, lower purity, 1.5 x slower; stopped at development (row 1932). IsoCon is not correlation clustering (nearest-neighbour graph, consensus, sequential pairwise tests).

### N12. Luck or overfitting
- Every row above has a `docs/PREREG_*.md` written before the run, with the rule and my prediction; seeds or samples not used for the choice; failures kept in the register (this week: rows 1922 primary accuracy, 1924, 1927, 1928 measure withdrawn, 1929 all three predictions, 1932, 1933, 1935). One incident is recorded (a shared score table overwritten on 2026-11-24, restored, nothing to rerun). The planted benchmark has known traps, listed before any comparison is trusted (ragged ends, sample != reference, favourable seeds).

### N13. How the other assemblers treat multi-mapping reads
- Checked in each tool's source and by running each on the same planted reads with and without the secondary alignments: StringTie `-L` 156 = 156 transcripts, FLAIR 203 = 203, IsoQuant 123 = 123, bambu 198 = 198. None uses a secondary alignment as evidence.
- StringTie (long-read mode) drops them before its splice graph (`rlink.cpp:713`); FLAIR aligns with `--secondary=no` and gives each read to one isoform, by name on a tie; IsoQuant drops MAPQ-0 short alignments and deletes 1-2 exon models whose reads average MAPQ under 30; bambu never loads them; IsoCon has no genome.
- Two tools have a switch, and they use it in opposite ways: FLAIR `--allow_paralogs` counts a tied read at every tied isoform and gains a little (row 1946); IsoQuant `--use_secondary` flags reads with several placements and then builds nothing from them, so it finds a third of the units it finds by default (102 / 99 / 100 -> 35 / 33 / 37 of 108, row 1947).
- Where the ties come from, in minimap2's source: equal scores are ordered by a hash (`hit.c:203`), and mapping quality is 0 at an exact tie (`hit.c:444-482`).
- FLAIR's switch tested properly (row 1946, three fresh seeds): at 3 reads per copy it lifts FLAIR from 44 / 40 / 40 to 54 / 48 / 47 expressed units of 108 and costs 5 false units at 60 reads; Rustle's mode finds 104 / 102 / 104, and with labels 4 / 3 / 4 silent units are called against FLAIR's 19 / 15 / 17. Caveat to say first: FLAIR needs 3 supporting reads, so at 3 reads it is at its own floor.
- FLAIR given our read floor (row 1948): with two supporting reads and its paralog option FLAIR finds 98 / 101 / 96 of 108 units at 3 reads per copy, against our 104 / 102 / 104. Say it before he does: the low-coverage lead in copies FOUND is mostly the read floor. What remains ours is isoform recall there (0.65-0.70 against 0.46-0.51) and the labels (4 / 3 / 4 silent units called against 20 / 17 / 17).
- On a real sample (gorilla OR6737, row 1948) FLAIR's paralog option adds one annotated family copy (24 against 23 of 49), lowers junction precision from 0.55 to 0.48 and adds 36% transcripts; our mode models 37 at 0.67.
- Where our own precision goes, and the fix learned from FLAIR (row 1952): transcripts no primary alignment carries are 0% exact at 60 reads per copy (0 of 364). Tagged apart, the rest has isoform precision 0.80-0.82 at the same recall (whole mode 0.65; FLAIR 0.73-0.77), and at 3 reads 0.59-0.61 recall at 0.81-0.84 precision. Tied alignments help mostly by supporting chains a primary carries.
- Ignoring secondaries does not avoid the problem: the primary of a tied read is arbitrary, and each tool models 24-30 silent copies from it on planted reads.
- **Rustle's difference:** it uses the near-tied secondaries to build, labels each locus by what the tied reads can support, and records the ties per read. **Same as the others:** it ignores 98% of secondary alignments and does not say which copy a tied read came from.
- **Correction:** I had recorded "StringTie uses secondaries" (row 1870). It does not; they only move its bundle boundaries.

### N14. "Start from the 10-AS rule: the primary's copy is right when the primary is 10 AS above every other alignment" (row 1954)
- **Agree with it where it speaks.** On HG002 and KB3781 family reads, when the primary leads by 10 AS and `ms` is clear, the primary is at the origin in 99.89% and 99.995% of judged reads. That is about 90% of the reads with several alignments.
- **It says nothing about most of our near ties.** Of the reads near-tied on `ms` it fires on 11.7% (OR6737), 9.6% (KB3781), 15.4% (A119b) and 8.7% (HG002). Their AS leads: primary below a rival 15-26%, exact AS tie 29-47%, lead 1-9 25-40%.
- **Where it fires on a near tie it names one copy too confidently:** the primary is right in 96% of judged reads on HG002, but in 42% of that cell the individual's own haplotypes say several copies fit equally.
- **It sets aside reads that are fine.** 3-10% of multi-aligned reads have a primary that is not 10 AS ahead (mostly BELOW a rival on AS) but is clear on `ms`; the primary is right in 99.7-100% of them.
- **Which secondaries are worth anything:** the exact ties. A secondary with exactly the primary's AS, in a read near-tied on `ms`, sits at the origin in 56% (HG002) and 16-20% (planted); 1-9 AS below, 5.6% and under 0.1%; 10 AS or more below, 0.03%. When the primary is wrong on planted reads, the origin is an exact-tie secondary in 97%.
- **Can a tied primary make up a locus?** The copy exists, its expression may not. minimap2 always names a primary; exact ties are ordered by a hash of the read's name, length and a seed: renaming the reads moves 29% of the primaries of a planted family set, all of them mapping quality 0, and identical twins split a copy's reads evenly (343 / 344). On OR6737 545 loci (2.7%) have only near-tied reads behind them.
- **"The primary is arbitrary."** Yes, in the sense of uninformed: among hits of equal score the order comes from a 32-bit hash of the read's name, length, seed and first anchor (sort key = score x 2^32 + hash). It never changes a score and cannot lift a worse hit. It is reproducible and unbiased, and right at the rate of chance. Worked read with its hashes: `docs/PREREG_as10_baseline_2026-11-25.md`.
- **Are ties a family matter?** OR6737: 6.2% of the reads at family loci are exactly tied and 7.7% nearly, against 0.03% and 0.04% elsewhere; three quarters of all ties touch a family locus (partly by construction of our families).
- **"Then filter on mapping quality."** It works and costs too much: without the mapping-quality-0 primaries the silent copies with a transcript fall from about 25 to 0, and the expressed copies found fall from 133 to 83 (StringTie) and 129 to 79 (Rustle primaries); isoform recall halves. Page: https://claude.ai/artifact/RPAQw2dJcA1w6u4MZHhTUS
- Wording: the Eichler lab's 10-point filter adapted to a single reference; the paper compares primaries across haplotype assemblies, which we have not run.

### N15. "Multimappers are very useful for finding silent copies" (row 1955)
- **Reach: yes.** The reads of an expressed gene reach most of its silent relatives through secondary alignments (row 1909: 70% of silent processed pseudogenes, 94% of silent tandem copies, 75% of dispersed ones).
- **Not through near ties.** Within 10 `ms` of the read's best: 0 of 291 silent pseudogenes, 11 of 93 dispersed copies, 48 of 127 tandem copies. Outside recent tandem duplicates the near-tied pool does not contain them.
- **They cannot be told from other homologous places.** For each place on a listed silent relative there are about eight others (4,547 places: 511 on silent relatives, 2,148 on other planted loci, 1,888 elsewhere), and the others align BETTER (0.86 of the best score against 0.60). A model on score, coverage, identity, splicing and read count reaches AUC 0.68 and precision 0.36 at recall 0.5.
- **But those other places are not error:** 88% sit on annotated genes or pseudogenes. A secondary alignment marks homology. It does not say which homologue is the family member, nor whether it is silent or expressed. A comparison of the genome with itself gives the same list without reads.
- **One pattern that can be modelled:** an intronless primary with a SPLICED secondary points at the parent gene of an expressed processed copy (AUC 0.90).
- Judged against the annotation of related genes instead of the planted lists: 76% of all secondary places are on an annotated relative of the read's gene (84% of those at 0.9 or more of the best score, 47% of those under 0.3); 5% are on nothing annotated. So a secondary is usually a real relative; what it cannot say is WHICH relative matters or whether it is expressed.
- Planted reads, one set; on real reads the earlier member list from secondaries had 0.23 pair precision (row 1915).

### N16. "Use more of the multimappers: lower the threshold, or all the ties" (rows 1958-1960)
- **Only exact ties for seeding (row 1958):** fewer transcripts built on tied reads alone (-74%) and still none of them right at 60 reads per isoform (0 of 361 today, 0 of 95); at 3 reads per isoform it loses true transcripts (166 -> 155, 162 -> 158, 168 -> 156).
- **A wider pool, 0.95 or 0.90 of the best score (row 1959):** on planted reads only wrong transcripts are added at 60 reads (precision -4 to -12 points, exact unchanged). On three real samples more annotated copies get a transcript (37 / 44 / 45, 28 / 34 / 45, 37 / 39 / 44), but the added copies have no read of their own, or are read-through partners already covered by a longer transcript today. On HG002 none of the added copies has a read that truly originates there.
- **The benchmark caveat found on the way:** the copy count gives each transcript to one gene, so at read-through pairs (JMJD7 / PLA2G4B-like) a gene whose 76 reads are all inside a transcript counts as not modelled.
- **Two modes, as they stand:** ties seed transcripts at 0.98 of the best score and are labelled; lower-score places go to a list (`members`), which is 85% real relatives at 0.9 and above with the repeat filter and 67% at 0.7-0.9.
- **Ties are a family matter:** see N14.

### N17. "Can the multimappers just below the ties (0.9 or more of the best score) seed real loci?" (rows 1961, 1965)
- **What is in that band:** a third of those alignments fit an isoform truly expressed where they land, a third land on a silent copy (planted reads). Where the place has reads of its own: 84% and 1%. Below 0.9 nothing fits. `AS` and `ms` give the same shares.
- **The rule that is safe:** admit one only where the place has reads of its own AND every intron of it is shown by one of those reads. Planted: as precise as today. Real: no copy lost; covered family copies OR6737 +2, KB3781 0, HG002 +1 (on `ms`), each confirmed. Example: an LRPAP1-like copy whose annotated isoform has 5 reads of its own and is assembled only once 22 reads of relatives join them.
- **How much it is worth:** over a whole gorilla sample, net +14 to +24 annotated isoforms of about 24,000, for 400-530 more transcripts, of which 42-46% are shown by a full-length read at the locus or by a second animal.
- **Without the two conditions** the same reads build copies with no read of their own (open pool: 14% of the extra transcripts have any direct evidence).
- **The larger pool is elsewhere:** about 10,000 annotated isoforms per sample have 1-4 full-length reads of their own and are not assembled; relatives reach 0.2% of them.

### N18. "The Eichler rule tells you quickly which copy a read came from" (rows 1954, 1969, 1972; full page: `docs/EICHLER_FILTER_WHAT_IT_DOES_2026-11-26.md`)
- **We ran it as the paper describes it** (row 1972): HG002's family reads mapped separately to its maternal and paternal assemblies with the paper's minimap2 parameters, primaries compared per paralog, lead of 10 = retained, the rest ambiguous and ignored.
- **On the individual's own haplotypes it decides 98.9% of family reads.** TBC1D3: 53.6% retained, 46.4% ambiguous and thrown away. NPIP: 92% / 8%.
- **The same reads on one reference:** 96% of the TBC1D3 reads it retains are ties on CHM13; the CHM13 primary is on the paralog the haplotypes name for 27% (14 of 52); our single-reference adaptation abstains on 94%.
- **CORRECTION 2026-12-03 (rows 2077, 2079, `docs/HANDCHECK_sim_vs_real_2026-12-03.md`): the figures "CHM13 primary on the paralog the haplotypes name" (91.5% overall, 27% TBC1D3, 51% NPIP) measure the paralog's NAME under the paper's rule, not where the read belongs. That rule compares haplotypes by alignment score (which charges every intron, so intronless retrocopies win) and names the copy by sequence. With the origin chosen by differences and the right copy by PLACE, the CHM13 primary is right for 99.4% of the 119,233 reads the own genome can place (7.3% of reads are ambiguous on the own genome and left out; array level inside arrays).** Do not quote the 27% as "CHM13 misplaces TBC1D3 reads"; see N22.
- **So the work is done by the haplotype assemblies, not by the number 10.** Without them the rule fires on one near-tied read in ten (row 1954), and at an exact tie the primary is a draw by read name (renaming moves 29%).
- **What it is in the paper:** a filter that keeps confident reads per paralog CLUSTER and discards the rest. It is not a method that places every read, and its unit is coarser than a copy.
- **What is right about it:** where a read leads clearly, the primary is right in 99.9%.
- **"Then adapt it." (row 1974)** The paper's unit is a cluster of paralogs. Asked between clusters of near-identical copies on CHM13, the 10-point lead decides 78-81% of the reads that are near ties between copies and is right in 98-99% (truth: the haplotype run); asked between copies, 15% and 79%. The answer is "one of 2 copies" in the median, "one of 9" for TBC1D3. That is the adaptation: cluster-level support with the rest discarded. It holds with clusters built from the run's own copies, no annotation (row 1975): HG002 80% decided / 96.6% right, KB3781 74% / 99.3%, planted reads with private variants 82-85% / 100%. In the pipeline as an opt-in: `RUSTLE_O2_CLUSTERS=1` (stage `o2`) -> `PREFIX.o2.clusters.tsv`; the built step on HG002: 83.7% of tied reads decided, 97.3% right.
- Page: https://claude.ai/artifact/CCNiwfa8YVJfKmsWGG4Gif
- Say "the Eichler lab's 10-point filter (Guitart 2024)" and which version was run. Limits: one individual, clusters by nearest reference copy, no quality filter, 97 TBC1D3 reads.

### N19. "A family-wise assembly should borrow information across the copies" (row 1980)
- **Tested where it can pay: thinly covered copies, scored alone.** Earlier tests over whole samples saw almost nothing because most copies need nothing.
- **Planted, copies with 3 reads:** isoforms found 0.34-0.38 with primaries only (StringTie 0.32), 0.70-0.73 with the family's tied reads. Isoforms that have ONE read of their own: 7-10% -> 55-63%.
- **Real reads (two gorillas; copies with 20+ reads thinned to 3, relatives untouched; truth = the copy's own full-depth assembly):** 8.8% -> 19.9% and 9.9% -> 20.6% of the truth chains.
- **The price, at the same copies:** the share of built transcripts that are real falls from 0.81-0.94 to 0.68-0.77 (planted) and from 0.91-0.94 to 0.50-0.57 (real).
- **It does not need a deeply expressed sibling;** the help comes from the family's tied reads as a whole.
- So: borrowing works as he expects at low depth, about twofold, as a trade against precision; the layer tag marks the transcripts that rest on it.

### N20. "Copies the reference lacks, or does not express" (rows 2058, 2066, 2068; page: `docs/EXTRA_COPY_EXPRESSION_2026-12-02.md`)
- HG002 against CHM13: 30 of 293 families have an extra copy on a haplotype (row 2058, checked against DNA depth). Where the extras are units of a local array, at least 13-26 % of the family's reads must come from units CHM13 lacks (lower bound, 5 of 12 scorable families: POLR2J2/3, GTF2H2, LRRC37A, RASA4, OR2T; row 2066). Distant single extras were silent (5 of 7). The chimp T2T individual (row 2068) had too few reads to score (2 families).
- **Say:** extra array units carry real expression that a CHM13-based assignment piles onto the reference units. **Do not say:** a genome-wide rate, that the apes agree, or that a 0 bound means silent. HG002 only; method fixed after a hand check on the same data.

### N21. "Borrow information across the family: correct errors, or cluster reads by them" (row 2071, `docs/PREREG_error_background_2026-12-02.md`)
- **The idea:** a variant that also turns up at a few percent in the other copies' reads is a shared error, so a sequence made only of such variants is false.
- **Test (HG002, the 689 sequences of row 1931, rule fixed before the run):** "explained by the family" = every variant site seen in >= 2 reads and >= 2% of the reads of the rest of the tied group.
- **Result:** explains 16 of 98 false sequences (16%), but 103 of 459 sequences confirmed on the individual's own haplotype (22%). It removes real sequences at a higher rate than false ones.
- **Why:** tied copies share real variants; a real allele of one copy is also seen at low rate in its relatives' reads, exactly like an error.
- **Say:** borrowing across the family helps assembly at thin copies (N19), not error correction or clustering for the sequence count. **Do not say:** that errors cannot be modelled at all; only this family-wide background was tested, on one individual.

### N22. "We will not always have the individual's own genome: is a close assembly enough?" (rows 2076-2093; method `docs/METHOD_read_assignment.md`; goals `docs/GOAL_close_assembly_2026-12-03.md`, `docs/GOAL_assignment_method_2026-12-03.md`; hand checks `docs/HANDCHECK_sim_vs_real_2026-12-03.md`, `docs/HANDCHECK_failed_families_2026-12-03.md`)
- **How it is measured.** A read's origin = the copy on the individual's own haplotypes it fits with the fewest differences (two origins when both haplotypes fit within 2). Right = its primary on the other assembly is at that copy's PLACE (from the copy's flanks; inside a tandem array: the right array). Reads at copies whose place cannot be defined are left out and counted.
- **Human, nine other assemblies (HG002's reads; rows 2085, 2086):** CHM13 99.5% of 125,509 reads (3.5% left out); eight haplotypes of four other humans 97.2-99.1%, six of eight at 98% or more (7-15% left out; these eight are contig-level assemblies).
- **The failures belong to families, not to a reference:** of 129 families with enough reads on every reference, 109 are never under 98%; NBPF, NPIP and RGPD are under 98% on every one; FAM156, TCAF2, OR2T, NOMO1, LRRC37A, SMN fail on some.
- **Apes: only the other haplotype of the same individual could be tested** (KB3781 and AG18354 are the individuals their references were built from). Where the other haplotype has a partner copy, reads with a clear origin are right in 99.0% (gorilla), 99.5% (chimpanzee), 99.4% (HG002). Counting the copies without a partner: chimpanzee 97.9% (98.1% without HLA class I), gorilla 80.9%, HG002 98.8%.
- **What is lost in the apes** is the reads of copies with no partner copy on the other haplotype: HLA class I (a third of the gorilla's and two thirds of the chimpanzee's family reads), RHCE / RHD and ASAH2 in the gorilla. We cannot yet say how much is a real difference between the two genomes and how much our human gene models failing to mark the copy.
- **What was wrong before:** the 91.5% / 94.1% "agreement" of rows 1972 / 2077 and "27% for TBC1D3" measured the paralog's name under an alignment-score rule (intronless retrocopies win; copies named by sequence). The "7% of reads the own genome cannot place" was my rule naming one array two ways (row 2080: 80 reads fit two really different places).
- **Can a family-wise view place reads better than the aligner? (rows 2088-2090)** Tested on the corrected truth. Of the 597 reads the CHM13 primary puts at a wrong place, 359 have the right place among their near-tied alignments (the most any re-ranking can add: 0.29% of family reads); 796 rightly placed reads have a near-tied wrong alternative. On that pool the primary is right for 68.9%; choosing by fewest differences 66.5%; choosing with the individual's own alleles learned from the clear reads 64.9% (fixed 43, broke 89). Reads with no difference at all between two places are 0.6% of family reads and belong to both.
- **Can we at least report a SET of places and claim that over the primary? (rows 2094, 2095, 2026-12-03)** Not as a registered claim. The set within 10 `ms` of the best holds the right place for 8-90% of the wrongly placed reads (median 56% over the 17 human references) but gives 4-7% of the family reads a second place; the set of exact `ms` ties is sharper (1-3%) and repairs 3-44%; a model on the record's other fields (AS, NM, divergence, minimizers, clipping, CIGAR shape) adds nothing to `ms` on eight unseen haplotypes; the chimpanzee gains little. Say: "the right place is often among the near ties we keep and report"; do not say "we assign better than minimap2". Section "Can we claim more than the primary?" of `docs/METHOD_read_assignment.md`.
- **Four further directions, none moving a read (rows 2096-2099, 2026-12-04).** The BAM does not say which human assembly places the reads best (rank correlation -0.20 over 17 assemblies). The `ms` lead is not a better confidence than MAPQ. The EM of stage `o2` counts reads per place within 10% of the plain count of primaries. With an array as one place, the set of exact `ms` ties leaves more than 99% of the reads at one place on all 17 assemblies (the one bar that held).
- **A vote across separately mapped assemblies (rows 2100, 2101; the idea is Guitart 2024 / Dishuck 2025, found on a search of the ThesisVault).** A read moves when more than 2/3 of 16 other human assemblies, carried over to the target through flank alignments, name another place. It places more reads right than the primary on 8 of 8 assemblies it was not shaped on (+0.1 to +2.0 points; fixed 138-2,339, broken 1-152), but fails its registered fix / break bar (5 of 8) and is HARMFUL on CHM13 (0.9946 -> 0.9925). Say: "a panel of assemblies helps a contig-level target"; do not say "better than minimap2", and do not offer it for apes (needs several assemblies with copy models). Sections of `docs/METHOD_read_assignment.md`.
- **What the family view does give:** sequences the reference lacks (the SMN mix carried by 217 HG002 reads is one of its four SMN copies, row 2093), isoforms of thin copies (N19), which copies are supported (rows 2074, 2075).
- **The method, written once:** `docs/METHOD_read_assignment.md` (clear reads to the primary, shared reads to every identical place, contested reads kept and marked, copy labels, family columns, array level inside arrays). Opt-in outputs `RUSTLE_O2_READ_CLASS=1`, `RUSTLE_O2_PSV=1` (rows 2091, 2092).
- **A picture for explaining it:** "Reads on two gene copies" (SMN1 / SMN2 as one rail with six bubbles, real read patterns): a teaching aid; a bubble is a mismatch the aligner already counts.
- **Say:** for a human, another human's assembly places 97-99.5% of the multi-copy family reads where the own genome would, and the exceptions are a short, repeatable list of families. Where the other genome holds the copy, the same is true in gorilla and chimpanzee. **Do not say:** that it holds for apes as an overall rate (chimpanzee just under the bar, gorilla far under); that it was tested with another individual of an ape; that unit-level placement inside arrays is solved; that the simulation predicts which families fail (row 2078, it does not).
- **Limits:** the rules were shaped on HG002 and the gorilla (development); the unseen checks are the chimpanzee and the eight other human assemblies. Human gene models are used on the apes. One human individual's reads.

### N23. "Chains with little support should be in the output too" (rows 2126-2129; full page: `docs/RANKED_TIERS_2026-12-04.md`; 2026-12-04, as I read the request: reported, and easy to remove before counting)
- **They are reported, in labelled tiers of one file** (`PREFIX.ranked.gtf`, attribute `list_tier`; filter on it, or on `reads`):

| tier | what | OR6737 | KB3781 | HG002 | A119b | mouse heart |
|---|---|---|---|---|---|---|
| 1 | the strict set (`PREFIX.final.gtf`), by reads | 58,557 / 42% | 53,509 / 44% | 94,817 / 31% | 149,627 / 23% | 21,229 / 61% |
| 2 | chains seen in ONE read, by score | 123,751 / 5.0% | 68,558 / 4.9% | 224,244 / 1.4% | 420,143 / 1.6% | 23,747 / 11% |
| 3 | chains a rule removed, with the rule (`dropped_by`) | 259,976 / 2.2% | 362,434 / 2.2% | 1,072,112 / 1.8% | 1,103,056 / 1.4% | 44,468 / 5.8% |

  (multi-exon chains / share with an annotated RefSeq intron chain.) Tier 3 is read from the assembler's own tables of dropped chains, no extra assembly (default since 2026-12-04, row 2129; `RUSTLE_RANKED_TAIL=0` = off, `=1` = the earlier tier from one more assembly, row 1884).
- **Why they are not in the strict set:** the tiers are 1-11% annotated against 23-61%. Inside tier 3 the best class is the chains the isoform fraction removed in the default run (6-8% annotated).
- **The isoform fraction is kept** although every chain here is a whole read: errors grow with a gene's expression, so only a threshold relative to the locus catches them; what it removes is 3-14% annotated on eight samples; no exemption separated the real ones (rows 873, 1063, 1719, 1724). It compares a chain with another GENE's reads in 0.5-2.7% of its drops (A119b 8.7%), and those are not better (row 2127).
- **With tier 3 the list is ahead of FLAIR at FLAIR's own size on HG002** (45,812 against 38,489 correct chains; without it the list ends early, 32,270).
- **Gene ids are conservative:** 2-4% of annotated genes (A119b 9%) come out as two or more gene ids because no read links their parts; no join rule repairs it without merging neighbours (row 2128). Transcripts are not affected.
- **Do not say** bambu makes up transcripts (N9: it under-calls), or that tier 2 / 3 chains are mostly real.

### N24. "Most groups do not find multi-copy families with protein databases; look at how CAT works" (rows 2117, 2120, 2123, 2125; page: `docs/PROTEIN_AND_RNA_FAMILIES.md`; artifact "Protein rule or RNA rule")
Two levels, and both are true. **Placing genes is DNA:** CAT projects the human annotation through the Cactus
alignment (transMap), filters paralogs on alignment score and uses Liftoff for genes placed elsewhere; protein is
an optional hint (the T2T ape run did switch on `--miniprot`). **Defining families is protein, in the same
papers:** Yoo 2025 and Makova 2024 call multi-copy families by all-against-all blastp of the longest protein per
gene (50 % identity, Makova over 35 % of the length, transitive closure). So he is right about CAT and the
statement about families also stands; say both, with Supplementary Note VIII (pp. 65-70) as the source.
Our own numbers, same assembled transcripts, both rules (human / gorilla testis): the rules agree on 0.76 / 0.73
of the pairs both can judge. The protein rule alone gives 1,740 / 1,595 families; their pairs are old (0.911 do
not align as DNA at all; PXDN / PXDNL, LRP5 / LRP6, SMARCD1 / 2 / 3 when read by hand, 20 of 20 redrawn families). The RNA rule alone gives 521 / 89 families
the protein rule cannot see (fewer than two loci with a protein; 0.89 of the protein-less loci lie on no coding
[numbers on the fixed units, row 2201, 2026-12-07]
gene; truncated copies and pseudogenes such as PMS2CL, SUZ12P1). That is the argument for an RNA / DNA
definition here: the copies this project is about are the ones a protein rule drops. Wording (2026-12-07): the protein
rule is not "the old tier". It finds coding relatives of every age (recent pairs 0.53-0.85, old pairs 0.53-0.76 on six
human samples), the RNA rule finds recent copies, coding or not (recent 0.57-0.93, old 0.03-0.11).
Concede: (1) RNA families are not only near-identical copies: 0.26 of the pairs both rules join are below 0.90
identity (claim A2 failed). (2) The frame does not tell a coding copy from a pseudogene: 8 of 14 curated human
pseudogenes of GOLGA8 / GOLGA6L / NPIP keep an open frame (row 2120). (3) A full-length protein per
protein-supported copy of Yoo's table: 7 of 27 (LRPAP1 7 of 9, JMJD7-PLA2G4B 0 of 18; at 14 of those the ape's
own annotated protein is shorter than the human one I used as the bar). (4) My first count of protein-only
families (2,672) was wrong by a unit flaw (one gene under two gene_ids), and a second flaw (genes with one coding transcript had no unit, row 2199) was fixed on 2026-12-07; 1,740 / 1,595 are the counts after both (row 2201). (5) One
tissue: a family silent in testis is seen by neither rule. (6) The age figure is partly circular on the RNA side.
Not built: protein as a family rule (rows 1589, 1590, 1480 closed). Built, opt-in: stage `proteins` (CDS lines,
protein and `frame_source` per transcript under its own id).

### N25. "Which family figure do we quote, and what does it rest on?" (rows 2104-2119 and 2131, 2026-12-04/05; `docs/PREREG_headline_and_edge_rule_2026-12-04.md`, `docs/PREREG_exon_share_threshold_2026-12-04.md`, `docs/PREREG_hg002_good_seeding_2026-12-04.md`, `docs/PREREG_seeding_cutoff_2026-12-04.md`, `docs/PREREG_family_wide_seeding_2026-12-04.md`)
Short answer: today's figures are lower than the ones I quoted before, and every large movement is one family.
- **Today (row 2104, pair precision / recall):** A119b 0.848 / 0.763, HG002 0.749 / 0.425, WTC11 0.71-0.74 / 0.45-0.50,
  gorillas 0.28 / 0.44-0.52.
- **Why HG002 dropped from 0.912 / 0.734:** the main assembly now seeds at 0.99, not 0.98. The whole difference is the
  USP17L array on chr4 (486 of 528 pairs), which about 26 reads carry (rows 2114, 2119).
- **Why A119b moves with the seeding pool:** TSPY and other testis arrays (row 2105).
- **Edge rule:** dropping exon sharing raises recall to 0.62-0.66 but costs 0.20-0.31 precision on humans (row 2105). No
  threshold between 0.5 and 0 is better on A119b; the first step down merges GOLGA6L into GOLGA8 (row 2109). Gorillas
  gain recall down to 0.1 without losing precision (descriptive only).
- **Wider seeding for the family stage only (row 2131):** FAILS its bar. It recovers USP17L on HG002 and TSPY on A119b,
  does nothing on WTC11, and adds false pairs on KB3781. The main assembly stayed byte-identical.
Honest limits: pair counts grow with the square of family size, so one array can carry a headline; I report every
figure also without the largest family. HG002 was not blind in rows 2119 and 2131. Open, my call to make: which
headline to quote, and whether the 0.99 seeding stays.

### N26. "The variation graphs are not useful; how would a graph of copies keep haplotypes and errors? IsoCon / Strainy would overcome the rest" (rows 2304, 2305, 2306, 2311, 2026-12-10; page: `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`)
- **The graph keeps haplotypes when they are put in as paths.** CHM13 + HG002 maternal + paternal loci in one seqwish graph, paths `SAMPLE#HAPLOTYPE#PLACE`: a bubble is a PSV, an allele or mixed from the names. 24 unseen families: heterozygous sites against GIAB v4.2.1 (not from this assembly) precision 0.998, recall 0.895; reads follow one haplotype 0.985 (0.360 by chance). Errors are never in the graph, they stay in the read alignments.
- **It does not improve assignment.** Per-copy test with allele sites not read: 529 right / 31 wrong -> 529 / 30. Of the reads tied on CHM13, 0-4 % are decidable only with haplotype bases; about 45 % already have a reference difference inside the read; half sit in arrays where even HG002's own copies cannot be matched to single CHM13 copies.
- **Clustering:** it tells real variation from errors and groups reads; it does not say PSV or allele, nor which copy (rows 2102, 2111). What it gives: a count of expressed sequences per group of copies (count equal to the haplotypes' 0.86-0.91 on HG002 and the gorilla; "at most S of C copies' sequences expressed" in 216 of 226 groups). In the arrays it reaches 0.11 of the reads.
- **Say:** the graph is a sound representation (copies, alleles, errors through alignments), the unit to report in arrays is the set of tied copies. **Do not say:** that graph, haplotype paths or clustering place reads better. **Limits:** one individual with an assembly, the best case; substitutions only; all bars were mine.
- N4 follow-up from row 2311: at today's defaults the gorilla again has 0.443 on neither haplotype, 28 of 31 at the two X loci (elsewhere 3 of 38 = 0.079); an inbred mouse of the reference strain shows a non-reference sequence in 0.233 of its groups (over half are linked differences in families such as histones and ribosomal-protein pseudogenes, a sixth single homopolymer indels), so such a sequence is not by itself the individual's variant. The X:11.9 Mb locus is CD99 (checked 2026-12-10).

### N27. "Can the tool be used for differential splicing or differential isoform usage?" (rows 2307-2310, 2323; `docs/PREREG_differential_usage_2026-12-10.md`; 2026-12-10)
- **What Rustle supplies:** one transcript set for all samples (pooled assembly, `all --bam a.bam,b.bam --samples A,B`), a transcript x sample count table, and junction counts per sample on that set (`psi_bunches.py --introns`, with the range tied reads allow). All ran at today's defaults without a repair.
- **What it does not supply:** the test. That comes from a replicate model. rMATS's model is called as a program; satuRn's is written out in `bench/dtu/usage_test.py` and gives the package's numbers.
- **Junction level holds.** Four ENCODE libraries, two donors x lung / right atrium: 2,536 junction units differ between the tissues, 43 when the labels are swapped (0.0365 against 0.00062 of 69,509). A test without replicate variance (Fisher on summed counts) calls 350 on the swapped labels.
- **Multi-copy families:** all 43 tissue calls inside families stay when tied reads are counted the other way.
- **Transcript level is not shown.** satuRn made no call at all with two libraries a side: its empirical-null step removes them. Without that step there are 66 calls (0 on swapped labels), but that rule was chosen afterwards and it fails on one split of the WTC11 replicates. Do not quote the 66.
- **The counts were a weak point; since row 2325 (2026-12-10) they come from an EM.** The old table split a read evenly over the transcripts it fits (against Oarfish: correlation 0.78-0.86). Now `sample-counts` runs an EM that also uses how the read's ends fit each transcript. On reads planted with known counts it puts 0.1-0.2 % of reads on isoforms that got none (even split 7-16 %) and is closer to the truth than a plain EM and than Oarfish. On tissue reads it does NOT agree with Oarfish (a plain EM does); which is right there is not shown. Page: https://claude.ai/artifact/RmDnHyyvUaboMCwBrAzRLn. The transcript-level test still makes no call on the new counts.
- **Limits to say:** two donors per tissue is the smallest design with a variance; no truth for the tissue calls; donor = individual, sex, batch and depth together (845 junction calls).
- **One call since row 2334 (2026-12-10):** `tools/diff_usage.py PREFIX design.tsv OUT` makes the tables and runs both levels; how-to and module table in `docs/DIFFERENTIAL_USAGE.md`. It changed no number of rows 2309 / 2323.
- **Ready for the standard packages (row 2334):** satuRn, DEXSeq, edgeR diffSplice and IsoformSwitchAnalyzeR read the tables as written; DRIMSeq too, but returns no p-value for 6 % of transcripts on the tissue contrast. On the same table, tissue / swapped labels: satuRn 0 / 0, edgeR 71 / 0, DRIMSeq 218 / 0, DEXSeq 707 / 21. Say with it: a read, no bar was set, and the replicate-split check was not run on these packages.
- **Next, if he wants it:** more replicates per condition (the transcript level needs them).

### Not answered yet (say so)
1. (answered 2026-11-25: the `ms` pool did not confirm, N2.) 2. Alleles against copies without the individual's genome. 3. The 15% of recurrent sequences in neither haplotype; X:62.25 Mb on KB3781. 4. Labels on real samples (no truth). 5. A sample that lacks or gains a copy, on planted reads. (On real data, gains: N20, HG002 only.) 6. Strongly supported non-canonical junctions (GOLGA6L2 / GOLGA8Q). 7. Member discovery on real data (0.23 pair precision).

## Current state (2026-11-03)

- **Defaults unchanged** for families; assembly gained `--polish-tss rescue` and the `final.gtf` sub-chain drop (r1485, r1498). O2 assign judges exact AS ties by default; the ms gate and the primary-on-family guard are opt-in and measured.
- **Families stage, all FAIL or opt-in:** r1469-1476 (U1, dispersion, SKETCHFAM, semi-guided PASS not default, representative rules, chain gate, absorb), r1490/1491 (end layers break families), r1492-1497 (readthrough, truth split, fused loci PASS opt-in, shared-exon split FAIL).
- **"Winnowmap was built for repeats, why not use it?" and "is assignment a big deal?", answered 2026-11-18 (`docs/WINNOWMAP_AND_FAMILY_TIES_2026-11-18.md`):** Winnowmap fixes seeding in satellites, which the pipeline excludes; at gene families the copies are already found and it ranks them worse than minimap2 (HG002 on CHM13, 605 right against 639 of 711 decidable near ties; forcing its copy-aware method on: 609 against 638; no effect at tandem copies). Assignment is small on average (near ties 5.7% of family reads, fixable errors 0.05%) and large for 14 of 155 expressed families (EIF3C, FAM156, SULT1A, RASA4, TBC1D3, SMN, CCZ1, NPIP and others: a fifth to all reads near-tied). Of their near ties 44% fit several copies of the individual equally (no method can place them), 15% the truth cannot judge, 34% fit no candidate copy. One library, 25% read sample.
- **His multimapper interest, answered 2026-11-03:** secondaries carry information down to ms ratio 0.5 of the primary (r1511; `-p 0.8` would lose 23% of the useful ones). Full family membership cannot be read off a gene graph of multimappers (r1512: pair precision <= 0.032 vs O1 0.341, silent members not found). What works is per locus: the informative-secondary pool doubles the reference-absent contigs `candidate_copies` finds (r1513, 6 vs 3). IsoCon's reference-free piece worth emulating is its significance test, already ported; unaligned reads are not where missing copies hide (they align as multimappers to the nearest paralog; o2 sample-scale memory).
- **O2 proof (his standing doubt):** on reads minimap2 could not place, O2 and the aligner share almost all verdicts (held-out 151 decidable: 124 both right, 5 O2-only, 1 primary-only, 21 both wrong; r1514). The measurable gain is correctness: without the guard 77% of held-out assignments were reads from uncatalogued parent genes assigned to retrocopies with p 1e-11 (r1510).
- **Assembly / tools:** FAMASM FAIL (r1479); IsoCon WORSE (r1478); SQANTI single-copy: StringTie, FLAIR, IsoCon worse (r1482); SQANTI3 filter loses 6.4% of exact matches (r1499).
- **Second individual (r1578/1579, 2026-11-08):** OR6737 on Jim's T2T gains about 12 expressed loci over Jim's noise floor (NBPF, IGHV-like lead), not many; details under Reference bias.
- **Strainy (his interest, 2026-11-08):** Strainy's phasing lives in `copy_phasing` (Strainy piles + label propagation/correlation clustering + refinement, IsoCon's test instead of the 0.2 allele-frequency floor, allele-slot certificate); OTHER-BINARY, not in the default pipeline. Applied 11-08: (a) OR6737 vs Jim strong loci certified 5/7 vs 0/7 (r1582, same-read caveat); (b) collapsed copies on GRCh38 (r1583 PASS as registered 10/13 but only 5/13 carry the missing gene's own reads; r1584 combined certificate + S/H held out on HG002 FAIL 2/6, null 0/7, depth-limited). Collapsed tandem copies on a non-T2T reference are visible from RNA at about a third; absent copies on a draft much better (divergence pile, r1539). **Update 2026-11-19 (r1823, `CORRELATION_CLUSTERING_2026-11-19.md`):** against HG002's own-haplotype truth (all quarters), copy_phasing's correlation clustering does not improve assignment (fixes 0 of the primary's errors on 1,673 decidable near ties) but its certified flag hits 13 / 13 families with reads from copies CHM13 lacks, with false flags rising with depth (up to 25% in the deepest families): the O3 use is the one to pursue, judged with a depth-binned null.
- **PSV VCF:** O2 is a pileup + caller; bcftools agrees 54.6% as run, 93.9% with MAPQ reset (r1484).
- **SPENT samples** for family rules: KB3781, OR6737, A119b, HG002.

## Status as of 2026-10-07

Status table prepended 10-07 (one row per question / section, then post-09-20 questions); answers below are folded into each entry and updated through r1484. Rows that were only about doc provenance: register then ended at r1262, `OBJECTIVES_AND_VERIFICATION.md` and `docs/REPRODUCE.md` removed 09-23 (commit 4059e4be; `REPRODUCE.md` now at repo root), cargo 1,204 tests passed (10-07). (full: archive/2026-11/ADVISOR_QUESTIONS.md:3)

Advisor questions raised after 09-20 (current answer, source):

| question (short) | current answer | where |
|---|---|---|
| 1.2 addendum: MCL size-2 families | A two-member family is clustered or split by MCL floating-point residue (w 0.99 split, 0.98 join); 57% of genome-wide families are size 2; fix candidates not applied. | memory/project_mcl_two_node_fragility.md; docs/FAMSIM_DESIGN_2026-10-02.md |
| NEW 09-20 Simple Jaccard sweep instead of MCL + conjunct | Components-of-Jaccard F 0.6044 vs shipped 0.7016 (86%); MCL and exon conjunct are a pair (r910/r911); DP chaining redundant (r912). | docs/JACCARD_SWEEP_RESULT_2026-09-20.md |
| NEW 09-21 adapted-Eichler AS-margin comparator | Agreement 97.1% where both call; his rule discards 83.7% of multimappers; we assign 145 it discards. Since 10-31 a STANDING test (r1477): decides 80-84% of family-scope reads, pick = primary on 87-93%, picks unspliced over spliced on 7-12% (wrong by r1270), undecided 16-20%. | docs/EICHLER_COMPARISON_2026-09-21.md; r1477 |
| NEW 09-22/23, 10-01 Primaries-only loci are a coin toss; use ALL alignments | GOOD seeding (AS >= 0.98 of best) default since 09-24 (r1060); at NPIP 58.7% of primaries tie, ALL adds 87 off-copy nodes; `--seed-pool` exact representatives 12/8/2 (r1261). minimap2 ranks secondaries on ms not AS (r1477). | docs/NPIP_READ_POOL_2026-10-01.md; r1477 |
| NEW 09-23 Reference bias (absent copies hide as unmapped / multimapping reads) | REFUTED arm A: extra-copy reads 100% absorbed at the template as MAPQ-60 primaries up to 5% divergence, 0 unmapped (r1089); arms B/C not run. See also `## Reference bias...` below. | docs/PREREG_o3_reference_bias_2026-09-23.md |
| NEW 09-25 Read-Jaccard + multimapper anchors as edge rule | NOT a replacement: chr16 precision .964 to .725; reads only as candidate edges gated by exon share. | docs/ADVISOR_JACCARD_ANCHORS_2026-09-25.md |
| NEW 11-16 Bundles + read-set Jaccard (and bundlenode sharing) between DE NOVO bundles, genome-wide | NOT a replacement (row 1762): A119b default 0.907 / 0.809; J 0.30 0.464 / 0.834, J 0.7 0.581 / 0.594; bundlenode arms precision 0.000; MCL on the J graph (I 2.0) 0.40-0.48 / 0.85-0.80, FAIL; with the SEDEF link as a gate + MCL 0.812 / 0.765, closest but FAIL. Read sharing finds relatives (KRAB-ZNF), not young families. | docs/PREREG_bundle_jaccard_2026-11-16.md |
| NEW 09-25 minimap2 `-G 50k` against read-throughs | REFUTED: breaks 99.6% of real >= 50 kb introns; polyA-inside-intron rule passes held-out chr20 and gorilla. | docs/READTHROUGH_G50K_AND_LAST_EXON_2026-09-25.md |
| NEW 09-26 One locus representative loses information vs Liftoff | Four arms dev-only, PARKED (r1121-1127); at NPIP the representative IS the loss; R_J opt-in. Later rules: reads-x-junctions FAIL (r1473), chain-gate FAIL (r1475); most-reads stays default. | docs/LOCUS_REPRESENTATIVE_RULE_2026-10-04.md; r1473, r1475 |
| NEW 09-28 You haven't replicated Soto | ARI 0.7096 literal, 0.9698 following their released code with S1C CN, 0.9277 with our copy numbers. | docs/SOTO_REPLICATION_STATUS_2026-09-28.md |
| NEW 09-30 Shared exons should exclude non-genes | Soto's code: exons of every feature, pair kept if either gene is coding or unprocessed pseudogene; 129/491 Soto families have >= 2 coding genes. | docs/SOTO_M2_MEETING_EVIDENCE_2026-09-30.md |
| NEW 09-30, 10-01 RNA famCN; some transcripts are alleles | RNA allele / haplotype-count chain pre-registered 10-01 on KB3781; became the opt-in `candidate_copies` stage (Part 3.10). | docs/PREREG_rna_allele_haplotype_count_2026-10-01.md |
| NEW 10-02 Prove it for ANY family, ANY ape | `bench/famsim` simulator, 22-rung ladder on human SNRPB and orangutan SPAG7; found the MCL size-2 fragility. | docs/FAMSIM_DESIGN_2026-10-02.md |
| NEW 10-03 Where is my hierarchy in the MCL? | The MCL cut is one level of the nested edge-test lattice; dendrogram = presentation + scoring frame; level-C reading (r1260). | docs/archive/2026-11/LEDGER_GENERAL.md:230 (ADVISOR_HIERARCHY_2026-10-03.md) |
| NEW 10-04 Analyse LRPAP1 | 11 gorilla loci (8 full + 3 5' fragments; paper: 10); O1 de novo 6+3 fibroblast, 8+3 testis; O2 0 contested; O3 maternal 7, paternal 8. | docs/LRPAP1_FAMILY_2026-10-04.md |
| NEW 10-06 Semi-guided mode will not be useful | Tab removed from the Locus Anatomy artifact (version 18). Later registered anyway: semi-guided families PASS both held-outs KB3781 + OR6737 (weaker pass: strand bug fixed between passes), not default (r1472). | memory/project_two_modes_scope.md; r1472 |
| NEW 10-07 Multi-copy families vs families within SDs / expansions | Four levels of one object (family / SD edge evidence / duplicon node class / expansion clade); T1/T2 pre-registered, NOT run. | docs/archive/2026-11/LEDGER_GENERAL.md:432 (TERMINOLOGY_FAMILY_SD_DUPLICON_EXPANSION_2026-10-07.md) |
| NEW 10-07 Test against the Yoo 2025 ape expansions | Gorilla only, DESCRIPTIVE: Y1 LRPAP1 10/10; Y2 JMJD7-PLA2G4B 8/9 (KB3781) / 6/9 (OR6737); MAPKBP1/SPTBN5 read-limited. | memory/project_yoo_cross_ape_expansion_test.md |
| NEW 10-29..10-31 Compare to IsoCon / single-copy tools | IsoCon WORSE both classes (multi-copy 20 of 30 copies vs ours 27; r1478); SQANTI single-copy: StringTie, FLAIR, IsoCon WORSE (r1482). | r1478, r1482 |
| NEW 11-01 Why no pileup + variant calling for PSVs? | O2 already is a pileup + caller: per-copy piles, a Poisson error test with Bonferroni, >= 6 carriers per deciding site. `bench/o3_graph/psv_vcf.py` writes the VCF (ID `family:copy:POS`, per assigned read its deciding sites). bcftools 1.25 on the same records agrees on 54.6% as run (caps base quality at MAPQ; 24% of pile records are MAPQ-0 secondaries), 93.9% with MAPQ reset to 60 (post hoc, disclosed); rest = minor alleles < 10% a diploid prior calls hom-ref. Report, no bar (r1484). | `~/o2ties_real/psv/or.psv60.*`; LEDGER_O2 `### PSV VCF RESULT`; r1484 |

| NEW 11-03 Up to what ratio are secondaries useful; is `-p 0.1` justified? | Useful (known paralog or catalog copy of the primary's family) 4.8% below ms ratio 0.5, 6.9% at 0.5-0.8, 16-33% at 0.8-0.99, 71% at >= 0.99: bound = 0.5; `-p 0.8` would drop 23% of useful secondaries. | r1511 |
| NEW 11-03 Infer full family membership (silent copies) from multimappers | Gene graph FAIL at every ratio (precision <= 0.032 vs O1 0.341; silent coding joins with a truth pair 0/27 at >= 0.99). Per-locus pool works for reference-absent copies (r1513). | r1512, r1513 |
| NEW 11-03 Emulate IsoCon's reference-free inference | Its significance test is already ported (`candidate_copies`); a silent pseudogene has no reads; reference-absent copies appear as multimappers, not unaligned reads (r1089 refuted the unaligned route). | LEDGER_O3 current state |
| NEW 11-03 Does O2 work on the reads minimap2 could not place? | Panel 284/2 vs primary 280/6; held-out after the guard 129/22 vs 125/26, 5 vs 1 where they differ; the gain is not assigning reads whose origin is outside the catalog (77% of held-out assignments before the guard). | r1509, r1510, r1514 |

### Questions with no update found
Part 3 items 3 and 12: no re-measurement since 09-20. Part 3 item 1 unchanged. (Q3 was later re-tried: FAMASM, r1479.)

Older pass notes (09-06, 09-15) and the provenance line (register 841 rows, 854 lib tests) are history; see archive lines 69-107.

## Part 0 — The object (read first)
O1's vertex set IS O2's path set: two graphs at two granularities, never "one decision rule". ~25 constants are default-reachable (not "four"); the excision abstention result is the robust-z of `de`, not the shipped α-certificate. Current O1 default: `seeded_family_definition.md` §0★ (exon-sum representatives, `mcl_families --min-shared-exon-frac 0.60`); defaults unchanged through r1484. (full: archive/2026-11/ADVISOR_QUESTIONS.md:109)

## Part 0b — What Soto 2025 is, and what it is not (READ BEFORE QUOTING ANY SOTO NUMBER)
Soto is a 98%-identity SD catalogue, not a gene-family catalogue: full S1C audit 56.5% pseudogene members, 35.9% families all-pseudogene, 35.0% bundle a fragment with a full-length member (shares later corrected to 37.3% / 31.4%). Use Soto for paired comparisons, [0.90, 1) precision and independence, never as a ceiling. Detection is class-flat (register 742). `--min-shared-exon-frac 0.30` shipped 09-14 after held-out chr5/7/21 (F 0.831 -> 0.881, precision 0.815 -> 1.000), later 0.60 in §0★. Replication: ARI 0.9698 with S1C CN, 0.9277 with our CN; 440/444 Soto families nest in one of our clusters. (full: archive/2026-11/ADVISOR_QUESTIONS.md:122)

## Part 0c — Read-throughs: what is proven, what is excluded, and where the fix lives
Positive evidence: 30 of 42 gorilla read-through junctions are used by chimp reads. Everything else excludes artefact routes (FLNC, canonical junctions, 4/46 duplicate-linked flanks, >= 3 molecules). Fix lives downstream: `-G 50k` touches 1/46 and later shown to break 99.6% of real >= 50 kb introns; polyA-inside-intron rule passes held-out; `RUSTLE_READTHROUGH_JUNCTIONS=r3` opt-in; `--bridge-regroup f1v2` default ON 09-29 (r1117-1120, r1145-1151). Do not claim the 12 non-replicating junctions are artefacts. (full: archive/2026-11/ADVISOR_QUESTIONS.md:180)

## Part 0d — What he is actually asking for: a FAMILY-AWARE assembler, and its IGV file
He wants a family-aware transcriptome assembler: isoforms, each assigned to a copy, borrowing across members, statistical resolution of tied reads. Status: isoforms `copy_assign --gtf` exists; copy tag by position, assignment by certificate (the join was the gap); borrowing live only in assignment (FAMASM assembly mode FAIL, r1479); `igv_tracks.py` moved to the attic. Hard-locus bakeoff 09-10: carried 0.835 -> 0.857, O2-assigned 0.691 -> 0.947, composite 0.846 vs flair 0.574; re-measured 09-25: all hard molecules 0.858 vs isoseq 0.732, contested stratum reverses 0.692 vs 0.813 (r1112). (full: archive/2026-11/ADVISOR_QUESTIONS.md:209)

## Part 0e — "Not a transcriptome assembler" AND "compare to flair/StringTie": the earlier reading
Earlier reading (superseded by Part 0h): the substrate is not the contribution; answer with a family-level SUBSTITUTION test (their loci into steps 6-7). Foundations near-identical (nodes 96.3% byte-identical). Substitution never run; transcript/copy-level bakeoffs instead: gorilla 10/15 cells (r1056-1058), ours >= baselines on E2 NPIP/TBC1D3 (r1189-1193), overlapping genes ours > StringTie/FLAIR not isoseq (r1256/r1259); SQANTI single-copy chr20 ours FSM+ISM 30.2% / artifact 5.0%, StringTie / FLAIR / IsoCon WORSE (r1482). Say "more copies modeled, junctions at StringTie's level", never "better junctions". (full: archive/2026-11/ADVISOR_QUESTIONS.md:258)

## Part 0f — How we guard against tuning: hold a substrate back
The deciding substrate is named before the change and was not used to build it. Killed: exon-overlap rule, three dev substrates agreed, held-out chr16+18 NPIP 26/26 -> 24/26, reverted (register 760). Shipped: `min_shared_exon_frac` 0.30 after held-out. Later instances: F1 bridge EFFECTIVE held-out (r1145); R_J FAILS held-out chr6 (r1234-1236); `candidate_copies` flip reverted after control A14 35/53; the 10-29..11-01 family rules judged on held-outs, all FAIL or opt-in (r1469-1476). Lesson recorded: MCL cluster ids are not stable across rebuilds; quarantine by coordinates. (full: archive/2026-11/ADVISOR_QUESTIONS.md:295)

## Part 0g — Yes, this is assembler-shaped work. Say so, then say what full-length changes
Concede: a StringTie clone was built and retired (41 modules dead; Rust tree now 14 files, r1249). With FLNC reads assembly is grouping + attribution: NPIP 15,960 molecules, 1,818 observed spliced structures, 703 emitted, 0 that no read shows. StringTie recovers more read-supported junctions (58.6% vs 42.1%); on >= 2-read chains Rustle is most sensitive on gorilla, 93.4% vs isoseq 82.5% (r1111). (full: archive/2026-11/ADVISOR_QUESTIONS.md:331)

## Part 1 — The cross-examination: "this is luck or overfitting"
Five moves that follow from his priors; each answered from the tree. (full: archive/2026-11/ADVISOR_QUESTIONS.md:368)

### 1.1 "You tried hundreds of things. The winners are the tail of a null."
Answer with the accounting: (at 09-15) 838 killed routes, ~330 sections, 135+ flags of which 7 ON, 3 defaults ever changed; since then the register runs to r1484 and six more defaults flipped 09-21..10-01 (junction majority r960, strict `--assemble-only` junctions r1074, GOOD seeding r1060, §0★ exon frac 0.60, cov-shorter 0.70 + f1v2, CAT annotation); none flipped by r1469-1484. Derived, not tuned: `d_max(L) = 1 − exp(−ln(L)/(T_CORE·L))` validated 20/20 on SEDEF; minimap2 k = 19 seeding model on 10,800 alignments. Concede: many hypotheses post hoc. Cleanest instance: two-sided coverage prediction committed as `5cbced4` before the run, 5/5 criteria, 9/9 edge outcomes on a human panel (rates move 2-3 events; do not say "halved"). (full: archive/2026-11/ADVISOR_QUESTIONS.md:373)

### 1.1b "You pre-registered something you already knew would pass."
`RUSTLE_ER_COVERAGE_LONGER_FLOOR` passed 5/5, 9/9 yet refused a default: D4 NULL (copy loss annotation-neutral), D5 fails (18 families deleted); named confound (length) was the wrong one, register 640. Re-priced 09-24: chr16 Compara pair precision 0.268 -> 0.529 but gorilla recall -24%, KEEP OPT-IN (r1099). (full: archive/2026-11/ADVISOR_QUESTIONS.md:434)

### 1.2 "You tuned the thresholds until the answer appeared."
Every default sits inside a measured plateau (identity 0.60-0.80, coverage 0.10-0.50, 100-500 bp unchanged; walls at 0.85, 0.60, 1 kb; §6ez); γ = 0.20 is the F1 peak of an arm trying to beat it. The 09-15 table describes the LEGACY catalog; 09-25 default: >= 300 bp, >= 70% identity, >= 30% longer / >= 70% shorter coverage, 60% shared exons, MCL 2.8; C insensitive 0.40-0.80 (r1014). Concede the one-sided coverage floor (NPIPB6 fragment 0.948 into a 38,653 bp node); fix stays opt-in (1.1b). Later relaxations of the gate (union r1435, lift r1437-1439, chains r1475) each bought recall with precision. (full: archive/2026-11/ADVISOR_QUESTIONS.md:462)

### 1.3 "Everything you have is one family."
Concede: 189/~330 sections mention NPIP. Pre-registered held-out 53 families / 8 chromosomes: F 0.7016 vs dev 0.7183 (§6s8); holds on CAT (F .7523 vs .7194). The 0.052 recall cap is a divergence cliff (protein identity < 0.60), not an edge defect. Breadth since: LRPAP1 (11 loci), few-copy class 11/377 pass (r1255), famsim, Yoo Y1/Y2; 10-29..11-01 family rules scored on four samples A119b, KB3781, OR6737, HG002 (r1469-1476). But the 10-06 audit: every NPIP/TBC1D3/YAG number at HEAD is DEV. Cross-substrate replication 87.06% of edges, shares the substrate (corroboration, not independence). (full: archive/2026-11/ADVISOR_QUESTIONS.md:512)

### 1.4 "Your validation is circular."
Present the self-inflicted retractions (ratio medians, "bases explained", prediction ⊆ truth 3 killed, conditioned denominators 7 killed, §6br zinc-finger 776/788, §6j9 projected truth 0/9 real; later: max-overlap resolver, truth-universe intersection, bipartite precision not tie-invariant; §6o1's F retracted). Non-circular O2 result: excision migrants < 50% stratum TPR 0.5066, FPR 0.0280, AUC 0.7995 vs MAPQ AUC 0.4944 (chance). Excision wall: NPIP 13 99.85% identical to copy 12, 12 of 32 reads absorbed with a valid certificate. (full: archive/2026-11/ADVISOR_QUESTIONS.md:565)

### 1.5 "You would not show me the failures."
Hand him the register (then 841 rows, now through r1484), each with its killing number, plus the deleted verdict-tag note (11/22 = 50%). (full: archive/2026-11/ADVISOR_QUESTIONS.md:616)

## Part 2 — The standing questions, with the evidence
(full: archive/2026-11/ADVISOR_QUESTIONS.md:629)

### Q1. "Do you have a method that identifies multi-copy gene families?"
Yes. Default since 09-25 (§0★): exon-sum representatives, `mcl_families --min-exonic-bp 1 --min-shared-exon-frac 0.60`, cov-shorter 0.70, f1v2; triangle-supported leaders stay opt-in. NPIP at HEAD: 24/26 copies in one family, strict E-found 8/25 (r1250) (the 09-15 "4 clusters 25/3/2/1" is superseded). Remaining gap = annotation content (F 0.955 annotation nodes vs 0.726 de novo). All 10-29..11-01 alternatives FAIL or stay opt-in (r1469-1476, r1480); semi-guided PASS not default (r1472). Do not quote the pre-fix SD-core false-merge numbers. (full: archive/2026-11/ADVISOR_QUESTIONS.md:631)

### Q2. "Are these real families, or artifacts and overfitting?"
Narrowly defensible. External support only at >= 0.90 while 86.31% of edges sit below 0.90; 61.4% of nodes have no reciprocal gene match. Two reference annotations agree with each other only at F 0.67-0.81 (§6kl): cite before conceding any F in 0.6-0.8. Protein families F 0.977 (first pass was a superfamily artifact; at aa identity >= 0.50 sensitivity 0.867). Soto under-merges, never over-merges: pair precision 0.711 -> 0.888 (r945/946); protein edges NOT adopted (r906); nothing beats MCL held-out (r922); protein reconciler on de novo families NULL (r1480). Scoring rule: pair precision/recall only (pairscore.py). (full: archive/2026-11/ADVISOR_QUESTIONS.md:681)

### Q3. "Does the method borrow information across the family?"
Update 2026-11-19 (rows 1820-1822, `MULTICOPY_FAMILIES_2026-11-19.md`): reads that fit several copies do not reveal hidden
copies (row 1820 C1 fails); reported as one copy set they raise precision 0.888 -> 0.909 and resolved units +2.5% over the
per-copy output (row 1821 R2), with little over the existing `famwise` layer (R1 fails narrowly); secondaries as support only
(`RUSTLE_SEED_SPLICED=support`) cut wrong-copy chains 4x; borrowed structure must stay labelled (0.17 right as expression;
row 1822 B1 fails); family members are missing because they are silent or below the assembler's floor, never because their
reads went to another copy (0 of 936 misses on the HG002 truth quarter).
Update 2026-11-19 (row 1824, `PRIMARY_CORRECTION_CEILING_2026-11-19.md`), on "the primary of a tied read is a coin toss, so seeding
may start from the wrong copy": on HG002 the primary is off its true copy for 0.33% of the reads that can be told apart; moving
every one of them to its true copy (an oracle) adds 0.2% resolved units and no family member, and removes 7 wrong-copy chains.
Update 2026-11-19 (row 1825, `SHADOW_LOCI_2026-11-19.md`), on "unexpressed paralogs and pseudogenes should be findable through
secondaries": in a whole HG002 sample 51 places are reached only by near-tied secondaries; 6 hold reads truly from them (mostly
pseudogenes: CBWD4P, NUDT4P2, POTEB, LRRC37A4P), but each is dominated by another copy's reads (CBWD4P 32 of 782); KB3781 on its
own reference has none. Real missed loci exist, rarely, and seeding them from secondaries would use the wrong reads.
Update 2026-11-19 (row 1826, `TANDEM_ARRAYS_2026-11-19.md`), on tandem arrays: StringTie joins neighbouring units through the few
reads longer than one period (removing them: 50 -> 4 multi-unit models; Rustle's primaries do not join); most apparent artifacts are
unannotated transcription (USP17L reads are antisense); a read-end rule sizes members exactly on simulations and on near-identical
arrays (CT47A, TSPY) but failed two held-out tests on gorilla testis, so no general member-size rule exists yet.
Update 2026-11-19 (row 1827, `SD_FAMILIES_2026-11-19.md`), on "are SDs where recent multi-copy families live?": yes on CHM13:
97% of genes with a human-specific paralogue lie in SDs (92% great-ape, 82% ape / Old World monkey; 9% of genes with no paralogue);
99.5% of human-specific paralogue pairs are the two copies of one SD (identity 0.996), and 99% of those SDs copied introns and
flanks (DNA-based duplication, not retrocopies). The link fades with age (pairs joined 0.8% for ancient duplications).
Update 2026-11-19 (row 1828, `SUPPORT_PROFILE_2026-11-19.md`), on "do we need a CNN like IRFinder-S to check what reads support?": no;
long reads let support be counted exactly (IRFinder-S's own long-read mode does). Exact junction support exposes Rustle's false SIRV
transcripts as 1-3 bp junction shifts of true ones that a +-3 bp tolerance had hidden.
In O1 assembly no: cross-copy borrowing inert/dead (§6bd). Shared multimappers are evidence; `E_c` splits large families 0.2406 -> 0.5431 (§6bi). Re-tried as FAMASM (r1479, 10-31): pool a family's reads, define chains family-wide, emit at a copy only with >= 2 certified reads. Held-out HG002 FAIL: multi-copy recall 11.3 -> 12.7 (first positive gain) but precision 14.0 -> 8.5 (~20,000 appended transcripts for 219 new matches), single-copy precision 19.2 -> 18.3; A119b recall +0.7, precision 12.7 -> 8.0. Not adopted; borrowing helps ASSIGNMENT, the 2-read certificate is not selective enough for ASSEMBLY. (full: archive/2026-11/ADVISOR_QUESTIONS.md:726)

### Q4. "What about isoforms? Could two extremely similar copies produce the same isoforms?"
Genomic read-star separates structure from origin (introns are `N`); identical isoforms tie at K = 0 (26 NPIP reads); 456 NPIP-proper reads abstain. NPIP chain comparison 10-04: only 27% of multi-junction reads are an annotated chain; sibling copies share structure, so only PSVs separate them (r1239). (full: archive/2026-11/ADVISOR_QUESTIONS.md:746)

### Q5. "Two tandem near-identical copies share a read. What happens?"
Three cases: K = 0 tie (26 NPIP; 90 of 24,462), read-through clipped locus -> `origin_rejected` (row 714), nested units special case (row 721). Tandem sim 09-24: minimap2 makes 0 cross-copy chains at identity 0.90-0.995; a cross-copy junction is a chimeric molecule or broken splice site (r1095). 21-30% of the canonical-unannotated bin replicate in both apes (§6l1); majority undetermined. (full: archive/2026-11/ADVISOR_QUESTIONS.md:756)

### Q6. "Does it port to other families, tissues, apes?"
Family/tissue yes (§4l). Apes port structurally; the 09-15 NPIP fragmentation (HSA 26/56, PTR 15/42, PPY 27/172) described the legacy catalog. Since: famsim on human SNRPB and orangutan SPAG7; F1 bridge effective on both gorilla samples (r1145); gorilla TBC1D3 held-out (r1155); family rules run on human (A119b, HG002) and gorilla (KB3781, OR6737) (r1469-1476). (full: archive/2026-11/ADVISOR_QUESTIONS.md:782)

### Q7. "Aren't the TSS/TES/UTR boundaries too convenient?"
Premise false: Soto slice 272/362 matched, median size ratio 1.00 (§6fs). Concede the coverage statistic was one-sided until `cov_longer`. 5' boundary is dispersion, not bias (d5 229 vs d3 22 bp); extension rules refuted (r973-975); `--polish-tss`/`--polish-tes` opt-in; NPIP capped TSSs 3.7-51 kb downstream of CAT first exons (r1242-1244). (full: archive/2026-11/ADVISOR_QUESTIONS.md:798)

### Q8. "1/k is a bad assignment for tied multimappers."
Agreed, never used: assign-or-abstain. Sim NPIP 95.5% right / 0.12% wrong (precision 0.9987); contested anchors 5 assigned, 5 right, 0 wrong, 28 abstain; stable-seed sim 163/163 (r1109); `--union-certificate` ties every chr16 MAPQ-0 read (r1103). At sample scale (10-31) HG002 141,265 tied reads -> 17,805 assigned, 62,158 K = 0, 67,571 origin-rejected (mostly origins outside the catalog). `--tie-ms` port FAIL as registered, opt-in (r1483); O2 levers open (r1481). Adapted Eichler filter (10 AS) reported beside (r1477). (full: archive/2026-11/ADVISOR_QUESTIONS.md:810)

### Q9. "NPIPA and NPIPB should be distinct subfamilies."
Human CHM13 guided pipeline: gene-body unit plus intron tree recovers NPIPA|NPIPB 10/10 and every Dishuck subfamily; TBC1D3 1.000/1.000; AMY near miss (0.933 vs 0.967, annotation defect). Gorilla: 0 subfamily groups recovered (executed negative, cross-species label proxy). Unit is family-specific (concession). On the shipped single cut 21 chr16 NPIP genes are in ONE cluster (§6s8); most-junctions representatives split NPIP on dev (post hoc, r1234-1236); reads-x-junctions splits NPIP 11 -> 10 on HG002, FAIL (r1473); hierarchy answer 10-03. (full: archive/2026-11/ADVISOR_QUESTIONS.md:857)

### Q10 / Q11. Non-canonical junctions; PSV credibility.
Q10: he is right; sites recur; `RUSTLE_JUNCTION_MAJORITY` DEFAULT ON 09-21 (r960); strict junctions under `--assemble-only` (r1074); gorilla NPIP non-canonical junctions are exonic deletions/SVs vs the reference (r1152-1155). Q11: both PSV objections answered (§6aj). PSV ceiling 10-03: of 3,981 gorilla copies 639 identical, 670 beyond single-read reach. The old "do not build the VCF" is superseded: the VCF was built (r1484, see `NEW 11-01` row: bcftools agrees 54.6% as run, 93.9% with MAPQ reset, post hoc). (full: archive/2026-11/ADVISOR_QUESTIONS.md:922)

## Part 3 — What we concede before he asks
State these unprompted. (full: archive/2026-11/ADVISOR_QUESTIONS.md:930)
1. No experimental validation (no ddPCR, qPCR, FISH); DNA-side corroboration only (WGS k-mer dosage, 17/516 families differ; haplotype assemblies as O3 truth).
2. External corroboration covers the wrong end (>= 0.90 vs 86.31% of edges below); the ceiling is a protein-identity cliff at 0.60 (§6t1); chr16 Compara 80-90% loss = coverage clause (r1096).
3. 72.7% of families (88/121) without external adjudication; legacy-catalog figure, not re-measured.
4. NPIP-bound on the thesis organism: breadth added, but every NPIP/TBC1D3/YAG number at HEAD is DEV (10-06 audit).
5. Tandem "undetermined" bin: 21-30% cross-species-confirmed; r1095: the aligner never joins exons across near-identical copies.
6. NPIP fragmentation universal: superseded (guided chr16 21 NPIP in one cluster; HEAD 24/26 in one family, r1250).
7. O1's remaining losses: annotation content (F 0.955 vs 0.726; RNA-only nodes cap F 0.873-0.893); at NPIP the loss is the REPRESENTATIVE: 14 of 22 spliced-expressed copies not FOUND (r1250); R_J fails held-out (r1234-1236); later representative rules FAIL (r1473, r1475).
8. O2's wall is local identity: 99.85% copy absorbed with a valid certificate (row 711); genome-wide 639 identical + 670 beyond reach of 3,981 gorilla copies.
9. Annotation-vs-annotation ceiling F 0.67-0.81; CAT/Liftoff v2.0 human default since 10-01.
10. O3 flags a sequence, not a copy; signature failed on 5 fresh excision targets; `--flag-missing-copies` `not_tested` on both real candidates. Since: `candidate_copies` OPT-IN, held-out A13 PASSES (7,898 right = 45.7%), controls fail after Amendment 15 (r1247).
11. O3 power near zero genome-wide (10 and 6 of ~2,000 testable copies reach the test); RNA screen recall 0/17 on WGS-differing families; KB3781 53 candidates, 1 DNA-confirmed (r1090/1091).
12. No single "unit" for subfamily membership (NPIP introns, AMY exons, TBC1D3 either); not re-measured.

## Part 4 — What to put on screen, in this order
1 register and deleted verdict-tag note; 2 forking-paths accounting (count must include the six 09-21..10-01 flips; none since); 2b annotation-vs-annotation ceiling; 3 pre-registered human panel 5/5, 9/9 with commit timestamp; 4 excision O2 result with MAPQ AUC 0.4944 control; 5 cross-substrate 87.06% / 95.6% with the shared-substrate caveat; 6 NPIP coverage table; 7 `REPRODUCE.md` (now at repo root). Do not lead with catalog sizes. (full: archive/2026-11/ADVISOR_QUESTIONS.md:995)

## Part 5 — Where each question is answered

| question | current verdict | evidence |
|---|---|---|
| Q1 method exists | §0★ default (MCL, 0.60 shared exons); NPIP 24/26 in one family; 10-29..11-01 alternatives FAIL / opt-in | §0★, r1250, r1469-1476 |
| Q2 real vs overfit | narrowly defensible; annotation ceiling F 0.67-0.81 | §6kl, §6ko, r945/946, r922 |
| Q3 borrowing | no in assembly (inert; FAMASM FAIL r1479); `E_c` splits; borrowing lives in assignment | §6bd, §6bi, r1479 |
| Q4 isoforms | structure and origin separated by the read-star; chains cannot separate siblings, PSVs can | §6fd, r1239 |
| Q5 tandem reads | K = 0 / clipped / nested; aligner never chains across copies | §6fh, row 721, §6l1, r1095 |
| Q6 portability | tissue/animal yes; apes structurally; legacy fragmentation superseded | §4l, r1145, r1155 |
| Q7 boundaries | premise false; one-sided coverage conceded | §6ay, §6ba, r973-975 |
| Q8 1/k | never used; certified assign-or-abstain; tie-ms opt-in | §6fa-§6fj, r1109, r1483 |
| Q9 NPIP subfamilies | human split 10/10; gorilla executed negative | §6jm-§6js, §6kz |
| Q10 non-canonical | he is right; majority default ON | r960, r1074 |
| Q11 PSV | answered; VCF now written, O2 = pileup + caller | §6aj, r1484 |

(full: archive/2026-11/ADVISOR_QUESTIONS.md:1025)

## Part 0h — THE ADVISOR'S CLARIFICATION OF WHAT THE PROJECT IS (relayed by the user, 2026-09-09)
Supersedes Parts 0d-0g: the project IS an assembler, closer to flair / isoseq collapse than StringTie; focus = multi-copy families and multi-mapping reads; deliverable = a GTF judged on the transcripts other assemblers struggle with; O2 = all AS-tied reads, unique mappers irrelevant. (full: archive/2026-11/ADVISOR_QUESTIONS.md:1041)

### What this settles
GTF judged at hard loci (junction recovery vs StringTie 42.1% vs 58.6% is not a loss); compare against isoseq collapse, which drops 23.1% of family-region molecules (30.2% of ours that abstain); O2 scope `--as-tied-only` (09-09: human MCL0 1,118 contested, 262 / 512 / 344; "38.7% assigned" retired); `copy_assign --gtf` deliverable: phantoms at twin copies ours 2 / flair 4 / StringTie 15 / isoseq 45, coin-toss isoforms one arbitrary address ours 0 / flair 76 / StringTie 20 / isoseq 200; flair-like, no flow model. (full: archive/2026-11/ADVISOR_QUESTIONS.md:1053)

### What it changes in the standing framing
"NOT an assembler" -> "an assembler for the loci other assemblers cannot resolve" (`THESIS_OBJECTIVES.md` no longer contains "assembler"; `REPRODUCE.md` still opens "not an assembler project"); bakeoff needs a hard-locus restriction; user decides wording. (full: archive/2026-11/ADVISOR_QUESTIONS.md:1083)

## Reference bias in copy content (advisor, 2026-10-25): "the reference is an average; other individuals miss or gain copies"
Conceded at the SD level (register 1416): Jim's maternal vs paternal haplotypes differ in copy number in 44.8% of 5 kb SD windows (noise 6.6%) and 7.4% of exons (noise 0.2%), exons of 24% of our 463 families; whole expressed gene copies most stable (5-7%, register 1408). The reference is one animal's two haplotypes stitched, not an average. WGS 12x confirms 94% (SD) / 77% (exons) of differences >= 25%; confirmed core 3.0% of SD windows, 6.3% of families; 45% / 24% are upper bounds (register 1419). RNA detectors fail held-out (breakpoints precision 0.39 / sensitivity 0.09; certified tier 0.29 / 0.04; registers 1417, 1418), yet with true haplotypes 41.9% of exon gains leave >= 2 reads only the extra sequence explains (control 14%, register 1420): the limit is the detector. Multimappers find unexpressed copies IN the reference (PGM5, register 1421) but say nothing about the individual; copies NOT in the reference show only when expressed. (full: archive/2026-11/ADVISOR_QUESTIONS.md:1089)
Update 2026-11-08 (r1578/1579), on "the testis sample (OR6737, not Jim) misses many copies on Jim's T2T": against Jim's own reads at matched depth, divergence piles +5.7 points on multi-copy loci (borderline, not refuted as registered; +2.2 on loci both samples express) and the three-haplotype test +2.5 points on 7,056 shared loci (claim fails; Jim's 4.6% is the noise floor). Twelve loci show both signals; 7 fall in de novo families, led by NBPF (60 independent three-haplotype pairs) and IGHV-like: the known copy-number-variable families, about 7 of 446. Concede: per-copy claims in NBPF / IGH-type families are not exact on a non-Jim sample. Not supported: the sample is untrustworthy in general. Caveats: testis vs fibroblast (testis-only loci untested), reference copies absent in OR6737 untestable from RNA. `PREREG_crossind_missing_copies_2026-11-07.md`. **Update r1582 (2026-11-08):** copy_phasing (Strainy phasing + IsoCon test + allele-slot certificate; arm-A products of r1483, lookup only) certifies extra haplotypes at 5/7 testable strong loci in OR6737 and 0/7 in Jim (per copy 10/19 vs background 0.052): PASS as registered. Same reads chose and certify the loci (method corroboration, not independent data); IGHV-like has a V(D)J/SHM explanation; survivors NBPF, NACA-like, INTS4-like/CCT6A. `docs/PREREG_crossind_copyphasing_2026-11-08.md`.

Update 2026-11-08 (r1583/1584), on "in a non-T2T genome, can we see the over-collapsed tandem copies?": partly. copy_phasing's allele-slot certificate (a collapse = up to 4 haplotypes in 2 slots) on the A119b GRCh38 panel passes the blind bars as registered (10/13 missing vs 7/30 single-origin null) but a labelled check shows only 5/13 certificates are made of the missing gene's reads (collapsed 3/7); the rest are neighbours' haplotypes in big NPIP/GOLGA windows. It catches collapses on a heterozygous survivor (GOLGA8DP, GOLGA6L4); r1538's S/H pile catches the pure second haplotype on a homozygous survivor (GOLGA6L9), which the certificate misses (Theorem A free slot). Combined and held out on HG002 Kinnex: 2/6 missing, 0/7 null (FAIL bar 1, depth-limited). Concede: collapses of identical copies, or onto a homozygous survivor with low depth, need DNA or a better assembly. `PREREG_collapse_copyphasing_2026-11-08.md`, `PREREG_collapse_combined_2026-11-08.md`.

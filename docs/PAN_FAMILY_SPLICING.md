# Family copies across six apes: copy ages and splicing by lineage

## Current state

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

(2026-12-09) Rows 2260, 2261, 2263, 2264 (`PREREG_graph_folding`, `PREREG_junction_by_position`, `PREREG_near_ends`, `PREREG_graph_objection`, all 2026-12-09; advisor: "the graph loses information"). With its paths a family graph spells back every input sequence (27 graphs) and keeps >= 0.992 of aligned pairs. Read by nodes it does lose: a copy passes one graph base more than once at 0.01-0.60 of its bases, and a junction held as a pair of nodes is then merged or lost. Two opt-in rules hold junctions by position on the copy's own path: `graph_compare.py --by-position` and `--near-ends` (an intron end = the exon's end base or the next base inward), and `PAN_JUNCTIONS=position | near` for `gene_graph.py`'s junction table. Headline figures, old and new: **splicing follows the lineage (row 2087, seven families): 0.639 with node pairs (424 / 240), 0.622 by position (407 / 247), 0.644 with near ends (419 / 232)**; **copies of a family splice alike (row 2249, four families): 0.821 node, 0.822 by position, 0.820 near ends; on sixteen unseen families 0.823 / 0.826 / 0.824**. On those sixteen the node rule shows 5,415 of the copies' 8,969 own junctions; silent copies against hidden models: precision 0.757 / 0.741 / 0.742, recall 0.437 / 0.448 / 0.457. Stated limits: of the junction pairs the graph joins beyond direct alignment, 0.598 of a sample are the same site by local alignment on the eleven seen graphs (bar 0.90 fails); JMJD7-PLA2G4B must be built on the 57 copies of its unit (the 358-member graph collapses onto 109 one-base nodes because 301 listed members belong to another family). Node pairs remain the default. Row 2265 (`PREREG_near_direct_2026-12-09.md`, 20 more unseen families): `--near-direct` (two bases per end, nothing joined through a third copy) holds its five bars, but its additions beyond direct alignment are the same site only in repeat-built families (DAZ); on the eleven first graphs 0.294. **Recommended rule: by position** (own junctions 4,000 v 2,989; silent-copy recall 0.477 v 0.453 at precision 0.734 v 0.734 on that panel); the two-base rules stay opt-in.

**DEFAULT 2026-12-09 (user):** junctions are held by position. `graph_compare.py` (g2g, g2s, stage, so the opt-in `graphcmp` stage too) and the `junctions.tsv` of `gene_graph.py` use it without a flag; `--node-pairs` / `PAN_JUNCTIONS=node` give the node rule back, the node table is still written as `junctions.node.tsv`. `--near-ends` / `PAN_JUNCTIONS=near` stay opt-in; `--near-direct` is removed (no better than `--near-ends`). `gene_graph.py`'s summary has a new last column `folded` (share of the loci's bases on a node the same locus passes more than once). Checked: both self-tests; on AMY, DAZ, POTE, GAGE the default equals the stored `--by-position` output and `--node-pairs` / `--near-ends` their stored outputs byte for byte; `folded` equals `graph_information.py` on five families. Consequence: `family_splicing.py` now reads the position table, so row 2087's lineage figure is 0.622 by default (0.639 with `PAN_JUNCTIONS=node`).

(2026-12-05) GOAL OF 2026-12-04 CLOSED BY THE USER'S READING (question dialog, 2026-12-05). Criterion 1: reach 908 of 991 (0.916) on 42 unseen families (with the floor of row 2160; 902 before). Criterion 2: met by not counting; the copy count holds members and rows confirmed by name, the 1,632 candidates stay in the table, flagged, outside the count, and are stated as UNVERIFIED (five evidence lines closed: rows 2146, 2151, 2152, 2158, 2161). Criterion 3: met on Yoo's table VIII.38 (97 of 104 matched, 22 of 135 extra), which the rules were designed on; the independent X / Y copy counts of Makova 2024 fail the bars (0.795 not below, 0.688 close, Spearman 0.794 with the floor of row 2160) and are a STATED LIMIT (causes: no annotated ape member, large tandem arrays). Criterion 4: all member transcripts in every graph; recent expansions 1.02 to 1.47, CGB (1.59) and GOLGA2P (1.68) named exceptions. Say it this way; never 'validated against independent counts'.

(2026-12-05) Row 2161 (`PREREG_reciprocal_place_2026-12-05.md`): a row's own sequence aligned to another genome, passing when its best place is a counted family row. Not a measure: members pass at 0.845 (bar 0.90) and flagged partners at 0.812 (bar 0.20 at most). Nothing is read from the candidates; they stay listed, not counted.

(2026-12-05) Row 2160 (`PREREG_short_queries_2026-12-05.md`): the copy table dropped every alignment under 1,000 columns, so a gene shorter than that never got a row in another genome. Floor is now min(1,000, 0.8 x query length): CXorf51 rows in the apes equal the published counts in 5 of 5 cells, reach of H3C 0 -> 3 of 4 and VCY 2 -> 13 of 14, longer families unchanged. Counting candidates at identity >= 0.95 on the X: 114 of 138 cells not below the published count (plain 109), close 103 both ways; bars fail, not adopted.

(2026-12-05) DEFAULT (user): `blocks_units.py famrows` now runs the form of row 2155 (`@clean@units@own@host@mutual`) without switches; `FAMILY@plain` gives the old behaviour. It prints, per genome, the copy count and the count of copies with a protein-coding gene (also `counts` in claims.json). Candidates stay listed, not counted; partners stay flagged; CGB and GOLGA2P are named exceptions to the size bar. Correction of the same day: the job scripts of rows 2153, 2155 and 2157 dropped the backslashes of the name expressions, so confirmed whole rows were not counted; reruns in the prereg docs (reach, joins, transcripts unchanged; Makova counts C1 0.767, C2 0.670, C3 0.787, all fail).

(2026-12-05) Row 2158 (`PREREG_coding_count_2026-12-05.md`) and the Y copy-by-copy look (in `PREREG_makova_counts_2026-12-05.md`): published Y copy places lifted to our sequences: 224 of 241 on a counted row; 99 of the 117 counted Y rows without a published copy are annotated pseudogenes. Counting only rows with a protein-coding gene, judged on the X: close in 106 of 138 cells (0.768), not below in 95 of 138, Spearman 0.798: all three just fail. What remains is missing copies (SPANX, GAGE arrays; BPY2, CXorf51 without a named member in the other apes), not surplus ones.

(2026-12-05) Row 2157 (`PREREG_makova_counts_2026-12-05.md`): counted rows of 31 X and Y families (form of row 2155) against the published copy counts of Makova et al. 2024 (tables S36 / S37), a truth never compared before. Fails: our count not below the published one in 128 of 176 cells (0.727), close in 119 of 176 (0.676), Spearman 0.800. 13 families agree in every species. Short where the other apes have no named member (BPY2: the two published copies per African ape are candidate rows), in arrays (SPANX, GAGE) and by reach (VCY); over by pseudogene copies (CDY, RBMY). Counting candidates too does not repair it (0.837 / 0.652): candidate rows are a mix of true copies and other sequence.

(2026-12-05) Row 2156 (`PREREG_yoo_copies_2026-12-05.md`): the 49 tables of row 2155 against Yoo's per-copy gene sheets 35 and 40. Both claims fail on a thin base (31 of 38 Yoo ape rows on a counted row, all 38 on a row of some kind; 57 of 89 counted rows without a Yoo row): the sheets list a subset of copies and are not a per-copy truth for families. Table VIII.38 stays the only one. Same doc: H3C and FAM197Y have reach zero because their members are human-only (reach 0.958 without them); UGT1A is one shared-exon locus per genome; CGB unresolved.

(2026-12-05) Row 2155 (`PREREG_like_copy_2026-12-05.md`): member definition by a like copy, opt-in `@mutual` (a member is a seed, or its gene span and another member's cover half of each other in the same direction). Form `@clean@units@own@host@mutual` on 42 unseen families: reach 902 of 991, one row of 3,539 with two members, all 2,701 member transcripts in the graphs, 27 members left out, 66 of 1,057 members set aside; graph within 1.5 x the longest row in both strict recent expansions (MAGED4, TMEM185) and five mostly recent ones. Yoo (design data): 97 of 104, extras 22 of 135. Limits: two strict recent expansions; reach zero in H3C and FAM197Y. Not the default.

(2026-12-05) Row 2153 (`PREREG_member_support_2026-12-05.md`; user rulings of 2026-12-05: host gene models are not copies, candidates listed-not-counted is acceptable, all families in scope with a member definition resting on literature or similarity / coverage). Form `@clean@units@own@host@support` on 35 unseen families: reach 0.909, no row with two members, hosts 0.048 hold; transcripts fail in one graph (APOBEC3 76 of 77); size bar 4 of 6 new recent expansions (CGB 1.99, FAM41 1.54). `@support` (seed, family name, or mutual half cover of transcripts) sets aside 0.27 of listed members and removes six copies Yoo lists: not a sensible member definition in this form, not adopted. `@host` behaves. Yoo extras examined: 4 of 29 were a scorer defect (blank gene cells), 25 of 139 with `@blank`.

(2026-12-05) Row 2152 (`PREREG_cat_names_2026-12-05.md`, `cat_names.py`): CAT gene names (`dl/cat.bed`, five non-human genomes) on the rows of seventeen tables. Both claims FAIL: member rows where CAT speaks are called family 148 of 260 (0.569); candidates resolved 92 of 1,886 (4 family, 88 other). CAT confirms the clean families fully (SMN, CTAG, C4, F8A, H2AB, DMRTC1, RHOXF2) and not the ones with candidates (GOLGA2P, PKD1P, FRG1, NOMO), where it names annotated members differently too. Four evidence lines for candidates are closed (query identity, best gene, CAT exons, CAT names).

(2026-12-05) Row 2151 (`PREREG_cat_support_2026-12-05.md`, `cat_support.py`): the CAT annotations of the five non-human genomes (exon lines, no names) as independent evidence for candidate rows. FAILS as a measure: only 222 of 501 member rows carry a CAT exon (none in REXO1L, XKRY). Where CAT does speak, candidates are supported as often as members (70 of 157 against 102 of 233), so the candidate rule probably undercounts copies there. Do not re-offer CAT exon lines as evidence; a CAT file with gene names would be a different test.

(2026-12-05) Row 2150 (`PREREG_host_models_2026-12-05.md`; opt-in `famrows FAMILY@clean@units@own@host`): a member that the other genomes' rows touch but do not reach is a host gene model (no own row, not in the graph member set). On five new recent expansions (F8A, H2AB, DMRTC1, XKRY, RHOXF2) all four claims hold (graphs 1.02-1.27 x longest row, 124 of 124 transcripts, reach 0.901), but the switch flagged nothing there, so it is untested; the size bar now holds on 9 of 11 unseen strict recent expansions without it. Whether a host gene model is a copy remains the user's decision.

(2026-12-05) Row 2147 (`PREREG_candidate_rows_2026-12-05.md`; `famrows FAMILY@clean@units@own SECOND NAME_REGEX`): a whole row without a member is counted only with a family-named gene on it, otherwise listed as `candidate` (not counted, not in the graph). Twelve new families: reach 0.933, no row with two members, all member transcripts in the graphs. Size bar on five strict recent expansions FAILS (3 of 5; GOLGA2P 2.48, ARHGAP11 1.59, both with mixed member lists). Yoo with human seeds: 95 of 101 matched, extra rows 29 of 139 (0.209, bar 0.20 fails). 1,856 candidates (1,669 REXO1L), 120 with a transcript, unchecked. Not the default. Two repairs tried on seen families and dropped before registration (same doc): a host-gene-model flag (flags 807 of 2,362 members) and a best-gene-of-the-other-genomes test for candidates (calls only 198 of 273 member rows family). Do not re-offer either in this form.

(2026-12-05) Rows 2132, 2134, 2146 (`PREREG_unit_queries`, `PREREG_own_places`, `PREREG_shown_by_sequence`, all 2026-12-05; `famrows FAMILY@clean@units@own`, `famgraph`): three panels of new families (7, 10, 11). Final table: a genome's own members keep their annotated spans as rows, other queries add rows beside them; gene models over several copies get no row. Row 2146 on eleven unseen families: reach 355 of 391, rows with two members 0 of 773, rows without a member set aside or shown 342 of 342 (names only 0.719; the sequence test is weak), member transcripts in the graph 989 of 989, the one strict recent expansion (NOTCH2NL) 1.43. Not the default; `@clean`, `@units`, `@own` are switches.
(2026-12-05) Row 2130 (`PREREG_graph_from_rows_2026-12-04.md`, `blocks_units.py famgraph`): one graph per family from the counted rows of row 2124's tables. Member transcripts as paths: CTAGE 264 of 264, FAM90A 214 of 214, ANKRD20A 109 of 110, SPDYE 277 of 283 (bar 0.99 in every family fails on SPDYE). Graph against the longest row: FAM90A 1.01, CTAGE 1.29, SPDYE 2.65, ANKRD20A 3.41 (bar 1.5 for recent expansions fails).
(2026-12-04) Row 2124 (`PREREG_clean_table_2026-12-04.md`, `famrows ... @clean@auto`, goal of 2026-12-04): fusion partners flagged, rows given a kind (member / partner / piece / whole / fragment; copy count = member + whole), Yoo scored. Unseen CTAGE, SPDYE, FAM90A, ANKRD20A: reach 498 of 515 holds; 250 of 301 rows without a member are set aside or confirmed (holds), but only 14 of 48 whole rows are confirmed by a family name (fails); 94 of 785 rows hold two members (fails, FAM90A: one 27 kb gene model over several units). Yoo: 99 of 101 gene rows found; 142 of 248 counted rows have no Yoo row (128 from JMJD7-PLA2G4B's 358-member list). Spacing rule (`@auto`) not adopted.
(2026-12-04) DEFAULT of the copy table (`blocks_units.py famrows`), user decision, reach first: rows are kept by the rule of row 2121 (a longer candidate takes the place of the one row it overlaps); `@nogrow` gives the rule of row 2114. Price: joined rows in tight tandem units (USP17L, CT47A), weaker age per row. Sixteen families: 1,778 of 1,855 members reached (old rule 1,712).
(2026-12-04) Row 2122 (`PREREG_keep_cap_2026-12-04.md`): two bounded forms of the longer-row rule (cap at 1.5 x the query's span; two-pass against the old rule's rows) on GAGE, USP17L, PMS2. Neither holds all three claims, so `@grow` stays the reach rule (user ranks reach first). Every growing rule joins USP17L's tandem units (0 to about 120 of 860 rows). Sixteen families: members reached old 1,712, grow 1,778, cap 1,777, two-pass 1,762 of 1,855.
(2026-12-04) Row 2121 (`PREREG_keep_longer_2026-12-04.md`, `famrows ... @grow`): a candidate longer than the one kept row it overlaps takes its place. All three claims hold (unseen ANKRD36 + PRAMEF 358 of 365 members reached, 16 of 400 rows with two members; NBPF + NUTM2 140 to 166 of 180) and reach passes 0.90 in all thirteen families, but CT47A's tandem copies get joined (14 of 32 rows) and age per row falls in NPIP (0.85 to 0.60). Not the default. Row 2118 addenda: the bonobo NPIP no-gene rows are pieces of the arrays; the 30 touching no exon are partial copies (1 holds a whole transcript).
(2026-12-04) Row 2118 (`PREREG_core_order_2026-12-04.md`, `famrows ... @corelong`): core exons with candidates kept in the plain order. Repairs NPIP (132 of 152 members, as plain; other-gene rows 143 to 90; all 14 human no-gene rows are NPIP genes in GENCODE) and is nowhere worse than plain on eleven families, but the registered bars fail on the unseen NBPF + NUTM2 (reach 0.800 under every rule about alike) and on the NPIP count. Not the default.
(2026-12-04) Row 2116 (`PREREG_core_exons_2026-12-04.md`, `famrows ... @core`): keeping rows on the exons a member shares with its subfamily does not remove the surplus rows on two unseen families (POTE + RGPD: 281 against 274 rows without a member; 2 of 131 other-gene rows named). The foreign sequence is in the member list: row 2082's rule counts 16 actin genes as POTE and RANBP2 as RGPD. Not adopted; opt-in switch.
(2026-12-04) Row 2115 (`PREREG_surplus_rows_2026-12-04.md`): the rows of row 2114 without a member (707 of 1,440) are mostly not family copies. Only 82 of 307 rows on another gene carry the family name and 37 of 77 human no-gene rows are a GENCODE gene of the family (both claims fail): gene-span queries carry neighbouring duplicated sequence and the foreign half of fusion members (PKD1, USP32). Clean in CT47A, XAGE, SPATA31.
(2026-12-04) Row 2114 (`PREREG_member_rows_2026-12-04.md`, `blocks_units.py famrows`): the copy table with every annotated member of the six genomes as query. On four families not aligned before (GOLGA8, GOLGA6L, CT47A, XAGE) all four claims hold: 440 of 470 members lie in a row built without their own genome, 34 of 975 rows hold two separate members, human unannotated rows are GENCODE genes (36 of 40; gorilla 1 of 18), age per row AUC 0.708. NPIP 132 of 152, SPATA31 71 of 73, TBC1D3 84 of 89 (description). Rows outnumber members two to one; the surplus is unchecked.
(2026-12-04) Rows 2112, 2113 (`PREREG_tbc1d3_rows_2026-12-04.md`, `PREREG_median_query_2026-12-04.md`): the copy table
with one own-copy query. Longest frame picks a fusion gene (USP6); the median member works for TBC1D3 but one query
finds only its subfamily in NPIP / SPATA31 (97 of 225). Age per row from nearest-row identity: AUC 0.88-0.94.

(2026-12-04) Row 2110 (`PREREG_unit_rows_2026-12-04.md`): the copy x gene table of a unit with rows built from the
genome (`blocks_units.py unitrows`, `r2110_unit_rows/rows_*/rows.tsv`) matches 100 of 104 gene rows of Yoo Table
VIII.38 and holds the unannotated copies; fragments under half a gene and age per row are open.

(2026-12-04) Row 2108 (`PREREG_annotation_units_2026-12-04.md`): units called on ANNOTATED members return the
published units and nothing else (12 of 12, 0 of 450); unit graphs with per-copy tables for MAPKBP1 + SPTBN5 +
JMJD7-PLA2G4B and LRPAP1 + DOK7 + HGFAC (`r2108_annotation_units/unit_*/units.tsv`). The user keeps the unit graph
and its table (2026-12-04).

(2026-12-04) Row 2107 (`PREREG_blocks_units_2026-12-04.md`): four ways to couple duplicated blocks with the
all-against-all and the graphs; only the per-unit graph with its per-copy table helps (`blocks_units.py unit`,
`r2107_blocks_units/unit_graph/units.tsv`); block labels, the unit caller and block identity as age fail their bars.

(2026-12-04) Row 2103 (the family graph aligned back to the genome against single sequences,
`PREREG_graph_places_2026-12-04.md`) was run and is documented below ("Row 2103"): the graph finds no member that single sequences miss. Open: the
candidate places on no annotated exon are unchecked.

(2026-12-03) PARKED by the user after rows 2082 and 2087. A panel result, not a genome-wide one. Scripts, both
pre-registrations and this file are uncommitted.

**Question.** For the known multi-copy families: when did each copy arise on the ape tree, does it have a transcript,
and does a copy splice like its counterpart in another species (its lineage) or like the other copies of that species?
This is the pan-transcriptome reading of the family work: the same families, copy by copy, in six apes, on one
variation graph per family. The graph is a coordinate system; no read is aligned to it.

**Data.** Human A119b (CHM13), gorilla OR6737, chimpanzee, bonobo, Sumatran and Bornean orangutan; testis, one
individual each (human has 8-20 x the reads of the others). RefSeq annotations (human: the Liftoff projection).
Six uniform pipeline runs (assemble + families + o2, no SEDEF BED): workspace `r2087_pan_family_splicing/TAG/g.*`;
`evidence.gtf` = `g.o2.gtf` without the transcripts labelled `homology_only`.

## What was built (`bench/pan_graph/`, each with `--selftest`)
| script | does |
|---|---|
| `copy_age.py` | members of a family in six annotations BY SEQUENCE (ape copies are `LOC` genes: symbols find nothing); class of each copy from its nearest copy in its own and in every other species: `single`, `specific` (younger than every split), `shared` (older than the split from the species listed), `unresolved`; assembled transcripts per copy |
| `family_splicing.py` | one graph per family (`gene_graph.build`): every copy's locus a path, its evidence transcripts paths on it, a junction = a graph edge; junction similarity of two copies over the junctions whose site both have |
| `lineage_junctions.py` | lineages by reciprocal nearest copies; the junctions a lineage uses in >= 2 species where another spliced copy of the same species has the site unused, with intron coordinates |
| `graph_places.py` | row 2103: a family's members searched in a genome three ways (member isoforms, member loci one at a time, the family graph with GraphAligner), scored against the annotation with one species hidden; lists called places on no annotated exon |

## Results
**Row 2082, copy ages** (`docs/PREREG_copy_age_2026-12-03.md`; 11 families + 6 single-copy controls).
- First run FAILED the control gate (4 of 6): one multiple alignment of the longest transcripts mixes isoforms.
  Amendment 1 (pairwise distance): controls 5 of 6 follow the species tree, the four known gorilla expansions are
  `specific` in gorilla (4 of 4).
- Human copies `specific`: TBC1D3 9 of 12, NPIP 24 of 27, GOLGA8 28 of 33 (the last two against my prediction).
  Unresolved 15% of 1,223 multi-copy members.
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
Question: can the graph find family members a single sequence does not (a walk may switch between copies), so that
unannotated members could be found with it? Test: for each species in turn its annotated members are hidden, and the
members of the other five are the queries (isoforms; loci) or the graph. A gene is found when one alignment record
covers half of its exon bases.

| arm | hidden members found (295) | precision (genes) | control orthologs found (36) |
|---|---|---|---|
| I, member isoforms, spliced (row 2038's route) | 280 | 0.698 | 36 |
| L, member loci one at a time | 289 | 0.666 | 36 |
| G, family graph, GraphAligner on the regions a locus touches | 262 | 0.695 | 27 |

- Gate: G is below the 30 controls registered (it loses FOXP2 in 5 species, CFTR in 2, BRCA2 and MLH1 in 1 each):
  GraphAligner returns a long locus as several records. The two recall claims are therefore about this route.
- C2 FAILS (graph against loci -0.092 of the hidden members, bar +0.05), C3 holds (precision +0.029), C4 FAILS
  (graph 18 members behind the isoforms). Found by the graph and by neither other arm: 0. Found by the graph and
  not by loci: 1; the reverse: 28 (TBC1D3 14, SPATA31 5, SPTBN5 4, MAPKBP1 3, LRPAP1 2).
- Loci find more than isoforms (against my prediction): 8 of 14 gorilla LRPAP1 copies are missed by the isoforms.
- Hiding one member only (the same species' other copies stay): isoforms 287, loci 292 of 295.
- Outsider genes (I 121, L 145, G 115) are mostly relatives by description that failed row 2082's member rule
  (X antigen family member 3-like and 5-like, ubiquitin carboxyl-terminal hydrolase 6-like, USP32, CT47C1, TBC1
  domain family member 29); L and G add neighbours inside the duplicated segment (FAM106C-like, SRP68-like,
  HEATR6-like, EHD4). The precisions are lower bounds.
- With every member as query (the use case), called places on no annotated exon: isoforms 82 (27 with an assembled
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

## What may and may not be said
- Row 2103: "on a seven-family panel a single member sequence finds 95-98% of another ape's annotated members, and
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

## Rerun
Workspace `r2087_pan_family_splicing`: `labels.sbatch TAG` (human 2 h 20, others 20-33 min), then `splicing.sbatch`
(copy ages 3 min, seven graphs 12 min), then
`lineage_junctions.py species.tsv age graphs TBC1D3,SPATA31 > graphs/lineage_junctions.tsv`.
A new family list: edit `families.tsv` (family, seed species, regex on symbol or description).
`graph_places.py` (row 2103): workspace `r2103_graph_places`, `sbatch run.sbatch`; the alignments are kept, so a
rerun rescoring takes 4 min (9 min from nothing). The sequence step needs the default environment's Python (pysam);
seqwish runs inside each fold's own folder.

## When resumed
0. Row 2103's candidates were checked (`bench/pan_graph/candidate_check.py`, `out/candidates.checked.tsv`; the
   pre-registration's follow-up): human 18 of 18 are in the second annotation; of 58 ape places in neither
   annotation 2 are close, expressed, family-spliced copies (bonobo MAPKBP1 `NC_073262.2:15313562-15329908`,
   bonobo TBC1D3 `NC_073268.2:26755362-26762145`). Left: these two in IGV, and the 13 silent close copies. Do not re-offer the graph-to-genome
   alignment itself without another aligner or older families.
1. Two examples in IGV with the reads of two species each (visualization-workflow).
2. The four big families (NPIP, GOLGA8, GOLGA6L, JMJD7-PLA2G4B): the pairwise step of the graph is quadratic.
3. Gene conversion check and a real reconciliation before a branch is quoted for a copy; copies the annotation
   lacks (seeds aligned to the genomes).

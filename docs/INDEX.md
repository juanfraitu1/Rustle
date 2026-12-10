# docs/ index — every document, one line each (generated 2026-12-11)

Regenerate with `python3 tools/docs_index.py > docs/INDEX.md` after adding or archiving a document. Archived files keep their names; only the directory changed, so grepping a filename still finds it. Verdicts of archived studies are in the register rows that cite them; pre-registrations are kept verbatim (the commit that introduced each one is the proof it preceded the result).

## Living documents (28, undated, maintained in place)

| file | title | last commit | cited by |
|---|---|---|---|
| [`DATA.md`](DATA.md) | Datasets — what they are, where they came from, how to rebuild them | 2026-12-08 | register ×1, memory ×2 |
| [`DIFFERENTIAL_USAGE.md`](DIFFERENTIAL_USAGE.md) | Differential isoform usage with Rustle: what there is and how to run it | 2026-12-11 | register ×1, memory ×1 |
| [`ENV_SWITCHES.md`](ENV_SWITCHES.md) | RUSTLE_* names the Rust source reads | 2026-12-10 | memory ×1 |
| [`GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md`](GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md) | Graph-to-graph comparison and the family stage's false pairs: what was learned (2026-12-05) | 2026-12-05 | memory ×6 |
| [`HAPLOTYPES.md`](HAPLOTYPES.md) | Haplotypes per gene, and comparing samples on them | 2026-12-10 | memory ×2 |
| [`HAPLOTYPES_ON_FAMILY_GRAPHS.md`](HAPLOTYPES_ON_FAMILY_GRAPHS.md) | Haplotypes on the family variation graphs, and what they do for assignment and expression | 2026-12-10 | memory ×1 |
| [`LEDGER_GENERAL.md`](LEDGER_GENERAL.md) | Ledger: general (handoffs, pending lists, register drafts, overviews) | 2026-11-18 | memory ×1 |
| [`LEDGER_O1.md`](LEDGER_O1.md) | Ledger: O1 (family definition, assembler, locus units) | 2026-12-02 | register ×1, memory ×3 |
| [`LEDGER_O2.md`](LEDGER_O2.md) | Ledger: O2 (copy assignment of tied reads) | 2026-11-23 | register ×1, memory ×1 |
| [`LEDGER_O3.md`](LEDGER_O3.md) | Ledger: O3 (copies the reference lacks) | 2026-11-18 | — |
| [`METHOD_read_assignment.md`](METHOD_read_assignment.md) | Assigning reads to the copies of a multi-copy family: the method and what supports it | 2026-12-10 | memory ×3 |
| [`MODULE_STATUS.md`](MODULE_STATUS.md) | Module status — what is SHIPPED vs what was TRIED | 2026-12-10 | — |
| [`MULTICOPY_MODE.md`](MULTICOPY_MODE.md) | Multi-copy mode: assembling the copies of known gene families | 2026-12-07 | memory ×4 |
| [`MULTIMAPPER_SELECTION.md`](MULTIMAPPER_SELECTION.md) | Which multimappers Rustle uses, and on which score (consolidated 2026-12-07) | 2026-12-10 | register ×2, memory ×3 |
| [`NEGATIVE_RESULTS_REGISTER.md`](NEGATIVE_RESULTS_REGISTER.md) | REGISTER OF NEGATIVE RESULTS (full: archive/2026-11/NEGATIVE_RESULTS_REGISTER.md:1) | 2026-12-11 | memory ×8 |
| [`NESTING_FAMILY_SD_DUPLICON.md`](NESTING_FAMILY_SD_DUPLICON.md) | How gene families, segmental duplications and duplicons fit together (2026-12-05) | 2026-12-05 | register ×1, memory ×1 |
| [`O2_FAMILY_BENCHMARK.md`](O2_FAMILY_BENCHMARK.md) | O2: known gene families across tools, on planted and real reads | 2026-11-24 | register ×1, memory ×2 |
| [`PAN_FAMILY_SPLICING.md`](PAN_FAMILY_SPLICING.md) | Family copies across six apes: copy ages and splicing by lineage | 2026-12-10 | memory ×3 |
| [`PARKED.md`](PARKED.md) | Parked items (to pick up later, on any cluster) | 2026-11-19 | memory ×2 |
| [`PERFORMANCE.md`](PERFORMANCE.md) | Pipeline performance: where the time goes and the switches that change it | 2026-12-08 | memory ×2 |
| [`PROTEIN_AND_RNA_FAMILIES.md`](PROTEIN_AND_RNA_FAMILIES.md) | Protein and RNA: the reading frame of a copy, a protein per transcript, and the two family rules compared | 2026-12-10 | memory ×3 |
| [`README.md`](README.md) | docs/ — what is where | 2026-12-10 | memory ×4 |
| [`REFERENCE.md`](REFERENCE.md) | REFERENCE — glossary, data locations, and a worked example | 2026-12-07 | memory ×1 |
| [`SCRIPT_INVENTORY.md`](SCRIPT_INVENTORY.md) | Script inventory (2026-11-02) | 2026-12-07 | — |
| [`THESIS_OBJECTIVES.md`](THESIS_OBJECTIVES.md) | Thesis objectives — the current three | 2026-12-10 | register ×1, memory ×3 |
| [`WALKTHROUGH.md`](WALKTHROUGH.md) | From reads to differential isoform usage: a walkthrough | 2026-12-11 | memory ×3 |
| [`copy_assignment_definition.md`](copy_assignment_definition.md) | Copy assignment (O2): definition, decision rule, abstention, certificate | 2026-11-18 | register ×1 |
| [`seeded_family_definition.md`](seeded_family_definition.md) | The seeded multi-copy family: definition, properties, certificate | 2026-11-08 | — |

## Open studies and current handoff (20)

| file | title | last commit | cited by |
|---|---|---|---|
| [`PREREG_counts_em_2026-12-10.md`](PREREG_counts_em_2026-12-10.md) | PREREG row 2325: an EM in place of the 1/k split of `utilities sample-counts` | 2026-12-10 | register ×1, memory ×1 |
| [`PREREG_phased_blocks_2026-12-10.md`](PREREG_phased_blocks_2026-12-10.md) | Phased variants, second form: every linked block, an editing flag, a third-group flag: pre-registration (row 2331) | 2026-12-10 | register ×1 |
| [`PREREG_phased_dense_2026-12-10.md`](PREREG_phased_dense_2026-12-10.md) | Phased variants, third form: FILTER `dense`: pre-registration (row 2332) | 2026-12-10 | register ×1 |
| [`PREREG_phased_foreign_2026-12-10.md`](PREREG_phased_foreign_2026-12-10.md) | Phased variants in a library that holds reads of another species: pre-registration (row 2335) | 2026-12-10 | register ×1 |
| [`PREREG_phased_variants_2026-12-10.md`](PREREG_phased_variants_2026-12-10.md) | Phased variants and transcripts per haplotype from the `haplotypes` stage: pre-registration (row 2330) | 2026-12-10 | register ×1 |
| [`PREREG_end_rescue_internal_priming_2026-12-09.md`](PREREG_end_rescue_internal_priming_2026-12-09.md) | Pre-registration: read-end rescue without internally primed ends (register 2262, 2026-12-09) | 2026-12-10 | register ×1, memory ×1 |
| [`PREREG_end_rules_sirv_2026-12-09.md`](PREREG_end_rules_sirv_2026-12-09.md) | Row 2255: read-end rules that spare chains from the sub-chain and retained-intron rules (2026-12-09) | 2026-12-10 | register ×2, memory ×1 |
| [`PREREG_frac_rescue_2026-12-09.md`](PREREG_frac_rescue_2026-12-09.md) | Row 2244: keep the fraction-dropped chains the chain score rates highly (2026-12-09) | 2026-12-10 | register ×1, memory ×1 |
| [`PREREG_one_read_cut025_2026-12-09.md`](PREREG_one_read_cut025_2026-12-09.md) | Pre-registration: one read as the minimum at one-read score >= 0.25 (register 2268, 2026-12-09) | 2026-12-10 | register ×1 |
| [`PREREG_haplotype_compare_2026-12-08.md`](PREREG_haplotype_compare_2026-12-08.md) | PREREG: comparison between samples on top of the haplotypes stage (2026-12-08, row 2214) | 2026-12-10 | register ×1, memory ×1 |
| [`PREREG_haplotype_followup_2026-12-08.md`](PREREG_haplotype_followup_2026-12-08.md) | PREREG row 2215: follow-up of the comparison between samples (2026-12-08) | 2026-12-10 | register ×1, memory ×1 |
| [`PREREG_haplotype_isoforms_2026-12-08.md`](PREREG_haplotype_isoforms_2026-12-08.md) | PREREG, step 0: haplotype-resolved isoforms at single-copy genes (2026-12-08, row 2212) | 2026-12-08 | register ×1, memory ×1 |
| [`PREREG_haplotype_phase_2026-12-08.md`](PREREG_haplotype_phase_2026-12-08.md) | PREREG: haplotypes per gene from linked sites across isoforms, isoform use and allele-specific junctions (2026-12-08, ro | 2026-12-08 | register ×1, memory ×1 |
| [`RANKED_TIERS_2026-12-04.md`](RANKED_TIERS_2026-12-04.md) | The ranked list and its three tiers: what Rustle reports beyond the strict set (2026-12-04) | 2026-12-10 | memory ×1 |
| [`UNSPLICED_MEMBERS_2026-11-30.md`](UNSPLICED_MEMBERS_2026-11-30.md) | Unspliced members of gene families (2026-11-30, register 2008, 2009, 2013) | 2026-12-02 | — |
| [`STEP0_read_types_2026-11-26.md`](STEP0_read_types_2026-11-26.md) | STEP 0: the pipeline on reads that are not FLNC (row 1973, 2026-11-26) | 2026-12-02 | register ×2, memory ×2 |
| [`PREREG_wtc11_compare_2026-11-21.md`](PREREG_wtc11_compare_2026-11-21.md) | Row 1862: a blind comparison on WTC11, then WTC11 as development data for new rules (pre-registered 2026-11-21) | 2026-11-21 | register ×1 |
| [`PREREG_assembly_compare_2026-11-20.md`](PREREG_assembly_compare_2026-11-20.md) | Row 1838: where do other assemblers find true chains that Rustle misses, primate against non-primate? (pre-registered 20 | 2026-11-20 | register ×1 |
| [`GOAL_multicopy_families_2026-11-19.md`](GOAL_multicopy_families_2026-11-19.md) | Goal: resolution-aware assembly of multi-copy gene families (set by the user 2026-11-19) | 2026-11-23 | register ×1, memory ×1 |
| [`STEP0_tool_match_2026-11-11.md`](STEP0_tool_match_2026-11-11.md) | Step 0, r1633: how far is the initial assembly from StringTie's and FLAIR's, and what would matching cost? (2026-11-11) | 2026-11-15 | register ×3 |

## `archive/2026-11/` — 10 closed documents

| file | title | last commit | cited by |
|---|---|---|---|
| [`copy_assignment_definition.md`](archive/2026-11/copy_assignment_definition.md) | Copy assignment (O2): definition, decision rule, abstention, certificate | 2026-11-18 | register ×1 |
| [`THESIS_OBJECTIVES.md`](archive/2026-11/THESIS_OBJECTIVES.md) | Thesis objectives — the current three | 2026-11-18 | register ×1, memory ×3 |
| [`NEGATIVE_RESULTS_REGISTER.md`](archive/2026-11/NEGATIVE_RESULTS_REGISTER.md) | REGISTER OF NEGATIVE RESULTS | 2026-11-18 | register ×1720, memory ×8 |
| [`LEDGER_O3.md`](archive/2026-11/LEDGER_O3.md) | Ledger: O3 (copies the reference lacks) | 2026-11-18 | — |
| [`LEDGER_O2.md`](archive/2026-11/LEDGER_O2.md) | Ledger: O2 (copy assignment of tied reads) | 2026-11-18 | register ×1, memory ×1 |
| [`LEDGER_O1.md`](archive/2026-11/LEDGER_O1.md) | Ledger: O1 (family definition, assembler, locus units) | 2026-11-18 | register ×1, memory ×3 |
| [`seeded_family_definition.md`](archive/2026-11/seeded_family_definition.md) | The seeded multi-copy family: definition, properties, certificate | 2026-11-01 | — |
| [`o1_ledger.md`](archive/2026-11/o1_ledger.md) | O1 LEDGER — what has and has not worked | 2026-11-01 | — |
| [`REFERENCE.md`](archive/2026-11/REFERENCE.md) | REFERENCE — glossary, data locations, and a worked example | 2026-11-01 | memory ×1 |
| [`O3_STATUS.md`](archive/2026-11/O3_STATUS.md) | O3 — reference-absent copies: the evidence, and what it does and does not support | 2026-11-01 | — |

## `archive/2026-10/` — 3 closed documents

| file | title | last commit | cited by |
|---|---|---|---|
| [`O3_CANDIDATES_CONTROL_A14_2026-10-03.md`](archive/2026-10/O3_CANDIDATES_CONTROL_A14_2026-10-03.md) | The no-deletion control of `o3_candidates` (Amendment 14): C1' FAILS (35/53), C2' HOLDS (0.54%) — the default flip 1f49d | 2026-10-07 | — |
| [`O3_CANDIDATES_ACCEPTANCE_A13_2026-10-03.md`](archive/2026-10/O3_CANDIDATES_ACCEPTANCE_A13_2026-10-03.md) | `o3_candidates` re-run on the 53-family held-out (Amendment 13 + 13b-13e): A13-1 PASSES, A13-2 PASSES, A13-3 PASSES — de | 2026-10-07 | — |
| [`O3_CANDIDATES_ACCEPTANCE_2026-10-02.md`](archive/2026-10/O3_CANDIDATES_ACCEPTANCE_2026-10-02.md) | `o3_candidates` on the 53-family held-out (Amendment 12): A12-1 FAILS, A12-2 FAILS, A12-3 PASSES — 2026-10-02 | 2026-10-07 | — |

## `archive/2026-09/` — 9 closed documents

| file | title | last commit | cited by |
|---|---|---|---|
| [`PREREG_soto_reconciliation_2026-09-29.md`](archive/2026-09/PREREG_soto_reconciliation_2026-09-29.md) | Pre-registration: reconciling our pipeline with Soto 2025 — which named choices close the gap (attribution) | 2026-10-07 | register ×1 |
| [`PREREG_soto_parcn_assembly_2026-09-29.md`](archive/2026-09/PREREG_soto_parcn_assembly_2026-09-29.md) | Pre-registration: exact assembly k-mer parCN for Soto 2025's SD98 genes, and their human-vs-ape calls | 2026-10-07 | register ×1 |
| [`PREREG_f1v2_readshare_2026-09-29.md`](archive/2026-09/PREREG_f1v2_readshare_2026-09-29.md) | Pre-registration: F1v2 (F1 + a read-share MINORITY condition on each bridge) held out on two HUMAN libraries | 2026-10-07 | register ×1 |
| [`SOTO_REPLICATION_STATUS_2026-09-28.md`](archive/2026-09/SOTO_REPLICATION_STATUS_2026-09-28.md) | Soto 2025 replication: status, gaps, and the "our families are different from theirs" evidence | 2026-10-26 | — |
| [`PREREG_f1_bridge_locus_2026-09-28.md`](archive/2026-09/PREREG_f1_bridge_locus_2026-09-28.md) | Pre-registration: F1 (bridge-aware regrouping) held out on two gorilla samples | 2026-10-07 | register ×1 |
| [`PREREG_tandem_copy_sim_2026-09-24.md`](archive/2026-09/PREREG_tandem_copy_sim_2026-09-24.md) | Pre-registration — tandem-copy simulations: what minimap2 and the pipeline do with near-identical adjacent copies | 2026-10-07 | — |
| [`PREREG_o3_rna_only_2026-09-23.md`](archive/2026-09/PREREG_o3_rna_only_2026-09-23.md) | Pre-registration — O3 as far as RNA can carry it: flag, characterise, screen, hand to DNA | 2026-10-07 | — |
| [`PREREG_assembly_precision_levers_2026-09-23.md`](archive/2026-09/PREREG_assembly_precision_levers_2026-09-23.md) | Pre-registration — two precision levers for `--assemble-only`, and whether they become the defaults | 2026-10-07 | — |
| [`PREREG_cov_shorter_adoption_2026-09-22.md`](archive/2026-09/PREREG_cov_shorter_adoption_2026-09-22.md) | Pre-registration — does the containment escape improve FAMILIES, not just admission? | 2026-10-07 | — |

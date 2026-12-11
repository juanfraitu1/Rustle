# docs/ — what is where

Consolidated 2026-12-11: the repository holds the living documents only. Each opens with a `## Current state` block.
Working notes (pre-registrations, step-0 notes, the per-objective ledgers, the archive, plans, result tables) are local
files outside the repository; their state on 2026-12-11 is at the git tags `notebook-2026-12-11`, `-11b`, `-11c`
(`git show notebook-2026-12-11:docs/NAME.md`). Register rows and code comments cite them by name.

## Start here

| document | what it is |
|---|---|
| [`WALKTHROUGH.md`](WALKTHROUGH.md) | **From the clone to differential isoform usage, step by step, with a bundled example and the comparison with other tools** |
| [`DIFFERENTIAL_USAGE.md`](DIFFERENTIAL_USAGE.md) | The usage tests: models, what was measured, limits |
| [`DATA.md`](DATA.md) | Datasets and products: what they are, where they came from, how to rebuild them |
| [`PERFORMANCE.md`](PERFORMANCE.md) | Where pipeline time goes and the speed switches |
| [`ENV_SWITCHES.md`](ENV_SWITCHES.md) | Every `RUSTLE_*` name the Rust source reads (generated; a test keeps it complete) |
| [`MODULE_STATUS.md`](MODULE_STATUS.md) | Which Rust modules exist and their state (checked by a test) |

## The assembler and its products

| document | what it is |
|---|---|
| [`RANKED_TIERS_2026-12-04.md`](RANKED_TIERS_2026-12-04.md) | What the pipeline reports beyond the main assembly: the ranked list and its tiers |
| [`MULTIMAPPER_SELECTION.md`](MULTIMAPPER_SELECTION.md) | Which multimapping reads the assembly uses, and on which score |
| [`HAPLOTYPES.md`](HAPLOTYPES.md) | Haplotypes per gene, phased variants, usage by haplotype, comparing two samples |
| [`UNSPLICED_MEMBERS_2026-11-30.md`](UNSPLICED_MEMBERS_2026-11-30.md) | Intronless copies of spliced genes in the family tables |

## Multi-copy gene families (the thesis subject)

| document | what it is |
|---|---|
| [`THESIS_OBJECTIVES.md`](THESIS_OBJECTIVES.md) | The three objectives (define families, assign reads to copies, flag copies the reference lacks) and their status |
| [`seeded_family_definition.md`](seeded_family_definition.md) | The family definition |
| [`PROTEIN_AND_RNA_FAMILIES.md`](PROTEIN_AND_RNA_FAMILIES.md) | The two tiers: multi-copy family (RNA / DNA) and gene family (protein) |
| [`GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md`](GRAPH_COMPARISON_AND_FAMILY_FALSE_PAIRS.md) | Ways of building families compared, and the family stage's false pairs |
| [`NESTING_FAMILY_SD_DUPLICON.md`](NESTING_FAMILY_SD_DUPLICON.md) | How gene families, segmental duplications and duplicons fit together |
| [`MULTICOPY_MODE.md`](MULTICOPY_MODE.md) | Assembling the copies of known gene families |
| [`O2_FAMILY_BENCHMARK.md`](O2_FAMILY_BENCHMARK.md) | Known gene families across tools, on planted and real reads |
| [`copy_assignment_definition.md`](copy_assignment_definition.md) · [`METHOD_read_assignment.md`](METHOD_read_assignment.md) | Assigning tied reads to copies: definition and method |
| [`PAN_FAMILY_SPLICING.md`](PAN_FAMILY_SPLICING.md) | Family copies across six apes: copy ages and splicing by lineage |
| [`HAPLOTYPES_ON_FAMILY_GRAPHS.md`](HAPLOTYPES_ON_FAMILY_GRAPHS.md) | Haplotypes on the family variation graphs |

## The record

[`NEGATIVE_RESULTS_REGISTER.md`](NEGATIVE_RESULTS_REGISTER.md): every study, one row each, with its bars and its outcome, failed ones included.
Consult it before proposing anything.

Elsewhere: `../README.md` (overview and quick start), `../REPRODUCE.md` (commands behind reported numbers),
`../bench/README.md` (analysis scripts), `../figures/README.md` (figure tables).

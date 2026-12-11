# Rustle

Rust tools for **multi-copy gene families in long-read RNA (IsoSeq/HiFi)**: define the families from the
reads and the genome, assign ambiguous reads to copies, and flag copies the reference does not contain.
Substrate: gorilla (mGorGor1) and human (CHM13) IsoSeq. This is a thesis codebase; the scientific record is
kept next to the code and is pre-registered.

## Quick start

**New here, or after differential isoform usage? `docs/WALKTHROUGH.md` goes from the clone to the usage tables step by
step, with a bundled example that runs in one to three minutes (`test_data/usage_example/run.sh`), and shows how to put another
tool's transcripts through the same counting and tests.**

Every command below was run on 2026-12-10 from a fresh clone in a clean environment (Linux x86-64).

```bash
git clone https://github.com/juanfraitu1/Rustle && cd Rustle
# pixi (https://pixi.sh) is the only thing to install first: the `full` environment of pixi.toml / pixi.lock holds the Rust
# toolchain, a C compiler, minimap2 2.30, samtools and python3 with pysam, each at a pinned version; Cargo.lock pins the crates
pixi install -e full && pixi shell -e full
cargo build --release                      # about 4 min on 72 cores, binaries in target/release/
pixi run -e full build-minimap2-gate       # optional: the gene-family stage is about 5x slower without it
tools/rustle_pipeline.sh --help

# a 15-second check on the bundled reads: three transcripts in run/test/s.final.gtf
tools/rustle_pipeline.sh all --bam test_data/synthetic_family/reads_sorted.bam --fasta test_data/synthetic_family/ref.fa --out run/test/s

# your reads -> run/s1.bam (first `samtools faidx genome.fa`); --reads-type is one of flnc, ccs, ont-cdna, ont-drna
tools/rustle_pipeline.sh map --reads s1.fastq.gz --reads-type ont-cdna --fasta genome.fa --out run/s1
# one sample: the transcripts are run/one/s1.final.gtf
tools/rustle_pipeline.sh all --bam run/s1.bam --fasta genome.fa --out run/one/s1 --threads 72
# several samples: one pooled assembly (run/all/x.final.gtf) and the reads per transcript and sample (run/all/x.counts.tsv)
tools/rustle_pipeline.sh all --bam run/s1.bam,run/s2.bam --samples S1,S2 --fasta genome.fa --out run/all/x --threads 72
# isoform and junction usage between conditions (design.tsv: sample, condition, bam; see docs/WALKTHROUGH.md)
tools/diff_usage.py run/all/x design.tsv run/all/usage --threads 72
```

On a 72-core node with the human genome (CHM13): mapping 500,000 nanopore cDNA reads took 7 min, the two-sample run on
two such libraries 10 min, a single-sample run on 400,000 direct-RNA reads 7.5 min. The first run on a genome writes a
minimap2 index beside the FASTA (12 GB for human); the multi-sample run writes a pooled copy of the BAMs.

The tool was developed and checked on PacBio reads. Nanopore cDNA and direct RNA run through every step; what was
measured on them (one cell line: more transcripts cut short than on PacBio, and only a third of the cDNA reads could be
oriented by their tail) is in row 1973 of `docs/NEGATIVE_RESULTS_REGISTER.md`. The counts table shares a read among the
transcripts it fits (`utilities sample-counts --split`); row 2325 says what was and was not shown for it.

## What it does

| stage | what | where |
|---|---|---|
| **family definition** | multi-copy gene families from the reads and the genome — de novo (reads only) and guided (annotation), with the goal of closing the gap between them | `docs/FAMILIES.md`, `mcl_families`, `gw_family_catalog` |
| **copy assignment** | each AS-tied multimapping read (a rival alignment within 10 AS of its best) to one of its very similar copies, or abstention: PSVs, junctions and divergence, never a 1/k split. A read minimap2 placed clearly is not O2's | `docs/copy_assignment_definition.md`, `copy_assign --families` |
| **missing copies** | expressed copies the reference does not contain (diverged or with rearranged exons): detect, characterise, screen, and hand copy number to DNA | `docs/archive/2026-11/O3_STATUS.md`, `docs/archive/2026-09/PREREG_o3_rna_only_2026-09-23.md`, `missing_copy_flag` |

In the thesis record these are objectives O1, O2 and O3; the ledger, register and pre-registrations use those
labels. `docs/FAMILIES.md` states them in full.

## Build, test, run

```bash
cargo build --release          # binaries in target/release/, where the driver looks (real numbers always come from --release);
                               # after `pixi run build` they are in ~/rustle_target/release: pass --bin ~/rustle_target/release to the driver
cargo test --release           # ~1,600 tests; fixtures are in tests/fixtures and src/testdata
cargo test --profile dev-opt   # the iteration loop: full suite in minutes (opt 2, no LTO; see AGENTS.md §4)
```

Run the whole pipeline on one sample (one run directory, every stage resumable; `--to`/`--from STAGE` stop or start part way):

```bash
tools/minimap2_gate/build.sh               # once: minimap2-gate (minimap2 2.30 + exon gate) into ~/.local/bin; without it families is ~5x slower
tools/rustle_pipeline.sh all --bam reads.bam --fasta genome.fa --out run/s1 --threads 72
```

Needs `minimap2` (2.30) on PATH (or `RUSTLE_MINIMAP2`); the driver checks before the first stage. The BAM must be indexed,
minimap2 `-ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes` (`docs/PIPELINE.md`), and the FASTA must carry a `.fai`. Two
sidecars are shared by every run when their directory takes files: `BAM.as_table.tsv` (else `--as-table PATH`) and
`FASTA.splice.I8G.mmi` (not for a FASTA under $HOME: there each run builds `PREFIX.splice.mmi` unless `RUSTLE_INDEX_DIR` names a shared directory). A119b (96 GB BAM, CHM13) runs in 22 min from scratch on 72 cores; `docs/PIPELINE.md`.

`docs/PIPELINE.md` (chapter 6) is the recipe book: every shipped number, the command that produces it, and the expected
output. `docs/PIPELINE.md` lists the BAMs, genomes and annotations those recipes read (large inputs live outside
the repository). `docs/MODULE_STATUS.md` says which modules are reachable at defaults, which are opt-in, and
which only a side binary uses (a test checks that the nine modules of `src/family.rs` are listed; the status column is kept by hand).

Main binaries (`src/`; five more are not pipeline stages: `copy_phasing`, `family_gfa`, `semisec`, `semifam`, `slimbam`): the pipeline stages — `copy_assign` (`--assemble-only --genome-wide`
streams a whole BAM into loci and isoforms; `--families` is the copy assignment; `--flag-missing-copies` the
pairwise missing-copy test), `mcl_families` (family definition; `--from-gtf` runs the de novo stage from an
assembled GTF in one command, with the copy table the assignment consumes), `gw_family_catalog` (the LEGACY copy
catalog, assigned only with the driver's `--legacy-catalog`), `candidate_copies` (the opt-in candidates stage: candidate
copies absent from the reference, from each family's reads), `missing_copy_flag` (missing copies from RNA), `as_table` (one pass over a BAM → each molecule's genome-wide best alignment score; the pipeline's assemble stage seeds loci with the tied secondaries it names, `--no-seed-secondaries` to opt out) — the `utilities` binary (11 subcommands: the converters `mcl-port`, `locus-bed`, `gff-to-gtf`, `parcn`, and `guide`, `sd-scan`, `candidate-augment`, `sample-counts`, `end-artifacts`, `window-depth`, `psv-discover`), plus the standalone comparator `family_score` and filter `readthrough_filter`.
`tools/rustle_pipeline.sh assemble|families|o2|candidates|catalog|assign|merged|flag|all` runs any stage, or all of them (`all` =
assemble, families, o2, flag since 2026-11-22: `o2` extends the assembly to the multi-copy families with the near-tied multimappers, labels every locus and writes a per-family report, docs/FAMILIES.md; the per-read `assign` stage is legacy and runs only when called by name); `merged` is the genome-wide entry point (assemble + families + assign on the families copy table, byte-identical, resumable — bench/MERGED_PIPELINE.md), with the shipped defaults (since 2026-09-29 these include bridge-aware regrouping,
`copy_assign --bridge-regroup f1v2`, and the containment escape `mcl_families --min-cov-shorter 0.70`; since 2026-10-02
`assign` reads the families' copy table, the legacy catalog only with `--legacy-catalog`, and `candidates` — O3 candidate
copies from each family's reads, `candidate_copies` — is OPT-IN, `--candidates`, because its pre-registered acceptance failed:
`docs/archive/2026-10/O3_CANDIDATES_ACCEPTANCE_2026-10-02.md`; the re-run acceptance passed on 2026-10-03, but its no-deletion control failed
and the default flip was reverted the same day, `docs/archive/2026-10/O3_CANDIDATES_CONTROL_A14_2026-10-03.md`; on a full BAM one batch of 50
families did not finish in a 10-minute call, spec §9b, R23; the driver runs every family in one call, only the binary's `--families` batches, so its peak memory exceeds that batch's 10.7 GB). `RUSTLE_BRIDGE_REGROUP=off RUSTLE_MIN_COV_SHORTER=0 ... --legacy-catalog` is
the earlier pipeline, byte for byte except `assign` on a catalog with cross-chromosome families (2026-10-02, `copy_assign
--help`, `--families`) — `docs/PIPELINE.md` (chapter 6) §5 and its driver section, `bench/ASSEMBLY_POLISH.md` addendum 3). `bench/` holds the
Python files behind the record's analysis commands, among them the library `lib.py`, the subcommand scripts `score.py`,
`sim.py` and `truth.py`, `guided_pipeline.py`, `mcl_port.py`, and the `layer_order/` and `soto/` chains
(`docs/PIPELINE.md` (chapter 7) lists each one, and maps every retired script name to its current command); `tools/` the pipeline
driver and the cleanup-audit script.

### Stages added in November 2026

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
| `shortexons` | `PREFIX.shortexons.gtf` (its tables are `PREFIX.shortexons.side.*` since 2026-12-07: `PREFIX.shortexons.reads.tsv` means the MAIN assembly was repaired; default reassembly after reads that skip an exon of <= 15 bp are rewritten through it; needs room for a second copy of the BAM while it runs) | 1746, 1753, 1754, 1757 |
| `oneread` (since 2026-11-20 also a last step of `all`; `RUSTLE_ONEREAD_TIER=0` = off) | side files, read by no other stage: `PREFIX.oneread.gtf` (one-read chains with every junction in another read and a clean reading frame) and `PREFIX.oneread.ranked.gtf` (every one-read chain the default lacks, scored; a ranking, not a filter), and `PREFIX.ranked.gtf` = one ranked list in three tiers (`list_tier`): the transcripts of `PREFIX.final.gtf`, the one-read chains, and since 2026-12-04 the multi-exon chains a rule removed, each with `dropped_by "RULE"`, read from the assembler's tables at no extra assembly (`RUSTLE_RANKED_TAIL=0` = two tiers; `docs/PIPELINE.md`). With `--partners A.bam,B.bam` (other libraries of the species): `PREFIX.oneread.promoted.gtf`, appended to `PREFIX.final.gtf` with `oneread_promoted "1"`. `RUSTLE_ONEREAD=1` also appends the strict tier; `RUSTLE_ONEREAD=0` keeps `final.gtf` free of one-read models. Costs a second assembly at a floor of one read (A119b: 27 min at 36 threads) | 1766, 1806, 1808 |
| `assemble --names ANNOT` / `names` | `PREFIX.named.gtf`, `PREFIX.final.named.gtf` (the same models with the annotation's gene and transcript names as attributes; independent of `--guide`) | none |
| `eqclasses` | `PREFIX.eq.classes.tsv`, `PREFIX.eq.loci.tsv` (sets of loci the alignment score does not separate; per locus the reads placed only there, the maximum with every tied read, an EM count between the two) | none |
| `famwise` | `PREFIX.famwise.families.tsv`, `.tx.tsv`, `.classes.tsv`, `.reads.tsv`, `.gtf` (transcripts joined across loci by tied molecules, each molecule counted once; per transcript a count range and a status; reporting only) | none |
| `bridge` | `PREFIX.bridge.copies.tsv` (gene-family table plus loci without a protein of their own, placed by a translated search; needs `proteins`) | 2297 |
| `psi` | `PREFIX.psi.tsv` (PSI of each intron among the introns sharing its donor or acceptor, with the range tied reads allow); after `exonmap` also `PREFIX.fam.psi.tsv` (the same junction across the copies of a family, with added rows for copies whose junction the stage's read floors dropped or that never use it, and the columns `silent`, `n_eligible`, `range_lo`, `range_hi`, `gap`) and `PREFIX.psi.introns.tsv` | none |
| `repeatloci` | `PREFIX.repeat_loci.tsv` | 1698, 1702 |
| `exonmap` | `PREFIX.fam.exonmap.columns.tsv` + one GFA per family | 1595 |
| `graphcmp` | `PREFIX.fam.graphcmp/` (per family a variation graph, copy-to-copy junction table, junctions carried to each copy) | 2249 |
| `relatives` | `PREFIX.fam.relatives.tsv` | 1676, 1737 |

Since 2026-12-09 two defaults of `assemble` differ from every earlier run (rows 2241-2244, user decisions):
the main assembly is seeded on every primary alignment plus every alignment within 3 `ms` of the read's best
(3 until the evening of 2026-12-09; the user widened it knowing row 2267)
(`--seed-ties strict`, `RUSTLE_SEED_TIE_GAP`; `--seed-ties all` = the rule before; `docs/MULTIMAPPER_SELECTION.md`
sections 8-9), and `PREFIX.final.gtf` also holds the chains the isoform-fraction rule dropped whose chain score is at least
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

Since 2026-11-16 the transcript lines of `PREFIX.final.gtf` also carry `orf_len` and `ptc` (`ptc "1"` = the longest ORF
stops more than 50 nt before the last junction; a tag, nothing is dropped; `RUSTLE_PTC=0` off; register 1766).

The header of `tools/rustle_pipeline.sh` has each stage's inputs and switches; `docs/LEDGER_O1.md` (update 2026-11-15)
has the verdicts. Several of these stages run Python scripts under `bench/` and `tools/` and need `python3` with pysam.

## The record

- Nine Markdown files in all: this page and `AGENTS.md`; `docs/WALKTHROUGH.md` (running the pipeline, differential usage);
  `docs/PIPELINE.md` (products, haplotypes, multimappers, performance, data, reproduce, scripts); `docs/FAMILIES.md` (the
  thesis subject); `docs/NEGATIVE_RESULTS_REGISTER.md`; and three that tests read (`docs/MODULE_STATUS.md`,
  `docs/ENV_SWITCHES.md`, `bench/FALSE_NEGATIVES.md`).
- `docs/NEGATIVE_RESULTS_REGISTER.md` — every study, one row each, with its bars and outcome; check it before proposing anything.
- The living documents in `docs/` carry the current state of each topic. Ledgers, pre-registrations and other working
  notes are not in the repository (see "Pruned material").

## Pruned material

Earlier documents, run outputs and retired scripts are not deleted: tracked files are at the git tags
`notebook-2026-09-19`, `notebook-2026-09-20`, `retired-modules-2026-09-20`, `notebook-2026-09-23`,
`notebook-2026-09-23b`, `notebook-2026-09-23c` and `notebook-2026-09-24` (`git checkout <tag> -- <path>`), and
everything moved out of the working tree sits in `~/Desktop/Rustle_attic/` with a manifest per wave.

Since 2026-12-11 the repository holds the living documents only. The pre-registrations, step-0 notes, dated studies,
archive, plans and old result dumps that the register rows and code comments cite by name are at the tags
`notebook-2026-12-11`, `-11b`, `-11c` and `-11d`: `git show notebook-2026-12-11:docs/PREREG_x.md`, or `git checkout notebook-2026-12-11 -- docs/archive`.

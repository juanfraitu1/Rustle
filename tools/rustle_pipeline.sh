#!/bin/bash
# rustle_pipeline.sh — the whole pipeline, one command per stage, shipped defaults (2026-09-23).
#
#   assemble  reads -> loci -> isoform GTF                              rustle copy-assign --assemble-only --genome-wide
#   families  gene families from the de novo loci (all-vs-all -> MCL)   rustle mcl-families --from-gtf --emit-units
#             = THE default de novo family definition (user decision 2026-09-25): one copy per member locus =
#             its representative transcript (PREFIX.fam.copies.tsv/.fa, the copy table copy assignment consumes)
#   candidates  reference-absent copies from each family's own reads    candidate_copies + rustle candidate-augment + minimap2
#             OPT-IN (ruling R14, 2026-10-02: its pre-registered acceptance, Amendment 12, FAILED —
#             docs/archive/2026-10/MISSING_CANDIDATES_ACCEPTANCE_2026-10-02.md; 2026-10-03: the re-run, Amendment 13, passed, but the no-deletion
#             control, Amendment 14, failed, so the default flip was reverted — docs/archive/2026-10/MISSING_CANDIDATES_CONTROL_A14_2026-10-03.md):
#             naming the stage runs it, `all` runs it only with --candidates.
#             (read net -> read clusters -> consensus -> flag/link/merge -> one exon-union contig per flagged
#             candidate, PREFIX.cand.*), then the augmentation (PREFIX.aug.fa = genome + the contigs, PREFIX.aug.copies.*
#             = the copy table + one row per candidate) and the patch realignment of the candidate families' reads to
#             PREFIX.aug.fa (PREFIX.aug.bam): a read whose best alignment is on a candidate contig is PLACED there by the
#             realignment (ruling R13). --delta D (0.00958), --cand-max-reads N (1000). Cost: PREFIX.aug.fa is a copy of
#             the whole genome, and the realignment indexes it on every run (about 400 s and 19 GB on a human genome).
#             The stage's own cost on a full BAM (spec §9b, R23): on the 23-GB gorilla fibroblast BAM one batch of 50 families
#             did not finish in a 10-minute call (nets phase 397-469 s: the whole-BAM sweep ~150 s, the attribution alignment
#             against the batch's 2.6 GB of net reads 213-250 s; peak RSS 10.7 GB at the stop). The driver runs EVERY family in
#             one call (no batching; the binary's `--families` batches): the attribution targets are then all families' nets, so
#             its peak memory exceeds that batch's 10.7 GB — an OOM risk on this machine.
#   catalog   LEGACY copy catalog (gw_family_catalog; kept, not the default definition)
#   assign    per-read copy assignment on the catalog (assign/abstain)  rustle copy-assign --families
#   all --to STAGE / --from STAGE   stop after / start at a stage (escape hatch; `--to families` answers "what do the loci
#             look like before reads are assigned": PREFIX.fam.copies.tsv + PREFIX.fam.loci.gff3). 2026-10-30.
#   merged    THE genome-wide entry point: assemble + families + assign on the FAMILIES copy table, one command,
#             byte-identical products, with the genome-wide levers ON by default (--skip-poa-diagnostic and
#             --region-threads, both cmp-proven byte-identical) and per-phase resume (a finished phase is never
#             redone; the families all-vs-all PAF replays from PREFIX.cache when the loci FASTA is unchanged).
#   assign    per-read copy assignment (assign/abstain) on the families'  rustle copy-assign --families
#             copy table PREFIX.fam.copies.*; with --candidates and flagged candidates, two runs (the candidate families
#             on PREFIX.aug.*, each assigned as a family that includes its candidate copies; the others on the originals)
#             concatenated into PREFIX.assign.*. copies assigns AS-tied molecules only (the gate is unchanged): a read the
#             realignment places uniquely on a candidate has no row (R13). Without --candidates the candidates stage's
#             products are not used. --legacy-catalog: on the legacy catalog PREFIX.cat.* instead (the stage as it ran
#             before 2026-10-02; refused together with --candidates)
#   flag      copies the reference does not contain, from RNA alone     rustle missing-copy-flag --scan-only / --from-scan
#             (+ optional DNA confirmation against --confirm genomes; with --candidates, + the `missing_candidate` column
#             naming the flagged candidate whose nearest locus is the row's)
#   all       assemble, families, copies, flag (register 1903: `copies` in place of the legacy `assign`, in every plan);
#             with --candidates the candidates stage before copies, with --legacy-catalog the catalog there
#   sd        the genome's segmental duplications and duplicons            rustle sd-scan (vendored sedef-rs)
#             once per genome, cached by the FASTA's md5 and sd-scan's version key in RUSTLE_SD_CACHE_DIR (default
#             PREFIX.cache in debug mode, else PREFIX.sd.d)/sd/<key>/genome.sd.*; PREFIX.sd.prefix names that prefix for `rustle mcl-families --emit-hierarchy
#             --sd-cache`. Needs --fasta and --out only; `all` does not run it. An entry is a hit only if its DONE lists
#             every file with its size (an empty DONE, as this stage wrote before 2026-10-14, is a miss); --no-cache scans
#             again, into the same entry. A genome over 200 MB with no soft-masking (< 1 MB lowercase in its first 100 MB)
#             is refused before a scan: sd-scan seeds every repeat then and runs out of memory (Soto's unmasked CHM13 v1.0
#             FASTA: killed at 250 GB, row 2523); soft-mask it (RepeatMasker / WindowMasker / RED), or
#             RUSTLE_SD_ALLOW_UNMASKED=1 scans it anyway. A cached entry is reused without the check.
#             Gates in docs/archive/2026-11/LEDGER_FAMILIES.md:4038 (PREREG_sedef_rs_layers_2026-10-13.md) (register 1278-1280): sd-scan's SD calls failed V1/V1b
#             (recall about 0.40 against SEDEF) and its duplicons failed V2 (held-out family score 0.5153 against
#             DupMasker), so `--sd-cache` is an opt-in, unvalidated alternative to `--hierarchy-sd` /
#             `--hierarchy-duplicons`; its SD layer uses every `ok` pair (no identity or length floor). Cost with
#             --threads 4: about 18 min and 10 GiB peak per human genome, about 55 min and 19 GiB for gorilla. The stage
#             sets no memory cap (bench/sedef/run_genome.sh runs it under `ulimit -v`, 23 GiB).
#   soto      Soto 2025's SD98 gene families on any annotated genome (no BAM)   soto (src/soto.rs):
#             SD98 regions -> SD98 genes + the curation rule ->
#             exon map-back (minimap2) -> per-pair famCN MAD families. Needs --fasta (with .fai), --gff ANNOT (CAT BED, GTF or
#             GFF3) and --out. Regions: RUSTLE_SOTO_SD98_BED (merged BED), else the genome's SEDEF table (RUSTLE_SEDEF_BED or
#             FASTA.sedef.bed; identity >= 0.98 in column RUSTLE_SOTO_IDENTITY_COL, default fracMatch: 21, or 22 in upstream
#             SEDEF's layout (tools/sedef/run_sedef.sh), told from the first row). Genes: RUSTLE_SOTO_GENESETS=
#             curate (default: every SD98 gene, eligible = coding / unprocessed minus the curation rule) or s1c (Soto's Table
#             S1C, human CHM13 v1.0 only). famCN: RUSTLE_SOTO_FAMCN (a table; RUSTLE_SOTO_FAMCN_COL picks the column) or
#             RUSTLE_SOTO_WSSD_DIR (WSSD bigBeds, read with RUSTLE_SOTO_BIGBEDTOBED, default bigBedToBed; values cached in debug mode in
#             PREFIX.soto.famcn.matrix); with neither, every pair is kept (sequence only). RUSTLE_SOTO_TRUTH=S1C scores the
#             families (PREFIX.soto.score.txt). RUSTLE_SOTO_X (default chrX) / RUSTLE_SOTO_SKIP (default chrY,chrM) name the
#             chromosomes Soto leaves out. Products PREFIX.soto.{sd98.bed,eligible.tsv,full.tsv,edges.tsv,famcn.tsv,
#             families.tsv,cover.tsv,log} (+ dropped.tsv with curate). Inputs of the human replication: bench/soto/fetch_inputs.sh;
#             recipe and expected numbers in docs/FAMILIES.md ("Soto replication in Rust").
#   expansions  full and partial genomic copies of named genes, from the genome alone (no BAM)   `rustle expansions`
#             (register 2506; Ren 2026 / Guitart 2024 / Ma 2026 copy search: gene body -> minimap2 asm20 -N 10000, hits
#             >= RUSTLE_EXPANSIONS_MIN_ID identity (default 0.90; 0.80 reaches older copies) and >= max(1 kb, 0.10 x gene)
#             merged into copies; each copy lists the gene's exons it carries: class self / full (>= 0.90 of the gene) /
#             partial / no_exon (not counted)). Needs --fasta (.fai), --gff ANNOT (GFF3 or GTF), --out and the gene names in
#             RUSTLE_EXPANSIONS_GENES (comma list, e.g. MAPKBP1,TBC1D3). Products PREFIX.expansions.{tsv,summary.tsv,paf}.
#             RUSTLE_EXPANSIONS_SEGMENTS=0 = before row 2515 (user 2026-12-19): a record under the identity floor is dropped
#             whole. Default: its stretches whose 1 kb windows all reach the floor count, and a copy that needs one must
#             carry >= 1/3 of the gene's exon bases (Ren 2026's one third).
#             RUSTLE_EXPANSIONS_P = minimap2 -p of the gene-body search (default 0.001 since row 2509, user 2026-12-19; 0.3 =
#             Ren 2026, misses small partial copies). Not the -p of read mapping.
#             Opt-in: named only, never in `all`.
#   partialcopies  partial copies of named genes, located from the genes' own reads, and which are exons there   `rustle partial-copies`
#             (registers 2614 / 2616 / 2617; user 2026-12-23): up to 100 reads per gene are aligned again with minimap2 -s 0 -p 0.001
#             -N 10000; repeats (soft-mask of --fasta) and read-through into the neighbour are left out; `exon` = the sample's own reads
#             splice at the edge of the piece. Needs --bam (=/X CIGARs, indexed), --fasta (soft-masked, .fai), --gff ANNOT, --out and
#             RUSTLE_PARTIALCOPIES_GENES (comma list, e.g. HERC2,GTF2IRD2B). --index G.splice.mmi (or FASTA.splice.I8G.mmi, when newer
#             than the FASTA) saves the indexing. Products PREFIX.partialcopies.{tsv,summary.tsv}. Opt-in: named only, never in `all`.
#   unannotated  copies of known genes that the annotation does not have, genome-wide   `rustle unannotated-copies` (register 2621):
#             the coding transcripts of --gff ANNOT, aligned spliced to --fasta (soft-masked, .fai); a place off every known exon that
#             keeps two exon junctions of its source is a copy, spliced or intronless. About 1.5 minutes per primate genome on 72 threads.
#             RUSTLE_UNANNOTATED_MODELS=assembly searches with PREFIX.final.gtf (or a GTF path) in place of the annotation, and with
#             the family graphs of stage `graph` (PREFIX.graph) when they are there. --bam: the sample's reads at each place.
#             --index as for partialcopies. Products PREFIX.unannotated.{tsv,gtf}. Opt-in: named only, never in `all`.
#   trees     gene-family tree of the copies and its paralog groups (no BAM)   `rustle ren-trees`
#             (register 2554 / 2555; the tree methods of Ren 2026). Needs --out and either --fasta COPIES.fa (the copies of
#             one family, unaligned, named SAMPLE_hN_CONTIG_START-END or SAMPLE_hN_CONTIG:START-END, with at least one
#             outgroup copy of MFA SSY PAB PPY GGO PTR PPA; MAFFT, trimAl and IQ-TREE 2 on PATH) or a finished tree in
#             RUSTLE_TREES_TREE with its alignment in RUSTLE_TREES_MSA. Instead of --fasta, RUSTLE_TREES_MANIFEST (sample <tab>
#             assembly FASTA, one per line, outgroups included) + RUSTLE_TREES_REF (reference FASTA) + RUSTLE_TREES_REGIONS
#             (chr:start-end,... of the family's reference genes) cut the copies out of every assembly first (register
#             2557; minimap2 on PATH; PREFIX.trees.copies.{fa,tsv}); with it, RUSTLE_TREES_INTRONS=ANNOT.gtf|gff3
#             keeps only each copy's introns and RUSTLE_TREES_INDEX_DIR=DIR keeps one minimap2 index per assembly for
#             every later family (register 2561). Steps: build, root on the outgroup, remove tips
#             with a very long branch, cut into groups (var: <= 1.5 x 15.3 SNVs per 10 kbp within a group; ref: one group
#             per CHM13 copy, when CHM13 copies are present). RUSTLE_TREES_CALIB=MFA=25 adds the time of each group and
#             split (strict clock), RUSTLE_TREES_TRUTH=CLADES.tsv scores the groups against another clade table.
#             RUSTLE_TREES_GENES=GENES.bed (reference genes: chrom start end name) turns the groups into reporting units
#             (register 2556): PREFIX.trees.units.tsv = per group its reference genes (single / paragroup / non-reference),
#             copies per panel haplotype (also PREFIX.trees.units.matrix.tsv) and the share of haplotypes with exactly one
#             copy; RUSTLE_TREES_COUNTS=RUN.copies.merged_counts.tsv + RUSTLE_TREES_GTF=RUN.copies.gtf (a run on the
#             reference) add the reads of the loci on those genes.
#             Products PREFIX.trees.{rooted.nwk,pruned.nwk,removed.tsv,var.tsv,ref.tsv,dates.tsv,score.txt}.
#             Opt-in: named only, never in `all`.
# (project record: families/catalog = families, candidates = missing, assign = copies, flag = missing; in order families families -> missing candidates ->
#  copies assign -> missing flag)
# 2026-11-22 (user, register 1903): copies is the family benchmark across tools on planted and real reads
# (`rustle copies-bench`, docs/FAMILIES.md chapter 7). In `all` the stage `copies` REPLACES `assign`:
#   copies        what this run reports per gene family: copies, copies with a spliced transcript, transcripts, isoforms,
#             reads -> PREFIX.copies.families.tsv, PREFIX.copies.copies.tsv (`rustle family-report`, src/annot_utils/family_report.rs; seconds, no BAM pass);
#             with PREFIX.eq.loci.tsv (stage eqclasses) or PREFIX.multicopy.eq.loci.tsv present, also reads placed on
#             one copy, tie groups and the range of expressed copies. No read is assigned.
#             First, by DEFAULT since 2026-11-22 (user; RUSTLE_COPIES_EXTEND=0 turns it off): the assembly is extended to the
#             multi-copy families with the near-tied multimappers (= stage multicopy on the run's assembly, made with
#             --seed-pool good as `all` does -> PREFIX.multicopy.gtf), then the provenance test labels every locus by
#             the EM over the tied reads (`rustle em-label`; rows 1905-1908): copies_status = expressed /
#             shared / homology_only (under RUSTLE_COPIES_MIN_EM reads by EM; unset = 1 since 2026-11-27, user, row 1991; 2 = before) -> PREFIX.copies.gtf, PREFIX.copies.em.tsv.
#             RUSTLE_RESCUE_OWN_READ (DEFAULT 1 since 2026-12-21, user, rows 2573 / 2582; 0 = before): rescued transcripts without an
#             uncontested primary read of their own chain leave PREFIX.copies.gtf and PREFIX.copies.tied.gtf for
#             PREFIX.copies.rescue_unsupported.gtf (needs the support tag, RUSTLE_COPIES_SUPPORT). Runs made before this date keep them.
#             RUSTLE_RESCUE_GROUP (DEFAULT 1 since 2026-12-22, user, rows 2591 / 2592; 0 = off): attribute rescue_group on the rescued
#             transcripts that stay = the assembled loci their reads also align to; PREFIX.copies.rescue_groups.tsv.
#             Audit 2026-12-03: the EM runs up to RUSTLE_EM_ROUNDS rounds (unset = 5000; 500 before) and PREFIX.copies.em.log says
#             whether it converged (on HG002 it does not: 15 of 36,738 loci still have another kept / not-kept label than
#             at full convergence, which takes about 35,000 rounds). A read goes to the overlapping locus that holds all
#             its introns, then by exon bases (RUSTLE_LOCUS_BY_JUNCTIONS=0 = bases alone, the rule before), and a primary
#             that is not its read's best alignment is no longer counted as an exact tie (tie table v3; older tables are rebuilt).
#             Since 2026-11-23 (user, register 1921) the alignment scores are inside that EM: every alignment
#             within 10 ms of a read's best is a candidate with weight exp(-gap / RUSTLE_COPIES_EM_WEIGHT), default 1;
#             RUSTLE_COPIES_EM_WEIGHT=0 = the counts-only EM of before (scores decide exact ties only).
#             RUSTLE_COPIES_SEQUENCES=1 (opt-in, register 1926; needs --fasta): how many distinct sequences the tied reads
#             show among copies the reference cannot separate (IsoCon's test on genome alignments) ->
#             PREFIX.copies.sequences.tsv and the report column tied_sequences. Sequences, not copies: alleles count.
#             Run by `rustle recurrence-test` (register 2570); the read cache PREFIX.copies.sequences.cache was the script's
#             (`rustle recurrence-test` --cache writes it for the bench scripts that read it).
#             RUSTLE_COPIES_PSV (unset = 1 since 2026-12-07, user; 0 = off; row 2206, before it rows 2074 / 2075; needs --eqx
#             alignments): the per-copy test at the bases that distinguish the copies -> PREFIX.copies.psv.tsv (own_reads,
#             fit_reads, lack_reads, own_share_max), report columns psv_label / psv_supported. A near-tied read CARRIES the
#             copy that alone has the fewest mismatches, FITS every copy that shares the fewest, LACKS the others.
#             Only exonic bases count: in an assembled exon of one of the read's loci or more (row 2636, 2026-12-25, user).
#             `supported` = >= 2 reads carry it, more than read errors explain (planted: 98-99% of supported copies are
#             expressed); `not_carried` = no read fits it and >= 59 lack it (planted: 35 of 37 silent); `identical` = the
#             reads that fit it fit another copy as well; `unconfirmed` = too few reads, NOT evidence of silence;
#             `.` = the copy shares no tied read. PSV_RULE=1 (or 2) gives the one-sided label of rows 2074 / 2075;
#             PSV_EPS, PSV_MINLACK = the test's read error (0.002) and the reads `not_carried` needs; PSV_SITES=FILE (row 2439)
#             = only the reference bases it lists count (lines contig, 0-based position).
#             The bases are the REFERENCE copies': on another individual `supported` is weaker (HG002 on CHM13 against its
#             own haplotypes: a read originates at 262 of 435 supported places, 0.60).
#             RUSTLE_COPIES_READ_CLASS (unset = 1, user 2026-12-05; 0 = off; rows 2090 / 2091; needs --eqx alignments): a class for every read
#             with a near-tied alignment at another locus -> PREFIX.copies.read_class.tsv.gz. `shared` = the other place differs
#             in no base, indel or intron position (same CIGAR in read orientation): the read belongs to every such place.
#             `contested` = a near-tied place that differs: the primary is kept and the read is marked; on HG002 the primary
#             is right about 7 times in 10 there and no re-ranking rule did better (rows 2089, 2090). Reads not listed are
#             clear. After stage `placed` on the same prefix the table also marks the reads on a sequence the reference
#             lacks (column placed_sequence, report column reads_on_placed; register 2154).
#             Report columns: reads_shared, reads_contested, in_array (another copy of the family within 2 Mb: inside
#             an array a read's unit is not a safe statement) per copy; sums and copies_in_arrays per family.
#             COPY (user 2026-12-06): a member of a family with a partner in it that is very similar as a locus or as a
#             transcript; stage families writes PREFIX.fam.copy_label.tsv (copy / copy_locus / copy_transcript / member;
#             RUSTLE_COPY_LABEL=0 = off), and the report's per-copy table carries it as column copy_label, the family
#             table as copies_alike. The other members are in the family and are not called copies.
#             RUSTLE_COPY_PARTNER_PSV=1 (OPT-IN, row 2611): PSVs of each member to its closest copy, columns psv_partner / psv / psv_indel.
#             RUSTLE_COPIES_GROUP_COUNTS (unset = 1, user 2026-12-23; 0 = off; rows 2613 / 2615; needs minimap2): PREFIX.copies.group_counts.tsv,
#             reads per GROUP of near-identical copies of a family (transcripts linked at >= 0.99), every read counted once at its
#             primary. The amount to report for copies this similar, on any genome: no annotation, no panel.
#             RUSTLE_COPIES_EXPRESSED=1 (OPT-IN) adds clear_reads (per copy, reads that lead by >= 10) and expressed (the copies
#             with >= 3 of them): firm only when the genome is the sample's own, and never an amount.
#             RUSTLE_COPIES_MERGED_COUNTS (unset = 1, user 2026-12-06; 0 = off; needs the read classes): PREFIX.copies.merged_counts.tsv,
#             counts per gene and per merged gene `A--B` for the SHARED reads of A and B (mmquant's table,
#             `rustle merged-table`); contested reads stay with their primary. With --names or --gff the rows are annotated
#             gene names, the same in every sample; `rustle merged-join` makes the table over several samples.
#             RUSTLE_COPIES_EDITING (unset = 2 since 2026-12-01, user; 0 = off; rows 2011 / 2014-2017; with RUSTLE_COPIES_SEQUENCES=1): RNA-edited forms of a
#             sequence (>= 2 A>G differences on the transcript strand, nothing else) are joined to it and their sites
#             written to PREFIX.copies.sequences.editing.tsv.
#             An isoform with more than 1,000 distinct variant patterns (immunoglobulin, T-cell receptor) is not tested:
#             PREFIX.copies.sequences.skipped.tsv.
#             The pass over the BAM that finds, for every multimapping read, the loci it can sit at is made once
#             (`rustle tie-table` -> PREFIX.copies.ties.tsv.gz, readable: read, locus, ms gap, best ms, primary 0/1) and read by the
#             labels and by the sequence test.
#             RUSTLE_COPIES_CLUSTERS=1 (opt-in, registers 1974 / 1975; needs --fasta and minimap2): tied reads decided for a
#             CLUSTER of near-identical loci (RUSTLE_COPIES_CLUSTER_IDENTITY, 0.99), the unit of the Eichler lab's 10-point
#             filter (Guitart 2024) adapted to one reference -> PREFIX.copies.clusters.tsv, PREFIX.copies.cluster_loci.tsv.
#             A verdict is "one of N loci"; quote N with it (`rustle cluster-verdict`).
#             With it also PREFIX.copies.family_expression.tsv (row 2587, `rustle family-expression`): read counts and CPM per family
#             and per group of near-identical copies, every read counted once; reads that fit several groups stay at the family.
#             After stage `placed` also one row per sequence the genome lacks (level read_only). Between samples: `rustle family-compare` (row 2588).
#             Nothing is dropped: a family member that is found stays available. RUSTLE_COPIES_DROP=1 drops the
#             homology_only loci instead. Costs a second assembly at a floor of one read, a families run on the
#             candidates and one BAM pass (gorilla OR6737: about 7 min). If it fails, the report is made on PREFIX.gtf
#             and the stage still succeeds. PREFIX.gtf itself is never changed.
#   copies_bench   OPT-IN, never in `all`: the VALIDATION of copies, planted reads of known origin for every assembler on PATH
#             (`rustle copies-bench` + tools/run_tools.sh) -> PREFIX.copies_bench.tsv. With --gff ANNOT.gff3.gz: the named
#             families of the annotation (DENOVO_CAT_TSV = its gene table, human CHM13). Without --gff: this run's own families
#             (PREFIX.gtf + PREFIX.fam.copies.tsv, any genome; needs FASTA.fai). Scenarios RUSTLE_COPIES_BENCH_SCENARIOS
#             (default E,D,S), reads per copy RUSTLE_COPIES_BENCH_READS (default 60 named / 30 own families).
#   map       BEFORE every other stage, never in `all`: reads -> PREFIX.bam with the alignment flags the pipeline expects
#             (row 1973). `map --reads READS.fastq[.gz]|UNALIGNED.bam --reads-type TYPE --fasta G --out PREFIX [--threads N]`
#             TYPE: flnc      oriented, tail and primers removed (isoseq refine): minimap2 -x splice:hq -uf
#                   ccs       CCS reads NOT refined: `rustle orient-reads` (orient by the polyA tail, cut it), -x splice:hq
#                   ont-cdna  nanopore cDNA: the same orienting, -x splice
#                   ont-drna  nanopore direct RNA (already in transcript orientation): U written as T, -x splice -uf -k14
#             Every type: --eqx -Y -N 50 -p 0.8 --secondary=yes (the secondaries and =/X the later stages read).
#             -p 0.8 since 2026-12-21 (was 0.1; RUSTLE_MAP_P=0.1 gives the old mapping): it keeps 0.994-0.998 of the
#             secondary alignments within 10 ms of a read's best, the only ones a stage of `all` acts on, in half the BAM
#             (registers 2390 / 2502; docs/FAMILIES.md "Are the -p 0.1 BAMs needed?"). Only the opt-in `members` stage and
#             RUSTLE_PSEUDOGENES_READS=1 read lower-scoring records and need RUSTLE_MAP_P=0.1.
#             Without -uf minimap2 takes the strand from the splice sites (`ts`), which the assembler honours; the
#             orienting places the unspliced reads. Logs PREFIX.map.orient.log, PREFIX.map.mm2.log. Refuses an existing
#             PREFIX.bam. Needs minimap2. Not measured on real nanopore reads yet.
#   haplotypes  DEFAULT side product of `all` (user 2026-12-08, register 2213; RUSTLE_HAPLOTYPES=0 = off): the two haplotypes
#             of each gene outside the families, from the substitutions its reads carry together (no annotation, no
#             variant caller), then isoform use and junction use by haplotype (Fisher test per intron, as longcallR).
#             `hap-phase report` -> PREFIX.hap.reads.tsv.gz (gene, read, haplotype 0 | 1, numbered
#             per gene), PREFIX.hap.genes.tsv, PREFIX.hap.junctions.tsv, and for comparisons (user 2026-12-08, register
#             2214) PREFIX.hap.sites.tsv (phased sites) + PREFIX.hap.usage.tsv (reads using / spanning each intron). Reads PREFIX.final.gtf (else PREFIX.gtf), the
#             BAM (primary records, mapping quality >= 20, = / X CIGARs) and PREFIX.fam.loci.tsv. Judged on HG002 and gorilla KB3781 against
#             the parents' assemblies (reads on the right parent 0.995 / 0.999; junction calls confirmed 0.95 / 0.91).
#             A site joins a gene's haplotypes only when >= 0.8 of the reads linking it agree (user 2026-12-08, register
#             2215; HAP_LINK_SHARE=0 = the rule before, which phased 1-5 % of sites on the wrong side).
#             DEFAULT with --fasta (user 2026-12-10, registers 2330-2332; RUSTLE_HAP_PHASED=0 = off): PREFIX.hap.vcf (phased
#             substitutions, one phase set per block of linked sites; FILTER PASS = 0.98-0.99 real heterozygous sites on the
#             individual's own assemblies, editing / dense / third / lone = flagged), PREFIX.hap.callable.bed,
#             PREFIX.hap.transcripts.tsv, PREFIX.hap.gtf + .hap.fa (a transcript per haplotype). Substitutions only. The log
#             warns when dense blocks hold >= 0.15 of the block sites (reads of another sample); HAP_MAX_SUBS=0.01 (opt-in,
#             register 2335) leaves out reads with more substitutions than that. docs/PIPELINE.md, chapter Haplotypes per gene.
#             OPT-IN RUSTLE_HAP_ONECOPY=BED (register 2574): regions with one copy in this individual (chrX / chrY of a male outside
#             the pseudoautosomal regions). A PASS or lone site there gets FILTER onecopy (two groups of reads there are not
#             two alleles; in testis two thirds of them are RNA editing in blocks the editing rule does not name).
#             OPT-IN RUSTLE_HAP_SENSITIVE=1 (register 2577): more sites at a small cost in precision. A site needs its changed base
#             on >= 4 reads (default 5) and on 0.15-0.85 of the covering reads (0.2-0.8), and a `third` block that is clean (no PASS
#             site of the gene inside its span, pure sites, balanced, not all A>G) is PASS. Six samples: recall +3 to +7 points
#             (0.69-0.83 -> 0.75-0.86), precision -0.001 to -0.009 (0.981-0.992 -> 0.975-0.991). Not a default: its bars failed.
#             OPT-IN RUSTLE_HAP_CAP=20000 (register 2577): a gene with more records than this has its reads sampled down (default
#             2000). At 20000, recall +0.5 to +3.8 points on six samples, precision -0.002 at most; all three bars hold.
#             OPT-IN RUSTLE_HAP_HOM=1 (register 2424, user 2026-12-14; needs --fasta and PREFIX.fam.loci.tsv): PREFIX.hom.tsv
#             (homozygous non-reference substitutions, FILTER PASS / diverged) + PREFIX.hom.callable.bed; see stage_haplotypes.
#   hapcompare  by name only (user 2026-12-08, register 2214): two samples compared on the haplotypes stage. The second
#             sample is RUSTLE_HAPCOMPARE_WITH=PREFIX_B,BAM_B (its run prefix and BAM); RUSTLE_HAPCOMPARE_MODE=across
#             (default: two individuals; allele-specific or not per sample, differential usage of each intron) or same
#             (one individual: haplotypes matched by shared phased sites, usage per haplotype per sample). Both samples
#             are read again on MERGED gene models (the genes of both assemblies, overlapping spans joined), family loci
#             of either left out -> PREFIX.hapcompare.tsv, .log, .models.gtf, .A.hap.*, .B.hap.*. Between replicates the
#             differential test calls at most 26 per 100,000 tests. Two individuals of two tissues stay confounded.
#   bridge    OPT-IN, named only (registers 2295-2297): PREFIX.bridge.copies.tsv = the gene-family table plus loci without a protein of their
#             own (pseudogenes), each in the family of the best protein aligned to its transcripts (miniprot); needs `proteins`; no other product changes
#   famgtf    OPT-IN, named only (workspace r_annotfam_2026-12-16; no register row yet): PREFIX.relations.gtf, the assembly with each
#             family locus's transcripts carrying family_id, family_size, member_kind, parent_locus (unspliced members) and
#             retrocopies (their parent); RUSTLE_FAMGTF_MEMBERS_ONLY=1 writes the family loci alone (the small file). With
#             RUSTLE_PROTEIN_MEMBERS=PROTEINS.faa (names = gene_id or transcript_id of PREFIX.gtf) the unspliced loci that joined
#             nothing are first searched with those proteins (miniprot -S, reversed-protein floor) -> PREFIX.fam.protein_members.tsv,
#             and enter the GTF as member_kind protein_member. TRUSTED proteins only (an annotation's): with open frames of the assembly
#             0.21 of the joins are supported (docs/FAMILIES.md). (RUSTLE_PROTEIN_MEMBERS_ARGS = more arguments for `rustle protein-members`). Needs PREFIX.gtf, PREFIX.fam.mingled.tsv (families). No other product changes.
#   pseudogenes  OPT-IN, named only (registers 2418 / 2419): processed pseudogenes of the assembled genes, with reads or without.
#             The joined exons of each spliced locus's five most-read transcripts are aligned to the genome unspliced; a place
#             crosses >= 2 exon junctions cleanly at identity >= 0.80 (`rustle pseudogene-places`) -> PREFIX.pseudogene_places.tsv
#             (every place, expressed or silent, with its parent locus) and PREFIX.pseudogene_places.gtf (zero-read models of
#             the silent ones: a separate layer, never the assembly). Three human samples: parent right 0.91-0.95, about 4 in
#             10 annotated processed pseudogenes of expressed parents reached. Needs PREFIX.gtf, --fasta, minimap2 (`rustle pseudogene-places`).
#             RUSTLE_PSEUDOGENES_READS=1 (opt-in, registers 2423 / 2430; needs --bam with all secondaries, -N 50 -p 0.1 = `map` with RUSTLE_MAP_P=0.1: a slim BAM
#             loses 0.93-0.97 of them) adds READ places: secondaries that run straight through >= 2 of their primary's introns,
#             >= 10 reads, every one under 0.7 of its primary's ms -> PREFIX.pseudogene_places.reads.tsv, and the silent ones the
#             transcript layer lacks join the GTF (evidence "pseudogene_reads"). Four held-out human samples: on a pseudogene
#             0.91-0.93, parent right 0.89-0.93, silent processed pseudogenes found about 0.4 -> 0.6. One more pass over the BAM.
#   proteins  OPT-IN (register 2123); in `all` only with --divergent (= RUSTLE_STRICT_FAMILIES=1; user 2026-12-06, rows 2170-2175): RNA to protein continuity. Every transcript keeps its id and gets its
#             coding region as CDS lines and a `frame_source` (annotated = ORFanage from --gff; for family transcripts
#             else sibling = miniprot of the family's annotated proteins, else open_frame, else none)
#             (`rustle transcript-proteins`) -> PREFIX.proteins.gtf, PREFIX.proteins.faa (same ids), PREFIX.proteins.tsv
#             Without --gff (DEFAULT, user 2026-12-07; registers 2195 / 2199; RUSTLE_PROTEINS_OPEN_ALL=0 = family
#             transcripts only) every transcript gets its longest open frame, so the protein families need no input
#             annotation (old-pair recall 0.70 against 0.75 with annotated frames, 0.97 of pairs related), and
#             `rustle protein-families` aligns the proteins by exact Smith-Waterman, no blastp (PF_ALIGN=blastp /
#             sw forces one; with --gff the default stays blastp).
#             Repeat filter (DEFAULT, user 2026-12-08, row 2231): an open frame with half or more of its coding bases in
#             transposable elements, rRNA, simple or low-complexity repeats gets no protein unit, so repeat copies
#             do not chain thousands of units into one family (wide recall within 0.006 on 12 samples). ON when
#             FASTA.protein_repeats.bed (those RepeatMasker classes) or else FASTA.repeats.bed sits beside the genome;
#             RUSTLE_PROTEINS_REPEATS=BED names another, set empty = off. Not a soft-masked genome: its tandem
#             repeats cover zinc-finger arrays.
#             A locus takes its protein only from transcripts whose coding sequence lies inside it (DEFAULT, user
#             2026-12-09, row 2237; PF_UNIT_OWN=0 = the old naming, where a read-through transcript could give a locus
#             its neighbour's protein).
#             DEFAULT since 2026-12-09 (user; rows 2234-2237, 2240): two proteins are linked when 50 % of the aligned
#             positions are SIMILAR (BLOSUM62 score above zero), the alignment covers 0.35 of the longer and scores
#             >= 80; the links are grouped by MCL (inflation 2.0). Finds diverged families the identity rule misses
#             (APOL, GAGE with PAGE, part of TCEAL): wide recall higher on all 13 scored samples, at 3-5 times the
#             predicted pairs outside the zinc fingers (mostly very old relatives: RAB with RHO, kinases).
#             RUSTLE_PROTEINS_SIMILAR=0 = the rule before (50 % IDENTICAL positions, score >= 112, connected
#             components). Needs the exact alignment; with PF_ALIGN=blastp or --gff the rule before is used and said.
#             Then (user 2026-12-06, rows 2164-2171; RUSTLE_STRICT_FAMILIES=0 skips): the two family tiers.
#             PREFIX.fam.strict.copies.tsv = multi-copy gene family (the stage's family minus loci that protein AND DNA
#             identity both put elsewhere); PREFIX.proteins.pf.union.copies.tsv = gene family (stage family or protein family).
#             (family transcripts). Needs --fasta, PREFIX.fam.clusters.tsv and gffread; with --gff (an INPUT annotation) also orfanage, miniprot on
#             PATH. An open frame is not a coding / pseudogene label (row 2120); long genes rarely get a full-length
#             protein (row 2123). Changes no other product.
#   provenance OPT-IN, never in `all`: where each read went -> PREFIX.provenance.reads.tsv.gz (one row per primary alignment:
#             the transcript it supports and how: exact, after a junction replacement, as a shorter read, none and why;
#             short-exon rewrite, near tie, label, sequence), PREFIX.provenance.transcripts.tsv (the reads behind every
#             transcript), PREFIX.provenance.family_reads.tsv.gz. Reconstructed from the BAM and PREFIX.copies.gtf (or
#             PREFIX.gtf); what is inferred is marked in `rustle provenance`'s source (src/bam_tables.rs).
#   placed    OPT-IN, never in `all` (registers 2018, 2020, 2073, 2083): sequences the reference lacks at the family loci.
#             The reads of every family copy are clustered by the differences they carry together (`bam_tables
#             locus-sequences` on the whole BAM, `rustle placed-sequences` calls); per cluster the genome over its reads,
#             with those differences written in, becomes an extra sequence PLACED_i -> PREFIX.placed.fa; the reads of the
#             called loci are aligned again to genome + extra sequences -> PREFIX.placed.bam, PREFIX.placed.tsv (per
#             sequence: its cluster's reads, how many now sit on it, how many of the locus's other reads it takes = `pull`,
#             and `call`: apart / pulls_locus / alone), PREFIX.placed.reads.tsv.gz (read, sequence, ms lead).
#             What it is: a way to give the reads of a sequence the reference lacks a place of their own. On copies
#             removed by hand 0.89-0.93 of their reads go there, on the individual's own reference and on another's.
#             What it is NOT: `apart` is a removed copy under half the time, a second allele gives a sequence too, the
#             rule calls 4 in 10 removed copies, and the transcripts of a missing copy are not modelled (a model on
#             PLACED_i follows the nearest known copy). Needs PREFIX.fam.copies.tsv, --fasta, the run's score table,
#             minimap2. RUSTLE_PLACED_PRESET = the minimap2 preset of the reads (-x splice:hq -uf).
#             Hallmark columns of PREFIX.placed.tsv (rows 2471, 2475, 2478; read from the run's BAM, before placing):
#             equidistance, clip_excess, junction_novelty, hallmarks, rule_c: they rank, they do not decide. When it works
#             and when not, with worked examples (test_data/missing_copy_example/run.sh): docs/FAMILIES.md, chapter "Missing copies: stage `placed`".
#             RUSTLE_PLACED_SECOND_BAM = a second individual's alignment file on the SAME reference (with its
#             BAM.as_table.tsv), unset by default (register 2186): PREFIX.placed.second.tsv = the calls with
#             `second_individual` confirmed / not_confirmed / not_judged (fewer than 10 of its reads at the locus). On
#             copies removed by hand in one pair of gorillas: 15 of 19 confirmed against 5 of 16 where nothing was removed.
#             RUSTLE_PLACED_PANEL = a file with one assembled haplotype of OTHER people per line (FASTA), unset by default
#             (register 2590, `rustle placed-label`): PREFIX.placed.labels.tsv = per sequence `allele` / `extra copy` /
#             `undecided` with the votes of the haplotypes (same locus, other locus, a place the genome lacks). On two
#             unused people: labels right 58 of 59, removed copies called 17 of 18, 0.62 labelled; a rare extra copy is missed.
#   members   OPT-IN, never in `all` (register 1910): the relatives of every assembled locus through ALL of its reads'
#             alignments, not only the near ties (`rustle member-discovery`; RUSTLE_MEMBERS_MIN_READS 5,
#             RUSTLE_MEMBERS_MIN_RATIO 0.3) -> PREFIX.members.tsv (place, source locus, reads, score ratio, the assembled
#             locus there or `.`) and PREFIX.members.gtf (a model per place with no assembled locus, copies_status
#             "member_candidate"). Where relatives are, expressed or not. Needs a BAM mapped with -p 0.1 (`map` with RUSTLE_MAP_P=0.1; the default is 0.8 since 2026-12-21): the
#             slim mapping mode removes these records (row 1909). Runs `rustle member-discovery` (no Python).
#             Repeat filter (rows 1956 / 1967 / 1968): ON when FASTA.repeats.bed exists (RUSTLE_MEMBERS_REPEATS=BED names
#             another file, set empty = off): leaves out the places whose footprint is at least RUSTLE_MEMBERS_MAX_REPEAT
#             (0.5) inside the BED unless they lie within RUSTLE_MEMBERS_NEIGHBOUR_BP (1000000, 0 = none) of their source
#             locus on its contig, and adds the column repeat_share (MAX_REPEAT 2 = column only). The BED should hold
#             interspersed repeats only (SINE, LINE, LTR, DNA, Retroposon), not satellites or simple repeats.
#   `assign` is the LEGACY copies and is in NO plan of `all` any more (2026-11-22): not by default, not with --candidates,
#   not with --legacy-catalog, and there is no switch. The stage itself is kept and runs when called by name
#   (`rustle_pipeline.sh assign ...`, as tools/rustle_samples.sh does); the candidates and catalog stages still run in
#   `all` when asked for and leave their tables for such a call.
#
# usage: tools/rustle_pipeline.sh STAGE --bam B --fasta G --out PREFIX [--index G.splice.mmi] [--gff ANNOT.gff]
#        [--confirm NAME=X.mmi ...] [--foreign NAME=X.mmi ...] [--threads N] [--bin DIR]
#        [--seed-pool primary|good|all [--seed-as-ratio R]] [--as-table FILE] [--contig NAME[,NAME...]] [--no-seed-secondaries]
#        [--debug] [--no-cache] [--inspect] [--piecewise [--max-pieces N] [--budget-s S] [--piece-records R] [--piece LABEL]]
#        [--candidates | --no-candidates] [--delta D] [--cand-max-reads N] [--legacy-catalog]
#        [--divergent] [--to STAGE] [--from STAGE] [--low-mem] [--index-gb N] [--max-window-records N] [--no-flag] [--no-resume] [--cache]
#        (stage `index` = the shared splice index alone, needs --fasta and --out; `flag_scan` / `flag_bg` / `multicopy_bg` / `sdcontext_bg` are internal to `all`;
#         RUSTLE_EXTEND_TRANSFRAGS=1 adds --extend-transfrags to assemble, default off since register 1812)
#        [--guide ANNOT.gtf]   assemble / all also write PREFIX.guided.gtf (stage `guided` alone rewrites it from PREFIX.final.gtf;
#                              the de novo PREFIX.gtf and every later stage are unchanged; register 1622)
#        [--names ANNOT.gff3|gtf[.gz]]   assemble / all also write PREFIX.named.gtf (and PREFIX.final.named.gtf): the same
#                              transcripts with ref_gene_name / ref_gene_id / ref_transcript_id / ref_match attributes from the
#                              annotation (`rustle gtf-names`; exact intron chain, else the gene sharing most exon bases on the
#                              strand). Names only: independent of --guide, no product or stage reads the named files, ids and
#                              models are unchanged. Stage `names --names ANNOT --out PREFIX` alone rewrites them.
#   tools/rustle_pipeline.sh psi --bam B --fasta G --out PREFIX [--threads N]   OPT-IN, named only: PREFIX.psi.tsv = PSI of each
#     intron within its bunches (introns sharing a donor, or an acceptor; MntJULiP's unit) counted from the alignments, with the
#     range [psi_lo, psi_hi] that reads tied between placements allow, in eqclasses' two bands (`rustle psi-bunches`; needs
#     PREFIX.gtf and the score table). A report of one sample: no test between samples, intron retention not seen, nothing reads it.
#     After stage `exonmap` it also writes PREFIX.fam.psi.tsv: the psi rows keyed by exon columns, so one junction is read across
#     the copies of a family (`rustle psi-family`; `differs` = copies whose tie ranges do not overlap, a count, not a test).
#     With PREFIX.fam.loci.gated.paf it also adds rows for each copy that has the junction's two exons and reads at its anchor
#     but no row: its own junctions between those exons that the read floors dropped, else the junction carried over from the
#     most-read copy (`silent`: no read carries it), and the columns n_eligible, range_lo, range_hi, gap;
#     PREFIX.psi.introns.tsv = the raw counts of every intron, written for that purpose.
#   tools/rustle_pipeline.sh eqclasses --bam B --fasta G --out PREFIX [--names ANNOT] [--threads N]   OPT-IN, named only:
#     PREFIX.eq.classes.tsv (sets of loci minimap2's ms score does not separate, with their read count) and PREFIX.eq.loci.tsv (per
#     locus of the assembly: reads placed only there, the maximum with every tied read, a counts-only EM estimate between the
#     two, and its tie group). Quantification and reporting only: no read is assigned and no other product changes
#     (`rustle eq-classes`). Two bands side by side: exact score ties, and (columns _w) scores within RUSTLE_EQ_WINDOW of the
#     best (default 10 ms; or >= RUSTLE_EQ_RATIO x the best when that is set); neither is validated, so read where they disagree. Loci mostly
#     inside the exclude BED (RUSTLE_EXCLUDE_BED or FASTA.exclude.bed) are labelled repeat and join no group.
#   tools/rustle_pipeline.sh famwise --bam B --fasta G --out PREFIX [--names ANNOT] [--threads N]   OPT-IN, named only:
#     `eqclasses` plus PREFIX.famwise.*: transcripts of different loci that the same tied molecule carries are joined into
#     family transcripts (families.tsv: copy set, each molecule once); per transcript the molecules placed only there and
#     the maximum with every tied one (tx.tsv), and a status: certified, best_only, tied_only, near_only, no_band_record.
#     Bands on minimap2's ms (exact, and within RUSTLE_EQ_WINDOW); every record row also carries AS (reads.tsv, within 20).
#     Reporting only: no read is assigned, no transcript added or dropped, no other product changes (`rustle famwise`).
#     RUSTLE_FW_MIN_LINK (default 1) = tied molecules needed to join two transcripts; RUSTLE_EQ_RATIO is refused.
#     RUSTLE_FW_MIN_SHARE (default 0.5 since 2026-12-25, user, row 2632; 0 = before): they must also be that share of all molecules
#     reaching the transcript with fewer, so copies that most reads tell apart (HBA1 / HBA2) stay two.
#   tools/rustle_pipeline.sh siblings --bam B --fasta G --out PREFIX   OPT-IN (register 1628): PREFIX.sibling.gtf = PREFIX.gtf +
#                              one-read chains a family sibling's model confirms; after assemble and families
#   tools/rustle_pipeline.sh multicopy --bam B --fasta G --out PREFIX   OPT-IN (registers 1858-1867, user 2026-11-21), the
#                              multi-copy mode; run after `assemble --seed-pool good` (near-tie secondaries seed the copies primaries
#                              miss). PREFIX.multicopy.gtf = PREFIX.gtf + spliced one-read transcripts at places PREFIX.gtf leaves
#                              empty, kept only when their locus is a copy of a gene family (`rustle multicopy-select`);
#                              PREFIX.multicopy.tsv lists them. Transcripts also carry counts that do not multiply over
#                              indistinguishable copies (reads_em, reads_tieadj, tie_group); PREFIX.multicopy.groups.tsv = the tie
#                              groups with the range of expressed copies (row 1871). No other product changes.
#                              (`all` adds the clean one-read chains to PREFIX.gtf and writes the supported one-read loci to
#                              PREFIX.oneloci.gtf by default, see stage_oneloci; the option here overwrites that side file:)
#                              RUSTLE_ONE_READ_LOCI=1 (opt-in, row 1987): also PREFIX.oneloci.gtf = PREFIX.gtf + every spliced
#                              one-read transcript at an empty place whose lone read has no rival alignment (as StringTie -L
#                              admits one spliced read; 0.84-0.94 correct on simulated reads, 13% annotated on a human library).
#   tools/rustle_pipeline.sh oneread --bam B --fasta G --out PREFIX [--threads N]   (registers 1766 / 1806 / 1808; also a last step of `all` since 2026-11-20,
#                              RUSTLE_ONEREAD_TIER=0 = off): side files, never read by another stage. PREFIX.oneread.gtf = one-read chains with every
#                              junction in another read and a clean reading frame (`rustle one-read-admit`); PREFIX.oneread.ranked.gtf = every one-read chain
#                              the default lacks, scored (a ranking, not a filter). `--partners A.bam,B.bam` (other libraries of the species; =
#                              RUSTLE_ONEREAD_PARTNERS=A.bam:B.bam): PREFIX.oneread.promoted.gtf = ranked chains in the best 20% that a partner read
#                              carries, appended to PREFIX.final.gtf with oneread_promoted "1". RUSTLE_ONEREAD=1 also appends the strict tier,
#                              RUSTLE_ONEREAD=0 keeps PREFIX.final.gtf free of one-read models. A multi-sample run (--bam a,b) pools the libraries
#                              first, so a chain seen once in each already has two reads there. After assemble.
#                              RUSTLE_ONEREAD_GATE=0|1 (default 1 since row 1868, 2026-11-21; 0 = before): the candidates include the
#                              single-read chains the assembly gate's pooling guard hides (row 1864). The promoted tier is a RECALL tier
#                              (0.22-0.30 precision on three libraries, row 1866), below the default's two-read chains.
#   tools/rustle_pipeline.sh collapse --bam B --fasta G --out PREFIX [--threads N]   OPT-IN (register 1640): PREFIX.collapsed.gtf =
#                              intron-chain collapse with realigned reads (second minimap2 pass; lower precision than PREFIX.gtf)
#   tools/rustle_pipeline.sh famreps --bam B --fasta G --out PREFIX   the second half of `families` alone (register 1662):
#       genes that have no locus of their own join PREFIX.fam.copies.* as extra representatives of their locus;
#       PREFIX.fam.base.copies.* keeps the table of the first run. RUSTLE_FAMREPS=0 turns it off inside `families`.
#   tools/rustle_pipeline.sh altends --bam B --fasta G --out PREFIX   OPT-IN: PREFIX.altends.gtf = PREFIX.gtf + alt_tes attributes
#                              (the commonest read 3' end when it is not the emitted one; polyA-signal and A-rich flags)
#   tools/rustle_pipeline.sh repeatloci --bam B --fasta G --out PREFIX   OPT-IN (registers 1698 / 1702): PREFIX.repeat_loci.tsv marks
#     assembly loci that are soft-masked repeats or rDNA (a table; nothing is dropped). Needs minimap2.
#   tools/rustle_pipeline.sh exonmap --bam B --fasta G --out PREFIX [--threads N]   OPT-IN (register 1595): PREFIX.fam.exonmap.columns.tsv =
#     the exon columns of each family, each core (every member), accessory (some) or private (one); PREFIX.fam.exonmap.gfa/ = a graph
#     view per family (segments tagged with the class, one path per member, Bandage colours). Reads the families output only. `rustle exon-map` / `exon-map-gfa`.
#   tools/rustle_pipeline.sh graphcmp --bam B --fasta G --out PREFIX   OPT-IN (register 2249): PREFIX.fam.graphcmp/ = per family one
#     variation graph of its copies' loci with the assembled transcripts as paths, g2g.tsv (which junctions and intron chains of one
#     copy another copy has the sites for, and uses), g2s.tsv + g2s.genome.gtf (the nearest spliced copy's junctions written in each
#     copy's own coordinates, no aligner), summary.tsv. Needs minimap2, seqwish, vg on PATH (pixi environment `graph`).
#     Copies without transcripts are added with `rustle graph stage ... --extra LOCI.tsv`. Reads the families output only.
#   tools/rustle_pipeline.sh graph --bam B --fasta G --out PREFIX   DEFAULT last in `all` (register 2569, user 2026-12-21; RUSTLE_GRAPH=0
#     off, =1 required; skipped with a note when seqwish / vg are not on PATH), or by name: the family variation graph as
#     the place every stage's result is written. PREFIX.graph/ = graphcmp's per-family graph (copies, assembled transcripts and, when
#     PREFIX.hap.vcf exists, each copy's two haplotypes as paths) + `rustle graph aggregate`: per family paths.tsv (per path: copy
#     label, PSV label, EM status / reads, `missing` verdict + status, psv_clusters, candidates, editing, pseudogene, relatives,
#     sibling, repeat, eq_group / eq_em, isoform_use_p / call, hap_junction_calls, hom, psi_differs, exonmap, guided (transcripts),
#     reads), reads.tsv.gz (per read: primary copy, tied copies, transcript, haplotype, placed, class, em_share), family.gfa (the
#     graph, every path tagged with its row) and, with RUSTLE_GRAPH_SITES=1, family.sites.tsv (PSV / ALLELE / MIXED); aggregate.tsv per family (+ sd_context).
#     RUSTLE_GRAPH_SITES=1 (OPT-IN since 2026-12-22, user: off until the graph build is checked on small cases; unset = no site
#     classes: sites.tsv, family.sites.tsv and family.panel_sites.tsv are not written and aggregate.tsv counts 0).
#     With RUSTLE_GRAPH_SITES=1 family.sites.tsv holds ALLELE rows only (user 2026-12-22, register 2595: a PSV is written only on
#     request, the comparisons between copies are not certain on these graphs). RUSTLE_GRAPH_PSV=near: PSV rows between copies
#     >= 0.99 identical in loci.paf, read base by base between shared nodes; =anchor: between any two copies (register 2594);
#     =bubble: the rows before 2026-12-22 (one per bubble). With near / anchor an allele at a PSV position is MIXED.
#     Every join is optional: a stage table that is missing (its stage not run, an opt-in switch off) leaves its column `.` (the
#     support tier's copies.layers.tsv is a run summary and joins nothing per path). Nothing is computed again and no read is
#     aligned to the graph. A family above 200 copies or with a tool call over
#     RUSTLE_GRAPH_TIMEOUT seconds (default 600) keeps the same tables in genome coordinates, status `linear`. Changes no product.
#     RUSTLE_PANEL=DIR (OPT-IN again since 2026-12-22, user; was the default with the sidecar FASTA.panel on 2026-12-21, rows 2585 / 2586;
#     needs RUSTLE_GRAPH_SITES=1):
#     a haplotype panel read off its family graphs (`rustle graph panel build` + `sites`: X.sites.vcf, X.cover.bed on this genome).
#     FAMILY/family.panel_sites.tsv then says per phased site of the sample how many panel sequences carry its base (HG002 / A119b,
#     unseen families: 0.906 / 0.922 of PASS sites are panel alleles, `editing` sites 0 of 19). Changes no other file.
#     After stage `placed` on the same prefix (PREFIX.placed.fa not older than PREFIX.fam.copies.tsv) each placed sequence is a
#     path PLACED#PLACED_i tied to the copy it was cut from, with its call / pull in paths.tsv and its reads in reads.tsv.gz.
#   tools/rustle_pipeline.sh xlift --fasta G --out PREFIX --target OTHER_GENOME.fa [--target-gtf OTHER.gtf [--target-bam OTHER.bam] [--boundary]] [--threads N]   OPT-IN (register 2526):
#     the assembly (PREFIX.final.gtf, else PREFIX.gtf) moved to another species' genome, no annotation read: PREFIX.xlift.lifted.gtf,
#     PREFIX.xlift.lift.tsv (per transcript: lifted, intron chain kept, splice sites at the lifted place), PREFIX.xlift.lift.introns.tsv.
#     With --target-gtf (the other species' own assembly) also PREFIX.xlift.xcmp.{junctions,transcripts,summary}.tsv: each lifted
#     junction shared / lacks / not_judged / no_site (`lacks` only when the site is there and >= 8 reads were expected, register 2317).
#     --target-bam (the other species' reads, register 2530): a `lacks` junction its reads carry becomes dropped / weak / shifted.
#     --boundary (register 2536b): a `lacks` junction whose exon boundary a spliced alignment of the source transcript puts elsewhere
#     becomes `moved` (about 1 in 20; a lift artifact, not a splicing difference). Use both before reading `lacks` as a difference
#     (test_data/xlift_example, docs/WALKTHROUGH.md section 7).
#     Variation graphs per gene (graph to graph, graph to genome): `rustle xlift graphs` (seqwish, vg on PATH: pixi environment `graph`). The stage itself is
#     `rustle xlift lift / compare` and needs minimap2. The lift places each gene once: inside multi-copy families read `lacks` as this copy, not this species.
#     --copies (register 2530): the lift also writes PREFIX.xlift.copies.gtf / .copies.introns.tsv, every other placement of a gene
#     reaching identity 0.9: inside multi-copy families the place per copy. --families: per family of PREFIX.fam.copies.tsv one
#     cross-genome transcriptome variation graph (`rustle xlift famgraphs`; needs seqwish, vg on PATH, pixi environment `graph`):
#     the family's copies (paths FAMILY.i) and the places their genes lifted to (TGT# paths, the target's own assembled
#     transcripts inside them when --target-gtf) with every isoform as a path (vg rna) and, with PREFIX.hap.vcf, each copy's two
#     haplotypes as exact-tied paths HAP1# / HAP2# -> PREFIX.xlift.famgraphs/FAMILY/{graph.gfa, spliced.gfa, g2g.tsv,
#     isoforms.tsv (each source isoform x each TGT place: junctions carried, chain kept), carried.tsv (each PSV / ALLELE / MIXED
#     site x each TGT place: the allele the place spells), places.tsv} + PREFIX.xlift.famgraphs.tsv. No read is aligned; families
#     above --max-copies (100) are skipped with a note. The family graph of the `graph` stage turned into a transcriptome VG
#     spanning both genomes: which isoforms the other species has, at which places, and which PSVs / haplotype alleles it spells.
#     --species SPECIES.tsv (tag TAB genome.fa TAB lift-prefix [TAB assembly.gtf], one row per species, the lift-prefix
#     of a `rustle xlift lift` of this assembly to that species' genome) puts a whole panel on one graph per
#     family; `rustle graph tree` then averages the per-family path sharing (g2g.tsv) between species into a
#     genome-wide neighbor-joining tree (OUT.tree.nwk + the distance matrix + a per-family agreement report): the
#     register question (docs/FAMILIES.md: neighbour joining in place of IQ-TREE) answered without per-family MSAs.
#   tools/rustle_pipeline.sh sdcontext --fasta G --out PREFIX   DEFAULT in `all` after copies when the genome has a SEDEF BED (row 2480, user 2026-12-18; RUSTLE_SD_CONTEXT=0 off, =1 required): SD context of
#     each family (`rustle sd-context`; row 2461 rules, SD rows as the alignment source, tandem_array as fill-in): sd_borne / own_diagonal /
#     tandem_array / no_unique_match / mixed -> PREFIX.fam.sd_context.tsv and the column sd_context in PREFIX.copies.families.tsv. A label;
#     families unchanged. Needs a SEDEF BED with CIGARs (RUSTLE_SEDEF_BED or FASTA.sedef.bed); repeats from FASTA.repeats.bed when present.
#   tools/rustle_pipeline.sh relatives --bam B --fasta G --out PREFIX   OPT-IN (register 1676 / 1737): PREFIX.fam.relatives.tsv = locus pairs
#     the family edge rule refused that the row-1676 score calls related. Links, NOT family members; the families are unchanged.
#     Set RUSTLE_EXCLUDE_BED (the satellite BED assign uses): without it 3 of 4 links on A119b are satellite loci.
#     Needs a SEDEF BED (RUSTLE_SEDEF_BED or FASTA.sedef.bed). Measured only on protein-coding gene pairs: precision 0.830 on
#     two gorilla samples (its own bar 0.85 not passed), ~1/6 of the picks young duplicates; other locus pairs are unscored.
#   tools/rustle_pipeline.sh sdcore --bam B --fasta G --out PREFIX   (register 1755 / 1756; also the last step of `families` when the genome
#     has a SEDEF BED, RUSTLE_SDCORE=0 = off; default since 2026-11-15, user): PREFIX.fam.sdcore.tsv = pairs of copies of
#     one family that one SEDEF pair holds (the --sd-down-weight span rule) and aligns exon onto exon (sd_core = 1). A label; the families
#     are unchanged. Needs a SEDEF BED with CIGARs (RUSTLE_SEDEF_BED or FASTA.sedef.bed). HG002 held out: flagged protein-coding
#     pairs 0.795 true against 0.627 for the other family pairs (its own bar 0.90 not passed); non-coding pairs are unscored.
#   tools/rustle_pipeline.sh trunc5 --bam B --fasta G --out PREFIX [--threads N]   OPT-IN (register 1677): PREFIX.trunc5.gtf = PREFIX.gtf without
#                              multi-exon chains that at least as many primary reads run through and continue 5' of as end with
#   tools/rustle_pipeline.sh chainscore --bam B --fasta G --out PREFIX [--threads N]   (register 1761; applied to PREFIX.final.gtf by default since 2026-11-16, RUSTLE_CHAINSCORE=0 = off): PREFIX.chainscore.gtf = PREFIX.gtf without
#                              multi-exon chains whose frozen chain score is below the fixed cut (tools/data/chainscore_r1769.json, cut 0.02 since 2026-11-18, register 1810; RUSTLE_CHAINSCORE_TAU=0.055 = the earlier cut; default model since 2026-11-18)
#                              RUSTLE_CHAINSCORE_MODEL=r1677 = the earlier weight file (register 1677, cut 0.061), also for assemble's filter on PREFIX.final.gtf
#   tools/rustle_pipeline.sh capstarts --bam B --fasta G --out PREFIX [--threads N]   (register 1717 / 1720; also a last step of `all`, RUSTLE_CAPSTARTS=0 = off; writes nothing on a library without cap G): PREFIX.capstarts.gtf = PREFIX.gtf plus
#                              nested starts backed by >= 3 capped reads (non-templated 5' G); refuses libraries without a usable cap G
#   tools/rustle_pipeline.sh shiftdrop --bam B --fasta G --out PREFIX [--threads N]   OPT-IN (register 1728-1730 / 1732 / 1734 / 1738 / 1739): PREFIX.shiftdrop.gtf = PREFIX.gtf without
#                              weaker copies of a stronger chain with one internal exon end moved whose reads carry an indel beside the moved
#                              intron (>= half of them); 0.3-0.9% of chains, 2-4% of them annotated; no other stage reads this file
#   RUSTLE_COPIES_UNSPLICED (row 2409; unset = 1 since 2026-12-14, user; 0 = the report as before): the copies report reads
#   PREFIX.fam.copies.mingled.tsv (the family copy table + the unspliced members of PREFIX.fam.mingled.tsv, written by `families`), so a
#   spliced gene and its single-exon retrocopy share a report family. Contested reads with every place in one report family 0.54 -> 0.96
#   (mouse testis), 0.37 -> 0.86 (WTC11 r2); planted: `supported` members expressed 29 of 29 / 8 of 8, no silent member `supported`.
#   RUSTLE_UNSPLICED_MEMBERS (rows 2008 / 2009; unset = 1 since 2026-11-30, user; 0 = off): `families` also writes PREFIX.fam.unspliced.tsv and
#   PREFIX.fam.mingled.tsv: single-exon loci that are an intronless copy of a spliced locus (>= 2 of its exon junctions spanned), each
#   a leaf of that locus's family. The family tables themselves are not changed.
#   (a multi-sample `all` runs without the repair unless RUSTLE_SHORTEXONS=1, like single-sample `all`: audit 2026-12-07)
#   RUSTLE_SHORTEXONS (row 1878, user 2026-11-22): `assemble` named on its own repairs reads that skip an exon of <= 15 bp before it
#                              assembles (unset = 1; inside `all` unset = 0; 1 / 0 force it); needs room for a
#                              second BAM copy while it runs (RUSTLE_SHORTEXONS_KEEP=1 keeps PREFIX.shortexons.d; the floor-1 runs of
#                              oneread / multicopy / copies then assemble it instead of repairing again). PREFIX.ranked.gtf (rows 1880 / 1884; written by the oneread step,
#                              RUSTLE_RANKED_LIST=0 = off) = one ranked list: PREFIX.final.gtf by reads, then the one-read chains by score;
#                              RUSTLE_RANKED_TAIL=1 (opt-in) appends the chains the dropping rules remove (one more assembly)
#                              RUSTLE_RANKED_TAIL unset = tables (default since 2026-12-04, rows 2126 / 2129; 0 = no third tier) = that tier from the tables of dropped transcripts, no extra assembly, each chain with dropped_by "RULE"
#   tools/rustle_pipeline.sh shortexons --bam B --fasta G --out PREFIX [--threads N]   OPT-IN (register 1753 / 1754 / 1757): PREFIX.shortexons.gtf = the default
#                              assembly of the reads after those that skip an exon of <= 15 bp are rewritten through it (another read spells
#                              the exon, or >= 2 reads carry its bases and one splice-flanked site of the intron fits); repairs a small class,
#                              no consistent effect on precision; PREFIX.gtf is not touched. The inner assemble is the
#                              default one (RUSTLE_* switches apply, command-line assemble options do not); while it runs, PREFIX.shortexons.d
#                              holds a second copy of the BAM (peak about twice its size), removed at the end
#   tools/rustle_pipeline.sh earlyends --bam B --fasta G --out PREFIX [--threads N]   (register 1721 / 1722; also the last step of `all`, RUSTLE_EARLYENDS=0 = off): PREFIX.earlyends.gtf = PREFIX.gtf plus
#                              nested early ends whose reads end at one position with a polyA signal and no A-rich run
#   tools/rustle_pipeline.sh cache-ls --out PREFIX      list what PREFIX.cache holds (cache-clear: delete it)
#   tools/rustle_pipeline.sh sd --fasta G --out PREFIX [--threads N] [--bin DIR] [--no-cache]   the genome's SDs, cached (stage sd)
#   tools/rustle_pipeline.sh rustle soto --fasta G --gff ANNOT --out PREFIX [--threads N] [--bin DIR]   Soto 2025's SD98 gene families (stage soto)
#   RUSTLE_EXPANSIONS_GENES=A,B tools/rustle_pipeline.sh expansions --fasta G --gff ANNOT --out PREFIX [--threads N]   full / partial copies of genes A, B (stage expansions)
#   RUSTLE_PARTIALCOPIES_GENES=A,B tools/rustle_pipeline.sh partialcopies --bam B --fasta G --gff ANNOT --out PREFIX [--threads N]   partial copies of genes A, B from their reads (stage partialcopies)
#   tools/rustle_pipeline.sh unannotated --fasta G --gff ANNOT --out PREFIX [--bam B] [--threads N]   copies the annotation lacks (stage unannotated)
#   tools/rustle_pipeline.sh trees --fasta COPIES.fa --out PREFIX [--threads N]   tree of one family's copies and its paralog groups (stage trees)
# --piecewise (catalog only; needs the cache, so --debug): the catalog's representatives (both BAM passes + the span-overlap
#   collapse and its POA, none of which compares two contigs) are built one CONTIG per piece, each cached in
#   PREFIX.cache/reps/; when all are cached they are merged into the one-run order and the catalog continues as one
#   run (the k11 all-vs-all of ALL representatives, edges, families; families still cross contigs). Same products
#   as without it (cmp-checked 2026-09-25). --max-pieces N / --budget-s S bound one call: it computes that much,
#   appends to PREFIX.catalog.log and EXITS 75 while work remains (pieces pending, or the merge still to do) — call
#   it again until it exits 0. --piece-records R also cuts a contig of more than R BAM records into pieces of ~R
#   at positions no record crosses (still exact; human chr1 alone exceeds 10 min as one piece); --piece LABEL
#   computes that one piece only (as the log labels it, e.g. chr13:65273-15760749), for a known-heavy piece.
# CACHE (debug mode only since 2026-12-21: --debug, RUSTLE_DEBUG=1 or the file .rustle_debug beside tools/; --no-cache turns it off): families and catalog keep their expensive intermediates in
#   PREFIX.cache/ (RUSTLE_CACHE_DIR): the catalog's collapsed representatives (reps/<key>/reps.tsv + reps.fa, both
#   BAM passes and the locus collapse) and every all-vs-all PAF (paf/<key>/out.paf). A re-run that changes only
#   downstream settings (the E_r edge rule, gamma, coverage split) replays them: human chr16 358 s -> 0.9 s,
#   byte-identical outputs. Keys cover the binary, BAM/FASTA (+ indexes) and every upstream RUSTLE_* setting.
#   The families PAF is keyed on every byte of PREFIX.fam.loci.fa (hashed as it is written; the file itself and the gate
#   table are removed once the all-vs-all is done, 2026-12-07; the thread count is not in the key) and replayed as a HARD
#   LINK to PREFIX.fam.loci.paf, not a copy (chimp: the hit step 2.6-13 s -> 0.01 s); a write through that link
#   invalidates the entry (mtime/inode/sampled-content pins), and RUSTLE_CACHE_VERIFY=1 re-hashes it on every hit.
#   A whole `all` (no --from / --to) whose families stage ran removes the all-vs-all entries it neither wrote nor replayed
#   (2026-12-07: they are the alignments of earlier settings, 100 MB and more each); RUSTLE_CACHE_PRUNE=0 keeps them all.
#   A stopped `all` (TERM, INT, HUP) ends its background jobs and removes their unfinished files and the seeding pool.
# --inspect (turns debug mode on): also write the analyst dumps — catalog edge tables (PREFIX.cache/inspect/catalog.*: reps.fa, PAF,
#   edges.tsv, nodes.tsv, rule.tsv, params.tsv), per-round collapse statistics in the catalog log, and the
#   assignment evidence (PREFIX.assign.psv_*.tsv, PREFIX.assign.posterior.tsv).
# Loci are seeded from primaries PLUS secondaries within 2% of the molecule's GENOME-WIDE best alignment score
#   (one `as_table` pass over the BAM -> BAM.as_table.tsv next to the BAM, shared by every run on it, + its binary load
#   sidecar .asbin; PREFIX.molecules.tsv links to it; PREFIX.molecules.tsv itself when the BAM's directory is read-only): on gorilla NC_073244.2 (the
#   seeding pre-registration's verdict contig) this finds 30 more loci (97% annotated) and joins more
#   >=90%-identity referee pairs (21 -> 26 of 83 on genes with >= 2 exonic primary reads; all of the gain is one
#   tandem array) at pair precision 1.000 (rows 1060/1100/1101/1116); the streaming assembler applies the filter
#   at no memory cost (validated identical to the buffered path). --no-seed-secondaries restores primaries-only seeding (2026-09-24 default flip).
#   The table is only as genome-wide as the BAM: on a region SLICE it admits secondaries whose real best lies
#   outside the slice (tes44: 4,210 transcripts vs 3,911 with the full-BAM table) — give the driver the full BAM.
# SEEDING POOL, the switch (2026-10-07): which alignments seed the assembly. One flag, three pools, everything else equal:
#   --seed-pool primary   primary alignments only                                   (= --no-seed-secondaries)
#   --seed-pool good      primaries + secondaries with AS >= R x the molecule's genome-wide best AS, R = 0.98
#                         (R = 0.99 for the stage `assemble` on its own and for the own pool, user 2026-12-01: on 12 primate
#                         samples 0.99 keeps 50-100% of the correct chains 0.98 gains over primary and 56-78% of the added
#                         ones; the family stages keep 0.98, register 1100. --seed-as-ratio / RUSTLE_SEED_AS_RATIO set R)
#                         (the default of every stage but `assemble` on its own, which seeds with primary since register 1812;
#                         = --seed-secondaries; needs the as_table pass above)
#   RUSTLE_SEED_SPLICED=support (opt-in, passed through to the binary; docs/GOAL_multicopy_families_2026-11-19.md question 3): a
#                         SPLICED chain seeds only when >= 1 primary record carries it; secondaries still add support (streaming
#                         --assemble-only path only; the binary refuses it elsewhere). Default off = byte-identical.
#   RUSTLE_SEED_UNSPLICED=primary|support (opt-in, passed through to the binary; r1518/r1520): what the pool does with an UNSPLICED
#                         secondary: primary = drop it; support = it adds support to the primary-seeded cluster it overlaps but never
#                         seeds or bridges one (array-wide single-exon blobs gone; 13% of CAT single-exon pseudogene hits lost).
#   --seed-pool all       primaries + EVERY secondary (RUSTLE_GTF_SECONDARY=1, no filter, no table): the 2026-09-21 pool; in the
#                         2026-10-07 study 1.4-1.5x the transcripts of good on every contig, and the aligner
#                         records of good x17.5 (chr16; x22.9 of primary), x14.0 (chr17; x15.0), x3.1 (gorilla NPIP; x3.9)
#                         (human chr16: 14,183 against 9,473 transcripts, 1,648,588 against 94,433 PAF records;
#                         docs/archive/2026-11/LEDGER_FAMILIES.md:2696 (SEED_POOL_REAL_READS_2026-10-07.md))
#   --seed-pool own       (register 1984, 2026-11-26) own-evidence seeding. DEFAULT OF `all` FOR THE MAIN ASSEMBLY since 2026-11-27
#                         (user: the main assembly PREFIX.gtf from own, every other stage from good, so the family mode's
#                         rescue still sees every near tie; `all --seed-pool good` = the default before). Elsewhere opt-in.
#                         A secondary seeds only when its AS is >= 0.99 x (0.98 until 2026-12-01)
#                         the molecule's best AND at least 50 of its bases lie where a primary alignment is placed AND each
#                         of its introns is an intron of such a primary (RUSTLE_SEED_OWN_MAPQ, 0: the lowest mapping quality
#                         of that primary; 1 = only reads placed without the tie-break, a little more precise, less sensitive
#                         at thin family copies). Between primary and good: on fly, mouse and zebrafish simulated reads and
#                         four mouse libraries its precision is within 0.001-0.007 of primary and above good (fly 0.866 ->
#                         0.941) with 99.8-99.98% of good's correct chains; in planted families a third fewer silent copies
#                         get a transcript and isoform recall at copies with 3 reads is 0.64-0.68 (good 0.72, primary 0.33).
#                         The filter
#                         is one pass over the BAM (`rustle seed-rule` / `pool-bam`) into PREFIX.seedpool.d, removed afterwards
#                         (RUSTLE_SEEDPOOL_KEEP=1 keeps it); the other stages read the original BAM.
#   --seed-as-ratio R     the width R of the good pool, a number in (0, 1]; 1 = exact ties only. Refused with another pool.
#   --seed-metric as|ms   the score the own pool compares (RUSTLE_SEED_METRIC; default ms since 2026-12-07, user). ms =
#                         minimap2's ranking score; AS charges about 24 per intron, so it favours intronless copies.
#                         as = the rule before (with --seed-ties gated: that assembly byte for byte).
#                         Row 2204: with ms the own pool keeps about a third of the secondaries and the assembly keeps
#                         0.9999 of its exact chains at the same precision.
#   RUSTLE_FRAC_RESCUE    unset = 1 (DEFAULT since 2026-12-09, user, row 2244): PREFIX.final.gtf also holds the chains the
#                         isoform-fraction rule dropped whose chain score is >= RUSTLE_FRAC_RESCUE_CUT (0.2), tagged
#                         rescued "frac" (see final_frac_rescue); 0 = off.
#   RUSTLE_END_RESCUE     unset = 1 (DEFAULT since 2026-12-09, user, row 2255): PREFIX.final.gtf also holds sub-chain and
#                         retained-intron drops whose own reads end like an isoform of their own (see final_end_rescue,
#                         tags rescued "ends_ism" / "ends_ret"); 0 = off. Internally primed 3' ends are skipped (row 2262;
#                         RUSTLE_END_RESCUE_PRIMED=1 keeps them).
#   RUSTLE_ONEREAD        unset = 1 (DEFAULT since 2026-12-09, user, row 2268): PREFIX.final.gtf also holds the one-read models of
#                         rule S3b whose one-read score is >= RUSTLE_ONEREAD_MIN_SCORE (unset = 0.25; empty = no cut), tagged
#                         oneread "1" (see final_oneread; costs the floor-1 assembly and two BAM passes); 0 = off.
#   RUSTLE_NONCANON       unset = off (strict canonical junctions); u12 = opt-in (register 2449, HUMAN-ONLY claim: mouse and gorilla fail precision, rows 2447 / 2449):
#                         every stage that assembles runs a second assembly in majority-junction mode ($OUT.noncanon.d), on the loci with a candidate
#                         non-canonical intron only (`rustle noncanon-regions`, register 2455), and adds to $OUT.final.gtf its transcripts
#                         whose every non-canonical intron has a U12 donor + branch point, clean strand-voted reads and an ORF across it (`rustle noncanon-admit`);
#                         track = the same step, but $OUT.final.gtf is left as it is and only the junction track $OUT.noncanon.introns.bed is written
#                         dominant = opt-in (register 2675, tested on human, ape and mouse libraries): no second assembly; transcripts whose unusual intron is
#                         what the reads at its place use (see final_dominant)
#                         (register 2452: holds in mouse, human and gorilla as introns, 0.52-1.00 annotated); u12 writes the track too
#   RUSTLE_FAMILY_MEMBERS   unset = 0 (off, DEFAULT since 2026-12-28, user, rows 2665 / 2667: 97 % of the added models rest on one read; docs/FAMILIES.md).
#                         1 = OPT-IN (row 2605, the default from 2026-12-22 to 2026-12-28): PREFIX.final.gtf also holds a model for
#                         each paralog of a gene family that has reads but got no transcript: a chain of PREFIX.ranked.gtf, a chain of >= 3 reads with a non-canonical intron, or a model
#                         of unspliced reads, whose reading frame aligns to that of another transcribed locus: a CANDIDATE MEMBER, the relative can be distant. Tagged rescued "family",
#                         family_like "RELATIVE", primed "1" when unspliced with a 3' end that looks internally primed (row 2652) and all_reads_tied "1" when every read fits another place as well (row 2664), both labels; also alone in PREFIX.family_members.gtf (`rustle family-members`; needs mmseqs, minimap2
#                         and oriented reads). More paralogs found, transcript precision 0.6-1.4 points lower
#                         dna = OPT-IN (row 2642): family-wise assembly inside the called families. The step runs at the end of stage `families` with
#                         relatives by DNA alone (no mmseqs); its transcripts carry family_id and are in the family tables, and called families keep
#                         every member; shares_family_locus "1" = two or more exons overlap another locus of the same family (row 2666, a label). A quarter of the extra family genes of 1, precision 0.04-0.11 points lower. A second all-against-all
#   RUSTLE_RELATIVE_RESCUE  1 = OPT-IN, only with RUSTLE_FAMILY_MEMBERS=dna: then also the step of 1 for the places still empty, tagged
#                         rescued "relative" and alone in PREFIX.relative_rescue.gtf (reading frames, mostly older relatives; needs mmseqs)
#   RUSTLE_FAMILY_PRIMED_DROP  1 = OPT-IN (row 2649), only with RUSTLE_FAMILY_MEMBERS=dna: an added unspliced transcript whose 3' end looks internally
#                         primed (A-rich genome after it, no AATAAA / ATTAAA before it) is written to PREFIX.family_members.primed.gtf, not to
#                         PREFIX.final.gtf; its locus stays in the family tables. Some real single-exon genes lose their transcript too
#   RUSTLE_FAMILY_FRAGMENTS  unset = 0 (DEFAULT since 2026-12-28, user, rows 2657 / 2659): both forms of RUSTLE_FAMILY_MEMBERS leave out a model that keeps an
#                         intron of a transcript of PREFIX.final.gtf inside an exon, or whose introns are a consecutive part of one's. 1 = keep them, as before
#   RUSTLE_FAMILY_MIN_EXONS  unset = 3 (DEFAULT since 2026-12-28, user, row 2663): both forms of RUSTLE_FAMILY_MEMBERS only add transcripts of at least so many exons;
#                         1 = all, as before (2 = all spliced ones). Added transcripts say how similar they are to their relative: family_dna_identity over
#                         family_dna_aligned of their bases, family_protein_identity (reading frames) when that found the relative
#   RUSTLE_GTF_COUNTS     unset = 2 (DEFAULT since 2026-12-25, user, row 2623; 1 = the default from 2026-12-22, row 2607): TPM, cov and the new attribute `count` of PREFIX.final.gtf and
#                         PREFIX.guided.gtf come from the BAM, every primary read shared among the transcripts it fits. 0 = from `reads` (whole
#                         chains only), as before. On simulated human reads the loci within 20 % of the true amount go from 0.52 to 0.66, the
#                         spliced transcripts from 0.37 to 0.47; which transcripts are reported does not change
#                         2 = as 1, and reads that only run past a model's own end count too; PREFIX.final.genes.tsv holds amounts per gene
#   RUSTLE_GTF_SHARE_TIES unset = 1 (DEFAULT since 2026-12-28, user, row 2668; 0 = such a read counts at its primary alone, as before): with RUSTLE_GTF_COUNTS 1 or 2 a
#                         read that fits several places equally well (same ms) is shared equally over those where it fits a transcript. The aligner's choice of
#                         the primary among them is arbitrary. Planted copies with less than half of their reads 1,824 -> 1,649 of 12,430; the summed error stays
#                         Several samples: PREFIX.counts.tsv follows the same switch (row 2669); isoform usage error -8 %, on 10 of 10 planted sets
#   RUSTLE_FINAL_ENDS     unset = both (DEFAULT since 2026-12-15, user, row 2427; 0 = off, PREFIX.final.gtf keeps the most extended read at both ends): 3 | 5 | both
#                         moves those ends of the spliced transcripts of PREFIX.final.gtf by the supported-end rule of row 1992 (see
#                         final_ends; tag ends_moved). Chains do not change. 5' gains on human and loses against gorilla RefSeq starts; LRGASP
#                         row 2427: WTC11 / mouse ES both ends at the annotated ends 0.26 / 0.29 -> 0.45, 5' CAGE-or-annotation 0.78 -> 0.94.
#   RUSTLE_TIED_FRAGMENTS=1   opt-in (row 2243): PREFIX.final.gtf loses the fragments carried only by tied reads (see
#                         final_tied_fragments); list in PREFIX.tied_fragments.tsv.
#   RUSTLE_PARTNER_DROP        1 = OPT-IN (row 2635), with --partners: PREFIX.final.gtf loses the transcripts of <= 2 reads a partner library should show and does not
#   RUSTLE_MISALIGNED          unset = 1 (DEFAULT since 2026-12-29, user, row 2678; 0 = off): PREFIX.final.gtf loses the transcripts of one intron with an alignment error within 3 bases of it in every read
#   RUSTLE_UNSPANNED           unset = 1 (DEFAULT since 2026-12-29, user, row 2686; 0 = off): PREFIX.final.gtf loses the unspliced transcripts of 3 kb or more of which no read covers half (put together from scattered shorter reads)
#   RUSTLE_CONTAINED           unset = 1 (DEFAULT since 2026-12-29, user, row 2682; 0 = off): PREFIX.final.gtf loses the transcripts of fewer than 5 reads that lie wholly inside a longer one (pieces of broken molecules)
#   RUSTLE_SEPARATE_LOCI       unset = 1 (DEFAULT since 2026-12-29, user, row 2683; 0 = off): PREFIX.final.gtf loses the transcripts that join two loci with under a tenth of the reads of each, and a gene_id in separate pieces is split
#   RUSTLE_PRIMED_PIECES       unset = 1 (DEFAULT since 2026-12-29, user, row 2684; 0 = off): in a library with much priming inside the RNA (measured on its own transcripts) PREFIX.final.gtf loses the pieces of longer transcripts that end before genomic A's or start inside an exon
#   RUSTLE_UNALIGNED_ENDS      1 = OPT-IN (row 2688): PREFIX.final.gtf loses the spliced transcripts with 30 or more unaligned bases (no poly-A tail) at an end of three quarters of their reads; an untrimmed library stays as it is
#   RUSTLE_TEMPLATE_SWITCH     unset = 1 (DEFAULT since 2026-12-25, user, row 2631; 0 = off): PREFIX.final.gtf loses the transcripts of one intron with a direct repeat of >= 10 bases at its edges
#   RUSTLE_LONG_INTRON_RIVAL   unset = 1 (DEFAULT since 2026-12-19, user, row 2511; 0 = off): PREFIX.final.gtf loses the transcripts carrying an intron > 200 kb
#                         when >= half of its primary reads have another record within AS 10 without one (a shorter splice or
#                         unspliced: a cross-copy jump that minimap2 -G 400k allows). Held out 0-3 introns, no correct chain; mouse ES 67.
#                         List in PREFIX.long_introns.tsv.
#   --seed-ties strict|all|gated   (RUSTLE_SEED_TIES)
#                         strict (DEFAULT since 2026-12-09, user, row 2241) = the main assembly reads ONLY primaries with
#                         mapping quality >= RUSTLE_SEED_MIN_MAPQ (0 = EVERY primary: DEFAULT since 2026-12-09, user,
#                         rows 2242 / 2243; 20 = the rule of row 2241, which dropped primaries under 20 that lead
#                         their second place by 4+ ms and lost planted isoforms) and, of a read whose second place is within
#                         RUSTLE_SEED_TIE_GAP (0 = EXACT TIES ONLY: DEFAULT since 2026-12-22, user, row 2584; 3 = the rule of 2026-12-10 to 12-21, 10 = that of 2026-12-09 evening) of its best ms, every alignment within that gap (primary and
#                         secondaries). Row 2584: what the alignments 1-3 ms under the best add is 13-536 transcripts a sample, real
#                         in 0.17-0.40 by read origin on three individuals (ordinary thin transcripts 0.98-0.99); planted sets and
#                         annotated copies do not change. With a cut set, a primary under it without a tie is left out
#                         (`rustle seed-rule --mode strict`). The user chose it knowing row 2143: with a
#                         cut of 40 planted young copies were lost.
#                         RUSTLE_SEED_REPICK=1 (OPT-IN, user 2026-12-10, row 2329; unset = 0 = no change): with strict, a tied
#                         read whose primary lies where NO clear read lies (clear = a primary with no other alignment within
#                         10 ms) and whose tied alignment at another place has clear reads is re-placed there: that alignment
#                         seeds as the read's primary, its other alignments are left out (`seed-rule --repick`; the moved
#                         reads are listed in PREFIX.seed_repick.tsv). About 1 % of tied reads move. Planted reads: 5 right
#                         moves per wrong one; real reads (HG002 on nine references): 7 to 1 in total, not better than the
#                         primary on four of eight references. One more pass over the BAM. Not a default.
#                         --avoid BED (OPT-IN; every stage that reads the BAM, one sample or several): the reads of the BED's regions
#                         (rRNA arrays, satellites, other repeats that cost time) are left out before the first stage (`rustle
#                         avoid-regions`): a read goes with all its alignments when at least half of its primary's aligned bases
#                         lie in the BED; of the other reads only their secondary / supplementary alignments in it go. Every stage
#                         then reads PREFIX.avoid.bam (a copy of the BAM; reused while BAM and BED are the same files). BED contigs must be named
#                         as in the BAM. Called stage by stage, give --avoid each time. RUSTLE_EXCLUDE_BED is another thing: it
#                         keeps the transcripts and skips families in `assign`. docs/PIPELINE.md, section 11e.
#                         --label-repeats FILE (OPT-IN; = RUSTLE_LABEL_REPEATS): transcripts of PREFIX.final.gtf with at least half of their exon
#                         bases in one repeat class get repeat_class and repeat_share (`rustle gtf-repeats`). FILE = RepeatMasker's .out
#                         or a BED with the class in column 4, .gz or not. A label only: no read or transcript is left out.
#                         RUSTLE_PANEL_PSV=1 | TABLE (OPT-IN, row 2604; unset / 0 = no change): before the first stage, a read whose bases fit
#                         the known human alleles of another copy better (>= 99 : 1) gets its primary there (`rustle panel-psv label`):
#                         the reference carries one person's version of each copy, and another person's read of copy A can look
#                         more like the reference's copy B. 1 = FASTA.panel_psv.tsv; TABLE = a file of `rustle panel-psv table`. Every
#                         stage then reads PREFIX.panel_psv.bam (a copy of the BAM); the reads are in PREFIX.panel_psv.tsv. Four
#                         people outside the panel: 412 wrong primaries fixed, 15 right ones broken, of 1,967 wrong; real HG002
#                         reads 149 / 3, 136 of them at one gene (CCZ1B). Stages all, merged and assemble.
#                         all = the default of 2026-12-07 to 2026-12-09 (row 2204, arm W): every primary, secondaries the
#                         own pool's gates admit, and every exact ms tie. gated = only what the gates admit.
#   RUSTLE_SEED_POOL / RUSTLE_SEED_AS_RATIO set the same two as defaults (a flag wins; a malformed exported ratio is refused,
#   a valid one is ignored by the other pools). The pool the flag names is the pool the binary gets: an exported
#   RUSTLE_GTF_SECONDARY* of the shell is overridden (primary: unset; all: ratio and table unset), so those three variables
#   cannot contaminate a comparison between pools (other exported RUSTLE_* read-pool knobs still reach the binary;
#   bench/seed_pool/run.sh refuses any exported RUSTLE_*). One behaviour change: `--no-seed-secondaries` with an exported
#   RUSTLE_GTF_SECONDARY* used to let it through, and now unsets it (the default and the legacy flags are otherwise
#   byte-identical to the earlier driver, stub-checked). If the best-AS table is empty or from another BAM the binary says
#   so in PREFIX.assemble.log and the good pool fails with status 3 instead of running a wider pool. The
#   pool is announced in the log ("seeding pool: ..."), recorded in PREFIX.merged.env when it is not the default, and
#   changes nothing but that environment: the arguments of copy_assign are the same for every pool. Use a different
#   --out PREFIX per pool (bench/seed_pool/run.sh does, and prints the comparison). --as-table FILE reads (or builds, when absent
#   or made from another BAM) the best-AS table there instead of PREFIX.molecules.tsv, so many pools and widths share one pass over
#   --guide ANNOTATION.gtf[.gz] (assemble; opt-in, register 1622): also write PREFIX.guided.gtf = the de novo assembly with the
#   guide's transcripts that have a full-chain primary alignment added, and without de novo chains that are fragments or
#   intron-retaining versions of guide chains, have a new intron beside guide introns and < 10 reads, or lie outside the guide
#   with < 3 reads (`rustle guide`, src/guide.rs). PREFIX.gtf and every later stage stay de novo. Since register 1934
#   (2026-11-24) the rule reads PREFIX.final.gtf (PREFIX.gtf when there is none); RUSTLE_GUIDED_INPUT=raw = PREFIX.gtf as before.
#   RUSTLE_GUIDE_PARTIAL=1 (opt-in, register 2327 Amendment 2; unset = off): a guide transcript without a full-chain read is also
#   added when a primary read fits it and no other path (a contiguous run of its introns, ends within 10 bases of its exons; paths =
#   guide chains + assembled chains the guide does not explain); tagged guide "partial". Simulated mouse reads: 700 added, 646 expressed.
#   DEFAULT since 2026-12-10 (user, register 2328 Amendment 1; RUSTLE_GUIDE_JUNCTIONS=0 = the product before): a guide transcript
#   without a full-chain read is also added when every one of its introns is in a primary read and a primary read fits it (the gate
#   of StringTie -G plus a fitting read); tagged guide "junctions". Human quarter sample: 18,332 added, 4,769 confirmed by held-back reads.
#   RUSTLE_GUIDE_FRAGMENTS=N (opt-in, register 2676; unset or 0 = off): a de novo chain that is a fragment of a guide transcript and
#   has >= N reads is kept when no guide transcript that contains it is written; without it such a gene can vanish from the output.
#   For finding genes with reads, not transcripts: about 6 % (N=1) / 12 % (N=10) of the kept chains equal a hidden RefSeq transcript.
#   DEFAULT since 2026-12-29 (user, register 2680; RUSTLE_GUIDE_CLOSE_GAPS=0 = the product before): guide exons < 20 bases apart are joined
#   first. RefSeq splits exons by 1-2 bases to repair a frame; read as introns they make the assembled full transcript a "fragment".
#   the BAM. --contig NAME[,NAME...] (assemble) assembles those contigs only, rustle copy-assign --region NAME:0-LEN (--regions FILE for
#   several) with LEN from FASTA.fai, in place of --genome-wide: the products equal the genome-wide run's on that contig (docs/archive/2026-09/CONTAINER_HEADROOM_2026-09-30.md) and it
#   makes a pool comparison on one contig a matter of minutes; the families, assign and flag stages read whatever assembly is there.
# The splice index is needed by `candidates` (the consensus sequences' genome hits) and `flag` (home search); the
# annotation (--gff) by `flag` only (IG/TR screen).
# Environment: RUSTLE_POLISH_SUBCHAIN=tag|drop adds `--polish-subchain` to `assemble` (default unset = off);
#   RUSTLE_POLISH_TSS=off|tag|rescue|split sets `--polish-tss` for `assemble` (default unset = rescue since 2026-11-01, register 1485);
#   RUSTLE_POLISH_TSS_END=median adds `--polish-tss-end` to `assemble` (default unset = off; register 1487);
#   RUSTLE_POLISH_TES_EXTEND=on adds `--polish-tes-extend` to `assemble` (default unset = off; register 1488);
#   RUSTLE_MONO_MODEL=cluster adds `--mono-model` to `assemble` (default unset = off; register 1489);
#   RUSTLE_FINAL_SUBCHAIN=drop|off: the sub-chain drop as a fourth final.gtf layer (default drop, register 1498);
#   RUSTLE_EXCLUDE_SOFTMASK=0.9 (opt-in, register 1690): assign skips families whose copies are mostly soft-masked (>= that
#     share of exon bases lowercase in --fasta): satellite and transposon-class families, on any masked genome, no BED needed.
#     Does not catch rRNA reliably. May be set together with RUSTLE_EXCLUDE_BED (the lists are joined).
#   RUSTLE_EXCLUDE_BED=BED (rows 1559 / 1749 / 1750): assign skips families whose copies mostly lie in the BED's intervals (a
#     satellite-only list; docs/PIPELINE.md, Datasets). Unset: FASTA.exclude.bed when that sidecar exists (CHM13 has one since 2026-11-15, user);
#     empty: off.
#   RUSTLE_SOLE_CANDIDATE=1 (opt-in): assign reports a contested molecule with one candidate copy as `assigned`
#     (sole_candidate = 1), the default before 2026-11-13. Default now: such a molecule is `tied` (user ruling, registers
#     787 / 1656 / 1695); on A119b that is about 40% of the earlier assigned rows.
#   RUSTLE_EXCLUDE_FASTA=REF.fa (opt-in, register 1691): assign skips families whose copies are mostly covered (>= 50% of the
#     copy sequence) by minimap2 asm20 alignments to REF.fa. For rRNA / rDNA families, which the soft mask does not reach:
#     tools/data/rdna_human.fa (one human 45S unit with its spacer + one 5S unit; finds human and gorilla rDNA families) or
#     tools/data/rdna_human.masked.fa (the unit's own repeats masked: lists no other family, misses Alu-rich spacer transcripts).
#     The lists of the three RUSTLE_EXCLUDE_* switches are joined.
#   RUSTLE_ASSEMBLY_LAYERS=on|off: `assemble` also writes PREFIX.final.gtf, the layered assembly, from a second
#   parallel run (default on; PREFIX.gtf / PREFIX.families.gtf unchanged by construction; registers 1487-1491);
#   RUSTLE_FINAL_END_LAYERS="tssend tesext monomodel" (or `all`; unset = monomodel, THE DEFAULT since 2026-12-22, user, row 2603;
#     none = off, PREFIX.final.gtf as before that day): the end layers of PREFIX.final.gtf only: median 5' ends (register 1487),
#     3' UTR extension (1488), single-exon models from end clusters (1489, rule words RUSTLE_MONO_RULE, unset =
#     fallback,either,nested,min200; empty = the bare rule of 1489). Row 1831: the first two help only where they were tuned.
#     The sub-chain layer (RUSTLE_FINAL_SUBCHAIN) is not one of them and stays on;
#   RUSTLE_POLISH_TES=tag|pas-end adds `--polish-tes` to `assemble` (default unset = off);
#   RUSTLE_POLISH_MONO_PRIMED=0 adds `--no-polish-mono-primed` to `assemble` (default unset = 1 = on since 2026-10-26);
#   RUSTLE_MONO_PRIMED_CONTIG_END=0 (default unset = 1 since 2026-12-23, row 2609): on, the run of A at the very end of a contig (of T at
#     its start) is left out of that filter's window (a spike-in contig that ends in its own poly-A tail);
#   RUSTLE_POLISH_JUNCTION_SNAP=off|equiv|reads sets `--polish-junction-snap` of `assemble` (default unset = reads since
#     2026-11-18, row 1800; needs the BAM index);
#   RUSTLE_POLISH_SPLICED_SHARE=X sets `--polish-spliced-share X` of `assemble` (default unset = 0.05 since row 1848,
#     2026-11-21; 0 = off, the command before; r1801, row 1847): drops a
#     transcript with an intron spliced by less than X of the primary reads across it (0.05 in the r1801 diagnosis);
#   RUSTLE_POLISH_MONO_OVERLAP_RATIO=R adds `--polish-mono-overlap-ratio R` (opt-in, r1801; unset or 0 = off): the single-exon overlap rule
#     keeps a single-exon transcript with at least R times the reads of the spliced transcript it overlaps;
#   RUSTLE_POLISH_ISM_RATIO_3P=R adds `--polish-ism-ratio-3p R` (opt-in, row 1843; unset = off): read ratio of the sub-chain
#     collapse for chains cut at the 3' side only (no longer chain reaches upstream of them); 0 = spared
#   RUSTLE_POLISH_JUNCTION_RATIO=R sets `--polish-junction-ratio R` (default unset = 20 since row 1845, 2026-11-20; 0 = off,
#     the command before): after the polish an intron is re-placed by the neighbour within 10 bp that has at least R times
#     its support (rows 1819, 1835);
#   RUSTLE_GTF_REGROUP=1 adds `--gtf-regroup` to `assemble` (RG3 regroup after polish; default unset = off; needs
#     RUSTLE_BRIDGE_REGROUP=off, whose default contains RG3's split);
#   RUSTLE_BRIDGE_REGROUP=off|f1|f1v2|f1units sets `--bridge-regroup` on `assemble` (unset = f1v2, THE DEFAULT since
#     2026-09-29; off = the 2026-09-25 products, byte for byte). With f1, f1v2 or f1units, `families`, and `flag` without
#     --gff, read PREFIX.families.gtf (f1 / f1v2: the assembly without its bridge transcripts, bridges are relations, not
#     loci; f1units, OPT-IN: each bridge transcript replaced by its UNITS, the exon runs between its bridge introns, see
#     rustle copy-assign --help); every stage derives the mode the same way (BRIDGE_MODE below);
#   RUSTLE_BRIDGE_UNITS_LIST=FILE (f1units only; no whitespace in the path) adds `--bridge-units-list FILE` to `assemble`:
#     the transcripts and introns to cut come from FILE (any detector, e.g. `rustle units-from-annotation`) and F1's own
#     read evidence is not consulted;
#   RUSTLE_FAMILY_RELATIONS=1 adds `--emit-relations` to `families` (PREFIX.fam.relations.tsv, PREFIX.fam.members_by_locus.tsv:
#     one relation record per split transcript and the members of each family by locus; default unset = off);
#   RUSTLE_MIN_COV_SHORTER=C sets `rustle mcl-families --min-cov-shorter C` on `families` (unset = the binary's own default,
#     0.70 since 2026-09-29, nothing passed; 0 = the 2026-09-25 edge weights);
#   RUSTLE_REPRESENTATIVE=most-reads|most-junctions sets `rustle mcl-families --representative` on `families`, the transcript that
#     represents each de novo locus (loci.gff3, the copy table). Unset = nothing passed: the binary's default, most-reads
#     (the transcript with the most reads), byte for byte the earlier products; most-junctions = the transcript with the most
#     junctions (gaps >= 50 bp between exons), ties to the most reads — OPT-IN: the arm of
#     docs/archive/2026-10/PREREG_locus_representative_rule_2026-10-04.md, whose held-out decision (2026-10-04) kept most-reads: chr6 clause (a)
#     FAILED, Compara F 0.444 -> 0.372, on pre-f1v2 GTFs (docs/archive/2026-10/LOCUS_REPRESENTATIVE_RULE_2026-10-04.md); an mcl_families
#     without the flag is refused;
#   RUSTLE_FAMILY_CONTAINER=1 adds `--emit-container` to `families` (PREFIX.fam.container*.tsv; default unset = off).
#   RUSTLE_FAMILIES_PRESET=asm5|asm10|asm20 (unset = asm10: DEFAULT since 2026-12-14, user, row 2408; asm20 = the stage before):
#     the minimap2 preset of the `families` all-vs-all of locus spans, i.e. how far apart two copies may be and still align
#     (about 5, 10 or 20 %). asm10 against asm20: `all` 12-26 % faster, the reads tied between copies stay in one family,
#     pair precision +0.01 to +0.09, pair recall -0.01 to -0.08, 7-15 % fewer copies. In the alignment cache key.
#   RUSTLE_FAMILY_EDGE_RULE=share|coverage (default share since 2026-11-09, row 1593): `families` builds edges by exon sharing
#     (`--min-shared-exon-frac 0.0 --min-exon-share ${RUSTLE_MIN_EXON_SHARE:-0.5} --inflation ${RUSTLE_INFLATION:-2.0}`);
#     coverage = the earlier rule (`--min-shared-exon-frac ${RUSTLE_MIN_SHARED_EXON_FRAC:-0.60}`, inflation 2.8), also chosen when
#     RUSTLE_MIN_SHARED_EXON_FRAC is set. The share rule aligns more pairs (exon gate at fraction 0): about 2x the families wall;
#   RUSTLE_SEDEF_BED=FILE turns on SD down-weighting in `families` (unset: FASTA.sedef.bed when that sidecar exists; empty: off) (`--sd-down-weight-bed FILE --sd-down-weight ${RUSTLE_SD_DOWN_WEIGHT:-0.25}`): edges
#     between loci no SEDEF pair links are down-weighted before MCL (row 1580: HG002 held-out +0.160 precision at equal
#     recall; A119b .802/.740 -> .925/.718). Set it whenever the genome has a SEDEF build (human CHM13, gorilla; paths in
#     docs/PIPELINE.md, Datasets); RUSTLE_SD_DOWN_WEIGHT=1 keeps the BED but turns it off. Unset with no FASTA.sedef.bed sidecar, or set empty = off, the earlier products.
#     RUSTLE_SEDEF_BED=sdscan (OPT-IN, user 2026-12-16): the genome's own sd-scan BED in place of SEDEF's (stage `sd` runs first,
#     cached; PREFIX.sd.prefix -> PREFIX.sd.bed), for families, sdcore and relatives; for genomes with no SEDEF build.
#     sd-scan v6 vs SEDEF: recall 0.88 / precision 0.91 on CHM13, down-weighting within the held-out bars (SDSCAN5 Amendment 8).
#     RUSTLE_SEDEF_BED=sdscan-sedef (OPT-IN, rows 2542c / 2552): sd-scan's rows as SEDEF's seeds, then SEDEF's own align + stats
#     as `rustle sd-sedef` (a line-by-line Rust port, row 2552: rows identical to SEDEF's on CHM13 / gorilla / chimpanzee;
#     15-100 min on 72 threads after the scan, cached beside it; RUSTLE_SEDEF_RUNNER="bash tools/sedef/run_sedef.sh" runs SEDEF's
#     own binary instead): SEDEF's table without its 8-12 h search (Soto families: CHM13 ARI 0.919 v SEDEF 0.923; apes pair
#     P / R 0.977-0.992 v SEDEF's).
# `families` is the DE NOVO mode (loci from the assembled GTF). The GUIDED mode (loci = the annotation's gene and
# pseudogene bodies, PREREG_heldout_families_2026-09-20 §2) is not a driver stage (its recipe: git show
# python-2026-12-23:figures/_families_recovery.py, guided_families). Every product carries the PREFIX.
set -euo pipefail
export LC_ALL=C   # one order for every sort whatever the user's language; awk and grep on a GTF are 4x slower in UTF-8 (audit 2026-12-27)
(( BASH_VERSINFO[0] * 100 + BASH_VERSINFO[1] >= 404 )) || { echo "[rustle_pipeline] needs bash 4.4 or newer (this is $BASH_VERSION): empty arrays are expanded under set -u" >&2; exit 2; }
# Run from a snapshot of this file (round-9 audit): bash reads a script as it executes it, so an edit or `git pull` of the
# repo during a multi-hour run spliced old and new code (seen 2026-11-09: "unexpected EOF" after a 10-minute assemble).
# The snapshot keeps size and mtime (cp -p), so the resume records' driver line is unchanged; RP_DRIVER_DIR (no RUSTLE_
# prefix: they must not enter the resume records) keeps the repo's tools/ directory for the sibling scripts and --bin.
# A stage call of `all` runs the same snapshot (its $0 is RP_SNAPSHOT); a call of the repo file (a user, rustle_samples.sh) snapshots.
if [ "${RP_SNAPSHOT:-}" != "$0" ]; then
  export RP_DRIVER_DIR RP_SNAPSHOT RP_OWNER_PID=$$; RP_DRIVER_DIR=$(cd "$(dirname "$0")" && pwd)
  RP_SNAPSHOT=$(mktemp "${TMPDIR:-/tmp}/rustle_pipeline.XXXXXX") && cp -p "$0" "$RP_SNAPSHOT" && exec bash "$RP_SNAPSHOT" "$@" \
    || { echo "[rustle_pipeline] cannot write the driver snapshot in ${TMPDIR:-/tmp}" >&2; exit 1; }
fi
# the process that made the snapshot (exec keeps its pid) removes it at exit; stage calls (other pids) leave it to their parent
if [ "${RP_OWNER_PID:-}" = "$$" ]; then trap 'rm -f "$RP_SNAPSHOT"' EXIT; fi
STAGE=${1:-all}; shift || true
# A newcomer's first call (2026-12-10): --help prints what to run. A `case "$STAGE"` block at column 0, outside every stage's hash.
case "$STAGE" in
  -h|--help|help)
    echo "usage: tools/rustle_pipeline.sh STAGE --bam READS.bam --fasta GENOME.fa --out PREFIX [--threads N] [options]"
    echo "  map       reads -> PREFIX.bam:  map --reads R.fastq.gz|R.bam --reads-type flnc|ccs|ont-cdna|ont-drna --fasta G --out PREFIX"
    echo "  assemble  the transcripts only (PREFIX.gtf)"
    echo "  all       assemble, gene families, per-family report, missing copies; the transcripts are PREFIX.final.gtf"
    echo "  all --bam a.bam,b.bam --samples A,B   several samples: one pooled assembly and PREFIX.counts.tsv (reads per transcript and sample)"
    echo "  --avoid REGIONS.bed   any of these runs without the reads of those regions (rRNA arrays, other repeats)"
    echo "  --label-repeats RMSK.out|CLASSES.bed   mark the transcripts that lie mostly in repeats (repeat_class, repeat_share); none is dropped"
    echo "  usage     differential isoform usage and splicing after a multi-sample all:  usage PREFIX DESIGN.tsv OUT_DIR [--contrast B:A] [--threads N]"
    echo "            (usage --help lists the options, the tables and the single steps)"
    echo "Needs the program (cargo build --release, or --bin DIR) and minimap2 2.30 on PATH,"
    echo "an indexed BAM (.bai) and a FASTA with its .fai. README.md has a quick start; the header of this file lists every stage and switch."
    exit 0;;
esac
ORIG_ARGS=("$@")
# Multi-sample runs (a comma in --bam): tools/rustle_samples.sh takes the whole call (pool, then split). One BAM never enters it.
case "$STAGE" in
  *) for ((i = 0; i + 1 < ${#ORIG_ARGS[@]}; i++)); do
       if [ "${ORIG_ARGS[$i]}" = --bam ] && [[ "${ORIG_ARGS[$((i + 1))]}" == *,* ]]; then
         [ "${RP_OWNER_PID:-}" != "$$" ] || rm -f "$RP_SNAPSHOT"; exec bash "$RP_DRIVER_DIR/rustle_samples.sh" "$STAGE" "${ORIG_ARGS[@]}"
       fi
     done;;
esac
# Stage `map` (row 1973): reads of any long-read type -> PREFIX.bam. It takes --reads, not --bam, so it parses its own
# arguments and exits here. Its function and this `case "$STAGE"` block at column 0 are outside every other stage's hash.
# rs_run COMMAND ARGS...: a command of the one Rust program, $BIN/rustle (src/main.rs). Every step that needs one calls it here or as
# "$BIN/rustle" COMMAND; a program without the command is an error, said here, not a step left out.
rs_run() {
  [ -x "$BIN/rustle" ] || { echo "[rustle_pipeline] no program $BIN/rustle: run \`cargo build --release\`, or name its folder with --bin or RUSTLE_BIN" >&2; return 2; }
  "$BIN/rustle" "$1" --help > /dev/null 2>&1 || { echo "[rustle_pipeline] $BIN/rustle has no command \`$1\` (an old build): run \`cargo build --release\`" >&2; return 2; }
  "$BIN/rustle" "$@"
}
stage_map() {
  local reads="" type="" fasta="" out="" threads=${SLURM_CPUS_PER_TASK:-$(nproc)} preset orient=0 mm=${RUSTLE_MINIMAP2:-minimap2} tmp n
  while [ $# -gt 0 ]; do
    [ $# -gt 1 ] || { echo "[rustle_pipeline] map: $1: unknown argument, or its value is missing" >&2; exit 2; }
    case "$1" in
      --reads) reads=$2; shift 2;; --reads-type) type=$2; shift 2;; --fasta) fasta=$2; shift 2;; --out) out=$2; shift 2;; --threads) threads=$2; shift 2;; --bin) export RUSTLE_BIN=$2; shift 2;;
      *) echo "[rustle_pipeline] map: unknown argument $1 (map takes --reads, --reads-type, --fasta, --out, --threads, --bin)" >&2; exit 2;;
    esac
  done
  [ -n "$reads" ] && [ -n "$type" ] && [ -n "$fasta" ] && [ -n "$out" ] || { echo "[rustle_pipeline] map needs --reads, --reads-type, --fasta and --out" >&2; exit 2; }
  case "$type" in
    flnc) preset="-x splice:hq -uf";; ccs) preset="-x splice:hq"; orient=1;; ont-cdna) preset="-x splice"; orient=1;; ont-drna) preset="-x splice -uf -k14";;
    *) echo "[rustle_pipeline] map: --reads-type must be flnc, ccs, ont-cdna or ont-drna (got '$type')" >&2; exit 2;;
  esac
  [ -s "$reads" ] || { echo "[rustle_pipeline] map: $reads is missing or empty" >&2; exit 2; }
  [ -s "$fasta" ] || { echo "[rustle_pipeline] map: $fasta is missing or empty" >&2; exit 2; }
  command -v "$mm" > /dev/null || { echo "[rustle_pipeline] map: no $mm on PATH; set RUSTLE_MINIMAP2 or PATH" >&2; exit 2; }
  local BIN=${RUSTLE_BIN:-$RP_DRIVER_DIR/../target/release}; rs_run bam-sort --help > /dev/null || exit 2   # said here: the step's stderr is a log
  [ -s "$fasta.fai" ] || rs_run fasta-index "$fasta" || exit 2   # the other stages ask for it
  [ ! -e "$out.bam" ] || { echo "[rustle_pipeline] map: $out.bam exists; remove it or name another --out" >&2; exit 2; }
  mkdir -p "$(dirname "$out")"; tmp="$out.bam.tmp.$$"
  trap 'rm -rf "$tmp" "$tmp".*; exit 143' TERM INT HUP   # a stopped run leaves no half-sorted pieces
  echo "[rustle_pipeline] $(date +%H:%M:%S) map: $reads ($type) -> $out.bam; minimap2 $preset" >&2
  { case "$reads" in *.bam) rs_run bam-fastq "$reads";; *.gz) gzip -dc "$reads";; *) cat "$reads";; esac; } \
    | { if [ "$orient" = 1 ]; then rs_run orient-reads 2> "$out.map.orient.log"
        elif [ "$type" = ont-drna ]; then awk 'NR % 4 == 2 { gsub(/U/, "T"); gsub(/u/, "t") } 1'   # direct-RNA basecallers may write U (ENCFF155CFF does)
        else cat; fi; } \
    | "$mm" -a $preset --eqx -Y -N 50 -p "${RUSTLE_MAP_P:-0.8}" --secondary=yes -t "$threads" "$fasta" - 2> "$out.map.mm2.log" \
    | rs_run bam-sort "$tmp" --threads "$threads" --mem-gb "$(( threads < 16 ? 2 * threads : 32 ))" > "$tmp.n" \
    || { rm -rf "$tmp" "$tmp".*; echo "[rustle_pipeline] map: failed (see $out.map.mm2.log)" >&2; exit 1; }
  mv "$tmp" "$out.bam"; mv "$tmp.bai" "$out.bam.bai"; n=$(cat "$tmp.n"); rm -f "$tmp.n"
  [ "$orient" = 0 ] || cat "$out.map.orient.log" >&2
  echo "[rustle_pipeline] $(date +%H:%M:%S) map: $n reads aligned -> $out.bam (next: STAGE --bam $out.bam --fasta $fasta --out PREFIX)" >&2
}
# usage: `rustle usage` (src/usage.rs) on a multi-sample run.
stage_usage() {
  local a=() BIN=${RUSTLE_BIN:-$RP_DRIVER_DIR/../target/release}
  while [ $# -gt 0 ]; do case "$1" in --bin) BIN=$2; shift 2;; *) a+=("$1"); shift;; esac; done
  RUSTLE_DRIVER=$RP_DRIVER_DIR/rustle_pipeline.sh rs_run usage "${a[@]}"
}
case "$STAGE" in
  map) stage_map "${ORIG_ARGS[@]}"; exit 0;;
  usage) stage_usage "${ORIG_ARGS[@]}"; exit $?;;
esac
BAM=""; AVOID=""; FASTA=""; OUT=""; INDEX=""; GFF=""; GUIDE=""; NAMES=""; THREADS=4; THREADS_SET=0; BIN="${RUSTLE_BIN:-$RP_DRIVER_DIR/../target/release}"; CONFIRM=(); FOREIGN=(); SEED_POOL=${RUSTLE_SEED_POOL:-}; SEED_RATIO=${RUSTLE_SEED_AS_RATIO:-0.98}; SEED_RATIO_FLAG=0; AS_TABLE=""; CONTIG=""; CONTIG_FLAG=0; CACHE=1; INSPECT=0
PIECEWISE=0; MAX_PIECES=0; BUDGET_S=0; PIECE_RECORDS=0; PIECE=""
LEGACY_CATALOG=0; CANDIDATES=0; DELTA=0.00958; CAND_MAX=1000
# `all --to STAGE` stops after STAGE (the escape hatch: `--to families` = the loci and their copy table before any read is
# assigned, 2026-10-30 NEXT TARGETS item 2); `--from STAGE` starts there (the earlier products must exist).
TO_STAGE=; FROM_STAGE=
INDEX_GB=8; LOW_MEM=0; NO_FLAG=0; RESUME=1; MAX_WINDOW_RECORDS=${RUSTLE_MAX_WINDOW_RECORDS:-0}
while [ $# -gt 0 ]; do
  [ $# -gt 1 ] || case "$1" in   # the last word: a switch, or an option that lacks its value
    --boundary|--copies|--families|--divergent|--seed-secondaries|--no-seed-secondaries|--cache|--no-cache|--debug|--inspect|--piecewise|--legacy-catalog|--candidates|--no-candidates|--low-mem|--no-flag|--no-resume) ;;
    *) echo "[rustle_pipeline] $1: unknown argument, or its value is missing" >&2; exit 2;;
  esac
  case "$1" in
    --bam) BAM=$2; shift 2;; --fasta) FASTA=$2; shift 2;; --out) OUT=$2; shift 2;; --index) INDEX=$2; shift 2;;
    --guide) GUIDE=$2; shift 2;;
    --names) NAMES=$2; shift 2;;
    --avoid) AVOID=$2; [ -s "$AVOID" ] || { echo "[rustle_pipeline] --avoid: no such BED, or an empty one: '$AVOID'" >&2; exit 2; }; shift 2;;
    --label-repeats) [ -s "$2" ] || { echo "[rustle_pipeline] --label-repeats: no such file, or an empty one: '$2'" >&2; exit 2; }; export RUSTLE_LABEL_REPEATS=$2; shift 2;;
    --target) TARGET=$2; shift 2;; --target-gtf) TARGET_GTF=$2; shift 2;;   # stage xlift (register 2526)
    --target-bam) TARGET_BAM=$2; shift 2;; --boundary) XLIFT_BOUNDARY=1; shift;;   # stage xlift: read check, boundary check (registers 2530 / 2536b)
    --copies) XLIFT_COPIES=1; shift;; --families) XLIFT_FAMILIES=1; shift;;   # stage xlift: lift --copies (register 2530); per-family cross-genome transcriptome graphs
    --species) XLIFT_SPECIES=$2; shift 2;;   # stage xlift --families: SPECIES.tsv (tag TAB genome.fa TAB lift-prefix [TAB assembly.gtf]) = a panel per family graph
    --partners) # BAMs of OTHER libraries of the same species, comma-separated (= RUSTLE_ONEREAD_PARTNERS, colon-separated; row 1808)
      for _p in ${2//,/ }; do [ -s "$_p" ] || { echo "[rustle_pipeline] --partners: no such BAM '$_p'" >&2; exit 2; }; done
      export RUSTLE_ONEREAD_PARTNERS=${2//,/:}; shift 2;;
    --divergent) export RUSTLE_STRICT_FAMILIES=1; shift;;   # row 2408: `all` also runs stage `proteins` (the gene-family tier)
    --gff) GFF=$2; shift 2;; --threads) THREADS=$2; THREADS_SET=1; shift 2;; --bin) BIN=$2; shift 2;;
    --confirm) CONFIRM+=(--confirm "$2"); shift 2;; --foreign) FOREIGN+=(--foreign "$2"); shift 2;;
    --seed-pool) SEED_POOL=$2; shift 2;; --seed-metric) RUSTLE_SEED_METRIC=$2; shift 2;; --seed-ties) RUSTLE_SEED_TIES=$2; shift 2;; --seed-as-ratio) SEED_RATIO=$2; SEED_RATIO_FLAG=1; shift 2;; --as-table) AS_TABLE=$2; shift 2;;
    --contig) CONTIG=$2; CONTIG_FLAG=1; shift 2;;
    --seed-secondaries) SEED_POOL=good; shift;; --no-seed-secondaries) SEED_POOL=primary; shift;;
    --cache) CACHE=1; shift;; --no-cache) CACHE=0; shift;; --debug) RP_DEBUG_FLAG=1; shift;; --inspect) INSPECT=1; shift;;
    --piecewise) PIECEWISE=1; shift;; --max-pieces) MAX_PIECES=$2; shift 2;; --budget-s) BUDGET_S=$2; shift 2;;
    --piece-records) PIECE_RECORDS=$2; shift 2;; --piece) PIECE=$2; shift 2;;
    --legacy-catalog) LEGACY_CATALOG=1; shift;; --candidates) CANDIDATES=1; shift;; --no-candidates) CANDIDATES=0; shift;;
    --to) TO_STAGE=$2; shift 2;; --from) FROM_STAGE=$2; shift 2;;
    --delta) DELTA=$2; shift 2;; --cand-max-reads) CAND_MAX=$2; shift 2;;
    --index-gb) INDEX_GB=$2; shift 2;; --low-mem) LOW_MEM=1; shift;; --no-flag) NO_FLAG=1; shift;; --no-resume) RESUME=0; shift;;
    --max-window-records) MAX_WINDOW_RECORDS=$2; shift 2;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
# JOB_THREADS: without --threads, every CPU of the job for the steps whose products do not depend on the thread count
# (families' all-vs-all, as_table, the flag scan and verdict, the index build; round-37 audit). The settings records keep
# $THREADS, so a resumed run is not rerun for it.
JOB_THREADS=$THREADS; [ "$THREADS_SET" = 1 ] || JOB_THREADS=${SLURM_CPUS_PER_TASK:-$(nproc)}
# --candidates and --legacy-catalog name two different copy tables for assign: refused together, whatever the stage.
case "$STAGE" in
  *) if [ "$CANDIDATES" = 1 ] && [ "$LEGACY_CATALOG" = 1 ]; then
       echo "[rustle_pipeline] --candidates and --legacy-catalog exclude each other (assign reads the families' copy table with its candidates, or the legacy catalog): drop one" >&2; exit 2
     fi;;
esac
# Register 1812 (user, 2026-11-19): the stage `assemble` on its own seeds with primary alignments unless a pool is named (flag,
# RUSTLE_SEED_POOL, or --seed-as-ratio / --as-table, which belong to good); every other stage, `all` included, keeps good.
# `all` with no pool named and no width for good (user 2026-11-27, register 1984): the main assembly is seeded with own, every
# other stage keeps good (RP_ASM_OWN; `--seed-pool good` = the default before that date, good for the main assembly too).
# DEBUG MODE (user 2026-12-21, for the release): caches are written in debug mode only. Debug mode = --debug (or --cache), or
# RUSTLE_DEBUG=1 in the environment, or a file .rustle_debug beside tools/ (untracked: a development checkout stays in debug
# mode, a clone does not); --no-cache and RUSTLE_DEBUG=0 turn it off. It switches PREFIX.cache/ and
# PREFIX.soto.famcn.matrix; products are the same with and without. RP_DEBUG carries it to the stages `all` starts and
# RUSTLE_DEBUG leaves the environment, so it is in no cache key and no resume record. Stage sd reuses a finished scan unless
# --no-cache is given (the scan is that stage's product; outside debug mode it lies in PREFIX.sd.d, not PREFIX.cache); --inspect is a debug dump and turns debug mode on. A `case "$STAGE"` block, as the checks above (figures' code hash).
case "$STAGE" in
  *) SD_REUSE=1; : "${RP_DEBUG:=${RUSTLE_DEBUG:-$([ -e "$RP_DRIVER_DIR/../.rustle_debug" ] && echo 1 || echo 0)}}"; unset RUSTLE_DEBUG
     case "$RP_DEBUG" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_DEBUG must be 0 or 1 (got '$RP_DEBUG')" >&2; exit 2;; esac
     export RP_DEBUG; CACHE=$RP_DEBUG; _nc=0; _in=0
     for _a in ${ORIG_ARGS[@]+"${ORIG_ARGS[@]}"}; do case "$_a" in --debug|--cache) CACHE=1;; --inspect) CACHE=1; _in=1;; --no-cache) _nc=1;; esac; done
     # stage sd keeps its scan in PREFIX.cache only in debug mode, else in PREFIX.sd.d (--no-cache rescans into the same place)
     SD_ROOT=sd.d; [ "$CACHE" != 1 ] || SD_ROOT=cache
     if [ "$_nc" = 1 ]; then CACHE=0; SD_REUSE=0; fi
     if [ "$_nc$_in" = 11 ]; then echo "[rustle_pipeline] --inspect writes its dumps into PREFIX.cache (debug mode): drop --no-cache" >&2; exit 2; fi;;
esac
RP_ASM_OWN=0; if [ -z "$SEED_POOL" ] && [ "$STAGE" = all ] && [ "$SEED_RATIO_FLAG" = 0 ]; then RP_ASM_OWN=1; fi
if [ -z "$SEED_POOL" ]; then if [ "$STAGE" = assemble ] && [ "$SEED_RATIO_FLAG" = 0 ] && [ -z "$AS_TABLE" ]; then SEED_POOL=primary; else SEED_POOL=good; fi; fi
# User 2026-12-01: the assembly is seeded at 0.99 (assemble on its own, and the own pool: RP_OWN_RATIO); a width given by flag or
# RUSTLE_SEED_AS_RATIO wins, and the family stages pass theirs (0.98) to the assemble runs they start.
RP_FAMILY_RATIO=$SEED_RATIO   # the width before the 0.99 of `assemble` named alone: what the family stages use (stage_oneloci)
RP_OWN_RATIO=0.99; if [ "$STAGE" = assemble ] && [ "$SEED_RATIO_FLAG" = 0 ] && [ -z "${RUSTLE_SEED_AS_RATIO:-}" ]; then SEED_RATIO=0.99; fi
# what the caller set, for the floor-1 runs (0 unless set); global since the audit of 2026-12-03: oneread / multicopy / copies called
# by name never ran stage_assemble, so a caller's RUSTLE_DUP_COUNT=1 was dropped there
: "${RP_DUP_COUNT_USER=${RUSTLE_DUP_COUNT:-}}"
# The seeding pool (see the SEEDING POOL note above): a misspelling must not quietly run another pool. Same `case "$STAGE"`
# form as the check above.
case "$STAGE" in
  *) case "$SEED_POOL" in
       primary|good|all|own) ;;
       *) echo "[rustle_pipeline] --seed-pool (RUSTLE_SEED_POOL) must be primary, good, own or all (got '$SEED_POOL')" >&2; exit 2;;
     esac
     # Row 2204 (2026-12-07): the score the own pool reads. ms = the score minimap2 ranks by, the DEFAULT (user 2026-12-07);
     # as = AS, the rule before that date (--seed-metric as --seed-ties gated = that assembly, byte for byte). --seed-ties all
     # (DEFAULT, user 2026-12-07) = every secondary that ties exactly on ms with the read's best seeds too, whatever the gates
     # say: an unresolvable read seeds every place it ties at; gated = only where the rule admits it. Exported so the stages `all` starts read the same two; they act on the own pool only.
     case "${RUSTLE_SEED_METRIC:=ms}" in as|ms) ;; *) echo "[rustle_pipeline] --seed-metric (RUSTLE_SEED_METRIC) must be as or ms (got '$RUSTLE_SEED_METRIC')" >&2; exit 2;; esac
     case "${RUSTLE_SEED_TIES:=strict}" in gated|all|strict) ;; *) echo "[rustle_pipeline] --seed-ties (RUSTLE_SEED_TIES) must be strict, all or gated (got '$RUSTLE_SEED_TIES')" >&2; exit 2;; esac
     case "${RUSTLE_SEED_MIN_MAPQ:=0}" in ''|*[!0-9]*) echo "[rustle_pipeline] RUSTLE_SEED_MIN_MAPQ must be a whole number (got '$RUSTLE_SEED_MIN_MAPQ')" >&2; exit 2;; esac
     case "${RUSTLE_SEED_TIE_GAP:=0}" in ''|*[!0-9]*) echo "[rustle_pipeline] RUSTLE_SEED_TIE_GAP must be a whole number (got '$RUSTLE_SEED_TIE_GAP')" >&2; exit 2;; esac
     # row 2329 (OPT-IN, user 2026-12-10): 1 = a tied read is re-placed where the clear reads are (`seed-rule --repick`); a rule of the strict pool
     case "${RUSTLE_SEED_REPICK:=0}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_SEED_REPICK must be 0 or 1 (got '$RUSTLE_SEED_REPICK')" >&2; exit 2;; esac
     if [ "$RUSTLE_SEED_REPICK" = 1 ] && [ "$RUSTLE_SEED_TIES" != strict ]; then echo "[rustle_pipeline] RUSTLE_SEED_REPICK=1 needs --seed-ties strict (got '$RUSTLE_SEED_TIES')" >&2; exit 2; fi
     export RUSTLE_SEED_METRIC RUSTLE_SEED_TIES RUSTLE_SEED_MIN_MAPQ RUSTLE_SEED_TIE_GAP RUSTLE_SEED_REPICK
     if [ "$SEED_POOL" = own ]; then case "${RUSTLE_SEED_OWN_MAPQ:-0}" in ''|*[!0-9]*) echo "[rustle_pipeline] RUSTLE_SEED_OWN_MAPQ must be a whole number (got '${RUSTLE_SEED_OWN_MAPQ:-}')" >&2; exit 2;; esac; fi
     [[ "$SEED_RATIO" =~ ^(1(\.0+)?|0?\.[0-9]*[1-9][0-9]*)$ ]] || { echo "[rustle_pipeline] --seed-as-ratio (RUSTLE_SEED_AS_RATIO) must be a number in (0, 1] (got '$SEED_RATIO')" >&2; exit 2; }
     if [ "$SEED_RATIO_FLAG" = 1 ] && [ "$SEED_POOL" != good ]; then
       echo "[rustle_pipeline] --seed-as-ratio sets the width of the good pool and only the good pool has one (--seed-pool $SEED_POOL): drop one" >&2; exit 2
     fi
     if [ "$CONTIG_FLAG" = 1 ] && [ -z "$CONTIG" ]; then
       echo "[rustle_pipeline] --contig is empty (an empty shell variable?): name a contig, or drop the flag for a genome-wide run" >&2; exit 2
     fi;;
esac
if [ "$STAGE" = cache-clear ]; then
  [ -n "$OUT" ] || { echo "cache-clear needs --out PREFIX" >&2; exit 2; }
  [ -d "$OUT.cache" ] && du -sh "$OUT.cache" && rm -rf "$OUT.cache"
  exit 0
fi
if [ "$STAGE" = cache-ls ]; then
  [ -n "$OUT" ] || { echo "cache-ls needs --out PREFIX" >&2; exit 2; }
  for d in "$OUT".cache/*/*/; do
    [ -f "$d/DONE" ] || continue
    printf '%s\t%s\t%s\n' "$(du -sh "$d" | cut -f1)" "${d%/}" "$(head -1 "$d/key.tsv")"
  done
  exit 0
fi
# sd (docs/superpowers/specs/2026-10-13-families-layered-hierarchy-design.md): the genome's segmental duplications with the
# vendored sedef-rs (`rustle sd-scan`), once per genome: cached in RUSTLE_SD_CACHE_DIR (default PREFIX.cache) under
# sd/<md5 of the FASTA>-<md5 of sd-scan's version key, 8 hex>/genome.sd.*. PREFIX.sd.prefix names the cached prefix
# that `rustle mcl-families --emit-hierarchy --sd-cache` takes; it is removed first and written only after a hit or a finished
# scan, so a failed run leaves none. Needs --fasta and --out only (no BAM), so it is a stage function plus a
# `case "$STAGE"` block that exits before the shared --bam check.
# The entry is marked done by DONE, written last: one `name<TAB>bytes` line per file of the entry (every genome.sd.* file
# and key.tsv), as src/family.rs's cache entries do. A hit needs the cache on (--no-cache always scans, into the same
# entry), a non-empty DONE and every listed file present with its listed size; anything else is a miss (an empty DONE,
# as this stage wrote before 2026-10-14, included). A miss removes DONE, scans, writes key.tsv, syncs the files, writes
# DONE.tmp and renames it to DONE.
stage_sd() {
  [ -n "$FASTA" ] && [ -n "$OUT" ] || { echo "[rustle_pipeline] sd needs --fasta and --out" >&2; exit 2; }
  [ -s "$FASTA" ] || { echo "[rustle_pipeline] sd: $FASTA is missing or empty" >&2; exit 2; }
  rm -f "$OUT.sd.prefix"
  local key md5 dir hit=0 f="" n="" b="" po=()
  key=$("$BIN/rustle" sd-scan --version-key) || { echo "[rustle_pipeline] sd: $BIN/rustle has no sd-scan; rebuild it" >&2; exit 2; }
  md5=$(md5sum < "$FASTA" | cut -c1-32)
  dir=${RUSTLE_SD_CACHE_DIR:-$OUT.$SD_ROOT}/sd/$md5-$(printf '%s' "$key" | md5sum | cut -c1-8)
  # RP_SD_BED_ONLY=1 (internal, sdscan_bed): only the BED is read, so no decompose (the measured ~60 min was --pairs-only);
  # an entry of its own, so a later full `sd` never takes one without the duplicon tables
  if [ -n "${RP_SD_BED_ONLY:-}" ]; then po=(--pairs-only); dir=$dir-bed; fi
  # one stage per cache entry at a time (held until this stage exits): two misses on a shared cache used to rescan into
  # the same files, truncating the tables the run that finished first was reading
  # (opened for append, read-only when another user's lock file is not ours to write: a shared-cache hit then still runs;
  # NFS needs the writable fd for an exclusive lock, a read-only one locks shared)
  mkdir -p "${dir%/*}"
  # (the braces keep the 2>/dev/null to this open: on a bare exec it would silence the rest of the stage)
  local ro=0
  if { exec 8>> "$dir.lock"; } 2>/dev/null; then flock 8; else exec 8< "$dir.lock" && flock -s 8; ro=1; fi
  if [ "$SD_REUSE" = 1 ] && [ -s "$dir/DONE" ]; then
    hit=1
    while IFS=$'\t' read -r n b || [ -n "$n" ]; do
      [ -n "$n" ] && [ -f "$dir/$n" ] && [ "$(wc -c < "$dir/$n")" = "$b" ] || { hit=0; break; }
    done < "$dir/DONE"
  fi
  if [ "$hit" = 1 ]; then
    echo "[rustle_pipeline] $(date +%H:%M:%S) sd: cached ($dir)" >&2
  else
    # a shared lock (the lock file is not ours to write) does not keep a second scanner out: scan only under our own lock
    [ "$ro" = 0 ] || { echo "[rustle_pipeline] sd: $dir is not a cache hit and $dir.lock is not writable by this user: scan with your own RUSTLE_SD_CACHE_DIR" >&2; exit 2; }
    # soft-mask guard (header entry `sd`): refuse an unmasked large genome rather than let sd-scan be killed for memory
    if [ "${RUSTLE_SD_ALLOW_UNMASKED:-0}" != 1 ] && [ "$(stat -c %s "$FASTA")" -gt 200000000 ]; then
      local low; low=$(head -c 100000000 "$FASTA" | grep -av '^>' | tr -cd 'acgtn' | wc -c)
      [ "$low" -gt 1000000 ] || { echo "[rustle_pipeline] sd: $FASTA is not soft-masked ($low lowercase bases in its first 100 MB): sd-scan needs repeats in lowercase (RepeatMasker / WindowMasker / RED), else it runs out of memory; RUSTLE_SD_ALLOW_UNMASKED=1 scans it anyway" >&2; exit 2; }
    fi
    mkdir -p "$dir"
    rm -f "$dir/DONE" "$dir/DONE.tmp"
    echo "[rustle_pipeline] $(date +%H:%M:%S) sd: rustle sd-scan on $FASTA -> $dir" >&2
    "$BIN/rustle" sd-scan --genome "$FASTA" --out "$dir/genome" --threads "$THREADS" "${po[@]}" > "$OUT.sd.log" 2>&1 \
      || { echo "[rustle_pipeline] sd: sd-scan failed (exit $?); see $OUT.sd.log" >&2; exit 1; }
    printf 'sd\t%s\t%s\t%s\n' "$md5" "$key" "$FASTA" > "$dir/key.tsv"
    sync "$dir"/genome.sd.* "$dir/key.tsv" || { echo "[rustle_pipeline] sd: could not sync the files of $dir; not marked done" >&2; exit 1; }
    for f in "$dir"/genome.sd.* "$dir/key.tsv"; do
      if [ -f "$f" ]; then printf '%s\t%s\n' "${f##*/}" "$(wc -c < "$f")"; fi
    done > "$dir/DONE.tmp"
    sync "$dir/DONE.tmp" && mv "$dir/DONE.tmp" "$dir/DONE" || { echo "[rustle_pipeline] sd: could not write $dir/DONE" >&2; exit 1; }
  fi
  printf '%s\n' "$dir/genome" > "$OUT.sd.prefix"
  exec 8>&-   # the lock guards the entry, not the rest of a run that called this stage (families via sdscan_bed)
  # genome.sd.bed is in SEDEF's final.bed format and parses wherever a SEDEF BED is read (RUSTLE_SEDEF_BED). Scan v5.2's
  # loses about as many families as SEDEF's >= 90% rows in down-weighting (CHM13 runs: 15 / 61 / 56 / 12 vs 20 / 58 / 61 / 15;
  # on the large runs it still splits ~3x the SEDEF pairs those rows split) but scans whole CHM13 in about 60 min on 8 threads with recall 0.88 / precision 0.91 against SEDEF (SDSCAN5 Amendments 3-8, ws/sdscan_2026-12-15); not a default
  echo "[rustle_pipeline] $(date +%H:%M:%S) sd: $(awk -F'\t' '!/^#/ && $11=="ok"' "$dir/genome.sd.pairs.tsv" | wc -l) SD pairs (ok)$([ -s "$dir/genome.sd.families.tsv" ] && echo ", $(awk '!/^#/' "$dir/genome.sd.families.tsv" | wc -l) duplication families"); --sd-cache $dir/genome ($OUT.sd.prefix)" >&2
}
# soto: Soto 2025's SD98 gene families (header entry `soto`). No BAM, so like sd a stage function plus a `case "$STAGE"` block
# that exits before the shared --bam check. Every step's output goes to PREFIX.soto.log; a failing step stops the stage.
stage_expansions() {
  [ -n "$FASTA" ] && [ -n "$OUT" ] && [ -n "$GFF" ] && [ -n "${RUSTLE_EXPANSIONS_GENES:-}" ] || { echo "[rustle_pipeline] expansions needs --fasta, --gff ANNOT, --out and RUSTLE_EXPANSIONS_GENES=GENE1,GENE2" >&2; exit 2; }
  [ -s "$FASTA.fai" ] || { echo "[rustle_pipeline] expansions: $FASTA has no .fai (rustle fasta-index $FASTA)" >&2; exit 2; }
  [ -s "$GFF" ] || { echo "[rustle_pipeline] expansions: $GFF is missing or empty" >&2; exit 2; }
  rs_run expansions --fasta "$FASTA" --annot "$GFF" --genes "$RUSTLE_EXPANSIONS_GENES" \
    --out "$OUT" --threads "$JOB_THREADS" --min-identity "${RUSTLE_EXPANSIONS_MIN_ID:-0.90}" --secondary-ratio "${RUSTLE_EXPANSIONS_P:-0.001}" $([ "${RUSTLE_EXPANSIONS_SEGMENTS:-1}" = 0 ] && echo --no-segments) || { echo "[rustle_pipeline] expansions failed" >&2; exit 1; }
}

stage_partialcopies() {
  local idx="${INDEX:-}"
  [ -n "$BAM" ] && [ -n "$FASTA" ] && [ -n "$OUT" ] && [ -n "$GFF" ] && [ -n "${RUSTLE_PARTIALCOPIES_GENES:-}" ] || { echo "[rustle_pipeline] partialcopies needs --bam, --fasta, --gff ANNOT, --out and RUSTLE_PARTIALCOPIES_GENES=GENE1,GENE2" >&2; exit 2; }
  [ -s "$FASTA.fai" ] || { echo "[rustle_pipeline] partialcopies: $FASTA has no .fai (rustle fasta-index $FASTA)" >&2; exit 2; }
  [ -s "$GFF" ] || { echo "[rustle_pipeline] partialcopies: $GFF is missing or empty" >&2; exit 2; }
  if [ -z "$idx" ] && [ "$FASTA.splice.I8G.mmi" -nt "$FASTA" ]; then idx="$FASTA.splice.I8G.mmi"; fi
  rs_run partial-copies --bam "$BAM" --fasta "$FASTA" --annot "$GFF" --genes "$RUSTLE_PARTIALCOPIES_GENES" \
    --out "$OUT" --threads "$JOB_THREADS" ${idx:+--index "$idx"} || { echo "[rustle_pipeline] partialcopies failed" >&2; exit 1; }
}

stage_unannotated() {
  local idx="${INDEX:-}" m="${RUSTLE_UNANNOTATED_MODELS:-$GFF}" g=
  [ -n "$FASTA" ] && [ -n "$OUT" ] && [ -n "$GFF" ] || { echo "[rustle_pipeline] unannotated needs --fasta, --gff ANNOT and --out" >&2; exit 2; }
  if [ "$m" = assembly ]; then
    m="$OUT.final.gtf"
    if [ -d "$OUT.graph" ] && [ ! "$OUT.graph" -ot "$m" ]; then g="$OUT.graph"; fi
  fi
  [ -s "$FASTA.fai" ] || { echo "[rustle_pipeline] unannotated: $FASTA has no .fai (rustle fasta-index $FASTA)" >&2; exit 2; }
  [ -s "$GFF" ] || { echo "[rustle_pipeline] unannotated: $GFF is missing or empty" >&2; exit 2; }
  [ -s "$m" ] || { echo "[rustle_pipeline] unannotated: the gene models $m are missing or empty" >&2; exit 2; }
  if [ -z "$idx" ] && [ "$FASTA.splice.I8G.mmi" -nt "$FASTA" ]; then idx="$FASTA.splice.I8G.mmi"; fi
  rs_run unannotated-copies --fasta "$FASTA" --annot "$GFF" --models "$m" --out "$OUT" --threads "$JOB_THREADS" \
    ${idx:+--index "$idx"} ${BAM:+--bam "$BAM"} ${g:+--graphs "$g"} || { echo "[rustle_pipeline] unannotated failed" >&2; exit 1; }
}

stage_trees() {
  local rt="rs_run ren-trees" tree="${RUSTLE_TREES_TREE:-}" msa="${RUSTLE_TREES_MSA:-}" t="$OUT.trees"
  [ -n "$OUT" ] || { echo "[rustle_pipeline] trees needs --out" >&2; exit 2; }
  if [ -z "$tree" ]; then
    if [ -n "${RUSTLE_TREES_MANIFEST:-}" ]; then      # the copies are cut out of the panel's assemblies first
      [ -s "$RUSTLE_TREES_MANIFEST" ] && [ -s "${RUSTLE_TREES_REF:-}" ] && [ -n "${RUSTLE_TREES_REGIONS:-}" ] || { echo "[rustle_pipeline] trees: RUSTLE_TREES_MANIFEST needs RUSTLE_TREES_REF (reference FASTA) and RUSTLE_TREES_REGIONS (chr:start-end,...)" >&2; exit 2; }
      $rt copies --manifest "$RUSTLE_TREES_MANIFEST" --ref "$RUSTLE_TREES_REF" --regions "$RUSTLE_TREES_REGIONS" --out "$t" --threads "$JOB_THREADS" \
        ${RUSTLE_TREES_INTRONS:+--introns "$RUSTLE_TREES_INTRONS"} ${RUSTLE_TREES_INDEX_DIR:+--index-dir "$RUSTLE_TREES_INDEX_DIR"} >&2 || { echo "[rustle_pipeline] trees: copy search failed" >&2; exit 1; }
      FASTA="$t.copies.fa"
    fi
    [ -s "$FASTA" ] || { echo "[rustle_pipeline] trees needs --fasta COPIES.fa (the copies of one family) or RUSTLE_TREES_TREE + RUSTLE_TREES_MSA" >&2; exit 2; }
    $rt build --fasta "$FASTA" --out "$t" --threads "$JOB_THREADS" >&2 || { echo "[rustle_pipeline] trees: build failed" >&2; exit 1; }
    tree="$t.trimal.fa.treefile"; msa="$t.trimal.fa"
  fi
  [ -s "$tree" ] && [ -s "$msa" ] || { echo "[rustle_pipeline] trees: tree ($tree) or alignment ($msa) is missing or empty" >&2; exit 2; }
  set -e
  $rt root "$tree" > "$t.rooted.nwk"
  $rt prune "$t.rooted.nwk" > "$t.pruned.nwk" 2> "$t.removed.tsv"
  $rt cut "$t.pruned.nwk" --mode var --msa "$msa" --min-n "${RUSTLE_TREES_MIN_N:-100}" > "$t.var.tsv"
  if grep -q 'CHM13_' "$t.pruned.nwk"; then $rt cut "$t.pruned.nwk" --mode ref > "$t.ref.tsv"; fi
  if [ -n "${RUSTLE_TREES_CALIB:-}" ]; then $rt date "$tree" --calib "$RUSTLE_TREES_CALIB" --clades "$t.var.tsv" > "$t.dates.tsv"; fi
  if [ -n "${RUSTLE_TREES_GENES:-}" ]; then
    $rt units "$t.var.tsv" --genes "$RUSTLE_TREES_GENES" --matrix "$t.units.matrix.tsv" \
      ${RUSTLE_TREES_COUNTS:+--counts "$RUSTLE_TREES_COUNTS"} ${RUSTLE_TREES_GTF:+--gtf "$RUSTLE_TREES_GTF"} > "$t.units.tsv"
  fi
  if [ -n "${RUSTLE_TREES_TRUTH:-}" ]; then
    { for m in var ref; do [ -s "$t.$m.tsv" ] && echo "$m	$($rt clades "$t.$m.tsv" "$RUSTLE_TREES_TRUTH")"; done
      echo "# clades of $RUSTLE_TREES_TRUTH in this tree"; $rt mono "$t.pruned.nwk" "$RUSTLE_TREES_TRUTH"; } > "$t.score.txt"
  fi
  set +e
  echo "[rustle_pipeline] trees: $(grep -vc '^#' "$t.var.tsv") copies in $(grep -v '^#' "$t.var.tsv" | cut -f1 | sort -u | wc -l) groups, $(wc -l < "$t.removed.tsv") tips removed -> $t.var.tsv" >&2
}

stage_soto() {
  [ -n "$FASTA" ] && [ -n "$OUT" ] && [ -n "$GFF" ] || { echo "[rustle_pipeline] soto needs --fasta, --gff ANNOT (CAT BED, GTF or GFF3) and --out" >&2; exit 2; }
  [ -s "$FASTA.fai" ] || { echo "[rustle_pipeline] soto: $FASTA has no .fai (rustle fasta-index $FASTA)" >&2; exit 2; }
  [ -s "$GFF" ] || { echo "[rustle_pipeline] soto: $GFF is missing or empty" >&2; exit 2; }
  [ -x "$BIN/rustle" ] || { echo "[rustle_pipeline] soto: no $BIN/rustle; build it (cargo build --release)" >&2; exit 2; }
  sdscan_bed
  local P=$OUT.soto sedef=${RUSTLE_SEDEF_BED:-$FASTA.sedef.bed} cn=()
  local ch=(--x-chrom "${RUSTLE_SOTO_X:-chrX}" --skip-chroms "${RUSTLE_SOTO_SKIP-chrY,chrM}")
  : > "$P.log"
  soto_step() { echo "[soto] $*" >> "$P.log"; "$BIN/rustle" soto "$@" >> "$P.log" 2>&1 || { echo "[rustle_pipeline] soto: step '$1' failed; see $P.log" >&2; exit 1; }; }
  if [ -n "${RUSTLE_SOTO_SD98_BED:-}" ]; then
    [ -s "$RUSTLE_SOTO_SD98_BED" ] || { echo "[rustle_pipeline] soto: RUSTLE_SOTO_SD98_BED=$RUSTLE_SOTO_SD98_BED is missing or empty" >&2; exit 2; }
    cp "$RUSTLE_SOTO_SD98_BED" "$P.sd98.bed"
  elif [ -s "$sedef" ]; then
    "$BIN/rustle" soto regions --sedef "$sedef" ${RUSTLE_SOTO_IDENTITY_COL:+--identity-col "$RUSTLE_SOTO_IDENTITY_COL"} > "$P.sd98.bed.tmp.$$" 2>> "$P.log" && mv "$P.sd98.bed.tmp.$$" "$P.sd98.bed" \
      || { echo "[rustle_pipeline] soto: regions from $sedef failed; see $P.log" >&2; exit 1; }
  else
    echo "[rustle_pipeline] soto needs SD98 regions: RUSTLE_SOTO_SD98_BED, or a SEDEF table (RUSTLE_SEDEF_BED or $FASTA.sedef.bed)" >&2; exit 2
  fi
  [ -s "$P.sd98.bed" ] || { echo "[rustle_pipeline] soto: no SD98 region (no SD at >= 0.98 identity)" >&2; exit 1; }
  local g=(--annot "$GFF" --sd98-bed "$P.sd98.bed" "${ch[@]}")
  case "${RUSTLE_SOTO_GENESETS:-curate}" in
    curate) soto_step curate "${g[@]}" --full-source sd98 --out-eligible "$P.eligible.tsv" --out-full "$P.full.tsv" --out-dropped "$P.dropped.tsv";;
    s1c) soto_step genesets --out-eligible "$P.eligible.tsv" --out-full "$P.full.tsv";;
    *) echo "[rustle_pipeline] soto: RUSTLE_SOTO_GENESETS=$RUSTLE_SOTO_GENESETS: curate or s1c" >&2; exit 2;;
  esac
  echo "[rustle_pipeline] $(date +%H:%M:%S) soto: $(($(wc -l < "$P.eligible.tsv") - 1)) eligible SD98 genes; exon map-back" >&2
  soto_step edges "${g[@]}" --genome "$FASTA" --threads "$THREADS" --work "$P.edges.d" --out-shared "$P.edges.tsv"
  if [ -n "${RUSTLE_SOTO_FAMCN:-}" ]; then
    cn=(--famcn "$RUSTLE_SOTO_FAMCN" ${RUSTLE_SOTO_FAMCN_COL:+--famcn-col "$RUSTLE_SOTO_FAMCN_COL"})
  elif [ -n "${RUSTLE_SOTO_WSSD_DIR:-}" ]; then
    soto_step famcn "${g[@]}" --wssd-dir "$RUSTLE_SOTO_WSSD_DIR" --bigbedtobed "${RUSTLE_SOTO_BIGBEDTOBED:-bigBedToBed}" --jobs "$THREADS" \
      $([ "$CACHE" != 1 ] || echo --matrix "$P.famcn.matrix") --out "$P.famcn.tsv"   # shortcut: a prefix with a space breaks here in debug mode; make it an array then
    cn=(--famcn "$P.famcn.tsv")
  else
    cn=(--no-cn-gate)
  fi
  soto_step cluster --shared "$P.edges.tsv" --geneset "$P.eligible.tsv" --full-geneset "$P.full.tsv" "${cn[@]}" --out "$P.families.tsv" --out-cover "$P.cover.tsv"
  if [ -n "${RUSTLE_SOTO_TRUTH:-}" ]; then
    "$BIN/rustle" soto score --predicted "$P.families.tsv" --truth "$RUSTLE_SOTO_TRUTH" > "$P.score.txt" 2>> "$P.log" || { echo "[rustle_pipeline] soto: score failed; see $P.log" >&2; exit 1; }
    sed 's/^/[rustle_pipeline] soto: /' "$P.score.txt" >&2
  fi
  echo "[rustle_pipeline] $(date +%H:%M:%S) soto: $(awk -F'\t' 'NR > 1 && $3 != "" {print $3}' "$P.families.tsv" | sort -u | wc -l) families ($([ "${cn[0]}" = --no-cn-gate ] && echo "sequence only" || echo "famCN gate")) -> $P.families.tsv" >&2
}
# RUSTLE_SEDEF_BED=sdscan -> the cached sd-scan BED of this genome (scanned once if missing);
# RUSTLE_SEDEF_BED=sdscan-sedef -> that BED's rows as SEDEF's seeds, SEDEF's own align + stats (row 2542c), kept beside the scan
sdscan_bed() {
  local mode=${RUSTLE_SEDEF_BED:-}
  [ "$mode" = sdscan ] || [ "$mode" = sdscan-sedef ] || return 0
  RP_SD_BED_ONLY=1 stage_sd
  RUSTLE_SEDEF_BED=$(cat "$OUT.sd.prefix").sd.bed
  [ -s "$RUSTLE_SEDEF_BED" ] || { echo "[rustle_pipeline] RUSTLE_SEDEF_BED=$mode: $RUSTLE_SEDEF_BED missing; rerun stage sd with --no-cache" >&2; exit 1; }
  if [ "$mode" = sdscan-sedef ]; then
    local d="${RUSTLE_SEDEF_BED%.sd.bed}.sedef_seeded"
    if [ ! -s "$d/genome.sedef.bed" ] || [ "$d/genome.sedef.bed" -ot "$RUSTLE_SEDEF_BED" ]; then
      rm -rf "$d"
      echo "[rustle_pipeline] $(date +%H:%M:%S) SEDEF align + stats on sd-scan's rows -> $d (Rust port, row 2552: ~15-100 min on 72 threads)" >&2
      if [ -n "${RUSTLE_SEDEF_RUNNER:-}" ]; then   # SEDEF's own binary instead: RUSTLE_SEDEF_RUNNER="bash tools/sedef/run_sedef.sh" (SEDEF_SRC, boost)
        SEDEF_SEEDS="$RUSTLE_SEDEF_BED" $RUSTLE_SEDEF_RUNNER "$FASTA" "$d" "$JOB_THREADS" >&2 \
          || { rm -rf "$d"; echo "[rustle_pipeline] RUSTLE_SEDEF_BED=sdscan-sedef: SEDEF failed (it needs SEDEF_SRC and boost headers, see tools/sedef/run_sedef.sh)" >&2; exit 1; }
      else
        mkdir -p "$d" && rs_run sd-sedef --genome "$FASTA" --seeds "$RUSTLE_SEDEF_BED" --out "$d/genome.sedef.bed" --threads "$JOB_THREADS" >&2 \
          || { rm -rf "$d"; echo "[rustle_pipeline] RUSTLE_SEDEF_BED=sdscan-sedef: rustle sd-sedef failed" >&2; exit 1; }
      fi
      [ -s "$d/genome.sedef.bed" ] || { rm -rf "$d"; echo "[rustle_pipeline] RUSTLE_SEDEF_BED=sdscan-sedef: no $d/genome.sedef.bed" >&2; exit 1; }
    fi
    RUSTLE_SEDEF_BED="$d/genome.sedef.bed"
  fi
  echo "[rustle_pipeline] $(date +%H:%M:%S) SD BED from sd-scan: $RUSTLE_SEDEF_BED" >&2   # not say: stages sd / soto / expansions call this before say exists
}
# --avoid BED: from here on BAM is PREFIX.avoid.bam, the BAM without the reads of the BED's regions. Top-level call only: the stages
# `all` starts get --bam PREFIX.avoid.bam.
avoid_reads() {
  if [ -z "$AVOID" ] || [ -z "$BAM" ] || [ "${RP_OWNER_PID:-}" != "$$" ]; then return 0; fi
  mkdir -p "$(dirname "$OUT")"
  rs_run avoid-regions "$BAM" "$AVOID" "$OUT.avoid.bam" --threads "$JOB_THREADS" || { echo "[rustle_pipeline] --avoid $AVOID failed (above)" >&2; exit 1; }
  local i; for ((i = 0; i + 1 < ${#ORIG_ARGS[@]}; i++)); do [ "${ORIG_ARGS[$i]}" != --bam ] || ORIG_ARGS[i + 1]=$OUT.avoid.bam; done
  BAM=$OUT.avoid.bam
}
case "$STAGE" in
  sd) stage_sd; exit 0;;
  soto) stage_soto; exit 0;;
  expansions) stage_expansions; exit 0;;
  partialcopies) avoid_reads; stage_partialcopies; exit 0;;
  unannotated) avoid_reads; stage_unannotated; exit 0;;
  trees) stage_trees; exit 0;;
esac
if [ "$STAGE" = index ]; then
  [ -n "$FASTA" ] && [ -n "$OUT" ] || { echo "index needs --fasta and --out" >&2; exit 2; }
elif [ "$STAGE" = names ]; then
  [ -n "$OUT" ] || { echo "names needs --names ANNOT and --out" >&2; exit 2; }
elif [ "$STAGE" = xlift ]; then
  [ -n "$FASTA" ] && [ -n "$OUT" ] || { echo "xlift needs --fasta, --out and --target" >&2; exit 2; }
else
  [ -n "$BAM" ] && [ -n "$FASTA" ] && [ -n "$OUT" ] || { echo "need --bam, --fasta, --out (tools/rustle_pipeline.sh --help)" >&2; exit 2; }
fi
# Newcomer preflight (2026-12-10): a clone without a build, or a mistyped path, ended in "as_table failed". Entry stages only
# (later stages may run on products alone). Same `case "$STAGE"` form as the checks around it: it refuses a call, changes no product.
case "$STAGE" in
  all|merged|assemble)
    [ -x "$BIN/rustle" ] || { echo "[rustle_pipeline] no binaries in $BIN: run \`cargo build --release\` in the repository, or name their directory with --bin or RUSTLE_BIN (\`pixi run build\` writes to \$HOME/rustle_target/release)" >&2; exit 2; }
    [ -r "$BAM" ] || { echo "[rustle_pipeline] cannot read the BAM '$BAM'" >&2; exit 2; }
    [ -r "$FASTA" ] || { echo "[rustle_pipeline] cannot read the FASTA '$FASTA'" >&2; exit 2; }
    # a missing index is made here; so a file that is not what it should be is named here too, not by a step an hour later (audit 2026-12-27)
    [ -s "$FASTA.fai" ] || rs_run fasta-index "$FASTA" || { echo "[rustle_pipeline] $FASTA has no index $FASTA.fai and none could be made (above)" >&2; exit 2; }
    [ -s "$BAM.bai" ] || rs_run bam-index "$BAM" --threads "$JOB_THREADS" || { echo "[rustle_pipeline] $BAM has no index $BAM.bai and none could be made (above): is it a BAM, sorted by coordinate?" >&2; exit 2; }
    _nc=$(rs_run bam-contigs "$BAM") || { echo "[rustle_pipeline] cannot read the header of $BAM (above)" >&2; exit 2; }
    awk -F'\t' 'NR == FNR { g[$1] = $2; next } ($1 in g) && g[$1] == $2 { ok = 1; exit } END { exit !ok }' "$FASTA.fai" - <<< "$_nc" \
      || { echo "[rustle_pipeline] no contig of $BAM is in $FASTA with the same length: the reads were aligned to another genome" >&2; exit 2; };;
esac
# Long reads only (user 2026-12-19, before publishing): `rustle check-bam` reads the first 20,000 records (0.1 s). Short reads
# (exit 3) are refused; a BAM without minimap2's multimappers or =/X CIGARs (exit 4) gets the `map` command that realigns it
# Rustle's way, run here and continued on when a person answers yes at a terminal. Top-level call only, before the lock (a refusal leaves no file); a binary
# without the command, or a BAM it cannot read, lets the run go on. A `case "$STAGE"` block at column 0: outside every stage's hash.
case "$STAGE" in
  all|merged|assemble) if [ "${RP_OWNER_PID:-}" = "$$" ] && [ -z "${RP_NO_PREFLIGHT:-}" ]; then
      _rc=0; _rt=$(rs_run check-bam "$BAM") || _rc=$?
      if [ "$_rc" = 3 ]; then
        echo "[rustle_pipeline] refused: Rustle works on long reads only and $BAM holds short reads" >&2; exit 2
      elif [ "$_rc" = 4 ]; then
        _new="$OUT.realigned"
        echo "[rustle_pipeline] WARNING: $BAM lacks what Rustle's copy and family steps read (above). The transcripts are still made; to realign the reads Rustle's way (minimap2 --eqx -Y -N 50 -p 0.8 --secondary=yes):" >&2
        echo "  $RP_DRIVER_DIR/rustle_pipeline.sh map --reads $BAM --reads-type ${_rt:-TYPE} --fasta $FASTA --out $_new   # TYPE: flnc, ccs, ont-cdna or ont-drna" >&2
        echo "  then rerun with --bam $_new.bam" >&2
        if [ -t 0 ] && [ -t 2 ] && [ ! -e "$_new.bam" ]; then
          _a=; read -rp "Realign now and continue with $_new.bam? [y/N] " _a || _a=
          if [[ "$_a" == [yY]* ]]; then
            case "$_rt" in flnc|ccs|ont-cdna|ont-drna) ;; *) read -rp "Read type (flnc, ccs, ont-cdna, ont-drna): " _rt || _rt=;; esac
            ( stage_map --reads "$BAM" --reads-type "$_rt" --fasta "$FASTA" --out "$_new" --threads "$JOB_THREADS" ) || exit $?
            for ((_i = 0; _i + 1 < ${#ORIG_ARGS[@]}; _i++)); do [ "${ORIG_ARGS[$_i]}" != --bam ] || ORIG_ARGS[_i + 1]=$_new.bam; done
            BAM=$_new.bam
          fi
        fi
      elif [ "$_rc" != 0 ]; then
        echo "[rustle_pipeline] the long-read check of $BAM did not run (exit $_rc); continuing" >&2
      fi
    fi;;
esac
# One writer per PREFIX (audit 2026-11-18): two sessions running `all --out X` deleted each other's X.final.* and both wrote
# X.gtf. Only the invocation the user started takes the lock; the stages it runs as children inherit it.
# shortcut: a background index build of a failed run still holds the lock, so a rerun is refused until it ends.
case "$STAGE" in
  all|merged|assemble|families|assign) if [ "${RP_OWNER_PID:-}" = "$$" ]; then
      { mkdir -p "$(dirname "$OUT")" && : >> "$OUT.lock"; } 2> /dev/null || { echo "[rustle_pipeline] cannot write $OUT.*: is the folder of --out writable?" >&2; exit 2; }
      exec 7>> "$OUT.lock"; flock -n 7 || { echo "[rustle_pipeline] another run is writing $OUT.* (lock $OUT.lock)" >&2; exit 2; }
    fi;;
  # a later stage called by name (audit 2026-12-27: `copies` beside a running `all` on the same prefix wrote the same files): not
  # while one of the above runs; several of them may run side by side, as before
  *) if [ "${RP_OWNER_PID:-}" = "$$" ] && [ -d "$(dirname "$OUT")" ]; then
      exec 7>> "$OUT.lock"; flock -sn 7 || { echo "[rustle_pipeline] another run is writing $OUT.* (lock $OUT.lock)" >&2; exit 2; }
    fi;;
esac
case "$STAGE" in *) avoid_reads;; esac   # after the checks of the user's own BAM and the lock
# RUSTLE_PANEL_PSV (opt-in, row 2604): the reads another copy's known alleles explain better get their primary there, in a BAM of the run's own that
# every later stage reads. Top-level call only: the stages `all` starts get --bam PREFIX.panel_psv.bam. Reused when BAM, table and tool are the same.
case "$STAGE" in
  all|merged|assemble) if [ "${RP_OWNER_PID:-}" = "$$" ] && [ -n "${RUSTLE_PANEL_PSV:-}" ] && [ "$RUSTLE_PANEL_PSV" != 0 ]; then
      _pt=$RUSTLE_PANEL_PSV; [ "$_pt" != 1 ] || _pt=$FASTA.panel_psv.tsv
      [ -s "$_pt" ] || { echo "[rustle_pipeline] RUSTLE_PANEL_PSV: no table $_pt (make one with \`rustle panel-psv table\`)" >&2; exit 2; }
      _pk=$(stat -L -c '%n %s %Y' "$(readlink -f "$BAM")" "$(readlink -f "$_pt")"; cksum < "$BIN/rustle")
      if [ -s "$OUT.panel_psv.bam" ] && [ -s "$OUT.panel_psv.bam.bai" ] && [ "$(cat "$OUT.panel_psv.key" 2>/dev/null)" = "$_pk" ]; then echo "[rustle_pipeline] panel_psv: $OUT.panel_psv.bam present" >&2
      else
        rm -f "$OUT.panel_psv.key"; echo "[rustle_pipeline] panel_psv: reads against the known alleles of each copy ($_pt)" >&2
        rs_run panel-psv label "$_pt" "$BAM" "$OUT.panel_psv.tsv" --bam "$OUT.panel_psv.bam" --threads "$JOB_THREADS" > "$OUT.panel_psv.log" 2>&1 \
          || { echo "[rustle_pipeline] panel_psv failed (see $OUT.panel_psv.log)" >&2; exit 1; }
        printf '%s\n' "$_pk" > "$OUT.panel_psv.key"; echo "[rustle_pipeline] $(head -1 "$OUT.panel_psv.log")" >&2
      fi
      for ((_i = 0; _i + 1 < ${#ORIG_ARGS[@]}; _i++)); do [ "${ORIG_ARGS[$_i]}" != --bam ] || ORIG_ARGS[_i + 1]=$OUT.panel_psv.bam; done
      BAM=$OUT.panel_psv.bam
    fi;;
esac
# --low-mem (docs/archive/2026-11/LEDGER_FAMILIES.md:3502 (GENOMEWIDE_FAST_2026-10-12.md)): the splice index in 1-Gbp parts (flag holds one part at a time) and one
# assign region at a time; MM_THREADS caps families' all-vs-all and flag's align at 16 threads (their minimap2 memory scales with
# threads, outputs identical; gorilla families 38 -> 18 GB, flag align 44 -> 25 GB; audit rounds 43, 45); every other setting unchanged
[[ "$MAX_WINDOW_RECORDS" =~ ^[0-9]+$ ]] || { echo "[rustle_pipeline] --max-window-records must be a whole number (got '$MAX_WINDOW_RECORDS')" >&2; exit 2; }
if [ "$LOW_MEM" = 1 ]; then INDEX_GB=1; export RUSTLE_REGION_THREADS=1; [ "$MAX_WINDOW_RECORDS" -gt 0 ] || MAX_WINDOW_RECORDS=500000; fi
MM_THREADS=$JOB_THREADS; [ "$LOW_MEM" = 1 ] && [ "$MM_THREADS" -gt 16 ] && MM_THREADS=16
[ -z "${RP_MM_THREADS:-}" ] || MM_THREADS=$RP_MM_THREADS   # internal: set by `all` for families and multicopy_bg when they run side by side
[[ "$INDEX_GB" =~ ^[1-9][0-9]*$ ]] || { echo "[rustle_pipeline] --index-gb must be a positive integer (got '$INDEX_GB')" >&2; exit 2; }
# skip lists that `merged` and the --candidates assign do not apply: refused here, before assemble and families run (round-23 audit).
# Same `case "$STAGE"` form as the checks above.
case "$STAGE" in
  *) if [ "$MAX_WINDOW_RECORDS" -gt 0 ] || [ -n "${RUSTLE_ANNOTATED_ONLY:-}" ] || [ -n "${RUSTLE_EXCLUDE_BED:-}${RUSTLE_EXCLUDE_SOFTMASK:-}${RUSTLE_EXCLUDE_FASTA:-}" ] \
        || { [ "$STAGE" = merged ] && [ -z "${RUSTLE_EXCLUDE_BED+x}" ] && [ -s "$FASTA.exclude.bed" ]; }; then
       if [ "$STAGE" = merged ]; then
         echo "[rustle_pipeline] merged applies no --max-window-records / --low-mem / RUSTLE_ANNOTATED_ONLY / RUSTLE_EXCLUDE_BED / RUSTLE_EXCLUDE_SOFTMASK / RUSTLE_EXCLUDE_FASTA: use \`all\` for them" >&2; exit 2
       elif [ "$CANDIDATES" = 1 ] && { [ "$STAGE" = all ] || [ "$STAGE" = assign ]; }; then
         echo "[rustle_pipeline] --candidates does not apply --max-window-records / --low-mem / RUSTLE_ANNOTATED_ONLY / RUSTLE_EXCLUDE_BED / RUSTLE_EXCLUDE_SOFTMASK / RUSTLE_EXCLUDE_FASTA: drop one of them" >&2; exit 2
       fi
     fi;;
esac
export TMPDIR=${TMPDIR:-/tmp}
if [ "$CACHE" = 1 ]; then export RUSTLE_CACHE_DIR="$OUT.cache"; else unset RUSTLE_CACHE_DIR; fi
INSPECT_CAT=(); INSPECT_ASSIGN=()
# ASSIGN_FAST (docs/archive/2026-11/LEDGER_FAMILIES.md:3502 (GENOMEWIDE_FAST_2026-10-12.md)): every copy_assign of the assign stage skips the POA homology DIAGNOSTIC
# (byte-identical families / assignments / abundance; ~85% of the wall time on dense families; only the diagnostic
# .fallback.tsv and its log counts are lost) and runs RUSTLE_REGION_THREADS regions at once (byte-identical). Defaults since
# r1543 (docs/PREREG_pipeline_speed_2026-11-05.md gw7, A119b genome-wide: 6,589 s vs 19,358 s, peak 199 GB on a 250 GB node):
# 8 regions, 4 family threads x 16 star threads, 4M-record read budget (24 regions / 16M on a large node with the satellite
# exclusion: assign_parallel_defaults below). LOW_MEM=1 keeps regions sequential.
# RUSTLE_POA_DIAGNOSTIC=1 restores the diagnostic pass.
# Round 54 audit: assign's regions at once and read budget, "REGIONS BUDGET". 24 / 16M on the configuration measured on A119b
# (>= 48 cores, >= 128 GB, RUSTLE_EXCLUDE_BED set: 286 s against 484 s, tables identical, peak RSS 40 GB against 34 GB; 36 / 32M
# gains nothing more). Elsewhere r1543's 8 / 4M: without the exclusion those peaked at 199 GB on the satellite families.
assign_parallel_defaults() {
  # CORES MEM_KB EXCLUDE_BED LOW_MEM
  if [ "$1" -ge 48 ] && [ "$2" -ge 134217728 ] && [ -n "$3" ] && [ "$4" != 1 ]; then echo "24 16000000"; else echo "8 4000000"; fi
}
# Round 58 audit: the same for assemble's sweep, "CONTIGS BUDGET": 24 / 80M on a large node (A119b 291 s at 8 / 20M, 237 s at
# 16 / 40M, 212 s at 25 / 80M; the three GTFs identical; 9 / 11 / 13 GB per process, two processes), else 8 / 20M.
assemble_parallel_defaults() {
  # CORES MEM_KB LOW_MEM
  if [ "$1" -ge 48 ] && [ "$2" -ge 134217728 ] && [ "$3" != 1 ]; then echo "24 80000000"; else echo "$(( $1 < 8 ? ($1 > 0 ? $1 : 1) : 8 )) 20000000"; fi   # audit 2026-12-13: not 8 region threads on fewer than 8 cores
}
# Round 60: the binaries size a reader's inflate workers from the machine's cores (bam::bgzf_workers); under a smaller
# --threads / Slurm allocation the job's threads are the measure. Same rule: a quarter, at least min(4, threads), at most 16.
if [ -z "${RUSTLE_BAM_THREADS:-}" ]; then
  bw=$(( JOB_THREADS / 4 )); [ "$bw" -le 16 ] || bw=16; [ "$bw" -ge 4 ] || bw=$(( JOB_THREADS < 4 ? JOB_THREADS : 4 ))
  export RUSTLE_BAM_THREADS=$bw
fi
# the memory the job may use (KB): the node's, capped by the Slurm allocation and the cgroup limit (audit 2026-12-17)
JOB_MEM_KB=$(awk '/MemTotal/{print $2}' /proc/meminfo 2>/dev/null || echo 0)
case "${SLURM_MEM_PER_NODE:-}" in ''|*[!0-9]*) ;; *) [ $(( SLURM_MEM_PER_NODE * 1024 )) -ge "$JOB_MEM_KB" ] || JOB_MEM_KB=$(( SLURM_MEM_PER_NODE * 1024 ));; esac
cgp=$(sed -n 's/^0:://p' /proc/self/cgroup 2>/dev/null || true)   # cgroup v2: the job's limit sits on an ancestor of this process's group
while [ -n "$cgp" ]; do
  cg=$(cat "/sys/fs/cgroup$cgp/memory.max" 2>/dev/null || true)
  case "$cg" in ''|*[!0-9]*) ;; *) [ $(( cg / 1024 )) -ge "$JOB_MEM_KB" ] || JOB_MEM_KB=$(( cg / 1024 ));; esac
  cgp=${cgp%/*}
done
read -r ASM_REGIONS ASM_BUDGET < <(assemble_parallel_defaults "$JOB_THREADS" "$JOB_MEM_KB" "$LOW_MEM")
case "${RUSTLE_REGION_THREADS:-8}" in ''|*[!0-9]*|0) echo "[rustle_pipeline] RUSTLE_REGION_THREADS must be a positive integer (got '${RUSTLE_REGION_THREADS:-}')" >&2; exit 2;; esac
# RUSTLE_SOLE_CANDIDATE=1: assign with rustle copy-assign --sole-candidate (the default before 2026-11-13)
SOLE=(); [ "${RUSTLE_SOLE_CANDIDATE:-0}" = 1 ] && SOLE=(--sole-candidate)
read -r ASSIGN_REGIONS ASSIGN_BUDGET < <(assign_parallel_defaults "$JOB_THREADS" "$JOB_MEM_KB" "${RUSTLE_EXCLUDE_BED:-}${RUSTLE_EXCLUDE_SOFTMASK:-}" "$LOW_MEM")
ASSIGN_FAST=(--region-threads "${RUSTLE_REGION_THREADS:-$ASSIGN_REGIONS}")
export RUSTLE_FAMILY_THREADS="${RUSTLE_FAMILY_THREADS:-4}" RUSTLE_STAR_THREADS="${RUSTLE_STAR_THREADS:-16}" RUSTLE_REGION_READ_BUDGET="${RUSTLE_REGION_READ_BUDGET:-$ASSIGN_BUDGET}"
[ "${RUSTLE_POA_DIAGNOSTIC:-0}" = 1 ] || ASSIGN_FAST+=(--skip-poa-diagnostic)
if [ "$INSPECT" = 1 ]; then
  mkdir -p "$OUT.cache/inspect"
  INSPECT_CAT=("RUSTLE_ER_EDGE_DUMP=$OUT.cache/inspect/catalog" RUSTLE_COLLAPSE_STATS=1)
  INSPECT_ASSIGN=(--dump-psv --posterior)
fi
# RUSTLE_POLISH_ISOFORM_FRACTION (unset = 0.01, DEFAULT since 2026-12-19, user, row 2504b R1; 0.02 = the value before): the isoform
# fraction of the polish. Measured trade at 0.01: known sensitivity +0.0195 on the LRGASP human simulation, precision -0.027 on mouse ES,
# +14 % wrong multi-exon chains on A119b (+1,929 exact). The relaxed assembly of RUSTLE_RANKED_TAIL=1 turns the rule off (0).
case "${RUSTLE_POLISH_ISOFORM_FRACTION:-0.01}" in ""|*[!0-9.]*|*.*.*) echo "[rustle_pipeline] RUSTLE_POLISH_ISOFORM_FRACTION must be a number >= 0 (got '${RUSTLE_POLISH_ISOFORM_FRACTION:-}')" >&2; exit 2 ;; esac
# RUSTLE_ASSEMBLY_POLISH=none (default full): the transcripts before the polishing rules
# (the Python version of those rules, for reading and for the reasons in the provenance tables); never for a real run.
# The assembler refuses junction snapping, the 5' rescue and junction replacement without its polishing (they run around
# it), so `none` switches those three off: the file is the transcripts BEFORE snapping, not the exact input of the rules in a
# normal run (there snapping comes first). Exact per-transcript reasons of a normal run would need the assembler to write them.
if [ "${RUSTLE_ASSEMBLY_POLISH:-full}" = none ]; then RUSTLE_POLISH_JUNCTION_SNAP=off; RUSTLE_POLISH_JUNCTION_RATIO=0; RUSTLE_POLISH_TSS=off; fi
case "${RUSTLE_ASSEMBLY_POLISH:-full}" in full|none) ;; *) echo "[rustle_pipeline] RUSTLE_ASSEMBLY_POLISH must be full or none (got '$RUSTLE_ASSEMBLY_POLISH')" >&2; exit 2 ;; esac
[ -z "${RUSTLE_SD_DAMP:-}" ] || { echo "[rustle_pipeline] RUSTLE_SD_DAMP was renamed RUSTLE_SD_DOWN_WEIGHT on 2026-12-25" >&2; exit 2; }
for v in RUSTLE_POLISH_MONO_SHADOW RUSTLE_POLISH_MONO_SHADOW_RATIO; do [ -z "${!v:-}" ] || { echo "[rustle_pipeline] $v was renamed ${v/SHADOW/OVERLAP} on 2026-12-24" >&2; exit 2; }; done
# RUSTLE_POLISH_MONO_OVERLAP=0 turns the single-exon overlap rule off (unset or 1 = on; it was off by default for a few hours on 2026-12-23, eedd54a7, row 2610)
case "${RUSTLE_POLISH_MONO_OVERLAP:-1}" in 1) MONO_OVERLAP=--polish-mono-overlap ;; 0) MONO_OVERLAP= ;; *) echo "[rustle_pipeline] RUSTLE_POLISH_MONO_OVERLAP must be 0 or 1 (got '$RUSTLE_POLISH_MONO_OVERLAP')" >&2; exit 2 ;; esac
POLISH="--assembly-polish ${RUSTLE_ASSEMBLY_POLISH:-full} --polish-isoform-fraction ${RUSTLE_POLISH_ISOFORM_FRACTION:-0.01} $MONO_OVERLAP --polish-mono-quantile ${RUSTLE_POLISH_MONO_QUANTILE:-0.82} --polish-ism-ratio ${RUSTLE_POLISH_ISM_RATIO:-0.3} --polish-retained-ratio ${RUSTLE_POLISH_RETAINED_RATIO:-10}"
# RUSTLE_POLISH_ISM_RATIO=R (register 1810; unset = 0.3 since 2026-11-18, 0.7 = the command before): a transcript whose intron chain is a
# contiguous part of a longer assembled chain is kept when it has at least R times that chain's reads. 0.7 was overfit to the primate
# samples (register 1793: it cost 9-10% of the correct chains on mouse); 0.1 is the non-primate choice of register 1800.
# RUSTLE_POLISH_RETAINED_RATIO=R (register 1745; unset = 10, the same command): a transcript whose exon contains an intron of its
# gene is dropped when that intron has >= R x the transcript's reads; 0 turns the retained-intron filter off.
# RUSTLE_POLISH_SUBCHAIN=tag|drop (opt-in; unset = off, the same command): rustle copy-assign --polish-subchain, which tags
# (or drops) each transcript that is an end-compatible contiguous sub-chain of a longer emitted transcript of the same
# locus with >= 1/2 its reads (`subchain_of` / `subchain_missing`; drop is a documented dev-only trade, see its --help)
case "${RUSTLE_POLISH_SUBCHAIN:-}" in
  "") ;;
  off|tag|drop) POLISH="$POLISH --polish-subchain $RUSTLE_POLISH_SUBCHAIN" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_SUBCHAIN must be off, tag or drop (got '$RUSTLE_POLISH_SUBCHAIN')" >&2; exit 2 ;;
esac
# RUSTLE_POLISH_NASCENT=tag|drop (opt-in, register 1635; unset = off, the same command): rustle copy-assign --polish-nascent, StringTie's
# nascent link (a transcript that follows a better-supported one's first introns, then runs into its next intron)
case "${RUSTLE_POLISH_NASCENT:-}" in
  "") ;;
  off|tag|drop) POLISH="$POLISH --polish-nascent $RUSTLE_POLISH_NASCENT" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_NASCENT must be off, tag or drop (got '$RUSTLE_POLISH_NASCENT')" >&2; exit 2 ;;
esac
# RUSTLE_POLISH_TSS=off|tag|rescue|split: rustle copy-assign --polish-tss, the read-proven TSS (tag: `tss_clusters` only; rescue:
# also keeps proven short-TSS forms the polish dropped; split: also emits a chain once per proven TSS cluster). Unset = rescue,
# the default since 2026-11-01 (register 1485, PREREG ASSEMBLY ENDS E1: held-out A119b chr11 / chr7 chains +7 / +9 at
# transcript precision -0.07 / -0.01 points); RUSTLE_POLISH_TSS=off restores the earlier output (`--polish-tss off` is byte-identical to no flag).
POLISH_TSS=${RUSTLE_POLISH_TSS:-rescue}
case "$POLISH_TSS" in
  off|tag|rescue|split) POLISH="$POLISH --polish-tss $POLISH_TSS" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_TSS must be off, tag, rescue or split (got '$RUSTLE_POLISH_TSS')" >&2; exit 2 ;;
esac
# RUSTLE_POLISH_TSS_END=median (opt-in; unset = off, the same command): rustle copy-assign --polish-tss-end, each multi-exon transcript's
# 5' end at the lower median of its exact-chain reads' starts (register 1487, PASSED held-out chr11 / chr7: starts within 50 bp
# of CAT 40.6 -> 64.6% / 39.3 -> 63.4%, chains identical); needs --polish-tss (the default rescue). Default pending the user.
case "${RUSTLE_POLISH_TSS_END:-}" in
  "") ;;
  off|median) POLISH="$POLISH --polish-tss-end $RUSTLE_POLISH_TSS_END" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_TSS_END must be off or median (got '$RUSTLE_POLISH_TSS_END')" >&2; exit 2 ;;
esac
# RUSTLE_POLISH_TES_EXTEND=on (opt-in; unset = off, the same command): rustle copy-assign --polish-tes-extend, a multi-exon model's 3' end
# extended to a PAS-proven cluster of unspliced reads over >= 2-read coverage (register 1488, PASSED held-out chr11 / chr7: base
# sensitivity +2.1 / +2.4, precision unchanged, chains identical); needs --polish-tss (the default rescue). Default pending the user.
case "${RUSTLE_POLISH_TES_EXTEND:-}" in
  "") ;;
  off|on) POLISH="$POLISH --polish-tes-extend $RUSTLE_POLISH_TES_EXTEND" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_TES_EXTEND must be off or on (got '$RUSTLE_POLISH_TES_EXTEND')" >&2; exit 2 ;;
esac
# RUSTLE_MONO_MODEL=cluster (opt-in; unset = off, the same command): rustle copy-assign --mono-model, single-exon models rebuilt from
# end-clustered unspliced reads (register 1489, PASSED held-out chr11 / chr7: base precision +17.2 / +16.5, transcript precision
# +0.2 / +0.4, chains identical); needs --polish-tss (the default rescue). Default pending the user.
case "${RUSTLE_MONO_MODEL:-}" in
  "") ;;
  off|cluster) POLISH="$POLISH --mono-model $RUSTLE_MONO_MODEL" ;;
  *) echo "[rustle_pipeline] RUSTLE_MONO_MODEL must be off or cluster (got '$RUSTLE_MONO_MODEL')" >&2; exit 2 ;;
esac
# RUSTLE_POLISH_TES=tag|pas-end (opt-in; unset = off, the same command): rustle copy-assign --polish-tes, the read + genome
# proven TES (tag: `tes_clusters` / `tes_pas` / `tes_primed` only; pas-end: also moves an internally primed 3' end to
# the most-3' PAS-proven cluster of the transcript's own reads). Dev-only, in-sample evidence: see its --help
case "${RUSTLE_POLISH_TES:-}" in
  "") ;;
  off|tag|pas-end) POLISH="$POLISH --polish-tes $RUSTLE_POLISH_TES" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_TES must be off, tag or pas-end (got '$RUSTLE_POLISH_TES')" >&2; exit 2 ;;
esac
# RUSTLE_POLISH_MONO_PRIMED (default ON since 2026-10-26, user decision; unset or 1 = on, the same command; 0 = off):
# copy_assign drops a single-exon transcript when >= 80% of its unspliced reads are internally primed (StringTie's
# long-read poly-A filter, genomic form; held-out PASS bench/stgaps/PREREG_mono_primed_2026-10-26.md)
case "${RUSTLE_POLISH_MONO_PRIMED:-}" in
  ""|1) ;;
  0) POLISH="$POLISH --no-polish-mono-primed" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_MONO_PRIMED must be 0 or 1 (got '$RUSTLE_POLISH_MONO_PRIMED')" >&2; exit 2 ;;
esac
# RUSTLE_MONO_PRIMED_CONTIG_END (default since 2026-12-23, user, row 2609; unset = 1, 0 = the output before): copy_assign reads it from the
# environment; the filter above leaves the contig's terminal run of A (leading run of T) out of its 20 bp window
export RUSTLE_MONO_PRIMED_CONTIG_END="${RUSTLE_MONO_PRIMED_CONTIG_END-1}"
case "$RUSTLE_MONO_PRIMED_CONTIG_END" in
  0|1) ;;
  *) echo "[rustle_pipeline] RUSTLE_MONO_PRIMED_CONTIG_END must be 0 or 1 (got '$RUSTLE_MONO_PRIMED_CONTIG_END')" >&2; exit 2 ;;
esac
# RUSTLE_COMPAT_SUPPORT=1 (opt-in; unset or 0 = off, the same command): rustle copy-assign --compat-support, compatible-read support in
# the assembler's chain admission (a chain short of the read floor is admitted when every junction is carried by enough reads
# whose chains are contiguous, end-compatible sub-chains of it; docs/archive/2026-11/LEDGER_FAMILIES.md:3055 (PREREG_assembler_compatible_support_2026-10-11.md))
case "${RUSTLE_COMPAT_SUPPORT:-}" in
  ""|0) ;;
  1) POLISH="$POLISH --compat-support" ;;
  *) echo "[rustle_pipeline] RUSTLE_COMPAT_SUPPORT must be 0 or 1 (got '$RUSTLE_COMPAT_SUPPORT')" >&2; exit 2 ;;
esac
# RUSTLE_DIRECT_TRANSFRAGS=1|union (opt-in; unset or 0 = off, the same command): rustle copy-assign --direct-transfrags (or, with union,
# --direct-transfrags-union: plus every chain the default admits), transcripts from
# maximal transfrags with the reads of the transfrags they contain transferred to them, no flow
# (docs/archive/2026-11/LEDGER_FAMILIES.md:3131 (PREREG_direct_transfrags_2026-10-11.md)); exclusive with RUSTLE_COMPAT_SUPPORT
case "${RUSTLE_DIRECT_TRANSFRAGS:-}" in
  ""|0) ;;
  1) POLISH="$POLISH --direct-transfrags" ;;
  union) POLISH="$POLISH --direct-transfrags-union" ;;
  *) echo "[rustle_pipeline] RUSTLE_DIRECT_TRANSFRAGS must be 0, 1 or union (got '$RUSTLE_DIRECT_TRANSFRAGS')" >&2; exit 2 ;;
esac
# Opt-in levers toward exclusive transcripts (docs/archive/2026-11/LEDGER_GENERAL.md:511 (PENDING_2026-10-11.md); unset = off, the same command):
#   RUSTLE_TRANSFER_CREDIT=full|best rustle copy-assign --transfer-credit full|best (with RUSTLE_DIRECT_TRANSFRAGS)
#   RUSTLE_READ_JUNCTION_SNAP=W    rustle copy-assign --read-junction-snap W (bp; read junctions snap to better-supported ones)
#   RUSTLE_MIN_CHAIN_READS=N       rustle copy-assign --min-chain-reads N (1 = single-read spliced chains)
#   RUSTLE_READ_STRAND=0           assemble: single-exon strand back to the '+' placeholder (default 1 = read-orientation vote, r1525)
#   RUSTLE_DUP_ADMIT=1             pass 1: coordinate-duplicate spliced records count toward the floor for a chain that would otherwise
#                                  fall under it (r1524: rescues 2-read family chains; genome-wide too broad, 68,749 chains at 1% CAT match)
#   RUSTLE_DUP_COUNT=0|1           pass 1 of `assemble` (default unset = 1 since row 1850, 2026-11-21; 0 = before; rows 1836, 1849):
#                                  coordinate-duplicate spliced records count in `reads` (isoform fraction, sub-chain ratio) but
#                                  not toward the 2-read floor, which stays on distinct records. The floor-1 run of the
#                                  `oneread` stage keeps 0 unless the variable is set
#   RUSTLE_CHECK_SPLICE=1          rustle copy-assign --check-splice (FLAIR --check_splice on each spliced read)
#   RUSTLE_TERMINAL_EXON_ANCHOR=N  rustle copy-assign --terminal-exon-anchor N (bp; FLAIR --stringent's end rule is 25)
#   RUSTLE_EXTEND_TRANSFRAGS=1     OPT-IN again since 2026-11-19 (user; register 1811: primate-only, +2.5% / +3.6% correct chains on
#                                  OR6737 / A119b, under 0.4% on five non-primate datasets with 7 or more wrong chains per correct
#                                  one). Default on from 2026-11-16 to 2026-11-19 (register 1760: its new chains beat the default's 2-read chains
#                                  on four unseen cell-line samples, +580 to +1,352 correct chains for -0.001 to -0.004 precision):
#                                  rustle copy-assign --extend-transfrags (greedy extension, no flow); unset or 0 = off
#   RUSTLE_TRANSFER_ENDS=1         rustle copy-assign --transfer-ends (ends from reads sharing the first / last junctions)
#   RUSTLE_READ_ISOFORM_K=K        rustle copy-assign --read-isoform-k K (also admit a chain whose every junction >= K reads carry;
#                                  2 = StringTie's single-read choice, register 1267; buffered reader, slower)
case "${RUSTLE_TRANSFER_CREDIT:-}" in ""|split) ;; full|best) POLISH="$POLISH --transfer-credit $RUSTLE_TRANSFER_CREDIT" ;;
  *) echo "[rustle_pipeline] RUSTLE_TRANSFER_CREDIT must be split, full or best (got '$RUSTLE_TRANSFER_CREDIT')" >&2; exit 2 ;; esac
case "${RUSTLE_READ_JUNCTION_SNAP:-}" in ""|0) ;; *[!0-9]*) echo "[rustle_pipeline] RUSTLE_READ_JUNCTION_SNAP must be a whole number of bp (got '$RUSTLE_READ_JUNCTION_SNAP')" >&2; exit 2 ;;
  *) POLISH="$POLISH --read-junction-snap $RUSTLE_READ_JUNCTION_SNAP" ;; esac
case "${RUSTLE_MIN_CHAIN_READS:-}" in ""|0) ;; *[!0-9]*) echo "[rustle_pipeline] RUSTLE_MIN_CHAIN_READS must be a whole number (got '$RUSTLE_MIN_CHAIN_READS')" >&2; exit 2 ;;
  *) POLISH="$POLISH --min-chain-reads $RUSTLE_MIN_CHAIN_READS" ;; esac
case "${RUSTLE_CHECK_SPLICE:-}" in ""|0) ;; 1) POLISH="$POLISH --check-splice" ;;
  *) echo "[rustle_pipeline] RUSTLE_CHECK_SPLICE must be 0 or 1 (got '$RUSTLE_CHECK_SPLICE')" >&2; exit 2 ;; esac
case "${RUSTLE_TERMINAL_EXON_ANCHOR:-}" in ""|0) ;; *[!0-9]*) echo "[rustle_pipeline] RUSTLE_TERMINAL_EXON_ANCHOR must be a whole number of bp (got '$RUSTLE_TERMINAL_EXON_ANCHOR')" >&2; exit 2 ;;
  *) POLISH="$POLISH --terminal-exon-anchor $RUSTLE_TERMINAL_EXON_ANCHOR" ;; esac
case "${RUSTLE_EXTEND_TRANSFRAGS:-}" in ""|0) ;; 1) POLISH="$POLISH --extend-transfrags" ;;
  *) echo "[rustle_pipeline] RUSTLE_EXTEND_TRANSFRAGS must be 0 or 1 (got '$RUSTLE_EXTEND_TRANSFRAGS')" >&2; exit 2 ;; esac
case "${RUSTLE_TRANSFER_ENDS:-}" in ""|0) ;; 1) POLISH="$POLISH --transfer-ends" ;;
  *) echo "[rustle_pipeline] RUSTLE_TRANSFER_ENDS must be 0 or 1 (got '$RUSTLE_TRANSFER_ENDS')" >&2; exit 2 ;; esac
case "${RUSTLE_READ_ISOFORM_K:-}" in ""|0) ;; *[!0-9]*) echo "[rustle_pipeline] RUSTLE_READ_ISOFORM_K must be a whole number (got '$RUSTLE_READ_ISOFORM_K')" >&2; exit 2 ;;
  *) POLISH="$POLISH --read-isoform-k $RUSTLE_READ_ISOFORM_K" ;; esac
# RUSTLE_POLISH_JUNCTION_SNAP=off|equiv|reads (unset = reads, the default since row 1800; off = the command before it): rustle copy-assign --polish-junction-snap,
# the fuzzy-junction merge that keeps read-proven splice sites (reads: a junction within 10 bp of a better-supported one
# in its locus moves onto it only when its own reads do not prove it and the other's reads do). Evidence: rows 1793 and
# 1800 (docs/PREREG_snap_ism_defaults_2026-11-18.md); the chain score filter was fitted without it
case "${RUSTLE_POLISH_JUNCTION_SNAP:=reads}" in
  off|equiv|reads) POLISH="$POLISH --polish-junction-snap $RUSTLE_POLISH_JUNCTION_SNAP" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_JUNCTION_SNAP must be off, equiv or reads (got '$RUSTLE_POLISH_JUNCTION_SNAP')" >&2; exit 2 ;;
esac
case "${RUSTLE_NONCANON:-}" in ""|u12|track|dominant) ;; *) echo "[rustle_pipeline] RUSTLE_NONCANON must be u12, track, dominant or unset (got '$RUSTLE_NONCANON')" >&2; exit 2 ;; esac   # refused before any work (see final_noncanon)
# RUSTLE_FAMILY_MEMBERS (row 2605; off by default): a missing tool stops the run
case "${RUSTLE_FAMILY_MEMBERS:-0}" in 0) ;; 1) _fm=; for v in mmseqs minimap2; do command -v $v > /dev/null || _fm="$_fm $v on PATH"; done
     [ "${RUSTLE_RANKED_LIST:-1}" = 1 ] || _fm="$_fm the ranked list (RUSTLE_RANKED_LIST=0 is set)"
     [ -z "$_fm" ] || { echo "[rustle_pipeline] RUSTLE_FAMILY_MEMBERS needs$_fm" >&2; exit 2; } ;;
  dna) for v in minimap2 $([ "${RUSTLE_RELATIVE_RESCUE:-0}" != 1 ] || echo mmseqs); do command -v $v > /dev/null || { echo "[rustle_pipeline] RUSTLE_FAMILY_MEMBERS=dna needs $v on PATH" >&2; exit 2; }; done
     [ "${RUSTLE_RANKED_LIST:-1}" = 1 ] || { echo "[rustle_pipeline] RUSTLE_FAMILY_MEMBERS=dna needs the ranked list (RUSTLE_RANKED_LIST=0 is set)" >&2; exit 2; } ;;
  *) echo "[rustle_pipeline] RUSTLE_FAMILY_MEMBERS must be 0, 1 or dna (got '$RUSTLE_FAMILY_MEMBERS')" >&2; exit 2 ;; esac
case "${RUSTLE_RELATIVE_RESCUE:-0}" in 0) ;; 1) [ "${RUSTLE_FAMILY_MEMBERS:-0}" = dna ] || { echo "[rustle_pipeline] RUSTLE_RELATIVE_RESCUE=1 needs RUSTLE_FAMILY_MEMBERS=dna (1 already finds these transcripts)" >&2; exit 2; } ;;
  *) echo "[rustle_pipeline] RUSTLE_RELATIVE_RESCUE must be 0 or 1 (got '$RUSTLE_RELATIVE_RESCUE')" >&2; exit 2 ;; esac
case "${RUSTLE_FAMILY_FRAGMENTS:-0}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_FAMILY_FRAGMENTS must be 0 or 1 (got '$RUSTLE_FAMILY_FRAGMENTS')" >&2; exit 2 ;; esac
case "${RUSTLE_FAMILY_MIN_EXONS:-3}" in [1-9]|[1-9][0-9]) ;; *) echo "[rustle_pipeline] RUSTLE_FAMILY_MIN_EXONS must be a whole number from 1 to 99 (got '$RUSTLE_FAMILY_MIN_EXONS')" >&2; exit 2 ;; esac
case "${RUSTLE_FAMILY_PRIMED_DROP:-0}" in 0) ;; 1) [ "${RUSTLE_FAMILY_MEMBERS:-0}" = dna ] || { echo "[rustle_pipeline] RUSTLE_FAMILY_PRIMED_DROP=1 needs RUSTLE_FAMILY_MEMBERS=dna" >&2; exit 2; } ;;
  *) echo "[rustle_pipeline] RUSTLE_FAMILY_PRIMED_DROP must be 0 or 1 (got '$RUSTLE_FAMILY_PRIMED_DROP')" >&2; exit 2 ;; esac
# the one-read switches (audit 2026-12-17: checked inside the stages, a typo cost the assembly or silently dropped the one-read models)
case "${RUSTLE_ONEREAD_MODEL:-r1899}" in r1899|r1806) ;; *) echo "[rustle_pipeline] RUSTLE_ONEREAD_MODEL must be r1899 or r1806 (got '$RUSTLE_ONEREAD_MODEL')" >&2; exit 2 ;; esac
case "${RUSTLE_RANKED_TAIL:-tables}" in 0|1|tables) ;; *) echo "[rustle_pipeline] RUSTLE_RANKED_TAIL must be 0, 1 or tables (got '$RUSTLE_RANKED_TAIL')" >&2; exit 2 ;; esac
# RUSTLE_NONCANON's second assembly cuts and indexes a sub-BAM
case "${RUSTLE_LONG_INTRON_RIVAL:-1}" in 0|1) ;;
  *) echo "[rustle_pipeline] RUSTLE_LONG_INTRON_RIVAL must be 0 or 1 (got '$RUSTLE_LONG_INTRON_RIVAL')" >&2; exit 2 ;; esac
case "${RUSTLE_GTF_SHARE_TIES:-1}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_GTF_SHARE_TIES must be 0 or 1 (got '$RUSTLE_GTF_SHARE_TIES')" >&2; exit 2 ;; esac
case "${RUSTLE_GTF_COUNTS:-2}" in 0|1|2) ;; *) echo "[rustle_pipeline] RUSTLE_GTF_COUNTS must be 0, 1 or 2 (got '$RUSTLE_GTF_COUNTS')" >&2; exit 2 ;; esac
case "${RUSTLE_MISALIGNED:-1}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_MISALIGNED must be 0 or 1 (got '$RUSTLE_MISALIGNED')" >&2; exit 2 ;; esac
case "${RUSTLE_UNSPANNED:-1}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_UNSPANNED must be 0 or 1 (got '$RUSTLE_UNSPANNED')" >&2; exit 2 ;; esac
case "${RUSTLE_CONTAINED:-1}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_CONTAINED must be 0 or 1 (got '$RUSTLE_CONTAINED')" >&2; exit 2 ;; esac
case "${RUSTLE_SEPARATE_LOCI:-1}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_SEPARATE_LOCI must be 0 or 1 (got '$RUSTLE_SEPARATE_LOCI')" >&2; exit 2 ;; esac
case "${RUSTLE_PRIMED_PIECES:-1}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_PRIMED_PIECES must be 0 or 1 (got '$RUSTLE_PRIMED_PIECES')" >&2; exit 2 ;; esac
case "${RUSTLE_UNALIGNED_ENDS:-0}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_UNALIGNED_ENDS must be 0 or 1 (got '$RUSTLE_UNALIGNED_ENDS')" >&2; exit 2 ;; esac
case "${RUSTLE_PARTNER_DROP:-0}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_PARTNER_DROP must be 0 or 1 (got '$RUSTLE_PARTNER_DROP')" >&2; exit 2 ;; esac
[ "${RUSTLE_PARTNER_DROP:-0}" = 0 ] || [ -n "${RUSTLE_ONEREAD_PARTNERS:-}" ] || { echo "[rustle_pipeline] RUSTLE_PARTNER_DROP=1 needs --partners (other libraries of the species)" >&2; exit 2; }
case "${RUSTLE_TEMPLATE_SWITCH:-1}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_TEMPLATE_SWITCH must be 0 or 1 (got '$RUSTLE_TEMPLATE_SWITCH')" >&2; exit 2 ;; esac
case "${RUSTLE_FINAL_ENDS:-both}" in 0|3|5|both) ;; *) echo "[rustle_pipeline] RUSTLE_FINAL_ENDS must be 0, 3, 5 or both (got '$RUSTLE_FINAL_ENDS')" >&2; exit 2 ;; esac   # refused before any work (see final_ends)
# RUSTLE_POLISH_SPLICED_SHARE / RUSTLE_POLISH_MONO_OVERLAP_RATIO (opt-in, r1801; unset or 0 = off, the same command)
# RUSTLE_POLISH_SPLICED_SHARE: unset = 0.05, the default since row 1848 (user 2026-11-21, after row 1847); 0 = off, the command before
case "${RUSTLE_POLISH_SPLICED_SHARE:=0.05}" in 0) ;; *[!0-9.]*) echo "[rustle_pipeline] RUSTLE_POLISH_SPLICED_SHARE must be a number >= 0 (got '$RUSTLE_POLISH_SPLICED_SHARE')" >&2; exit 2 ;;
  *) POLISH="$POLISH --polish-spliced-share $RUSTLE_POLISH_SPLICED_SHARE" ;; esac
case "${RUSTLE_POLISH_MONO_OVERLAP_RATIO:-}" in ""|0) ;; *[!0-9.]*) echo "[rustle_pipeline] RUSTLE_POLISH_MONO_OVERLAP_RATIO must be a number >= 0 (got '$RUSTLE_POLISH_MONO_OVERLAP_RATIO')" >&2; exit 2 ;;
  *) POLISH="$POLISH --polish-mono-overlap-ratio $RUSTLE_POLISH_MONO_OVERLAP_RATIO" ;; esac
# RUSTLE_POLISH_MONO_SPARE=1 / RUSTLE_POLISH_MONO_PAIR=1 (opt-in, row 1897 / 1901, user 2026-11-22; unset or 0 = off, the same command):
# pairing of single-exon transcripts with the multi-exon ones around them. SPARE: the single-exon overlap rule drops a single-exon transcript
# only when it overlaps an exon of a multi-exon transcript of its own strand (it can be a piece of it); one wholly in an intron,
# or covered only by an opposite-strand gene, is kept (6-43% annotated on four real libraries against 1.5-3.7% for the pieces,
# below the single-exon transcripts the default keeps: a recall option). PAIR: multi-exon transcripts get frag3_models /
# frag3_reads = the dropped single-exon transcripts lying in their last exon and ending within 50 bp of their 3' end.
# audit 2026-12-12: `yes` turned a default step off. Audit 2026-12-19: every plain 0 / 1 switch is checked here, at start-up, not
# hours later inside its stage
for v in RUSTLE_FRAC_RESCUE RUSTLE_END_RESCUE RUSTLE_ONEREAD RUSTLE_TIED_FRAGMENTS RUSTLE_ONE_READ_CHAINS RUSTLE_ONEREAD_GATE RUSTLE_RANKED_LIST \
    RUSTLE_UNSPLICED_RELATIVES RUSTLE_FAMILIES_ADDITIONS RUSTLE_UNSPLICED_MEMBERS RUSTLE_COPIES_UNSPLICED RUSTLE_COPIES_SUPPORT RUSTLE_RESCUE_OWN_READ RUSTLE_RESCUE_GROUP RUSTLE_COPIES_CLUSTERS RUSTLE_COPY_PARTNER_PSV RUSTLE_COPIES_GROUP_COUNTS RUSTLE_COPIES_EXPRESSED \
    RUSTLE_MULTICOPY_MONO RUSTLE_MULTICOPY_GATE RUSTLE_HAP_HOM RUSTLE_FAMGTF_MEMBERS_ONLY RUSTLE_PSEUDOGENES_READS RUSTLE_PROTEINS_SIMILAR RUSTLE_SD_CONTEXT RUSTLE_GRAPH \
    RUSTLE_SHORTEXONS_KEEP RUSTLE_SEEDPOOL_KEEP; do
  case "${!v:-}" in ""|0|1) ;; *) echo "[rustle_pipeline] $v must be 0 or 1 (got '${!v}')" >&2; exit 2 ;; esac; done
for v in RUSTLE_ONEREAD_MIN_SCORE RUSTLE_FRAC_RESCUE_CUT; do
  case "${!v:-}" in *[!0-9.-]*) echo "[rustle_pipeline] $v must be a number (got '${!v}')" >&2; exit 2 ;; esac; done
# RUSTLE_MONO_RULE (row 1626; read by copy_assign, which also checks it): refused here too, where a bad word stops the run before
# anything is written (the layered run's failure is only a warning). RUSTLE_MONO_MIN_READS=N (opt-in, row 2382; unset = 3): the
# read floor of a cluster of `--mono-model cluster`. Row 2603 (DEFAULT since 2026-12-22, user): the single-exon end
# clusters are on (docs/PIPELINE.md, "Single-exon models from end clusters"). Exported, so every resume record names them and a run made
# before that day is redone, not mixed; copy_assign called by itself keeps its own defaults (off).
export RUSTLE_FINAL_END_LAYERS="${RUSTLE_FINAL_END_LAYERS-monomodel}" RUSTLE_MONO_RULE="${RUSTLE_MONO_RULE-fallback,either,nested,min200}"
case "${RUSTLE_MONO_RULE:-}" in *[!a-z0-9,]*) echo "[rustle_pipeline] RUSTLE_MONO_RULE is a comma list of pas, either, fallback, nested, min200, no spaces (got '$RUSTLE_MONO_RULE')" >&2; exit 2 ;; esac
v=${RUSTLE_MONO_RULE:-}; for v in ${v//,/ }; do case "$v" in pas|either|fallback|nested|min200) ;; *) echo "[rustle_pipeline] RUSTLE_MONO_RULE: unknown word '$v' (pas, either, fallback, nested, min200)" >&2; exit 2 ;; esac; done
case "${RUSTLE_MONO_MIN_READS:-}" in ""|[1-9]|[1-9][0-9]|[1-9][0-9][0-9]) ;; *) echo "[rustle_pipeline] RUSTLE_MONO_MIN_READS must be a whole number from 1 (got '$RUSTLE_MONO_MIN_READS')" >&2; exit 2 ;; esac
case "${RUSTLE_POLISH_MONO_SPARE:-0}" in 0) ;; 1) POLISH="$POLISH --polish-mono-overlap-spare" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_MONO_SPARE must be 0 or 1 (got '$RUSTLE_POLISH_MONO_SPARE')" >&2; exit 2 ;; esac
case "${RUSTLE_POLISH_MONO_PAIR:-0}" in 0) ;; 1) POLISH="$POLISH --polish-mono-pair" ;;
  *) echo "[rustle_pipeline] RUSTLE_POLISH_MONO_PAIR must be 0 or 1 (got '$RUSTLE_POLISH_MONO_PAIR')" >&2; exit 2 ;; esac
# RUSTLE_POLISH_ISM_RATIO_3P=R (opt-in, row 1843; unset = off, the same command): rustle copy-assign --polish-ism-ratio-3p R, the read
# ratio of the sub-chain collapse for chains cut at the 3' side only (0 = spared)
case "${RUSTLE_POLISH_ISM_RATIO_3P:-}" in "") ;; *[!0-9.]*) echo "[rustle_pipeline] RUSTLE_POLISH_ISM_RATIO_3P must be a number >= 0 (got '$RUSTLE_POLISH_ISM_RATIO_3P')" >&2; exit 2 ;;
  *) POLISH="$POLISH --polish-ism-ratio-3p $RUSTLE_POLISH_ISM_RATIO_3P" ;; esac
# RUSTLE_POLISH_JUNCTION_RATIO=R (unset = 20, the default since row 1845, user 2026-11-20; 0 = off, the command before):
# rustle copy-assign --polish-junction-ratio (rows 1819, 1835); the chain score filter was fitted without it
case "${RUSTLE_POLISH_JUNCTION_RATIO:=20}" in 0) ;; *[!0-9.]*) echo "[rustle_pipeline] RUSTLE_POLISH_JUNCTION_RATIO must be a number >= 1 (got '$RUSTLE_POLISH_JUNCTION_RATIO')" >&2; exit 2 ;;
  *) POLISH="$POLISH --polish-junction-ratio $RUSTLE_POLISH_JUNCTION_RATIO" ;; esac
# RUSTLE_GTF_REGROUP=1 (opt-in; unset or 0 = off, the same command): rustle copy-assign --gtf-regroup, RG3 — after every polish
# step, split a gene_id whose surviving transcripts share no same-strand exonic base (a dropped readthrough bridge, or
# two pre-polish components that collided on one base tid); split-only, intron chains unchanged, the deeper piece keeps
# the name and the others become <gene_id>.rg<k>. Exclusive with the bridge regroup below, whose default (f1v2) contains
# this split: RUSTLE_GTF_REGROUP=1 needs RUSTLE_BRIDGE_REGROUP=off. See its --help
case "${RUSTLE_GTF_REGROUP:-}" in
  ""|0) ;;
  1) POLISH="$POLISH --gtf-regroup" ;;
  *) echo "[rustle_pipeline] RUSTLE_GTF_REGROUP must be 0 or 1 (got '$RUSTLE_GTF_REGROUP')" >&2; exit 2 ;;
esac
# RUSTLE_BRIDGE_REGROUP=off|f1|f1v2|f1units (unset = f1v2, THE DEFAULT since 2026-09-29 by the user's decision on the F1v2 held-out
# Outcome and its family-level side result, docs/archive/2026-09/PREREG_families_cover_growth_2026-09-29.md; off = the 2026-09-25 products,
# byte for byte): rustle copy-assign --bridge-regroup, passed explicitly by `assemble`. A transcript that is the only link
# between two pieces of its gene_id, when reads end at a PAS inside its intron and other reads start there at their own
# promoter (f1v2: and it carries fewer reads than each piece), becomes a relation `<gene_id>.fus<k>` with `fusion_of`,
# and the pieces split as RUSTLE_GTF_REGROUP splits them (so the two are exclusive). With f1 or f1v2, `assemble` also
# writes PREFIX.families.gtf, the GTF without the bridges, and `families` reads it, as the held-out runs did
# (docs/archive/2026-09/PREREG_f1_bridge_locus_2026-09-28.md, docs/archive/2026-09/PREREG_f1v2_readshare_2026-09-29.md), as does `flag`'s scan of the
# de novo loci (without --gff): a bridge is a relation, never a locus to scan. See its --help.
# BRIDGE_MODE is the one derivation every stage uses (assemble's flag, families' and flag's input, the guard below).
# f1units (OPT-IN, docs/archive/2026-09/PREREG_container_units_v2_dev_2026-09-30.md Part C): F1's bridges without its read-share rule are
# kept in PREFIX.families.gtf as units instead of being left out (PREFIX.gtf is exactly f1's: only the transcripts that were cut are
# tagged); RUSTLE_BRIDGE_UNITS_LIST names the cuts instead of F1.
BRIDGE_MODE=${RUSTLE_BRIDGE_REGROUP:-f1v2}
FAM_GTF=$OUT.gtf
case "$BRIDGE_MODE" in
  off) ;;
  f1|f1v2|f1units)
    [ "${RUSTLE_GTF_REGROUP:-0}" = 0 ] || { echo "[rustle_pipeline] RUSTLE_BRIDGE_REGROUP=$BRIDGE_MODE (unset = f1v2) already splits every gene_id as RUSTLE_GTF_REGROUP does: set RUSTLE_BRIDGE_REGROUP=off with RUSTLE_GTF_REGROUP=1" >&2; exit 2; }
    FAM_GTF=$OUT.families.gtf ;;
  *) echo "[rustle_pipeline] RUSTLE_BRIDGE_REGROUP must be off, f1, f1v2 or f1units (got '$RUSTLE_BRIDGE_REGROUP')" >&2; exit 2 ;;
esac
POLISH="$POLISH --bridge-regroup $BRIDGE_MODE"
case "${RUSTLE_BRIDGE_UNITS_LIST:-}" in
  "") ;;
  *[[:space:]]*) echo "[rustle_pipeline] RUSTLE_BRIDGE_UNITS_LIST must not contain whitespace (got '$RUSTLE_BRIDGE_UNITS_LIST')" >&2; exit 2 ;;
  *) [ "$BRIDGE_MODE" = f1units ] || { echo "[rustle_pipeline] RUSTLE_BRIDGE_UNITS_LIST names the units of RUSTLE_BRIDGE_REGROUP=f1units (got '$BRIDGE_MODE')" >&2; exit 2; }
     [ -s "$RUSTLE_BRIDGE_UNITS_LIST" ] || { echo "[rustle_pipeline] RUSTLE_BRIDGE_UNITS_LIST=$RUSTLE_BRIDGE_UNITS_LIST is missing or empty" >&2; exit 2; }
     POLISH="$POLISH --bridge-units-list $RUSTLE_BRIDGE_UNITS_LIST" ;;
esac
# RUSTLE_MIN_COV_SHORTER=C (unset = nothing passed: the binary's default, 0.70 since 2026-09-29 by the user's decision,
# register 1006/1014; 0 = the 2026-09-25 edge weights, byte-identical to every catalog built before the flip):
# rustle mcl-families --min-cov-shorter C, the §6x4 containment escape — a pair whose coverage of the LONGER locus fails also
# passes at coverage >= C of the SHORTER locus's exonic length, with that coverage as its edge weight. Known regressions
# (register 1007/1009): NPIP in GUIDED mode, Soto F .833 -> .800; semi-guided SD-region nodes, precision .973 -> .833.
FAM_COV=()
case "${RUSTLE_MIN_COV_SHORTER:-}" in
  "") ;;
  *) [[ "$RUSTLE_MIN_COV_SHORTER" =~ ^(0|1|1\.0+|0?\.[0-9]+)$ ]] || { echo "[rustle_pipeline] RUSTLE_MIN_COV_SHORTER must be a number in [0, 1] (got '$RUSTLE_MIN_COV_SHORTER')" >&2; exit 2; }
     FAM_COV=(--min-cov-shorter "$RUSTLE_MIN_COV_SHORTER") ;;
esac
# RUSTLE_FAMILY_CONTAINER=1 (opt-in; unset or 0 = off, the same command): rustle mcl-families --emit-container, the container
# of each family member's extra pieces (docs/archive/2026-09/PREREG_fusion_container_sim_2026-09-28.md §1): every clustered locus's
# all-transcript exon blocks, core (aligned to an exon base of another member of its family) or accessory, and the
# other families each accessory block aligns to -> PREFIX.fam.container.tsv / .container_relations.tsv /
# .container_summary.tsv. It never changes a family. See its --help
FAM_EXTRA=()
case "${RUSTLE_FAMILY_CONTAINER:-}" in
  ""|0) ;;
  1) FAM_EXTRA=(--emit-container) ;;
  *) echo "[rustle_pipeline] RUSTLE_FAMILY_CONTAINER must be 0 or 1 (got '$RUSTLE_FAMILY_CONTAINER')" >&2; exit 2 ;;
esac
# RUSTLE_FAMILY_RELATIONS=1 (opt-in; unset or 0 = off, the same command): rustle mcl-families --emit-relations, the relation
# record of every unit-split transcript (RUSTLE_BRIDGE_REGROUP=f1units) and the members of each family by locus ->
# PREFIX.fam.relations.tsv / PREFIX.fam.members_by_locus.tsv (docs/archive/2026-09/PREREG_container_units_v2_dev_2026-09-30.md Part C).
# It never changes a family. Without units the relations table is empty and every locus is a `whole` member.
FAM_REL=()
case "${RUSTLE_FAMILY_RELATIONS:-}" in
  ""|0) ;;
  1) FAM_REL=(--emit-relations) ;;
  *) echo "[rustle_pipeline] RUSTLE_FAMILY_RELATIONS must be 0 or 1 (got '$RUSTLE_FAMILY_RELATIONS')" >&2; exit 2 ;;
esac
say() { echo "[rustle_pipeline] $(date +%H:%M:%S) $*" >&2; }
# The de novo loci a stage reads ($FAM_GTF: PREFIX.families.gtf when BRIDGE_MODE is f1, f1v2 or f1units, else PREFIX.gtf) must
# come from the assembly on disk: with a bridge mode (the default), PREFIX.families.gtf must exist and be no older than
# PREFIX.gtf; with off, a newer PREFIX.families.gtf means the GTF was assembled with a bridge mode and its bridges would
# be read as loci. $1 = the stage.
fam_gtf_guard() {
  if [ "$FAM_GTF" != "$OUT.gtf" ]; then
    [ -s "$FAM_GTF" ] && [ ! "$FAM_GTF" -ot "$OUT.gtf" ] || { echo "[rustle_pipeline] RUSTLE_BRIDGE_REGROUP=$BRIDGE_MODE (unset = f1v2) but $FAM_GTF is missing or older than $OUT.gtf: run assemble with it, or set RUSTLE_BRIDGE_REGROUP=off for $1 on a GTF assembled with off" >&2; exit 2; }
  elif [ -e "$OUT.families.gtf" ] && [ ! "$OUT.families.gtf" -ot "$OUT.gtf" ]; then
    echo "[rustle_pipeline] $OUT.gtf was assembled with a bridge mode (its bridges are relations, not loci) but RUSTLE_BRIDGE_REGROUP=off: unset it, or set assemble's mode, for $1 too" >&2; exit 2
  fi
}

# The genome-wide best-AS table of the BAM the seeding pool is judged on (good and own). Reads and sets the caller's `table`
# (--as-table or empty) and `tbam`; leaves PREFIX.molecules.tsv pointing at the table.
seed_score_table() {
    as_table_ok() { head -1 "$1" 2>/dev/null | grep -qF "bam=$(readlink -f "$tbam")$(printf '\t')bam_bytes=$(stat -Lc %s "$tbam")$(printf '\t')" && [ ! "$1" -ot "$tbam" ]; }
    if [ -z "$table" ]; then
      # next to the BAM when a valid table is there or the directory takes a new file (-w alone misses a full file quota);
      # otherwise PREFIX.molecules.tsv, which the check below then reuses like any other table
      local probe="$tbam.as_table.probe.$$"
      table="$OUT.molecules.tsv"
      if as_table_ok "$tbam.as_table.tsv" || { : > "$probe"; } 2>/dev/null; then table="$tbam.as_table.tsv"; fi
      rm -f "$probe"
    fi
    if as_table_ok "$table"; then
      say "assemble: genome-wide best-AS table: reusing $table"
    else   # absent, truncated, from another BAM, or older than the BAM
      # a table NAMED with --as-table that belongs to another BAM which still exists is that BAM's live table: rebuilding would
      # overwrite it for every run on that BAM (2026-11-24: a shared table was lost this way). Refused; a table whose BAM is gone is rebuilt.
      if [ -n "${AS_TABLE:-}" ] && [ -s "$table" ]; then
        local owner; owner=$(head -1 "$table" | sed -n 's/^#as_table\tbam=\([^\t]*\)\t.*/\1/p')
        if [ -n "$owner" ] && [ "$owner" != "$(readlink -f "$tbam")" ] && [ -e "$owner" ]; then
          echo "[rustle_pipeline] --as-table $table was made for $owner, which exists: not overwritten for $tbam. Name another file, or drop --as-table" >&2; exit 2
        fi
      fi
      say "assemble: genome-wide best-AS table -> $table (one pass over the BAM)"
      local tmp="$table.tmp.$$"
      if "$BIN/rustle" as-table --bam "$tbam" --out "$tmp" --threads "$JOB_THREADS" > "$OUT.as_table.log" 2>&1 && [ -s "$tmp" ]; then
        [ -e "$tmp.asbin" ] && mv -f "$tmp.asbin" "$table.asbin"
        mv -f "$tmp" "$table"
      else
        rm -f "$tmp" "$tmp.tmp" "$tmp.asbin"
        echo "[rustle_pipeline] as_table failed (see $OUT.as_table.log)" >&2; exit 3
      fi
    fi
    # PREFIX.molecules.tsv stays the per-run name later tools read: a link to the shared table
    if [ "$(readlink -f "$table")" != "$(readlink -f "$OUT.molecules.tsv")" ]; then
      ln -sfn "$(readlink -f "$table")" "$OUT.molecules.tsv"
      ln -sfn "$(readlink -f "$table").asbin" "$OUT.molecules.tsv.asbin"
    fi
}
stage_assemble() {
  # RUSTLE_DUP_COUNT (row 1850, user 2026-11-21 after row 1849): unset = 1 for this stage, every coordinate-duplicate spliced
  # record counts in a chain's `reads` (the 2-read floor stays on distinct records); 0 = the collapsed counts before
  local -x RUSTLE_DUP_COUNT="${RUSTLE_DUP_COUNT:-1}"
  case "$RUSTLE_DUP_COUNT" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_DUP_COUNT must be 0 or 1 (got '$RUSTLE_DUP_COUNT')" >&2; exit 2 ;; esac
  # --seed-pool own (register 1984): the secondaries that may seed are chosen first, into a BAM of their own, and the stage runs
  # on it with every remaining secondary admitted (the pattern of the short-exon repair below; nothing outside this scope sees it)
  # Inside `all` with no pool named (user, 2026-11-27, register 1984: "mixed"), the MAIN assembly is seeded this way and the
  # other stages keep good: the family mode's rescue still sees every near tie. There a failed filter is a warning and the
  # stage seeds with good, as before; with --seed-pool own named it stops the stage.
  # `all` runs each stage as a child and marks only its assemble call (RP_ASM_MAIN); the mark is cleared here so that no
  # assembly started from inside this stage (the one-read floor runs) inherits it
  local asm_own=0; if [ "${RP_ASM_MAIN:-0}" = 1 ] && [ "$SEED_POOL" = good ]; then asm_own=1; fi
  export RP_ASM_MAIN=0
  [ -n "${RP_OWNPOOL_FROM:-}" ] || rm -f "$OUT.seedpool.failed"
  if { [ "$SEED_POOL" = own ] || [ "$asm_own" = 1 ]; } && [ -z "${RP_OWNPOOL_FROM:-}" ]; then
    local od="$OUT.seedpool.d" orc=0 table="${AS_TABLE:-}" tbam="$BAM"; mkdir -p "$od"; pool_mark "" "$od"   # no stale marker for the floor-1 child
    # round 9 of the speed audit (2026-12-07): a stopped run (scancel, Ctrl-C, timeout) left the pool, a copy of the BAM
    [ "${RUSTLE_SEEDPOOL_KEEP:-0}" != 0 ] || trap '[ -z "${RP_F1_BG:-}" ] || kill_tree "$RP_F1_BG"; rm -rf "${od:?}"; exit 143' TERM INT HUP
    seed_score_table; export RP_SEED_TABLE="$table"   # for RUSTLE_TIED_FRAGMENTS
    oneloci_f1_early   # speed audit 2026-12-07: before the pool pass, not after it (it reads the BAM and the table, both ready here)
    # row 2241 (DEFAULT, user 2026-12-09): strict = primaries with mapping quality >= RUSTLE_SEED_MIN_MAPQ + every alignment of a read tied within RUSTLE_SEED_TIE_GAP ms
    local pool_cmd=(pool-bam "$BAM" "$table" "$od/pool.bam" --rule "$([ "$RUSTLE_SEED_TIES" = all ] && echo ownties || echo own):$RUSTLE_SEED_METRIC:$RP_OWN_RATIO:1:${RUSTLE_SEED_OWN_MAPQ:-0}")
    [ "$RUSTLE_SEED_TIES" != strict ] || pool_cmd=(seed-rule "$BAM" "$table" "$od/pool.bam" --mode strict --mapq $((RUSTLE_SEED_MIN_MAPQ - 1)) --gap "$RUSTLE_SEED_TIE_GAP")
    [ "$RUSTLE_SEED_TIES:$RUSTLE_SEED_REPICK" != strict:1 ] || pool_cmd+=(--repick)
    # strict (the default): the pool is written by `rustle seed-rule` (register 2348), the other --seed-ties by `rustle pool-bam` (rows 2352, 2356)
    local sig; sig=$(printf '%s\n' "${pool_cmd[@]}" | sed "s|^$od/|POOL/|")
    if pool_from_parent "$sig" "$od" || { rs_run "${pool_cmd[@]}" --threads "${JOB_THREADS:-$THREADS}" > "$OUT.seedpool.log" 2>&1 && pool_mark "$sig" "$od"; } \
       || { pool_mark failed "$od"; false; }; then
      [ ! -s "$od/pool.bam.repick.tsv" ] || cp "$od/pool.bam.repick.tsv" "$OUT.seed_repick.tsv"   # the re-placed reads (RUSTLE_SEED_REPICK=1); the pool itself is removed below
      say "assemble: seeding pool: $([ "$RUSTLE_SEED_TIES" = strict ] && echo "$([ "$RUSTLE_SEED_MIN_MAPQ" = 0 ] && echo "every primary" || echo "mapping quality >= $RUSTLE_SEED_MIN_MAPQ") + ties within $RUSTLE_SEED_TIE_GAP ms" || echo own) ($(tail -1 "$OUT.seedpool.log" | sed 's/^[a-z_]* ([^)]*): //; s/ -> .*//'))"
      # RP_LAYERS_BG=0: the layered run reads pool.bam, so it must end before the pool is removed (found 2026-11-27: under `all` it
      # was left running and failed on the missing index)
      # RP_LAYERS_DEFER (speed audit 2026-12-07): under `all` the layered run is still waited for here, but its report (chain
      # score, ptc tag: 15-27 s) is left to all_layers_wait, which runs it beside families
      ( export RP_OWNPOOL_FROM="$BAM"; RP_F1_EARLY_PID=; [ "$SEED_POOL" != own ] || RP_F1_EARLY_PID=${RP_F1_BG:-}   # other pools: the early job assembles other reads than this pool
         RP_F1_EARLY_SET=$(SEED_RATIO=$RP_FAMILY_RATIO; f1_settings "${RUSTLE_ONEREAD_GATE:-1}" 0)
        BAM="$od/pool.bam"; SEED_POOL=all; AS_TABLE=""; RP_LAYERS_DEFER=${RP_LAYERS_BG:-0}; RP_LAYERS_BG=0; RP_F1_BG=
        # speed 2026-12-18: where the report must read the pool (below) it still runs in this subshell's context, but in the
        # background (RP_LAYERS_ASYNC): it owns the pool and removes it when done, and `all` waits for it in all_layers_wait.
        # The short-exon repair keeps the old path. RUSTLE_ASYNC_REPORT=0 = the report before the stage ends, as before.
        RP_LAYERS_ASYNC=0; [ "$RP_LAYERS_DEFER" = 1 ] && [ "${RUSTLE_SHORTEXONS:-0}" != 1 ] && [ "${RUSTLE_ASYNC_REPORT:-1}" != 0 ] && RP_LAYERS_ASYNC=1 RP_POOL_DIR=$od
        # not deferred where the report must see this subshell's reads: the short-exon repair (chain score on the repaired BAM) and the opt-in one-read append
        if [ "${RUSTLE_SHORTEXONS:-0}" = 1 ] || [ "${RUSTLE_ONEREAD:-1}" = 1 ] || [ -n "${RUSTLE_ONEREAD_PARTNERS:-}" ] \
           || [ "${RUSTLE_SEED_MIN_MAPQ:-0}" != 0 ] || [ "${RUSTLE_SEED_REPICK:-0}" = 1 ]; then RP_LAYERS_DEFER=0; fi   # audit 2026-12-12: with a quality cut or re-picked primaries the pool is not the BAM
        stage_assemble ) || orc=$?
      [ "${RUSTLE_SEEDPOOL_KEEP:-0}" != 0 ] || { [ "$orc" = 0 ] && [ -e "$OUT.final.async" ]; } || rm -rf "${od:?}"; trap - TERM INT HUP   # an async report removes it itself
      [ "$orc" = 0 ] || { [ -z "${RP_F1_BG:-}" ] || kill_tree "$RP_F1_BG"; exit "$orc"; }
      return 0
    fi
    [ "${RUSTLE_SEEDPOOL_KEEP:-0}" != 0 ] || rm -rf "${od:?}"; trap - TERM INT HUP
    local pool_need="a full disk and an unreadable BAM are the usual causes"
    if [ "$asm_own" = 0 ]; then [ -z "${RP_F1_BG:-}" ] || kill_tree "$RP_F1_BG"; echo "[rustle_pipeline] assemble: --seed-pool own failed (see $OUT.seedpool.log); $pool_need" >&2; exit 1; fi
    : > "$OUT.seedpool.failed"   # `all` does not record this assemble as done: a resume tries the own pool again
    say "assemble: WARNING own-evidence seeding did not run (see $OUT.seedpool.log; $pool_need): the main assembly is seeded with the good pool"
  fi
  # RUSTLE_SHORTEXONS (row 1878, user 2026-11-22): the short-exon repair is part of this stage. minimap2 drops exons of <= 15 bp
  # (row 1746); the reads that skip one are rewritten through it (`rustle short-exons`, src/utilities/short_exons.rs; no annotation) and the assembly
  # runs once, on the rewritten reads. Unset = 1 when `assemble` is named, 0 inside `all` (families / assign read the original
  # BAM and were not measured on repaired models); 1 / 0 force it. Row 1878: correct chains and precision both up on 9 of 11
  # datasets (3 simulated, 4 mouse, chimpanzee, human), the two gorillas within 4 chains. Needs room
  # for a second copy of the BAM in $OUT.shortexons.d while the stage runs (RUSTLE_SHORTEXONS_KEEP=1 keeps it, and the floor-1 runs then reuse it); side files
  # $OUT.shortexons.units.tsv / .reads.tsv / .log. A failed repair stops the stage: RUSTLE_SHORTEXONS=0 assembles without it.
  local se="${RUSTLE_SHORTEXONS:-}"; if [ -z "$se" ]; then if [ -n "${RP_ALL:-}" ]; then se=0; else se=1; fi; fi
  case "$se" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_SHORTEXONS must be 0 or 1 (got '$se')" >&2; exit 2 ;; esac
  # an assembly WITHOUT the repair must not keep the tables of an earlier one with it: `provenance` would mark reads as rewritten
  if [ "$se" = 0 ] && [ -z "${RP_SHORTEXONS_FROM:-}" ]; then rm -f "$OUT.shortexons.units.tsv" "$OUT.shortexons.reads.tsv" "$OUT.shortexons.log"; fi
  if [ "$se" = 1 ] && [ -z "${RP_SHORTEXONS_FROM:-}" ]; then
    local sd="$OUT.shortexons.d" rc=0; mkdir -p "$sd"
    say "assemble: short-exon repair of $BAM (RUSTLE_SHORTEXONS=0 = off)"
    rs_run short-exons "$BAM" "$FASTA" "$sd/reads.bam" "$OUT.shortexons" "$THREADS" > "$OUT.shortexons.log" 2>&1 \
      || { [ "${RUSTLE_SHORTEXONS_KEEP:-0}" != 0 ] || rm -rf "${sd:?}"; echo "[rustle_pipeline] assemble: the short-exon repair failed (see $OUT.shortexons.log); RUSTLE_SHORTEXONS=0 assembles without it" >&2; exit 1; }
    say "assemble: $(tail -1 "$OUT.shortexons.log")"
    ( export RP_SHORTEXONS_FROM="$BAM"; [ "${RUSTLE_SHORTEXONS_KEEP:-0}" != 0 ] || RP_LAYERS_BG=0; BAM="$sd/reads.bam"; stage_assemble ) || rc=$?
    # RUSTLE_SHORTEXONS_KEEP=1 (user 2026-12-05: kept only when asked): the floor-1 runs of `oneread` / `multicopy` / `copies`
    # then assemble these repaired reads instead of repairing the BAM again (HG002: 84 of the 103 minutes of that run, same
    # tables byte for byte). The cost is one more copy of the BAM beside the outputs (HG002: 144 GB), so it is not the default.
    [ "${RUSTLE_SHORTEXONS_KEEP:-0}" != 0 ] || rm -rf "${sd:?}"
    # the run's score table was written beside the rewritten BAM: with that folder gone PREFIX.molecules.tsv would be a dangling link
    local l; for l in "$OUT.molecules.tsv" "$OUT.molecules.tsv.asbin"; do if [ -L "$l" ] && [ ! -e "$l" ]; then rm -f "$l"; fi; done
    [ "$rc" = 0 ] || exit "$rc"
    return 0
  fi
  say "assemble: $BAM -> $OUT.gtf"
  # Pre-flight (warnings only, never fatal): untrimmed polyA tails or unoriented reads in the first 100,000 primary reads.
  # speed audit 2026-12-07: beside the assembly, not before it (9-10 s), and not again in the floor-1 runs of the same reads
  [ -n "${RP_NO_PREFLIGHT:-}" ] || { rs_run check-reads "${RP_OWNPOOL_FROM:-$BAM}" "$FASTA" >&2 || say "assemble: read pre-flight check did not run; continuing"; } &
  local pre_pid=$!
  # --contig NAME[,NAME...]: these contigs only (rustle copy-assign --region NAME:0-LEN, or --regions FILE for several, LEN from the FASTA
  # index), in place of --genome-wide; the products equal the genome-wide run's on those contigs (docs/archive/2026-09/CONTAINER_HEADROOM_2026-09-30.md gates)
  local scope=(--genome-wide)
  if [ -n "$CONTIG" ]; then
    case "$CONTIG" in *$'\n'*|*$'\r'*) echo "[rustle_pipeline] --contig: a newline or carriage return in the value (the list is comma separated)" >&2; exit 2;; esac
    case ",$CONTIG," in *,,*) echo "[rustle_pipeline] --contig '$CONTIG': an empty name in the list" >&2; exit 2;; esac
    local items=() c clen regions="" nctg=0 seen=","
    IFS=, read -ra items <<< "$CONTIG"
    for c in "${items[@]}"; do
      case "$c" in
        *:*|*[[:space:]]*) echo "[rustle_pipeline] --contig '$c': a name with ':' or whitespace cannot be a region (copy_assign splits at the first ':')" >&2; exit 2;;
      esac
      case "$seen" in *",$c,"*) echo "[rustle_pipeline] --contig lists $c twice" >&2; exit 2;; esac
      seen+="$c,"
      clen=""
      if [ -s "$FASTA.fai" ]; then clen=$(awk -F'\t' -v c="$c" '($1 "")==(c ""){print $2; exit}' "$FASTA.fai"); fi   # as strings: awk would equate 01, 1.0 and 1e0
      [ -n "$clen" ] || { echo "[rustle_pipeline] --contig $c: no such contig in $FASTA.fai (rustle fasta-index writes it)" >&2; exit 2; }
      regions+="$c:0-$clen"$'\n'; nctg=$((nctg + 1))
    done
    if [ "$nctg" = 1 ]; then
      scope=(--region "${regions%$'\n'}")
      say "assemble: contig $CONTIG only (--region ${regions%$'\n'})"
    else
      printf '%s' "$regions" > "$OUT.assemble_regions.txt"
      scope=(--regions "$OUT.assemble_regions.txt")
      say "assemble: contigs $CONTIG only ($nctg regions in $OUT.assemble_regions.txt)"
    fi
  fi
  # the seeding pool (the SEEDING POOL note above): the three RUSTLE_GTF_SECONDARY* variables the binary reads are set, or
  # unset, for every pool, so a variable exported in the shell cannot change the pool the flag names
  local seed_env=(-u RUSTLE_GTF_SECONDARY -u RUSTLE_GTF_SECONDARY_AS_RATIO -u RUSTLE_GTF_SECONDARY_AS_TABLE)
  if [ "$SEED_POOL" = good ]; then
    say "assemble: seeding pool: good (AS >= $SEED_RATIO x the molecule's genome-wide best)"
    # The table depends on the BAM alone, so by default it is SHARED by every run on that BAM: BAM.as_table.tsv next to
    # the BAM (2026-11-07; the pass is ~200 s of I/O on a 96 GB BAM, register 1567), or PREFIX.molecules.tsv when the BAM's
    # directory is not writable. --as-table FILE names it instead. Reused when its header names this BAM and it is not
    # older than the BAM; otherwise rebuilt under a temporary name and renamed into place (a concurrent run never reads
    # a half-written table; rename keeps the inode and mtime the .asbin sidecar is keyed on).
    local table=${AS_TABLE:-}
    # tbam = the BAM the table belongs to. Under the short-exon repair $BAM is the rewritten copy in a folder that is removed after
    # the run: the repair changes CIGARs and no score, so the table of the ORIGINAL BAM is the right one, and the shared one is
    # reused (2026-11-25; before, every such run made a table for the copy, one more pass over the BAM, and threw it away).
    local tbam=${RP_SHORTEXONS_FROM:-$BAM}
    seed_score_table
    seed_env=(RUSTLE_GTF_SECONDARY=1 RUSTLE_GTF_SECONDARY_AS_RATIO="$SEED_RATIO" "RUSTLE_GTF_SECONDARY_AS_TABLE=$table")
  elif [ "$SEED_POOL" = all ]; then
    say "assemble: seeding pool: all (every secondary alignment, no filter)"
    seed_env=(-u RUSTLE_GTF_SECONDARY_AS_RATIO -u RUSTLE_GTF_SECONDARY_AS_TABLE RUSTLE_GTF_SECONDARY=1)
  else
    say "assemble: seeding pool: primary (primary alignments only)"
  fi
  # r1525 PASS (2026-11-04): single-exon models take their strand from the read-orientation vote (default on here;
  # RUSTLE_READ_STRAND=0 restores the '+' placeholder). A119b: spliced chains identical, CAT single-exon gene hits 1,465 -> 1,490,
  # complete truth families 204 -> 209, 3,031 placeholder-strand models now dropped under their same-strand spliced model.
  # After the pool branches on purpose: they reassign seed_env wholesale (the first ship, b8d29f0d, was inert for the good pool).
  seed_env+=("RUSTLE_READ_STRAND=${RUSTLE_READ_STRAND:-1}")
  # the read-count setting of this stage (row 1850) belongs to the record below too
  seed_env+=("RUSTLE_DUP_COUNT=$RUSTLE_DUP_COUNT")
  # the exact flags of this run, for whoever repeats the assembly
  printf '%s\n' "$POLISH" > "$OUT.assemble.polish"
  # ... and its seeding environment and contig scope, one word per line
  printf '%s\n' "${seed_env[@]}" > "$OUT.assemble.seed_env"
  # the own pool assembled a filtered copy of the BAM that is gone: the record above does not replay on the original BAM
  # (this marker says so)
  if [ -n "${RP_OWNPOOL_FROM:-}" ]; then echo "$RP_OWNPOOL_FROM" > "$OUT.assemble.ownpool"; else rm -f "$OUT.assemble.ownpool"; fi
  printf '%s\n' "${scope[@]}" > "$OUT.assemble.scope"
  # PREFIX.final.gtf (2026-11-02, registers 1487-1491): the layered assembly. The three end layers (median 5' ends, 3' UTR extension,
  # single-exon models from end clusters; only the last is on by default, row 2603) each PASSED on held-out chromosomes, but each changed the families stage when it read
  # them (r1490 / r1491). So the layered assembly is a SECOND run, in parallel, written only as PREFIX.final.gtf: PREFIX.gtf and
  # PREFIX.families.gtf (every later stage's input) are byte-identical to a run without it. RUSTLE_ASSEMBLY_LAYERS=off skips it.
  local layers=()
  case "${RUSTLE_ASSEMBLY_LAYERS:-on}" in
    on) # a layer the environment already set (RUSTLE_POLISH_TSS_END / _TES_EXTEND / RUSTLE_MONO_MODEL) is in $POLISH for both
        # runs, and a second copy of the flag stops clap: the user's value wins (audit 2026-11-07, fourth pass)
        # RUSTLE_FINAL_END_LAYERS (row 1846, user 2026-11-20): the end layers are named here; monomodel alone is the
        # default since row 2603 (set where RUSTLE_MONO_RULE is checked), none = off. Row 1831: each helps only where it was tuned (mono-model and 3' extension on ape testis,
        # median 5' ends on A119b and mouse ES).
        local fl w; fl=${RUSTLE_FINAL_END_LAYERS:-}; fl=${fl//,/ }
        for w in $fl; do
          case "$w" in
            all) fl="tssend tesext monomodel" ;;
            tssend|tesext|monomodel|none) ;;
            *) echo "[rustle_pipeline] RUSTLE_FINAL_END_LAYERS takes tssend, tesext, monomodel, all or none (got '$w')" >&2; exit 2 ;;
          esac
        done
        for w in $fl; do
          case "$w" in
            tssend) case "$POLISH" in *--polish-tss-end*) ;; *) layers+=(--polish-tss-end median) ;; esac ;;
            tesext) case "$POLISH" in *--polish-tes-extend*) ;; *) layers+=(--polish-tes-extend on) ;; esac ;;
            monomodel) case "$POLISH" in *--mono-model*) ;; *) layers+=(--mono-model cluster) ;; esac ;;
          esac
        done
        # RUSTLE_FINAL_SUBCHAIN=drop|off (register 1498 PASS; unset = drop): --polish-subchain drop as a fourth layer of PREFIX.final.gtf only
        case "${RUSTLE_FINAL_SUBCHAIN:-drop}" in
          drop) case "$POLISH" in *--polish-subchain*) ;; *) layers+=(--polish-subchain drop) ;; esac ;;
          off) ;;
          *) echo "[rustle_pipeline] RUSTLE_FINAL_SUBCHAIN must be drop or off (got '$RUSTLE_FINAL_SUBCHAIN')" >&2; exit 2 ;;
        esac ;;
    off) ;;
    *) echo "[rustle_pipeline] RUSTLE_ASSEMBLY_LAYERS must be on or off (got '$RUSTLE_ASSEMBLY_LAYERS')" >&2; exit 2 ;;
  esac
  # the three end layers read the --polish-tss evidence pass: with RUSTLE_POLISH_TSS=off only the sub-chain layer is kept
  # (it needs no --polish-tss; round-23 audit), and with no layer left there is no layered assembly to build
  if [ "${#layers[@]}" -gt 0 ] && [ "$POLISH_TSS" = off ]; then
    local kept=() i
    for (( i=0; i<${#layers[@]}; i+=2 )); do [ "${layers[i]}" = --polish-subchain ] && kept+=("${layers[i]}" "${layers[i+1]}"); done
    if [ "${#kept[@]}" -gt 0 ]; then say "assemble: RUSTLE_POLISH_TSS=off, so $OUT.final.gtf has only ${kept[*]} (the end layers need --polish-tss)"
    else say "assemble: RUSTLE_POLISH_TSS=off, so no layered $OUT.final.gtf (its end layers need --polish-tss); RUSTLE_ASSEMBLY_LAYERS=off silences this"; fi
    layers=("${kept[@]}")
  fi
  # r1564 PASS (2026-11-07): contigs swept in parallel (--region-threads; low-mem mode sets 1 = serial), A119b assemble
  # 2,588 -> 1,685 s, six products byte-identical, RSS 16 GB. The read budget is 20M records here (80M on a large node, round 58), not assign's 4M:
  # at 4M chr1/chr2/chr13 (5-6M records each) run alone and the sweep stays near serial.
  local fin_pid=""
  # audit 2026-12-13: the binary's polish pool and per-region readers default to 4 whatever the job has; a share of the job's
  # threads keeps a 2- or 8-thread job inside its allocation. Speed 2026-12-18: a quarter, at most 16 (was an eighth, at most 4):
  # the pool is also every region's inner rayon pool, and the floor-1 run's chr1, alone at the end, held human assemble
  # (77 -> 55 s, products identical at 16 and 64)
  local ASM_POLISH=$(( ${JOB_THREADS:-$THREADS} / 4 )); [ "$ASM_POLISH" -ge 1 ] || ASM_POLISH=1; [ "$ASM_POLISH" -le 16 ] || ASM_POLISH=16
  # the side products of the previous assembly go too: a failed or switched-off step must not leave them beside the new GTF
  rm -f "$OUT.final.gtf" "$OUT.final.pid" "$OUT.final.rc" "$OUT.final.async" "$OUT.final.reported" "$OUT.final.base.gtf" "$OUT.final.raw.gtf" "$OUT.final.raw.gtf.tmp" "$OUT".final_run.* "$OUT.final.named.gtf" "$OUT.named.gtf" "$OUT.chainscore.gtf" "$OUT.earlyends.gtf" "$OUT.capstarts.gtf" \
        "$OUT.oneloci.gtf" "$OUT.oneread.gtf" "$OUT.oneread.ranked.gtf" "$OUT.oneread.promoted.gtf" "$OUT.ranked.gtf" "$OUT.guided.gtf" \
        "$OUT.gtf" "$OUT.families.gtf"   # audit 2026-12-13: and the GTFs themselves, else a failed run left the old ones beside this run's settings records
  # the layered and the base run share every argument up to their own (one array, so the two cannot drift apart)
  local asm=(env "${seed_env[@]}" RUSTLE_REGION_READ_BUDGET="$ASM_BUDGET" "$BIN/rustle" copy-assign --assemble-only --threads "$ASM_POLISH" --region-threads "${RUSTLE_REGION_THREADS:-$ASM_REGIONS}" "${scope[@]}" --assembly-junctions "${RP_ASM_JUNCTIONS:-strict}" $POLISH)
  if [ "${#layers[@]}" -gt 0 ]; then
    # one subshell = the run, then its product under its final name (a rename, so PREFIX.final.gtf is whole or absent)
    ( "${asm[@]}" "${layers[@]}" --gtf-tpm \
      --bam "$BAM" --fasta "$FASTA" --out "$OUT.final_run" > "$OUT.final.log" 2>&1 \
        && [ -s "$OUT.final_run.gtf" ] && mv -f "$OUT.final_run.gtf" "$OUT.final.gtf"; rc=$?; rm -f "$OUT".final_run.*; echo "$rc" > "$OUT.final.rc" ) &
    fin_pid=$!
  fi
  # set -e ends the stage when the base run fails: the background layered run must not outlive it holding memory and threads
  local rc=0
  # PREFIX.polish_reasons.tsv (2026-11-24, user): every transcript the polishing removed, with the rule that removed it, written
  # by the assembler itself. Read by stage `provenance`.
  # RUSTLE_POLISH_REASONS=0 = no table; a binary built before the option is detected and simply gets no such argument.
  local reasons=(); rm -f "$OUT.polish_reasons.tsv"
  if [ "${RUSTLE_POLISH_REASONS:-1}" != 0 ] && [ "${RUSTLE_ASSEMBLY_POLISH:-full}" = full ] && [[ "$("$BIN/rustle" copy-assign --help 2>/dev/null)" == *--polish-reasons* ]]; then   # not `| grep -q`: under pipefail an early-closed pipe (the help is 100 kB) reads as "no such option"
    reasons=(--polish-reasons "$OUT.polish_reasons.tsv"); fi
  "${asm[@]}" "${reasons[@]}" --gtf-tpm \
    --bam "$BAM" --fasta "$FASTA" --out "$OUT" > "$OUT.assemble.log" 2>&1 || rc=$?
  if [ "$rc" != 0 ]; then
    if [ -n "$fin_pid" ]; then kill_tree "$fin_pid"; wait "$fin_pid" 2>/dev/null || true; rm -f "$OUT".final_run.*; fi
    [ -z "${RP_F1_BG:-}" ] || kill_tree "$RP_F1_BG"   # the early floor-1 job: a rerun would start a second one on the same --out
    echo "[rustle_pipeline] assemble failed (exit $rc, see $OUT.assemble.log)" >&2; exit "$rc"
  fi
  wait "$pre_pid" 2>/dev/null || true
  # --assemble-only still writes the four assign tables, header only (the assign stages write PREFIX.assign.*): not left behind
  local t; for t in assignments quant families famcn_readonly; do [ "$(head -2 "$OUT.$t.tsv" 2>/dev/null | wc -l)" -gt 1 ] || rm -f "$OUT.$t.tsv"; done
  if [ -n "$fin_pid" ] && [ "${RP_LAYERS_BG:-0}" = 1 ]; then
    # round 66: under `all` the layered run (about 25 s longer on A119b) ends under families; `all` waits for this pid
    # pid, host and start time: a later run must not take another process that reuses the pid for this one (audit 2026-11-19)
    echo "$fin_pid $(hostname) $(proc_start "$fin_pid")" > "$OUT.final.pid"
    ln -f "$OUT.gtf" "$OUT.final.base.gtf" 2>/dev/null || cp -p "$OUT.gtf" "$OUT.final.base.gtf"   # as on the deferred path below (audit 2026-12-12)
    say "assemble: the layered assembly $OUT.final.gtf is finishing in the background"
  elif [ -n "$fin_pid" ] && [ "${RP_LAYERS_DEFER:-0}" = 1 ]; then
    # the chain score reads this assembly, before the ends and one-read steps change PREFIX.gtf: a hard link keeps it
    wait "$fin_pid" || true; ln -f "$OUT.gtf" "$OUT.final.base.gtf" 2>/dev/null || cp -p "$OUT.gtf" "$OUT.final.base.gtf"; echo "0 $(hostname) ended" > "$OUT.final.pid"
  elif [ -n "$fin_pid" ] && [ "${RP_LAYERS_ASYNC:-0}" = 1 ]; then
    # the report reads the assembler's PREFIX.gtf (the ends and one-read steps after this stage replace it): a hard link keeps it
    wait "$fin_pid" || true; ln -f "$OUT.gtf" "$OUT.final.base.gtf" 2>/dev/null || cp -p "$OUT.gtf" "$OUT.final.base.gtf"; : > "$OUT.final.async"
    ( RP_REPORT_GTF=$OUT.final.base.gtf; layered_report; [ "${RUSTLE_SEEDPOOL_KEEP:-0}" != 0 ] || rm -rf "${RP_POOL_DIR:?}"; : > "$OUT.final.reported" ) &
    echo "$! $(hostname) $(proc_start "$!")" > "$OUT.final.pid"
    say "assemble: the report of the layered assembly $OUT.final.gtf is running in the background"
  elif [ -n "$fin_pid" ]; then
    wait "$fin_pid" || true; layered_report; rm -f "$OUT.final.rc"   # nothing reads the code on this path
  fi
  # the good pool is only the good pool if the binary used the table: an empty table is ignored and the region-local rule applies, a table
  # from another BAM keeps every secondary it does not know; either way the run is wider than --seed-pool good says
  if [ "$SEED_POOL" = good ] && grep -qE 'table IGNORED|the table may come from a different BAM' "$OUT.assemble.log"; then
    echo "[rustle_pipeline] --seed-pool good: copy_assign did not apply the best-AS table ($(grep -m1 -E 'table IGNORED|the table may come from a different BAM' "$OUT.assemble.log" | cut -c1-300)); the assembly is not the good pool: delete $table and $table.asbin, then run again (an absent table is rebuilt; see $OUT.assemble.log)" >&2; exit 3
  fi
  # copy_assign writes PREFIX.families.gtf and PREFIX.gtf a few ms apart; on a filesystem with sub-second mtimes fam_gtf_guard's
  # `-ot` can then call it older (seen on NFS, 2026-10-29). Stamp it with PREFIX.gtf's mtime: same assembly, same age.
  [ "$FAM_GTF" = "$OUT.gtf" ] || [ ! -s "$FAM_GTF" ] || touch -r "$OUT.gtf" "$FAM_GTF"
  say "assemble: $(awk -F'\t' '$3=="transcript"' "$OUT.gtf" | wc -l) transcripts"
  if [ "$BRIDGE_MODE" = f1units ]; then
    say "assemble: $(grep -c 'fusion_of "' "$OUT.gtf") bridge transcripts cut into $(awk -F'\t' '$3=="transcript"' "$FAM_GTF" | grep -c 'fusion_unit "') units in the families input $FAM_GTF ($OUT.bridge_units.tsv)"
  elif [ "$FAM_GTF" != "$OUT.gtf" ]; then
    say "assemble: $(grep -c 'fusion_of "' "$OUT.gtf") bridge transcripts kept as fusion_of relations; families input $FAM_GTF"
  fi
}
# Register 1816 (user, 2026-11-19): the default model is r1813 (register 1813: nothing taken from the sample, so a chain's score does
# not move with the rest of the chain set; RUSTLE_CHAINSCORE_MODEL=r1769 = the model before), and the 5' truncation rule is on.
# RUSTLE_TRUNC5_RATIO=R (register 1815; unset = 3.22, 0 = off): the same pass also drops a chain when the reads
# that carry it and splice on past its 5' end outnumber the reads matching it exactly by more than R. Needs the chain score pass on.
# Register 1761, default since 2026-11-16 (user; RUSTLE_CHAINSCORE=0 = off): the layered assembly loses the multi-exon chains the
# frozen chain score puts below its fixed cut. The score is computed on $OUT.gtf (what the rule was tested on) and the same chain
# list is taken out of $OUT.final.gtf;
# $OUT.chainscore.gtf is $OUT.gtf filtered. $OUT.gtf and the families input are never changed. A failure is reported and leaves $OUT.final.gtf unfiltered.
# shortcut: one more BAM pass after every assemble (1-2 min on a 12M-read sample); fold the features into copy_assign if it matters
# RUSTLE_CHAINSCORE_MODEL picks the weight file of the chain score filter: unset or r1769 = the default since 2026-11-18 (user;
# register 1769: decile model fit on 11 samples of six species, no ORF feature, cut 0.02 since register 1810 (was 0.055 = at least 0.95 of the correct chains kept
# on each of the 12 samples; HG002 unseen keeps 0.978 at precision 0.280 against 0.970 at 0.259 for r1677); r1677 = the default
# until then (fit on OR6737 + A119b, cut 0.061); or a path to a model file.
export RUSTLE_TRUNC5_RATIO=${RUSTLE_TRUNC5_RATIO:-3.22}
chainscore_model() {
  local m="${RUSTLE_CHAINSCORE_MODEL:-r1813}"
  case "$m" in */*|*.json) printf '%s\n' "$m" ;; *) printf '%s\n' "$RP_DRIVER_DIR/data/chainscore_$m.json" ;; esac
}
# user goal 2026-12-11 (register 2347): the chain score filter and the fraction rescue run as `rustle chain-score` / `frac-rescue`
# (the rescue needs a model of the design `frozen9`, the default; with r1769 or r1677 it is reported as failed and left out).
# user goal 2026-12-11 (register 2353): the one-read list runs as `rustle one-read-clean | one-read-loci | one-read-admit | one-read-rank | ranked-list`,
# formerly scripts (row 2357: also one-read-cut and multicopy-candidates). Rows 2358-2374: the BAM passes and the table steps run in
# `bam_tables` / `annot_utils` (src/bam_tables.rs, src/annot_utils.rs). All through rs_run (above stage_map).
# proc_start PID: when a process started, in clock ticks since boot (field 22 of its stat; the name before it may hold spaces). `ps -o lstart`
# works it out from the wall clock and now and then gives the next second: a running job then passed for a dead one (audit 2026-12-27)
proc_start() { local s; s=$(cat "/proc/$1/stat" 2>/dev/null) || return 0; s=${s##*) }; set -- $s; echo "${20}"; }
# kill_tree PID: stop a background job with every process under it (pkill -P reaches one level only). A process is halted before its
# children are killed: a shell whose command was killed first went on to its next line
kill_tree() { local c; kill -STOP "$1" 2>/dev/null || return 0; for c in $(pgrep -P "$1" 2>/dev/null); do kill_tree "$c"; done; kill "$1" 2>/dev/null || true; kill -CONT "$1" 2>/dev/null || true; }
# `rustle cap-stage` (register 1717). Exit 3 of the binary = refused by the cap self-check: status 1 here.
cap_stage() {
  local rc=0; rs_run cap-stage "$@" || rc=$?
  [ $rc != 3 ] || rc=1; return $rc
}
final_chainscore() {
  [ "${RUSTLE_CHAINSCORE:-1}" != 0 ] || return 0
  local base="$OUT.gtf"; [ ! -s "$OUT.final.base.gtf" ] || base="$OUT.final.base.gtf"   # the deferred report (RP_LAYERS_DEFER)
  local fr=()
  # audit 2026-12-21: the Rust command also runs the fraction rescue on its own BAM pass (one pass, not two; final_frac_rescue
  # takes $OUT.frac_rescue.pre.gtf), unless the tied fragments step changes $OUT.final.gtf in between
  rm -f "$OUT.frac_rescue.pre.gtf"
  if [ "${RUSTLE_TIED_FRAGMENTS:-0}" != 1 ] && frac_wanted; then
    fr=(--frac "$OUT.polish_reasons.tsv" "$OUT.frac_rescue.pre.gtf" --frac-cut "${RUSTLE_FRAC_RESCUE_CUT:-0.2}" --frac-trunc5 "${RUSTLE_TRUNC5_RATIO:-0}")
  fi
  if rs_run chain-score "$(chainscore_model)" "$base" "$BAM" "$FASTA" \
       "$OUT.chainscore.gtf.tmp" "${JOB_THREADS:-$THREADS}" "$OUT.final.gtf" "$OUT.final.gtf.tmp" ${fr[@]+"${fr[@]}"} > "$OUT.chainscore.log" 2>&1 && [ -s "$OUT.final.gtf.tmp" ]; then
    mv -f "$OUT.chainscore.gtf.tmp" "$OUT.chainscore.gtf"; mv -f "$OUT.final.gtf.tmp" "$OUT.final.gtf"
    say "assemble: chain score filter, $(grep -m1 'by the same chain list' "$OUT.chainscore.log" | sed 's/^[^:]*: //') taken out of $OUT.final.gtf ($OUT.chainscore.gtf: $(tail -1 "$OUT.chainscore.log"))"
  else
    rm -f "$OUT.chainscore.gtf.tmp" "$OUT.final.gtf.tmp" "$OUT.frac_rescue.pre.gtf" "$OUT.frac_rescue.pre.gtf.tmp" "$OUT.frac_rescue.pre.gtf.union.tmp"
    say "assemble: WARNING the chain score filter failed (see $OUT.chainscore.log); $OUT.final.gtf is the unfiltered layered assembly"
  fi
}
# oneread: OPT-IN (register 1766, rule S3b; RUSTLE_ONEREAD=1 also appends its models to $OUT.final.gtf at the end of assemble).
# $OUT.oneread.gtf = one-read chains the default lacks that pass `rustle one-read-admit`: every junction also in another read, > 0.05 of the
# reads on each junction colinear, no longer read, ORF >= 900 nt with no early stop. Costs a second assemble at a 1-read floor
# ($OUT.oneread.d/) and one BAM pass. $OUT.gtf and the families input are untouched.
# $OUT.oneread.ranked.gtf (register 1806) = ALL one-read chains the default lacks, best oneread_score first (`rustle one-read-rank`,
# model tools/data/oneread_r1899.json, RUSTLE_ONEREAD_MODEL=r1806 = the model before): a separate tier to browse, not a filter; one more BAM pass.
# One floor-1 assembly for both the one-read tiers and the multi-copy stage (register 1937, user 2026-11-24). The two stages
# asked for the same run but for the pooling-guard bypass; with RUSTLE_MULTICOPY_GATE now 1 by default they are the same
# command, and whichever stage runs second takes the first one's GTF. f1_settings = everything the run depends on that a
# stage chooses; a floor-1 GTF is reused only when its recorded settings equal the caller's and it is newer than $OUT.gtf.
# RUSTLE_F1_SHARE=0 = each stage assembles for itself, as before.
f1_settings() { printf 'gate=%s mono=%s dup=%s pool=%s ratio=%s contig=%s astable=%s bam=%s polish=%s\n' "$1" "$2" "${RP_DUP_COUNT_USER:-0}" "$SEED_POOL" "$SEED_RATIO" "${CONTIG:-}" "${AS_TABLE:-}" "$BAM" "$POLISH"; }
f1_shared() {  # f1_shared OTHER_DIR SETTINGS -> prints OTHER_DIR/f1.gtf when it can stand for this stage's run
  [ "${RUSTLE_F1_SHARE:-1}" != 0 ] && [ -s "$1/f1.gtf" ] && [ -s "$1/f1.settings" ] && [ "$1/f1.gtf" -nt "$OUT.gtf" ] && [ "$(cat "$1/f1.settings")" = "$2" ] && echo "$1/f1.gtf"
  return 0
}
# pool_mark SIG|""|failed OD: tells a waiting floor-1 child (pool_from_parent) that the pool pass is running / done with SIG / failed
pool_mark() { rm -f "$2/pool.sig" "$2/pool.failed"; case "$1" in "") ;; failed) : > "$2/pool.failed" ;; *) printf '%s\n' "$1" > "$2/pool.sig" ;; esac; return 0; }
# pool_from_parent SIG OD: in the floor-1 child of oneloci_f1_early, wait for the parent's pool pass and, when it ran the same command,
# hard-link its pool and log instead of a second pass. Any doubt (parent gone, pool failed, other command, link failed) = run our own.
pool_from_parent() {
  local from=${RP_POOL_FROM:-} parent=${RP_POOL_PARENT:-}; unset RP_POOL_FROM RP_POOL_PARENT
  [ -n "$from" ] && [ -n "$parent" ] || return 1
  while [ -d "$from" ] && [ ! -e "$from/pool.sig" ] && [ ! -e "$from/pool.failed" ] && kill -0 "$parent" 2>/dev/null; do sleep 0.2; done
  [ -s "$from/pool.sig" ] && [ "$(cat "$from/pool.sig")" = "$1" ] || return 1
  local f; for f in pool.bam pool.bam.bai pool.bam.repick.tsv; do [ ! -e "$from/$f" ] || ln -f "$from/$f" "$2/$f" || return 1; done
  cp "${from%.seedpool.d}.seedpool.log" "$OUT.seedpool.log" && [ -s "$2/pool.bam" ] && [ -s "$2/pool.bam.bai" ]
}
f1_bam() {  # prints the main run's kept repaired reads when a floor-1 run would otherwise repair the same BAM again
  local kept="$OUT.shortexons.d/reads.bam"
  # the sub-run would repair (assemble named, switch not 0), the main run was repaired (its table is there) and kept the reads
  if [ -z "${RP_ALL:-}" ] && [ "${RUSTLE_SHORTEXONS:-1}" = 1 ] && [ -s "$kept" ] && [ -s "$kept.bai" ] && [ -s "$OUT.shortexons.reads.tsv" ] \
     && [ "$kept" -nt "$BAM" ]; then echo "$kept"; fi
  return 0
}
# child_threads: the --threads flag of a child assembly, only when the user gave one. Passing the default 4 made the child take 4 as
# the whole job (8 regions) while the main assembly swept the allocation (audit 2026-12-13)
child_threads() { [ "$THREADS_SET" = 0 ] || printf -- '--threads %s' "$THREADS"; }
f1_run() {  # f1_run OUT_PREFIX [ENV=VALUE...]: the floor-1 assembly of the one-read stages
  local o=$1 fb; shift; fb=$(f1_bam); [ -z "$fb" ] || say "floor-1 assembly on the repaired reads the main run kept ($fb)" >&2
  env "$@" ${fb:+"RP_SHORTEXONS_FROM=$BAM"} RUSTLE_SHORTEXONS_KEEP=0 RUSTLE_DUP_COUNT="${RP_DUP_COUNT_USER:-0}" RUSTLE_MIN_CHAIN_READS=1 RUSTLE_ASSEMBLY_LAYERS=off RUSTLE_ONEREAD=0 RP_NO_PREFLIGHT=1 RUSTLE_SEED_POOL="$SEED_POOL" RUSTLE_SEED_AS_RATIO="$SEED_RATIO" bash "$0" assemble --bam "${fb:-$BAM}" --fasta "$FASTA" \
    --out "$o" $(child_threads) ${BIN:+--bin "$BIN"} ${CONTIG:+--contig "$CONTIG"} ${AS_TABLE:+--as-table "$AS_TABLE"} || return
  # nothing reads the floor-1 run's families input (84-151 MB) or its small side tables
  rm -f "$o.families.gtf" "$o.bridge_junctions.tsv" "$o.bridges.tsv" "$o.params.tsv" "$o".assemble.{polish,scope,seed_env,ownpool} "$o.molecules.tsv" "$o.molecules.tsv.asbin"
}
# Supported ends (row 1992). RUSTLE_SUPPORTED_ENDS unset = 3 (the 3' end; default since 2026-11-28, user), 5 | both = opt-in
# (the 5' end gains on human and mouse and loses against ape RefSeq starts), 0 = off. After the main assembly of `all` each chosen end
# of a spliced transcript of $OUT.gtf moves inward to the most extended read end that max(2, 10%) of the chain's reads reach within
# 10 bp (`rustle end-choice`; tag ends_moved). Chains do not change. $OUT.gtf keeps its time; $OUT.final.gtf is not touched.
stage_ends() {
  # RUSTLE_ALT_ENDS (row 1993; unset = 1 since 2026-11-28, user, with the union rule of row 1994; 0 = off): a chain whose MAIN 3' end (>= half of its reads, polyA signal, not A-rich)
  # lies >= 50 bp inside the first model's end also gets a second model there (id .a3, alt_end "3"): two transcripts, one chain.
  local which=${RUSTLE_SUPPORTED_ENDS:-3} alt=${RUSTLE_ALT_ENDS:-1}
  case "$alt" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_ALT_ENDS must be 0 or 1 (got '$alt')" >&2; exit 2 ;; esac
  case "$which" in 0) [ "$alt" = 1 ] || return 0 ;; 3|5|both) ;; *) echo "[rustle_pipeline] RUSTLE_SUPPORTED_ENDS must be 0, 3, 5 or both (got '$RUSTLE_SUPPORTED_ENDS')" >&2; exit 2 ;; esac
  [ -s "$OUT.gtf" ] || return 0
  if grep -q 'ends_moved "\|alt_end "' "$OUT.gtf"; then return 0; fi
  local alt_fa=(); [ "$alt" != 1 ] || alt_fa=("$FASTA")
  if rs_run end-choice "$OUT.gtf" "$BAM" "$OUT.ends.tmp.gtf" "$which" "${JOB_THREADS:-$THREADS}" "${alt_fa[0]-}" > "$OUT.ends.log" 2>&1 && [ -s "$OUT.ends.tmp.gtf" ]; then
    touch -r "$OUT.gtf" "$OUT.ends.tmp.gtf"; mv -f "$OUT.ends.tmp.gtf" "$OUT.gtf"; say "assemble: $(tail -1 "$OUT.ends.log") -> $OUT.gtf (RUSTLE_SUPPORTED_ENDS=0 = off)"
  else rm -f "$OUT.ends.tmp.gtf"; say "assemble: WARNING the supported ends failed (see $OUT.ends.log); $OUT.gtf keeps the assembler's ends"; fi
}
# Unspliced relatives of spliced genes (row 1995; first called "processed copies", renamed 2026-11-29; OPT-IN, RUSTLE_UNSPLICED_RELATIVES=1, unset = 0). After the main assembly of `all`: a single-exon model
# (id UR_..., unspliced_relative "1") at each place where >= 2 reads with an unspliced primary also align spliced through an intron
# of an assembled transcript, and $OUT.gtf has no model (`rustle unspliced-relatives`): unspliced family members the single-exon
# floor leaves out. $OUT.gtf keeps its time; a failure leaves it as it was.
stage_unspliced_relatives() {
  [ -z "${RUSTLE_PROCESSED_COPIES:-}" ] || { echo "[rustle_pipeline] RUSTLE_PROCESSED_COPIES was renamed RUSTLE_UNSPLICED_RELATIVES on 2026-11-29 (tags unspliced_relative / relative_of, ids UR_)" >&2; exit 2; }
  [ "${RUSTLE_UNSPLICED_RELATIVES:-0}" = 1 ] || return 0
  [ -s "$OUT.gtf" ] || return 0
  if grep -q 'unspliced_relative "' "$OUT.gtf"; then return 0; fi
  local table="${AS_TABLE:-}" tbam="$BAM"; ( seed_score_table ) > "$OUT.unspliced_relatives.log" 2>&1 || true
  [ -n "$table" ] || table=$OUT.molecules.tsv   # the subshell's choice: seed_score_table always leaves PREFIX.molecules.tsv as, or linking to, it
  if [ -s "$table" ] && rs_run unspliced-relatives "$OUT.gtf" "$BAM" "$table" "$OUT.unspliced_relatives.tmp.gtf" "$THREADS" >> "$OUT.unspliced_relatives.log" 2>&1 && [ -s "$OUT.unspliced_relatives.tmp.gtf" ]; then
    # the families stage reads $FAM_GTF (PREFIX.families.gtf, written by the assembler), not $OUT.gtf: without this the new
    # models could never become family members (found 2026-11-29: 0 of 102 on KB3781)
    if [ "$FAM_GTF" != "$OUT.gtf" ] && [ -s "$FAM_GTF" ] && ! grep -q 'unspliced_relative "' "$FAM_GTF"; then
      cp -p "$FAM_GTF" "$OUT.unspliced_relatives.fam.tmp" && grep 'unspliced_relative "' "$OUT.unspliced_relatives.tmp.gtf" >> "$OUT.unspliced_relatives.fam.tmp"; touch -r "$FAM_GTF" "$OUT.unspliced_relatives.fam.tmp"; mv -f "$OUT.unspliced_relatives.fam.tmp" "$FAM_GTF"
    fi
    touch -r "$OUT.gtf" "$OUT.unspliced_relatives.tmp.gtf"; mv -f "$OUT.unspliced_relatives.tmp.gtf" "$OUT.gtf"; say "assemble: $(tail -1 "$OUT.unspliced_relatives.log") -> $OUT.gtf${FAM_GTF:+ and $FAM_GTF}"
  else rm -f "$OUT.unspliced_relatives.tmp.gtf"; say "assemble: WARNING the unspliced relatives failed (see $OUT.unspliced_relatives.log); $OUT.gtf is the assembly without them"; fi
}
# RUSTLE_FAMILIES_ADDITIONS (row 1996; unset = 1 since 2026-11-29, user; 0 = before): the families stage reads $FAM_GTF, a file the assembler
# writes, so the transcripts added to $OUT.gtf afterwards never reach it. With the switch the clean one-read chains (row 1990)
# and the second models (row 1993) are appended to $FAM_GTF as well. Moved ends are not carried over.
stage_famsync() {
  [ "${RUSTLE_FAMILIES_ADDITIONS:-1}" = 1 ] || return 0
  [ "$FAM_GTF" != "$OUT.gtf" ] && [ -s "$FAM_GTF" ] && [ -s "$OUT.gtf" ] || return 0
  if grep -q 'one_read_chain "\|alt_end "' "$FAM_GTF"; then return 0; fi
  # 2026-12-19: awk (was an inline Python script): $FAM_GTF, then every line of $OUT.gtf whose transcript is tagged one_read_chain / alt_end
  { cat "$FAM_GTF" && awk -F'\t' 'NR == FNR { if (NF > 8 && $3 == "transcript" && $9 ~ /one_read_chain "|alt_end "/ && match($9, /transcript_id "[^"]+"/)) k[substr($9, RSTART + 15, RLENGTH - 16)] = 1; next }
      match($0, /transcript_id "[^"]+"/) && (substr($0, RSTART + 15, RLENGTH - 16) in k)' "$OUT.gtf" "$OUT.gtf"; } > "$FAM_GTF.tmp" && { touch -r "$FAM_GTF" "$FAM_GTF.tmp"; mv -f "$FAM_GTF.tmp" "$FAM_GTF"; say "assemble: $(grep -c 'one_read_chain "\|alt_end "' <(awk -F'\t' '$3=="transcript"' "$FAM_GTF")) added transcripts also written to $FAM_GTF (RUSTLE_FAMILIES_ADDITIONS=0 = off)"; } || { rm -f "$FAM_GTF.tmp"; say "assemble: WARNING the added transcripts were not written to $FAM_GTF (it is unchanged)"; }
}
# One-read transcripts in `all` (rows 1987, 1990; user 2026-11-27). After the main assembly, from the floor-1 assembly (the one the
# one-read tier reuses), `rustle one-read-loci`:
#  - INTO $OUT.gtf, rule A of row 1990 (tag one_read_chain "clean"; RUSTLE_ONE_READ_CHAINS=0 = off): a chain one read has, that no
#    read contradicts (every read sharing an intron has the same chain or a contiguous part), that no read or transcript contains,
#    with an ORF >= 900 nt, no early stop and >= 3 introns, and whose read has no other alignment within 10 ms (row 1991: without
#    this test a silent family copy could get such a chain from a tied read). Held out: 0.36-0.48 exact against 0.12-0.35 for two-read chains;
#    cost <= 0.003 of exact-chain precision. $OUT.gtf keeps its time, so nothing downstream is redone for it.
#  - SIDE FILE $OUT.oneloci.gtf = $OUT.gtf + the one-read loci of row 1987 (tag one_read_locus "supported"; RUSTLE_ONE_READ_LOCI=0
#    = off): at places the assembly leaves empty, every intron also in another read. Real genes, mostly fragments (exact chain
#    8-17%), which is why they are not in $OUT.gtf (they cost 0.008-0.029 there).
# A failure of either leaves $OUT.gtf as it was.
# 2026-12-06: the floor-1 assembly of stage_oneloci, started beside the main assembly instead of after its post-steps. It reads
# the BAM and the score table, nothing of the main run, so it is the same run; stage_oneloci waits for it and stamps it (it can
# finish before PREFIX.gtf is written, and f1_shared takes only a floor-1 assembly newer than PREFIX.gtf). Only where
# stage_oneloci follows (RP_F1_EARLY, set by the dispatch), with the own pool (its table is ready), without the short-exon
# repair (then the floor-1 run reads the main run's kept reads), not under --low-mem. RUSTLE_F1_EARLY=0 = off.
oneloci_f1_early() {
  RP_F1_BG=
  [ "${RP_F1_EARLY:-0}" = 1 ] && [ "${RUSTLE_F1_EARLY:-1}" != 0 ] && [ "$LOW_MEM" != 1 ] && [ "${RUSTLE_F1_SHARE:-1}" != 0 ] || return 0
  [ "${RUSTLE_ONE_READ_CHAINS:-1}" != 0 ] || [ "${RUSTLE_ONE_READ_LOCI:-supported}" != 0 ] || return 0
  [ -n "${RP_ALL:-}" ] && [ "${RUSTLE_SHORTEXONS:-0}" = 0 ] && [ -z "$(f1_bam)" ] || return 0   # under `all` the repair is off unless asked for
  local d="$OUT.oneread.d"; mkdir -p "$d"; rm -f "$d/f1.gtf" "$d/f1.settings" "$d/f1.done"
  ( SEED_RATIO=$RP_FAMILY_RATIO; gate1=(); [ "${RUSTLE_ONEREAD_GATE:-1}" = 0 ] || gate1=(RUSTLE_GATE_MIN_READS=1)
    # an own-pool child takes this run's pool (same command) instead of a second pass over the BAM (audit 2026-12-21)
    [ "$SEED_POOL" != own ] || export RP_POOL_FROM="$OUT.seedpool.d" RP_POOL_PARENT=$$
    f1_run "$d/f1" "${gate1[@]}" > "$OUT.oneloci.log" 2>&1 && printf '%s\n' "$(f1_settings "${RUSTLE_ONEREAD_GATE:-1}" 0)" > "$d/f1.settings"; : > "$d/f1.done" ) &
  RP_F1_BG=$!
}
# multicopy-candidates "$OUT.gtf" F1 into PREFIX.oneread.d/oneloci.cand.gtf; its log is written last and only on success, so a
# present log means a finished file (multicopy and the side file take it from there; audit 2026-12-21: both used to run it at once)
cand_run() {
  local d="$OUT.oneread.d" crc=0; rm -f "$d/oneloci.cand.gtf.log"
  # a new file by rename: multicopy may hold a hard link to the last one
  rs_run multicopy-candidates "$OUT.gtf" "$1" "$d/oneloci.cand.tmp.gtf" > "$d/oneloci.cand.gtf.log.tmp" 2>&1 || crc=$?
  if [ "$crc" = 0 ]; then mv -f "$d/oneloci.cand.tmp.gtf" "$d/oneloci.cand.gtf"; mv -f "$d/oneloci.cand.gtf.log.tmp" "$d/oneloci.cand.gtf.log"
  else cat "$d/oneloci.cand.gtf.log.tmp"; rm -f "$d/oneloci.cand.gtf.log.tmp" "$d/oneloci.cand.tmp.gtf"; fi
  return "$crc"
}
cand_ready() {
  local oc="$OUT.oneread.d/oneloci.cand.gtf"
  [ -s "$oc" ] && [ -s "$oc.log" ] && [ "$oc" -nt "$OUT.oneread.d/f1.gtf" ] && [ ! "$oc" -ot "$OUT.gtf" ]
}
# end of assemble under `all`: famsync, and beside it the candidates both multicopy and the side file read
famsync_cand() {
  local p=""
  if [ "${RP_ONELOCI_SIDE:-0}" = 1 ] && [ "${RUSTLE_ONE_READ_LOCI:-supported}" != 0 ] && [ -s "$OUT.gtf" ] && [ -s "$OUT.oneread.d/f1.gtf" ]; then
    ( cand_run "$OUT.oneread.d/f1.gtf" > /dev/null 2>&1 ) & p=$!
  fi
  stage_famsync
  [ -z "$p" ] || wait "$p" || true   # a failure leaves no log: the two readers then run it themselves
}
stage_oneloci() {
  local chains=${RUSTLE_ONE_READ_CHAINS:-1} loci=${RUSTLE_ONE_READ_LOCI:-supported}
  [ -s "$OUT.gtf" ] || return 0
  if grep -q 'one_read_chain "' "$OUT.gtf"; then chains=0; fi
  if [ "$loci" != 0 ] && [ -s "$OUT.oneloci.gtf" ] && [ ! "$OUT.oneloci.gtf" -ot "$OUT.gtf" ]; then loci=0; fi
  if [ "$chains" = 0 ] && [ "$loci" = 0 ]; then return 0; fi
  local d="$OUT.oneread.d" gate1=() f1set f1; mkdir -p "$d"
  # Audit 2026-12-03: the floor-1 run here takes the family stages' width, not the 0.99 the main assembly got by its stage name
  # (2026-12-01). The run is the one `multicopy` and `oneread` ask for (register 1937: one of them is reused), and since
  # 2026-12-01 their settings never matched this one's, so `all` assembled at floor 1 twice.
  local SEED_RATIO=$RP_FAMILY_RATIO
  [ "${RUSTLE_ONEREAD_GATE:-1}" = 0 ] || gate1=(RUSTLE_GATE_MIN_READS=1)
  if [ -n "${RP_F1_BG:-}" ]; then   # oneloci_f1_early made it for this assembly; a failed one is simply made again below
    if wait "$RP_F1_BG" && [ -s "$d/f1.gtf" ] && [ -s "$d/f1.settings" ]; then touch "$d/f1.gtf"; fi; RP_F1_BG=
  fi
  f1set=$(f1_settings "${RUSTLE_ONEREAD_GATE:-1}" 0); f1=$(f1_shared "$d" "$f1set"); [ -n "$f1" ] || f1=$(f1_shared "$OUT.multicopy.d" "$f1set")
  if [ -z "$f1" ]; then
    rm -f "$d/f1.gtf" "$d/f1.settings"
    if f1_run "$d/f1" "${gate1[@]}" > "$OUT.oneloci.log" 2>&1; then printf '%s\n' "$f1set" > "$d/f1.settings"; f1="$d/f1.gtf"
    else say "assemble: WARNING the one-read transcripts failed in the floor-1 assembly (see $OUT.oneloci.log); $OUT.gtf is the assembly without them"; return 0; fi
  fi
  local table="${AS_TABLE:-}" tbam="$BAM"; ( seed_score_table ) >> "$OUT.oneloci.log" 2>&1 || true
  [ -n "$table" ] || table=$OUT.molecules.tsv   # the subshell's choice: seed_score_table always leaves PREFIX.molecules.tsv as, or linking to, it
  if [ "$chains" = 1 ]; then
    # RP_ENDS_PID (speed audit 2026-12-07): the supported ends are being moved beside this step. `clean` reads only the intron
    # chains, which the ends step never changes, and writes its input followed by its own lines: so it runs on the
    # assembler's file (a hard link) and its lines are put after the ends step's output
    # RUSTLE_ENDS_PARALLEL=0 = the two steps one after the other, as before
    local cbase="$OUT.gtf"; [ -z "${RP_ENDS_PID:-}" ] || cbase="$OUT.gtf.pre"
    if [ -s "$table" ] && rs_run one-read-clean "$cbase" "$f1" "$BAM" "$FASTA" "$OUT.onechains.tmp.gtf" "${JOB_THREADS:-$THREADS}" 3 "$table" >> "$OUT.oneloci.log" 2>&1 && [ -s "$OUT.onechains.tmp.gtf" ]; then
      if [ -n "${RP_ENDS_PID:-}" ]; then
        wait "$RP_ENDS_PID" || exit $?; RP_ENDS_PID=
        { cat "$OUT.gtf"; tail -c +$(( $(stat -c %s "$cbase") + 1 )) "$OUT.onechains.tmp.gtf"; } > "$OUT.onechains.tmp2.gtf"; mv -f "$OUT.onechains.tmp2.gtf" "$OUT.onechains.tmp.gtf"
      fi
      touch -r "$OUT.gtf" "$OUT.onechains.tmp.gtf"; mv -f "$OUT.onechains.tmp.gtf" "$OUT.gtf"
      say "assemble: $(tail -1 "$OUT.oneloci.log") -> $OUT.gtf (RUSTLE_ONE_READ_CHAINS=0 = off)"
    else rm -f "$OUT.onechains.tmp.gtf"; say "assemble: WARNING the one-read chains failed (see $OUT.oneloci.log); $OUT.gtf is the assembly without them"; fi
  fi
  # speed audit 2026-12-07: under `all` the side file is written by the side job (all_oneloci), beside families: no stage reads it
  if [ "$loci" != 0 ] && [ "${RP_ONELOCI_SIDE:-0}" != 1 ]; then
    if ( crc=0; if [ "$f1" = "$d/f1.gtf" ] && cand_ready; then :; else cand_run "$f1" || crc=$?; fi
         cat "$d/oneloci.cand.gtf.log" 2>/dev/null; [ "$crc" = 0 ] || exit 1   # its own log: the multi-copy stage takes the file and its line
         rs_run one-read-loci "$OUT.gtf" "$d/oneloci.cand.gtf" "$BAM" "$table" "$OUT.oneloci.gtf" "${JOB_THREADS:-$THREADS}" supported ) >> "$OUT.oneloci.log" 2>&1; then
      say "assemble: one-read loci (side file): $(tail -1 "$OUT.oneloci.log") -> $OUT.oneloci.gtf"
    else say "assemble: WARNING the one-read loci failed (see $OUT.oneloci.log); no $OUT.oneloci.gtf"; fi
  fi
}
stage_oneread() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] oneread needs $OUT.gtf (run assemble first), --bam and --fasta" >&2; return 2; }
  rm -f "$OUT.oneread.gtf" "$OUT.oneread.ranked.gtf"   # a failed step must not leave an earlier assembly's tiers to be read as this one's
  # audit 2026-12-13: the own-pool run (pool BAM, seeding `all`) keeps its floor-1 assembly in its own folder. In PREFIX.oneread.d it
  # wrote over the early floor-1 run of the main assembly (same file names, other settings), which was then made a third time.
  local d1="$OUT.oneread.d${RP_OWNPOOL_FROM:+/pool}"; mkdir -p "$d1"
  # RUSTLE_ONEREAD_GATE (unset = 1, the default since row 1868, user 2026-11-21; 0 = the command before): the floor-1 run also sets
  # RUSTLE_GATE_MIN_READS=1, so a single-read chain the gate's pooling guard marks as bridging two loci (row 1864: full-length reads of
  # long genes) is a candidate too. Row 1866: 65-99% more correct promoted chains at 0.01-0.03 lower precision; the stage runs 5-39% longer
  local gate1=(); [ "${RUSTLE_ONEREAD_GATE:-1}" = 0 ] || gate1=(RUSTLE_GATE_MIN_READS=1)   # value checked at start-up
  local f1set f1have; f1set=$(f1_settings "${RUSTLE_ONEREAD_GATE:-1}" 0); f1have=$(f1_shared "$OUT.multicopy.d" "$f1set")
  # audit 2026-12-13: under the default seeding rule the early floor-1 run of the main assembly (own pool, built by the same
  # command as this pool) is this run's assembly, byte for byte (checked on a human sample with --seed-pool own, the only pool it is taken for): it is waited for and taken
  # instead of being made a second time (28 s of a 48-thread assembly). It is not this subshell's child, hence tail --pid.
  if [ -n "${RP_OWNPOOL_FROM:-}" ] && [ -n "${RP_F1_EARLY_PID:-}" ] && [ "${RUSTLE_F1_SHARE:-1}" != 0 ] \
     && [ "$RUSTLE_SEED_TIES:${RUSTLE_SEED_MIN_MAPQ:-0}:${RUSTLE_SEED_REPICK:-0}" = strict:0:0 ]; then
    while [ ! -e "$OUT.oneread.d/f1.done" ] && kill -0 "$RP_F1_EARLY_PID" 2> /dev/null; do sleep 1; done
    if [ -s "$OUT.oneread.d/f1.gtf" ] && [ "$(cat "$OUT.oneread.d/f1.settings" 2> /dev/null)" = "${RP_F1_EARLY_SET:-}" ]; then
      # f1_shared asks for a file newer than the assembly; a later time would make cand_ready reject the candidates made from it
      [ "$OUT.oneread.d/f1.gtf" -nt "$OUT.gtf" ] || touch "$OUT.oneread.d/f1.gtf"; ln -sf "$(cd "$(dirname "$OUT.oneread.d/f1.gtf")" && pwd)/f1.gtf" "$d1/f1.gtf"; printf '%s\n' "$f1set" > "$d1/f1.settings"
    fi
  fi
  { if [ -n "$(f1_shared "$d1" "$f1set")" ]; then
      echo "[rustle_pipeline] oneread: floor-1 assembly $d1/f1.gtf reused (the one-read loci of assemble made it with the same settings)"
    elif [ -n "$f1have" ]; then
      ln -sf "$(cd "$(dirname "$f1have")" && pwd)/f1.gtf" "$d1/f1.gtf"; printf '%s\n' "$f1set" > "$d1/f1.settings"
      echo "[rustle_pipeline] oneread: floor-1 assembly taken from $f1have (the multi-copy stage made it with the same settings)"
    else
      rm -f "$d1/f1.gtf" "$d1/f1.settings"
      f1_run "$d1/f1" "${gate1[@]}" && printf '%s\n' "$f1set" > "$d1/f1.settings"
    fi; } > "$OUT.oneread.log" 2>&1 \
    || { echo "[rustle_pipeline] oneread failed (see $OUT.oneread.log); $OUT.gtf is unaffected" >&2; return 1; }
  # register 1806: every one-read chain the default lacks, ranked (a ranking, not a filter; never appended to final.gtf)
  # RUSTLE_ONEREAD_MODEL (row 1900, user 2026-11-22): unset = r1899, the 23 features of row 1806 refitted on twenty datasets at the
  # defaults of 2026-11-22; r1806 = the ranking before (fitted 2026-11-18 on seven datasets under collapsed read counts). Row 1899:
  # with each species held out of its fit the refit was NOT adoptable by its bar (at least the old order on 12 of 17 datasets:
  # primates 11 of 13, mouse 1 of 4); adopted by the user against it. It changes the ORDER of the one-read tier only.
  local om="${RUSTLE_ONEREAD_MODEL:-r1899}"   # value checked at start-up
  # speed audit 2026-12-07: the ranking runs beside the admission (both read PREFIX.gtf, the floor-1 assembly and the BAM,
  # neither reads the other's output); a failed admission still stops the stage before any ranked product is written
  # row 2357: `one-read-rank` adds the scores in the order of numpy's matrix product (OpenBLAS, AVX-512 kernel), so near-tied chains
  # keep the script's order; on a CPU without AVX-512 the two may differ in the last bit
  rs_run one-read-rank "$RP_DRIVER_DIR/data/oneread_$om.json" "${RP_REPORT_GTF:-$OUT.gtf}" "$d1/f1.gtf" \
       "$BAM" "$FASTA" "$OUT.oneread.ranked.gtf.tmp" "$THREADS" > "$OUT.oneread.ranked.log" 2>&1 &
  local tier_pid=$!
  rs_run one-read-admit "${RP_REPORT_GTF:-$OUT.gtf}" "$d1/f1.gtf" "$BAM" "$FASTA" "$OUT.oneread.gtf.tmp" "${JOB_THREADS:-$THREADS}" >> "$OUT.oneread.log" 2>&1 \
    || { kill "$tier_pid" 2>/dev/null; wait "$tier_pid" 2>/dev/null; echo "[rustle_pipeline] oneread failed (see $OUT.oneread.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.oneread.gtf.tmp" "$OUT.oneread.ranked.gtf.tmp"; return 1; }
  mv -f "$OUT.oneread.gtf.tmp" "$OUT.oneread.gtf"
  if wait "$tier_pid"; then
    mv -f "$OUT.oneread.ranked.gtf.tmp" "$OUT.oneread.ranked.gtf"; say "oneread: $(tail -1 "$OUT.oneread.ranked.log") -> $OUT.oneread.ranked.gtf"
  else rm -f "$OUT.oneread.ranked.gtf.tmp"; say "oneread: WARNING the ranked tier failed (see $OUT.oneread.ranked.log); $OUT.oneread.gtf is unaffected"; fi
  # the ranked list reads the finished PREFIX.final.gtf: under assemble it is made last in layered_report (audit 2026-12-17)
  [ "$STAGE" != oneread ] || ranked_list
  # register 1808, OPT-IN: RUSTLE_ONEREAD_PARTNERS = colon-separated BAMs of OTHER libraries of the same species. Ranked chains in the
  # best 20% that a partner read also carries -> $OUT.oneread.promoted.gtf (oneread_promoted "1"). A RECALL tier: 0.22-0.30 precision on
  # WTC11, mouse adrenal and chimpanzee testis under the defaults of 2026-11-21 (row 1866), below the default's two-read chains there
  # (0.25-0.31); row 1808's "as precise as the two-read chains" held under the defaults of 2026-11-18 only. It needs a second library.
  rm -f "$OUT.oneread.promoted.gtf"
  if [ -n "${RUSTLE_ONEREAD_PARTNERS:-}" ] && [ -s "$OUT.oneread.ranked.gtf" ]; then
    local IFS=:; local partners=($RUSTLE_ONEREAD_PARTNERS); unset IFS
    if rs_run one-read-promote "$OUT.oneread.ranked.gtf" "$OUT.oneread.gtf" "$OUT.oneread.promoted.gtf.tmp" \
         "${partners[@]}" > "$OUT.oneread.promoted.log" 2>&1; then
      mv -f "$OUT.oneread.promoted.gtf.tmp" "$OUT.oneread.promoted.gtf"; say "oneread: $(tail -1 "$OUT.oneread.promoted.log") -> $OUT.oneread.promoted.gtf"
    else rm -f "$OUT.oneread.promoted.gtf.tmp"; say "oneread: WARNING the promotion failed (see $OUT.oneread.promoted.log)"; fi
  fi
  say "oneread: $(tail -1 "$OUT.oneread.log") -> $OUT.oneread.gtf"
}
# RUSTLE_ONEREAD (unset = 1 since row 2268, 2026-12-09): the strict tier at one-read score >= 0.25 (and the promoted chains, if any) appended to $OUT.final.gtf. Partner libraries alone
# (--partners / RUSTLE_ONEREAD_PARTNERS, user 2026-11-20): only the promoted chains are appended (a recall tier: 0.22-0.30 precision under
# today's defaults, row 1866; row 1808's "as precise as the default's two-read chains" held on 2026-11-18 only); RUSTLE_ONEREAD=0 keeps $OUT.final.gtf free of one-read models whatever else is set.
final_oneread() {
  local on=${RUSTLE_ONEREAD:-1} cut=${RUSTLE_ONEREAD_MIN_SCORE-0.25}   # default on at score 0.25 since row 2268 (user 2026-12-09); MIN_SCORE set empty = no cut
  [ "$on" = 1 ] || { [ "$on" != 0 ] && [ -n "${RUSTLE_ONEREAD_PARTNERS:-}" ]; } || return 0
  if stage_oneread; then
    # RUSTLE_ONEREAD_MIN_SCORE=X (opt-in, register 2250; unset = no cut): with RUSTLE_ONEREAD=1 only the models whose one-read score
    # (PREFIX.oneread.ranked.gtf) is >= X are appended (`rustle one-read-cut` -> $OUT.oneread.cut.gtf)
    if [ "$on" = 1 ] && [ -n "$cut" ]; then
      if [ ! -s "$OUT.oneread.ranked.gtf" ]; then say "assemble: no ranked one-read chain ($OUT.oneread.ranked.gtf); none appended"   # no one-read chain at all (tiny inputs): nothing to cut, not a failure
      elif rs_run one-read-cut "$OUT.oneread.gtf" "$OUT.oneread.ranked.gtf" "$cut" "$OUT.oneread.cut.gtf" > "$OUT.oneread.cut.log" 2>&1; then
        if final_append "$OUT.oneread.cut.gtf"; then say "assemble: $(tail -1 "$OUT.oneread.cut.log"), appended to $OUT.final.gtf"; fi
      else say "assemble: WARNING the one-read score cut failed (see $OUT.oneread.cut.log); $OUT.final.gtf has no one-read models"; fi
    elif [ "$on" = 1 ]; then if final_append "$OUT.oneread.gtf"; then say "assemble: one-read models appended to $OUT.final.gtf"; fi; fi
    if [ -s "$OUT.oneread.promoted.gtf" ]; then if final_append "$OUT.oneread.promoted.gtf"; then say "assemble: promoted one-read models (oneread_promoted \"1\") appended to $OUT.final.gtf"; fi; fi
  else say "assemble: WARNING the one-read step failed; $OUT.final.gtf has no one-read models"; fi
}
# Register 1766 (user 2026-11-16): transcript lines of $OUT.final.gtf get orf_len and ptc attributes (`rustle gtf-ptc`; ptc "1" = the
# longest ORF stops > 50 nt before the last junction). A tag only, nothing is dropped; RUSTLE_PTC=0 = off; a failure leaves the file as it was.
# Row 2570: RUSTLE_NMD=1 (opt-in) = $OUT.final.nmd.tsv, the three-state NMD call of `rustle gtf-nmd` per multi-exon
# transcript of the finished $OUT.final.gtf. A table only; a failure leaves no table and changes nothing else.
final_nmd() {
  [ "${RUSTLE_NMD:-0}" = 1 ] || return 0
  if rs_run gtf-nmd "$OUT.final.gtf" "$FASTA" > "$OUT.final.nmd.tsv.tmp" 2> "$OUT.nmd.log" && [ -s "$OUT.final.nmd.tsv.tmp" ]; then
    mv -f "$OUT.final.nmd.tsv.tmp" "$OUT.final.nmd.tsv"; say "assemble: NMD calls of $(($(wc -l < "$OUT.final.nmd.tsv") - 1)) transcripts in $OUT.final.nmd.tsv"
  else
    rm -f "$OUT.final.nmd.tsv.tmp"; say "assemble: WARNING the NMD table failed (see $OUT.nmd.log)"
  fi
}
final_ptc() {
  [ "${RUSTLE_PTC:-1}" != 0 ] || return 0
  if rs_run gtf-ptc "$OUT.final.gtf" "$FASTA" "$OUT.final.gtf.ptc.tmp" > "$OUT.ptc.log" 2>&1 && [ -s "$OUT.final.gtf.ptc.tmp" ]; then
    mv -f "$OUT.final.gtf.ptc.tmp" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.ptc.log") in $OUT.final.gtf"
  else
    rm -f "$OUT.final.gtf.ptc.tmp"; say "assemble: WARNING the ptc tag failed (see $OUT.ptc.log); $OUT.final.gtf has no ptc attribute"
  fi
}
# --label-repeats FILE / RUSTLE_LABEL_REPEATS: repeat_class and repeat_share on the transcripts of $OUT.final.gtf that lie mostly in repeats. After
# the last step that adds transcripts, in assemble and again in families (a labelled line is left alone). A failure leaves the file as it was.
final_repeats() {
  [ -n "${RUSTLE_LABEL_REPEATS:-}" ] || return 0
  if rs_run gtf-repeats "$OUT.final.gtf" "$RUSTLE_LABEL_REPEATS" "$OUT.final.gtf.rep.tmp" > "$OUT.repeats.log" 2>&1 && [ -s "$OUT.final.gtf.rep.tmp" ]; then
    mv -f "$OUT.final.gtf.rep.tmp" "$OUT.final.gtf"; say "$(tail -1 "$OUT.repeats.log") in $OUT.final.gtf"
  else
    rm -f "$OUT.final.gtf.rep.tmp"; say "WARNING the repeat labels failed (see $OUT.repeats.log); $OUT.final.gtf has no new ones"
  fi
}
# RUSTLE_TIED_FRAGMENTS=1 (OPT-IN, row 2243 amendment 1): $OUT.final.gtf loses the tied fragments: a transcript whose intron chain
# is a contiguous part of a longer one at the same place, when no primary that leads its second place by more than
# RUSTLE_SEED_TIE_GAP ms has exactly its chain and at least 2 such primaries have the longer one (`rustle echo-filter`
# --fragments; list in $OUT.tied_fragments.tsv). Only with --seed-ties strict under --seed-pool own (it needs the full BAM and its
# score table). $OUT.gtf and the families input are never changed; a failure leaves $OUT.final.gtf as it was.
final_tied_fragments() {
  [ "${RUSTLE_TIED_FRAGMENTS:-0}" = 1 ] || return 0
  rm -f "$OUT.tied_fragments.tsv"
  local RP_SEED_TABLE=${RP_SEED_TABLE:-$OUT.molecules.tsv}   # the deferred report runs outside the process that exported it (audit 2026-12-12)
  if [ "$RUSTLE_SEED_TIES" != strict ] || [ ! -s "$RP_SEED_TABLE" ]; then say "assemble: RUSTLE_TIED_FRAGMENTS needs --seed-pool own with --seed-ties strict; skipped"; return 0; fi
  if rs_run tied-fragments "$OUT.final.gtf" "${RP_OWNPOOL_FROM:-$BAM}" "$RP_SEED_TABLE" "$OUT.final.gtf.frag.tmp" \
       --gap "$RUSTLE_SEED_TIE_GAP" --threads "${JOB_THREADS:-$THREADS}" > "$OUT.tied_fragments.log" 2>&1 && [ -s "$OUT.final.gtf.frag.tmp" ]; then
    mv -f "$OUT.final.gtf.frag.tmp.echo.tsv" "$OUT.tied_fragments.tsv"; mv -f "$OUT.final.gtf.frag.tmp" "$OUT.final.gtf"
    say "assemble: $(tail -1 "$OUT.tied_fragments.log" | sed 's/^[a-z_]* ([^)]*): //; s/ -> .*//') taken out of $OUT.final.gtf ($OUT.tied_fragments.tsv)"
  else
    rm -f "$OUT.final.gtf.app.tmp" "$OUT.final.gtf.frag.tmp" "$OUT.final.gtf.frag.tmp.echo.tsv"; say "assemble: WARNING the tied-fragment filter failed (see $OUT.tied_fragments.log); $OUT.final.gtf keeps them"
  fi
}
# RUSTLE_FRAC_RESCUE (register 2244; unset = 1 since 2026-12-09, user: more isoforms at a stated precision cost; 0 = off): the chains
# the isoform-fraction rule dropped are scored with the frozen chain score, and the ones at RUSTLE_FRAC_RESCUE_CUT (0.2 since the mouse / SIRV check of row 2245; 0.1 for a few hours before) or above
# are appended to $OUT.final.gtf (rescued "frac"; `rustle frac-rescue`; list $OUT.frac_rescue.gtf). Chimpanzee / orangutan
# testis / WTC11 r3: +0.5% / +0.5% / +1.4% exact RefSeq chains at -0.001 / -0.000 / -0.009 precision; mouse ES -0.022; SIRV clean. grep -v 'rescued "frac"'
# gives the final GTF of before. Needs the chain score filter on and $OUT.polish_reasons.tsv. One more BAM pass. $OUT.gtf and the
# families input are never changed; a failure leaves $OUT.final.gtf as it was.
frac_wanted() {
  [ "${RUSTLE_FRAC_RESCUE:-1}" = 1 ] && [ "${RUSTLE_CHAINSCORE:-1}" != 0 ] && [ -s "$OUT.polish_reasons.tsv" ] &&
    grep -q $'\tfrac$' "$OUT.polish_reasons.tsv"   # nothing dropped by the fraction rule: no BAM pass
}
final_frac_rescue() {
  rm -f "$OUT.frac_rescue.gtf"
  frac_wanted || { rm -f "$OUT.frac_rescue.pre.gtf"; return 0; }
  if [ -e "$OUT.frac_rescue.pre.gtf" ]; then   # made on the chain score's pass (final_chainscore)
    mv -f "$OUT.frac_rescue.pre.gtf" "$OUT.frac_rescue.gtf"; grep 'fraction-dropped chains kept' "$OUT.chainscore.log" > "$OUT.frac_rescue.log"
    if final_append "$OUT.frac_rescue.gtf"; then say "assemble: $(tail -1 "$OUT.frac_rescue.log"), appended to $OUT.final.gtf ($OUT.frac_rescue.gtf)"; fi; return 0
  fi
  local base="$OUT.gtf"; [ ! -s "$OUT.final.base.gtf" ] || base="$OUT.final.base.gtf"
  if rs_run frac-rescue "$base" "$OUT.polish_reasons.tsv" "$BAM" "$FASTA" "$OUT.final.gtf" "$(chainscore_model)" "$OUT.frac_rescue.gtf" \
       "${JOB_THREADS:-$THREADS}" --cut "${RUSTLE_FRAC_RESCUE_CUT:-0.2}" --trunc5 "${RUSTLE_TRUNC5_RATIO:-0}" > "$OUT.frac_rescue.log" 2>&1; then
    if final_append "$OUT.frac_rescue.gtf"; then say "assemble: $(tail -1 "$OUT.frac_rescue.log"), appended to $OUT.final.gtf ($OUT.frac_rescue.gtf)"; fi
  else
    rm -f "$OUT.frac_rescue.gtf" "$OUT.frac_rescue.gtf.tmp" "$OUT.frac_rescue.gtf.union.tmp"; say "assemble: WARNING the fraction rescue failed (see $OUT.frac_rescue.log); $OUT.final.gtf is without it"
  fi
}
# RUSTLE_END_RESCUE (register 2255; unset = 1 since 2026-12-09, user; 0 = off): chains the sub-chain or retained-intron rule dropped go back into
# $OUT.final.gtf when their own reads end like an isoform of their own (`rustle end-rescue`: rule A, an end >= 20 bp inside an
# intron of the containing chain with >= 5 reads ending together; rule B, >= 8 reads that start and end together; row 2276: any container intron, 8 reads). Tag
# rescued "ends_ism" | "ends_ret"; list $OUT.end_rescue.gtf. Since row 2262 (user, 2026-12-09) rule A skips internally primed ends: a 3' end
# inside the intron with >= 12 A in the next 20 genome nt (RUSTLE_END_RESCUE_PRIMED=1 keeps them = the form of row 2255). One more BAM pass. A failure leaves $OUT.final.gtf as it was.
final_end_rescue() {
  rm -f "$OUT.end_rescue.gtf"
  [ "${RUSTLE_END_RESCUE:-1}" = 1 ] && [ -s "$OUT.polish_reasons.tsv" ] || return 0
  local base="$OUT.gtf"; [ ! -s "$OUT.final.base.gtf" ] || base="$OUT.final.base.gtf"
  local primed=(--fasta "$FASTA"); [ "${RUSTLE_END_RESCUE_PRIMED:-0}" != 1 ] || primed=()
  if rs_run end-rescue "$base" "$OUT.polish_reasons.tsv" "$BAM" "$OUT.final.gtf" "$OUT.end_rescue.gtf" "${JOB_THREADS:-$THREADS}" "${primed[@]}" > "$OUT.end_rescue.log" 2>&1; then
    if final_append "$OUT.end_rescue.gtf"; then say "assemble: $(tail -1 "$OUT.end_rescue.log"), appended to $OUT.final.gtf ($OUT.end_rescue.gtf)"; fi
  else
    rm -f "$OUT.end_rescue.gtf" "$OUT.end_rescue.gtf.tmp"; say "assemble: WARNING the end rescue failed (see $OUT.end_rescue.log); $OUT.final.gtf is without it"
  fi
}
# RUSTLE_LONG_INTRON_RIVAL (DEFAULT 1 since 2026-12-19, user, row 2511; 0 = off): drop the transcripts of $OUT.final.gtf whose intron > 200 kb is a cross-copy jump
# (half its primary reads fit within AS 10 without such an intron). A failure leaves $OUT.final.gtf as it was.
final_long_intron_rival() {
  [ "${RUSTLE_LONG_INTRON_RIVAL:-1}" = 1 ] || return 0
  if rs_run long-intron-rival "$BAM" "$OUT.final.gtf" "$OUT.final.rival.tmp.gtf" "$OUT.long_introns.tsv" 10 "${JOB_THREADS:-$THREADS}" > "$OUT.long_introns.log" 2>&1 \
     && [ -s "$OUT.final.rival.tmp.gtf" ]; then
    mv -f "$OUT.final.rival.tmp.gtf" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.long_introns.log") -> $OUT.final.gtf ($OUT.long_introns.tsv)"
  else rm -f "$OUT.final.rival.tmp.gtf"; say "assemble: WARNING the long-intron rival filter failed (see $OUT.long_introns.log); $OUT.final.gtf keeps them"; fi
}
# RUSTLE_PARTNER_DROP=1 (OPT-IN, row 2635; only with --partners): $OUT.final.gtf loses the spliced transcripts with at most two reads here
# and none in a partner library that has >= 100 reads on one of their introns. A failure leaves $OUT.final.gtf as it was.
final_partner_drop() {
  [ "${RUSTLE_PARTNER_DROP:-0}" = 1 ] && [ -n "${RUSTLE_ONEREAD_PARTNERS:-}" ] || return 0
  local IFS=:; local partners=($RUSTLE_ONEREAD_PARTNERS); unset IFS
  if rs_run partner-drop "$OUT.final.gtf" "$BAM" "$OUT.final.gtf.pd.tmp" "${partners[@]}" > "$OUT.partner_drop.log" 2>&1 && [ -s "$OUT.final.gtf.pd.tmp" ]; then
    mv -f "$OUT.final.gtf.pd.tmp" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.partner_drop.log") from $OUT.final.gtf"
  else rm -f "$OUT.final.gtf.pd.tmp"; say "assemble: WARNING the partner filter failed (see $OUT.partner_drop.log); $OUT.final.gtf keeps them"; fi
}
# RUSTLE_TEMPLATE_SWITCH (DEFAULT 1 since 2026-12-25, user, row 2631; 0 = off): FILE loses the transcripts of one intron with a direct repeat of >= 10 bases at its two
# edges. A failure leaves FILE as it was.
template_switch() {
  [ "${RUSTLE_TEMPLATE_SWITCH:-1}" = 1 ] && [ -s "$1" ] || return 0
  if rs_run template-switch "$1" "$FASTA" "$1.ts.tmp" > "$OUT.template_switch.log" 2>&1; then mv -f "$1.ts.tmp" "$1"; say "assemble: $(tail -1 "$OUT.template_switch.log") from $1"
  else rm -f "$1.ts.tmp"; say "assemble: WARNING the template-switching filter failed (see $OUT.template_switch.log); $1 keeps them"; fi
}
# RUSTLE_MISALIGNED (DEFAULT 1 since 2026-12-29, user, row 2678; 0 = off): $OUT.final.gtf loses the transcripts of one intron when every primary read with exactly that chain has a
# mismatch, insertion or deletion within the 3 bases on one side of it: the aligner opened the intron to fit a read that belongs elsewhere or has
# errors there. A failure leaves $OUT.final.gtf as it was.
final_misaligned() {
  [ "${RUSTLE_MISALIGNED:-1}" = 1 ] || return 0
  local t="$OUT.final.gtf.ma.tmp"
  if rs_run misaligned "$OUT.final.gtf" "${RP_SHORTEXONS_FROM:-$BAM}" "$t" "${JOB_THREADS:-$THREADS}" > "$OUT.misaligned.log" 2>&1 && [ -s "$t" ]; then
    mv -f "$t" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.misaligned.log") from $OUT.final.gtf"
  else rm -f "$t"; say "assemble: WARNING the misalignment filter failed (see $OUT.misaligned.log); $OUT.final.gtf keeps them"; fi
}
# RUSTLE_UNSPANNED (DEFAULT 1 since 2026-12-29, user, row 2686; 0 = off): $OUT.final.gtf loses the unspliced transcripts of 3 kb or more of which no primary unspliced read covers half: spans put together from scattered shorter reads, which no molecule
# shows. A failure leaves $OUT.final.gtf as it was.
final_unspanned() {
  [ "${RUSTLE_UNSPANNED:-1}" = 1 ] || return 0
  local t="$OUT.final.gtf.us.tmp"
  if rs_run unspanned "$OUT.final.gtf" "${RP_SHORTEXONS_FROM:-$BAM}" "$t" "${JOB_THREADS:-$THREADS}" > "$OUT.unspanned.log" 2>&1 && [ -s "$t" ]; then
    mv -f "$t" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.unspanned.log") from $OUT.final.gtf"
  else rm -f "$t"; say "assemble: WARNING the unspanned filter failed (see $OUT.unspanned.log); $OUT.final.gtf keeps them"; fi
}
# RUSTLE_CONTAINED (DEFAULT 1 since 2026-12-29, user, row 2682; 0 = off): $OUT.final.gtf loses the transcripts of fewer than 5 reads whose introns are a run of a longer transcript's and whose cut ends lie inside
# its exons: reads of broken molecules, nothing the longer one does not show. A failure leaves $OUT.final.gtf as it was.
final_contained() {
  [ "${RUSTLE_CONTAINED:-1}" = 1 ] || return 0
  local t="$OUT.final.gtf.co.tmp"
  if rs_run contained "$OUT.final.gtf" "$t" > "$OUT.contained.log" 2>&1 && [ -s "$t" ]; then
    mv -f "$t" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.contained.log") from $OUT.final.gtf"
  else rm -f "$t"; say "assemble: WARNING the containment filter failed (see $OUT.contained.log); $OUT.final.gtf keeps them"; fi
}
# RUSTLE_SEPARATE_LOCI (DEFAULT 1 since 2026-12-29, user, row 2683; 0 = off): $OUT.final.gtf loses the transcripts that cross from one locus into another with under a tenth of the reads of the transcripts on each side, and a gene_id
# whose transcripts then share no exon base falls into one id per piece. Before the amounts, which are per gene_id. A failure leaves $OUT.final.gtf as it was.
final_separate_loci() {
  [ "${RUSTLE_SEPARATE_LOCI:-1}" = 1 ] || return 0
  local t="$OUT.final.gtf.sl.tmp"
  if rs_run separate-loci "$OUT.final.gtf" "$t" > "$OUT.separate_loci.log" 2>&1 && [ -s "$t" ]; then
    mv -f "$t" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.separate_loci.log") in $OUT.final.gtf"
  else rm -f "$t"; say "assemble: WARNING the separate-loci step failed (see $OUT.separate_loci.log); $OUT.final.gtf is as before"; fi
}
# RUSTLE_UNALIGNED_ENDS=1 (OPT-IN, row 2688): $OUT.final.gtf loses the spliced transcripts when three quarters of the primary reads with exactly that chain have 30 or more soft-clipped bases at one end,
# a poly-A tail not counted. Nothing is removed when 0.2 or more of all these reads have such an end (an untrimmed library). A failure leaves $OUT.final.gtf as it was.
final_unaligned_ends() {
  [ "${RUSTLE_UNALIGNED_ENDS:-0}" = 1 ] || return 0
  local t="$OUT.final.gtf.ue.tmp"
  if rs_run unaligned-ends "$OUT.final.gtf" "${RP_SHORTEXONS_FROM:-$BAM}" "$t" "${JOB_THREADS:-$THREADS}" > "$OUT.unaligned_ends.log" 2>&1 && [ -s "$t" ]; then
    mv -f "$t" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.unaligned_ends.log") from $OUT.final.gtf"
  else rm -f "$t"; say "assemble: WARNING the unaligned-ends filter failed (see $OUT.unaligned_ends.log); $OUT.final.gtf keeps them"; fi
}
# RUSTLE_PRIMED_PIECES (DEFAULT 1 since 2026-12-29, user, row 2684; 0 = off): when at least 0.15 of the pieces of longer transcripts that miss the 3' part end before 12+ genomic A's, $OUT.final.gtf loses the pieces that end before A's
# or start inside an exon of the longer one with few reads against it. Any other library is left alone. A failure leaves $OUT.final.gtf as it was.
final_primed_pieces() {
  [ "${RUSTLE_PRIMED_PIECES:-1}" = 1 ] || return 0
  local t="$OUT.final.gtf.pp.tmp"
  if rs_run primed-pieces "$OUT.final.gtf" "$FASTA" "$t" > "$OUT.primed_pieces.log" 2>&1 && [ -s "$t" ]; then
    mv -f "$t" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.primed_pieces.log") from $OUT.final.gtf"
  else rm -f "$t"; say "assemble: WARNING the primed-pieces filter failed (see $OUT.primed_pieces.log); $OUT.final.gtf keeps them"; fi
}
# RUSTLE_FINAL_ENDS=3|5|both (DEFAULT both since 2026-12-15, user, row 2427; opt-in 2026-12-14): the supported-end rule of stage_ends on $OUT.final.gtf, last, so the rescued and
# one-read models get it too. No second 3' models here (no genome passed). A failure leaves $OUT.final.gtf as it was.
final_ends() {
  local which=${RUSTLE_FINAL_ENDS:-both}
  [ "$which" = 0 ] && return 0   # values checked at start-up
  if rs_run end-choice "$OUT.final.gtf" "$BAM" "$OUT.final.ends.tmp.gtf" "$which" "${JOB_THREADS:-$THREADS}" > "$OUT.final.ends.log" 2>&1 && [ -s "$OUT.final.ends.tmp.gtf" ]; then
    mv -f "$OUT.final.ends.tmp.gtf" "$OUT.final.gtf"; say "assemble: $(tail -1 "$OUT.final.ends.log") -> $OUT.final.gtf (RUSTLE_FINAL_ENDS=$which)"
  else rm -f "$OUT.final.ends.tmp.gtf"; say "assemble: WARNING the supported ends of the layered assembly failed (see $OUT.final.ends.log); $OUT.final.gtf keeps its ends"; fi
}
# RUSTLE_NONCANON=dominant (OPT-IN, register 2675): $OUT.final.gtf also holds the read chains with an intron without normal splice sites when that intron
# has at least half of the reads of all introns overlapping it, 5+ reads carry the whole chain, and moving the intron by 2 or 3 bases does not
# make the reads fit normal sites better (`rustle noncanon-dominant`; one BAM pass). Tag noncanonical "dominant"; list $OUT.dominant.gtf.
# $OUT.gtf and the families input are never changed; a failure leaves $OUT.final.gtf as it was.
final_dominant() {
  rm -f "$OUT.dominant.gtf"; [ "${RUSTLE_NONCANON:-}" = dominant ] || return 0
  if [ -n "$FASTA" ] && rs_run noncanon-dominant "$OUT.final.gtf" "${RP_SHORTEXONS_FROM:-$BAM}" "$FASTA" "$OUT.dominant.gtf" "${JOB_THREADS:-$THREADS}" > "$OUT.dominant.log" 2>&1; then
    if final_append "$OUT.dominant.gtf"; then say "assemble: $(tail -1 "$OUT.dominant.log" | sed 's/^[^ ]* //; s/ -> .*//'), appended to $OUT.final.gtf ($OUT.dominant.gtf)"; fi
  else rm -f "$OUT.dominant.gtf.tmp"; say "assemble: WARNING the unusual-intron step failed (see $OUT.dominant.log; it needs --fasta); $OUT.final.gtf is without it"; fi
}
# RUSTLE_NONCANON=u12 (opt-in, register 2449; human-only claim): non-canonical introns with independent evidence. A second
# First `rustle noncanon-regions` lists the loci where anything can be admitted (non-canonical introns of the primaries passing
# the read + U12 parts of the rule, padded 200 kb, merged; register 2455); none = nothing to add, no second assembly. Their reads
# (rustle bam-select: each record once) go to $OUT.noncanon.d/reads.bam, assembled genome-wide (copy_assign's bridge regroup
# takes one region per contig, so --regions cannot stand in) with --assembly-junctions majority (RP_ASM_JUNCTIONS, internal) into
# $OUT.noncanon.d: a direct `assemble` call re-runs its own arguments, other stages (`all`) the floor-1 sub-run's argument list.
# `rustle noncanon-admit` adds its transcripts the strict output lacks whose every non-canonical intron passes the U12 + ORF
# rule (src/bam_tables/noncanon.rs). A failure leaves $OUT.final.gtf as it was.
final_noncanon() {
  case "${RUSTLE_NONCANON:-}" in u12|track) ;; *) return 0 ;; esac   # values checked at start-up; dominant = final_dominant
  [ -n "$FASTA" ] || { say "assemble: WARNING RUSTLE_NONCANON needs --fasta; skipped"; return 0; }
  local d="$OUT.noncanon.d" a=() i reads="${RP_SHORTEXONS_FROM:-$BAM}" thr="${JOB_THREADS:-$THREADS}"
  mkdir -p "$d"; rm -f "$d/x.final.gtf"
  if ! rs_run noncanon-regions "$reads" "$FASTA" "$d/regions.txt" "$thr" > "$OUT.noncanon.log" 2>&1; then
    say "assemble: WARNING the non-canonical step failed (see $OUT.noncanon.log); $OUT.final.gtf keeps strict junctions"; return 0
  fi
  if [ -n "$CONTIG" ]; then  # --contig: the regions of those contigs only
    awk -v l=",$CONTIG," '{ c = $0; sub(/:[0-9]+-[0-9]+$/, "", c); if (index(l, "," c ",")) print }' "$d/regions.txt" > "$d/regions.tmp" && mv -f "$d/regions.tmp" "$d/regions.txt"
  fi
  if [ ! -s "$d/regions.txt" ]; then
    : > "$OUT.noncanon.introns.bed"
    say "assemble: $(tail -1 "$OUT.noncanon.log"): no locus can add a non-canonical intron (RUSTLE_NONCANON=$RUSTLE_NONCANON; empty junction track $OUT.noncanon.introns.bed)"
    return 0
  fi
  if ! { awk -F'[:-]' -v OFS='\t' '{ e = $NF; s = $(NF - 1); c = $0; sub(/:[0-9]+-[0-9]+$/, "", c); print c, s, e }' "$d/regions.txt" > "$d/regions.bed" \
         && rs_run bam-select "$BAM" "$d/reads.bam" --bed "$d/regions.bed" --threads "$thr"; } >> "$OUT.noncanon.log" 2>&1; then
    say "assemble: WARNING the non-canonical step failed (see $OUT.noncanon.log); $OUT.final.gtf keeps strict junctions"; return 0
  fi
  # the child's seed table: this run's genome-wide one cut to the sub-BAM's reads (audit 2026-12-17). A table made from the
  # sub-BAM sees only the alignments inside the regions, so a read's other places, and its ties, were missing. The header names
  # the sub-BAM, where the child looks for its table (no --as-table is passed), so every BAM check holds.
  local ptab; ptab=$(readlink -f "$OUT.molecules.tsv" 2>/dev/null || true)
  rm -f "$d/reads.bam.as_table.tsv" "$d/reads.bam.as_table.tsv.asbin"
  if [ -s "$ptab" ]; then
    { printf '#as_table\tbam=%s\tbam_bytes=%s\tsubset_of=%s\n' "$(readlink -f "$d/reads.bam")" "$(stat -Lc %s "$d/reads.bam")" "$ptab"
      rs_run bam-fastq "$d/reads.bam" --threads "$thr" --record-names | awk -F'\t' 'NR == FNR { k[$1] = 1; next } !/^#/ && ($1 in k)' - "$ptab"; } > "$d/reads.bam.as_table.tsv.tmp" \
      && mv -f "$d/reads.bam.as_table.tsv.tmp" "$d/reads.bam.as_table.tsv" \
      || { rm -f "$d/reads.bam.as_table.tsv.tmp"; say "assemble: WARNING the non-canonical step failed (its seed table, see $OUT.noncanon.log); $OUT.final.gtf keeps strict junctions"; return 0; }
  fi
  if [ "$STAGE" = assemble ]; then
    for ((i = 0; i < ${#ORIG_ARGS[@]}; i++)); do
      case "${ORIG_ARGS[i]}" in
        --out) a+=(--out "$d/x"); i=$((i + 1)) ;;
        --bam) a+=(--bam "$d/reads.bam"); i=$((i + 1)) ;;
        --as-table) i=$((i + 1)) ;;   # the child reads $d/reads.bam.as_table.tsv (above)
        *) a+=("${ORIG_ARGS[i]}") ;;
      esac
    done
  else
    a=(--bam "$d/reads.bam" --fasta "$FASTA" --out "$d/x" $(child_threads) ${BIN:+--bin "$BIN"} ${CONTIG:+--contig "$CONTIG"})
  fi
  if RUSTLE_NONCANON= RUSTLE_FAMILY_MEMBERS=0 RUSTLE_RELATIVE_RESCUE=0 RUSTLE_FAMILY_PRIMED_DROP=0 RP_LAYERS_BG=0 RP_ASM_JUNCTIONS=majority RP_NO_PREFLIGHT=1 RUSTLE_SEED_POOL="$SEED_POOL" RUSTLE_SEED_AS_RATIO="$SEED_RATIO" \
       bash "$0" assemble "${a[@]}" >> "$OUT.noncanon.log" 2>&1 && [ -s "$d/x.final.gtf" ] \
     && rs_run noncanon-admit "$OUT.final.gtf" "$d/x.final.gtf" "$reads" "$FASTA" "$OUT.final.noncanon.tmp.gtf" "$thr" >> "$OUT.noncanon.log" 2>&1 \
     && [ -s "$OUT.final.noncanon.tmp.gtf" ]; then
    mv -f "$OUT.final.noncanon.tmp.gtf.introns.bed" "$OUT.noncanon.introns.bed"
    if [ "$RUSTLE_NONCANON" = u12 ]; then mv -f "$OUT.final.noncanon.tmp.gtf" "$OUT.final.gtf"; else rm -f "$OUT.final.noncanon.tmp.gtf"; fi
    say "assemble: $(grep -h '^\[noncanon-regions\]' "$OUT.noncanon.log" | tail -1 | cut -d' ' -f2-); $(tail -1 "$OUT.noncanon.log") (RUSTLE_NONCANON=$RUSTLE_NONCANON; junction track $OUT.noncanon.introns.bed)"
  else rm -f "$OUT.final.noncanon.tmp.gtf" "$OUT.final.noncanon.tmp.gtf.introns.bed"; say "assemble: WARNING the non-canonical step failed (see $OUT.noncanon.log); $OUT.final.gtf keeps strict junctions"; fi
  rm -f "$d"/reads.bam*   # the sub-BAM (+ index, its as_table) is read by nothing after noncanon-admit
}
ranked_list() {
  local d1="$OUT.oneread.d${RP_OWNPOOL_FROM:+/pool}"
  # $OUT.ranked.gtf (rows 1880 / 1884, user 2026-11-22; RUSTLE_RANKED_LIST=0 = off): ONE ranked list of the assembly, tier 1 = the
  # transcripts of $OUT.final.gtf by reads, tier 2 = the ranked one-read chains it lacks by oneread_score (`rustle ranked-list`:
  # list_tier, list_rank, list_sensitive = tier 1 + the best 10% of tier 2). No transcript changes. Cut at another assembler's
  # output size the list held at least its annotated chains on 65 of 67 comparisons (20 datasets, row 1880); tier 2 is a recall tier.
  rm -f "$OUT.ranked.gtf"
  if [ "${RUSTLE_RANKED_LIST:-1}" = 1 ] && [ -s "$OUT.oneread.ranked.gtf" ] && [ ! "$OUT.oneread.ranked.gtf" -ot "$OUT.gtf" ] && [ -s "$OUT.final.gtf" ]; then
    # RUSTLE_RANKED_TAIL=1 (OPT-IN, row 1884, user 2026-11-22; unset = tables, below): a third tier at the end of the list = the multi-exon chains
    # of one more assembly with a one-read floor and the dropping rules off (isoform fraction, sub-chain collapse, retained-intron,
    # spliced share) that neither earlier tier holds, by reads. It costs that assembly; on HG002 / A119b it is about a million
    # chains at 1.4-1.8% annotated, and it is what puts the list ahead of FLAIR on HG002. Never part of any other product.
    local tail=() fb; fb=$(f1_bam)
    case "${RUSTLE_RANKED_TAIL:-tables}" in 0) ;;
      1) if env ${fb:+"RP_SHORTEXONS_FROM=$BAM"} RUSTLE_SHORTEXONS_KEEP=0 RUSTLE_MIN_CHAIN_READS=1 RUSTLE_GATE_MIN_READS=1 RUSTLE_POLISH_ISOFORM_FRACTION=0 RUSTLE_POLISH_ISM_RATIO=0 RUSTLE_POLISH_RETAINED_RATIO=0 RUSTLE_POLISH_SPLICED_SHARE=0 \
              RUSTLE_ASSEMBLY_LAYERS=off RUSTLE_ONEREAD=0 RUSTLE_SEED_POOL="$SEED_POOL" RUSTLE_SEED_AS_RATIO="$SEED_RATIO" bash "$0" assemble --bam "${fb:-$BAM}" --fasta "$FASTA" \
              --out "$d1/tail" $(child_threads) ${BIN:+--bin "$BIN"} ${CONTIG:+--contig "$CONTIG"} ${AS_TABLE:+--as-table "$AS_TABLE"} > "$OUT.ranked.tail.log" 2>&1 \
            && [ -s "$d1/tail.gtf" ]; then tail=(--tail "$d1/tail.gtf")
         else say "oneread: WARNING the relaxed assembly for the third tier failed (see $OUT.ranked.tail.log); the list has two tiers"; fi ;;
      # RUSTLE_RANKED_TAIL=tables (THE DEFAULT since 2026-12-04, user, rows 2126 / 2129; 0 = two tiers, the list before): the third tier WITHOUT that assembly, read from the tables of
      # dropped transcripts the assembler already wrote (the default run's $OUT.polish_reasons.tsv, then the floor-1 run's);
      # each chain carries dropped_by "RULE". Not the chain set of value 1: 0.95-0.97 of it on two gorilla samples (row 2126).
      tables) local t0="$OUT.polish_reasons.tsv" t1; t1="$(readlink -f "$d1/f1.gtf")"; t1="${t1%.gtf}.polish_reasons.tsv"
         if [ -s "$t0" ]; then tail=(--tail-tables "$t0$([ ! -s "$t1" ] || echo ",$t1")")
           [ -s "$t1" ] || say "oneread: WARNING no table of the floor-1 run ($t1); the third tier holds the default run's dropped chains only"
         else say "oneread: WARNING no $t0 (RUSTLE_POLISH_REASONS=0 or an older binary); the list has two tiers"; fi ;;
      *) ;; esac   # checked at start-up
    if rs_run ranked-list "$OUT.final.gtf" "$OUT.oneread.ranked.gtf" "$OUT.ranked.gtf.tmp" "${tail[@]}" > "$OUT.ranked.log" 2>&1; then
      mv -f "$OUT.ranked.gtf.tmp" "$OUT.ranked.gtf"; say "oneread: $(tail -1 "$OUT.ranked.log") -> $OUT.ranked.gtf"
    else rm -f "$OUT.ranked.gtf.tmp"; say "oneread: WARNING the ranked list failed (see $OUT.ranked.log); the other products are unaffected"; fi
    rm -f "$d1"/tail.*   # the relaxed assembly is read once
  fi
  [ "$d1" = "$OUT.oneread.d" ] || rm -rf "$d1"   # the own-pool folder, read by the list (tier 3) first
}
# Row 2499 (2026-12-19, user): cov / TPM recomputed on every transcript of $OUT.final.gtf from its reads, last (`rustle gtf-tpm`):
# the rescues, the one-read tier and the guide add models without them, and the filters after copy_assign's TPM drop models, so
# before this the values did not sum to 1e6 and 4 % (de novo) / 18 % (guided) of the models had none. A failure leaves the file as it was.
# RUSTLE_GTF_COUNTS (row 2607; 1 = the default from 2026-12-22 to 2026-12-25; 0 = from `reads`, as before): the amounts come from the BAM, every primary read
# shared among the transcripts it fits (the counts of `rustle sample-counts`), and are also written as `count`. `reads` keeps the
# reads that carry the whole chain, which the filters use: it leaves shortened reads out and has a tied read at every place it seeds.
# RUSTLE_GTF_COUNTS=2 (DEFAULT since 2026-12-25, user, row 2623): a read that has a transcript's introns and only runs past its end counts for it too, and
# PREFIX.final.genes.tsv / PREFIX.guided.genes.tsv hold amounts per gene that also take the reads sharing half of their introns.
# RUSTLE_GTF_SHARE_TIES (row 2668): a read tied on ms counts in equal parts at its places instead of at its primary.
gtf_tpm() {
  local how=(); [ "${RUSTLE_GTF_COUNTS:-2}" = 0 ] || how=(--bam "$BAM" --threads "${JOB_THREADS:-$THREADS}")
  [ ${#how[@]} = 0 ] || [ "${RUSTLE_GTF_SHARE_TIES:-1}" = 0 ] || how+=(--share-ties)
  rm -f "${1%.gtf}.genes.tsv"; [ "${RUSTLE_GTF_COUNTS:-2}" != 2 ] || how+=(--genes "${1%.gtf}.genes.tsv")
  if [ ${#how[@]} != 0 ] && ! { rs_run gtf-tpm "$1" "$1.tpm.tmp" "${how[@]}" > "$1.tpm.log" 2>&1 && [ -s "$1.tpm.tmp" ]; }; then
    say "WARNING counting the reads of $BAM on $1 failed (see $1.count.log); its TPM comes from the whole-chain reads alone"; mv -f "$1.tpm.log" "$1.count.log"; how=(); rm -f "$1.tpm.tmp"
  fi
  if [ ${#how[@]} != 0 ] || { rs_run gtf-tpm "$1" "$1.tpm.tmp" > "$1.tpm.log" 2>&1 && [ -s "$1.tpm.tmp" ]; }; then mv -f "$1.tpm.tmp" "$1"; say "$(tail -1 "$1.tpm.log")"
  else rm -f "$1.tpm.tmp"; say "WARNING the TPM recount of $1 failed (see $1.tpm.log); its TPM values are the assembler's"; fi
}
# RUSTLE_FAMILY_MEMBERS=1 (OPT-IN since 2026-12-28, user, row 2605): candidate members of gene families (reads, a similar locus elsewhere, no transcript), appended to $OUT.final.gtf. Runs after the
# ranked list because it picks from it (which therefore keeps these chains in tiers 2 and 3). A failure leaves $OUT.final.gtf as it was.
family_flags() { echo "--min-exons ${RUSTLE_FAMILY_MIN_EXONS:-3}"; [ "${RUSTLE_FAMILY_FRAGMENTS:-0}" != 1 ] || echo --keep-fragments; }
final_family_members() {
  rm -f "$OUT".{family_members,family_members.primed,relative_rescue}.gtf; [ "${RUSTLE_FAMILY_MEMBERS:-0}" = 1 ] || return 0
  if [ -s "$OUT.ranked.gtf" ] && rs_run family-members "$OUT.final.gtf" "$OUT.ranked.gtf" "$BAM" "$FASTA" "$OUT.family_members.gtf" "${JOB_THREADS:-$THREADS}" $(family_flags) > "$OUT.family_members.log" 2>&1; then
    template_switch "$OUT.family_members.gtf"
    if final_append "$OUT.family_members.gtf"; then say "assemble: $(tail -1 "$OUT.family_members.log"), appended to $OUT.final.gtf ($OUT.family_members.gtf)"; fi; [ ! -s "$OUT.family_members.gtf" ] || gtf_tpm "$OUT.final.gtf"
  else rm -f "$OUT.family_members.gtf"; say "assemble: WARNING the family member step failed (see $OUT.family_members.log); $OUT.final.gtf is without it"; fi
}
# RUSTLE_FAMILY_MEMBERS=dna (OPT-IN, row 2642): family-wise assembly inside the called families, from stage_families once $OUT.fam.copies.* is final.
# Left-out transcripts with a DNA-similar locus go through the families stage among the loci of $FAM_GTF (a side run, $OUT.fw.*); one that shares a
# family with another locus is appended to $OUT.final.gtf and to the copy table. A failure leaves both as they were.
# shortcut: the side run compares the known loci a second time; one all-against-all for both groupings if the wall matters
family_wise() {
  [ "${RUSTLE_FAMILY_MEMBERS:-0}" = dna ] || return 0
  local f=$OUT.final.gtf w=$OUT.fw e log=$OUT.family_members.log pr=$OUT.family_members.primed.gtf primed=()
  { [ -s "$f" ] && [ -s "$OUT.ranked.gtf" ] && [ -s "${BAM:-}" ]; } || { say "families: WARNING family-wise assembly needs $f, $OUT.ranked.gtf and --bam; skipped"; return 0; }
  rm -rf "$OUT".{family_members,family_members.primed,relative_rescue}.gtf "$w".*
  [ "${RUSTLE_FAMILY_PRIMED_DROP:-0}" != 1 ] || primed=(--primed "$FASTA" "$w.primed.gtf")
  if grep -qE 'rescued "(family|relative)"' "$f"; then   # families ran before on this assembly: without what that run added
    LC_ALL=C awk -F'\t' '{ t = match($9, /transcript_id "[^"]+"/) ? substr($9, RSTART, RLENGTH) : "" } NR == FNR { if ($3 == "transcript" && $9 ~ /rescued "(family|relative)"/) d[t] = 1; next } !(t in d)' "$f" "$f" > "$w.final.gtf" && mv -f "$w.final.gtf" "$f"
  fi
  if rs_run family-members "$f" "$OUT.ranked.gtf" "$BAM" "$FASTA" "$w.cand.gtf" "${JOB_THREADS:-$THREADS}" --dna $(family_flags) > "$log" 2>&1; then
    template_switch "$w.cand.gtf"
    if [ ! -s "$w.cand.gtf" ]; then say "families: family-wise assembly: no left-out transcript has a DNA-similar locus"
    elif cat "$FAM_GTF" "$w.cand.gtf" > "$w.families.gtf" \
      && ( unset RUSTLE_FAMILY_EXTRA_PAF; RUSTLE_FAMILY_MEMBERS=0; RUSTLE_SDCORE=0; RUSTLE_COPY_LABEL=0; RUSTLE_UNSPLICED_MEMBERS=0; FAM_GTF=$w.families.gtf; OUT=$w; stage_families ) > "$w.log" 2>&1 \
      && rs_run family-wise "$w.cand.gtf" "$OUT.fam.copies" "$w.fam.copies" "$w.table" "$w.added.gtf" ${primed[@]+"${primed[@]}"} >> "$log" 2>&1 \
      && rs_run copy-table-check "$w.table" >> "$log" 2>&1; then
      if [ ! -s "$w.added.gtf" ] && [ ! -s "$w.primed.gtf" ]; then say "families: $(tail -1 "$log")"
      elif final_append "$w.added.gtf"; then
        for e in tsv fa regions; do mv -f "$w.table.$e" "$OUT.fam.copies.$e"; done; mv -f "$w.added.gtf" "$OUT.family_members.gtf"; [ ! -s "$w.primed.gtf" ] || { mv -f "$w.primed.gtf" "$pr"; say "families: $(grep "^internal priming" "$log") ($pr)"; }
        say "families: $(tail -1 "$log") ($OUT.family_members.gtf, appended to $f)"
      fi
    else cat "$w.log" >> "$log" 2>/dev/null || true; say "families: WARNING family-wise assembly failed (see $log); $f and the family tables are without it"; fi
  else say "families: WARNING family-wise assembly failed (see $log); $f and the family tables are without it"; fi
  [ "${RUSTLE_KEEP_INTERMEDIATES:-0}" = 1 ] || rm -rf "$w".*
  if [ "${RUSTLE_RELATIVE_RESCUE:-0}" = 1 ]; then
    local g=$OUT.relative_rescue.gtf l=$OUT.relative_rescue.log
    # a primed pile left out above is not proposed again: its place counts as taken
    [ ! -s "$pr" ] || cat "$f" "$pr" > "$g.in"
    if rs_run family-members "$([ -s "$g.in" ] && echo "$g.in" || echo "$f")" "$OUT.ranked.gtf" "$BAM" "$FASTA" "$g" "${JOB_THREADS:-$THREADS}" $(family_flags) > "$l" 2>&1 && sed -i 's/rescued "family"/rescued "relative"/' "$g"; then
      template_switch "$g"; if final_append "$g"; then say "families: relative rescue: $(tail -1 "$l" | sed 's/candidate members //'), appended to $f ($g)"; fi
    else rm -f "$g"; say "families: WARNING the relative rescue failed (see $l); $f is without it"; fi
    rm -f "$g.in"
  fi
  gtf_tpm "$f"
  final_repeats
}
# final_append FILE: $OUT.final.gtf with FILE behind it, whole or not at all (a full disk used to leave half a line and "appended")
final_append() {
  cat "$OUT.final.gtf" "$1" > "$OUT.final.gtf.app.tmp" && mv -f "$OUT.final.gtf.app.tmp" "$OUT.final.gtf" && return 0
  rm -f "$OUT.final.gtf.app.tmp"; say "assemble: WARNING $1 was not appended to $OUT.final.gtf"; return 1
}
layered_report() {
  if [ -s "$OUT.final.gtf" ]; then
    say "assemble: $(awk -F'\t' '$3=="transcript"' "$OUT.final.gtf" | wc -l) transcripts in the layered assembly $OUT.final.gtf (log $OUT.final.log)"
    final_chainscore
    final_tied_fragments
    final_frac_rescue
    final_end_rescue
    final_oneread
    final_dominant   # before the ends and amounts, which it needs too
    final_ptc
    final_ends
    final_noncanon
    final_long_intron_rival
    final_partner_drop
    template_switch "$OUT.final.gtf"
    final_misaligned
    final_unspanned
    final_contained
    final_separate_loci
    final_primed_pieces
    final_unaligned_ends
    gtf_tpm "$OUT.final.gtf"
    final_nmd
    ranked_list   # tier 1 = this final.gtf, after the ends, ptc and non-canonical steps
    final_family_members
    final_repeats
  else
    say "assemble: WARNING the layered assembly failed (see $OUT.final.log); $OUT.gtf and the families input are unaffected"
  fi
}
# guided: --guide GTF (register 1622, rule G1d; opt-in), a second product beside the de novo assembly. $OUT.gtf and every later
# stage stay de novo; $OUT.guided.gtf = de novo models the guide does not explain away + guide transcripts with a full-chain
# read. Its own stage (audit round 46): `all` calls it whenever the product is missing or older than its inputs, so a resumed
# run that skips assemble still writes it.
# multicopy: OPT-IN, named only (registers 1858-1867; never part of `all`). The multi-copy mode's second half; the first half is
# `assemble --seed-pool good`. Copies of a family whose reads each carry a different intron chain get no transcript at the 2-read
# floor (row 1865: PLA2G4B, 22 reads, 22 chains). This stage (1) assembles again at a 1-read floor ($OUT.multicopy.d/f1.gtf;
# RUSTLE_MULTICOPY_F1=FILE reuses a floor-1 GTF of the SAME bam and seeding pool, e.g. PREFIX.oneread.d/f1.gtf), (2) takes its
# spliced transcripts at places $OUT.gtf leaves empty on that strand, (3) runs the families stage on $OUT.gtf + those candidates
# ($OUT.multicopy.d/u.*) and (4) keeps the candidates whose locus is a copy of a family of >= 2 loci. Genome-wide the candidates
# are 3 to 7 times less often annotated than the rest (row 1867), hence the confinement. $OUT.gtf and every other product are
# untouched; a seeding pool other than `good` is allowed and said.
stage_multicopy() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] multicopy needs $OUT.gtf (run assemble --seed-pool good first), --bam and --fasta" >&2; exit 2; }
  local d="$OUT.multicopy.d" f1; mkdir -p "$d"; f1="$d/f1.gtf"
  # RUSTLE_MULTICOPY_MONO=1 (opt-in, row 1919): single-exon models are rescued the same way. The floor-1 run is made without the
  # single-exon support floor (RUSTLE_POLISH_MONO_QUANTILE=0; the overlap and internal-priming rules stay), its single-exon
  # transcripts at places the assembly leaves empty are candidates, and one is kept only as a copy of a family of >= 2 loci
  # (tagged multicopy_rescue "mono"): relatedness to another assembled locus replaces the read-count floor.
  local monoenv=() monoarg=(); case "${RUSTLE_MULTICOPY_MONO:-0}" in 0) ;; 1) monoenv=(RUSTLE_POLISH_MONO_QUANTILE=0); monoarg=(--mono) ;;
    *) echo "[rustle_pipeline] RUSTLE_MULTICOPY_MONO must be 0 or 1 (got '$RUSTLE_MULTICOPY_MONO')" >&2; exit 2 ;; esac
  [ "$SEED_POOL" = good ] || say "multicopy: seeding pool is $SEED_POOL, not good: the floor-1 run will not see near-tie secondaries"
  if [ -n "${RUSTLE_MULTICOPY_F1:-}" ]; then
    [ -s "$RUSTLE_MULTICOPY_F1" ] || { echo "[rustle_pipeline] RUSTLE_MULTICOPY_F1=$RUSTLE_MULTICOPY_F1: no such non-empty file" >&2; exit 2; }
    f1=$RUSTLE_MULTICOPY_F1; say "multicopy: floor-1 assembly taken from $f1"
  else
    # the floor-1 run of stage oneread, with its pooling-guard bypass (RUSTLE_GATE_MIN_READS=1, row 1866). Rows 1865 / 1867 / 1869
    # judged the mode WITHOUT the bypass; row 1937 judged it with: same units and labels on planted reads, more annotated copies at
    # equal junction precision on OR6737 and KB3781, 3-4 x the rescued loci (all labelled).
    # Since 2026-11-24 (user, register 1937) RUSTLE_MULTICOPY_GATE is 1 when unset: the run is then the one-read stage's, and one
    # of the two is reused (f1_shared above). 0 = the run without the bypass, as rows 1865-1869 judged the mode.
    local gate1=(); case "${RUSTLE_MULTICOPY_GATE:-1}" in 0) ;; 1) gate1=(RUSTLE_GATE_MIN_READS=1) ;;
      *) echo "[rustle_pipeline] RUSTLE_MULTICOPY_GATE must be 0 or 1 (got '$RUSTLE_MULTICOPY_GATE')" >&2; exit 2 ;; esac
    local f1set f1have; f1set=$(f1_settings "${RUSTLE_MULTICOPY_GATE:-1}" "${RUSTLE_MULTICOPY_MONO:-0}"); f1have=$(f1_shared "$OUT.oneread.d" "$f1set")
    # (register 1935: giving this run only the alignments at empty places is NOT equivalent, 63% extra candidates; not offered)
    if [ -n "$f1have" ]; then
      f1=$f1have; : > "$OUT.multicopy.log"; say "multicopy: floor-1 assembly taken from $f1 (the one-read stage made it with the same settings)"
    else
      rm -f "$d/f1.gtf" "$d/f1.settings"
      f1_run "$d/f1" "${gate1[@]}" "${monoenv[@]}" > "$OUT.multicopy.log" 2>&1 \
        || { echo "[rustle_pipeline] multicopy: the floor-1 assembly failed (see $OUT.multicopy.log); $OUT.gtf is unaffected" >&2; exit 1; }
      printf '%s\n' "$f1set" > "$d/f1.settings"
    fi
  fi
  local oc="$OUT.oneread.d/oneloci.cand.gtf"   # the same command already ran for the one-read loci side file: its (finished) output is taken
  if [ "${#monoarg[@]}" = 0 ] && [ "$f1" = "$OUT.oneread.d/f1.gtf" ] && cand_ready; then
    ln -f "$oc" "$d/cand.gtf" 2>/dev/null || cp -f "$oc" "$d/cand.gtf"; cat "$oc.log" >> "$OUT.multicopy.log"
  else rs_run multicopy-candidates "$OUT.gtf" "$f1" "$d/cand.gtf" "${monoarg[@]}" >> "$OUT.multicopy.log" 2>&1; fi \
    || { echo "[rustle_pipeline] multicopy: candidates failed (see $OUT.multicopy.log)" >&2; exit 1; }
  say "multicopy: $(tail -1 "$OUT.multicopy.log")"
  # RUSTLE_ONE_READ_LOCI=1 (opt-in, row 1987): one read is enough to seed a LOCUS. PREFIX.oneloci.gtf = PREFIX.gtf + the candidates
  # one primary read carries and no other alignment of that read rivals (`rustle one-read-loci`). A failure leaves the rest.
  case "${RUSTLE_ONE_READ_LOCI:-0}" in 0) ;; 1|supported)   # supported = only the loci whose every intron is in another read too
      ( table="${AS_TABLE:-}"; tbam="$BAM"; seed_score_table >> "$OUT.multicopy.log" 2>&1
        rs_run one-read-loci "$OUT.gtf" "$d/cand.gtf" "$BAM" "$table" "$OUT.oneloci.gtf" "$THREADS" $([ "$RUSTLE_ONE_READ_LOCI" = supported ] && echo supported) >> "$OUT.multicopy.log" 2>&1 ) \
        && say "multicopy: $(tail -1 "$OUT.multicopy.log") -> $OUT.oneloci.gtf" \
        || echo "[rustle_pipeline] WARNING: multicopy: the one-read loci failed (see $OUT.multicopy.log); every other product is unaffected" >&2 ;;
    *) echo "[rustle_pipeline] RUSTLE_ONE_READ_LOCI must be 0, 1 or supported (got '$RUSTLE_ONE_READ_LOCI')" >&2; exit 2 ;; esac
  rm -rf "$d"/u.fam.* "$d/u.families.gtf"   # -r: u.fam.unspliced.d is a directory
  # speed audit 2026-12-07: one input GTF, not two (u.gtf was only grepped when the families GTF is another file); the side
  # run writes no unspliced-member tables (nothing reads them) and its loci FASTA goes once the copy table is there
  local ufam="$d/u.gtf"; rm -f "$d/u.gtf"
  if [ "$FAM_GTF" != "$OUT.gtf" ]; then cat "$FAM_GTF" "$d/cand.gtf" > "$d/u.families.gtf"; ufam="$d/u.families.gtf"; else cat "$OUT.gtf" "$d/cand.gtf" > "$d/u.gtf"; fi
  sdscan_bed   # RUSTLE_SEDEF_BED=sdscan resolved under the real prefix's cache, not a cold one under $d/u
  # RUSTLE_FAMILY_EXTRA_PAF names the main run's loci, not this side run's
  families_side "$ufam" "$d/u" >> "$OUT.multicopy.log" 2>&1
  [ -s "$d/u.fam.copies.tsv" ] || { echo "[rustle_pipeline] multicopy: the families run on the candidates failed (see $OUT.multicopy.log); $OUT.gtf is unaffected" >&2
    ! grep -q 'signal: 9' "$d/u.families.log" 2>/dev/null || echo "[rustle_pipeline] multicopy: minimap2 was killed, most likely for memory ($(( JOB_MEM_KB / 1048576 )) GB here): run \`copies\` again on a node with more; until then $OUT.copies.gtf is missing" >&2
    exit 1; }
  rs_run multicopy-select "$OUT.gtf" "$d/cand.gtf" "$d/u.fam.copies.tsv" "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.tsv.tmp" >> "$OUT.multicopy.log" 2>&1 \
    || { echo "[rustle_pipeline] multicopy: select failed (see $OUT.multicopy.log)" >&2; rm -f "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.tsv.tmp"; exit 1; }
  mv -f "$OUT.multicopy.tsv.tmp" "$OUT.multicopy.tsv"
  rm -rf "$d"/u.fam.* "$d/u.families.gtf" "$d/u.gtf" "$d/cand.gtf"   # the side run's working files (88 MB on mouse testis): read by `select` above, by nothing after it
  # an unchanged product keeps its file (and time): the tie table and the sequence cache of stage copies are keyed on it, and a
  # rerun that rewrote identical bytes made both be rebuilt (found by a real second run, 2026-11-25)
  if cmp -s "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.gtf"; then rm -f "$OUT.multicopy.gtf.tmp"; else mv -f "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.gtf"; fi
  say "multicopy: $(tail -1 "$OUT.multicopy.log") -> $OUT.multicopy.gtf"
  # speed 2026-12-18: beside families (multicopy_bg), the tie table of stage copies is made here from the same three inputs;
  # copies reads it when its signature (paths, sizes, times) still matches, and makes it otherwise. A failure costs nothing.
  if [ "${RP_MC_TIES:-0}" = 1 ]; then
    local tt=$OUT.molecules.tsv; [ -s "$tt" ] || tt=$BAM.as_table.tsv
    [ ! -s "$tt" ] || rs_run tie-table "$OUT.multicopy.gtf" "$BAM" "$tt" "$OUT.copies.ties.tsv.gz" --threads "$JOB_THREADS" >> "$OUT.multicopy.log" 2>&1 \
      || rm -f "$OUT.copies.ties.tsv.gz" "$OUT.copies.ties.tsv.gz.placed.tsv"
  fi
  # Counts that do not multiply over indistinguishable copies (row 1871; RUSTLE_MULTICOPY_EQ=0 skips it). A secondary puts one
  # molecule on every near-identical copy, so `reads` is the same molecules at each (three identical TSPY10 copies: 72, 72, 72).
  # `rustle eq-classes` on the mode's GTF (ties on minimap2's ms, exact band) -> $OUT.multicopy.eq.loci.tsv / .classes.tsv; the
  # transcript lines of $OUT.multicopy.gtf get reads_placed / reads_em / reads_max / tie_group / reads_tieadj, and
  # $OUT.multicopy.groups.tsv lists the tie groups with the copies the scores allow (min_expressed .. max_expressed).
  [ "${RUSTLE_MULTICOPY_EQ:-1}" != 0 ] || return 0
  local tab=$OUT.molecules.tsv bed=${RUSTLE_EXCLUDE_BED-$FASTA.exclude.bed}; [ -s "$tab" ] || tab=$BAM.as_table.tsv
  [ -s "$tab" ] || { say "multicopy: no score table ($OUT.molecules.tsv or $BAM.as_table.tsv): tie-adjusted counts skipped"; return 0; }
  local excl=(); [ ! -s "$bed" ] || excl=(--exclude "$bed")
  { rs_run eq-classes "$OUT.multicopy.gtf" "$BAM" "$tab" "$OUT.multicopy.eq.tmp" --window "${RUSTLE_EQ_WINDOW:-10}" --threads "$JOB_THREADS" "${excl[@]}" \
      && rs_run multicopy-annotate "$OUT.multicopy.gtf" "$OUT.multicopy.eq.tmp.loci.tsv" "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.groups.tsv.tmp"; } >> "$OUT.multicopy.log" 2>&1 \
    || { echo "[rustle_pipeline] multicopy: tie-adjusted counts failed (see $OUT.multicopy.log); $OUT.multicopy.gtf is kept without them" >&2; rm -f "$OUT.multicopy.eq.tmp".* "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.groups.tsv.tmp"; exit 1; }
  mv -f "$OUT.multicopy.eq.tmp.loci.tsv" "$OUT.multicopy.eq.loci.tsv"; mv -f "$OUT.multicopy.eq.tmp.classes.tsv" "$OUT.multicopy.eq.classes.tsv"
  mv -f "$OUT.multicopy.groups.tsv.tmp" "$OUT.multicopy.groups.tsv"; mv -f "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.gtf"
  say "multicopy: $(tail -1 "$OUT.multicopy.log") -> $OUT.multicopy.groups.tsv"
}

# siblings: OPT-IN, named only (register 1628; never part of `all`). $OUT.sibling.gtf = $OUT.gtf + the chains a family sibling's
# model projects onto a member that exactly one primary alignment carries, from a read with no rival placement (AS table).
# Quality bar passed on three samples (correct share above the 2-read chains), yield bar failed (12-20 correct chains a
# sample): the user ported it as opt-in 2026-11-11. $OUT.gtf and every other product are untouched. Commands
# (`rustle project-models`; the chain choice is `rustle sibling-chains`).
stage_siblings() {
  local f; for f in gtf fam.copies.tsv molecules.tsv; do
    [ -s "$OUT.$f" ] || { echo "[rustle_pipeline] siblings needs $OUT.$f (run assemble and families first)" >&2; exit 2; }
  done
  { rs_run project-models "$OUT.gtf" "$OUT.fam.copies.tsv" "$FASTA" "$BAM" "$OUT.sibling.d" --threads "$THREADS" --as-table "$OUT.molecules.tsv" \
      && rs_run sibling-chains emit "$OUT.gtf" "$OUT.sibling.d" "$OUT.sibling.gtf.tmp"; } > "$OUT.sibling.log" 2>&1 \
    || { echo "[rustle_pipeline] siblings failed (see $OUT.sibling.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.sibling.gtf.tmp"; exit 1; }
  mv -f "$OUT.sibling.gtf.tmp" "$OUT.sibling.gtf"
  say "siblings: $(tail -1 "$OUT.sibling.log") -> $OUT.sibling.gtf"
}
# collapse: OPT-IN, named only (register 1640 E5; never part of `all`). $OUT.collapsed.gtf = an intron-chain collapse after
# FLAIR collapse (Tang et al. 2020; Jaccard 0.87 with its spliced chains on gorilla and A119b): every primary alignment's chain as a candidate,
# the same end choice and subset filter, reads realigned to the candidate sequences, 3-read floor. Costs a second minimap2
# pass (0.5-2.8 h) and precision (half the default's on gorilla, a third on A119b); $OUT.gtf and every other product are untouched.
# Needs minimap2 (rustle collapse).
stage_collapse() {
  [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] collapse needs --bam and --fasta" >&2; exit 2; }
  local d="$OUT.collapse.d"
  mkdir -p "$d"
  { RUSTLE_COLLAPSE_ENDS=2 rs_run collapse firstpass "$BAM" "$FASTA" "$d/fp" "${MM_THREADS:-$THREADS}" \
      && rs_run bam-fastq "$BAM" | minimap2 -a -t "${MM_THREADS:-$THREADS}" -N 4 "$d/fp.fa" - | rs_run collapse gtf "$d/fp.tsv" "$OUT.collapsed.gtf.tmp"; } > "$OUT.collapse.log" 2>&1 \
    || { echo "[rustle_pipeline] collapse failed (see $OUT.collapse.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.collapsed.gtf.tmp"; exit 1; }
  mv -f "$OUT.collapsed.gtf.tmp" "$OUT.collapsed.gtf"
  say "collapse: $(tail -1 "$OUT.collapse.log") -> $OUT.collapsed.gtf"
}
# famreps: part of `families` by default since 2026-11-13 (user decision; RUSTLE_FAMREPS=0 = off, the table as before;
# register 1662, rows 1575/1577/1654). Genes with no locus of their own
# (fused or nested in a neighbour's locus) get no family node. Here every exon-disjoint transcript group of a locus with
# >= 2 reads becomes its own representative (`rustle locus-reps --disjoint`), the families stage runs again on that input with
# the same flags (into $OUT.famreps.fam.*), and the extra representatives are attached to the UNCHANGED families, only
# when they cluster beside an unsplit family member (`rustle piece-attach --keep-all --direct`).
# A119b 0.918 / 0.782 -> 0.907 / 0.809 (+58 true, +27 false pairs, 5 of them with no shared exon sequence); HG002
# 0.703 / 0.355 -> 0.727 / 0.444. It FAILS row 1654's A119b bar (precision >= baseline) as scored; default by the user's
# decision. Cost: a second all-vs-all (about the wall of `families`). The first run's table is kept as
# $OUT.fam.base.copies.{tsv,fa,regions}; $OUT.fam.copies.* (what assign reads) holds the extra representatives.
# famreps_run PREFIX THREADS: the extra representatives and their own families run (the first two steps of stage_famreps)
famreps_run() {
  sdscan_bed   # RUSTLE_SEDEF_BED=sdscan resolved under the real prefix's cache, not a cold one under PREFIX.famreps
  rs_run locus-reps "$FAM_GTF" "$1.families.gtf" --disjoint > "$OUT.famreps.log" 2>&1 \
    || { echo "[rustle_pipeline] famreps failed (see $OUT.famreps.log)" >&2; exit 1; }
  # RUSTLE_FAMILY_EXTRA_PAF names the main run's loci; locus-reps renames split loci GENE.pK
  families_side "$1.families.gtf" "$1" "$2"
}
# families_side GTF PREFIX [THREADS]: a families run of its own, without the post-steps only the main run needs
# (RUSTLE_FAMILY_EXTRA_PAF names the main run's loci). No `|| exit 1` at the callers: stage_families switches set -e off inside.
families_side() {
  ( unset RUSTLE_FAMILY_EXTRA_PAF; RUSTLE_FAMILY_MEMBERS=0; RUSTLE_FAMREPS=0; RUSTLE_SDCORE=0; RUSTLE_COPY_LABEL=0; RUSTLE_UNSPLICED_MEMBERS=0; FAM_GTF=$1; OUT=$2; [ -z "${3:-}" ] || MM_THREADS=$3; stage_families )
}
# Both families runs side by side (2026-12-06): the all-vs-all is ~98% of each and scales poorly past ~30 threads (mouse testis:
# 54 s at 64 threads, 63 s at 32), so two at half the threads take about the wall of one. Same command lines apart from -t, and
# the PAF does not depend on -t: every product identical. RUSTLE_FAMREPS_PARALLEL=0 or --low-mem = one after the other.
# Not a lever (measured the same day): also making copies's third all-vs-all beside these two. Three at a third of the threads
# take as long as the two saved (families 85 -> 183 s for ~100 s off copies): minimap2's CPU is the bound, not idle cores.
famreps_can() { [ "${RUSTLE_FAMREPS:-1}" != 0 ] && [ "${RUSTLE_FAMREPS_PARALLEL:-1}" != 0 ] && [ "$LOW_MEM" != 1 ] && [ "$MM_THREADS" -ge 8 ]; }
# famreps_start THREADS [MEMO]: MEMO = the first families run's DP call table (gate10), loaded by famreps' alignment, removed after it
famreps_start() {
  RP_FAMREPS_BG=
  famreps_can || return 0
  ( if [ -n "${2:-}" ]; then export MM_DPM_LOAD=$2; trap 'rm -f "$MM_DPM_LOAD"' EXIT; fi; famreps_run "$OUT.famreps" "$1" ) > "$OUT.famreps.sub.log" 2>&1 &
  RP_FAMREPS_BG=$!
}
# speed 2026-12-18: the gate build's level (2.30-r1287-gate10 -> 10); nothing for another minimap2
mm_gate_n() { local v; v=$("${RUSTLE_MINIMAP2:-minimap2-gate}" --version 2> /dev/null) || return 0; v=${v##*-gate}; [[ "$v" =~ ^[0-9]+$ ]] && echo "$v" || true; }
stage_famreps() {
  # the table the first families run wrote: PREFIX.fam.base.copies.* once this stage has installed its own as PREFIX.fam.copies.*
  local A="$OUT.fam.copies"; [ -s "$OUT.fam.base.copies.tsv" ] && A="$OUT.fam.base.copies"
  [ -s "$A.tsv" ] && [ -s "$A.fa" ] || { echo "[rustle_pipeline] famreps needs $OUT.fam.copies.tsv/.fa (run families first)" >&2; exit 2; }
  local r="$OUT.famreps" e
  if [ -n "${RP_FAMREPS_BG:-}" ]; then   # famreps_start ran both steps beside the first families run
    local rc=0; wait "$RP_FAMREPS_BG" || rc=$?; RP_FAMREPS_BG=; cat "$r.sub.log" 2> /dev/null || true
    [ "$rc" = 0 ] || { [ -z "${ump_pid:-}" ] || kill_tree "$ump_pid"; echo "[rustle_pipeline] famreps failed (see $OUT.famreps.log and $r.sub.log); $A.tsv is unaffected" >&2; exit 1; }
  else famreps_run "$r" "$MM_THREADS"; fi
  # the four steps run in `annot_utils` (row 2391)
  { rs_run piece-merge "$r" "$r.merged.copies.tsv" \
      && rs_run piece-attach "$A.tsv" "$r" "$r.merged.copies.tsv" "$r.attached.tsv" --keep-all --direct \
      && rs_run reps-table "$A" "$r.fam.copies" "$r.merged.copies.tsv" "$r.attached.tsv" "$r.table" \
      && rs_run copy-table-check "$r.table"; } >> "$OUT.famreps.log" 2>&1 \
    || { [ -z "${ump_pid:-}" ] || kill_tree "$ump_pid"; echo "[rustle_pipeline] famreps failed (see $OUT.famreps.log); $A.tsv is unaffected" >&2; exit 1; }
  if [ "$A" = "$OUT.fam.copies" ]; then for e in tsv fa regions; do mv -f "$OUT.fam.copies.$e" "$OUT.fam.base.copies.$e"; done; fi
  for e in tsv fa regions; do mv -f "$r.table.$e" "$OUT.fam.copies.$e"; done
  # the side run's working files go once its table is installed (speed audit 2026-12-07; a named `famreps` makes them again).
  # Its PAF keeps its name: a hard link into the cache, read by the strict family table
  local f; for f in "$r".fam.*; do case "$f" in *.loci.gated.paf|*.loci.paf|*.loci.gff3) ;; *) rm -rf "$f" ;; esac; done   # the GFF names the PAF records (strict tables)
  rm -f "$r.families.gtf" "$r.merged.copies.tsv" "$r.attached.tsv"
  say "famreps: $(awk 'NR>1' "$OUT.fam.base.copies.tsv" | wc -l) -> $(awk 'NR>1' "$OUT.fam.copies.tsv" | wc -l) copies ($OUT.fam.copies.tsv; the first run's table is $OUT.fam.base.copies.tsv)"
}
# chainscore: the named stage (register 1761); the same filter is applied to $OUT.final.gtf by default, see final_chainscore. $OUT.chainscore.gtf = $OUT.gtf minus the multi-exon chains the
# frozen logistic score (tools/data/chainscore_*.json; the default model and its cut are named in final_chainscore) puts below the cut; $OUT.gtf is not touched.
# HG002 held out: keeps 0.972 of the correct chains, precision +0.026 over a read-count cut at equal correct chains.
stage_chainscore() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] chainscore needs $OUT.gtf (run assemble first), --bam and --fasta" >&2; exit 2; }
  rs_run chain-score "$(chainscore_model)" "$OUT.gtf" "$BAM" "$FASTA" "$OUT.chainscore.gtf.tmp" "$THREADS" > "$OUT.chainscore.log" 2>&1 \
    || { echo "[rustle_pipeline] chainscore failed (see $OUT.chainscore.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.chainscore.gtf.tmp"; exit 1; }
  mv -f "$OUT.chainscore.gtf.tmp" "$OUT.chainscore.gtf"
  say "chainscore: $(tail -1 "$OUT.chainscore.log") -> $OUT.chainscore.gtf"
}
# trunc5: OPT-IN, named only (register 1677, never part of `all`). $OUT.trunc5.gtf = $OUT.gtf minus 5' truncation chains;
# $OUT.gtf is not touched. Failed its held-out bar on KB3781 (+0.013 over the read-count curve), so it is not a default.
stage_trunc5() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] || { echo "[rustle_pipeline] trunc5 needs $OUT.gtf (run assemble first) and --bam" >&2; exit 2; }
  rs_run trunc5 "$OUT.gtf" "$BAM" "$OUT.trunc5.gtf.tmp" "$THREADS" > "$OUT.trunc5.log" 2>&1 \
    || { echo "[rustle_pipeline] trunc5 failed (see $OUT.trunc5.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.trunc5.gtf.tmp"; exit 1; }
  mv -f "$OUT.trunc5.gtf.tmp" "$OUT.trunc5.gtf"
  say "trunc5: $(tail -1 "$OUT.trunc5.log") -> $OUT.trunc5.gtf"
}
# shortexons: OPT-IN, named only (register 1753 / 1754 / 1757, never part of `all`). minimap2 drops exons of <= 15 bp (row 1746); the
# reads that skip one are rewritten through it (`rustle short-exons`) and assembled with the default command into
# $OUT.shortexons.gtf (+ .final.gtf). Measured on eight samples: false skip chains at the reached exons nearly vanish, chains with the
# exon double to triple, panel precision -0.0016 to +0.0049 with no consistent sign (the rewrite also adds new unannotated chains).
# Not a default until a rule removes those. $OUT.gtf is never changed. RUSTLE_SHORTEXONS_KEEP=1 keeps the rewritten BAM.
stage_shortexons() {
  # tables under PREFIX.shortexons.side.*: PREFIX.shortexons.reads.tsv means "PREFIX.gtf was assembled with the repair" (audit 2026-12-07)
  [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] shortexons needs --bam and --fasta" >&2; exit 2; }
  local d="$OUT.shortexons.d"; mkdir -p "$d"
  rs_run short-exons "$BAM" "$FASTA" "$d/reads.bam" "$OUT.shortexons.side" "$THREADS" > "$OUT.shortexons.log" 2>&1 \
    && RUSTLE_SHORTEXONS=0 RUSTLE_ONEREAD=0 RUSTLE_FAMILY_MEMBERS=0 RUSTLE_RELATIVE_RESCUE=0 RUSTLE_FAMILY_PRIMED_DROP=0 bash "$0" assemble --bam "$d/reads.bam" --fasta "$FASTA" --out "$d/run" $(child_threads) --bin "$BIN" > "$OUT.shortexons.assemble.log" 2>&1 \
    && [ -s "$d/run.gtf" ] \
    || { [ "${RUSTLE_SHORTEXONS_KEEP:-0}" != 0 ] || rm -rf "${d:?}"; echo "[rustle_pipeline] shortexons failed (see $OUT.shortexons.log, $OUT.shortexons.assemble.log); $OUT.gtf is unaffected" >&2; exit 1; }
  rm -f "$OUT.shortexons.final.gtf"; mv -f "$d/run.gtf" "$OUT.shortexons.gtf"; [ ! -s "$d/run.final.gtf" ] || mv -f "$d/run.final.gtf" "$OUT.shortexons.final.gtf"
  [ "${RUSTLE_SHORTEXONS_KEEP:-0}" != 0 ] || rm -rf "${d:?}"
  say "shortexons: $(tail -1 "$OUT.shortexons.log") -> $OUT.shortexons.gtf"
}
# capstarts: register 1717 / 1720; `all` writes it last as a side product since 2026-11-14 (user; RUSTLE_CAPSTARTS=0 = off). $OUT.capstarts.gtf = $OUT.gtf plus nested starts
# (>= 5 reads, 3'-terminal sub-run of an emitted chain) with >= 3 capped reads (non-templated 5' G) at one position.
# Refuses libraries without a usable cap G (self-check in the log). $OUT.gtf is never changed.
stage_capstarts() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] capstarts needs $OUT.gtf (run assemble first), --bam and --fasta" >&2; exit 2; }
  # RP_EARLYENDS_TOO=1 (`all`, speed audit 2026-12-07): the early ends come out of the same pass over the BAM
  local eo=() crc=0; [ "${RP_EARLYENDS_TOO:-0}" != 1 ] || eo=(--ends-out "$OUT.earlyends.gtf.tmp")
  cap_stage "$OUT.gtf" "$BAM" "$FASTA" "$OUT.capstarts.gtf.tmp" "$THREADS" ${eo[@]+"${eo[@]}"} > "$OUT.capstarts.log" 2>&1 || crc=$?
  if [ "${#eo[@]}" -gt 0 ] && [ -s "$OUT.earlyends.gtf.tmp.log" ]; then
    mv -f "$OUT.earlyends.gtf.tmp.log" "$OUT.earlyends.log"; mv -f "$OUT.earlyends.gtf.tmp" "$OUT.earlyends.gtf"; say "earlyends: $(tail -1 "$OUT.earlyends.log") -> $OUT.earlyends.gtf"
  else rm -f "$OUT.earlyends.gtf.tmp" "$OUT.earlyends.gtf.tmp.log"; fi
  [ "$crc" = 0 ] \
    || { echo "[rustle_pipeline] capstarts wrote nothing: $(tail -1 "$OUT.capstarts.log"); $OUT.gtf is unaffected" >&2; rm -f "$OUT.capstarts.gtf.tmp"; exit 1; }
  mv -f "$OUT.capstarts.gtf.tmp" "$OUT.capstarts.gtf"
  say "capstarts: $(tail -1 "$OUT.capstarts.log") -> $OUT.capstarts.gtf"
}
# shiftdrop: OPT-IN, named only (register 1728-1730 / 1732 / 1734 / 1738 / 1739, never part of `all`). $OUT.shiftdrop.gtf = $OUT.gtf minus
# weaker shifted-site chains with indels beside the moved intron (`rustle shiftdrop`). $OUT.gtf is never changed.
stage_shiftdrop() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] || { echo "[rustle_pipeline] shiftdrop needs $OUT.gtf (run assemble first) and --bam" >&2; exit 2; }
  rs_run shiftdrop "$OUT.gtf" "$BAM" "$OUT.shiftdrop.gtf.tmp" "$THREADS" > "$OUT.shiftdrop.log" 2>&1 \
    || { echo "[rustle_pipeline] shiftdrop failed (see $OUT.shiftdrop.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.shiftdrop.gtf.tmp"; exit 1; }
  mv -f "$OUT.shiftdrop.gtf.tmp" "$OUT.shiftdrop.gtf"
  say "shiftdrop: $(tail -1 "$OUT.shiftdrop.log") -> $OUT.shiftdrop.gtf"
}
# earlyends: register 1721 / 1722; `all` writes it last as a side product since 2026-11-14 (RUSTLE_EARLYENDS=0 = off). $OUT.earlyends.gtf = $OUT.gtf plus nested early ends
# (>= 5 reads, 5'-terminal sub-run of an emitted chain) whose reads end at one position with a polyA signal and no A-rich run.
stage_earlyends() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] earlyends needs $OUT.gtf (run assemble first), --bam and --fasta" >&2; exit 2; }
  cap_stage "$OUT.gtf" "$BAM" "$FASTA" "$OUT.earlyends.gtf.tmp" "$THREADS" --ends > "$OUT.earlyends.log" 2>&1 \
    || { echo "[rustle_pipeline] earlyends failed (see $OUT.earlyends.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.earlyends.gtf.tmp"; exit 1; }
  mv -f "$OUT.earlyends.gtf.tmp" "$OUT.earlyends.gtf"
  say "earlyends: $(tail -1 "$OUT.earlyends.log") -> $OUT.earlyends.gtf"
}
# relatives: OPT-IN, named only (register 1676 / 1737, never part of `all`). Reads the families stage output; changes none of it.
stage_relatives() {
  sdscan_bed
  local f bed=${RUSTLE_SEDEF_BED:-$FASTA.sedef.bed}
  for f in loci.gff3 loci.gated.paf copies.tsv; do
    [ -s "$OUT.fam.$f" ] || { echo "[rustle_pipeline] relatives needs $OUT.fam.$f (run families first)" >&2; exit 2; }
  done
  [ -s "$bed" ] || { echo "[rustle_pipeline] relatives needs a SEDEF BED of this genome (RUSTLE_SEDEF_BED or $FASTA.sedef.bed): SD links are part of the score" >&2; exit 2; }
  # Rust since 2026-12-21 (`rustle relative-link-rule`, register 2570; the model is built in)
  rs_run relative-link-rule --sedef "$bed" ${RUSTLE_EXCLUDE_BED:+--exclude-bed "$RUSTLE_EXCLUDE_BED"} "$OUT.fam" "$OUT.fam.relatives.tsv" > "$OUT.fam.relatives.log" 2>&1 \
    || { echo "[rustle_pipeline] relatives failed (see $OUT.fam.relatives.log); the families output is unaffected" >&2; exit 1; }
  say "relatives: $(tail -1 "$OUT.fam.relatives.log") (table $OUT.fam.relatives.tsv; links, not members)"
}
# sdcontext: row 2480, DEFAULT under `all` when a SEDEF BED is there (RUSTLE_SD_CONTEXT=0 off), or called by name. Changes no family.
stage_sdcontext() {
  sdscan_bed
  local bed=${RUSTLE_SEDEF_BED:-$FASTA.sedef.bed} rep=() r=() f
  for f in loci.gff3 clusters.tsv; do
    [ -s "$OUT.fam.$f" ] || { echo "[rustle_pipeline] sdcontext needs $OUT.fam.$f (run families first)" >&2; exit 2; }
  done
  [ -s "$bed" ] || { echo "[rustle_pipeline] sdcontext needs a SEDEF BED of this genome (RUSTLE_SEDEF_BED or $FASTA.sedef.bed)" >&2; exit 2; }
  [ -s "$FASTA.repeats.bed" ] && rep=("$FASTA.repeats.bed")
  [ -s "$OUT.copies.families.tsv" ] && r=(--report "$OUT.copies.families.tsv")
  # speed 2026-12-18: under `all` the labels are made beside copies (RP_SDCONTEXT_BG, no report yet) and only the column is added after it
  if [ "${RP_SDCONTEXT_BG:-0}" = 1 ]; then r=(); elif [ "${RP_SDCONTEXT_DONE:-0}" = 1 ] && [ ${#r[@]} -gt 0 ] && [ -s "$OUT.fam.sd_context.tsv" ]; then
    rs_run sd-context "$OUT" --from-table "${r[@]}" > "$OUT.sd_context.col.log" 2>&1 \
      || { echo "[rustle_pipeline] sdcontext failed (see $OUT.sd_context.col.log); the families are unaffected" >&2; exit 1; }
    say "$(tail -1 "$OUT.sd_context.log")"; rm -f "$OUT.sd_context.col.log"; return 0
  fi
  # Rust since 2026-12-18 (`rustle sd-context`; human 20 -> 3 s)
  rs_run sd-context "$OUT" "$FASTA" "$bed" "${rep[@]}" "${r[@]}" --threads "$JOB_THREADS" > "$OUT.sd_context.log" 2>&1 \
    || { echo "[rustle_pipeline] sdcontext failed (see $OUT.sd_context.log); the families are unaffected" >&2; exit 1; }
  say "$(tail -1 "$OUT.sd_context.log")"
}
# sdcore: register 1755 / 1756; `families` runs it last when a SEDEF BED is set (default since 2026-11-15, user; RUSTLE_SDCORE=0 = off).
# Reads PREFIX.fam.copies.tsv; changes nothing.
stage_sdcore() {
  sdscan_bed
  local bed=${RUSTLE_SEDEF_BED:-$FASTA.sedef.bed}
  [ -s "$OUT.fam.copies.tsv" ] || { echo "[rustle_pipeline] sdcore needs $OUT.fam.copies.tsv (run families first)" >&2; exit 2; }
  [ -s "$bed" ] || { echo "[rustle_pipeline] sdcore needs a SEDEF BED of this genome (RUSTLE_SEDEF_BED or $FASTA.sedef.bed)" >&2; exit 2; }
  rs_run sd-core "$OUT.fam.copies.tsv" "$bed" "$OUT.fam.sdcore.tsv" > "$OUT.fam.sdcore.log" 2>&1 \
    || { echo "[rustle_pipeline] sdcore failed (see $OUT.fam.sdcore.log); the families output is unaffected" >&2; exit 1; }
  say "sdcore: $(tail -1 "$OUT.fam.sdcore.log") (table $OUT.fam.sdcore.tsv; a label, the families are unchanged)"
}
# exonmap: OPT-IN, named only (register 1595, never part of `all`). A view of the families stage output; changes none of it.
stage_exonmap() {
  local f   # src/annot_utils/exon_map.rs
  for f in clusters.tsv loci.gff3 loci.gated.paf; do
    [ -s "$OUT.fam.$f" ] || { echo "[rustle_pipeline] exonmap needs $OUT.fam.$f (run families first)" >&2; exit 2; }
  done
  rm -rf "$OUT.fam.exonmap.gfa"
  { rs_run exon-map --threads "$THREADS" "$OUT.fam" "$OUT.fam.exonmap" \
      && rs_run exon-map-gfa "$OUT.fam" "$OUT.fam.exonmap.columns.tsv" "$OUT.fam.exonmap.gfa"; } > "$OUT.fam.exonmap.log" 2>&1 \
    || { echo "[rustle_pipeline] exonmap failed (see $OUT.fam.exonmap.log); the families output is unaffected" >&2; exit 1; }
  say "exonmap: $(tail -1 "$OUT.fam.exonmap.log") (table $OUT.fam.exonmap.columns.tsv)"
}
# graphcmp: OPT-IN, named only (register 2249, never part of `all`). A view of the families stage output; changes none of it.
stage_graphcmp() {
  local gtf="$OUT.final.gtf"
  [ -s "$gtf" ] || gtf="$OUT.gtf"
  [ -s "$OUT.fam.copies.tsv" ] || { echo "[rustle_pipeline] graphcmp needs $OUT.fam.copies.tsv (run families first)" >&2; exit 2; }
  [ -s "$gtf" ] || { echo "[rustle_pipeline] graphcmp needs the assembly $OUT.final.gtf or $OUT.gtf (run assemble first)" >&2; exit 2; }
  [ ! "$OUT.fam.copies.tsv" -ot "$OUT.gtf" ] || { echo "[rustle_pipeline] graphcmp: $OUT.fam.copies.tsv is older than $OUT.gtf (another assembly): run families again" >&2; exit 2; }
  rm -rf "$OUT.fam.graphcmp"
  rs_run graph stage "$OUT.fam" "$FASTA" "$gtf" "$OUT.fam.graphcmp" > "$OUT.fam.graphcmp.log" 2>&1 \
    || { echo "[rustle_pipeline] graphcmp failed (see $OUT.fam.graphcmp.log); the families output is unaffected" >&2; exit 1; }
  say "graphcmp: $(tail -1 "$OUT.fam.graphcmp.log")"
}
# graph: OPT-IN, named only (register 2569, never part of `all`). graphcmp's family graphs with every stage's result joined on.
stage_graph() {
  local gtf="$OUT.final.gtf" vcf= pl= pn=${RUSTLE_PANEL-}
  [ -z "${RUSTLE_PANEL-}" ] || [ -d "$RUSTLE_PANEL" ] || { echo "[rustle_pipeline] graph: RUSTLE_PANEL is not a directory: $RUSTLE_PANEL" >&2; exit 2; }
  [ -d "$pn" ] || pn=
  [ -s "$gtf" ] || gtf="$OUT.gtf"
  [ -s "$OUT.fam.copies.tsv" ] || { echo "[rustle_pipeline] graph needs $OUT.fam.copies.tsv (run families first)" >&2; exit 2; }
  [ -s "$gtf" ] || { echo "[rustle_pipeline] graph needs the assembly $OUT.final.gtf or $OUT.gtf (run assemble first)" >&2; exit 2; }
  [ ! "$OUT.fam.copies.tsv" -ot "$OUT.gtf" ] || { echo "[rustle_pipeline] graph: $OUT.fam.copies.tsv is older than $OUT.gtf (another assembly): run families again" >&2; exit 2; }
  [ ! -s "$OUT.hap.vcf" ] || vcf="$OUT.hap.vcf"
  [ ! -s "$OUT.placed.fa" ] || [ ! -s "$OUT.placed.d/contigs.tsv" ] || [ "$OUT.placed.fa" -ot "$OUT.fam.copies.tsv" ] || pl="$OUT.placed"
  # family workers: every thread up to 8, a quarter of the threads above 32 (4 cores: 1261 -> 302 s on A119b, tables identical)
  local gj=$(( JOB_THREADS < 8 ? JOB_THREADS : 8 )); [ $(( JOB_THREADS / 4 )) -le "$gj" ] || gj=$(( JOB_THREADS / 4 ))
  rm -rf "$OUT.graph"
  { export RUSTLE_GRAPH_JOBS="${RUSTLE_GRAPH_JOBS:-$gj}"; RUSTLE_GRAPHCMP_VCF="$vcf" RUSTLE_GRAPHCMP_PLACED="$pl" RUSTLE_GRAPHCMP_PANEL="$pn" RUSTLE_GRAPH_TIMEOUT="${RUSTLE_GRAPH_TIMEOUT:-600}" rs_run graph stage "$OUT.fam" "$FASTA" "$gtf" "$OUT.graph" \
      && rs_run graph aggregate "$OUT" "$OUT.graph"; } > "$OUT.graph.log" 2>&1 \
    || { echo "[rustle_pipeline] graph failed (see $OUT.graph.log); the run's products are unaffected" >&2; exit 1; }
  say "graph: $(tail -1 "$OUT.graph.log")"
}
# xlift: OPT-IN, named only (register 2526, never part of `all`). Reads the assembly; changes no product of the run.
stage_xlift() {
  local gtf="$OUT.final.gtf"
  [ -s "$gtf" ] || gtf="$OUT.gtf"
  [ -s "$gtf" ] || { echo "[rustle_pipeline] xlift needs the assembly $OUT.final.gtf or $OUT.gtf (run assemble first)" >&2; exit 2; }
  [ -s "${TARGET:-}" ] || { echo "[rustle_pipeline] xlift needs --target GENOME.fa (the other species' genome)" >&2; exit 2; }
  [ -z "${TARGET_GTF:-}" ] || [ -s "$TARGET_GTF" ] || { echo "[rustle_pipeline] xlift: no such --target-gtf $TARGET_GTF" >&2; exit 2; }
  [ -z "${TARGET_BAM:-}" ] || [ -s "$TARGET_BAM" ] || { echo "[rustle_pipeline] xlift: no such --target-bam $TARGET_BAM" >&2; exit 2; }
  [ -z "${TARGET_BAM:-}${XLIFT_BOUNDARY:-}" ] || [ -n "${TARGET_GTF:-}" ] || { echo "[rustle_pipeline] xlift: --target-bam / --boundary check the comparison, which needs --target-gtf" >&2; exit 2; }
  rs_run xlift lift "$gtf" "$FASTA" "$TARGET" "$OUT.xlift" --threads "$THREADS" ${XLIFT_COPIES:+--copies} > "$OUT.xlift.log" 2>&1 \
    || { echo "[rustle_pipeline] xlift failed (see $OUT.xlift.log); the run's products are unaffected" >&2; exit 1; }
  say "$(tail -1 "$OUT.xlift.log")"
  if [ -n "${TARGET_GTF:-}" ]; then
  rs_run xlift compare "$OUT.xlift" "$TARGET_GTF" ${TARGET_BAM:+--bam "$TARGET_BAM"} ${XLIFT_BOUNDARY:+--boundary "$gtf,$FASTA,$TARGET"} --threads "$THREADS" >> "$OUT.xlift.log" 2>&1 \
    || { echo "[rustle_pipeline] xlift compare failed (see $OUT.xlift.log); the lifted transcripts stand" >&2; exit 1; }
  say "$(tail -1 "$OUT.xlift.log")"
  fi
  [ "${XLIFT_FAMILIES:-0}" = 1 ] || return 0
  [ -s "$OUT.fam.copies.tsv" ] || { echo "[rustle_pipeline] xlift --families needs $OUT.fam.copies.tsv (run families first)" >&2; exit 2; }
  [ -s "$TARGET.fai" ] || rs_run fasta-index "$TARGET" >> "$OUT.xlift.log" 2>&1 || { echo "[rustle_pipeline] xlift --families needs an index of $TARGET (rustle fasta-index)" >&2; exit 2; }
  rs_run xlift famgraphs "$OUT" "$FASTA" "$TARGET" "$gtf" "$OUT.xlift" ${TARGET_GTF:+"$TARGET_GTF"} ${XLIFT_SPECIES:+--species "$XLIFT_SPECIES"} --threads "$THREADS" >> "$OUT.xlift.log" 2>&1 \
    || { echo "[rustle_pipeline] xlift famgraphs failed (see $OUT.xlift.log); the lift and comparison stand" >&2; exit 1; }
  say "$(tail -1 "$OUT.xlift.log")"
}
# repeatloci: OPT-IN, named only (registers 1698 / 1702, never part of `all`). $OUT.repeat_loci.tsv = one row per assembly
# locus with the soft-masked share of its exons, the share covered by the rDNA unit (RUSTLE_REPEAT_FASTA, default
# tools/data/rdna_human.fa) and repeat = 1 when the first is >= 0.9 or the second >= 0.5. A table only: nothing is dropped.
stage_repeatloci() {
  local ref="${RUSTLE_REPEAT_FASTA:-$RP_DRIVER_DIR/data/rdna_human.fa}"
  [ -s "$OUT.gtf" ] && [ -s "$FASTA" ] && [ -s "$ref" ] || { echo "[rustle_pipeline] repeatloci needs $OUT.gtf (run assemble first), --fasta and $ref" >&2; exit 2; }
  rs_run repeat-loci "$OUT.gtf" "$FASTA" - "$ref" "$OUT.repeat_loci.tmp" --threads "$THREADS" > "$OUT.repeat_loci.log" 2>&1 \
    || { echo "[rustle_pipeline] repeatloci failed (see $OUT.repeat_loci.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.repeat_loci.tmp.tsv" "$OUT.repeat_loci.tmp.fa"; exit 1; }
  mv -f "$OUT.repeat_loci.tmp.tsv" "$OUT.repeat_loci.tsv"; rm -f "$OUT.repeat_loci.tmp.fa"
  say "repeatloci: $(tail -1 "$OUT.repeat_loci.log") -> $OUT.repeat_loci.tsv"
}
# altends: OPT-IN, named only (never part of `all`). $OUT.altends.gtf = $OUT.gtf with attributes on multi-exon transcript lines
# whose commonest full-chain read 3' end is not the emitted (most extended) one: alt_tes, alt_tes_reads, alt_tes_polya_signal,
# alt_tes_a_rich. No coordinate changes; $OUT.gtf is untouched. Why: about a quarter of A119b's correct chains mostly use a
# polyA site upstream of the annotated one (docs/STEP0_tool_match_2026-11-11.md §11). `rustle alt-ends`.
stage_altends() {
  [ -s "$OUT.gtf" ] && [ -s "$BAM" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] altends needs $OUT.gtf (run assemble first), --bam and --fasta" >&2; exit 2; }
  rs_run alt-ends "$OUT.gtf" "$BAM" "$FASTA" "$OUT.altends.gtf.tmp" "$THREADS" > "$OUT.altends.log" 2>&1 \
    || { echo "[rustle_pipeline] altends failed (see $OUT.altends.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.altends.gtf.tmp"; exit 1; }
  mv -f "$OUT.altends.gtf.tmp" "$OUT.altends.gtf"
  say "altends: $(tail -1 "$OUT.altends.log") -> $OUT.altends.gtf"
}
# psi: OPT-IN, named only (2026-11-16). One BAM pass; $OUT.psi.tsv = per-intron PSI within bunches with tie ranges; nothing reads it.
stage_psi() {
  local tab=$OUT.molecules.tsv
  [ -s "$OUT.gtf" ] || { echo "[rustle_pipeline] psi needs $OUT.gtf (run assemble first)" >&2; exit 2; }
  [ -s "$tab" ] || tab=$BAM.as_table.tsv
  [ -s "$tab" ] || { echo "[rustle_pipeline] psi needs the score table $OUT.molecules.tsv or $BAM.as_table.tsv (assemble writes it)" >&2; exit 2; }
  # with exon columns, also the raw count of every intron: the family view's rows for copies under the 3-read floor
  local famview="" dump=() extra=()
  if [ -s "$OUT.fam.exonmap.columns.tsv" ] && [ -s "$OUT.fam.loci.gff3" ] && [ ! "$OUT.fam.exonmap.columns.tsv" -ot "$OUT.fam.loci.gff3" ]; then
    famview=1; dump=(--introns "$OUT.psi.introns.tsv")
  fi
  rs_run psi-bunches "$OUT.gtf" "$BAM" "$tab" "$OUT.psi.tsv" --window "${RUSTLE_EQ_WINDOW:-10}" ${RUSTLE_EQ_RATIO:+--ratio "$RUSTLE_EQ_RATIO"} --threads "$JOB_THREADS" ${dump[@]+"${dump[@]}"} > "$OUT.psi.log" 2>&1 \
    || { echo "[rustle_pipeline] psi failed (see $OUT.psi.log); no other product is affected" >&2; rm -f "$OUT.psi.tsv.tmp" "$OUT.psi.introns.tsv.tmp"; exit 1; }
  say "psi: $(tr '\n' ' ' < "$OUT.psi.log")-> $OUT.psi.tsv"
  # the same junction across the copies of a family, when stage `exonmap` has written its columns (else skipped)
  if [ -n "$famview" ]; then
    if [ -s "$OUT.fam.loci.gated.paf" ]; then extra=(--introns "$OUT.psi.introns.tsv" --paf "$OUT.fam.loci.gated.paf")
    else say "psi: no $OUT.fam.loci.gated.paf (the families stage writes it): no added rows for copies under the read floor"; fi
    rs_run psi-family "$OUT.psi.tsv" "$OUT.fam.exonmap.columns.tsv" "$OUT.fam.loci.gff3" "$OUT.fam.psi.tsv" ${extra[@]+"${extra[@]}"} > "$OUT.fam.psi.log" 2>&1 \
      || { echo "[rustle_pipeline] psi: the family view failed (see $OUT.fam.psi.log); $OUT.psi.tsv is complete" >&2; rm -f "$OUT.fam.psi.tsv.tmp"; exit 1; }
    say "psi: $(tr '\n' ' ' < "$OUT.fam.psi.log")-> $OUT.fam.psi.tsv"
  else
    rm -f "$OUT.fam.psi.tsv"
    say "psi: no $OUT.fam.exonmap.columns.tsv newer than $OUT.fam.loci.gff3 (run stage exonmap), family view skipped"
  fi
}
# eqclasses: OPT-IN, named only (2026-11-16). One BAM pass over the loci `families` reads; nothing reads its tables.
# Ties are read on minimap2's ms (not AS, which ties spliced genes with processed pseudogenes); the score table needs its ms columns.
stage_eqclasses() {
  fam_gtf_guard eqclasses
  local tab=$OUT.molecules.tsv gtf=$FAM_GTF bed=${RUSTLE_EXCLUDE_BED-$FASTA.exclude.bed}   # set empty = off, as in assign
  local excl=(); [ ! -s "$bed" ] || excl=(--exclude "$bed")
  local fw=(); [ -z "${RP_FAMWISE:-}" ] || fw=(--famwise "$OUT.eq.tmp.fw")   # stage famwise: the same pass also writes its two tables
  [ -s "$tab" ] || tab=$BAM.as_table.tsv
  [ -s "$tab" ] || { echo "[rustle_pipeline] eqclasses needs the score table $OUT.molecules.tsv or $BAM.as_table.tsv (assemble writes it)" >&2; exit 2; }
  if [ -n "${NAMES:-}" ]; then
    rs_run gtf-names "$NAMES" "$FAM_GTF" "$OUT.eq.named.gtf" > "$OUT.eq.log" 2>&1 \
      || { echo "[rustle_pipeline] eqclasses: naming failed (see $OUT.eq.log)" >&2; exit 1; }
    gtf=$OUT.eq.named.gtf
  fi
  rs_run eq-classes "$gtf" "$BAM" "$tab" "$OUT.eq.tmp" --window "${RUSTLE_EQ_WINDOW:-10}" ${RUSTLE_EQ_RATIO:+--ratio "$RUSTLE_EQ_RATIO"} --threads "$JOB_THREADS" \
    "${excl[@]}" "${fw[@]}" >> "$OUT.eq.log" 2>&1 \
    || { echo "[rustle_pipeline] eqclasses failed (see $OUT.eq.log); no other product is affected" >&2; rm -f "$OUT.eq.tmp".*; exit 1; }
  mv -f "$OUT.eq.tmp.loci.tsv" "$OUT.eq.loci.tsv"; mv -f "$OUT.eq.tmp.classes.tsv" "$OUT.eq.classes.tsv"
  say "eqclasses: $(tail -2 "$OUT.eq.log" | tr '\n' ' ')-> $OUT.eq.loci.tsv, $OUT.eq.classes.tsv"
}
# famwise: OPT-IN, named only (2026-11-18; docs/superpowers/specs/2026-11-18-family-wise-assembly-design.md). `eqclasses` with its
# --famwise switch (one BAM pass; the eq tables are byte-identical), then `rustle famwise` on the tables. Nothing reads its products.
stage_famwise() {
  [ -z "${RUSTLE_EQ_RATIO:-}" ] || { echo "[rustle_pipeline] famwise needs the window band: unset RUSTLE_EQ_RATIO (RUSTLE_EQ_WINDOW sets the band)" >&2; exit 2; }
  RP_FAMWISE=1 stage_eqclasses
  local gtf=$FAM_GTF fw=$OUT.famwise
  [ -z "${NAMES:-}" ] || gtf=$OUT.eq.named.gtf
  # the two tables of the BAM pass are kept whatever the layer does; its own four are never left stale or partial
  mv -f "$OUT.eq.tmp.fw.reads.tsv" "$fw.reads.tsv"; mv -f "$OUT.eq.tmp.fw.placed.tsv" "$fw.placed.tsv"
  rm -f "$fw.tx.tsv" "$fw.classes.tsv" "$fw.families.tsv" "$fw.gtf"
  rs_run famwise "$gtf" "$fw" --eq-loci "$OUT.eq.loci.tsv" --window "${RUSTLE_EQ_WINDOW:-10}" --min-link "${RUSTLE_FW_MIN_LINK:-1}" ${RUSTLE_FW_MIN_SHARE:+--min-share "$RUSTLE_FW_MIN_SHARE"} > "$OUT.famwise.log" 2>&1 \
    || { echo "[rustle_pipeline] famwise failed (see $OUT.famwise.log); $fw.reads.tsv and .placed.tsv are kept, no other product is affected" >&2; rm -f "$fw.tx.tsv" "$fw.classes.tsv" "$fw.families.tsv" "$fw.gtf" "$fw".*.tmp; exit 1; }
  say "famwise: $(tail -3 "$OUT.famwise.log" | tr '\n' ' ')-> $OUT.famwise.families.tsv, .tx.tsv, .classes.tsv, .reads.tsv, .gtf"
}
# names: --names ANNOT (opt-in). Copies of the assemblies with the annotation's names as extra attributes; nothing reads them.
stage_names() {
  [ -s "$NAMES" ] || { echo "[rustle_pipeline] names needs --names ANNOT.gff3|gtf" >&2; exit 2; }
  [ -s "$OUT.gtf" ] || { echo "[rustle_pipeline] names needs $OUT.gtf (run assemble first)" >&2; exit 2; }
  local g
  for g in "$OUT" "$OUT.final"; do
    [ -s "$g.gtf" ] || { rm -f "$g.named.gtf"; continue; }
    rs_run gtf-names "$NAMES" "$g.gtf" "$g.named.gtf.tmp" > "$OUT.names.log" 2>&1 \
      || { echo "[rustle_pipeline] names failed (see $OUT.names.log); $g.gtf is unaffected" >&2; rm -f "$g.named.gtf.tmp"; exit 1; }
    mv -f "$g.named.gtf.tmp" "$g.named.gtf"
    say "names: $(tail -1 "$OUT.names.log") -> $g.named.gtf"
  done
}
stage_guided() {
  [ -n "$GUIDE" ] || { echo "[rustle_pipeline] guided needs --guide GTF" >&2; exit 2; }
  [ -s "$OUT.gtf" ] || { echo "[rustle_pipeline] guided needs $OUT.gtf (run assemble first)" >&2; exit 2; }
  # register 1934 (user 2026-11-24): the rule reads the layered, chain-score-filtered assembly $OUT.final.gtf (10 of 10 judging
  # samples: fewer wrong chains, 1-31 hidden transcripts lost); $OUT.gtf when there is no layered assembly, or RUSTLE_GUIDED_INPUT=raw
  local gin="$OUT.final.gtf"
  if [ "${RUSTLE_GUIDED_INPUT:-final}" = raw ] || [ ! -s "$gin" ]; then gin="$OUT.gtf"; fi
  case "${RUSTLE_GUIDED_INPUT:-final}" in final|raw) ;; *) echo "[rustle_pipeline] RUSTLE_GUIDED_INPUT must be final or raw" >&2; exit 2;; esac
  say "guided: rule applied to $gin"
  "$BIN/rustle" guide --gtf "$gin" --guide "$GUIDE" --bam "$BAM" --threads "$THREADS" --out "$OUT.guided.gtf.tmp" 2> "$OUT.guided.log" \
    || { echo "[rustle_pipeline] --guide failed (see $OUT.guided.log); $OUT.gtf is unaffected" >&2; rm -f "$OUT.guided.gtf.tmp"; exit 1; }
  mv -f "$OUT.guided.gtf.tmp" "$OUT.guided.gtf"
  gtf_tpm "$OUT.guided.gtf"
  say "guided: $(awk -F'\t' '$3=="transcript"' "$OUT.guided.gtf" | wc -l) transcripts in the guided assembly $OUT.guided.gtf ($(tail -1 "$OUT.guided.log" | cut -c1-300))"
}
# families: the de novo families AND their copy table (--emit-units with --from-gtf: PREFIX.fam.copies.tsv/.fa/.regions,
# the gw_family_catalog copies contract, one copy per member locus = its representative transcript and its spliced exon
# sum). clusters.tsv / loci.* are byte-identical to a run without it (cmp-checked 2026-09-25,
# docs/archive/2026-09/PREREG_families_copy_table_2026-09-25.md); the copy table is a new product. A binary older than the copy table
# (its --help does not name <out>.copies.tsv) still writes the families, with a warning and no copy table.
stage_families() {
  sdscan_bed
  fam_gtf_guard families
  # RUSTLE_FAMILIES_EXCLUDE_BED=BED (OPT-IN, register 1749; unset = the same command as before): loci whose exon bases lie mostly
  # inside an element of the BED (T2T censat satellites / rDNA) are left out of the families input, so they never become family
  # nodes (assign's RUSTLE_EXCLUDE_BED skips such families after they are built). The filtered input is PREFIX.fam.input.gtf;
  # the dropped loci are in PREFIX.fam.input.gtf.excluded.txt. `local`: famreps, called below, reads the same filtered input.
  if [ -n "${RUSTLE_FAMILIES_EXCLUDE_BED:-}" ]; then
    [ -s "$RUSTLE_FAMILIES_EXCLUDE_BED" ] || { echo "[rustle_pipeline] RUSTLE_FAMILIES_EXCLUDE_BED=$RUSTLE_FAMILIES_EXCLUDE_BED: no such non-empty file" >&2; exit 2; }
    rs_run exclude-bed "$FAM_GTF" "$RUSTLE_FAMILIES_EXCLUDE_BED" "$OUT.fam.input.gtf" 2> "$OUT.fam.input.log" \
      || { echo "[rustle_pipeline] families: exclude-bed failed (see $OUT.fam.input.log)" >&2; exit 1; }
    say "families: exclude-bed: $(cat "$OUT.fam.input.log")"
    local FAM_GTF=$OUT.fam.input.gtf
  fi
  say "families: gene families on the de novo loci of $FAM_GTF"
  local copies=() help
  help=$("$BIN/rustle" mcl-families --help 2>&1 || true)
  case "$help" in
    *'<out>.copies.tsv'*) copies=(--emit-units);;
    *) say "families: WARNING $BIN/rustle mcl-families predates the families copy table; rebuild it to write $OUT.fam.copies.tsv";;
  esac
  if [ ${#FAM_EXTRA[@]} -gt 0 ] && [[ "$help" != *'--emit-container'* ]]; then
    echo "[rustle_pipeline] RUSTLE_FAMILY_CONTAINER=1 but $BIN/rustle mcl-families predates --emit-container; rebuild it" >&2; exit 2
  fi
  if [ ${#FAM_COV[@]} -gt 0 ] && [[ "$help" != *'--min-cov-shorter'* ]]; then
    echo "[rustle_pipeline] RUSTLE_MIN_COV_SHORTER is set but $BIN/rustle mcl-families predates --min-cov-shorter; rebuild it" >&2; exit 2
  fi
  if [ ${#FAM_REL[@]} -gt 0 ] && [[ "$help" != *'--emit-relations'* ]]; then
    echo "[rustle_pipeline] RUSTLE_FAMILY_RELATIONS=1 but $BIN/rustle mcl-families predates --emit-relations; rebuild it" >&2; exit 2
  fi
  # RUSTLE_REPRESENTATIVE=most-reads|most-junctions (unset = nothing passed: the binary's default, most-reads, the earlier
  # products byte for byte; `most-reads` names that default): rustle mcl-families --representative, which transcript represents each
  # de novo locus (docs/archive/2026-10/PREREG_locus_representative_rule_2026-10-04.md).
  local rep=()
  case "${RUSTLE_REPRESENTATIVE:-}" in
    "") ;;
    most-reads|most-junctions)
      [[ "$help" == *'--representative'* ]] || { echo "[rustle_pipeline] RUSTLE_REPRESENTATIVE is set but $BIN/rustle mcl-families predates --representative; rebuild it" >&2; exit 2; }
      rep=(--representative "$RUSTLE_REPRESENTATIVE") ;;
    *) echo "[rustle_pipeline] RUSTLE_REPRESENTATIVE must be most-reads or most-junctions (got '$RUSTLE_REPRESENTATIVE')" >&2; exit 2 ;;
  esac
  # Edge rule. DEFAULT since 2026-11-09 (user decision; row 1593 PASS on HG002 held-out): `share` = an edge needs one record on
  # which >= half of the fewer-exon locus's exons match an exon of the other (`--min-exon-share`, RUSTLE_MIN_EXON_SHARE,
  # default 0.5), with the coverage gate off (--min-shared-exon-frac 0.0) and MCL inflation RUSTLE_INFLATION (default 2.0).
  # HG002: plain .545/.396 vs the coverage rule's .466/.345; with RUSTLE_SEDEF_BED .703/.355 vs .719/.321.
  # RUSTLE_FAMILY_EDGE_RULE=coverage = the rule before 2026-11-09: RUSTLE_MIN_SHARED_EXON_FRAC=F (r1528; default 0.60) and the
  # binary's inflation (2.8); setting RUSTLE_MIN_SHARED_EXON_FRAC alone also selects it.
  local edge=()
  case "${RUSTLE_FAMILY_EDGE_RULE:-$([ -n "${RUSTLE_MIN_SHARED_EXON_FRAC:-}" ] && echo coverage || echo share)}" in
    share)
      [[ "$help" == *'--min-exon-share'* ]] || { echo "[rustle_pipeline] the default edge rule needs an mcl_families with --min-exon-share; rebuild it (or RUSTLE_FAMILY_EDGE_RULE=coverage)" >&2; exit 2; }
      edge=(--min-shared-exon-frac 0.0 --min-exon-share "${RUSTLE_MIN_EXON_SHARE:-0.5}" --inflation "${RUSTLE_INFLATION:-2.0}") ;;
    coverage)
      case "${RUSTLE_MIN_SHARED_EXON_FRAC:-0.60}" in
        0.[0-9]*|1|1.0) ;;
        *) echo "[rustle_pipeline] RUSTLE_MIN_SHARED_EXON_FRAC must be a fraction 0-1 (got '$RUSTLE_MIN_SHARED_EXON_FRAC')" >&2; exit 2 ;;
      esac
      edge=(--min-shared-exon-frac "${RUSTLE_MIN_SHARED_EXON_FRAC:-0.60}")
      [ -n "${RUSTLE_INFLATION:-}" ] && edge+=(--inflation "$RUSTLE_INFLATION") ;;
    *) echo "[rustle_pipeline] RUSTLE_FAMILY_EDGE_RULE must be share or coverage (got '$RUSTLE_FAMILY_EDGE_RULE')" >&2; exit 2 ;;
  esac
  say "families: edge rule ${edge[*]}"
  # RUSTLE_SEDEF_BED=FILE (SEDEF pairs BED of THIS genome; human CHM13 and gorilla have one, docs/PIPELINE.md, Datasets): SD down-weighting ON at
  # RUSTLE_SD_DOWN_WEIGHT (default 0.25, row 1580 PASS on HG002 held-out, default per user 2026-11-09; 1 = off). Unset = no down-weighting,
  # the same command as before. The factor is always passed, so an older binary cannot fall back to its own default.
  local sd=()
  # the genome's own SEDEF BED as a sidecar, FASTA.sedef.bed, is used when RUSTLE_SEDEF_BED is unset (round-4 audit: SD down-weighting
  # is the default for genomes that have SEDEF, and an unset variable used to drop it silently); RUSTLE_SEDEF_BED= (empty) turns it off
  if [ -z "${RUSTLE_SEDEF_BED+x}" ] && [ -s "$FASTA.sedef.bed" ]; then RUSTLE_SEDEF_BED=$FASTA.sedef.bed; fi
  if [ -n "${RUSTLE_SEDEF_BED:-}" ]; then
    [ -s "$RUSTLE_SEDEF_BED" ] || { echo "[rustle_pipeline] RUSTLE_SEDEF_BED=$RUSTLE_SEDEF_BED: no such non-empty file" >&2; exit 2; }
    [[ "$help" == *'--sd-down-weight-bed'* ]] || { echo "[rustle_pipeline] RUSTLE_SEDEF_BED is set but $BIN/rustle mcl-families predates --sd-down-weight-bed; rebuild it" >&2; exit 2; }
    sd=(--sd-down-weight-bed "$RUSTLE_SEDEF_BED" --sd-down-weight "${RUSTLE_SD_DOWN_WEIGHT:-0.25}")
    say "families: SD down-weighting ${RUSTLE_SD_DOWN_WEIGHT:-0.25} with $RUSTLE_SEDEF_BED"
  elif [ -z "${RUSTLE_SEDEF_BED+x}" ]; then
    say "families: SD down-weighting OFF: there is no $FASTA.sedef.bed (name the genome's SEDEF table in RUSTLE_SEDEF_BED; RUSTLE_SEDEF_BED= turns it off without this line)"
  fi
  # an earlier run's copy table must not survive a run that writes none (a binary older than the copy table): assign would read it
  rm -f "$OUT".fam.copies.{tsv,fa,regions,merged.tsv} "$OUT".fam.base.copies.{tsv,fa,regions} "$OUT.fam.sdcore.tsv" \
        "$OUT.fam.strict.copies.tsv" "$OUT.fam.tier97.copies.tsv" "$OUT".proteins.pf.* "$OUT".fam.{links,linked}.tsv{,.tmp}
  # threads: JOB_THREADS (the all-vs-all is ~98% of this stage; A119b 72 threads 410 s, the same families as 12 threads, 2026-11-09)
  local fth=$MM_THREADS
  # the family tables of the steps after MCL: a run that skips or fails one must not leave the earlier run's ids for famgtf / members
  rm -f "$OUT".fam.{unspliced,mingled,copies.mingled,links,linked}.tsv
  # speed 2026-12-18 (gate10): famreps aligns largely the windows this run aligns. With a gate build that keeps its DP calls
  # (MM_DPM_SAVE / MM_DPM_LOAD) famreps starts after this run's alignment, with all of its threads and the calls loaded
  # (human: its CPU about halves, same PAF; the three all-vs-alls end 102 -> 88 s on the captures). RUSTLE_FAMREPS_MEMO=0 = side by side, as before.
  local dpm=() n; rm -f "$OUT".fam.dpm*
  n=$(mm_gate_n); if [ "${RUSTLE_FAMREPS_MEMO:-1}" != 0 ] && famreps_can && [ "${n:-0}" -ge 10 ]; then dpm=(env "MM_DPM_SAVE=$OUT.fam.dpm"); RP_FAMREPS_BG=
  else famreps_start $((fth / 2)); [ -z "$RP_FAMREPS_BG" ] || fth=$((fth - fth / 2)); fi
  # the unspliced members' own alignment needs the GTF and the genome only: it starts here, the join waits for the copy table
  local ump_pid=""; rm -rf "$OUT.fam.unspliced.d"
  if [ "${RUSTLE_UNSPLICED_MEMBERS:-1}" = 1 ] && [ -s "$FAM_GTF" ] && [ "$LOW_MEM" != 1 ]; then
    rs_run unspliced-members "$FAM_GTF" "$FASTA" - "$OUT" "$THREADS" > "$OUT.fam.unspliced.prep.log" 2>&1 & ump_pid=$!
  fi
  say "families: $fth threads"
  ${dpm[@]+"${dpm[@]}"} "$BIN/rustle" mcl-families --from-gtf "$FAM_GTF" --fasta "$FASTA" --threads "$fth" \
    --min-exonic-bp 1 "${edge[@]}" "${copies[@]}" "${FAM_EXTRA[@]}" "${FAM_REL[@]}" "${FAM_COV[@]}" "${rep[@]}" "${sd[@]}" --out "$OUT.fam" > "$OUT.families.log" 2>&1 \
    || { local rc=$?; rm -f "$OUT".fam.dpm*; [ -z "$ump_pid" ] || kill_tree "$ump_pid"; [ -z "${RP_FAMREPS_BG:-}" ] || kill_tree "$RP_FAMREPS_BG"; echo "[rustle_pipeline] families: mcl_families failed (exit $rc, see $OUT.families.log)" >&2; exit "$rc"; }   # said here: under set -e the stage ended without a word, and inside `if ! ( ... )` it did not end at all
  [ ${#dpm[@]} = 0 ] || famreps_start "$fth" "$OUT.fam.dpm"   # no table (an alignment taken from the cache): famreps aligns as before
  # without minimap2-gate on PATH (or RUSTLE_MINIMAP2) every locus pair is aligned: same families, ~5x the wall (audit round 1)
  if grep -q 'has no --gate' "$OUT.families.log"; then
    say "families: WARNING no minimap2-gate on PATH: every pair was aligned (~5x slower); build it with tools/minimap2_gate/build.sh"
  fi
  say "families: $(awk 'NR>1' "$OUT.fam.clusters.tsv" | cut -f1 | sort -u | wc -l) clusters ($OUT.fam.clusters.tsv)"
  if [ ${#copies[@]} -gt 0 ]; then
    say "families: $(awk 'NR>1' "$OUT.fam.copies.tsv" | wc -l) copies (locus representatives) in $(awk 'NR>1' "$OUT.fam.copies.tsv" | cut -f1 | sort -u | wc -l) families ($OUT.fam.copies.tsv)"
  fi
  if [ ${#FAM_REL[@]} -gt 0 ]; then
    say "families: relations $(awk 'NR>1' "$OUT.fam.relations.tsv" | wc -l) split transcripts, $(awk -F'\t' 'NR>1 && $14=="cover"' "$OUT.fam.relations.tsv" | wc -l) cover, $(awk 'NR>1' "$OUT.fam.members_by_locus.tsv" | wc -l) members by locus ($OUT.fam.relations.tsv, $OUT.fam.members_by_locus.tsv)"
  fi
  if [ ${#FAM_EXTRA[@]} -gt 0 ]; then
    say "families: container $(awk -F'\t' '$1=="blocks"{b=$2} $1=="accessory_blocks"{a=$2} $1=="family_relations_directed"{r=$2} END{print b" blocks, "a" accessory, "r" directed family relations"}' "$OUT.fam.container_summary.tsv") ($OUT.fam.container.tsv)"
  fi
  # extra representatives for genes with no locus of their own (stage_famreps; default since 2026-11-13, RUSTLE_FAMREPS=0 = off)
  if [ "${RUSTLE_FAMREPS:-1}" != 0 ] && [ -s "$OUT.fam.copies.tsv" ] && [ -s "$OUT.fam.copies.fa" ]; then stage_famreps
  elif [ -n "${RP_FAMREPS_BG:-}" ]; then wait "$RP_FAMREPS_BG" || true; RP_FAMREPS_BG=; fi   # no copy table: the side run's result is not used
  family_wise   # RUSTLE_FAMILY_MEMBERS=dna: before the labels below, which read the final copy table
  # Which members are COPIES (user 2026-12-06; RUSTLE_COPY_LABEL=0 = off): PREFIX.fam.copy_label.tsv, one row per member of
  # the final table. A member is a copy when another member of its family covers >= RUSTLE_COPY_COVER (0.8) of the shorter
  # of the two at identity >= RUSTLE_COPY_IDENTITY (0.995 since 2026-12-22, user, where reads start to confuse paralogs, row 2608; 0.90 before): `copy` = as a locus and as a transcript, `copy_locus`,
  # `copy_transcript` = one of them, `member` = neither (in the family, not called a copy). A label, nothing is removed;
  # the bars are a description's (`rustle copy-label`), not a tested rule. A side table: a failure leaves the rest complete.
  # speed audit 2026-12-07: the unspliced members (below) read the same final table and write only their own files, so they
  # start here and run beside the copy labels and sd_core; their lines are printed at their old place
  # the loci FASTA (hundreds of MB) and the gate table were inputs of the all-vs-all only: nothing reads them again, and the
  # alignment cache is keyed on the FASTA's bytes as they were written (file census of the speed audit, 2026-12-07)
  # RUSTLE_KEEP_INTERMEDIATES=1 keeps them and PREFIX.fam.unspliced.d
  [ "${RUSTLE_KEEP_INTERMEDIATES:-0}" = 1 ] || rm -f "$OUT.fam.loci.fa" "$OUT.fam.loci.gate.tsv"
  local um_pid=""
  if [ "${RUSTLE_UNSPLICED_MEMBERS:-1}" = 1 ] && [ -s "$FAM_GTF" ] && [ -s "$OUT.fam.copies.tsv" ]; then
    { while [ -n "$ump_pid" ] && kill -0 "$ump_pid" 2>/dev/null; do sleep 0.2; done; rm -f "$OUT.fam.unspliced.prep.log"
      { rs_run unspliced-members "$FAM_GTF" "$FASTA" "$OUT.fam.copies.tsv" "$OUT" "$THREADS" && { [ "${RUSTLE_KEEP_INTERMEDIATES:-0}" = 1 ] || rm -rf "$OUT.fam.unspliced.d"; }; } > "$OUT.fam.unspliced.log" 2>&1 \
      && say "families: $(tail -1 "$OUT.fam.unspliced.log") -> $OUT.fam.mingled.tsv" \
      || say "families: WARNING the unspliced members failed (see $OUT.fam.unspliced.log); every other product is complete"; } 2> "$OUT.fam.unspliced.bg" & um_pid=$!
  fi
  # RUSTLE_COPY_PARTNER_PSV=1 (OPT-IN, row 2611; not RUSTLE_COPIES_PSV, the read test of stage copies): columns psv_partner, psv, psv_indel =
  # the closest copy by transcript and the PSVs / indels between the two. A read leads by about 5 points per PSV it covers.
  rm -f "$OUT.fam.copy_label.tsv"
  if [ "${RUSTLE_COPY_LABEL:-1}" != 0 ] && [ -s "$OUT.fam.copies.tsv" ] && [ -s "$OUT.fam.copies.fa" ]; then
    if rs_run copy-label "$OUT" "$OUT.fam.copy_label.tsv" --cover "${RUSTLE_COPY_COVER:-0.8}" --identity "${RUSTLE_COPY_IDENTITY:-0.995}" --threads "$MM_THREADS" $([ "${RUSTLE_COPY_PARTNER_PSV:-0}" = 0 ] || echo --psv) > "$OUT.fam.copy_label.log" 2>&1; then
      say "families: $(tail -1 "$OUT.fam.copy_label.log" | sed 's/^copy_label: //')"
    else say "families: the copy labels FAILED (see $OUT.fam.copy_label.log); every other product is complete"; rm -f "$OUT.fam.copy_label.tsv" "$OUT.fam.copy_label.tsv.tmp"; fi
  fi
  # sd_core label on the final copy table (stage_sdcore; default since 2026-11-15, user, whenever the genome has a SEDEF BED;
  # RUSTLE_SDCORE=0 = off). A side table: a failure is reported and leaves the families output complete.
  # Row 1756: flagged pairs are enriched for true pairs, NOT confirmed (HG002 0.795 true against its 0.90 bar).
  if [ "${RUSTLE_SDCORE:-1}" != 0 ] && [ -n "${RUSTLE_SEDEF_BED:-}" ] && [ -s "$OUT.fam.copies.tsv" ]; then
    ( stage_sdcore ) || say "families: sdcore wrote no $OUT.fam.sdcore.tsv (see $OUT.fam.sdcore.log); every other product is complete"
  fi
  # unspliced relatives (row 1995, with RUSTLE_UNSPLICED_RELATIVES=1): each is joined to the family of the gene its reads are spliced
  # like -> $OUT.fam.links.tsv, $OUT.fam.linked.tsv (`rustle relative-links`). The tables above are not changed.
  if [ "$FAM_GTF" != "$OUT.fam.input.gtf" ] && [ -s "$OUT.gtf" ] && [ -s "$OUT.fam.copies.tsv" ] && grep -q 'relative_of "' "$OUT.gtf"; then
    rs_run relative-links "$OUT.gtf" "$OUT.fam.copies.tsv" "$OUT" > "$OUT.fam.links.log" 2>&1 \
      && say "families: $(tail -1 "$OUT.fam.links.log") -> $OUT.fam.linked.tsv" \
      || say "families: WARNING the relative links failed (see $OUT.fam.links.log); every other product is complete"
  fi
  # unspliced members (rows 2008 / 2009; DEFAULT since 2026-11-30, user; RUSTLE_UNSPLICED_MEMBERS=0 = off): a single-exon locus whose sequence
  # runs across >= 2 exon junctions of a spliced locus with the intron absent joins that locus's family as a leaf (no two families merge)
  # -> $OUT.fam.unspliced.tsv, $OUT.fam.mingled.tsv (`rustle unspliced-members`). The tables above are not changed.
  if [ -n "$um_pid" ]; then wait "$um_pid" || true; cat "$OUT.fam.unspliced.bg" >&2; rm -f "$OUT.fam.unspliced.bg"; fi
}
# catalog: LEGACY (2026-09-25). gw_family_catalog's copy catalog (primaries only, span-aware POA collapse, exon-sum k11
# edges, gamma-quasi-clique) was the copies roster before the families stage wrote its own copy table; kept runnable for
# comparison and for the runs made with it. The default de novo family definition is the families stage.
stage_catalog() {
  say "catalog: gw_family_catalog on $BAM"
  # speed audit 2026-12-07: the catalog's projection alignments (minimap2 -x splice against the genome, which indexes the FASTA
  # on every call) take the driver's splice index when a current one of this genome is on disk. Measured on mouse, 400
  # queries, with and without --cs: the PAF is byte-identical, 104 -> 28 s per call. Only the 8 Gbp index of the default
  # profile (the same parts as the FASTA run); RUSTLE_PROJECT_MMI set by the caller is left alone.
  local pmmi=${INDEX:-$(index_path)}
  if [ -z "${RUSTLE_PROJECT_MMI:-}" ] && [ "$LOW_MEM" = 0 ] && [ "$INDEX_GB" = 8 ] && [[ "$pmmi" == *.mmi ]] && [ -s "$pmmi" ] \
     && [ "$(cat "$pmmi.key" 2>/dev/null)" = "$(index_key)" ]; then export RUSTLE_PROJECT_MMI="$pmmi"; say "catalog: projection against $pmmi"; fi
  if [ "$PIECEWISE" = 1 ]; then
    [ "$CACHE" = 1 ] || { echo "catalog --piecewise keeps its pieces in PREFIX.cache: add --debug" >&2; exit 2; }
    local rc=0
    echo "=== [rustle_pipeline] $(date '+%F %T') catalog --piecewise --max-pieces $MAX_PIECES --budget-s $BUDGET_S --piece-records $PIECE_RECORDS" >> "$OUT.catalog.log"
    env "${INSPECT_CAT[@]}" "$BIN/rustle" gw-family-catalog --bam "$BAM" --fasta "$FASTA" --threads "$THREADS" --out "$OUT.cat" \
      --piecewise --max-pieces "$MAX_PIECES" --budget-s "$BUDGET_S" --piece-records "$PIECE_RECORDS" ${PIECE:+--piece "$PIECE"} \
      >> "$OUT.catalog.log" 2>&1 || rc=$?
    if [ "$rc" = 75 ]; then
      say "catalog: $(grep -oE '[0-9]+ of [0-9]+ pieces cached[^;]*|all-vs-all aligner stopped with its progress kept' "$OUT.catalog.log" | tail -1); call again to continue (exit 75)"
      exit 75
    fi
    [ "$rc" = 0 ] || { say "catalog failed (exit $rc), see $OUT.catalog.log"; exit "$rc"; }
  else
    env "${INSPECT_CAT[@]}" "$BIN/rustle" gw-family-catalog --bam "$BAM" --fasta "$FASTA" --threads "$THREADS" --out "$OUT.cat" > "$OUT.catalog.log" 2>&1
  fi
  say "catalog: $(awk 'NR>1' "$OUT.cat.copies.tsv" | wc -l) copies in $(awk 'NR>1 && $2>=2' "$OUT.cat.families.tsv" | wc -l) multi-copy families"
}
# candidates (missing; spec docs/superpowers/specs/2026-10-02-missing-candidates-design.md §4, §7; OPT-IN since 2026-10-02, ruling R14:
# its pre-registered acceptance, Amendment 12, FAILED, docs/archive/2026-10/MISSING_CANDIDATES_ACCEPTANCE_2026-10-02.md; the re-run, Amendment 13,
# passed, but its no-deletion control, Amendment 14, failed, so the 2026-10-03 default flip was reverted,
# docs/archive/2026-10/MISSING_CANDIDATES_CONTROL_A14_2026-10-03.md — naming the stage runs it, `all` runs it only with --candidates, and assign
# and flag use its products only with --candidates): candidate_copies turns each family's read net (reads with a record on its
# copies, plus the unmapped and the poorly placed reads >= 300 bp that align, map-ont, over >= 50% of their length at
# de <= 0.20 to the run's net reads or copies: Amendment 13b) into read clusters at --delta, one consensus per cluster on its
# structurally central member (Amendments 13d/13e), and candidate copies (clusters beyond delta of every reference locus,
# merged by the significance test, flagged with >= 6 reads), each represented by the exon union of its clusters ->
# PREFIX.cand.{candidates.tsv,contigs.fa,nets.fa,...}. With a flagged candidate: `rustle candidate-augment` writes PREFIX.aug.{fa,copies.tsv,copies.fa,regions.txt,
# families.txt} (each candidate a contig `cand_<family>_<k>` of PREFIX.aug.fa and a `member_status candidate` row of its
# family), and the reads of the candidate families (PREFIX.cand.nets.fa, every read of each such family's net) are
# realigned to PREFIX.aug.fa with the pipeline's own minimap2 flags -> PREFIX.aug.bam, the reads `assign --candidates` gives
# those families. That realignment is the placement of the candidates' reads (ruling R13): a read whose best alignment is on
# a candidate contig lands there (the fixture: all 60 reads of the deleted copy, MAPQ 60). An earlier run's PREFIX.aug.* are
# removed first, so a run without a flagged candidate leaves none behind. PREFIX.aug.fa is a whole-genome copy that minimap2
# indexes again on every run (about 400 s and 19 GB on a human genome).
stage_candidates() {
  [ -n "$INDEX" ] || { echo "candidates needs --index (splice .mmi of the primary genome)" >&2; exit 2; }
  [ -s "$OUT.fam.copies.tsv" ] || { echo "candidates needs $OUT.fam.copies.tsv (run the families stage)" >&2; exit 2; }
  rm -f "$OUT".aug.{fa,fa.fai,copies.tsv,copies.fa,regions.txt,families.txt,bam,bam.bai,mm2.log} "$OUT".cand.candidates.tsv
  if [ "$(awk 'NR > 1 && NF' "$OUT.fam.copies.tsv" | wc -l)" = 0 ]; then
    say "candidates: $OUT.fam.copies.tsv lists no copy (no family): nothing to do"; return 0
  fi
  say "candidates: candidate_copies on $OUT.fam.copies.tsv (delta $DELTA, at most $CAND_MAX reads per family)"
  "$BIN/rustle" candidate-copies --bam "$BAM" --fasta "$FASTA" --copies "$OUT.fam.copies.tsv" --copies-fa "$OUT.fam.copies.fa" \
    --index "$INDEX" --delta "$DELTA" --max-reads "$CAND_MAX" --threads "$THREADS" --out "$OUT.cand" > "$OUT.candidates.log" 2>&1 \
    || { local rc=$?; say "candidates: candidate_copies failed (exit $rc), see $OUT.candidates.log"; exit "$rc"; }
  local n
  n=$(awk -F'\t' 'NR>1 && $5==1' "$OUT.cand.candidates.tsv" | wc -l)
  say "candidates: $n flagged candidate copies in $(awk -F'\t' 'NR>1 && $5==1' "$OUT.cand.candidates.tsv" | cut -f1 | sort -u | wc -l) families ($OUT.cand.candidates.tsv)"
  [ "$n" -gt 0 ] || return 0
  "$BIN/rustle" candidate-augment --fasta "$FASTA" --copies "$OUT.fam.copies.tsv" --copies-fa "$OUT.fam.copies.fa" \
    --regions "$OUT.fam.copies.regions" --cand "$OUT.cand" --out "$OUT.aug" || exit $?
  rs_run fasta-index "$OUT.aug.fa"
  say "candidates: realigning the $(grep -c '^>' "$OUT.cand.nets.fa") reads of the candidate families to $OUT.aug.fa"
  if ! "${RUSTLE_MINIMAP2:-minimap2}" -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes -t "$THREADS" "$OUT.aug.fa" "$OUT.cand.nets.fa" 2> "$OUT.aug.mm2.log" \
       | rs_run bam-sort "$OUT.aug.bam" --threads "$THREADS" > /dev/null; then
    say "candidates: the patch realignment failed, see $OUT.aug.mm2.log"; rm -f "$OUT.aug.bam" "$OUT.aug.bam.bai"; exit 1
  fi
  say "candidates: $OUT.aug.bam: $(rs_run bam-contigs "$OUT.aug.bam" --primary | awk -F'\t' 'FILENAME == ARGV[1] { if (FNR > 1 && $5 == 1) c[$2] = 1; next } { n += $3; if ($1 in c) k += $3 } END { print n + 0 " primary records, " k + 0 " of them on a candidate contig" }' "$OUT.cand.candidates.tsv" -)"
}
# assign (copies): per-read copy assignment on the families' copy table (PREFIX.fam.copies.tsv/.fa, the default families output),
# swept over PREFIX.regions.txt (fam_regions). With --candidates and flagged candidates (PREFIX.aug.families.txt from the
# candidates stage of this families run): assign_with_candidates; candidate products present without --candidates are not
# used (one line says so). --legacy-catalog: the legacy catalog PREFIX.cat.* over whole contigs, as the stage ran before
# 2026-10-02. The three helpers are defined inside the stage: only it uses them.
# copies (register 1903): the family report of this run. Reads PREFIX.gtf (or the families' GTF) and PREFIX.fam.copies.tsv only.
stage_copies() {
  # RUSTLE_COPIES_EXTEND=1: the multi-copy extension first (near-tied multimappers seed the copies, floor-1 rescue inside families)
  # then the provenance test (register 1905 / 1906): a locus keeps its transcripts only when the EM over the tied reads leaves
  # it >= RUSTLE_COPIES_MIN_EM reads (unset = 1 since 2026-11-27, row 1991: family copies with two reads were lost at 2) -> PREFIX.copies.gtf (+ PREFIX.copies.em.tsv). The stage's own tie tables are not needed for it.
  # Default since 2026-11-22 (user: "lets readd it by default"); RUSTLE_COPIES_EXTEND=0 turns it off.
  # RUSTLE_COPIES_EM_WEIGHT (default 1, user 2026-11-23, register 1921): alignment scores inside the EM; 0 = counts-only. A failure of the extension
  # is reported and leaves the family report on the base assembly: it never fails the stage (or `all`).
  # RUSTLE_COPIES_SHARES=1 (opt-in, 2026-11-25): PREFIX.copies.shares.tsv.gz = per tied read, the share the EM gives each candidate locus.
  local ext=${RUSTLE_COPIES_EXTEND:-1}
  # removed whatever happens below (audit 2026-12-03: with the extension off or failed, the files of an earlier run stayed)
  rm -f "$OUT.copies.gtf" "$OUT.copies.em.tsv" "$OUT.copies.rescue_unsupported.gtf" "$OUT.copies.shares.tsv.gz" "$OUT.copies.primary.gtf" "$OUT.copies.tied.gtf" "$OUT.copies.layers.tsv" \
        "$OUT.copies.sequences.tsv" "$OUT.copies.psv.tsv" "$OUT.copies.read_class.tsv.gz" "$OUT.copies.read_class.loci.tsv" \
        "$OUT.copies.merged_counts.tsv" "$OUT.copies.group_counts.tsv" "$OUT.copies.clusters.tsv" "$OUT.copies.cluster_loci.tsv" "$OUT.copies.family_expression.tsv" "$OUT.copies.sequences.editing.tsv" "$OUT.copies.sequences.skipped.tsv"
  # Reads per group of near-identical copies (DEFAULT, user 2026-12-23, rows 2613 / 2615; RUSTLE_COPIES_GROUP_COUNTS=0 = off). Known amounts,
  # four apes: groups within 10 % 0.95 on the reads' own genome, 0.82 on another haplotype; each copy alone 0.33 / 0.18. Never fails the stage.
  # It needs the family table and the BAM alone, so it runs beside the steps below (audit 2026-12-24); with RUSTLE_COPIES_EXPRESSED=1 it
  # reads their tie table and runs at the end, as under --low-mem.
  group_counts() {
    local gc_ex=(); [ "${RUSTLE_COPIES_GROUP_COUNTS:-1}" = 1 ] && [ -n "${BAM:-}" ] && [ -s "$OUT.fam.copies.tsv" ] && [ -s "$OUT.fam.copies.fa" ] || return 0
    if [ "${RUSTLE_COPIES_EXPRESSED:-0}" = 1 ]; then
      if [ "$ext" = 1 ] && [ -s "$OUT.copies.ties.tsv.gz" ]; then gc_ex=(--expressed "$OUT.copies.ties.tsv.gz"); else say "copies: RUSTLE_COPIES_EXPRESSED needs the tie table of the extension; the group counts are written without it"; fi
    fi
    if rs_run group-counts "$OUT.fam.copies.tsv" "$OUT.fam.copies.fa" "$BAM" "$OUT.copies.group_counts.tsv" --threads "$JOB_THREADS" ${gc_ex[@]+"${gc_ex[@]}"} > "$OUT.copies.group_counts.log" 2>&1; then say "copies: $(tail -1 "$OUT.copies.group_counts.log" | sed 's/^group_counts: //')"
    else say "copies: the group counts FAILED (see $OUT.copies.group_counts.log); no other product is affected"; rm -f "$OUT.copies.group_counts.tsv"; fi
  }
  local gc_pid="" rg_pid=""
  if [ "$LOW_MEM" = 0 ] && [ "${RUSTLE_COPIES_EXPRESSED:-0}" != 1 ]; then group_counts & gc_pid=$!; fi
  if [ "$ext" = 1 ]; then
    local tab=$OUT.molecules.tsv; [ -s "$tab" ] || tab=$BAM.as_table.tsv
    local copies_sh=() copies_pl=() copies_ti=()   # optional paths as arrays: a prefix with a space stays one word
    [ "${RUSTLE_COPIES_SHARES:-0}" != 1 ] || [ "${RUSTLE_COPIES_EM_WEIGHT:-1}" = 0 ] || copies_sh=(--shares "$OUT.copies.shares.tsv.gz")
    # speed audit 2026-12-07 (round 4): the naming step of the merged counts (the annotation parse, 11-20 s) starts beside the
    # EM filter, on PREFIX.multicopy.gtf: in label mode the filter drops nothing, so every locus of PREFIX.copies.gtf has the same
    # exons there and gets the same name. With RUSTLE_COPIES_DROP=1 it starts after the filter, on PREFIX.copies.gtf, as before.
    local mcn_pid="" mc_names="$OUT.copies.locus_names.tsv"; rm -f "$mc_names"
    mcn_start() {
      [ -z "$mcn_pid" ] && [ "${RUSTLE_COPIES_MERGED_COUNTS:-1}" != 0 ] && [ "${RUSTLE_COPIES_READ_CLASS:-1}" = 1 ] && [ -n "${NAMES:-${GFF:-}}" ] && [ "$LOW_MEM" = 0 ] || return 0
      rs_run merged-names "$1" "${NAMES:-${GFF:-}}" "$mc_names" > "$OUT.copies.merged_counts.names.log" 2>&1 & mcn_pid=$!
    }
    mcn_stop() { [ -z "$mcn_pid" ] || { kill_tree "$mcn_pid"; wait "$mcn_pid" 2>/dev/null; mcn_pid=""; rm -f "$mc_names" "$mc_names.tmp" "$OUT.copies.merged_counts.names.log"; }; }
    if [ "${RP_MULTICOPY_DONE:-0}" = 1 ]; then say "copies: multi-copy extension taken from the run beside families ($OUT.multicopy.gtf)"; fi
    if [ "${RP_MULTICOPY_DONE:-0}" != 1 ] && ! ( RUSTLE_MULTICOPY_EQ=${RUSTLE_MULTICOPY_EQ:-0} stage_multicopy ); then
      say "copies: the multi-copy extension FAILED (see $OUT.multicopy.log); the report is on $OUT.gtf"; ext=0
    elif [ "${RUSTLE_COPIES_DROP:-0}" = 1 ] || mcn_start "$OUT.multicopy.gtf"; ! rs_run em-label "$OUT.multicopy.gtf" "$BAM" "$tab" "$OUT.copies.tmp" --min-em "${RUSTLE_COPIES_MIN_EM:-1}" --weighted "${RUSTLE_COPIES_EM_WEIGHT:-1}" $([ "${RUSTLE_COPIES_DROP:-0}" != 1 ] || echo --drop) ${copies_sh[@]+"${copies_sh[@]}"} --ties "$OUT.copies.ties.tsv.gz" --threads "$JOB_THREADS" > "$OUT.copies.em.log" 2>&1; then
      say "copies: the provenance test FAILED (see $OUT.copies.em.log); the report is on $OUT.gtf"; rm -f "$OUT.copies.tmp".*; ext=0; mcn_stop
    else
      mv -f "$OUT.copies.tmp.gtf" "$OUT.copies.gtf"; mv -f "$OUT.copies.tmp.em.tsv" "$OUT.copies.em.tsv"
      say "copies: $(tail -1 "$OUT.copies.em.log" | sed 's/ -> .*//') -> $OUT.copies.gtf"
      # RUSTLE_COPIES_SEQUENCES=1 (opt-in, register 1926): IsoCon's test on the tied reads of each group of copies the reference
      # cannot separate -> PREFIX.copies.sequences.tsv and the column tied_sequences of the report. Never fails the stage.
      # RUSTLE_COPIES_EDITING (DEFAULT 2 since 2026-12-01, user; 0 = off; rows 2011 / 2014-2017): RNA editing. A sequence that differs from another of its locus and
      # isoform only at >= 2 A>G sites on the transcript strand joins it; the sites go to PREFIX.copies.sequences.editing.tsv.
      rm -f "$OUT.copies.sequences.tsv"
      if [ "${RUSTLE_COPIES_SEQUENCES:-0}" = 1 ]; then
        if [ ! -s "${FASTA:-}" ]; then say "copies: RUSTLE_COPIES_SEQUENCES needs --fasta; skipped"
        elif ! rs_run recurrence-test "$OUT.multicopy.gtf" "$BAM" "$tab" "$FASTA" "$OUT.copies.sequences.tsv" --threads "$JOB_THREADS" --editing "${RUSTLE_COPIES_EDITING:-2}" --ties "$OUT.copies.ties.tsv.gz" > "$OUT.copies.sequences.log" 2>&1; then
          say "copies: the sequence test FAILED (see $OUT.copies.sequences.log); the report has no tied_sequences column"; rm -f "$OUT.copies.sequences.tsv" "$OUT.copies.sequences.tsv.tmp"
        else say "copies: $(tail -1 "$OUT.copies.sequences.log" | sed 's/ -> .*//') -> $OUT.copies.sequences.tsv"; fi
      fi
      # RUSTLE_COPIES_PSV (unset = 1 since 2026-12-07, user; 0 = off; row 2206): the per-copy test at distinguishing bases ->
      # PREFIX.copies.psv.tsv and the columns psv_label / psv_supported of the report. Never fails the stage.
      # audit 2026-12-13: the provenance pass (see below) starts here, beside the sequence label too: it reads nothing of it
      local prov_pid=""
      if [ "${RUSTLE_COPIES_SUPPORT:-1}" = 1 ] && [ "$LOW_MEM" = 0 ]; then ( RP_PROV_TIES=$OUT.copies.ties.tsv.gz; stage_provenance ) > "$OUT.copies.support.log" 2>&1 & prov_pid=$!; fi
      # 2026-12-22: the support tag (with the rescue rule) now runs right below, before the read classes and the merged counts,
      # so the pass is only beside the sequence label (row 2500's 6 s on human given back).
      # RUSTLE_COPIES_SUPPORT (unset = 1, user 2026-11-25, register 1952; 0 = off): every transcript line of PREFIX.copies.gtf gets
      # support "primary" (a primary alignment has its intron chain) or "tied_only" (none: it rests on near-tied secondary
      # alignments alone). A tag, nothing is dropped. Row 1952: on planted reads the tied_only transcripts are 0% exact at 60
      # reads per copy, and the primary ones have isoform precision 0.80-0.82 at the same recall (whole mode 0.65).
      # It runs the provenance pass (stage `provenance`, one more pass over the BAM; its tables are written as that stage
      # writes them) and `rustle support-tier`. A failure is reported and leaves PREFIX.copies.gtf without the tag.
      # Layers (user 2026-11-25): layer "primary" = >= 2 primary alignments carry the chain (it stands without tied reads)
      # Since 2026-11-26 (user) a CONTESTED primary (its read has a rival within 10 ms: placed by the aligner's tie-break)
      # does not count: it is treated like a tied secondary, and its number is written as contested_primaries.
      # -> PREFIX.copies.primary.gtf, the primaries-only product; "tied_support" (1 primary, tied reads lifted it over the
      # floor) and "tied_only" -> PREFIX.copies.tied.gtf, what the near-tied multimappers add; PREFIX.copies.layers.tsv = per layer
      # transcripts, loci and labels, and of the near-tied reads how many each layer carries and how many nothing carries.
      case "${RUSTLE_COPIES_SUPPORT:-1}" in
        0) ;;
        1) [ ! -s "$OUT.copies.ties.tsv.gz" ] || copies_ti=(--ties "$OUT.copies.ties.tsv.gz")
           local copies_ru=(); [ "${RUSTLE_RESCUE_OWN_READ:-1}" = 0 ] || copies_ru=(--rescue-unsupported "$OUT.copies.support.tmp.rescue_unsupported.gtf")
           if { if [ -n "$prov_pid" ]; then wait "$prov_pid"; else ( RP_PROV_TIES=$OUT.copies.ties.tsv.gz; stage_provenance ) > "$OUT.copies.support.log" 2>&1; fi; } \
              && SUPPORT_TIER_SCORE_FILES=0 rs_run support-tier "$OUT.copies.gtf" "$OUT.provenance.transcripts.tsv" "$OUT.copies.support.tmp" --reads "$OUT.provenance.reads.tsv.gz" ${copies_ti[@]+"${copies_ti[@]}"} ${copies_ru[@]+"${copies_ru[@]}"} >> "$OUT.copies.support.log" 2>&1; then
             mv -f "$OUT.copies.support.tmp.gtf" "$OUT.copies.gtf"; mv -f "$OUT.copies.support.tmp.primary.gtf" "$OUT.copies.primary.gtf"
             mv -f "$OUT.copies.support.tmp.tied.gtf" "$OUT.copies.tied.gtf"; mv -f "$OUT.copies.support.tmp.layers.tsv" "$OUT.copies.layers.tsv"; [ ${#copies_ru[@]} = 0 ] || mv -f "$OUT.copies.support.tmp.rescue_unsupported.gtf" "$OUT.copies.rescue_unsupported.gtf"; rm -f "$OUT.copies.support.tmp".*
             say "copies: $(tail -1 "$OUT.copies.support.log" | sed 's/ -> .*//') (attributes support, primary_reads, layer in $OUT.copies.gtf; layers $OUT.copies.primary.gtf, $OUT.copies.tied.gtf; summary $OUT.copies.layers.tsv)"
             # RUSTLE_RESCUE_OWN_READ (DEFAULT 1 since 2026-12-21, user, rows 2573 / 2582; 0 = the product before): a transcript of the one-read
             # rescue (multicopy_rescue) stays in PREFIX.copies.gtf only when >= 1 uncontested primary read shows its chain
             # (primary_reads >= 1); the others go to PREFIX.copies.rescue_unsupported.gtf (and leave PREFIX.copies.tied.gtf). Read origins
             # on three individuals: 0.67-0.81 of the kept ones are real against 0.21-0.41 of all rescued; planted reads: the rescue
             # then adds no false copy. The family report after this point reads the filtered file.
             # Since 2026-12-22 the binary applies it (`--rescue-unsupported`) and the tag runs BEFORE the read classes, the PSV
             # column and the merged counts, so those tables and PREFIX.copies.layers.tsv are made without the moved transcripts;
             # PREFIX.copies.em.tsv loses the loci left without a transcript.
             # shortcut: the tables of stage `provenance` (PREFIX.provenance.*) and the tie table still list the moved transcripts, the tag is made from them; filter them too if a reader of those tables needs it
             if [ ${#copies_ru[@]} != 0 ]; then
               awk -F'\t' 'NR == FNR { if (match($9, /gene_id "[^"]+"/)) g[substr($9, RSTART + 9, RLENGTH - 10)] = 1; next } FNR == 1 || ($1 in g)' "$OUT.copies.gtf" "$OUT.copies.em.tsv" > "$OUT.copies.own.tmp" && mv -f "$OUT.copies.own.tmp" "$OUT.copies.em.tsv"
               say "copies: RUSTLE_RESCUE_OWN_READ: $(grep -c "$(printf '\ttranscript\t')" "$OUT.copies.rescue_unsupported.gtf") rescued transcripts without an uncontested read of their own moved to $OUT.copies.rescue_unsupported.gtf"
             fi
           else rm -f "$OUT.copies.support.tmp".*; say "copies: the support tag FAILED (see $OUT.copies.support.log); $OUT.copies.gtf has no support attribute"; fi ;;
        *) echo "[rustle_pipeline] RUSTLE_COPIES_SUPPORT must be 0 or 1 (got '$RUSTLE_COPIES_SUPPORT')" >&2; exit 2 ;;
      esac
      # RUSTLE_RESCUE_GROUP (DEFAULT 1 since 2026-12-22, user, rows 2591 / 2592; 0 = off): each rescued transcript left in
      # PREFIX.copies.gtf gets rescue_group "GENE,..." = the assembled loci its reads also align to ("." = none), and
      # PREFIX.copies.rescue_groups.tsv lists them. Read origins on five individuals: "this locus is expressed" is true for
      # 0.64-0.81 of these transcripts, "this locus or one of its group" for 0.92-0.96. One pass over the BAM for the reads'
      # other alignments (`rustle rescue-group`). Never fails the stage.
      rm -f "$OUT.copies.rescue_groups.tsv"
      if [ "${RUSTLE_RESCUE_GROUP:-1}" = 1 ] && grep -q 'multicopy_rescue' "$OUT.copies.gtf"; then
        rescue_group() {
          if rs_run rescue-group "$OUT.copies.gtf" "$BAM" "$OUT.copies.gtf" "$OUT.copies.rescue_groups.tsv" "$JOB_THREADS" > "$OUT.copies.rescue_group.log" 2>&1; then say "copies: $(tail -1 "$OUT.copies.rescue_group.log" | sed 's/^rescue_group: //')"
          else say "copies: the rescue groups FAILED (see $OUT.copies.rescue_group.log); $OUT.copies.gtf has no rescue_group attribute"; rm -f "$OUT.copies.rescue_groups.tsv" "$OUT.copies.rescue_groups.tsv.tmp" "$OUT.copies.gtf.tmp"; fi
        }
        # beside the read classes and the merged counts: it adds one attribute by a rename, which they do not read
        if [ "$LOW_MEM" = 0 ]; then rescue_group & rg_pid=$!; else rescue_group; fi
      fi
      rm -f "$OUT.copies.psv.tsv"
      local psv_pid="" psv_rc=()
      # audit 2026-12-21: with the read classes on (and not --low-mem: one pass holds both tables' records), the Rust column
      # comes out of read-class's pass over the tied loci (`--psv`, same table); it still never fails the stage or the classes
      if [ "${RUSTLE_COPIES_PSV:-1}" = 1 ] && [ "${RUSTLE_COPIES_READ_CLASS:-1}" = 1 ] && [ "$LOW_MEM" = 0 ]; then
        rm -f "$OUT.copies.psv.tsv.tmp"; psv_rc=(--psv "$OUT.copies.psv.tsv.tmp")
      elif [ "${RUSTLE_COPIES_PSV:-1}" = 1 ]; then
        psv_label() {
          if ! rs_run psv-column "$OUT.copies.gtf" "$OUT.copies.ties.tsv.gz" "$BAM" "$OUT.copies.psv.tsv.tmp" "$JOB_THREADS" > "$OUT.copies.psv.log" 2>&1; then
            say "copies: the sequence label FAILED (see $OUT.copies.psv.log); the report has no psv_label column"; rm -f "$OUT.copies.psv.tsv.tmp"
          else mv -f "$OUT.copies.psv.tsv.tmp" "$OUT.copies.psv.tsv"; say "copies: $(grep '^# loci read' "$OUT.copies.psv.log" | sed 's/^# //') -> $OUT.copies.psv.tsv"; fi
        }
        if [ "$LOW_MEM" = 0 ]; then psv_label & psv_pid=$!; else psv_label; fi
      fi
      # RUSTLE_COPIES_READ_CLASS (unset = 1 since 2026-12-05, user; 0 = off; rows 2090 / 2091): every read with a near-tied alignment at another
      # locus is SHARED (no difference at all) or CONTESTED -> PREFIX.copies.read_class.tsv.gz, .read_class.loci.tsv and the
      # report columns reads_shared / reads_contested / in_array. Never fails the stage.
      # When stage `placed` has run on this prefix (PREFIX.placed.tsv + .placed.reads.tsv.gz), the same tables also mark the
      # reads on a sequence the reference lacks: column placed_sequence, report column reads_on_placed (register 2154: 96-97%
      # of a removed copy's reads have no tie at all, so the tie classes alone cannot show them).
      # speed audit 2026-12-07: the provenance pass of the support tag (below) reads PREFIX.copies.gtf, the BAM and the tie table,
      # nothing of the read classes or the merged counts, so it runs beside them (not under --low-mem); its log is its own
      mcn_start "$OUT.copies.gtf"   # only where it did not start beside the EM filter (RUSTLE_COPIES_DROP=1)
      rm -f "$OUT.copies.read_class.tsv.gz" "$OUT.copies.read_class.loci.tsv"
      if [ "${RUSTLE_COPIES_READ_CLASS:-1}" = 1 ]; then
        if [ -s "$OUT.placed.tsv" ] && [ -s "$OUT.placed.reads.tsv.gz" ] && [ ! "$OUT.placed.tsv" -ot "$OUT.fam.copies.tsv" ]; then copies_pl=(--placed "$OUT.placed"); fi
        if ! rs_run read-class "$OUT.copies.gtf" "$BAM" "$OUT.copies.ties.tsv.gz" "$OUT.copies" --threads "$JOB_THREADS" ${copies_pl[@]+"${copies_pl[@]}"} ${psv_rc[@]+"${psv_rc[@]}"} > "$OUT.copies.read_class.log" 2>&1; then
          say "copies: the read classes FAILED (see $OUT.copies.read_class.log); the report has no reads_shared / reads_contested columns"; rm -f "$OUT.copies.read_class.tsv.gz" "$OUT.copies.read_class.loci.tsv" "$OUT.copies.read_class".*.tmp
        else say "copies: $(tail -1 "$OUT.copies.read_class.log" | sed 's/ -> .*//') -> $OUT.copies.read_class.tsv.gz"; fi
        if [ ${#psv_rc[@]} != 0 ]; then
          cp "$OUT.copies.read_class.log" "$OUT.copies.psv.log"
          if [ -s "$OUT.copies.psv.tsv.tmp" ] && grep -q '^# loci read' "$OUT.copies.psv.log"; then mv -f "$OUT.copies.psv.tsv.tmp" "$OUT.copies.psv.tsv"; say "copies: $(grep '^# loci read' "$OUT.copies.psv.log" | sed 's/^# //') -> $OUT.copies.psv.tsv"
          else say "copies: the sequence label FAILED (see $OUT.copies.psv.log); the report has no psv_label column"; rm -f "$OUT.copies.psv.tsv.tmp"; fi
        fi
      fi
      # Counts per gene and per MERGED gene (user 2026-12-06: a default product; RUSTLE_COPIES_MERGED_COUNTS=0 = off): mmquant's
      # table (Zytnicki 2017) from the tie table and the read classes, no pass over the BAM. Only a SHARED read (its other
      # place differs in nothing) counts for the row `A--B`; a contested read stays with its primary (user 2026-12-06: a
      # place within 10 of the best score is no reliable sign of ambiguity). With --names or --gff the rows carry
      # annotated gene names and so are the same rows in every sample (`rustle merged-join` lines several samples
      # up); without, the rows are this run's loci. Needs the read classes above. Never fails the stage.
      rm -f "$OUT.copies.merged_counts.tsv"
      if [ "${RUSTLE_COPIES_MERGED_COUNTS:-1}" != 0 ] && [ -s "$OUT.copies.ties.tsv.gz.placed.tsv" ] && [ -s "$OUT.copies.read_class.tsv.gz" ]; then
        local mc_annot=${NAMES:-${GFF:-}}
        if [ -n "$mcn_pid" ] && wait "$mcn_pid" && [ -s "$mc_names" ]; then mc_annot=$mc_names; fi   # a failed naming step: the table names its loci itself
        if rs_run merged-table "$OUT.copies.gtf" "$OUT.copies.ties.tsv.gz" "$OUT.copies.read_class.tsv.gz" "$OUT.copies.merged_counts.tsv" ${mc_annot:+"$mc_annot"} $([ ! -s "$OUT.copies.rescue_unsupported.gtf" ] || echo --moved "$OUT.copies.rescue_unsupported.gtf") > "$OUT.copies.merged_counts.log" 2>&1; then
          say "copies: $(tail -1 "$OUT.copies.merged_counts.log" | sed 's/^merged_counts: //')"
        else say "copies: the merged-gene counts FAILED (see $OUT.copies.merged_counts.log); every other product is complete"; rm -f "$OUT.copies.merged_counts.tsv" "$OUT.copies.merged_counts.tsv.tmp"; fi
      fi
      if [ -n "$mcn_pid" ]; then wait "$mcn_pid" 2>/dev/null || true; rm -f "$mc_names" "$mc_names.tmp"; [ -s "$OUT.copies.merged_counts.names.log" ] || rm -f "$OUT.copies.merged_counts.names.log"; fi
      [ -z "$psv_pid" ] || wait "$psv_pid" || true
      [ -z "$rg_pid" ] || wait "$rg_pid" || true
      # RUSTLE_COPIES_CLUSTERS=1 (OPT-IN, user 2026-11-26, registers 1974 / 1975; unset = 0): the Eichler lab's 10-point filter (Guitart 2024)
      # at the unit the paper uses it at, adapted to one reference: the loci that tied reads touch are joined into clusters of
      # near-identical sequence (RUSTLE_COPIES_CLUSTER_IDENTITY, 0.99) and a tied read is decided for a cluster when every alignment
      # within 10 ms of its best lies in it, ambiguous otherwise -> PREFIX.copies.clusters.tsv, PREFIX.copies.cluster_loci.tsv. A verdict is
      # "one of N loci"; N is in the tables. Needs the tie table of the labels, --fasta and minimap2 on PATH; a failure is
      # reported and changes no other product (`rustle cluster-verdict`).
      case "${RUSTLE_COPIES_CLUSTERS:-0}" in
        0) rm -f "$OUT.copies.clusters.tsv" "$OUT.copies.cluster_loci.tsv" ;;
        1) if [ ! -s "$OUT.copies.ties.tsv.gz" ] || [ -z "${FASTA:-}" ] || ! command -v minimap2 > /dev/null; then
             rm -f "$OUT.copies.clusters.tsv" "$OUT.copies.cluster_loci.tsv"; say "copies: clusters SKIPPED (needs $OUT.copies.ties.tsv.gz, --fasta and minimap2 on PATH)"
           elif rs_run cluster-verdict "$OUT.multicopy.gtf" "$FASTA" "$OUT.copies.ties.tsv.gz" "$OUT.copies" --identity "${RUSTLE_COPIES_CLUSTER_IDENTITY:-0.99}" --threads "$JOB_THREADS" > "$OUT.copies.clusters.log" 2>&1; then
             say "copies: $(tail -1 "$OUT.copies.clusters.log" | sed 's/^cluster_verdict: //; s/ -> .*//') -> $OUT.copies.clusters.tsv, $OUT.copies.cluster_loci.tsv"
           else rm -f "$OUT.copies.clusters.tsv" "$OUT.copies.cluster_loci.tsv"; say "copies: clusters FAILED (see $OUT.copies.clusters.log); no other product is affected"; fi ;;
        *) echo "[rustle_pipeline] RUSTLE_COPIES_CLUSTERS must be 0 or 1 (got '$RUSTLE_COPIES_CLUSTERS')" >&2; exit 2 ;;
      esac
    fi
  fi
  local gtf=${FAM_GTF:-$OUT.gtf}; [ -s "$gtf" ] || gtf=$OUT.gtf
  [ -s "$gtf" ] && [ -s "$OUT.fam.copies.tsv" ] || { echo "[rustle_pipeline] copies needs $OUT.gtf and $OUT.fam.copies.tsv (run assemble and families first)" >&2; exit 2; }
  local eqs=("$OUT.eq.loci.tsv" "$OUT.multicopy.eq.loci.tsv")
  if [ "$ext" = 1 ] && [ -s "$OUT.copies.gtf" ]; then gtf=$OUT.copies.gtf; eqs=("$OUT.multicopy.eq.loci.tsv" "$OUT.eq.loci.tsv"); fi
  local sqa=(); if [ "$ext" = 1 ] && [ -s "$OUT.copies.sequences.tsv" ]; then sqa=(--sequences "$OUT.copies.sequences.tsv"); fi
  if [ "$ext" = 1 ] && [ -s "$OUT.copies.psv.tsv" ]; then sqa+=(--psv "$OUT.copies.psv.tsv"); fi
  if [ "$ext" = 1 ] && [ -s "$OUT.copies.read_class.loci.tsv" ]; then sqa+=(--read-class "$OUT.copies.read_class.loci.tsv"); fi
  if [ -s "$OUT.fam.copy_label.tsv" ] && [ ! "$OUT.fam.copy_label.tsv" -ot "$OUT.fam.copies.tsv" ]; then sqa+=(--copy-label "$OUT.fam.copy_label.tsv"); fi
  local eq=(); local e; for e in "${eqs[@]}"; do
    if [ -s "$e" ] && [ ! "$e" -ot "$OUT.fam.copies.tsv" ]; then eq=(--eq "$e"); break; fi; done
  # row 2409 (DEFAULT, user 2026-12-14; RUSTLE_COPIES_UNSPLICED=0 = the stage table alone): the report reads the copy table with the unspliced members
  local ctab=$OUT.fam.copies.tsv
  if [ "${RUSTLE_COPIES_UNSPLICED:-1}" = 1 ] && [ -s "$OUT.fam.copies.mingled.tsv" ] && [ ! "$OUT.fam.copies.mingled.tsv" -ot "$OUT.fam.copies.tsv" ]; then ctab=$OUT.fam.copies.mingled.tsv; fi
  rs_run family-report "$gtf" "$ctab" "$OUT.copies" "${eq[@]}" "${sqa[@]}" > "$OUT.copies.log" 2>&1 \
    || { echo "[rustle_pipeline] copies failed (see $OUT.copies.log)" >&2; exit 1; }
  say "$(tail -1 "$OUT.copies.log") -> $OUT.copies.families.tsv, $OUT.copies.copies.tsv${eq:+ (with tie groups from ${eq[1]})}"
  if [ -n "$gc_pid" ]; then wait "$gc_pid" || true; else group_counts; fi
  # family expression (row 2587): part of the opt-in RUSTLE_COPIES_CLUSTERS=1; after the report, whose copy table it reads. Never fails the stage
  if [ "$ext" = 1 ] && [ "${RUSTLE_COPIES_CLUSTERS:-0}" = 1 ] && [ -s "$OUT.copies.cluster_loci.tsv" ]; then
    if [ ! -s "$OUT.copies.read_class.tsv.gz" ]; then say "copies: family expression SKIPPED (needs the read classes)"
    elif rs_run family-expression "$OUT" ${copies_pl[@]+"${copies_pl[@]}" --bam "$BAM"} > "$OUT.copies.family_expression.log" 2>&1; then say "copies: $(tail -1 "$OUT.copies.family_expression.log" | sed 's/^family_expression: //')"
    else say "copies: family expression FAILED (see $OUT.copies.family_expression.log); no other product is affected"; fi
  fi
}
# copies_bench (register 1903, opt-in): planted reads at the named families of the annotation, every assembler, scored against the truth.
stage_copies_bench() {
  local d=$OUT.copies_bench.d sc rc=0 scs=${RUSTLE_COPIES_BENCH_SCENARIOS:-E,D,S}
  [ -s "$FASTA" ] || { echo "[rustle_pipeline] copies_bench needs --fasta" >&2; exit 2; }
  mkdir -p "$d"
  # the planted set is reused only when it was finished with the same settings: before, any plan.tsv was taken, so another
  # RUSTLE_COPIES_BENCH_READS / scenario list / annotation, or a planting that died midway, went on with the old or half-made set
  local pset; pset="gff=${GFF:-} run=$([ -n "${GFF:-}" ] || stat -Lc '%s %Y' "$OUT.gtf" "$OUT.fam.copies.tsv" 2>/dev/null | tr '\n' ' ' || true) scenarios=$scs reads=${RUSTLE_COPIES_BENCH_READS:-} fasta=$FASTA"
  if [ ! -s "$d/plant/plan.tsv" ] || [ "$(cat "$d/plant.settings" 2>/dev/null)" != "$pset" ]; then
    rm -rf "$d/plant" "$d/plant.settings"; for sc in ${scs//,/ }; do rm -rf "${d:?}/$sc"; done
    if [ -n "${GFF:-}" ]; then
      rs_run copies-bench plant "$GFF" "$FASTA" "$d/plant" --scenarios "$scs" --reads "${RUSTLE_COPIES_BENCH_READS:-60}" > "$d/plant.log" 2>&1
    else
      [ -s "$OUT.gtf" ] && [ -s "$OUT.fam.copies.tsv" ] || { echo "[rustle_pipeline] copies_bench without --gff plants at this run's own families: it needs $OUT.gtf and $OUT.fam.copies.tsv" >&2; exit 2; }
      rs_run copies-bench plant --from-run "$OUT.gtf" "$OUT.fam.copies.tsv" "$FASTA" "$d/plant" --scenarios "$scs" --reads "${RUSTLE_COPIES_BENCH_READS:-30}" > "$d/plant.log" 2>&1
    fi || { echo "[rustle_pipeline] copies_bench: planting failed (see $d/plant.log)" >&2; exit 1; }
    printf '%s\n' "$pset" > "$d/plant.settings"
  fi
  for sc in ${scs//,/ }; do
    # the child assemblies are runs of their own: none of this run's stage switches reach them
    env -u RP_ALL -u RP_LAYERS_BG RUSTLE_BIN="$BIN" bash "$RP_DRIVER_DIR/run_tools.sh" "$d/plant" "$sc" "$FASTA" "$d/$sc" "$JOB_THREADS" > "$d/$sc.log" 2>&1 || rc=1
    [ -s "$d/$sc/score.tsv" ] || rc=1
  done
  [ "$rc" = 0 ] || { echo "[rustle_pipeline] copies_bench: a scenario failed (see $d/*.log)" >&2; exit 1; }
  { head -1 "$d/${scs%%,*}/score.tsv"; for sc in ${scs//,/ }; do grep -P '\tALL\t' "$d/$sc/score.tsv"; done; for sc in ${scs//,/ }; do grep -v '^scenario' "$d/$sc/score.tsv" | grep -vP '\tALL\t'; done; } > "$OUT.copies_bench.tsv"
  say "copies_bench: $(grep -cP '\tALL\t' "$OUT.copies_bench.tsv") tool x scenario rows -> $OUT.copies_bench.tsv (planted truth in $d/plant)"
  grep -P '\tALL\t' "$OUT.copies_bench.tsv" | awk -F'\t' '{printf "[rustle_pipeline]   %s %-18s copies %s/%s (recall %s, precision %s) isoforms recall %s precision %s\n", $1, $2, $5, $4, $6, $9, $12, $15}' >&2
}
# the protein alignment of the stage: PF_ALIGN when set; else, without --gff, exact Smith-Waterman (user 2026-12-07, rows 2195 / 2199); else blastp
pf_align() { if [ -n "${PF_ALIGN:-}" ]; then echo "$PF_ALIGN"; elif [ -z "${GFF:-}" ]; then echo sw; else echo blastp; fi; }
# hap_report GTF BAM PREFIX THREADS FAM_LOCI[,...] GENOME ARGS: `hap-phase report` with the HAP_ settings of both haplotype stages
hap_report() {
  local ind=(); [ "${HAP_INDELS:-}" != 1 ] || ind=(--indels)
  rs_run hap-phase report "$1" "$2" "$3" "$4" --fam "$5" --fasta "$6" --link "${HAP_LINK:-3}" --link-share "${HAP_LINK_SHARE:-0.8}" \
    --max-subs "${HAP_MAX_SUBS:-0}" ${ind[@]+"${ind[@]}"} "${@:7}" --extra
}
stage_haplotypes() {
  local gtf=$OUT.final.gtf fam="" fa=""
  [ -s "$gtf" ] || gtf=$OUT.gtf
  [ -s "$gtf" ] && [ -s "$BAM" ] || { echo "[rustle_pipeline] haplotypes needs $OUT.gtf (run assemble first) and --bam" >&2; exit 2; }
  [ -s "$OUT.fam.loci.tsv" ] && [ ! "$OUT.fam.loci.tsv" -ot "$OUT.gtf" ] && fam=$OUT.fam.loci.tsv   # without the families (or with another assembly's) every gene is read
  # RUSTLE_HAP_HOM=1 (OPT-IN, register 2424, user 2026-12-14): `hap-phase hom-rows` after the report writes
  # PREFIX.hom.tsv (homozygous non-reference substitutions: exonic positions of genes outside the family loci with >= 10 bases
  # of primaries, one non-reference base on >= 0.9 of them; FILTER `diverged` when the reads carrying it have median `de`
  # >= 0.015, else PASS) and PREFIX.hom.callable.bed (the positions that could be called). Limits: on a library's own genome
  # PASS rows are mostly heterozygous sites expressing only the non-reference allele (9-19 per callable Mb, RNA cannot tell
  # them apart); substitutions only; family genes are left out (needs the families' loci); nothing about the sex chromosomes.
  case "${RUSTLE_HAP_HOM:-0}" in 0|1) ;; *) echo "[rustle_pipeline] RUSTLE_HAP_HOM must be 0 or 1 (got '$RUSTLE_HAP_HOM')" >&2; exit 2 ;; esac
  if [ "${RUSTLE_HAP_HOM:-0}" = 1 ]; then
    [ -s "${FASTA:-}" ] || { echo "[rustle_pipeline] RUSTLE_HAP_HOM=1 needs --fasta" >&2; exit 2; }
    [ -n "$fam" ] || { echo "[rustle_pipeline] RUSTLE_HAP_HOM=1 needs $OUT.fam.loci.tsv (run families first): family genes are left out" >&2; exit 2; }
  fi
  # user 2026-12-10 (registers 2330-2332, 2335): with --fasta the phased VCF and the transcripts per haplotype are a default
  # unphased: no phased product is written, so an earlier run's must not stay beside this run's tables
  if [ "${RUSTLE_HAP_PHASED:-1}" != 0 ] && [ -s "${FASTA:-}" ]; then fa=${HAP_FASTA:-$FASTA}; else rm -f "$OUT".hap.{vcf,gtf,fa,transcripts.tsv,callable.bed}; fi
  rm -f "$OUT".hap.*.tmp   # a killed run's: the report moves every .tmp it finds into place at the end
  local hr=(); [ "${RUSTLE_HAP_SENSITIVE:-0}" != 1 ] || hr=(--min-alt 4 --share-lo 0.15 --keep-clean-third)
  [ -z "${RUSTLE_HAP_CAP:-}" ] || hr+=(--cap "$RUSTLE_HAP_CAP")
  hap_report "$gtf" "$BAM" "$OUT" "$THREADS" "$fam" "$fa" --one-copy "${RUSTLE_HAP_ONECOPY:-}" ${hr[@]+"${hr[@]}"} > "$OUT.hap.log" 2>&1 \
    || { rm -f "$OUT".hap.*.tmp; echo "[rustle_pipeline] haplotypes failed (see $OUT.hap.log); no other product is affected" >&2; exit 1; }
  say "haplotypes: $(tail -1 "$OUT.hap.log") -> $OUT.hap.genes.tsv, .hap.junctions.tsv, .hap.reads.tsv.gz"
  if [ "${RUSTLE_HAP_HOM:-0}" = 1 ]; then
    rs_run hap-phase hom-rows "$gtf" "$fam" "$BAM" "$FASTA" "$OUT" "$THREADS" > "$OUT.hom.log" 2>&1 \
      || { rm -f "$OUT".hom.*.tmp; echo "[rustle_pipeline] haplotypes: homozygous rows failed (see $OUT.hom.log); the haplotype report is complete" >&2; exit 1; }
    say "haplotypes: $(tail -1 "$OUT.hom.log") -> $OUT.hom.tsv, $OUT.hom.callable.bed"
  fi
}
stage_hapcompare() {
  local with=${RUSTLE_HAPCOMPARE_WITH:-} mode=${RUSTLE_HAPCOMPARE_MODE:-across} b bbam ga gb fam= f pa rb
  b=${with%%,*}; bbam=${with#*,}   # shortcut: a comma in a path breaks this, quote-free paths only
  [ -n "$with" ] && [ "$b" != "$with" ] && [ -s "$bbam" ] || { echo "[rustle_pipeline] hapcompare needs RUSTLE_HAPCOMPARE_WITH=PREFIX_B,BAM_B (the second sample's run prefix and BAM)" >&2; exit 2; }
  [ "$mode" = same ] || [ "$mode" = across ] || { echo "[rustle_pipeline] RUSTLE_HAPCOMPARE_MODE is same or across, not $mode" >&2; exit 2; }
  ga=$OUT.final.gtf; [ -s "$ga" ] || ga=$OUT.gtf; gb=$b.final.gtf; [ -s "$gb" ] || gb=$b.gtf
  [ -s "$ga" ] && [ -s "$gb" ] && [ -s "$BAM" ] || { echo "[rustle_pipeline] hapcompare needs the assemblies $OUT.gtf and $b.gtf and --bam" >&2; exit 2; }
  for f in "$OUT.fam.loci.tsv" "$b.fam.loci.tsv"; do if [ -s "$f" ] && [ ! "$f" -ot "${f%.fam.loci.tsv}.gtf" ]; then fam=${fam:+$fam,}$f; fi; done
  rs_run hap-phase models "$ga" "$gb" > "$OUT.hapcompare.models.gtf" 2> "$OUT.hapcompare.log" \
    || { echo "[rustle_pipeline] hapcompare failed (see $OUT.hapcompare.log); no other product is affected" >&2; exit 1; }
  {
    hap_report "$OUT.hapcompare.models.gtf" "$BAM" "$OUT.hapcompare.A" "$(( (THREADS + 1) / 2 ))" "$fam" "${HAP_FASTA:-}" & pa=$!
    rb=0; hap_report "$OUT.hapcompare.models.gtf" "$bbam" "$OUT.hapcompare.B" "$(( (THREADS + 1) / 2 ))" "$fam" "${HAP_FASTA:-}" || rb=$?
    wait "$pa" && [ "$rb" = 0 ] && rs_run hap-phase compare "$mode" "$OUT.hapcompare.A" "$OUT.hapcompare.B" "$OUT.hapcompare.tsv"
  } >> "$OUT.hapcompare.log" 2>&1 || { rm -f "$OUT".hapcompare.[AB].hap.*.tmp; echo "[rustle_pipeline] hapcompare failed (see $OUT.hapcompare.log); no other product is affected" >&2; exit 1; }
  say "hapcompare ($mode): $(tail -1 "$OUT.hapcompare.log") -> $OUT.hapcompare.tsv"
}
# pseudogenes: OPT-IN, named only (registers 2418 / 2419, never part of `all`). Two NEW files; no other product changes.
stage_pseudogenes() {
  [ -s "$OUT.gtf" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] pseudogenes needs $OUT.gtf (run assemble first) and --fasta" >&2; exit 2; }
  command -v minimap2 >/dev/null || { echo "[rustle_pipeline] pseudogenes needs minimap2 on PATH" >&2; exit 2; }
  local pgr=()
  case "${RUSTLE_PSEUDOGENES_READS:-0}" in
    0) ;;
    1) [ -s "${BAM:-}" ] || { echo "[rustle_pipeline] pseudogenes with RUSTLE_PSEUDOGENES_READS=1 needs --bam (all secondaries kept)" >&2; exit 2; }
       pgr=(--bam "$BAM");;
    *) echo "[rustle_pipeline] RUSTLE_PSEUDOGENES_READS must be 0 or 1, not '$RUSTLE_PSEUDOGENES_READS'" >&2; exit 2;;
  esac
  rm -f "$OUT.pseudogene_places.reads.tsv"
  rs_run pseudogene-places "$OUT.gtf" "$FASTA" "$OUT" --threads "${THREADS:-4}" ${pgr[@]+"${pgr[@]}"} > "$OUT.pseudogene_places.log" 2>&1 \
    || { rm -rf "$OUT".pseudogene_places.*tmp* "$OUT.pseudogene_places.reads.d"; echo "[rustle_pipeline] pseudogenes failed (see $OUT.pseudogene_places.log); no other product is affected" >&2; exit 1; }
  say "pseudogenes: $(tail -1 "$OUT.pseudogene_places.log" | sed 's/^pseudogene_places: //; s/ -> .*//') -> $OUT.pseudogene_places.tsv, $OUT.pseudogene_places.gtf"
  [ ${#pgr[@]} = 0 ] || say "pseudogenes: $(grep '^pseudogene_places: read places' "$OUT.pseudogene_places.log" | sed 's/^pseudogene_places: //; s/ -> .*//') -> $OUT.pseudogene_places.reads.tsv"
}
# famgtf: OPT-IN, named only (never part of `all`). Two NEW files; no other product changes.
stage_famgtf() {
  local extra=()
  [ -s "$OUT.gtf" ] && [ -s "$OUT.fam.mingled.tsv" ] || { echo "[rustle_pipeline] famgtf needs $OUT.gtf and $OUT.fam.mingled.tsv (run assemble and families first)" >&2; exit 2; }
  [ ! "$OUT.fam.mingled.tsv" -ot "$OUT.gtf" ] || { echo "[rustle_pipeline] famgtf: $OUT.fam.mingled.tsv is older than $OUT.gtf (another assembly): run families again" >&2; exit 2; }
  case "${RUSTLE_FAMGTF_MEMBERS_ONLY:-0}" in 0) ;; 1) extra+=(--members-only);; *) echo "[rustle_pipeline] RUSTLE_FAMGTF_MEMBERS_ONLY must be 0 or 1, not '$RUSTLE_FAMGTF_MEMBERS_ONLY'" >&2; exit 2;; esac
  rm -f "$OUT.fam.protein_members.tsv"
  if [ -n "${RUSTLE_PROTEIN_MEMBERS:-}" ]; then
    [ -s "$RUSTLE_PROTEIN_MEMBERS" ] && [ -s "$FASTA" ] || { echo "[rustle_pipeline] famgtf: RUSTLE_PROTEIN_MEMBERS=$RUSTLE_PROTEIN_MEMBERS needs that protein FASTA and --fasta" >&2; exit 2; }
    command -v miniprot >/dev/null || { echo "[rustle_pipeline] famgtf with RUSTLE_PROTEIN_MEMBERS needs miniprot on PATH" >&2; exit 2; }
    rs_run protein-members "$OUT" "$FASTA" "$RUSTLE_PROTEIN_MEMBERS" --threads "${THREADS:-4}" ${RUSTLE_PROTEIN_MEMBERS_ARGS:-} > "$OUT.fam.protein_members.log" 2>&1 \
      || { rm -f "$OUT.fam.protein_members.tsv.tmp" "$OUT".fam.protein_members.tsv.{loci.fa,query.faa}; echo "[rustle_pipeline] famgtf: the protein members failed (see $OUT.fam.protein_members.log); no other product is affected" >&2; exit 1; }
    say "famgtf: $(tail -1 "$OUT.fam.protein_members.log" | sed 's/^protein_members: //; s/ -> .*//') -> $OUT.fam.protein_members.tsv"
    extra+=(--joins "$OUT.fam.protein_members.tsv")
  fi
  rs_run family-relations-gtf "$OUT" ${extra[@]+"${extra[@]}"} > "$OUT.relations.log" 2>&1 \
    || { rm -f "$OUT.relations.gtf.tmp"; echo "[rustle_pipeline] famgtf failed (see $OUT.relations.log); no other product is affected" >&2; exit 1; }
  say "famgtf: $(tail -1 "$OUT.relations.log" | sed 's/^family_relations_gtf: //; s/ -> .*//') -> $OUT.relations.gtf"
}
# bridge: OPT-IN, named only (registers 2295-2297, never part of `all`). Loci with no protein of their own and no stage family join the
# gene family of the best protein that aligns to their transcripts (miniprot -S; floor = the best reversed protein). A NEW table; no other product changes.
stage_bridge() {
  local p=$OUT.proteins t
  [ -s "$p.gtf" ] && [ -s "$p.pf.units.tsv" ] && [ -s "$p.pf.all.tsv" ] && [ -s "$p.pf.faa" ] && [ -s "$p.pf.union.copies.tsv" ] && [ -s "$OUT.fam.copies.tsv" ] \
    || { echo "[rustle_pipeline] bridge needs the gene-family tables $p.gtf, $p.pf.* and $OUT.fam.copies.tsv (run families and proteins first)" >&2; exit 2; }
  [ ! "$p.pf.union.copies.tsv" -ot "$OUT.fam.copies.tsv" ] || { echo "[rustle_pipeline] bridge: $p.pf.* is older than $OUT.fam.copies.tsv: run proteins again" >&2; exit 2; }
  [ -s "$FASTA" ] || { echo "[rustle_pipeline] bridge needs --fasta" >&2; exit 2; }
  for t in gffread miniprot; do command -v "$t" >/dev/null || { echo "[rustle_pipeline] bridge needs $t on PATH" >&2; exit 2; }; done
  rs_run protein-bridge "$p.gtf" "$p.pf" "$OUT.fam.copies.tsv" "$p.pf.union.copies.tsv" "$FASTA" "$OUT.bridge" --threads "${THREADS:-4}" > "$OUT.bridge.log" 2>&1 \
    || { rm -f "$OUT".bridge.bare.* "$OUT.bridge.query.faa" "$OUT.bridge.copies.tsv.tmp"; echo "[rustle_pipeline] bridge failed (see $OUT.bridge.log); no other product is affected" >&2; exit 1; }
  say "bridge: $(tail -1 "$OUT.bridge.log") -> $OUT.bridge.copies.tsv"
}

stage_proteins() {
  local gtf=$OUT.copies.gtf t open=; export PF_ALIGN; PF_ALIGN=$(pf_align)
  # isoform-only layer, DEFAULT without --gff (user 2026-12-07): the longest open frame of EVERY transcript; RUSTLE_PROTEINS_OPEN_ALL=0 = family transcripts only (row 2173)
  if [ -n "${GFF:-}" ]; then [ "${RUSTLE_PROTEINS_OPEN_ALL:-0}" = 0 ] || open=--open-all; else [ "${RUSTLE_PROTEINS_OPEN_ALL:-1}" = 0 ] || open=--open-all; fi
  [ -s "$gtf" ] && [ ! "$gtf" -ot "$OUT.gtf" ] || gtf=$OUT.gtf   # an older copies.gtf is another assembly's
  [ -s "$gtf" ] && [ -s "$OUT.fam.clusters.tsv" ] || { echo "[rustle_pipeline] proteins needs $OUT.gtf and $OUT.fam.clusters.tsv (run assemble and families first)" >&2; exit 2; }
  [ -s "$FASTA" ] || { echo "[rustle_pipeline] proteins needs --fasta" >&2; exit 2; }
  [ -z "${GFF:-}" ] || [ -s "$GFF" ] || { echo "[rustle_pipeline] proteins: --gff $GFF is missing or empty" >&2; exit 2; }
  for t in gffread ${GFF:+orfanage miniprot}; do command -v "$t" >/dev/null || { echo "[rustle_pipeline] proteins needs $t on PATH${GFF:+ (with --gff: the pixi bench environment, \`pixi shell -e bench\`)}" >&2; exit 2; }; done
  # the hit tables of an earlier run go first (a failed step must not leave them beside new proteins); a failed run leaves no intermediates
  local pf_tmp=("$OUT.proteins.orfanage.gtf" "$OUT.proteins.sib.faa" "$OUT.proteins.gap.fa" "$OUT.proteins.gtf.tmp" "$OUT.proteins.tsv.tmp" "$OUT.proteins.pf.blastp.tmp" "$OUT.proteins.pf.sw.tsv.tmp")
  rm -f "$OUT".proteins.pf.* "$OUT.fam.strict.copies.tsv" "$OUT.fam.tier97.copies.tsv"   # the set stage_families removes: a failed step must not leave the old tables as current
  rs_run transcript-proteins --gtf "$gtf" --clusters "$OUT.fam.clusters.tsv" --genome "$FASTA" ${GFF:+--annotation "$GFF"} $open --out "$OUT.proteins" --threads "$THREADS" > "$OUT.proteins.log" 2>&1 \
    || { rm -f "${pf_tmp[@]}" "$OUT.proteins.gtf" "$OUT.proteins.faa" "$OUT.proteins.tsv"; echo "[rustle_pipeline] proteins failed (see $OUT.proteins.log); no other product is affected" >&2; exit 1; }
  say "proteins: family transcripts by frame source: $(grep '^in a family' "$OUT.proteins.log" | awk '{printf "%s %s  ", $4, $5}')-> $OUT.proteins.gtf, .faa, .tsv"
  # strict family table (rows 2170 / 2171, user 2026-12-06: adopted where proteins exist; RUSTLE_STRICT_FAMILIES=0 skips):
  # a locus leaves its family only if its protein lies in another protein family AND no 0.97-identity group ties it to a staying locus
  [ "${RUSTLE_STRICT_FAMILIES:-1}" = 0 ] && return 0
  local paf=$OUT.fam.loci.gated.paf; [ -s "$paf" ] || paf=$OUT.fam.loci.paf   # no minimap2-gate: the stock PAF
  # repeat filter of the protein tier (row 2231, DEFAULT user 2026-12-08): the sidecar BED beside the genome, as in `members`
  local prep=$FASTA.protein_repeats.bed; [ -s "$prep" ] || prep=$FASTA.repeats.bed; prep=${RUSTLE_PROTEINS_REPEATS-$prep}
  if [ -n "${RUSTLE_PROTEINS_REPEATS:-}" ] && [ ! -s "$prep" ]; then echo "[rustle_pipeline] proteins: RUSTLE_PROTEINS_REPEATS=$RUSTLE_PROTEINS_REPEATS is missing or empty" >&2; exit 2; fi
  if [ "${RUSTLE_PROTEINS_SIMILAR:-1}" = 1 ]; then   # DEFAULT (user 2026-12-09): similar positions at 50, score floor 80, grouped by MCL
    if [ "$PF_ALIGN" = sw ]; then export PF_MEASURE=similar PF_CLUSTER=mcl PF_SW_SCORE=${PF_SW_SCORE:-80}
    elif [ "${RUSTLE_PROTEINS_SIMILAR:-}" = 1 ]; then echo "[rustle_pipeline] proteins: RUSTLE_PROTEINS_SIMILAR=1 needs the exact alignment (PF_ALIGN=sw)" >&2; exit 2
    else say "proteins: no exact alignment (PF_ALIGN=$PF_ALIGN): families by 50 % identical positions and connected components, the rule before 2026-12-09"; fi
  fi
  if [ -n "$prep" ] && [ -s "$prep" ]; then export PF_MASK_BED=$prep; else unset PF_MASK_BED; say "proteins: repeat filter off (${RUSTLE_PROTEINS_REPEATS+switched off by RUSTLE_PROTEINS_REPEATS; }no $FASTA.protein_repeats.bed), open frames inside repeats keep their protein units"; fi
  { { [ "$PF_ALIGN" = sw ] || command -v blastp >/dev/null; } && [ -s "$OUT.fam.copies.tsv" ] && [ -s "$paf" ]; } || { say "proteins: strict family table skipped (needs blastp or PF_ALIGN=sw, $OUT.fam.copies.tsv and $paf)"; return 0; }
  if [ -s "$OUT.famreps.fam.loci.gated.paf" ]; then paf=$paf,$OUT.famreps.fam.loci.gated.paf; elif [ -s "$OUT.famreps.fam.loci.paf" ]; then paf=$paf,$OUT.famreps.fam.loci.paf; fi
  { rs_run protein-families "$OUT.proteins" "$OUT.proteins.pf" "$THREADS" \
    && rs_run family-tiers "$OUT.fam.copies.tsv" "$paf" 0.97 "$OUT.fam.tier97.copies.tsv" \
    && rs_run protein-tier "$OUT.proteins.gtf" "$OUT.proteins.pf.all.tsv" "$OUT.fam.copies.tsv" "$OUT.proteins.pf" \
    && rs_run veto-two-lines "$OUT.fam.copies.tsv" "$OUT.proteins.pf.veto.copies.tsv" "$OUT.fam.tier97.copies.tsv" "$OUT.fam.strict.copies.tsv"; } > "$OUT.fam.strict.log" 2>&1 \
    || { rm -f "${pf_tmp[@]}" "$OUT".proteins.pf_db.*; echo "[rustle_pipeline] strict family table failed (see $OUT.fam.strict.log); $OUT.fam.copies.tsv is unchanged" >&2; return 0; }
  say "proteins: strict family table: $(tail -1 "$OUT.fam.strict.log") -> $OUT.fam.strict.copies.tsv; gene-family tier -> $OUT.proteins.pf.union.copies.tsv"
}
stage_members() {
  local gtf=${FAM_GTF:-$OUT.gtf}; [ -s "$gtf" ] || gtf=$OUT.gtf
  [ -s "$gtf" ] || { echo "[rustle_pipeline] members needs $OUT.gtf (run assemble first)" >&2; exit 2; }
  # the run's score table gives each read's best AS (saves a pass); the satellite list assign used keeps the scan off the arrays
  local tab=$OUT.molecules.tsv; [ -s "$tab" ] || tab=$BAM.as_table.tsv; local mtab=(); [ ! -s "$tab" ] || mtab=(--as-table "$tab")
  local bed=${RUSTLE_EXCLUDE_BED-$FASTA.exclude.bed}; local mex=(); [ ! -s "$bed" ] || mex=(--exclude "$bed")
  # repeat filter (rows 1956 / 1967 / 1968; user 2026-11-26): on when FASTA.repeats.bed sits beside the genome; RUSTLE_MEMBERS_REPEATS
  # names another BED, set empty = off (as RUSTLE_EXCLUDE_BED). A named file that is missing stops the stage; a missing sidecar does not.
  local rep=${RUSTLE_MEMBERS_REPEATS-$FASTA.repeats.bed}
  if [ -n "${RUSTLE_MEMBERS_REPEATS:-}" ] && [ ! -s "$rep" ]; then echo "[rustle_pipeline] members: RUSTLE_MEMBERS_REPEATS=$RUSTLE_MEMBERS_REPEATS is missing or empty" >&2; exit 2; fi
  if [ -n "$rep" ] && [ -s "$rep" ]; then
    mex+=(--repeats "$rep" --max-repeat "${RUSTLE_MEMBERS_MAX_REPEAT:-0.5}" --neighbour-bp "${RUSTLE_MEMBERS_NEIGHBOUR_BP:-1000000}")
    say "members: repeat filter on ($rep)"
  fi
  rs_run member-discovery "$gtf" "$BAM" "$OUT.members.tmp" --min-reads "${RUSTLE_MEMBERS_MIN_READS:-5}" --min-ratio "${RUSTLE_MEMBERS_MIN_RATIO:-0.3}" "${mtab[@]}" "${mex[@]}" --threads "$JOB_THREADS" > "$OUT.members.log" 2>&1 \
    || { echo "[rustle_pipeline] members failed (see $OUT.members.log); no other product is affected" >&2; rm -f "$OUT.members.tmp".*; exit 1; }
  mv -f "$OUT.members.tmp.members.tsv" "$OUT.members.tsv"; mv -f "$OUT.members.tmp.members.gtf" "$OUT.members.gtf"
  say "$(tail -1 "$OUT.members.log" | sed 's/ -> .*//') -> $OUT.members.tsv, $OUT.members.gtf"
}
# placed (opt-in, never in `all`; registers 2018-2083): sequences the reference lacks at the family loci, as extra sequences
# with their reads aligned again. See the header for what the tables may and may not be read as.
stage_placed() {
  local gtf=${FAM_GTF:-$OUT.gtf}; [ -s "$gtf" ] || gtf=$OUT.gtf
  { [ -s "$gtf" ] && [ -s "$OUT.fam.copies.tsv" ]; } || { echo "[rustle_pipeline] placed needs $OUT.gtf and $OUT.fam.copies.tsv (run assemble and families first)" >&2; exit 2; }
  [ ! "$OUT.fam.copies.tsv" -ot "$OUT.gtf" ] || { echo "[rustle_pipeline] placed: $OUT.fam.copies.tsv is older than $OUT.gtf (another assembly): run families again" >&2; exit 2; }
  { [ -n "${FASTA:-}" ] && command -v "${RUSTLE_MINIMAP2:-minimap2}" > /dev/null; } || { echo "[rustle_pipeline] placed needs --fasta, and minimap2 (or RUSTLE_MINIMAP2) on PATH" >&2; exit 2; }
  local tab=$OUT.molecules.tsv; [ -s "$tab" ] || tab=$BAM.as_table.tsv
  [ -s "$tab" ] || { echo "[rustle_pipeline] placed needs the run's score table ($OUT.molecules.tsv or $BAM.as_table.tsv)" >&2; exit 2; }
  local p=$OUT.placed d=$OUT.placed.d; mkdir -p "$d"
  local fail='{ echo "[rustle_pipeline] placed failed (see '"$p.log"'); no other product is affected" >&2; exit 1; }'
  rm -f "$p.tsv" "$p.reads.tsv.gz"      # a run that stops below must not leave the tables of an earlier one (the read classes of `copies` take them when present)
  # the loci to search: the family copies of this run
  awk -F'\t' 'NR==FNR { if (FNR==1) { for (i=1; i<=NF; i++) if ($i=="gene_id") c=i; next } g[$c]=1; next } match($9, /gene_id "[^"]+"/) && (substr($9, RSTART+9, RLENGTH-10) in g)' "$OUT.fam.copies.tsv" "$gtf" > "$d/loci.gtf"
  [ -s "$d/loci.gtf" ] || { say "placed: no family copy of $OUT.fam.copies.tsv is in $gtf; nothing to search"; return 0; }
  rs_run locus-sequences "$d/loci.gtf" "$BAM" "$tab" "$FASTA" "$p.det.tsv" --names --count conflicts --dump "$p.dump.tsv" --threads "$JOB_THREADS" > "$p.log" 2>&1 || eval "$fail"
  rs_run placed-sequences calls "$p.det.tsv" "$p.dump.tsv" "$p.calls.tsv" >> "$p.log" 2>&1 || eval "$fail"
  if [ "$(wc -l < "$p.calls.tsv")" -le 1 ]; then say "placed: no cluster called at the family loci (tables $p.det.tsv, $p.calls.tsv)"; rm -f "$p.fa" "$p.bam" "$p.bam.bai" "$p.tsv" "$p.reads.tsv.gz"; return 0; fi
  # opt-in (register 2186): is each called cluster also seen in a second individual aligned to the same reference?
  rm -f "$p.second.tsv"
  if [ -n "${RUSTLE_PLACED_SECOND_BAM:-}" ]; then
    local b2=$RUSTLE_PLACED_SECOND_BAM
    { [ -s "$b2" ] && [ -s "$b2.as_table.tsv" ]; } || { echo "[rustle_pipeline] RUSTLE_PLACED_SECOND_BAM needs $b2 and its score table $b2.as_table.tsv (rustle as-table --bam $b2 --out $b2.as_table.tsv)" >&2; exit 2; }
    rs_run locus-sequences "$d/loci.gtf" "$b2" "$b2.as_table.tsv" "$FASTA" "$d/second.det.tsv" --names --count conflicts --dump "$d/second.dump.tsv" --threads "$JOB_THREADS" >> "$p.log" 2>&1 || eval "$fail"
    say "placed: second individual, $(rs_run second-individual confirm "$p.calls.tsv" "$d/second.dump.tsv" "$p.second.tsv" 2>> "$p.log" || echo FAILED) -> $p.second.tsv (confirmed = seen in both; not a proof of a copy)"
  fi
  rs_run placed-sequences reps "$p.calls.tsv" "$d/loci.gtf" "$BAM" "$d/contigs" "$FASTA" >> "$p.log" 2>&1 || eval "$fail"
  # the reads of the called loci, by region; then genome + extra sequences, the same alignment command as the run's
  { rs_run bam-select "$BAM" "$d/sel.bam" --bed "$d/contigs.bed" --names "$d/contigs.names" --exclude 2304 --threads "$JOB_THREADS" && rs_run bam-fastq "$d/sel.bam" > "$d/reads.fq" && rm -f "$d/sel.bam" "$d/sel.bam.bai"; } 2>> "$p.log" || eval "$fail"
  cat "$FASTA" "$d/contigs.fa" > "$d/ref.fa"
  # shellcheck disable=SC2086
  { "${RUSTLE_MINIMAP2:-minimap2}" -a ${RUSTLE_PLACED_PRESET:--x splice:hq -uf} --eqx -Y -N 50 -p 0.1 --secondary=yes -t "$JOB_THREADS" "$d/ref.fa" "$d/reads.fq" 2>> "$p.log" | rs_run bam-sort "$p.bam.tmp" --threads "$JOB_THREADS" > /dev/null 2>> "$p.log"; } || { rm -f "$d/ref.fa" "$d/reads.fq" "$p.bam.tmp" "$p.bam.tmp.bai"; eval "$fail"; }   # a failed alignment left a copy of the genome (speed audit 2026-12-07)
  rm -f "$d/ref.fa" "$d/reads.fq"; mv -f "$p.bam.tmp" "$p.bam"; mv -f "$p.bam.tmp.bai" "$p.bam.bai"; mv -f "$d/contigs.fa" "$p.fa"
  # the same reads with every record of the run's BAM (one scan by name): the hallmarks are read as the reads sit without the extra sequences (row 2478)
  rs_run bam-select "$BAM" "$d/orig.bam" --names "$d/contigs.names" --threads "$JOB_THREADS" 2>> "$p.log" || eval "$fail"
  rs_run placed-sequences table "$p.calls.tsv" "$d/loci.gtf" "$BAM" "$d/contigs.tsv" "$p.bam" "$OUT" "$d/orig.bam" >> "$p.log" 2>&1 || eval "$fail"
  say "placed: $(grep -c '>' "$p.fa") sequences -> $p.fa; calls $(awk -F'\t' 'NR>1 {n[$14]++} END {for (k in n) printf "%s %d ", k, n[k]}' "$p.tsv")-> $p.tsv, $p.reads.tsv.gz, $p.bam (a sequence the reference lacks is a copy OR an allele)"
  # row 2590 (opt-in): allele or extra copy, looked up by exons in other people's assembled haplotypes; a failure leaves the stage's products as they are
  if [ -n "${RUSTLE_PLACED_PANEL:-}" ]; then
    if rs_run placed-label "$OUT" "$FASTA" "$BAM" "$RUSTLE_PLACED_PANEL" --threads "$JOB_THREADS" > "$p.labels.log" 2>&1; then say "placed: $(tail -1 "$p.labels.log" | sed 's/^placed_label: //')"
    else echo "[rustle_pipeline] placed: labels failed (see $p.labels.log: $(tail -1 "$p.labels.log")); no other product is affected" >&2; rm -f "$p.labels.tsv"; fi
  fi
}
# provenance (opt-in, never in `all`; reviewer's request 2026-11-23): where each read went. Reconstructed after the run from
# the BAM and the assembly (the assembler keeps no per-read record): `rustle provenance`.
stage_provenance() {
  local gtf=$OUT.copies.gtf; [ -s "$gtf" ] || gtf=$OUT.gtf
  if [ "$gtf" = "$OUT.copies.gtf" ] && [ "$gtf" -ot "$OUT.gtf" ]; then say "provenance: $OUT.copies.gtf is older than $OUT.gtf (another assembly); reading $OUT.gtf"; gtf=$OUT.gtf; fi
  [ -s "$gtf" ] || { echo "[rustle_pipeline] provenance needs $OUT.gtf (run assemble first)" >&2; exit 2; }
  local tab=$OUT.molecules.tsv; [ -s "$tab" ] || tab=$BAM.as_table.tsv; local a=(); [ ! -s "$tab" ] || a+=(--as-table "$tab")
  [ ! -s "${FASTA:-}" ] || a+=(--fasta "$FASTA"); [ ! -s "$OUT.shortexons.reads.tsv" ] || a+=(--shortexons "$OUT.shortexons.reads.tsv")
  [ ! -s "$OUT.copies.sequences.tsv" ] || [ "$OUT.copies.sequences.tsv" -ot "$gtf" ] || a+=(--sequences "$OUT.copies.sequences.tsv")
  [ ! -s "$OUT.fam.copies.tsv" ] || [ "$OUT.fam.copies.tsv" -ot "$OUT.gtf" ] || a+=(--copies "$OUT.fam.copies.tsv")   # another assembly's tables are not read
  [ ! -s "$OUT.polish_reasons.tsv" ] || a+=(--polish-reasons "$OUT.polish_reasons.tsv")
  # inside copies the tie table just written names the reads with a rival: the 100+ MB score table is not read a second time
  [ ! -s "${RP_PROV_TIES:-}" ] || a+=(--ties "$RP_PROV_TIES")
  rs_run provenance "$gtf" "$BAM" "$OUT.provenance" "${a[@]}" --threads "$JOB_THREADS" > "$OUT.provenance.log" 2>&1 \
    || { echo "[rustle_pipeline] provenance failed (see $OUT.provenance.log); no other product is affected" >&2; exit 1; }
  say "$(tail -1 "$OUT.provenance.log" | sed 's/ -> .*//') -> $OUT.provenance.reads.tsv.gz, $OUT.provenance.transcripts.tsv (on $gtf)"
}
stage_assign() {
  unset RUSTLE_READTHROUGH_JUNCTIONS   # assemble-only: copy_assign refuses it on every assign call (round-23 audit)
  # fam_regions all|only|skip [LIST]: copy_assign's --regions for the families of PREFIX.fam.copies.regions (`{fid}\t{chrom}:
  # {lo}-{hi}`, the copies' hull +- 5 kb per family and contig, as mcl_families writes it): every row, the rows of the
  # families LIST names (one id per line), or the other rows, MERGED per contig into disjoint intervals (an interval that
  # overlaps or touches the previous one joins it). copy_assign refuses overlapping --regions, and families' hulls
  # overlap and nest wherever families interleave (human chr16: 92 overlapping neighbours among 111 regions), so the
  # second column cannot be passed as it is. Every family's own interval lies inside exactly one merged region, which is
  # what binds it; its reads are still gathered around each copy (copy_assign's copy windows), not over the region.
  # `rustle candidate-augment` merges the candidate families' rows by the same rule (PREFIX.aug.regions.txt).
  fam_regions() {
    local mode=$1 list=${2:-/dev/null}
    awk -F'\t' -v OFS='\t' -v mode="$mode" -v list="$list" '
      FILENAME == list { if ($1 != "") pick[$1] = 1; next }
      mode == "all" || (mode == "only") == ($1 in pick) {
        p = match($2, /:[0-9]+-[0-9]+$/)
        if (!p) { print "[rustle_pipeline] bad region \"" $2 "\" in " FILENAME > "/dev/stderr"; bad = 1; exit 2 }
        split(substr($2, p + 1), r, "-"); print substr($2, 1, p - 1), r[1], r[2] }
      END { if (bad) exit 2 }' "$list" "$OUT.fam.copies.regions" |
      sort -t "$(printf '\t')" -k1,1 -k2,2n -k3,3n |
      awk -F'\t' '$1 != c || $2 > e { if (c != "") print c ":" s "-" e; c = $1; s = $2; e = $3; next }
                  $3 > e { e = $3 }
                  END { if (c != "") print c ":" s "-" e }'
  }
  # cand_ready: true when this run uses the candidates stage's products (--candidates, PREFIX.cand.candidates.tsv present);
  # a table older than PREFIX.fam.copies.tsv was made for other families: an error, not a silent mismatch.
  cand_ready() {
    [ "$CANDIDATES" = 1 ] && [ -s "$OUT.cand.candidates.tsv" ] || return 1
    if [ "$OUT.cand.candidates.tsv" -ot "$OUT.fam.copies.tsv" ]; then
      echo "[rustle_pipeline] $OUT.cand.candidates.tsv is older than $OUT.fam.copies.tsv (families ran again): run the candidates stage again, or drop --candidates" >&2; exit 2
    fi
  }
  # assign_with_candidates: the two-run copies split (spec §4/§7; v1, §10 names the single run over a merged BAM as the end
  # state). The families PREFIX.aug.families.txt lists are assigned on the augmented inputs (PREFIX.aug.bam = their nets
  # realigned to PREFIX.aug.fa, PREFIX.aug.copies.* = their copies + candidates, PREFIX.aug.regions.txt), every other family
  # on the original BAM and copy table; copy_assign's --only-families / --skip-families select them, so each family is
  # assigned in exactly one run (a run with no family left is not made). Every per-family table (PREFIX.assign_cand.<t>.tsv
  # and PREFIX.assign_rest.<t>.tsv: assignments, families, quant, family_join, famcn_readonly, and with --inspect psv_reads,
  # psv_cols, psv_copies, posterior) is concatenated, one header, into PREFIX.assign.<t>.tsv; the run certificates are not
  # family tables and stay per run (PREFIX.assign_cand.params.tsv, PREFIX.assign_rest.params.tsv); PREFIX.assign.log holds
  # both logs. Ruling R13: each candidate family is assigned as a family that includes its candidate copies, under the
  # unchanged AS-tied gate, so a read the realignment placed uniquely on a candidate is not AS-tied and has no row (its
  # placement is PREFIX.aug.bam's); rows arise only for molecules tied between copies. How the split differs from one run
  # over every family: copy_assign keeps a process-wide registry of the molecules tied outside the catalog (keyed by read
  # name) and demotes a family's verdicts with it, so a row's `status`, not only its `tie_outside_catalog`, can differ from
  # a single run; the cross-family steps see only their own run's families (RUSTLE_XFAM_RECONCILE's reconciliation, and
  # `--union-certificate` in a hand-made split); and in the candidate run, candidate families whose real-chromosome hulls
  # overlap register each other's tied molecules and can demote each other's verdicts.
  assign_with_candidates() {
    [ -s "$OUT.aug.bam.bai" ] && [ ! "$OUT.aug.bam.bai" -ot "$OUT.aug.families.txt" ] \
      || { echo "[rustle_pipeline] $OUT.aug.bam is missing or older than $OUT.aug.families.txt: run the candidates stage again, or drop --candidates" >&2; exit 2; }
    local n_cand n_rest t f
    n_cand=$(grep -c . "$OUT.aug.families.txt")
    n_rest=$(awk -F'\t' 'FILENAME == ARGV[1] { c[$1] = 1; next } FNR > 1 && !($1 in c) { print $1 }' "$OUT.aug.families.txt" "$OUT.fam.copies.tsv" | sort -u | wc -l)
    say "assign: $n_cand candidate families on $OUT.aug.*, the other $n_rest on $OUT.fam.copies.tsv"
    rm -f "$OUT".assign.*.tsv "$OUT".assign_cand.*.tsv "$OUT".assign_rest.*.tsv
    "$BIN/rustle" copy-assign "${SOLE[@]}" --bam "$OUT.aug.bam" --fasta "$OUT.aug.fa" --regions "$OUT.aug.regions.txt" --families "$OUT.aug.copies.tsv" \
      --copies-fa "$OUT.aug.copies.fa" --only-families "$OUT.aug.families.txt" "${ASSIGN_FAST[@]}" "${INSPECT_ASSIGN[@]}" --out "$OUT.assign_cand" > "$OUT.assign_cand.log" 2>&1 \
      || { local rc=$?; say "assign: copy_assign failed on the candidate families (exit $rc), see $OUT.assign_cand.log; the likely cause: a real copy whose reads all realigned to its candidate, so it has no read in $OUT.aug.bam (copy_assign requires one on every real copy)"; exit "$rc"; }
    local runs=("$OUT.assign_cand")
    if [ "$n_rest" -gt 0 ]; then
      fam_regions skip "$OUT.aug.families.txt" > "$OUT.regions.txt"
      "$BIN/rustle" copy-assign "${SOLE[@]}" --bam "$BAM" --fasta "$FASTA" --regions "$OUT.regions.txt" --families "$OUT.fam.copies.tsv" \
        --copies-fa "$OUT.fam.copies.fa" --skip-families "$OUT.aug.families.txt" "${ASSIGN_FAST[@]}" "${INSPECT_ASSIGN[@]}" --out "$OUT.assign_rest" > "$OUT.assign_rest.log" 2>&1 \
        || { local rc=$?; say "assign: copy_assign failed on the other families (exit $rc), see $OUT.assign_rest.log"; exit "$rc"; }
      runs+=("$OUT.assign_rest")
    fi
    for t in $(for r in "${runs[@]}"; do for f in "$r".*.tsv; do [ -e "$f" ] || continue; f=${f#"$r."}; echo "${f%.tsv}"; done; done | sort -u); do
      [ "$t" = params ] && continue
      local first=""
      : > "$OUT.assign.$t.tsv"
      for r in "${runs[@]}"; do
        [ -e "$r.$t.tsv" ] || continue
        if [ -z "$first" ]; then
          first=$r; cat "$r.$t.tsv" >> "$OUT.assign.$t.tsv"
        elif [ "$(head -1 "$r.$t.tsv")" = "$(head -1 "$first.$t.tsv")" ]; then
          awk 'NR > 1' "$r.$t.tsv" >> "$OUT.assign.$t.tsv"
        else
          echo "[rustle_pipeline] $r.$t.tsv and $first.$t.tsv have different headers: cannot concatenate them into $OUT.assign.$t.tsv" >&2
          rm -f "$OUT".assign.*.tsv; exit 2
        fi
      done
    done
    for r in "${runs[@]}"; do echo "=== [rustle_pipeline] $r.log"; cat "$r.log"; done > "$OUT.assign.log"
    # assigned_copy is the family's copy INDEX: family_join names the copy (copy_tid)
    local on_cand
    on_cand=$(awk -F'\t' 'FNR == 1 { next } FILENAME == ARGV[1] { tid[$1 "\t" $2] = $3; next } $4 == "assigned" && tid[$2 "\t" $3] ~ /^cand_/ { n++ } END { print n + 0 }' \
      "$OUT.assign.family_join.tsv" "$OUT.assign.assignments.tsv")
    say "assign: $(awk -F'\t' 'NR>1 && $4=="assigned"' "$OUT.assign.assignments.tsv" | wc -l) assigned rows of $(awk 'NR>1' "$OUT.assign.assignments.tsv" | wc -l) (one row per read x family; $on_cand on a candidate copy; a read the realignment placed uniquely on a candidate is not AS-tied and has no row)"
  }
  if [ "$LEGACY_CATALOG" = 1 ]; then
    say "assign: per-read copy assignment on $OUT.cat"
    rs_run bam-contigs "$BAM" | awk -F'\t' '{print $1 ":0-" $2}' > "$OUT.regions.txt"
    "$BIN/rustle" copy-assign "${SOLE[@]}" --bam "$BAM" --fasta "$FASTA" --regions "$OUT.regions.txt" \
      --families "$OUT.cat.copies.tsv" --copies-fa "$OUT.cat.copies.fa" "${ASSIGN_FAST[@]}" "${INSPECT_ASSIGN[@]}" --out "$OUT.assign" > "$OUT.assign.log" 2>&1
    say "assign: $(awk -F'\t' 'NR>1 && $4=="assigned"' "$OUT.assign.assignments.tsv" | wc -l) assigned rows of $(awk 'NR>1' "$OUT.assign.assignments.tsv" | wc -l) (one row per read x family)"
    return 0
  fi
  [ -s "$OUT.fam.copies.tsv" ] || { echo "assign needs $OUT.fam.copies.tsv (run the families stage with an mcl_families that writes the copy table), or pass --legacy-catalog" >&2; exit 2; }
  if [ "$(awk 'NR > 1 && NF' "$OUT.fam.copies.tsv" | wc -l)" = 0 ]; then
    rm -f "$OUT".assign.*.tsv "$OUT".assign.*.txt "$OUT".assign_cand.* "$OUT".assign_rest.*   # an earlier run's products
    say "assign: $OUT.fam.copies.tsv lists no copy (no family): nothing to assign"; return 0
  fi
  [ -s "$OUT.fam.copies.regions" ] || { echo "assign needs $OUT.fam.copies.regions (the families stage writes it beside the copy table)" >&2; exit 2; }
  # flagged candidates but no augmented families: the candidates stage did not finish; assigning without them would be silent
  if cand_ready && [ ! -s "$OUT.aug.families.txt" ] && awk -F'\t' 'NR > 1 && $5 == 1 { f = 1 } END { exit !f }' "$OUT.cand.candidates.tsv"; then
    echo "[rustle_pipeline] $OUT.cand.candidates.tsv has flagged candidates but $OUT.aug.families.txt is missing (the candidates stage did not finish): run it again, or drop --candidates" >&2; exit 2
  fi
  if cand_ready && [ -s "$OUT.aug.families.txt" ]; then
    assign_with_candidates; return 0
  fi
  if [ "$CANDIDATES" != 1 ] && [ -s "$OUT.aug.families.txt" ] && [ ! "$OUT.aug.families.txt" -ot "$OUT.fam.copies.tsv" ]; then
    say "assign: the candidates stage's products ($OUT.aug.*) are present but unused (the stage is opt-in, ruling R14): pass --candidates to assign the candidate families on them"
  fi
  say "assign: per-read copy assignment on $OUT.fam.copies.tsv"
  rm -f "$OUT".assign.*.tsv "$OUT".assign_cand.* "$OUT".assign_rest.*   # an earlier split run's tables
  local mem=()
  # --tied-prefilter (byte-identical): each region is read light first and only the AS-tied molecules' records are loaded in full
  mem+=(--tied-prefilter)
  # --max-window-records N (--low-mem: 500,000): a family whose merged copy windows (copy +- 50 kb clipped to its region, what copy_assign reads) hold more
  # than N records copy_assign would keep (rDNA arrays, acrocentric short arms) is not assigned, and its regions are not swept: listed
  # with the count reached in PREFIX.assign.depth_skipped.tsv (`rustle window-depth`). Only reads such a family shares with others
  # can change: their placement on its copies is no longer seen.
  rm -f "$OUT.assign.depth_skipped.tsv" "$OUT.assign.depth_skipped.txt"
  if [ "$MAX_WINDOW_RECORDS" -gt 0 ]; then
    # clipped to the regions copy_assign sweeps (every family's: the skip lists only shrink them, so still an upper bound)
    fam_regions all > "$OUT.assign.depth_regions.txt"
    "$BIN/rustle" window-depth --bam "$BAM" --copies "$OUT.fam.copies.tsv" --max "$MAX_WINDOW_RECORDS" \
      --regions "$OUT.assign.depth_regions.txt" --out "$OUT.assign.depth_skipped.tsv" 2>> "$OUT.assign.depth.log"
    if [ -s "$OUT.assign.depth_skipped.tsv" ]; then
      cut -f1 "$OUT.assign.depth_skipped.tsv" > "$OUT.assign.depth_skipped.txt"   # --skip-families is passed once below
      say "assign: $(wc -l < "$OUT.assign.depth_skipped.tsv") famil(ies) with a copy window over $MAX_WINDOW_RECORDS records are not assigned ($OUT.assign.depth_skipped.tsv)"
    fi
  fi
  # RUSTLE_ANNOTATED_ONLY=GFF (opt-in, row 1551): families with no copy on a `gene` feature of GFF join the skip list
  # (A119b: 212 of 1,565, among them every chr13 hotspot family that sets the assign wall). Output-changing: not a default.
  rm -f "$OUT.assign.unannotated.txt"
  if [ -n "${RUSTLE_ANNOTATED_ONLY:-}" ]; then
    rs_run annotated-families "$OUT.fam.copies.tsv" "$RUSTLE_ANNOTATED_ONLY" > "$OUT.assign.unannotated.txt" 2>> "$OUT.assign.depth.log" || { echo "[rustle_pipeline] assign: the skip list could not be built (see $OUT.assign.depth.log)" >&2; exit 2; }
    say "assign: annotated-only: $(wc -l < "$OUT.assign.unannotated.txt") famil(ies) with no copy on a gene of $RUSTLE_ANNOTATED_ONLY are not assigned ($OUT.assign.unannotated.txt)"
  fi
  # RUSTLE_EXCLUDE_BED=BED (opt-in, row 1559): families whose copies mostly lie in a confounding element (T2T censat
  # satellites: the chr13 HSat1A array is 618 of A119b's 1,565 families and the assign wall) join the skip list.
  # Use a SATELLITE-ONLY list (user decision 2026-11-15, rows 1749 / 1750): the whole censat v2.1 BED also holds `ct`
  # transition rows (NBPF, POTE, GOLGA) and generic `censat` rows (the TSPY / RBMY arrays), and the families it names held
  # 682 of A119b's 1,765 true pairs. docs/PIPELINE.md, chapter Datasets, has the list (hsat / hor / dhor / mon / bsat / gsat / rDNA rows) and its command.
  # The genome's own list as a sidecar, FASTA.exclude.bed, is used when RUSTLE_EXCLUDE_BED is unset (user 2026-11-15, as the
  # SEDEF sidecar of `families`); RUSTLE_EXCLUDE_BED= (empty) turns it off. CHM13's satellite-only list is linked that way.
  if [ -z "${RUSTLE_EXCLUDE_BED+x}" ] && [ -s "$FASTA.exclude.bed" ]; then RUSTLE_EXCLUDE_BED=$FASTA.exclude.bed; fi
  rm -f "$OUT.assign.excluded.txt"
  if [ -n "${RUSTLE_EXCLUDE_BED:-}" ]; then
    if awk -F'\t' '$4 ~ /^ct_/ {f=1; exit} END{exit !f}' "$RUSTLE_EXCLUDE_BED" 2>/dev/null; then
      say "assign: WARNING $RUSTLE_EXCLUDE_BED has centromeric-transition (ct_) rows: gene families there (NBPF, POTE, GOLGA) will not be assigned; use the satellite-only list (docs/PIPELINE.md, chapter Datasets)"
    fi
    # judged on the first run's copies when famreps added representatives: a family must not fall under the rule because of
    # them (row 1662: MCL215, 8 -> 26 copies, lost its 129 assigned rows that way)
    local excl_tbl="$OUT.fam.copies.tsv"; [ -s "$OUT.fam.base.copies.tsv" ] && excl_tbl="$OUT.fam.base.copies.tsv"
    rs_run annotated-families "$excl_tbl" "$RUSTLE_EXCLUDE_BED" --majority-in > "$OUT.assign.excluded.txt" 2>> "$OUT.assign.depth.log" || { echo "[rustle_pipeline] assign: the skip list could not be built (see $OUT.assign.depth.log)" >&2; exit 2; }
    say "assign: exclude-bed: $(wc -l < "$OUT.assign.excluded.txt") famil(ies) mostly inside $RUSTLE_EXCLUDE_BED are not assigned ($OUT.assign.excluded.txt)"
  fi
  # RUSTLE_EXCLUDE_SOFTMASK=FRAC (opt-in, row 1690): the same hatch from the FASTA's soft mask instead of a BED: families
  # with most copies at >= FRAC lowercase exon bases. Judged on the first run's copies, as the BED rule is.
  rm -f "$OUT.assign.softmask.txt"
  if [ -n "${RUSTLE_EXCLUDE_SOFTMASK:-}" ]; then
    local sm_tbl="$OUT.fam.copies.tsv"; [ -s "$OUT.fam.base.copies.tsv" ] && sm_tbl="$OUT.fam.base.copies.tsv"
    rs_run softmask-families "$sm_tbl" "$FASTA" "$RUSTLE_EXCLUDE_SOFTMASK" > "$OUT.assign.softmask.txt" 2>> "$OUT.assign.depth.log" || { echo "[rustle_pipeline] assign: the soft-mask skip list could not be built (see $OUT.assign.depth.log)" >&2; exit 2; }
    say "assign: exclude-softmask: $(wc -l < "$OUT.assign.softmask.txt") famil(ies) with most copies >= $RUSTLE_EXCLUDE_SOFTMASK soft-masked are not assigned ($OUT.assign.softmask.txt)"
  fi
  # RUSTLE_EXCLUDE_FASTA=REF (opt-in, row 1691): the same hatch by sequence: families with most copies >= 50% covered by
  # alignments to REF (an rDNA unit). Judged on the first run's copy sequences, as the other two rules are.
  rm -f "$OUT.assign.seqexcl.txt"
  if [ -n "${RUSTLE_EXCLUDE_FASTA:-}" ]; then
    [ -s "$RUSTLE_EXCLUDE_FASTA" ] || { echo "[rustle_pipeline] assign: RUSTLE_EXCLUDE_FASTA=$RUSTLE_EXCLUDE_FASTA is missing or empty" >&2; exit 2; }
    local sq_fa="$OUT.fam.copies.fa"; [ -s "$OUT.fam.base.copies.fa" ] && sq_fa="$OUT.fam.base.copies.fa"
    rs_run sequence-families "$sq_fa" "$RUSTLE_EXCLUDE_FASTA" --threads "$THREADS" > "$OUT.assign.seqexcl.txt" 2>> "$OUT.assign.depth.log" || { echo "[rustle_pipeline] assign: the sequence skip list could not be built (see $OUT.assign.depth.log)" >&2; exit 2; }
    say "assign: exclude-fasta: $(wc -l < "$OUT.assign.seqexcl.txt") famil(ies) with most copies covered by $RUSTLE_EXCLUDE_FASTA are not assigned ($OUT.assign.seqexcl.txt)"
  fi
  # the regions are rebuilt without the skipped families: a region left with no family would be read whole
  { for f in "$OUT.assign.depth_skipped.txt" "$OUT.assign.unannotated.txt" "$OUT.assign.excluded.txt" "$OUT.assign.softmask.txt" "$OUT.assign.seqexcl.txt"; do [ -s "$f" ] && cat "$f"; done; true; } | sort -u > "$OUT.assign.skipped.txt"
  if [ -s "$OUT.assign.skipped.txt" ]; then
    mem+=(--skip-families "$OUT.assign.skipped.txt")
    fam_regions skip "$OUT.assign.skipped.txt" > "$OUT.regions.txt"
  else
    fam_regions all > "$OUT.regions.txt"
  fi
  if [ ! -s "$OUT.regions.txt" ]; then
    say "assign: every family is on a skip list ($OUT.assign.skipped.txt): nothing to assign"; return 0
  fi
  "$BIN/rustle" copy-assign "${SOLE[@]}" --bam "$BAM" --fasta "$FASTA" --regions "$OUT.regions.txt" --families "$OUT.fam.copies.tsv" \
    --copies-fa "$OUT.fam.copies.fa" "${ASSIGN_FAST[@]}" "${mem[@]}" "${INSPECT_ASSIGN[@]}" --out "$OUT.assign" > "$OUT.assign.log" 2>&1 \
    || { local rc=$?; say "assign: copy_assign failed (exit $rc), see $OUT.assign.log"; exit "$rc"; }
  say "assign: $(awk -F'\t' 'NR>1 && $4=="assigned"' "$OUT.assign.assignments.tsv" | wc -l) assigned rows of $(awk 'NR>1' "$OUT.assign.assignments.tsv" | wc -l) (one row per read x family)"
}
# assign on the FAMILIES copy table (the merged stage's phase 3): the same byte-identical levers the genome-wide
# sweep pre-registers recommended — `--skip-poa-diagnostic` (the POA homology pass is purely diagnostic; measured
# 6.8x on the heaviest family) and `--region-threads` (cross-contig rayon pool; byte-identical by construction) —
# are ON here by default instead of opt-in. Products: PREFIX.assign_fam.* (the catalog assign keeps PREFIX.assign.*).
stage_assign_fam() {
  # the skip lists of `assign` do not apply here: `merged` refuses them at start-up
  say "assign: per-read copy assignment on $OUT.fam.copies (families table; --skip-poa-diagnostic --region-threads $THREADS)"
  rs_run bam-contigs "$BAM" | awk -F'\t' '{print $1 ":0-" $2}' > "$OUT.regions.txt"
  # RUSTLE_READTHROUGH_JUNCTIONS is assemble-only (copy_assign refuses it here): dropped for this call alone, so the
  # merged.env record written after this phase still names it and a rerun resumes (round-24 audit)
  env -u RUSTLE_READTHROUGH_JUNCTIONS "$BIN/rustle" copy-assign "${SOLE[@]}" --bam "$BAM" --fasta "$FASTA" --regions "$OUT.regions.txt" \
    --families "$OUT.fam.copies.tsv" --copies-fa "$OUT.fam.copies.fa" \
    --skip-poa-diagnostic --region-threads "$THREADS" "${INSPECT_ASSIGN[@]}" --out "$OUT.assign_fam" > "$OUT.assign_fam.log" 2>&1
  say "assign: $(awk -F'\t' 'NR>1 && $4=="assigned"' "$OUT.assign_fam.assignments.tsv" | wc -l) assigned rows of $(awk 'NR>1' "$OUT.assign_fam.assignments.tsv" | wc -l) (one row per read x family)"
}
# The genome-wide entry point: assemble -> families -> assign(fam), one command. Resume: PREFIX.merged.env records
# the exact inputs/settings of a COMPLETED merged run (written only when all three phases finished); a phase is
# skipped only when that file matches AND the phase's product exists, so a stale product from another BAM/genome is
# never silently reused. A crashed run redoes the phases (the families all-vs-all replays from PREFIX.cache when
# the loci FASTA is unchanged — the expensive step is never repeated).
# seed_sec= keeps its two values for the default and primary pools (a finished run of either is still recognised); the all pool and
# a non-default width of the good pool add a line, so a finished run of one pool never stands in for another
merged_env() {
  printf 'bam=%s\nfasta=%s\nthreads=%s\nseed_sec=%s\nbridge=%s\n' "$(readlink -f "$BAM")" "$(readlink -f "$FASTA")" "$THREADS" \
    "$([ "$SEED_POOL" = primary ] && echo 0 || echo 1)" "$BRIDGE_MODE"
  # audit 2026-12-07: the paths alone did not notice a BAM or FASTA replaced under the same name; every stage said SKIPPED
  stat -L -c 'bam_stat %s %Y' "$BAM" 2>/dev/null || true; stat -L -c 'fasta_stat %s %Y' "$FASTA" 2>/dev/null || true
  if [ "$SEED_POOL" = all ]; then printf 'seed_pool=all\n'; fi
  if [ "$SEED_POOL" = own ]; then printf 'seed_pool=own mapq=%s ratio=%s\n' "${RUSTLE_SEED_OWN_MAPQ:-0}" "$RP_OWN_RATIO"; fi
  if [ "${RP_ASM_OWN:-0}" = 1 ]; then printf 'seed_pool_main=own mapq=%s ratio=%s\n' "${RUSTLE_SEED_OWN_MAPQ:-0}" "$RP_OWN_RATIO"; fi
  # as + gated (the rule before 2026-12-07) writes no line, so a record made before that date differs from today's default
  # (ms + all) and its assembly is redone, as it must be
  if { [ "$SEED_POOL" = own ] || [ "${RP_ASM_OWN:-0}" = 1 ]; } && [ "$RUSTLE_SEED_METRIC:$RUSTLE_SEED_TIES" != as:gated ]; then printf 'seed_metric=%s seed_ties=%s%s\n' "$RUSTLE_SEED_METRIC" "$RUSTLE_SEED_TIES" "$([ "$RUSTLE_SEED_TIES" = strict ] && echo " min_mapq=$RUSTLE_SEED_MIN_MAPQ tie_gap=$RUSTLE_SEED_TIE_GAP$([ "${RUSTLE_SEED_REPICK:-0}" != 1 ] || echo " repick=1")")"; fi
  if [ "$SEED_POOL" = good ] && [ "$SEED_RATIO" != 0.98 ]; then printf 'seed_ratio=%s\n' "$SEED_RATIO"; fi
  if [ "${RUSTLE_ONE_READ_LOCI:-}" = 0 ]; then printf 'one_read_loci=0\n'; fi
  if [ "${RUSTLE_ONE_READ_CHAINS:-}" = 0 ]; then printf 'one_read_chains=0\n'; fi
  if [ "${RUSTLE_SUPPORTED_ENDS:-3}" != 3 ]; then printf 'supported_ends=%s\n' "$RUSTLE_SUPPORTED_ENDS"; fi
  if [ "${RUSTLE_ALT_ENDS:-1}" != 1 ]; then printf 'alt_ends=%s\n' "$RUSTLE_ALT_ENDS"; fi
  if [ "${RUSTLE_FINAL_ENDS:-both}" != both ]; then printf 'final_ends=%s\n' "$RUSTLE_FINAL_ENDS"; fi
  if [ -n "${RUSTLE_NONCANON:-}" ]; then printf 'noncanon=%s\n' "$RUSTLE_NONCANON"; fi
  # written for the default 0 too: a record without the line is from the time when 1 was the default, and that run is redone
  if [ "${RUSTLE_FAMILY_MEMBERS:-0}" != 1 ]; then printf 'family_members=%s\n' "${RUSTLE_FAMILY_MEMBERS:-0}"; fi
  if [ "${RUSTLE_FAMILY_FRAGMENTS:-0}" != 0 ]; then printf 'family_fragments=%s\n' "$RUSTLE_FAMILY_FRAGMENTS"; fi
  if [ "${RUSTLE_FAMILY_MIN_EXONS:-3}" != 3 ]; then printf 'family_min_exons=%s\n' "$RUSTLE_FAMILY_MIN_EXONS"; fi
  printf 'misaligned=%s\n' "${RUSTLE_MISALIGNED:-1}"   # written for the default too: a record without the line is from before the filter, and that run is redone
  printf 'contained=%s\n' "${RUSTLE_CONTAINED:-1}"   # as misaligned
  printf 'separate_loci=%s\n' "${RUSTLE_SEPARATE_LOCI:-1}"   # as misaligned
  printf 'primed_pieces=%s\n' "${RUSTLE_PRIMED_PIECES:-1}"   # as misaligned
  printf 'unspanned=%s\n' "${RUSTLE_UNSPANNED:-1}"   # as misaligned
  if [ "${RUSTLE_UNALIGNED_ENDS:-0}" != 0 ]; then printf 'unaligned_ends=%s\n' "$RUSTLE_UNALIGNED_ENDS"; fi
  if [ "${RUSTLE_PARTNER_DROP:-0}" != 0 ]; then printf 'partner_drop=%s\n' "$RUSTLE_PARTNER_DROP"; fi
  if [ "${RUSTLE_TEMPLATE_SWITCH:-1}" != 1 ]; then printf 'template_switch=%s\n' "$RUSTLE_TEMPLATE_SWITCH"; fi
  if [ "${RUSTLE_LONG_INTRON_RIVAL:-1}" != 1 ]; then printf 'long_intron_rival=%s\n' "$RUSTLE_LONG_INTRON_RIVAL"; fi
  if [ "${RP_ASM_JUNCTIONS:-strict}" != strict ]; then printf 'asm_junctions=%s\n' "$RP_ASM_JUNCTIONS"; fi
  if [ "${RUSTLE_UNSPLICED_RELATIVES:-0}" != 0 ]; then printf 'unspliced_relatives=%s\n' "$RUSTLE_UNSPLICED_RELATIVES"; fi
  if [ "${RUSTLE_UNSPLICED_MEMBERS:-1}" != 1 ]; then printf 'unspliced_members=%s\n' "$RUSTLE_UNSPLICED_MEMBERS"; fi
  if [ "${RUSTLE_FAMILIES_ADDITIONS:-1}" != 1 ]; then printf 'families_additions=%s\n' "$RUSTLE_FAMILIES_ADDITIONS"; fi
  if [ "${RUSTLE_LOCUS_EXON_UNION:-1}" != 1 ]; then printf 'locus_exon_union=%s\n' "$RUSTLE_LOCUS_EXON_UNION"; fi
  if [ -n "$CONTIG" ]; then printf 'contig=%s\n' "$CONTIG"; fi
  # the SEDEF sidecar the families stage picks up when RUSTLE_SEDEF_BED is unset (round-4 audit)
  if [ -z "${RUSTLE_SEDEF_BED+x}" ] && [ -s "$FASTA.sedef.bed" ]; then stat -L -c "sedef_sidecar %s %Y" "$FASTA.sedef.bed"; fi
  if [ -z "${RUSTLE_EXCLUDE_BED+x}" ] && [ -s "$FASTA.exclude.bed" ]; then stat -L -c "exclude_sidecar %s %Y" "$FASTA.exclude.bed"; fi
  # every RUSTLE_* knob changes some stage's products: a resume must not skip a stage run with other values (audit 2026-11-07)
  # minus the speed knobs the driver derives from the allocation (threads, read budget): products are byte-identical across
  # them, and a resume in a differently sized job must not redo every stage (audit 2026-11-19)
  env | grep -E '^(RUSTLE|PSV)_' | grep -vE '^RUSTLE_(BIN|DRIVER|BAM_THREADS|REGION_READ_BUDGET|FAMILY_THREADS|STAR_THREADS|REGION_THREADS)=' | sort || true
  # and the binaries: a rebuild must rerun the stages it changes, not replay the old products (audit 2026-11-07, second pass)
  local b; for b in rustle; do
    [ -n "${BIN:-}" ] && [ -e "$BIN/$b" ] && stat -L -c "bin $b %s %Y" "$BIN/$b"
  done; true
}
stage_merged() {
  # computed once, before stage_families sets RUSTLE_SEDEF_BED from the sidecar: the record written at the end used to lack
  # the sedef_sidecar line the next run's check has, so a genome with FASTA.sedef.bed never resumed
  local env_ok=0 env_now rec_t=0; env_now=$(merged_env)
  if [ -f "$OUT.merged.env" ] && [ "$(cat "$OUT.merged.env")" = "$env_now" ]; then env_ok=1; rec_t=$(stat -c %Y "$OUT.merged.env"); fi
  # a product rewritten after the record (a separate `assemble` / `families` on this prefix) is not the merged run's (audit 2026-11-19)
  recorded() { [ -s "$1" ] && [ "$(stat -c %Y "$1")" -le "$rec_t" ]; }
  # removed before any phase runs (a run that dies midway must not leave the record vouching for its products), and once one
  # phase runs every later phase runs too (its input changed), as in stage_all
  rm -f "$OUT.merged.env"
  if [ "$env_ok" = 1 ] && recorded "$OUT.gtf"; then
    say "merged: phase 1 assemble SKIPPED ($OUT.gtf present, env matches)"
  else
    stage_assemble; env_ok=0
  fi
  if [ "$env_ok" = 1 ] && recorded "$OUT.fam.copies.tsv"; then
    say "merged: phase 2 families SKIPPED ($OUT.fam.copies.tsv present, env matches)"
  else
    stage_families; env_ok=0
  fi
  if [ "$env_ok" = 1 ] && recorded "$OUT.assign_fam.assignments.tsv"; then
    say "merged: phase 3 assign SKIPPED ($OUT.assign_fam.assignments.tsv present, env matches)"
  else
    stage_assign_fam
  fi
  printf '%s\n' "$env_now" > "$OUT.merged.env"
  say "merged: done (env recorded in $OUT.merged.env; phases skip on the next identical run)"
}
# flag's first step alone: the loci's reads, mixture test and consensus (PREFIX.flag_scan.*). It reads only the BAM and the
# loci, an assemble product, so `all` runs it in the background from the end of assemble (round-39 audit: A119b families +
# assign + scan 890 s overlapped vs ~1,137 s serial, products identical).
stage_flag_scan() {
  [ -n "$GFF" ] || fam_gtf_guard flag
  local LOCI=${GFF:-$FAM_GTF}
  say "flag: scan $BAM on $LOCI"
  "$BIN/rustle" missing-copy-flag --bam "$BAM" --fasta "$FASTA" --loci "$LOCI" ${GFF:+--gff "$GFF"} --index x --threads "$JOB_THREADS" \
    --out "$OUT.flag_scan" --scan-only > "$OUT.flag_scan.log" 2>&1 \
    || { local rc=$?; echo "[rustle_pipeline] flag: the scan failed (exit $rc, see $OUT.flag_scan.log)" >&2; exit "$rc"; }
}
stage_flag() {
  [ -n "$INDEX" ] || { echo "flag needs --index (splice .mmi of the primary genome)" >&2; exit 2; }
  # the loci to scan: the annotation with --gff, else the de novo loci `families` reads (bridges are relations, not loci)
  [ -n "$GFF" ] || fam_gtf_guard flag
  local LOCI=${GFF:-$FAM_GTF} cand=()
  # with --candidates, the two missing sources corroborate: the verdict table's `missing_candidate` column names a flagged candidate on
  # the row's locus (a candidates table older than PREFIX.fam.copies.tsv was made for other families: an error)
  if [ "$CANDIDATES" = 1 ] && [ -s "$OUT.cand.candidates.tsv" ]; then
    [ ! "$OUT.cand.candidates.tsv" -ot "$OUT.fam.copies.tsv" ] \
      || { echo "[rustle_pipeline] $OUT.cand.candidates.tsv is older than $OUT.fam.copies.tsv (families ran again): run the candidates stage again, or drop --candidates" >&2; exit 2; }
    cand=(--candidates "$OUT.cand.candidates.tsv")
  fi
  if [ "${RP_FLAG_SCAN_DONE:-0}" = 1 ]; then say "flag: scan ran in the background ($OUT.flag_scan.scan.tsv)"; else stage_flag_scan; fi
  say "flag: align + verdict"
  # a FASTA as --index (the --low-mem profile) is indexed on the fly in INDEX_GB-Gbp parts; a prebuilt .mmi is used as it is
  local igb=()
  case "$INDEX" in *.mmi) ;; *) igb=(--index-gb "$INDEX_GB");; esac
  "$BIN/rustle" missing-copy-flag --bam "$BAM" --fasta "$FASTA" --loci "$LOCI" --index "$INDEX" --threads "$MM_THREADS" "${igb[@]}" \
    "${CONFIRM[@]}" "${FOREIGN[@]}" "${cand[@]}" --out "$OUT.flag" --from-scan "$OUT.flag_scan" > "$OUT.flag.log" 2>&1 \
    || { local rc=$?; echo "[rustle_pipeline] flag: align + verdict failed (exit $rc, see $OUT.flag.log)" >&2; exit "$rc"; }
  say "flag: $(grep -o 'verdicts: .*' "$OUT.flag.log")"
  if [ ${#cand[@]} -gt 0 ]; then say "flag: $(grep -o '[0-9]* flagged candidates with a nearest locus; [0-9]* rows name one' "$OUT.flag.log") (missing_candidate column)"; fi
}
# index: the splice index flag aligns its consensus sequences against (shared next to the FASTA, below). `-I INDEX_GB` Gbp per part: the default
# 8 gives one part for a mammalian genome (the figures' index, ~13 GB to hold); --index-gb 1 / --low-mem writes ~1-Gbp parts
# that flag loads one at a time (minimap2 --split-prefix merges their hits: near-identical, not byte-identical).
# The index depends on the FASTA, the part size and minimap2 alone, so it is SHARED by every run on that genome when it can be
# (round-2 audit: each run directory built its own ~13 GB copy): in RUSTLE_INDEX_DIR when set, else next to the FASTA unless
# the FASTA lies under $HOME (large files stay off the home quota), as <FASTA name>.splice.I<GB>G.mmi; otherwise, or when that
# directory takes no new file, PREFIX.splice.mmi. Its .key (FASTA path, size, mtime, part size, minimap2 version) must match
# to be reused; it is built under a temporary name and renamed, so a concurrent run never reads half of it.
index_key() { printf 'fasta=%s\nfasta_stat=%s\nindex_gb=%s\nminimap2=%s\n' "$(readlink -f "$FASTA")" "$(stat -Lc '%s %Y' "$FASTA")" "$INDEX_GB" "$("${RUSTLE_MINIMAP2:-minimap2}" --version 2>/dev/null)"; }
index_path() {
  local f d p probe; f=$(readlink -f "$FASTA"); d=${RUSTLE_INDEX_DIR:-$(dirname "$f")}
  if [ -z "${RUSTLE_INDEX_DIR:-}" ] && [[ "$f" == "$(readlink -f "$HOME")"/* ]]; then echo "$OUT.splice.mmi"; return; fi
  p="$d/$(basename "$f").splice.I${INDEX_GB}G.mmi"; probe="$p.probe.$$"
  if { [ -s "$p" ] && [ "$(cat "$p.key" 2>/dev/null)" = "$(index_key)" ]; } || { : > "$probe"; } 2>/dev/null; then rm -f "$probe"; echo "$p"
  else echo "$OUT.splice.mmi"; fi
}
stage_index() {
  local idx=${INDEX:-$(index_path)} key; key=$(index_key)
  if [ -s "$idx" ] && [ "$(cat "$idx.key" 2>/dev/null)" = "$key" ]; then say "index: $idx present"; return 0; fi
  rm -f "$idx.key"
  say "index: minimap2 -x splice -I ${INDEX_GB}G -d $idx"
  # a failed or killed build must not leave a ~13 GB partial index beside a shared genome (audit 2026-11-19)
  # added to the EXIT trap, not replacing it: the owner's trap removes the driver snapshot (line ~289)
  local prev_trap; prev_trap=$(trap -p EXIT | sed "s/^trap -- '//; s/' EXIT\$//")
  trap "rm -f '$idx.tmp.$$'; $prev_trap" EXIT
  "${RUSTLE_MINIMAP2:-minimap2}" -x splice -I "${INDEX_GB}G" -t "$JOB_THREADS" -d "$idx.tmp.$$" "$FASTA" > "$OUT.index.log" 2>&1 \
    || { rm -f "$idx.tmp.$$"; echo "[rustle_pipeline] index: minimap2 failed (see $OUT.index.log)" >&2; exit 1; }
  mv -f "$idx.tmp.$$" "$idx"; if [ -n "$prev_trap" ]; then trap "$prev_trap" EXIT; else trap - EXIT; fi
  printf '%s\n' "$key" > "$idx.key"
}
# stage_all_env STAGE: what a finished `all` stage was run with; a stage is skipped only when it matches (and its product is there)
stage_all_env() {
  merged_env
  printf 'candidates=%s\nlegacy=%s\ngff=%s\nindex=%s\nindex_gb=%s\nregion_threads=%s\npoa=%s\n' "$CANDIDATES" "$LEGACY_CATALOG" \
    "$GFF" "${INDEX:-$OUT.splice.mmi}" "$INDEX_GB" "${RUSTLE_REGION_THREADS:-8}" "${RUSTLE_POA_DIAGNOSTIC:-0}"
  printf 'max_window_records=%s\n' "$MAX_WINDOW_RECORDS"
  # settings only one stage reads go only into that stage's record (a flag-only option re-runs flag alone; round-23 audit),
  # and the driver itself everywhere (a default flipped here reaches no binary stat; round-10 audit)
  case "$1" in
    flag) printf 'confirm=%s\nforeign=%s\n' "${CONFIRM[*]-}" "${FOREIGN[*]-}";;
    candidates) printf 'delta=%s\ncand_max=%s\n' "$DELTA" "$CAND_MAX";;
    catalog|assign) printf 'inspect=%s\n' "$INSPECT";;
  esac
  [ -f "$0" ] && stat -L -c "driver %s %Y" "$0"; true
}
# stage_all: every stage as its own driver call under /usr/bin/time (PREFIX.<stage>.time: wall seconds, peak RSS of the stage's
# process tree, exit). Resume: a stage whose product exists and is not newer than its time record (a direct stage call rewrote
# it), whose time record says exit 0 and whose OWN settings record PREFIX.<stage>.env matches is skipped — until one stage runs,
# after which every later stage runs too. A stage's record is removed before it runs and written only when it succeeds, so a
# failed or killed stage is redone and the stages before it are not; `--from` writes no record for the stages it skips.
stage_all() {
  local plan=(assemble:"$OUT.gtf" families:"$OUT.fam.copies.tsv")
  if [ "$LEGACY_CATALOG" = 1 ]; then plan+=(catalog:"$OUT.cat.copies.tsv")
  elif [ "$CANDIDATES" = 1 ]; then plan+=(candidates:"$OUT.cand.candidates.tsv"); fi
  # register 1903 (user, 2026-11-22): the copies stage of `all` is the family report; assign only on request or where its inputs are asked for
  # `all` never runs the legacy `assign` (no switch brings it back): after --candidates or --legacy-catalog it is called by name
  plan+=(copies:"$OUT.copies.families.tsv")
  # row 2480, DEFAULT (user 2026-12-18): unset = on when the genome has the SD BED the families stage weighs its links with; 0 off, 1 required
  local sdb=${RUSTLE_SEDEF_BED-$FASTA.sedef.bed}
  case "${RUSTLE_SD_CONTEXT-}" in
    0) ;;
    1) plan+=(sdcontext:"$OUT.fam.sd_context.tsv") ;;
    "") if [ "$sdb" = sdscan ] || [ "$sdb" = sdscan-sedef ] || { [ -n "$sdb" ] && [ -s "$sdb" ]; }; then plan+=(sdcontext:"$OUT.fam.sd_context.tsv"); fi ;;
    *) echo "[rustle_pipeline] RUSTLE_SD_CONTEXT must be 0 or 1 (got '$RUSTLE_SD_CONTEXT')" >&2; exit 2 ;;
  esac
  local env_now ran=0 st prod args=("${ORIG_ARGS[@]}")
  # audit 2026-11-19: the child stages get this run's pool explicitly; without it a child `assemble` took the assemble-alone
  # default (primary, register 1812) while PREFIX.assemble.env recorded good
  if [ -n "${SEED_POOL:-}" ]; then args+=(--seed-pool "$SEED_POOL"); fi
  # GNU time: the system's, else one on PATH or pixi's (`pixi global install time`; compute nodes have no /usr/bin/time)
  local gtime=/usr/bin/time; [ -x "$gtime" ] || gtime=$(PATH="$PATH:${HOME:-}/.pixi/bin" type -P time || true)
  # timed NAME CMD...: CMD, then its wall (and peak memory, with GNU time) in PREFIX.NAME.time.tmp; compute nodes without GNU time
  # (r1543 e2e, 2026-11-06) record the wall only
  timed() {
    if [ -n "$gtime" ]; then "$gtime" -f $'wall_s\t%e\npeak_rss_kb\t%M' -o "$OUT.$1.time.tmp" "${@:2}"; return; fi
    local s0=$SECONDS rc=0; "${@:2}" || rc=$?; printf 'wall_s\t%s\n' "$(( SECONDS - s0 ))" > "$OUT.$1.time.tmp"; return "$rc"
  }
  export RP_ALL=1   # the stage calls below are part of `all`: assemble leaves the guided assembly to this loop
  # round 7 of the speed audit (2026-12-07): PREFIX.cache/paf kept every all-vs-all of every earlier setting (100 MB and more
  # each, never removed). A whole run whose families stage ran drops the entries it neither wrote nor replayed (a replay
  # rewrites the entry's USED file). RUSTLE_CACHE_PRUNE=0 = keep everything, as before.
  local cache_stamp="" fam_ran=0
  if [ -n "${RUSTLE_CACHE_DIR:-}" ] && [ -z "$FROM_STAGE$TO_STAGE" ] && [ "${RUSTLE_CACHE_PRUNE:-1}" != 0 ]; then
    mkdir -p "$RUSTLE_CACHE_DIR" && rm -f "$RUSTLE_CACHE_DIR"/.all.* && cache_stamp="$RUSTLE_CACHE_DIR/.all.$$" && : > "$cache_stamp" || cache_stamp=""   # a failed run's stamp goes first
  fi
  # families, assign, index and flag all run minimap2: a missing one fails at start, not after the assembly (round-13 audit)
  command -v "${RUSTLE_MINIMAP2:-minimap2}" > /dev/null || { echo "[rustle_pipeline] no ${RUSTLE_MINIMAP2:-minimap2} on PATH (families, assign and flag run it); set RUSTLE_MINIMAP2 or PATH" >&2; exit 2; }
  if [ "$CANDIDATES" = 0 ] && [ -z "${RUSTLE_EXCLUDE_BED+x}" ] && [ -s "$FASTA.exclude.bed" ]; then export RUSTLE_EXCLUDE_BED=$FASTA.exclude.bed; fi   # the sidecar, as assign resolves it
  if [ "$NO_FLAG" = 0 ]; then
    # no --index: the default profile builds the shared FASTA.splice.I<GB>G.mmi (index stage); --low-mem aligns against the FASTA itself,
    # indexed on the fly in INDEX_GB-Gbp parts (no index file on disk)
    if [ -z "$INDEX" ] && [ "$LOW_MEM" = 1 ]; then INDEX=$FASTA; args+=(--index "$FASTA")
    elif [ -z "$INDEX" ]; then INDEX=$(index_path); plan+=(index:"$INDEX"); args+=(--index "$INDEX"); fi
    plan+=(flag:"$OUT.flag.missing_copy.tsv")
    # flag holds the memory peak (2026-12-22, 0.4-0.6 GB BAMs, 8 threads): 25-27 GB, 15-17 GB with --low-mem, 7-10 GB with --no-flag too
    local mk=${JOB_MEM_KB:-0}
    if [ "$mk" -gt 0 ] && [ "$mk" -lt $(( (LOW_MEM == 1 ? 20 : 32) * 1048576 )) ] && [[ "${TO_STAGE:-flag}" = flag ]]; then
      echo "[rustle_pipeline] WARNING: $(( mk / 1048576 )) GB of memory may be too little for stage flag (small mammalian samples peaked at 25-27 GB, 15-17 GB with --low-mem). With --low-mem --no-flag they peaked at 7-10 GB; --no-flag leaves out the missing-copy calls. Continuing with flag on." >&2
    fi
  fi
  # audit 2026-12-07: candidates reads the index, so it is resolved without `flag` too and its step comes before candidates
  if [ "$CANDIDATES" = 1 ]; then
    if [ -z "$INDEX" ]; then INDEX=$(index_path); plan+=(index:"$INDEX"); args+=(--index "$INDEX"); fi
    if [[ " ${plan[*]} " == *" index:"* ]]; then
      local it np=(); for it in "${plan[@]}"; do case "$it" in index:*) ;; candidates:*) np+=(index:"$INDEX" "$it") ;; *) np+=("$it") ;; esac; done; plan=("${np[@]}")
    fi
  fi
  local v; for v in "$FROM_STAGE" "$TO_STAGE"; do   # a misspelled --to ran every stage, a misspelled --from none
    [ -z "$v" ] || [[ " ${plan[*]%%:*} " == *" $v "* ]] || { echo "[rustle_pipeline] --from/--to '$v' is not a stage of this run (${plan[*]%%:*})" >&2; exit 2; }
  done
  local started=1; [ -n "$FROM_STAGE" ] && started=0
  # round-38 audit: the index depends on the FASTA alone, so a missing or stale one is built in the background from the start
  # (under assemble, which is BAM-bound) instead of after assign: ~130 s off a new genome's first run. Its step below waits.
  local idx_pid="" scan_pid="" flag_bg=0
  if [[ " ${plan[*]} " == *" index:"* ]] && [ -z "$FROM_STAGE$TO_STAGE" ] \
     && ! { [ -s "$INDEX" ] && [ "$(cat "$INDEX.key" 2>/dev/null)" = "$(index_key)" ]; }; then
    ( timed index bash "$0" index "${args[@]}" ) 2> "$OUT.index.bg.err" &
    idx_pid=$!
    say "all: index building in the background ($INDEX)"
  fi
  # round 46: the guided assembly is a side product of assemble, written once assemble is behind us (run or skipped) and
  # outside the plan, so writing it never makes a later stage rerun
  local guided_due=0; [ -n "${GUIDE:-}" ] && guided_due=1
  # round 60: a process and everything below it, children first found then killed (flag's align has a minimap2 child that
  # `pkill -P` on the background driver did not reach)
  # round 66: the layered assembly finishing in the background (PREFIX.final.pid, not a child of this shell)
  [ "$LOW_MEM" = 1 ] || export RP_LAYERS_BG=1 RP_ONELOCI_SIDE=1
  all_oneloci() { ( RP_ONELOCI_SIDE=0; RUSTLE_ONE_READ_CHAINS=0; stage_oneloci ) || say "all: the one-read loci side file failed (see $OUT.oneloci.log); every other product is complete"; }
  # the layered run of PREFIX.final.pid is alive only when its pid runs on this host with the recorded start time
  final_alive() {
    local p h t; read -r p h t < "$OUT.final.pid" 2>/dev/null || return 1
    [ -n "$p" ] && [ "$h" = "$(hostname)" ] && [ "$(proc_start "$p")" = "$t" ] && kill -0 "$p" 2>/dev/null
  }
  all_layers_wait() {
    # the background side products (below) wait for the layered assembly themselves: never two reports at once
    if [ -n "${side_pid:-}" ]; then all_side_wait; fi
    [ -s "$OUT.final.pid" ] || return 0
    while final_alive; do sleep 0.2; done
    # a layered run that failed (out of memory beside the base run) leaves no $OUT.final.gtf: the next `all` makes it again
    if [ -s "$OUT.final.rc" ] && [ ! -s "$OUT.final.gtf" ]; then rm -f "$OUT.assemble.env"; say "all: no layered assembly $OUT.final.gtf (see $OUT.final.log); assemble is not recorded as done"; fi
    if [ -e "$OUT.final.async" ]; then   # the report ran in the background beside the stages (RP_LAYERS_ASYNC)
      if [ -e "$OUT.final.reported" ]; then rm -f "$OUT.final.async" "$OUT.final.reported" "$OUT.final.base.gtf" "$OUT.final.rc" "$OUT.final.pid"; return 0; fi
      rm -f "$OUT.final.pid" "$OUT.final.async" "$OUT.assemble.env"; rm -rf "$OUT.seedpool.d"
      echo "[rustle_pipeline] the report of the layered assembly of $OUT stopped before finishing: rerun to redo assemble" >&2; exit 1
    fi
    if [ ! -s "$OUT.final.rc" ]; then
      # it ended without writing its code (killed): the assembly has to run again
      rm -f "$OUT.final.pid" "$OUT.assemble.env" "$OUT.final.raw.gtf"
      echo "[rustle_pipeline] the layered assembly of $OUT stopped before finishing (no $OUT.final.rc): rerun to redo assemble" >&2; exit 1
    fi
    # audit 2026-12-12: the post-steps append to PREFIX.final.gtf, so a run killed among them and resumed appended twice
    # (the same one-read models, the same ids). The layered run's own file is kept until they are through and put back first.
    if [ -s "$OUT.final.raw.gtf" ]; then cp -f "$OUT.final.raw.gtf" "$OUT.final.gtf"
    elif [ -s "$OUT.final.gtf" ]; then cp -p "$OUT.final.gtf" "$OUT.final.raw.gtf.tmp" && mv -f "$OUT.final.raw.gtf.tmp" "$OUT.final.raw.gtf"; fi
    layered_report; rm -f "$OUT.final.raw.gtf" "$OUT.final.base.gtf" "$OUT.final.rc" "$OUT.final.pid"   # the exit code was read above (round 9 of the speed audit); the pid file goes last: a run killed in the post-steps redoes them
  }
  time_record() { { cat "$OUT.$1.time.tmp" 2>/dev/null | grep -E '^(wall_s|peak_rss_kb)' || true; printf 'exit\t%s\n' "$2"; } > "$OUT.$1.time"; rm -f "$OUT.$1.time.tmp"; }
  all_bg_stop() {
    if [ -n "$scan_pid" ]; then kill_tree "$scan_pid"; fi
    rm -f "$OUT.final.gtf.app.tmp" "$OUT.final.gtf.frag.tmp" "$OUT.final.gtf.frag.tmp.echo.tsv" "$OUT.frac_rescue.gtf.tmp" "$OUT.frac_rescue.gtf.union.tmp" "$OUT.frac_rescue.pre.gtf" "$OUT.frac_rescue.pre.gtf.tmp" "$OUT.frac_rescue.pre.gtf.union.tmp" "$OUT.end_rescue.gtf.tmp" "$OUT.oneread.cut.gtf.tmp" "$OUT.final.raw.gtf.tmp"
    if [ -n "${hap_pid:-}" ]; then kill_tree "$hap_pid"; rm -f "$OUT.hap.bg.err"; fi
    if [ -n "${sdc_pid:-}" ]; then kill_tree "$sdc_pid"; rm -f "$OUT.sdcontext.bg.err" "$OUT.fam.sd_context.tsv.tmp"; fi
    if [ -n "${mc_pid:-}" ]; then kill_tree "$mc_pid"; rm -f "$OUT.multicopy.bg.err" "$OUT.multicopy.gtf.tmp" "$OUT.multicopy.tsv.tmp"; fi
    if [ -n "${side_pid:-}" ]; then kill_tree "$side_pid"; rm -f "$OUT.side.bg.err" "$OUT".earlyends.gtf.tmp "$OUT".earlyends.gtf.tmp.log "$OUT".capstarts.gtf.tmp "$OUT".oneread.gtf.tmp "$OUT".oneread.ranked.gtf.tmp "$OUT".oneread.promoted.gtf.tmp "$OUT".ranked.gtf.tmp "$OUT.chainscore.gtf.tmp" "$OUT.final.gtf.tmp" "$OUT.final.gtf.ptc.tmp" "$OUT.final.gtf.rep.tmp" "$OUT.oneloci.gtf.tmp" "$OUT".named.gtf.tmp "$OUT".final.named.gtf.tmp; fi
    # only a layered run that is still going is stopped, and then assemble must run again (its record goes); a finished one
    # keeps its pid file, so the rerun's all_layers_wait still applies the chain score and ptc steps to PREFIX.final.gtf
    if [ -s "$OUT.final.pid" ] && final_alive; then
      kill_tree "$(cut -d' ' -f1 "$OUT.final.pid")"; rm -f "$OUT.final.pid" "$OUT".final_run.* "$OUT.assemble.env" "$OUT.final.raw.gtf" "$OUT.final.async"
      [ "${RUSTLE_SEEDPOOL_KEEP:-0}" != 0 ] || rm -rf "$OUT.seedpool.d"
    fi
  }
  # round 9 of the speed audit (2026-12-07): a stopped `all` (scancel, Ctrl-C, timeout) ends its background jobs and removes
  # their unfinished files, as a failed stage does; bash runs this once the stage in the foreground has ended
  trap 'all_bg_stop; rm -f "${cache_stamp:-}" "$OUT".*.time.tmp "$OUT".fam.*.tmp "$OUT".famreps.fam.*.tmp "$OUT".multicopy.d/u.fam.*.tmp "$OUT".copies.ties.tsv.gz*.tmp "$OUT".fam.dpm*; rm -rf "$OUT.fam.unspliced.d"; exit 143' TERM INT HUP   # the stage's time record and a half-written alignment (stop test of 2026-12-07)
  all_guided() {
    guided_due=0
    all_layers_wait   # register 1934: the guided rule reads $OUT.final.gtf, so the layered assembly has to be whole first
    if [ ! -s "$OUT.guided.gtf" ] || [ "$OUT.guided.gtf" -ot "$OUT.gtf" ] || [ "$OUT.guided.gtf" -ot "$GUIDE" ] || { [ -s "$OUT.final.gtf" ] && [ "$OUT.guided.gtf" -ot "$OUT.final.gtf" ]; }; then
      say "all: guided"; bash "$0" guided "${args[@]}" || { [ "${in_side:-0}" = 0 ] || exit 4; all_bg_stop; say "all: guided FAILED; see $OUT.guided.log"; exit 1; }
    fi
  }
  # rows 1721 / 1722, default since 2026-11-14 (user): PREFIX.earlyends.gtf is a side product of assemble like the guided
  # assembly, outside the plan (nothing reads it, so it never makes a stage rerun) and written last so no other product waits
  # for its BAM pass. RUSTLE_EARLYENDS=0 turns it off. A failure is reported and leaves every other product complete.
  # shortcut: runs after the last stage (A119b +168 s at 72 threads); move it beside families if that wall matters
  # --names: named copies of PREFIX.gtf / PREFIX.final.gtf, outside the plan like the side assemblies (nothing reads them)
  all_names() {
    [ -n "${NAMES:-}" ] && [ -s "$OUT.gtf" ] || return 0   # :- as the dispatch tests run stage_all on its own
    if [ ! -s "$OUT.named.gtf" ] || [ "$OUT.named.gtf" -ot "$OUT.gtf" ] || [ "$OUT.named.gtf" -ot "$NAMES" ] || { [ -s "$OUT.final.gtf" ] && [ ! "$OUT.final.named.gtf" -nt "$OUT.final.gtf" ]; }; then
      say "all: names"
      bash "$0" names "${args[@]}" || say "all: names FAILED (see $OUT.names.log); every other product is complete"
    fi
  }
  # rows 2170 / 2171 / 2173: the strict family table, a side product like earlyends, after the last stage, with or without
  # --gff. OPT-IN again since 2026-12-06 (user, after rows 2174 / 2175: gain on human only, harm on one mouse sample):
  # RUSTLE_STRICT_FAMILIES=1 turns it on. Missing tools are reported and are not a failure: every other product is complete.
  all_proteins() {
    [ "${RUSTLE_STRICT_FAMILIES:-0}" = 1 ] && [ -s "$OUT.gtf" ] && [ -s "$OUT.fam.clusters.tsv" ] && [ -s "$OUT.fam.copies.tsv" ] || return 0
    local t need="gffread"; [ "$(pf_align)" = sw ] || need="$need blastp"; [ -z "${GFF:-}" ] || need="$need orfanage miniprot"
    for t in $need; do command -v "$t" > /dev/null || { say "all: strict family table skipped (no $t on PATH); $OUT.fam.copies.tsv is the family table"; return 0; }; done
    # audit 2026-12-12: the PF_ settings and the repeat sidecar are this product's own record (no RUSTLE_ name, no stage record)
    local pe; pe=$(env | grep '^PF_' | sort; [ ! -s "${FASTA:-}.protein_repeats.bed" ] || stat -L -c "repeats %s %Y" "$FASTA.protein_repeats.bed")
    if [ ! -s "$OUT.fam.strict.copies.tsv" ] || [ "$OUT.fam.strict.copies.tsv" -ot "$OUT.fam.copies.tsv" ] || [ "$OUT.fam.strict.copies.tsv" -ot "$OUT.gtf" ] \
       || [ "$(cat "$OUT.proteins.side.env" 2>/dev/null)" != "$pe" ]; then
      say "all: proteins (strict family table)"
      bash "$0" proteins "${args[@]}" && printf '%s\n' "$pe" > "$OUT.proteins.side.env" || say "all: proteins FAILED (see $OUT.proteins.log); $OUT.fam.strict.copies.tsv is not written, every other product is complete"
    fi
  }
  # register 2213 (user 2026-12-08: a default): haplotypes per gene, isoform and junction use by haplotype; a side product
  # after the last stage like the strict table. RUSTLE_HAPLOTYPES=0 = off. A failure is reported, the run goes on.
  all_haplotypes() {
    [ "${RUSTLE_HAPLOTYPES:-1}" != 0 ] && [ -s "$OUT.gtf" ] && [ -s "${BAM:-}" ] || return 0
    local g=$OUT.final.gtf; [ -s "$g" ] || g=$OUT.gtf
    if [ ! -s "$OUT.hap.genes.tsv" ] || [ "$OUT.hap.genes.tsv" -ot "$g" ] || { [ -s "$OUT.fam.loci.tsv" ] && [ "$OUT.hap.genes.tsv" -ot "$OUT.fam.loci.tsv" ]; } \
       || { [ "${RUSTLE_HAP_PHASED:-1}" != 0 ] && [ -s "${FASTA:-}" ] && [ ! -s "$OUT.hap.vcf" ]; } \
       || { [ "${RUSTLE_HAP_HOM:-0}" = 1 ] && [ ! -s "$OUT.hom.tsv" ]; } \
       || [ "$(cat "$OUT.hap.side.env" 2>/dev/null)" != "$(env | grep '^HAP_' | sort)" ]; then   # HAP_ settings (audit 2026-12-12)
      say "all: haplotypes"
      bash "$0" haplotypes "${args[@]}" && { env | grep '^HAP_' | sort > "$OUT.hap.side.env" || true; } || say "all: haplotypes FAILED (see $OUT.hap.log); every other product is complete"
    fi
  }
  # row 2569, DEFAULT (user 2026-12-21): stage `graph` last, every stage's result on the family graphs; changes no product.
  # Unset = on when seqwish and vg are on PATH (pixi environment `graph`), else a note; RUSTLE_GRAPH=0 off, =1 required (missing
  # tools or a failure stop the run). Not run again while PREFIX.graph/aggregate.tsv is newer than every input it joins.
  all_graph() {
    [ "${RUSTLE_GRAPH:-}" != 0 ] && [ -s "$OUT.fam.copies.tsv" ] || return 0
    if ! command -v seqwish > /dev/null || ! command -v vg > /dev/null; then
      [ "${RUSTLE_GRAPH:-}" != 1 ] || { say "all: graph needs seqwish and vg on PATH (pixi environment \`graph\`)"; exit 2; }
      say "all: graph skipped: seqwish / vg not on PATH (pixi environment \`graph\`; RUSTLE_GRAPH=0 = off)"; return 0
    fi
    local a=$OUT.graph/aggregate.tsv f
    if [ -s "$a" ]; then
      for f in fam.copies.tsv final.gtf gtf hap.vcf copies.ties.tsv.gz copies.psv.tsv copies.em.tsv copies.copies.tsv fam.copy_label.tsv \
               flag.missing_copy.tsv provenance.family_reads.tsv.gz hap.reads.tsv.gz placed.fa; do
        [ ! -e "$OUT.$f" ] || [ "$OUT.$f" -ot "$a" ] || { a=; break; }
      done
      [ -z "$a" ] || return 0
    fi
    say "all: graph"
    bash "$0" graph "${args[@]}" || { [ "${RUSTLE_GRAPH:-}" != 1 ] || exit 1; say "all: graph FAILED (see $OUT.graph.log); every other product is complete"; }
  }
  all_earlyends() {
    [ "${RUSTLE_EARLYENDS:-1}" != 0 ] && [ -s "$OUT.gtf" ] || return 0
    if [ ! -s "$OUT.earlyends.gtf" ] || [ "$OUT.earlyends.gtf" -ot "$OUT.gtf" ]; then
      say "all: earlyends"
      bash "$0" earlyends "${args[@]}" || say "all: earlyends FAILED (see $OUT.earlyends.log); $OUT.earlyends.gtf is not written, every other product is complete"
    fi
  }
  # rows 1717 / 1720, default since 2026-11-14 (user): PREFIX.capstarts.gtf, a side product like earlyends. Human-tested only;
  # the stage's self-check refuses a library without usable cap G (both gorilla libraries), which is reported and not a failure.
  # A refusal newer than PREFIX.gtf is not retried, so a rerun of `all` does not repeat the BAM pass.
  # rows 1766 / 1806, default since 2026-11-20 (user): the one-read tiers as side products like earlyends, outside the plan
  # (nothing reads them): PREFIX.oneread.gtf (strict) and PREFIX.oneread.ranked.gtf (every one-read chain the default lacks,
  # scored; a ranking, not a filter), plus PREFIX.oneread.promoted.gtf with partner libraries. Costs a second assemble at a
  # floor of one read and two BAM passes. RUSTLE_ONEREAD_TIER=0 turns it off. A failure leaves every other product complete.
  all_oneread() {
    [ "${RUSTLE_ONEREAD_TIER:-1}" != 0 ] && [ -s "$OUT.gtf" ] || return 0
    if [ -s "$OUT.oneread.ranked.gtf" ] && [ ! "$OUT.oneread.ranked.gtf" -ot "$OUT.gtf" ]; then return 0; fi
    say "all: oneread"
    bash "$0" oneread "${args[@]}" || say "all: oneread FAILED (see $OUT.oneread.log); every other product is complete"
  }
  # both due: one pass over the BAM writes both (the two calls after it then find their files up to date)
  all_ends_caps() {
    [ "${RUSTLE_EARLYENDS:-1}" != 0 ] && [ "${RUSTLE_CAPSTARTS:-1}" != 0 ] && [ -s "$OUT.gtf" ] || return 0
    { [ ! -s "$OUT.earlyends.gtf" ] || [ "$OUT.earlyends.gtf" -ot "$OUT.gtf" ]; } || return 0
    if [ -s "$OUT.capstarts.gtf" ] && [ ! "$OUT.capstarts.gtf" -ot "$OUT.gtf" ]; then return 0; fi
    if [ ! "$OUT.capstarts.log" -ot "$OUT.gtf" ] && grep -q '^capstarts refused' "$OUT.capstarts.log" 2>/dev/null; then return 0; fi
    say "all: earlyends + capstarts (one pass)"
    RP_EARLYENDS_TOO=1 bash "$0" capstarts "${args[@]}" || say "all: capstarts wrote no $OUT.capstarts.gtf (see $OUT.capstarts.log); every other product is complete"
  }
  all_capstarts() {
    [ "${RUSTLE_CAPSTARTS:-1}" != 0 ] && [ -s "$OUT.gtf" ] || return 0
    if [ -s "$OUT.capstarts.gtf" ] && [ ! "$OUT.capstarts.gtf" -ot "$OUT.gtf" ]; then return 0; fi
    if [ ! "$OUT.capstarts.log" -ot "$OUT.gtf" ] && grep -q '^capstarts refused' "$OUT.capstarts.log" 2>/dev/null; then return 0; fi
    say "all: capstarts"
    bash "$0" capstarts "${args[@]}" || say "all: capstarts wrote no $OUT.capstarts.gtf (see $OUT.capstarts.log); every other product is complete"
  }
  # 2026-12-06: the side products that read nothing of families or copies (earlyends and capstarts: PREFIX.gtf and the BAM;
  # the one-read tiers: also PREFIX.final.gtf, so they wait for the layered assembly and its report first) start once
  # assemble is behind us and run beside families and copies, whose all-vs-all leaves cores idle (the shortcut noted above
  # all_earlyends). all_side_wait comes before every later call of them, which then find the files up to date. Not under --low-mem.
  # side_ran: the side job ran these steps; a step that failed there is not run a second time below (its warning is in the log)
  local side_pid="" hap_pid="" mc_pid="" sdc_pid="" side_ran=0 mc_mm="" fam_mm=""
  all_side_start() {
    [ -z "$side_pid" ] && [ "$side_ran" = 0 ] && [ "$LOW_MEM" = 0 ] && [ -s "$OUT.gtf" ] || return 0
    # --guide runs here after the layered run (audit 2026-12-17: in the foreground, families waited for the whole layered tail)
    ( in_side=1; all_oneloci; all_ends_caps; all_earlyends; all_capstarts; all_layers_wait; [ "$guided_due" = 0 ] || all_guided; all_names; all_oneread ) 2> "$OUT.side.bg.err" & side_pid=$!; side_ran=1; guided_due=0
  }
  all_side_wait() { [ -n "$side_pid" ] || return 0; local rc=0; wait "$side_pid" || rc=$?; side_pid=""; cat "$OUT.side.bg.err" >&2; rm -f "$OUT.side.bg.err"
    # audit 2026-12-07: its steps only warn, so non-zero means the layered assembly was killed (all_layers_wait): not "done"
    [ "$rc" != 4 ] || { all_bg_stop; say "all: guided FAILED; see $OUT.guided.log"; exit 1; }
    [ "$rc" = 0 ] || { all_bg_stop; say "all: FAILED, the layered assembly did not finish (no $OUT.final.gtf); rerun"; exit 1; }; }
  # --to STAGE: finish the background work before stopping after $st. Called as a plain command, never in `&&` / `if`:
  # there bash turns set -e off for the whole call tree, and a failed copy would go on to delete the guard files
  all_to_stop() {
    [ "$guided_due" = 0 ] || all_guided; all_layers_wait; all_names; all_side_wait; [ "$side_ran" = 1 ] || { all_oneloci; all_ends_caps; all_earlyends; all_capstarts; all_oneread; }; say "all: stopped after $st (--to $TO_STAGE); product $prod"; }
  for item in "${plan[@]}"; do
    st=${item%%:*}; prod=${item#*:}; env_now=$(stage_all_env "$st")
    # guided: in the side job when there is one (all_side_start), else here, before the stage (it needs only the layered report)
    case "$st" in index|assemble) ;; *) all_side_start ;; esac
    if [ "$guided_due" = 1 ] && [ "$st" != assemble ]; then all_guided; fi
    if [ "$st" = index ] && [ -n "$idx_pid" ]; then
      ran=1; rm -f "$OUT.$st.env"; say "all: index (waiting for the background build)"
      local rc=0; wait "$idx_pid" || rc=$?; cat "$OUT.index.bg.err" >&2; rm -f "$OUT.index.bg.err"
      time_record "$st" "$rc"
      if [ "$rc" != 0 ]; then
        all_bg_stop   # round 41
        say "all: $st FAILED (exit $rc); see $OUT.$st.time and $OUT.index.log"; exit "$rc"
      fi
      printf '%s\n' "$env_now" > "$OUT.$st.env"; continue
    fi
    if [ "$st" = flag ] && [ -n "$scan_pid" ]; then
      local src=0; wait "$scan_pid" || src=$?; cat "$OUT.flag_scan.bg.err" >&2; rm -f "$OUT.flag_scan.bg.err"
      if [ "$flag_bg" = 1 ]; then
        # round 55: the background job was the whole stage (scan, align, verdict); its wall is the align + verdict part
        ran=1; rm -f "$OUT.$st.env"
        time_record "$st" "$src"
        [ "$src" = 0 ] || { all_bg_stop; say "all: flag FAILED in the background (exit $src); see $OUT.flag_scan.log and $OUT.flag.log"; exit "$src"; }
        say "all: flag ran in the background"; printf '%s\n' "$env_now" > "$OUT.$st.env"; continue
      fi
      [ "$src" = 0 ] || { all_bg_stop; say "all: flag scan FAILED in the background (exit $src); see $OUT.flag_scan.log"; exit "$src"; }
      export RP_FLAG_SCAN_DONE=1
    fi
    if [ "$started" = 0 ]; then
      if [ "$st" = "$FROM_STAGE" ]; then started=1; else say "all: $st skipped (--from $FROM_STAGE)"; continue; fi
    fi
    if [ "$RESUME" = 1 ] && [ "$ran" = 0 ] && [ -s "$prod" ] && [ -f "$OUT.$st.env" ] && [ "$(cat "$OUT.$st.env")" = "$env_now" ] \
       && grep -qx $'exit\t0' "$OUT.$st.time" 2>/dev/null && [ ! "$prod" -nt "$OUT.$st.time" ]; then
      say "all: $st SKIPPED ($prod present, settings unchanged)"
      # --to STAGE must stop here too when the stage itself was up to date (before 2026-11-20 a resumed `--to` run went on)
      if [ -n "$TO_STAGE" ] && [ "$st" = "$TO_STAGE" ]; then all_to_stop; return 0; fi
      continue
    fi
    ran=1; [ "$st" != families ] || fam_ran=1
    if [ "$st" = families ] && [ "${RUSTLE_FAMILY_MEMBERS:-0}" = dna ]; then all_layers_wait; fi   # the stage appends to $OUT.final.gtf
    # speed 2026-12-18: the multi-copy extension at the head of copies reads PREFIX.gtf, the families GTF, the floor-1 run and the
    # BAM, nothing families writes, so it runs beside families; copies takes its product (a failed one is run there again).
    # RUSTLE_MULTICOPY_EARLY=0 = in copies, as before. Not under --low-mem (a third all-vs-all beside the two of families).
    if [ "$st" = families ] && [ -z "$mc_pid" ] && [ "$LOW_MEM" = 0 ] && [ "${RUSTLE_MULTICOPY_EARLY:-1}" != 0 ] && [ "${RUSTLE_COPIES_EXTEND:-1}" = 1 ] \
       && [[ " ${plan[*]} " == *" copies:"* ]] && [ "${TO_STAGE:-}" != families ]; then
      # speed 2026-12-18: three all-vs-alls side by side (families, famreps, multicopy) had 2 x MM_THREADS threads; 5/8 for
      # families (split with famreps) and 1/2 for multicopy end together (human: end of the three 122 -> 111 s, products identical;
      # 11/16 + 7/16, 12/16 + 7/16, 13/16 + 6/16 and 11/16 + 1/2 measured no better). Row 2500 (2026-12-19): multicopy is the
      # stage copies waits for, so it takes the 5/8 and families (with famreps) the 1/2: human 241 -> 222 s, products identical
      # (3/8 families + 3/4 multicopy: 233 s)
      [ "${MM_THREADS:-0}" -lt 16 ] || { mc_mm=$((MM_THREADS * 5 / 8)); fam_mm=$((MM_THREADS / 2)); }
      RP_MM_THREADS=$mc_mm RP_ASM_MAIN=0 RP_ONELOCI=0 RUSTLE_MULTICOPY_EQ=${RUSTLE_MULTICOPY_EQ:-0} bash "$0" multicopy_bg "${args[@]}" 2> "$OUT.multicopy.bg.err" & mc_pid=$!
    fi
    local mc_done=0 sdc_done=0
    if [ "$st" = copies ] && [ -z "$sdc_pid" ] && [ "$LOW_MEM" = 0 ] && [[ " ${plan[*]} " == *" sdcontext:"* ]] && [ "${TO_STAGE:-}" != copies ]; then
      bash "$0" sdcontext_bg "${args[@]}" 2> "$OUT.sdcontext.bg.err" & sdc_pid=$!
    fi
    if [ "$st" = sdcontext ] && [ -n "$sdc_pid" ]; then
      wait "$sdc_pid" && [ -s "$OUT.fam.sd_context.tsv" ] && sdc_done=1; sdc_pid=""; cat "$OUT.sdcontext.bg.err" >&2; rm -f "$OUT.sdcontext.bg.err"
    fi
    if [ "$st" = copies ] && [ -n "$mc_pid" ]; then
      wait "$mc_pid" && [ -s "$OUT.multicopy.gtf" ] && [ -s "$OUT.multicopy.tsv" ] && mc_done=1; mc_pid=""; cat "$OUT.multicopy.bg.err" >&2; rm -f "$OUT.multicopy.bg.err"
    fi
    # audit 2026-12-13: the haplotype report reads the layered GTF, the fold table and the BAM, none of which the copies stage
    # writes, so it runs beside that stage (26 s on a human sample) once the side job, which waits for the layered GTF, has ended
    if [ "$st" = copies ] && [ -z "${TO_STAGE:-}" ] && [ "$LOW_MEM" = 0 ] && [ -z "$hap_pid" ] && [ -n "$side_pid" ] && ! kill -0 "$side_pid" 2> /dev/null; then
      ( all_haplotypes ) 2> "$OUT.hap.bg.err" & hap_pid=$!
    fi
    rm -f "$OUT.$st.env" "$OUT.all.env"   # all.env: the single record of builds before 2026-11-07
    say "all: $st"
    local rc=0
    timed "$st" env "RP_MULTICOPY_DONE=$mc_done" "RP_SDCONTEXT_DONE=$sdc_done" "RP_MM_THREADS=$([ "$st" = families ] && [ -n "$mc_pid" ] && echo "$fam_mm")" "RP_ASM_MAIN=$([ "$st" = assemble ] && echo "$RP_ASM_OWN" || echo 0)" "RP_ONELOCI=$([ "$st" = assemble ] && echo 1 || echo 0)" bash "$0" "$st" "${args[@]}" || rc=$?
    time_record "$st" "$rc"
    if [ "$rc" != 0 ]; then
      # round-41 audit: a background scan must not outlive the run (it writes PREFIX.flag_scan.* in place; a rerun's own scan
      # would race it). A background index build is left to finish: it writes a temporary name and renames.
      all_bg_stop
      say "all: $st FAILED (exit $rc); see $OUT.$st.time and the stage's log"; exit "$rc"
    fi
    # audit 2026-12-03: a stage that ended on its fallback (copies without its extension, assemble without its own pool) exits 0
    # but is not recorded, so the next `all` runs it again and does not print SKIPPED over a missing product
    if [ "$st" = copies ] && [ "${RUSTLE_COPIES_EXTEND:-1}" != 0 ] && [ ! -s "$OUT.copies.gtf" ]; then say "all: copies ended without $OUT.copies.gtf; not recorded as done"
    elif [ "$st" = assemble ] && [ -e "$OUT.seedpool.failed" ]; then say "all: assemble fell back to the good pool; not recorded as done"
    else printf '%s\n' "$env_now" > "$OUT.$st.env"; fi
    # round-39 audit: assemble just ran, so flag will run: its scan starts now, under families and assign. Not under --low-mem
    # (round 40): that profile bounds memory, and the scan (A119b 16.6 GB) would sit beside families' all-vs-all.
    if [ "$st" = assemble ] && [ "$LOW_MEM" = 0 ] && [[ " ${plan[*]} " == *" flag:"* ]] && [ -z "$FROM_STAGE$TO_STAGE" ]; then
      # round 55: align + verdict read the scan, the loci and the index, nothing of families or assign, so the whole stage
      # runs there (A119b: 42 s no longer after assign) unless the verdict waits for something: the candidates table
      # (--candidates) or an index still being built in the background (a genome's first run)
      if [ "$CANDIDATES" = 0 ] && [ -z "$idx_pid" ]; then
        flag_bg=1; bash "$0" flag_bg "${args[@]}" 2> "$OUT.flag_scan.bg.err" & scan_pid=$!
        say "all: flag (scan, align, verdict) running in the background"
      else
        bash "$0" flag_scan "${args[@]}" 2> "$OUT.flag_scan.bg.err" & scan_pid=$!
        say "all: flag scan running in the background"
      fi
    fi
    if [ -n "$TO_STAGE" ] && [ "$st" = "$TO_STAGE" ]; then all_to_stop; return 0; fi
  done
  all_layers_wait
  all_names
  all_side_wait
  # --low-mem / no side job: earlyends + capstarts in one BAM pass too (audit 2026-12-21, human: peak 1.05 v 0.93 GB, far under
  # the families peak; 7 s less); all_capstarts below then finds its file up to date
  [ "$side_ran" = 1 ] || { all_oneloci; all_ends_caps; all_earlyends; }
  all_proteins
  if [ -n "$hap_pid" ]; then wait "$hap_pid" || true; hap_pid=""; cat "$OUT.hap.bg.err" >&2; rm -f "$OUT.hap.bg.err"
  else all_haplotypes; fi   # not a second time after a failed background run
  [ "$side_ran" = 1 ] || { all_capstarts; all_oneread; }
  all_graph
  if [ -n "$cache_stamp" ]; then
    if [ "$fam_ran" = 1 ] && [ -d "$RUSTLE_CACHE_DIR/paf" ]; then
      local ce cn=0
      for ce in "$RUSTLE_CACHE_DIR"/paf/*/; do
        [ -d "$ce" ] || continue
        if [ "$ce" -nt "$cache_stamp" ] || [ "${ce}USED" -nt "$cache_stamp" ] || [ "${ce}DONE" -nt "$cache_stamp" ]; then continue; fi
        rm -rf "${ce:?}"; cn=$((cn + 1))
      done
      [ "$cn" = 0 ] || say "all: $cn alignment cache entries of earlier settings removed from $RUSTLE_CACHE_DIR/paf (RUSTLE_CACHE_PRUNE=0 keeps them)"
    fi
    rm -f "$cache_stamp"
  fi
  say "all: done. stage, wall, peak memory:"
  for item in "${plan[@]}"; do
    st=${item%%:*}
    awk -F'\t' -v st="$st" '$1=="wall_s"{w=$2} $1=="peak_rss_kb"{m=$2} END{printf "[rustle_pipeline]   %-11s %8.0f s  %s\n", st, w, m=="" ? "  peak n/a (no GNU time)" : sprintf("%6.1f GB", m/1048576)}' "$OUT.$st.time" >&2
  done
}
case "$STAGE" in
  merged) stage_merged;;
  assemble) rp_oneloci=${RP_ONELOCI:-0}; export RP_ONELOCI=0; RP_F1_EARLY=$rp_oneloci; stage_assemble; if [ "$rp_oneloci" = 1 ]; then
      if [ "${RP_ONELOCI_SIDE:-0}" = 1 ] && [ "${RUSTLE_UNSPLICED_RELATIVES:-0}" = 0 ] && [ "${RUSTLE_ENDS_PARALLEL:-1}" != 0 ] && [ -s "$OUT.gtf" ] && ln -f "$OUT.gtf" "$OUT.gtf.pre" 2>/dev/null; then
        ( stage_ends ) & RP_ENDS_PID=$!; stage_oneloci; [ -z "$RP_ENDS_PID" ] || wait "$RP_ENDS_PID"; rm -f "$OUT.gtf.pre"
      else stage_ends; stage_unspliced_relatives; stage_oneloci; fi; famsync_cand; fi; if [ -n "${GUIDE:-}" ] && [ -z "${RP_ALL:-}" ]; then stage_guided; fi; if [ -n "${NAMES:-}" ] && [ -z "${RP_ALL:-}" ]; then stage_names; fi;; guided) stage_guided;; names) stage_names;; eqclasses) stage_eqclasses;; famwise) stage_famwise;; psi) stage_psi;; multicopy) stage_multicopy;; siblings) stage_siblings;; oneread) stage_oneread || exit $?;; collapse) stage_collapse;; altends) stage_altends;; trunc5) stage_trunc5;; chainscore) stage_chainscore;; shiftdrop) stage_shiftdrop;; shortexons) stage_shortexons;; capstarts) stage_capstarts;; earlyends) stage_earlyends;; repeatloci) stage_repeatloci;; exonmap) stage_exonmap;; graphcmp) stage_graphcmp;; graph) stage_graph;; xlift) stage_xlift;; relatives) stage_relatives;; sdcontext) stage_sdcontext;; sdcore) stage_sdcore;; famreps) stage_famreps;; families) stage_families;; candidates) stage_candidates;; catalog) stage_catalog;;
  assign) stage_assign;; copies) stage_copies;; copies_bench) stage_copies_bench;; members) stage_members;; proteins) stage_proteins;; bridge) stage_bridge;; famgtf) stage_famgtf;; pseudogenes) stage_pseudogenes;; haplotypes) stage_haplotypes;; hapcompare) stage_hapcompare;; placed) stage_placed;; provenance) stage_provenance;; flag) stage_flag;; flag_scan) stage_flag_scan;; index) stage_index;;
  # `all`'s background runs beside families / copies (speed 2026-12-18): their own names, so the dispatch tests can tell them apart
  multicopy_bg) RP_MC_TIES=1 stage_multicopy;; sdcontext_bg) RP_SDCONTEXT_BG=1 stage_sdcontext;;
  # `all`'s background flag stage: the scan, then align + verdict, whose wall goes to PREFIX.flag.time
  flag_bg) stage_flag_scan; export RP_FLAG_SCAN_DONE=1; fb0=$SECONDS; stage_flag; printf 'wall_s\t%s\n' "$(( SECONDS - fb0 ))" > "$OUT.flag.time.tmp";;
  # --legacy-catalog: `assign` reads the legacy catalog, so `all` builds it; --candidates: `all` runs the (opt-in) candidates stage
  all) stage_all;;
  *) echo "unknown stage $STAGE" >&2; exit 2;;
esac
say "done"

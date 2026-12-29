//! The hub of the commands on reads and assemblies (seeding, scoring, rescue, one-read chains, proteins); `rustle --help` lists them.

use anyhow::Result;
use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "utilities", about = "Commands on reads and assemblies")]
pub struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
pub enum Cmd {
    /// Per-sample read counts on a final assembly (multi-sample runs): transcript_id, gene_id, one column per sample.
    SampleCounts {
        #[arg(long)]
        gtf: String,
        /// Comma-separated BAMs.
        #[arg(long)]
        bam: String,
        /// Comma-separated sample names, one per BAM.
        #[arg(long)]
        samples: String,
        #[arg(long)]
        out: String,
        /// How a read that fits several transcripts is shared: em-ends (default since row 2325: EM with the fit of the
        /// read's ends), em (plain EM), even (1/k each, the table before 2026-12-10).
        #[arg(long, default_value = "em-ends")]
        split: rustle::sample_counts::Split,
        /// A read whose primary alignment has the same ms as others of the read is shared equally over those places where it fits a
        /// transcript (row 2668); without: it counts at its primary
        #[arg(long)]
        share_ties: bool,
        /// With --share-ties: the genes whose reads fit another gene equally well: gene_id, other_gene (* = any), the reads of the gene's
        /// count that do, its count; all samples together. `rustle usage` labels their transcripts
        #[arg(long, requires = "share_ties")]
        shared: Option<String>,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Guided mode (register 1622, rule G1d, src/guide.rs): the de novo GTF plus the guide transcripts that have a
    /// full-chain primary alignment, minus de novo chains the guide explains or that lack support outside it.
    Guide {
        /// The de novo assembly (PREFIX.gtf); never modified.
        #[arg(long)]
        gtf: String,
        /// The guide annotation, GTF (plain or .gz) with transcript_id on its exon lines.
        #[arg(long)]
        guide: String,
        /// Coordinate-sorted, with its .bai.
        #[arg(long)]
        bam: String,
        #[arg(long)]
        out: String,
        /// Contigs read in parallel.
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
    /// End-artifact layer (register 1500, rule E): drop or tag models with an RT-switching junction or an A-run after the
    /// 3' end (> 60% A in 20 bp) that have reads <= 2. SQANTI3 6.1 definitions, our code (src/end_artifacts.rs).
    EndArtifacts {
        #[arg(long)]
        gtf: String,
        /// Genome FASTA with a .fai.
        #[arg(long)]
        fasta: String,
        #[arg(long)]
        out: String,
        #[arg(long, default_value = "drop", value_parser = ["drop", "tag"])]
        mode: String,
        /// Per-model flags: transcript_id, reads, rts, a_pct, flagged.
        #[arg(long)]
        flags: Option<String>,
        /// e = r1500 (RTS or A-run, reads <= 2); j = r1501 (exempt when a reads >= 3 model of the locus shares the junction
        /// or ends within 10 bp).
        /// k = r1502 (j for RTS; an A-run end is flagged only without an upstream PAS hexamer, any reads).
        #[arg(long, default_value = "e", value_parser = ["e", "j", "k"])]
        rule: String,
    },
    /// Extract one chromosome from a RefSeq GFF3 and write a gffread-style GTF.
    GffToGtf {
        /// RefSeq GFF3 (optionally gzipped).
        gff: String,
        /// Chromosome to extract.
        chrom: String,
        /// Output GTF path.
        out: String,
    },
    /// Collapse a GTF to loci, write BED, and optionally match against a reference.
    LocusBed {
        /// Predicted GTF.
        pred: String,
        /// Output prefix.
        #[arg(long)]
        out: String,
        /// Optional reference GTF.
        #[arg(long)]
        r#ref: Option<String>,
        /// Minimum reciprocal overlap.
        #[arg(long, default_value_t = 0.10)]
        min_overlap: f64,
    },
    /// Assembly-based paralog-specific copy number (parCN) orchestrator.
    Parcn {
        #[arg(long)]
        copies_fa: String,
        #[arg(long)]
        mat: String,
        #[arg(long)]
        pat: String,
        #[arg(long)]
        out: String,
        #[arg(long, default_value = "minimap2")]
        minimap2: String,
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
    /// Families whose copy windows hold more than --max records (docs/archive/2026-11/LEDGER_FAMILIES.md:3502 (GENOMEWIDE_FAST_2026-10-12.md)): writes OUT as
    /// `family<TAB>records` (records = the count reached, max + 1 when it stopped early), one row per deep family, sorted.
    WindowDepth {
        #[arg(long)]
        bam: String,
        /// The families stage's copy table (columns family_id, chrom, start, end by header name).
        #[arg(long)]
        copies: String,
        #[arg(long)]
        max: u64,
        /// as_table's molecules table: count only multi-placement molecules' records (what copy_assign holds with
        /// --skip-single-placement).
        #[arg(long)]
        molecules: Option<String>,
        /// copy_assign's read window around each copy (COPY_READ_PAD).
        #[arg(long, default_value_t = 50_000)]
        pad: u64,
        /// Count the records one by one (exact, slow on deep genomes) instead of the index estimate (the default).
        #[arg(long)]
        exact: bool,
        /// copy_assign's `--regions` file (`chrom:lo-hi` per line): each copy's window is clipped to the region holding
        /// the copy, as copy_assign clips it. Without it the window is the unclipped copy +- pad (an upper bound).
        #[arg(long)]
        regions: Option<String>,
        #[arg(long)]
        out: String,
    },
    /// PSV columns of every family of a copy catalog, WITHOUT reads (docs/archive/2026-11/LEDGER_COPIES.md:731 (PREREG_psv_semiglobal_engine_2026-10-12.md)):
    /// `discover_psvs_oriented` per family -> OUT.psv_cols.tsv / OUT.psv_copies.tsv (the `copy_assign --dump-psv`
    /// formats), OUT.psv_pos.tsv (each copy's genome position and base per column), OUT.time.tsv (seconds per family).
    PsvDiscover {
        /// The catalog copy table (`copy_assign --families` format).
        #[arg(long)]
        families: String,
        #[arg(long)]
        copies_fa: String,
        #[arg(long)]
        out: String,
        /// `semiglobal` (the default engine since 2026-10-12) or `global` (the previous banded DP).
        #[arg(long, default_value = "semiglobal")]
        engine: String,
        /// Keep only columns inside significant local blocks (always on with `--engine semiglobal`).
        #[arg(long)]
        blocks: bool,
        /// Only these families (one id per line).
        #[arg(long)]
        only: Option<String>,
        #[arg(long, default_value_t = 1)]
        threads: usize,
    },
    /// Augment the genome and copies table with flagged candidates.
    CandidateAugment {
        #[arg(long)]
        fasta: String,
        #[arg(long)]
        copies: String,
        #[arg(long)]
        copies_fa: String,
        #[arg(long)]
        regions: String,
        #[arg(long)]
        cand: String,
        #[arg(long)]
        out: String,
    },
    /// Segmental duplications of a genome with the vendored sedef-rs (`src/sedef/`;
    /// docs/superpowers/specs/2026-10-13-families-layered-hierarchy-design.md): seed -> chain -> refine -> decompose, written as
    /// OUT.sd.{candidates,blocks,pairs,segments,families,duplicons,params}.tsv + OUT.sd.anchors.bin, with the sandbox
    /// CLI's default parameters. `--version-key` prints the line the driver's `sd` stage keys its cache on, and exits.
    ///
    /// OUT.sd.bed holds the ok pairs (>= 90%) in SEDEF's final.bed format (34 columns, CIGAR in column 33), parsed by
    /// the pipeline's SEDEF BED readers (tools/sdcore.py, bench/denovo_eval/sdfit.py, --sd-down-weight-bed). Scan v5 writes one
    /// row per collinear run of a duplication's pieces (the stretches between aligned), seeds sketch values in up to
    /// 1000 windows, and keeps a tandem array's 8 largest pairs per block. In SD down-weighting (CHM13 family run, held-out)
    /// it links 7,970 of the edges SEDEF's BED links (10,169; v4 283) and loses 23 of SEDEF's 176 families (SEDEF's BED
    /// cut to >= 90% rows loses 20; v4 40): close to, not the same as, SEDEF's (SDSCAN5). Scan v5.2 also links a gene's
    /// pieces to its retrocopy's and refines each block with 15 kb flanks (unmasked seeds only): on four held-out CHM13
    /// family runs it loses 15 / 61 / 56 / 12 families (SEDEF's >= 90% rows 20 / 58 / 61 / 15).
    ///
    /// Gates: scan v1 failed V1/V1b (recall about 0.40 against SEDEF) and V2 (duplicons, held-out family score 0.5153
    /// against DupMasker; docs/archive/2026-11/LEDGER_FAMILIES.md:4038, register 1278-1280). Scan v4 (SDSCAN4,
    /// 2026-12-15) against SEDEF (pairs >= 90%, >= 1 kb): held-out CHM13 v2.0 chr1/9/15/16 recall 0.807, precision 0.979;
    /// whole CHM13 0.654 / 0.962, whole gorilla 0.674 / 0.959. Scan v5 (SDSCAN5): chr1/9/15/16 0.812 / 0.978; whole
    /// CHM13 0.699 / 0.961 in 72 min and 31.5 GB (v4 17 min), whole gorilla 0.746 / 0.925 in 63 min, 8 threads,
    /// --pairs-only; `--max-postings 200` gives v4's seeding and speed. Scan v5.2: chr1/9/15/16 0.833 / 0.970; whole
    /// CHM13 BED 0.880 / 0.908 in about 60 min and 60 GB with the masked pass (0.743 / 0.928 without it); whole gorilla 0.813 / 0.883. Decompose (duplicons, still unvalidated) adds
    /// ~1.4x the refine time.
    SdScan {
        /// Genome FASTA (plain, gzip or bgzip); sequences are named by the first word of their header.
        #[arg(long, required_unless_present = "version_key")]
        genome: Option<String>,
        /// Output prefix.
        #[arg(long, required_unless_present = "version_key")]
        out: Option<String>,
        /// Threads of the scan's own pool; the costs above were measured with 4.
        #[arg(long, short = 't', default_value_t = 4)]
        threads: usize,
        /// Print the version key the driver's `sd` stage hashes into its cache key, and exit (no genome needed).
        #[arg(long)]
        version_key: bool,
        /// Stop after refine: write the candidates, blocks, pairs, anchors and params tables only (for scoring pairs).
        #[arg(long)]
        pairs_only: bool,
        /// Seed: a sketch hash in more windows than this pairs nothing (default 1000, scan v5; v4: 200, which left
        /// duplications with more than ~100 near-identical copies unseeded). Changes the version key.
        #[arg(long)]
        max_postings: Option<usize>,
        /// Chain: keep a block with no unmasked seed when one with is within this many bp on both copies (default 15000; 0 = SEDEF's rule).
        #[arg(long)]
        upper_reach: Option<u64>,
        /// Refine: pairs kept from a block whose sides overlap (a tandem array against itself; default 128, was 8).
        #[arg(long)]
        tandem_pairs: Option<usize>,
        /// Skip the masked pass (on by default since SDSCAN5 Amendment 8): the genome searched without its soft-masked bases
        /// (BISER's projection), the SDs found under 1 Mb with copies within 2x in length added to PREFIX.sd.bed (SDs
        /// through nearly fully masked sequence, as satellites, which unmasked seeds cannot start).
        #[arg(long)]
        no_masked_pass: bool,
    },
    /// SEDEF's own `align` + `stats` steps on given seed rows, ported from SEDEF e603a5c (register row 2552): the seeds
    /// (sd-scan's PREFIX.sd.bed: A in cols 1-3, B in 4-6, B's strand in col 10) are extended, merged, chained, aligned
    /// and refined as `sedef align bucket / generate` does, and reported as `sedef stats generate` does; the output is
    /// SEDEF's final.bed (34 columns, sorted as sedef.sh sorts it). Row 2542c: sd-scan rows + these steps reproduce
    /// SEDEF's Soto families without SEDEF's 8-12 h search.
    SdSedef {
        /// Genome FASTA (soft-masked; plain, gzip or bgzip); sequences are named by the first word of their header.
        #[arg(long)]
        genome: String,
        /// Seed rows (sd-scan's BED, or SEDEF seed rows).
        #[arg(long)]
        seeds: String,
        /// Output BED.
        #[arg(long)]
        out: String,
        #[arg(long, short = 't', default_value_t = 4)]
        threads: usize,
        /// Seed rows with a side longer than this are skipped (run_sedef.sh SEDEF_MAX_SIDE).
        #[arg(long, default_value_t = 5_000_000)]
        max_side: i64,
        /// Also write PREFIX.windows.tsv (merged seed windows) and PREFIX.aligned.tsv (`align generate` rows).
        #[arg(long)]
        debug: Option<String>,
    },
    /// Tag multi-exon transcripts whose longest ORF stops early: `orf_len` and `ptc` on every transcript line (register
    /// 1766); the driver's `final_ptc` runs it.
    GtfPtc {
        gtf: String,
        fasta: String,
        out: String,
    },
    /// NMD call per multi-exon transcript that allows for partial transcripts (nmd / no / unknown / no_orf), as a
    /// table on stdout.; a helper, no driver step runs it.
    GtfNmd {
        gtf: String,
        fasta: String,
    },
    /// `cov` and `TPM` recomputed on every transcript line from its `reads` over the whole file, replacing any present
    /// (row 2499: rescued, one-read and guide models had none and the rest did not sum to 1e6). The driver runs it last on
    /// PREFIX.final.gtf and PREFIX.guided.gtf, with --bam (row 2607, DEFAULT, user 2026-12-22): from the counts of `sample-counts`
    /// (every primary read, a shortened one too, shared among the transcripts it fits), also written as `count`.
    GtfTpm {
        gtf: String,
        out: String,
        #[arg(long)]
        bam: Option<String>,
        /// Row 2623, opt-in: a read that has a transcript's introns and only runs past its end counts for it; this file gets the
        /// amounts per gene, where a read that shares at least half of its introns counts too
        #[arg(long, requires = "bam")]
        genes: Option<String>,
        /// A read whose primary alignment has the same ms as others of the read is shared equally over those places where it fits a
        /// transcript (row 2668); without: it counts at its primary
        #[arg(long)]
        share_ties: bool,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Reads in transcript orientation by their polyA tail, tail cut off: FASTQ on stdin -> FASTQ on stdout, counts on
    /// stderr (register 1973).; stage `map` runs it for ccs and ont-cdna.
    OrientReads,
    /// The frozen chain score as a filter: OUT = GTF without the multi-exon transcripts whose intron chain scores below
    /// the model's cut (register 1761 / 1813); reads RUSTLE_CHAINSCORE_TAU and RUSTLE_TRUNC5_RATIO. GTF2 is filtered by the same chain list.
    ChainScore {
        model: String,
        gtf: String,
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 16)]
        threads: usize,
        gtf2: Option<String>,
        out2: Option<String>,
        /// with GTF2 / OUT2: the fraction rescue of `frac-rescue` on this command's BAM pass (POLISH_REASONS, its output GTF)
        #[arg(long, num_args = 2, value_names = ["REASONS", "OUT"])]
        frac: Option<Vec<String>>,
        #[arg(long, default_value_t = 0.2)]
        frac_cut: f64,
        #[arg(long, default_value_t = 3.22)]
        frac_trunc5: f64,
    },
    /// The strict seeding pool (register 2143 / 2241): OUT.bam = the primary and supplementary records with mapping
    /// quality > --mapq and every record of a read tied within --gap of its best `ms`.; same records, same stdout line.
    SeedRule {
        bam: String,
        tab: String,
        out: String,
        #[arg(long)]
        mode: String,
        #[arg(long, default_value_t = 40, allow_negative_numbers = true)]
        mapq: i32,
        #[arg(long, default_value_t = 0)]
        gap: i64,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        #[arg(long, default_value_t = 0.99)]
        ratio: f64,
        #[arg(long)]
        repick: bool,
    },
    /// Fit the one-read ranking on labelled feature tables (register 1806). The weights agree with those of the shipped model's
    /// fit (a script on numpy) to rounding, not to the last bit (register 2355).
    OneReadFit { model: String, tables: Vec<String> },
    /// Keep the admitted one-read models whose one-read score reaches a cut (register 2250).
    OneReadCut { one: String, ranked: String, #[arg(allow_negative_numbers = true)] cut: f64, out: String },
    /// Spliced floor-1 transcripts where the assembly has none on that strand (register 1863).
    MulticopyCandidates {
        base: String,
        floor1: String,
        out: String,
        #[arg(long)]
        mono: bool,
    },
    /// Stage `multicopy`: BASE + the candidates whose locus is a copy of a family of >= 2 loci (register 1869).rs).
    MulticopySelect { base: String, cand: String, copies: String, out: String, table: String },
    /// Stage `multicopy`: tie-adjusted read counts on the transcript lines and the tie groups (register 1871).rs).
    MulticopyAnnotate { gtf: String, eq: String, out: String, groups: String },
    /// The short-exon repair (register 1753 / 1754 / 1757): reads that skip an exon of <= 15 bp are rewritten through it ->
    /// OUT_BAM, PREFIX.units.tsv, PREFIX.reads.tsv (src/short_exons.rs; no script).
    ShortExons {
        bam: String,
        fasta: String,
        out: String,
        prefix: String,
        #[arg(default_value_t = 16)]
        threads: usize,
        #[arg(default_value_t = 2)]
        min_reads: u32,
    },
    /// Pre-flight check of the reads: warnings on stderr, exit status 0.
    CheckReads {
        bam: String,
        fasta: String,
        #[arg(default_value_t = 100000)]
        n: usize,
    },
    /// Does the BAM hold long reads, with the multimappers Rustle reads? First N records; warnings on stderr, the read type
    /// minimap2's preset points to (flnc, ccs, ont-cdna, ont-drna or nothing) on stdout. Exit 3 = short reads (the driver
    /// refuses them), 4 = too few multimappers or no =/X CIGARs (the driver offers to realign), 0 = fine.
    CheckBam {
        bam: String,
        #[arg(default_value_t = 20000)]
        n: usize,
    },
    /// A seeding pool by rule (register 1942 / 1984 / 2204): every rule
    /// (`as`, `ms`, `msgap`, `asintron`, `anchor`, `janchor`, `own`, `ownties`); same records, same stdout line.
    PoolBam {
        bam: String,
        tab: String,
        out: String,
        #[arg(long)]
        rule: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Spare chains from the sub-chain and retained-intron rules when their read ends show an isoform of its own
    /// (register 2255).
    EndRescue {
        base: String,
        reasons: String,
        bam: String,
        final_gtf: String,
        out: String,
        #[arg(default_value_t = 16)]
        threads: usize,
        #[arg(long)]
        fasta: Option<String>,
    },
    /// Drop the echo transcripts of an assembly, or with --fragments its tied fragments (register 2242 / 2243).

    EchoFilter {
        gtf: String,
        bam: String,
        tab: String,
        out: String,
        #[arg(long, default_value_t = 3)]
        gap: i64,
        #[arg(long, default_value_t = 2)]
        min: u64,
        #[arg(long, default_value_t = 0.5)]
        share: f64,
        #[arg(long, default_value_t = 1)]
        threads: usize,
        #[arg(long)]
        fragments: bool,
    },
    /// Ranked one-read chains that a partner library also carries (register 1808).
    OneReadPromote { ranked: String, strict: String, out: String, bams: Vec<String> },
    /// FINAL.gtf without the weak spliced transcripts partner libraries of the same species should show and do not: at most --reads
    /// primary reads here with exactly the chain, none in any partner, though one of its introns is in >= --near spliced partner
    /// reads (register 2635, RUSTLE_PARTNER_DROP)
    PartnerDrop { gtf: String, bam: String, out: String, #[arg(required = true)] partners: Vec<String>, #[arg(long, default_value_t = 2)] reads: u64, #[arg(long, default_value_t = 100)] near: u64 },
    /// `echo-filter --fragments` (register 2243), the form the driver calls.
    TiedFragments {
        gtf: String,
        bam: String,
        tab: String,
        out: String,
        #[arg(long, default_value_t = 3)]
        gap: i64,
        #[arg(long, default_value_t = 1)]
        threads: usize,
    },
    /// One-read chains with no conflicting read and a complete reading frame, added to the assembly (register 1990).

    OneReadClean {
        base: String,
        f1: String,
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 4)]
        threads: usize,
        #[arg(default_value = "3")]
        min_introns: String,
        table: Option<String>,
    },
    /// One read as the seed of a locus, the side file (register 1987).
    OneReadLoci {
        base: String,
        cand: String,
        bam: String,
        table: String,
        out: String,
        #[arg(default_value_t = 4)]
        threads: usize,
        only: Option<String>,
    },
    /// One-read chains with junction support and a clean reading frame (register 1766).
    OneReadAdmit {
        default: String,
        floor1: String,
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 16)]
        threads: usize,
    },
    /// Every one-read chain the default lacks, ranked (register 1806).
    OneReadRank {
        model: String,
        default: String,
        floor1: String,
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 16)]
        threads: usize,
    },
    /// One ranked list of an assembly (register 1880 / 2126).
    RankedList {
        final_gtf: String,
        ranked: String,
        out: String,
        #[arg(long)]
        tail_tables: Option<String>,
        #[arg(long)]
        tail: Option<String>,
    },
    /// Keep the fraction-dropped chains the chain score rates highly (register 2244).
    FracRescue {
        base: String,
        reasons: String,
        bam: String,
        fasta: String,
        final_gtf: String,
        model: String,
        out: String,
        #[arg(default_value_t = 16)]
        threads: usize,
        #[arg(long, default_value_t = 0.2)]
        cut: f64,
        #[arg(long, default_value_t = 3.22)]
        trunc5: f64,
    },
    /// GTF without the 5' truncation chains (register 1677, stage `trunc5`).rs).
    Trunc5 { gtf: String, bam: String, out: String, #[arg(default_value_t = 16)] threads: usize },
    /// GTF without the weaker shifted-site chains with indels beside the moved intron (stage `shiftdrop`).rs).
    Shiftdrop { gtf: String, bam: String, out: String, #[arg(default_value_t = 8)] threads: usize },
    /// Alternative 3' ends as attributes of the transcript lines (stage `altends`).
    /// (src/gtf_filters.rs).
    AltEnds { gtf: String, bam: String, fasta: String, out: String, #[arg(default_value_t = 8)] threads: usize },
    /// FINAL.gtf without the transcripts whose intron > 200 kb is a cross-copy jump, and the table of every such intron
    /// (register 2511, RUSTLE_LONG_INTRON_RIVAL).rs).
    LongIntronRival { bam: String, gtf: String, out_gtf: String, out_tsv: String, #[arg(default_value_t = 10)] window: i64, #[arg(default_value_t = 8)] threads: usize },
    /// GTF without the transcripts of one intron that has a direct repeat of --min bases or more at its two edges
    /// (template switching; register 2631, RUSTLE_TEMPLATE_SWITCH)
    TemplateSwitch { gtf: String, fasta: String, out: String, #[arg(long, default_value_t = 10)] min: usize },
    /// GTF without the transcripts of one intron that every read with exactly this chain misaligns within 3 bases of (register 2678,
    /// RUSTLE_MISALIGNED)
    Misaligned { gtf: String, bam: String, out: String, #[arg(default_value_t = 8)] threads: usize },
    /// GTF without the spliced transcripts whose reads have 30 or more unaligned bases at an end (register 2688, RUSTLE_UNALIGNED_ENDS)
    UnalignedEnds { gtf: String, bam: String, out: String, #[arg(default_value_t = 8)] threads: usize },
    /// GTF without the unspliced transcripts of 3 kb or more of which no read covers half (register 2686, RUSTLE_UNSPANNED)
    Unspanned { gtf: String, bam: String, out: String, #[arg(default_value_t = 8)] threads: usize },
    /// GTF without the transcripts of fewer than 5 reads that lie wholly inside a longer one (register 2682, RUSTLE_CONTAINED)
    Contained { gtf: String, out: String },
    /// GTF without the transcripts that join two loci with under a tenth of the reads of each, and with one gene_id per separate piece
    /// (register 2683, RUSTLE_SEPARATE_LOCI)
    SeparateLoci { gtf: String, out: String },
    /// GTF without the pieces of longer transcripts that priming inside the RNA made, when the library shows such priming (register
    /// 2684, RUSTLE_PRIMED_PIECES)
    PrimedPieces { gtf: String, fasta: String, out: String },
    /// IN.gtf + one single-exon model per place of unspliced reads that are spliced like a gene elsewhere (register 1995,
    /// RUSTLE_UNSPLICED_RELATIVES=1).rs).
    UnsplicedRelatives { gtf: String, bam: String, table: String, out: String, #[arg(default_value_t = 4)] threads: usize },
    /// Coding region, protein and source of the reading frame of every transcript (stage `proteins`): OUT.gtf, OUT.faa, OUT.tsv.
    /// gffread on PATH, with --annotation also orfanage and miniprot.
    TranscriptProteins(transcript_proteins::Args),
    /// Protein families of the assembly's genes, from the products of `transcript-proteins` (stage `proteins`): OUT.all.tsv,
    /// OUT.no_open.tsv, OUT.units.tsv. Settings: PF_ALIGN=sw|blastp, PF_MEASURE=similar, PF_CLUSTER=mcl, PF_SW_SCORE, PF_MASK_BED,
    /// PF_UNIT_OWN (src/utilities/protein_families.rs).
    ProteinFamilies { prefix: String, out: String, #[arg(default_value_t = 8)] threads: usize },
    /// Unspliced loci that joined no spliced locus, placed by their best protein (stage `famgtf`, RUSTLE_PROTEIN_MEMBERS):
    /// PREFIX.fam.protein_members.tsv. miniprot on PATH.
    ProteinMembers(protein_members::Args),
    /// Loci without a protein of their own, each in the gene family of the best protein aligned to its transcripts (stage
    /// `bridge`): OUT.paf, OUT.copies.tsv. gffread and miniprot on PATH.
    ProteinBridge(protein_bridge::Args),
}

mod multicopy_rescue;
mod short_exons;
mod gtf_filters;
mod protein_bridge;
mod protein_families;
mod protein_members;
mod protein_sw;
mod transcript_proteins;

pub fn main(argv: Vec<String>) -> Result<()> {
    let cli = Cli::parse_from(argv);
    match cli.cmd {
        Cmd::ShortExons { bam, fasta, out, prefix, threads, min_reads } => short_exons::run(&bam, &fasta, &out, &prefix, threads, min_reads),
        Cmd::GffToGtf { gff, chrom, out } => gff_to_gtf::run(&gff, &chrom, &out),
        Cmd::TranscriptProteins(a) => transcript_proteins::run(a),
        Cmd::ProteinFamilies { prefix, out, threads } => protein_families::run(&prefix, &out, threads),
        Cmd::ProteinMembers(a) => protein_members::run(a),
        Cmd::ProteinBridge(a) => protein_bridge::run(a),
        Cmd::GtfPtc { gtf, fasta, out } => gtf_ptc::run(&gtf, &fasta, &out),
        Cmd::GtfNmd { gtf, fasta } => gtf_nmd::run(&gtf, &fasta),
        Cmd::GtfTpm { gtf, out, bam, genes, share_ties, threads } => {
            let counts = match bam {
                None => None,
                Some(b) => {
                    let txs = count_transcripts(&gtf)?;
                    use rustle::sample_counts::Split;
                    let splits: &[Split] = if genes.is_some() { &[Split::EmEndsPast, Split::EmEndsNear] } else { &[Split::EmEnds] };
                    let mut c = pool(threads)?.install(|| count_bam(&txs, &b, "BAM", splits, share_ties, &mut Default::default()))?.into_iter();
                    let (c, near) = (c.next().unwrap(), c.next());
                    if let (Some(g), Some(near)) = (&genes, near) {
                        gene_amounts(&txs, &near, g)?;
                    }
                    Some(txs.into_iter().map(|t| t.id).zip(c).collect())
                }
            };
            rustle::gtf_tpm::run(&gtf, &out, counts.as_ref())
        }
        Cmd::OrientReads => orient_reads::run(),
        Cmd::OneReadClean { base, f1, bam, fasta, out, threads, min_introns, table } => one_read::clean(&base, &f1, &bam, &fasta, &out, threads, &min_introns, table.as_deref()),
        Cmd::OneReadLoci { base, cand, bam, table, out, threads, only } => one_read::loci(&base, &cand, &bam, &table, &out, threads, only.as_deref().unwrap_or("")),
        Cmd::OneReadAdmit { default, floor1, bam, fasta, out, threads } => one_read::admit(&default, &floor1, &bam, &fasta, &out, threads),
        Cmd::OneReadRank { model, default, floor1, bam, fasta, out, threads } => one_read::rank(&model, &default, &floor1, &bam, &fasta, &out, threads),
        Cmd::RankedList { final_gtf, ranked, out, tail_tables, tail } => one_read::ranked_list(&final_gtf, &ranked, &out, tail_tables.as_deref(), tail.as_deref()),
        Cmd::EndRescue { base, reasons, bam, final_gtf, out, threads, fasta } => final_rules::end_rescue(&base, &reasons, &bam, &final_gtf, &out, threads, fasta.as_deref()),
        Cmd::TiedFragments { gtf, bam, tab, out, gap, threads } => final_rules::echo_filter(&gtf, &bam, &tab, &out, gap, 2, 0.5, threads, true),
        Cmd::EchoFilter { gtf, bam, tab, out, gap, min, share, threads, fragments } => final_rules::echo_filter(&gtf, &bam, &tab, &out, gap, min, share, threads, fragments),
        Cmd::PartnerDrop { gtf, bam, out, partners, reads, near } => one_read::partner_drop(&gtf, &bam, &partners, &out, reads, near),
        Cmd::OneReadPromote { ranked, strict, out, bams } => one_read::promote(&ranked, &strict, &out, &bams),
        Cmd::SeedRule { bam, tab, out, mode, mapq, gap, threads, ratio, repick } => seed_pool::seed_rule(&bam, &tab, &out, &mode, mapq, gap, ratio, threads, repick),
        Cmd::OneReadFit { model, tables } => one_read::fit(&model, &tables),
        Cmd::OneReadCut { one, ranked, cut, out } => one_read::cut(&one, &ranked, cut, &out),
        Cmd::MulticopyCandidates { base, floor1, out, mono } => one_read::candidates(&base, &floor1, &out, mono),
        Cmd::MulticopySelect { base, cand, copies, out, table } => {
            let (loci, n) = multicopy_rescue::select(&base, &cand, &copies, &out, &table)?;
            println!("{loci} rescued loci ({n} transcripts) are copies of a family of >= 2 loci");
            Ok(())
        }
        Cmd::MulticopyAnnotate { gtf, eq, out, groups } => {
            let (n, g) = multicopy_rescue::annotate(&gtf, &eq, &out, &groups)?;
            println!("{n} transcripts annotated with tie-adjusted counts; {g} tie groups");
            Ok(())
        }
        Cmd::CheckReads { bam, fasta, n } => check_reads::run(&bam, &fasta, n),
        Cmd::CheckBam { bam, n } => check_bam::run(&bam, n),
        Cmd::PoolBam { bam, tab, out, rule, threads } => seed_pool::pool_bam(&bam, &tab, &out, &rule, threads),
        Cmd::ChainScore { model, gtf, bam, fasta, out, threads, gtf2, out2, frac, frac_cut, frac_trunc5 } => {
            let frac = frac.as_ref().map(|f| chain_score::Frac { reasons: &f[0], out: &f[1], cut: frac_cut, t5: frac_trunc5 });
            chain_score::apply(&model, &gtf, &bam, &fasta, &out, threads, gtf2.as_deref().zip(out2.as_deref()), frac)
        }
        Cmd::FracRescue { base, reasons, bam, fasta, final_gtf, model, out, threads, cut, trunc5 } => {
            chain_score::frac_rescue(&base, &reasons, &bam, &fasta, &final_gtf, &model, &out, threads, cut, trunc5, None)
        }
        Cmd::Guide { gtf, guide, bam, out, threads } => guide_run(&gtf, &guide, &bam, &out, threads),
        Cmd::SampleCounts { gtf, bam, samples, out, split, share_ties, shared, threads } => sample_counts_run(&gtf, &bam, &samples, &out, split, share_ties, shared.as_deref(), threads),
        Cmd::EndArtifacts { gtf, fasta, out, mode, flags, rule } => end_artifacts_run(&gtf, &fasta, &out, &mode, flags.as_deref(), &rule),
        Cmd::LocusBed {
            pred,
            out,
            r#ref,
            min_overlap,
        } => locus_bed::run(&pred, &out, r#ref.as_deref(), min_overlap),
        Cmd::Parcn {
            copies_fa,
            mat,
            pat,
            out,
            minimap2,
            threads,
        } => parcn::run(&copies_fa, &mat, &pat, &out, &minimap2, threads),
        Cmd::WindowDepth { bam, copies, max, molecules, pad, exact, regions, out } => {
            window_depth(&bam, &copies, max, molecules.as_deref(), pad, exact, regions.as_deref(), &out)
        }
        Cmd::PsvDiscover { families, copies_fa, out, engine, blocks, only, threads } => {
            psv_discover(&families, &copies_fa, &out, &engine, blocks, only.as_deref(), threads)
        }
        Cmd::CandidateAugment {
            fasta,
            copies,
            copies_fa,
            regions,
            cand,
            out,
        } => {
            if let Err(e) =
                candidate_augment::run(&fasta, &copies, &copies_fa, &regions, &cand, &out)
            {
                eprintln!("candidate_augment: {e}");
                std::process::exit(2);
            }
            Ok(())
        }
        Cmd::SdScan { genome, out, threads, version_key, pairs_only, max_postings, upper_reach, tandem_pairs, no_masked_pass } => {
            let mut p = rustle::sedef::scan::ScanParams::default();
            if let Some(m) = max_postings {
                p.max_postings = m;
            }
            if let Some(r) = upper_reach {
                p.upper_reach = r;
            }
            if let Some(t) = tandem_pairs {
                p.tandem_pairs = t;
            }
            p.masked_pass = !no_masked_pass;
            if version_key {
                println!("{}", p.version_key());
                return Ok(());
            }
            let (genome, out) = (genome.expect("clap: --genome"), out.expect("clap: --out"));
            let run = if pairs_only { rustle::sedef::scan::run_pairs_only } else { rustle::sedef::scan::run };
            let s = run(std::path::Path::new(&genome), &out, threads, &p)?;
            eprintln!(
                "[sd-scan] {} sequences, {} bp: {} candidates, {} blocks, {} pairs ({} ok), {} segments, {} families, \
                 {} duplicon rows -> {out}.sd.*",
                s.sequences, s.bases, s.candidates, s.blocks, s.pairs, s.pairs_ok, s.segments, s.families, s.duplicon_rows
            );
            Ok(())
        }
        Cmd::SdSedef { genome, seeds, out, threads, max_side, debug } => {
            use rustle::sedef::sedef_align as sa;
            let t0 = std::time::Instant::now();
            let seed_rows = sa::read_seeds(&std::fs::read_to_string(&seeds)?, max_side);
            let g = sa::Genome::new(
                rustle::sedef::fasta::read_fasta(&genome)
                    .map_err(|e| anyhow::anyhow!("{genome}: {e}"))?,
            );
            let n_seeds = seed_rows.len();
            let rows = pool(threads)?.install(|| sa::run(seed_rows, &g, debug.as_deref()));
            let tmp = format!("{out}.tmp");
            let mut text = rows.join("\n");
            if !rows.is_empty() {
                text.push('\n');
            }
            std::fs::write(&tmp, text)?;
            std::fs::rename(&tmp, &out)?;
            eprintln!("[sd-sedef] {n_seeds} seed rows -> {} SD rows -> {out} ({:.0} s)", rows.len(), t0.elapsed().as_secs_f64());
            Ok(())
        }
        Cmd::Trunc5 { gtf, bam, out, threads } => gtf_filters::trunc5(&gtf, &bam, &out, threads),
        Cmd::Shiftdrop { gtf, bam, out, threads } => gtf_filters::shiftdrop(&gtf, &bam, &out, threads),
        Cmd::AltEnds { gtf, bam, fasta, out, threads } => gtf_filters::alt_ends(&gtf, &bam, &fasta, &out, threads),
        Cmd::LongIntronRival { bam, gtf, out_gtf, out_tsv, window, threads } => gtf_filters::long_intron_rival(&bam, &gtf, &out_gtf, &out_tsv, window, threads),
        Cmd::TemplateSwitch { gtf, fasta, out, min } => gtf_filters::template_switch(&gtf, &fasta, &out, min),
        Cmd::Misaligned { gtf, bam, out, threads } => gtf_filters::misaligned(&gtf, &bam, &out, threads),
        Cmd::UnalignedEnds { gtf, bam, out, threads } => gtf_filters::unaligned_ends(&gtf, &bam, &out, threads),
        Cmd::Unspanned { gtf, bam, out, threads } => gtf_filters::unspanned(&gtf, &bam, &out, threads),
        Cmd::Contained { gtf, out } => gtf_filters::contained(&gtf, &out),
        Cmd::SeparateLoci { gtf, out } => gtf_filters::separate_loci(&gtf, &out),
        Cmd::PrimedPieces { gtf, fasta, out } => gtf_filters::primed_pieces(&gtf, &fasta, &out),
        Cmd::UnsplicedRelatives { gtf, bam, table, out, threads } => gtf_filters::unspliced_relatives(&gtf, &bam, &table, &out, threads),
    }
}

fn end_artifacts_run(gtf: &str, fasta: &str, out: &str, mode: &str, flags: Option<&str>, rule: &str) -> Result<()> {
    use anyhow::Context;
    use rayon::prelude::*;
    use rustle::end_artifacts as ea;
    use rustle::types::HashSet;
    use std::collections::BTreeMap;
    use std::io::Write;
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let attr = |s: &str, k: &str| rustle::whole_attr(s, k).map(String::from);
    // transcript_id -> (chrom, strand, reads, exons 0-based half-open); gene_id per transcript
    let mut m: BTreeMap<String, (String, char, u64, Vec<(i64, i64)>)> = BTreeMap::new();
    let mut gene: BTreeMap<String, String> = BTreeMap::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(t) = attr(f[8], "transcript_id") else { continue };
        let e = m.entry(t).or_insert_with(|| (f[0].to_string(), f[6].chars().next().unwrap_or('+'), 0, Vec::new()));
        if f[2] == "transcript" {
            e.2 = attr(f[8], "reads").and_then(|r| r.parse().ok()).unwrap_or(0);
            if let (Some(t), Some(g)) = (attr(f[8], "transcript_id"), attr(f[8], "gene_id")) {
                gene.insert(t, g);
            }
        } else if f[2] == "exon" {
            e.3.push((f[3].parse::<i64>()? - 1, f[4].parse::<i64>()?));
        }
    }
    for v in m.values_mut() {
        v.3.sort_unstable();
    }
    // rule j support per locus (gene_id, contig, strand): junctions and 3' ends of models with reads > MAX_READS
    type Locus = (String, String, char);
    let locus = |t: &str| -> Locus {
        let (c, s, _, _) = &m[t];
        (gene.get(t).cloned().unwrap_or_else(|| t.to_string()), c.clone(), *s)
    };
    let three = |s: char, ex: &[(i64, i64)]| if s == '-' { ex[0].0 } else { ex[ex.len() - 1].1 };
    let mut sup_j: rustle::types::HashMap<Locus, HashSet<(i64, i64)>> = Default::default();
    let mut sup_end: rustle::types::HashMap<Locus, Vec<i64>> = Default::default();
    for (t, (_, s, r, ex)) in m.iter() {
        if *r > ea::MAX_READS && !ex.is_empty() {
            let l = locus(t);
            sup_j.entry(l.clone()).or_default().extend(rustle::introns_of(&ex));
            sup_end.entry(l).or_default().push(three(*s, ex));
        }
    }
    let ids: Vec<&String> = m.keys().filter(|t| !m[*t].3.is_empty()).collect();
    let res: Vec<(Vec<(i64, i64)>, f64)> = ids
        .par_iter()
        .map_init(
            || ea_open(fasta),
            |fa, t| {
                let (c, s, _, ex) = &m[*t];
                ea::model_flags(fa, c, *s, ex)
            },
        )
        .collect();
    let mut flagged: HashSet<&str> = HashSet::default();
    let mut w = flags.map(|p| std::fs::File::create(p).map(std::io::BufWriter::new)).transpose()?;
    if let Some(w) = w.as_mut() {
        writeln!(w, "transcript_id\treads\trts\ta_pct\tflagged")?;
    }
    let (mut n_rts, mut n_a, mut n_pas) = (0usize, 0usize, 0usize);
    let fa0 = ea_open(fasta);
    for (t, (rj, a)) in ids.iter().zip(&res) {
        let (a, rts) = (*a, !rj.is_empty());
        let (_, s, reads, ex) = &m[*t];
        let reads = *reads;
        let f = if rule == "j" || rule == "k" {
            let l = locus(t);
            let unshared = rj.iter().any(|j| !sup_j.get(&l).is_some_and(|v| v.contains(j)));
            let e3 = three(*s, ex);
            let end_ok = sup_end.get(&l).is_some_and(|v| v.iter().any(|&x| (x - e3).abs() <= ea::END_TOL_BP));
            if rule == "j" {
                ea::rule_j(unshared, a, end_ok, reads)
            } else {
                let pas = a > ea::POLYA_MAX_PCT && ea::has_pas(&fa0, &m[*t].0, *s, ex[0].0, ex[ex.len() - 1].1);
                n_pas += pas as usize;
                ea::rule_k(unshared, a, pas, end_ok, reads)
            }
        } else {
            ea::rule_e(rts, a, reads)
        };
        n_rts += rts as usize;
        n_a += (a > ea::POLYA_MAX_PCT) as usize;
        if f {
            flagged.insert(t.as_str());
        }
        if let Some(w) = w.as_mut() {
            writeln!(w, "{t}\t{reads}\t{rts}\t{a:.1}\t{f}")?;
        }
    }
    let mut o = std::io::BufWriter::new(std::fs::File::create(out)?);
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let t = if f.len() >= 9 { attr(f[8], "transcript_id") } else { None };
        match t {
            Some(t) if flagged.contains(t.as_str()) => {
                if mode == "tag" {
                    if f[2] == "transcript" {
                        writeln!(o, "{line} end_artifact \"true\";")?;
                    } else {
                        writeln!(o, "{line}")?;
                    }
                }
            }
            _ => writeln!(o, "{line}")?,
        }
    }
    o.flush()?; // a dropped BufWriter swallows the last write's error
    if let Some(w) = w.as_mut() {
        w.flush()?;
    }
    eprintln!(
        "[end-artifacts] {} models: RTS {n_rts}, A-run > {}% {n_a} (with PAS {n_pas}, rule k); rule {} (reads <= {}) {} {}",
        ids.len(), ea::POLYA_MAX_PCT, rule.to_uppercase(), ea::MAX_READS, flagged.len(), if mode == "drop" { "dropped" } else { "tagged" }
    );
    Ok(())
}

/// The transcripts of a GTF with their exons, in file order.
fn count_transcripts(gtf: &str) -> Result<Vec<rustle::sample_counts::Tx>> {
    use anyhow::Context;
    use rustle::sample_counts::Tx;
    use std::collections::BTreeMap;
    let attr = |s: &str, k: &str| rustle::whole_attr(s, k).map(String::from);
    let mut by: BTreeMap<String, Tx> = BTreeMap::new();
    let mut order: Vec<String> = Vec::new();
    for line in std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let Some(t) = attr(f[8], "transcript_id") else { continue };
        let tx = by.entry(t.clone()).or_insert_with(|| {
            order.push(t.clone());
            Tx { id: t, gene: attr(f[8], "gene_id").unwrap_or_default(), chrom: f[0].to_string(), exons: Vec::new() }
        });
        tx.exons.push((f[3].parse::<i64>()? - 1, f[4].parse::<i64>()?));
    }
    Ok(order
        .iter()
        .map(|t| {
            let mut x = by.remove(t).unwrap();
            x.exons.sort_unstable();
            x
        })
        .collect())
}

/// `one` on every record of a BAM, on the threads of the current pool when it has an index.
fn over_bam<T: Default + Send>(bam: &str, one: impl Fn(&noodles_bam::Record, &str, &mut T) -> Result<()> + Sync, join: impl Fn(&mut T, T) + Sync) -> Result<T> {
    use anyhow::Context;
    use rayon::prelude::*;
    let contigs = rustle::bam::contig_lengths(bam)?;
    if std::path::Path::new(&format!("{bam}.bai")).exists() {
        let work: Vec<(&str, (i64, i64))> = contigs.iter().flat_map(|(c, n)| seed_pool::windows(bam, c, *n).into_iter().map(move |w| (c.as_str(), w))).collect();
        return work
            .par_iter()
            .map(|(c, w)| -> Result<T> {
                let mut t = T::default();
                seed_pool::scan_span(bam, c, *w, |r| one(r, c, &mut t))?;
                Ok(t)
            })
            .try_reduce(T::default, |mut a, b| {
                join(&mut a, b);
                Ok(a)
            });
    }
    let mut t = T::default();
    let mut reader = rustle::bam::open_bam(bam, rustle::bam::bgzf_workers())?;
    reader.read_header()?;
    for r in reader.records() {
        let r = r?;
        if let Some(id) = r.reference_sequence_id().transpose()? {
            one(&r, contigs.get_index(id).context("a record on an unknown contig")?.0, &mut t)?;
        }
    }
    Ok(t)
}

/// Per split the counts per transcript of one BAM (`sample-counts`, `gtf-tpm --bam`): a read counts once, at its primary alignment or shared
/// over the alignments that are as good (`share_ties`); `shared` gains the genes such a read lies on, by the first split.
fn count_bam<'a>(txs: &'a [rustle::sample_counts::Tx], bam: &str, name: &str, splits: &[rustle::sample_counts::Split], share_ties: bool, shared: &mut rustle::sample_counts::Shared<'a>) -> Result<Vec<Vec<f64>>> {
    use anyhow::Context;
    use rustle::sample_counts::{Finder, Hits, Tally};
    use rustc_hash::FxHashMap;
    let find = Finder::new(txs);
    let read = |r: &noodles_bam::Record| {
        let mut h = rustc_hash::FxHasher::default();
        std::hash::Hash::hash(&r.name().map(|n| -> &[u8] { n.as_ref() }), &mut h);
        std::hash::Hasher::finish(&h)
    };
    let ms = |r: &noodles_bam::Record| -> Result<Option<i64>> { Ok(r.data().get(b"ms").transpose()?.and_then(|v| v.as_int())) };
    let skip = |r: &noodles_bam::Record| r.flags().is_unmapped() || r.flags().is_supplementary() || r.flags().is_qc_fail();
    // the highest ms among the secondary alignments of a read
    type Best = FxHashMap<u64, i64>;
    let keep = |b: &mut Best, read: u64, s: i64| {
        let e = b.entry(read).or_insert(s);
        *e = s.max(*e);
    };
    let second: Best = if !share_ties {
        Best::default()
    } else {
        let one = |r: &noodles_bam::Record, _: &str, b: &mut Best| -> Result<()> {
            if !skip(r) && r.flags().is_secondary() {
                if let Some(s) = ms(r)? {
                    keep(b, read(r), s);
                }
            }
            Ok(())
        };
        let join = |a: &mut Best, mut b: Best| {
            if a.len() < b.len() {
                std::mem::swap(a, &mut b);
            }
            b.into_iter().for_each(|(k, v)| keep(a, k, v));
        };
        over_bam(bam, one, join).with_context(|| format!("sample-counts: {bam}"))?
    };
    // of a read with equally good places: (read, not the primary, hits per split)
    type Parts = (Tally, Vec<(u64, bool, Vec<Hits>)>);
    let one = |r: &noodles_bam::Record, contig: &str, t: &mut Parts| -> Result<()> {
        let secondary = r.flags().is_secondary();
        if skip(r) || secondary && second.is_empty() {
            return Ok(());
        }
        let name = if second.is_empty() { 0 } else { read(r) };
        let tied = second.get(&name).map_or(Ok(false), |b| ms(r).map(|s| s == Some(*b)))?;
        if secondary && !tied {
            return Ok(());
        }
        let mut ex = seed_pool::exons(r)?;
        ex.retain(|e| e.1 > e.0);
        if ex.is_empty() {
            return Ok(());
        }
        if !tied {
            find.read(contig, &ex, splits, &mut t.0);
            return Ok(());
        }
        let hits = find.hits(contig, &ex, splits);
        if !secondary || hits.iter().any(|h| !h.is_empty()) {
            t.1.push((name, secondary, hits));
        }
        Ok(())
    };
    let join = |a: &mut Parts, mut b: Parts| {
        a.0.add(b.0);
        a.1.append(&mut b.1);
    };
    let (mut tally, mut parts): Parts = over_bam(bam, one, join).with_context(|| format!("sample-counts: {bam}"))?;
    parts.sort_unstable(); // the primary first; the same order, so the same sums, on any number of threads
    let mut n_tied = 0;
    for of_read in parts.chunk_by(|a, b| a.0 == b.0).filter(|p| !p[0].1) {
        let places: Vec<Vec<Hits>> = of_read.iter().map(|p| p.2.clone()).collect();
        tally.tied(&places, splits.len());
        rustle::sample_counts::share_genes(txs, &places.iter().map(|p| &p[0]).collect::<Vec<_>>(), shared);
        n_tied += 1;
    }
    if share_ties {
        eprintln!("[sample-counts] {name}: {n_tied} reads shared over places that fit equally well");
    }
    let seen = tally.seen;
    Ok(find.counts(tally, splits).into_iter().map(|(c, comp)| { eprintln!("[sample-counts] {name}: seen {seen}, compatible {comp}, unassigned {}", seen - comp); c }).collect())
}

/// gene_id, count and TPM (count / sum of counts * 1e6) per gene, by gene id.
fn gene_amounts(txs: &[rustle::sample_counts::Tx], counts: &[f64], out: &str) -> Result<()> {
    let mut by = std::collections::BTreeMap::<&str, f64>::new();
    for (t, c) in txs.iter().zip(counts) {
        *by.entry(&t.gene).or_default() += c;
    }
    let total = by.values().sum::<f64>().max(f64::MIN_POSITIVE);
    let rows: String = by.iter().map(|(g, c)| format!("{g}\t{c:.2}\t{:.6}\n", c / total * 1e6)).collect();
    Ok(std::fs::write(out, format!("gene_id\tcount\tTPM\n{rows}"))?)
}

fn sample_counts_run(gtf: &str, bams: &str, samples: &str, out: &str, split: rustle::sample_counts::Split, share_ties: bool, shared: Option<&str>, threads: usize) -> Result<()> {
    use anyhow::ensure;
    use std::io::Write;
    let (bams, names): (Vec<&str>, Vec<&str>) = (bams.split(',').collect(), samples.split(',').collect());
    ensure!(bams.len() == names.len(), "sample-counts: {} BAMs but {} sample names", bams.len(), names.len());
    let txs = count_transcripts(gtf)?;
    let mut pairs = Default::default();
    let cols: Vec<Vec<f64>> = pool(threads)?.install(|| bams.iter().zip(&names).map(|(bam, name)| Ok(count_bam(&txs, bam, name, &[split], share_ties, &mut pairs)?.remove(0))).collect::<Result<_>>())?;
    if let Some(f) = shared {
        let mut of = rustc_hash::FxHashMap::<&str, f64>::default();
        txs.iter().enumerate().for_each(|(i, t)| *of.entry(&t.gene).or_default() += cols.iter().map(|c| c[i]).sum::<f64>());
        let rows: String = pairs.iter().map(|((g, h), n)| format!("{g}\t{h}\t{n:.2}\t{:.2}\n", of[g])).collect();
        std::fs::write(f, format!("gene_id\tother_gene\tshared_reads\tgene_reads\n{rows}"))?;
    }
    let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
    writeln!(w, "transcript_id\tgene_id\t{}", names.join("\t"))?;
    for (i, t) in txs.iter().enumerate() {
        write!(w, "{}\t{}", t.id, t.gene)?;
        for c in &cols {
            write!(w, "\t{:.2}", c[i])?;
        }
        writeln!(w)?;
    }
    w.flush()?;
    Ok(())
}

fn ea_open(fasta: &str) -> rustle::genome::IndexedFasta {
    rustle::genome::IndexedFasta::open(fasta).unwrap_or_else(|e| panic!("end-artifacts: open {fasta} (+ .fai): {e}"))
}

use rustle::pool;

/// Nonsense-mediated decay calls per transcript (user ask 2026-12-19).
mod gtf_nmd {
    use anyhow::{bail, Context, Result};
    use rustle::types::HashMap;
    use std::collections::BTreeMap;
    use std::io::Write;

    const MIN_ORF: i64 = 300;
    fn is_stop(c: Option<&[u8]>) -> bool {
        matches!(c, Some(b"TAA") | Some(b"TAG") | Some(b"TGA"))
    }

    /// -> (start, end, open5, open3) of the longest frame of s; end is after the stop, or the last whole codon (open3)
    pub fn orf(s: &[u8]) -> (i64, i64, u8, u8) {
        let mut best = (0i64, 0i64, 0u8, 0u8);
        let mut keep = |a: Option<i64>, b: i64, open5: u8, open3: u8| {
            if let Some(a) = a {
                if b - a > best.1 - best.0 {
                    best = (a, b, open5, open3);
                }
            }
        };
        let mut start = [Some(0i64), Some(1), Some(2)]; // per frame: where the running frame began (None = waits for ATG)
        let mut open5 = [1u8; 3];
        for i in 0..s.len().saturating_sub(2) {
            let (c, fr) = (&s[i..i + 3], i % 3);
            if c == b"ATG" {
                start[fr].get_or_insert(i as i64);
            } else if is_stop(Some(c)) {
                keep(start[fr].take(), i as i64 + 3, open5[fr], 0);
                open5[fr] = 0;
            }
        }
        let n = s.len() as i64;
        for fr in 0..3 {
            keep(start[fr], n - (n - fr as i64).rem_euclid(3), open5[fr], 1);
        }
        best
    }

    /// s = the exons' sequence, upper case, genome strand; exons, cds 0-based half-open, sorted.
    /// -> (frame, orf_len, open5, open3, stop_to_last_junction (None = no stop), call)
    pub fn call(mut s: Vec<u8>, exons: &[(i64, i64)], cds: &[(i64, i64)], strand: &str, min_orf: i64) -> Result<(&'static str, i64, u8, u8, Option<i64>, &'static str)> {
        let mut exons = exons.to_vec();
        if strand == "-" {
            s = rustle::seq_utils::revcomp_keep_case(&s); // s is upper case
            exons.reverse();
        }
        let last = exons[exons.len() - 1];
        let junction = s.len() as i64 - (last.1 - last.0);
        let at = |a: i64, b: i64| if a >= 0 && b <= s.len() as i64 { Some(&s[a as usize..b as usize]) } else { None };
        let (frame, a, b, open5, open3) = if cds.is_empty() {
            let (a, b, open5, open3) = orf(&s);
            ("open", a, b, open5, open3)
        } else {
            let off = |p: i64| -> Result<i64> {
                let mut n = 0;
                for &(x, y) in &exons {
                    if x <= p && p <= y {
                        return Ok(n + if strand == "+" { p - x } else { y - p });
                    }
                    n += y - x;
                }
                bail!("a CDS line ends at {p}, outside the transcript's exons")
            };
            let (p, q) = (off(cds[0].0)?, off(cds[cds.len() - 1].1)?);
            let (a, mut b) = (p.min(q), p.max(q));
            if !is_stop(at(b - 3, b)) && is_stop(at(b, b + 3)) {
                b += 3; // GTF keeps the stop outside the CDS, GFF3 inside
            }
            ("cds", a, b, (at(a, a + 3) != Some(b"ATG")) as u8, !is_stop(at(b - 3, b)) as u8)
        };
        let d = junction - b;
        let c = if frame == "open" && b - a < min_orf {
            "no_orf"
        } else if open3 == 1 {
            "unknown"
        } else if d > 50 {
            "nmd"
        } else {
            "no"
        };
        Ok((frame, b - a, open5, open3, if open3 == 1 { None } else { Some(d) }, c))
    }

    pub fn run(gtf: &str, fasta: &str) -> Result<()> {
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let text = std::fs::read(gtf).with_context(|| format!("read {gtf}"))?;
        let num = |x: &[u8]| -> Result<i64> { Ok(std::str::from_utf8(x)?.trim().parse::<i64>()?) };
        // per transcript, in the order of its first exon line: chrom and strand of its last line, exons, CDS
        let mut order: Vec<&[u8]> = Vec::new();
        let mut rec: HashMap<&[u8], (&[u8], &[u8], Vec<(i64, i64)>, Vec<(i64, i64)>)> = HashMap::default();
        for l in text.split(|&c| c == b'\n') {
            let f: Vec<&[u8]> = l.split(|&c| c == b'\t').collect();
            // the script's `f[6] in '+-'` is a substring test: it also holds for an empty strand and for "+-"
            if f.len() < 9 || !(f[2] == b"exon" || f[2] == b"CDS") || !matches!(f[6], b"" | b"+" | b"-" | b"+-") {
                continue;
            }
            let t = super::gtf_ptc::tid(f[8]).with_context(|| format!("no transcript_id: {}", String::from_utf8_lossy(l)))?;
            let r = rec.entry(t).or_default();
            (r.0, r.1) = (f[0], f[6]);
            let span = (num(f[3])? - 1, num(f[4])?);
            if f[2] == b"exon" {
                if r.2.is_empty() {
                    order.push(t);
                }
                r.2.push(span);
            } else {
                r.3.push(span);
            }
        }
        let stdout = std::io::stdout();
        let mut w = std::io::BufWriter::new(stdout.lock());
        writeln!(w, "transcript\tframe\torf_len\topen5\topen3\tstop_to_last_junction\tcall")?;
        let mut n: BTreeMap<&str, usize> = BTreeMap::new();
        for t in order {
            let (chrom, strand, ex, cds) = rec.get_mut(t).unwrap();
            if ex.len() < 2 {
                continue;
            }
            ex.sort_unstable();
            cds.sort_unstable();
            let chrom = std::str::from_utf8(chrom)?;
            let mut s = Vec::new();
            for &(a, b) in ex.iter() {
                match fa.fetch(chrom, a, b) {
                    Some(x) => s.extend_from_slice(&x),
                    None => bail!("contig {chrom} is not in {fasta}"),
                }
            }
            s.make_ascii_uppercase();
            let (frame, len, open5, open3, d, c) = call(s, ex, cds, std::str::from_utf8(strand)?, MIN_ORF)?;
            *n.entry(c).or_default() += 1;
            let d = d.map_or(".".to_string(), |d| d.to_string());
            w.write_all(t)?;
            writeln!(w, "\t{frame}\t{len}\t{open5}\t{open3}\t{d}\t{c}")?;
        }
        w.flush()?;
        let parts: Vec<String> = n.iter().map(|(k, v)| format!("{k} {v}")).collect();
        eprintln!("{} multi-exon transcripts: {}", n.values().sum::<usize>(), parts.join(", "));
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        /// the selftest of tools/gtf_nmd.py
        #[test]
        fn call_follows_the_script() {
            let b = b"CTAACTGAC".repeat(4);
            let g = [&b"TAAC".repeat(3)[..], b"ATG", &b, b"TAA", &b"TAAC".repeat(15), b"NNNNN", &b"TAAC".repeat(3)].concat();
            let seq = |g: &[u8], e: &[(i64, i64)]| e.iter().flat_map(|&(x, y)| g[x as usize..y as usize].to_vec()).collect::<Vec<u8>>();
            let e = [(0, 114), (119, 131)];
            let want = ("cds", 42, 0, 0, Some(60), "nmd");
            assert_eq!(call(seq(&g, &e), &e, &[(12, 51)], "+", 30).unwrap(), want); // stop outside the CDS
            assert_eq!(call(seq(&g, &e), &e, &[(12, 54)], "+", 30).unwrap(), want); // and inside
            assert_eq!(call(seq(&g, &e), &e, &[], "+", 30).unwrap(), ("open", 42, 0, 0, Some(60), "nmd"));
            // the minus strand of the reverse complement: the same sequence once `call` turns it back
            let comp = |c: u8| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', o => o };
            let r: Vec<u8> = g.iter().rev().map(|&c| comp(c)).collect();
            let er = [(0, 12), (17, 131)];
            assert_eq!(call(seq(&r, &er), &er, &[(80, 119)], "-", 30).unwrap(), want);
            // cut at its 5' end, the ATG gone
            let e5 = [(18, 114), (119, 131)];
            assert_eq!(call(seq(&g, &e5), &e5, &[(18, 51)], "+", 30).unwrap(), ("cds", 36, 1, 0, Some(60), "nmd"));
            assert_eq!(call(seq(&g, &e5), &e5, &[], "+", 30).unwrap(), ("open", 36, 1, 0, Some(60), "nmd"));
            // cut at its 3' end before the stop
            let g3 = [&b"TAAC".repeat(3)[..], b"ATG", &b[..18], b"NNNNN", &b[18..]].concat();
            let e3 = [(0, 33), (38, 56)];
            assert_eq!(call(seq(&g3, &e3), &e3, &[], "+", 30).unwrap(), ("open", 39, 0, 1, None, "unknown"));
            // stop in the last exon; the same frame under the minimum length
            let g4 = [&g3[..], b"TAA", &b"TAAC".repeat(3)].concat();
            let e4 = [(0, 33), (38, 71)];
            assert_eq!(call(seq(&g4, &e4), &e4, &[], "+", 30).unwrap(), ("open", 42, 0, 0, Some(-21), "no"));
            assert_eq!(call(seq(&g4, &e4), &e4, &[], "+", 300).unwrap().5, "no_orf");
            assert_eq!(call(seq(&g4, &e4), &e4, &[(12, 56)], "+", 300).unwrap().5, "no");
            assert_eq!(orf(b""), (0, 0, 0, 0));
        }
    }
}

/// `gtf-ptc`: tags of multi-exon transcripts whose longest open frame stops early (register 1766). On seven ape samples chains
/// with ptc "1" match RefSeq 3-5 times less often than the rest, but about half of the correct non-coding chains carry it: a tag
/// to filter on, not a verdict.
pub(crate) mod gtf_ptc {
    use anyhow::{bail, Context, Result};
    use rustle::types::HashMap;
    use std::io::Write;

    /// -> (length incl. stop, end offset) of the longest ATG..stop in s (ties: lowest frame, then first)
    pub fn orf(s: &[u8]) -> (usize, usize) {
        let mut start = [None::<usize>; 3];
        let mut best = [(0usize, 0usize); 3];
        for i in 0..s.len().saturating_sub(2) {
            let (c, fr) = (&s[i..i + 3], i % 3);
            if c == b"ATG" {
                start[fr].get_or_insert(i);
            } else if c == b"TAA" || c == b"TAG" || c == b"TGA" {
                if let Some(st) = start[fr].take() {
                    if i + 3 - st > best[fr].0 {
                        best[fr] = (i + 3 - st, i + 3);
                    }
                }
            }
        }
        let mut b = best[0];
        for x in &best[1..] {
            if x.0 > b.0 {
                b = *x; // strictly greater: the first of equals stays, as Python's max
            }
        }
        b
    }

    /// s = the exons' sequence, upper case, genome strand; exons 0-based half-open, sorted. -> (orf_len, ptc)
    pub fn call(mut s: Vec<u8>, exons: &[(i64, i64)], strand: &str) -> (usize, u8) {
        let last = if strand == "+" { exons[exons.len() - 1] } else { exons[0] };
        if strand == "-" {
            s = rustle::seq_utils::revcomp_keep_case(&s); // s is upper case
        }
        let (n, end) = orf(&s);
        (n, (n > 0 && (end as i64) < s.len() as i64 - (last.1 - last.0) - 50) as u8)
    }

    /// `call` with the exons' sequence read from the genome
    pub fn call_fa(fa: &rustle::genome::IndexedFasta, chrom: &str, exons: &[(i64, i64)], strand: &str) -> Result<(usize, u8)> {
        let mut s = Vec::new();
        for &(a, b) in exons {
            s.extend_from_slice(&fa.fetch(chrom, a, b).with_context(|| format!("contig {chrom} is not in the genome FASTA"))?);
        }
        s.make_ascii_uppercase();
        Ok(call(s, exons, strand))
    }

    /// the first `transcript_id "X"` with a non-empty X (the script's regular expression)
    pub fn tid(attr: &[u8]) -> Option<&[u8]> {
        let key = b"transcript_id \"";
        let mut at = 0;
        while let Some(p) = attr[at..].windows(key.len()).position(|w| w == key) {
            let a = at + p + key.len();
            let n = attr[a..].iter().position(|&c| c == b'"')?;
            if n > 0 {
                return Some(&attr[a..a + n]);
            }
            at += p + 1;
        }
        None
    }

    fn rstrip(l: &[u8]) -> &[u8] {
        let mut e = l.len();
        while e > 0 && matches!(l[e - 1], b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c) {
            e -= 1;
        }
        &l[..e]
    }

    pub fn run(gtf: &str, fasta: &str, out: &str) -> Result<()> {
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let text = std::fs::read(gtf).with_context(|| format!("read {gtf}"))?;
        let lines: Vec<&[u8]> = text.split_inclusive(|&c| c == b'\n').collect();
        let num = |x: &[u8]| -> Result<i64> { Ok(std::str::from_utf8(x)?.trim().parse::<i64>()?) };
        let mut ex: HashMap<&[u8], Vec<(i64, i64)>> = HashMap::default();
        for l in &lines {
            let f: Vec<&[u8]> = l.split(|&c| c == b'\t').collect();
            if f.len() > 8 && f[2] == b"exon" {
                let t = tid(f[8]).with_context(|| format!("no transcript_id: {}", String::from_utf8_lossy(l)))?;
                ex.entry(t).or_default().push((num(f[3])? - 1, num(f[4])?));
            }
        }
        for v in ex.values_mut() {
            v.sort_unstable();
        }
        let (mut n, mut k) = (0usize, 0usize);
        let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
        for l in &lines {
            let mut e = l.len();
            while e > 0 && l[e - 1] == b'\n' {
                e -= 1;
            }
            let f: Vec<&[u8]> = l[..e].split(|&c| c == b'\t').collect();
            // the script's `f[6] in '+-'` is a substring test: it also holds for an empty strand and for "+-"
            if f.len() > 8 && f[2] == b"transcript" && matches!(f[6], b"" | b"+" | b"-" | b"+-") {
                let t = tid(f[8]).with_context(|| format!("no transcript_id: {}", String::from_utf8_lossy(l)))?;
                if let Some(exons) = ex.get(t).filter(|v| v.len() > 1) {
                    let chrom = std::str::from_utf8(f[0])?;
                    let mut s = Vec::new();
                    for &(a, b) in exons {
                        match fa.fetch(chrom, a, b) {
                            Some(x) => s.extend_from_slice(&x),
                            None => bail!("contig {chrom} is not in {fasta}"),
                        }
                    }
                    s.make_ascii_uppercase();
                    let (o, p) = call(s, exons, std::str::from_utf8(f[6])?);
                    n += 1;
                    k += p as usize;
                    let body = rstrip(l);
                    w.write_all(body)?;
                    if !body.ends_with(b";") {
                        w.write_all(b";")?;
                    }
                    writeln!(w, " orf_len \"{o}\"; ptc \"{p}\";")?;
                    continue;
                }
            }
            w.write_all(l)?;
        }
        w.flush()?;
        println!("{k} of {n} multi-exon transcripts tagged ptc \"1\"");
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        /// the codon-by-codon definition (the script's `_orf_plain`)
        fn plain(s: &[u8]) -> (usize, usize) {
            let mut best = (0, 0);
            for fr in 0..3 {
                let mut start = None;
                let mut i = fr;
                while i + 2 < s.len() {
                    let c = &s[i..i + 3];
                    if start.is_none() && c == b"ATG" {
                        start = Some(i);
                    } else if let (Some(st), true) = (start, c == b"TAA" || c == b"TAG" || c == b"TGA") {
                        if i + 3 - st > best.0 {
                            best = (i + 3 - st, i + 3);
                        }
                        start = None;
                    }
                    i += 3;
                }
            }
            best
        }

        #[test]
        fn orf_and_call_follow_the_script() {
            assert_eq!(orf(b"CCATGAAATAGCC"), (9, 11));
            assert_eq!(orf(b"CCC"), (0, 0));
            let mut x = 1u64;
            for round in 0..400usize {
                let len = if round < 40 { round } else if round % 2 == 0 { 300 } else { 3000 };
                let alpha: &[u8] = if round % 2 == 1 { b"ATGATGN" } else { b"ACGT" };
                let s: Vec<u8> = (0..len)
                    .map(|_| {
                        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                        alpha[(x >> 33) as usize % alpha.len()]
                    })
                    .collect();
                assert_eq!(orf(&s), plain(&s), "{}", String::from_utf8_lossy(&s));
            }
            // exon 1 = ATG AAA TAG + 60 filler, exon 2 = 10 nt: the stop is 60 nt before the junction
            let g = [&b"ATGAAATAG"[..], &[b'C'; 60], &[b'C'; 10]].concat();
            assert_eq!(call(g.clone(), &[(0, 69), (74, 84)], "+"), (9, 1));
            // the same transcript on the minus strand of the reverse complement
            let mut r = g.clone();
            r.reverse();
            for c in r.iter_mut() {
                *c = match *c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', o => o };
            }
            assert_eq!(call(r, &[(0, 10), (15, 84)], "-"), (9, 1));
            // stop in the last exon: no flag
            assert_eq!(call(b"ATGAAAAAATAGCC".to_vec(), &[(0, 6), (11, 19)], "+"), (12, 0));
            assert_eq!(tid(b"gene_id \"g\"; transcript_id \"\"; transcript_id \"t1\";"), Some(&b"t1"[..]));
        }
    }
}

/// The chain score (registers 1677, 1761, 1769, 1813): a logistic score of an intron chain from its reads, by the weight files
/// tools/data/chainscore_*.json (fitted by a script, register 1813). Three designs of the same 23 features: none named = each
/// column standardised within the sample (r1677); `decile9` = that column plus nine indicators, above its within-sample deciles,
/// the count of non-GT-AG introns (capped at 2) and the log of the shortest intron (r1769); `frozen9` = the same with the fit
/// samples' means and deciles, so that a chain's score does not move with the rest of the chain set (r1813, the default).
/// shortcut: scores can differ from numpy's in the last bit (log, dot product), a chain exactly at the cut could flip;
/// compared on real samples in register row 2346.
mod chain_score {
    use anyhow::{anyhow, bail, ensure, Context, Result};
    use rustle::types::IndexMap;
    use rayon::prelude::*;
    use rustle::types::{HashMap, HashSet};
    use std::io::Write;

    type Iv = (i64, i64);
    type Chain = Vec<Iv>;

    pub(super) fn tid(s: &str) -> Result<&str> {
        rustle::whole_attr(s, "transcript_id").ok_or_else(|| anyhow!("no transcript_id: {s}"))
    }
    pub(super) fn int(x: &str) -> Result<i64> {
        x.trim().parse::<i64>().with_context(|| format!("not a number: {x}"))
    }
    /// Python's round(x, n)
    fn round(x: f64, n: usize) -> f64 {
        format!("{x:.n$}").parse().unwrap()
    }
    /// Python's repr of a float. shortcut: exponent forms (1e-05) print as Rust does; no cut in use is that small
    pub(super) fn pyfloat(x: f64) -> String {
        let s = format!("{x}");
        if s.contains(['.', 'e', 'n', 'i']) { s } else { s + ".0" }
    }

    // ---- model file: a small JSON reader (serde_json is a test-only dependency here) ----
    #[derive(Debug)]
    pub enum J {
        Num(f64),
        Str(String),
        Arr(Vec<J>),
        Obj(Vec<(String, J)>),
        Other,
    }
    impl J {
        pub(super) fn get(&self, k: &str) -> Option<&J> {
            match self {
                J::Obj(v) => v.iter().find(|x| x.0 == k).map(|x| &x.1),
                _ => None,
            }
        }
        pub(super) fn nums(&self) -> Result<Vec<f64>> {
            match self {
                J::Arr(v) => v.iter().map(|x| if let J::Num(n) = x { Ok(*n) } else { bail!("model: number expected") }).collect(),
                _ => bail!("model: list expected"),
            }
        }
    }
    pub fn json(b: &[u8], i: &mut usize) -> Result<J> {
        let ws = |i: &mut usize| while *i < b.len() && b[*i].is_ascii_whitespace() { *i += 1 };
        ws(i);
        ensure!(*i < b.len(), "model: unexpected end");
        Ok(match b[*i] {
            b'{' | b'[' => {
                let obj = b[*i] == b'{';
                *i += 1;
                let (mut a, mut o) = (Vec::new(), Vec::new());
                loop {
                    ws(i);
                    ensure!(*i < b.len(), "model: unexpected end");
                    if b[*i] == b'}' || b[*i] == b']' {
                        *i += 1;
                        break;
                    }
                    if b[*i] == b',' {
                        *i += 1;
                        continue;
                    }
                    if obj {
                        let J::Str(k) = json(b, i)? else { bail!("model: key expected") };
                        ws(i);
                        ensure!(b.get(*i) == Some(&b':'), "model: ':' expected");
                        *i += 1;
                        o.push((k, json(b, i)?));
                    } else {
                        a.push(json(b, i)?);
                    }
                }
                if obj { J::Obj(o) } else { J::Arr(a) }
            }
            b'"' => {
                let st = *i + 1;
                *i = st;
                while *i < b.len() && b[*i] != b'"' {
                    *i += if b[*i] == b'\\' { 2 } else { 1 };
                }
                ensure!(*i < b.len(), "model: open string");
                *i += 1;
                J::Str(String::from_utf8_lossy(&b[st..*i - 1]).into_owned())
            }
            _ => {
                let st = *i;
                while *i < b.len() && !matches!(b[*i], b',' | b'}' | b']') && !b[*i].is_ascii_whitespace() {
                    *i += 1;
                }
                std::str::from_utf8(&b[st..*i])?.parse::<f64>().map_or(J::Other, J::Num)
            }
        })
    }
    #[derive(PartialEq)]
    enum Design {
        Standard,
        Decile,
        Frozen,
    }
    struct Model {
        design: Design,
        names: Vec<String>,
        w: Vec<f64>,
        mu: Vec<f64>,
        sd: Vec<f64>,
        thr: Vec<Vec<f64>>,
        mi: Vec<f64>,
        tau: f64,
    }
    fn model(path: &str) -> Result<Model> {
        let j = json(&std::fs::read(path).with_context(|| format!("read {path}"))?, &mut 0)?;
        let need = |k: &str| j.get(k).ok_or_else(|| anyhow!("{path}: no \"{k}\""));
        let design = match j.get("design") {
            None => Design::Standard,
            Some(J::Str(d)) if d == "decile9" => Design::Decile,
            Some(J::Str(d)) if d == "frozen9" => Design::Frozen,
            d => bail!("{path}: a chain score model of the design {d:?}; known: none, decile9, frozen9"),
        };
        let frozen = |k: &str| if design == Design::Frozen { need(k)?.nums() } else { Ok(Vec::new()) };
        let J::Arr(names) = need("names")? else { bail!("{path}: names") };
        let none = J::Arr(Vec::new());
        let J::Arr(thr) = (if design == Design::Frozen { need("thr")? } else { &none }) else { bail!("{path}: thr") };
        let J::Num(tau) = need("tau")? else { bail!("{path}: tau") };
        let m = Model {
            names: names.iter().map(|x| if let J::Str(s) = x { Ok(s.clone()) } else { bail!("{path}: names") }).collect::<Result<_>>()?,
            w: need("w")?.nums()?,
            mu: frozen("mu")?,
            sd: frozen("sd")?,
            thr: thr.iter().map(J::nums).collect::<Result<_>>()?,
            mi: frozen("mi")?,
            tau: *tau,
            design,
        };
        let n = m.names.len();
        if m.design != Design::Frozen {
            ensure!(m.w.len() == if m.design == Design::Decile { 10 * n + 3 } else { n + 1 }, "{path}: weight count");
            return Ok(m);
        }
        ensure!(m.mu.len() == n && m.sd.len() == n && m.thr.len() == n && m.mi.len() == 2, "{path}: lists of unequal length");
        ensure!(m.w.len() == m.thr.iter().map(|t| t.len() + 1).sum::<usize>() + 3, "{path}: weight count");
        Ok(m)
    }

    // ---- the features of a chain ----
    pub(super) struct Cand {
        reads: f64,
        strand: String,
        gene: String,
        exons: Vec<Iv>,
    }
    /// (contig, chain) -> the best-supported model; chain = 0-based half-open introns. File order kept.
    pub(super) fn load(path: &str) -> Result<IndexMap<(String, Chain), Cand>> {
        let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
        let mut ex: IndexMap<(&str, &str, &str), Vec<Iv>> = IndexMap::default();
        let mut at: HashMap<(&str, &str, &str), (f64, &str)> = HashMap::default();
        for l in text.split_inclusive('\n') {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || (f[2] != "exon" && f[2] != "transcript") {
                continue;
            }
            let k = (f[0], f[6], tid(f[8])?);
            if f[2] == "exon" {
                ex.entry(k).or_default().push((int(f[3])? - 1, int(f[4])?));
            } else {
                let r = rustle::whole_attr(f[8], "reads").ok_or_else(|| anyhow!("no reads attribute: {l}"))?;
                at.insert(k, (r.trim().parse::<f64>().with_context(|| format!("reads: {r}"))?, rustle::whole_attr(f[8], "gene_id").ok_or_else(|| anyhow!("no gene_id: {l}"))?));
            }
        }
        let mut t: IndexMap<(String, Chain), Cand> = IndexMap::default();
        for (k, mut e) in ex {
            if e.len() < 2 {
                continue;
            }
            e.sort_unstable();
            let c = (k.0.to_string(), rustle::introns_of(&e).collect::<Chain>());
            let (r, g) = *at.get(&k).ok_or_else(|| anyhow!("{path}: transcript {} has exons but no transcript line", k.2))?;
            if t.get(&c).is_none_or(|x| r > x.reads) {
                t.insert(c, Cand { reads: r, strand: k.1.to_string(), gene: g.to_string(), exons: e });
            }
        }
        Ok(t)
    }

    pub struct Row {
        pub(super) chrom: String,
        pub(super) strand: String,
        pub(super) chain: Chain,
        pub(super) f: HashMap<&'static str, f64>,
    }
    pub(super) fn is_run(a: &[Iv], b: &[Iv], pos: usize) -> bool {
        b.get(pos..pos + a.len()) == Some(a)
    }
    // callers upper-case first, so keeping case changes nothing
    use rustle::seq_utils::revcomp_keep_case as revcomp;
    fn has(h: &[u8], n: &[u8]) -> bool {
        h.windows(n.len()).any(|w| w == n)
    }

    /// One contig's primary spliced reads: every read chain's count, every intron's support, and for the chains of `want`
    /// their read starts / ends, MAPQ < 5 reads and summed `de` (all `work` needs of the BAM). A chain's numbers do not
    /// depend on the other chains wanted, so one scan serves the chain score and the fraction rescue (audit 2026-12-21).
    pub(super) struct Scan {
        want: rustle::types::IndexSet<Chain>,
        cnt: HashMap<Chain, u64>,
        isup: HashMap<Iv, u64>,
        lo: Vec<IndexMap<i64, u64>>,
        hi: Vec<IndexMap<i64, u64>>,
        mq0: Vec<u64>,
        de: Vec<f64>,
    }
    fn scan(bam: &str, contig: &str, want: rustle::types::IndexSet<Chain>) -> Result<Scan> {
        let n = want.len();
        let mut cnt: HashMap<Chain, u64> = HashMap::default();
        let mut isup: HashMap<Iv, u64> = HashMap::default();
        let (mut lo, mut hi) = (vec![IndexMap::<i64, u64>::default(); n], vec![IndexMap::<i64, u64>::default(); n]);
        let (mut mq0, mut de) = (vec![0u64; n], vec![0f64; n]);
        let header = rustle::bam::shared_header(bam).with_context(|| format!("open {bam}"))?;
        let Some(len) = header.reference_sequences().get(contig.as_bytes()).map(|s| usize::from(s.length())) else { anyhow::bail!("contig {contig} is not in {bam}") };
        // speed 2026-12-18: the contig in windows of record starts, read in parallel (one thread per contig left the stage
        // waiting for chr1); each window's hits are kept in read order and replayed window by window, so the float sums and
        // the IndexMaps' key order are those of one pass over the contig
        type Hits = (HashMap<Chain, u64>, HashMap<Iv, u64>, Vec<(usize, i64, i64, bool, f64)>);
        let parts: Vec<Hits> = super::seed_pool::windows(bam, contig, len)
            .into_par_iter()
            .map(|w| {
                let (mut cnt, mut isup, mut hit): Hits = Default::default();
                super::seed_pool::scan_span(bam, contig, w, |r| {
                    let fl = r.flags();
                    if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() {
                        return Ok(());
                    }
                    let Some(st) = r.alignment_start() else { return Ok(()) };
                    let st0 = usize::from(st?) as i64 - 1;
                    let (ch, p): (Chain, i64) = rustle::bam::cigar_introns(st0, r)?;
                    if ch.is_empty() {
                        return Ok(());
                    }
                    for i in &ch {
                        *isup.entry(*i).or_default() += 1;
                    }
                    if let Some(x) = want.get_index_of(&ch) {
                        hit.push((x, st0, p, r.mapping_quality().is_some_and(|q| u8::from(q) < 5), rustle::bam::record_de(r).unwrap_or(0.0) as f64));
                    }
                    *cnt.entry(ch).or_default() += 1;
                    Ok(())
                })?;
                Ok((cnt, isup, hit))
            })
            .collect::<Result<_>>()?;
        for (c, i, hit) in parts {
            c.into_iter().for_each(|(k, v)| *cnt.entry(k).or_default() += v);
            i.into_iter().for_each(|(k, v)| *isup.entry(k).or_default() += v);
            for (x, st0, p, q0, d) in hit {
                *lo[x].entry(st0).or_default() += 1;
                *hi[x].entry(p).or_default() += 1;
                mq0[x] += q0 as u64;
                de[x] += d;
            }
        }
        Ok(Scan { want, cnt, isup, lo, hi, mq0, de })
    }

    /// the features of every candidate chain of one contig (`work`), from a scan that holds its chains
    fn rows(fa: &rustle::genome::IndexedFasta, fasta: &str, contig: &str, cand: &IndexMap<Chain, &Cand>, s: &Scan) -> Result<Vec<Row>> {
        let n = cand.len();
        let (cnt, isup) = (&s.cnt, &s.isup);
        let at: Vec<usize> = cand.keys().map(|c| s.want.get_index_of(c).ok_or_else(|| anyhow!("chain-score: a chain of {contig} was not scanned"))).collect::<Result<_>>()?;
        let mut by_first: HashMap<Iv, Vec<(usize, usize)>> = HashMap::default();
        for (x, c) in cand.keys().enumerate() {
            for (p, i) in c.iter().enumerate() {
                by_first.entry(*i).or_default().push((x, p));
            }
        }
        let (mut part, mut cl, mut cr) = (vec![0u64; n], vec![0u64; n], vec![0u64; n]);
        for (rd, k) in cnt {
            for &(x, p) in by_first.get(&rd[0]).map_or(&[][..], |v| v) {
                let c = cand.get_index(x).unwrap().0;
                if rd.len() < c.len() && is_run(rd, c, p) {
                    part[x] += k; // the read is a strict contiguous run of the candidate
                }
            }
            for (p, i) in rd.iter().enumerate() {
                for &(x, q) in by_first.get(i).map_or(&[][..], |v| v) {
                    let c = cand.get_index(x).unwrap().0;
                    if q == 0 && c.len() < rd.len() && is_run(c, rd, p) {
                        cl[x] += k * (p > 0) as u64; // the candidate is a strict run of the read: the read goes on past it
                        cr[x] += k * (p + c.len() < rd.len()) as u64;
                    }
                }
            }
        }
        let sup = |i: &Iv| isup.get(i).copied().unwrap_or(0);
        let (mut gtop, mut gn, mut gir): (HashMap<&str, f64>, HashMap<&str, u64>, HashMap<&str, u64>) = Default::default();
        for (c, v) in cand {
            *gn.entry(&v.gene).or_default() += 1;
            let t = gtop.entry(&v.gene).or_default();
            *t = t.max(v.reads);
            let g = gir.entry(&v.gene).or_default();
            *g = (*g).max(c.iter().map(sup).max().unwrap());
        }
        let mut starts: Vec<Iv> = isup.keys().copied().collect();
        starts.sort_unstable();
        let len = fa.contig_length(contig).ok_or_else(|| anyhow!("contig {contig} is not in {fasta}"))? as i64;
        let fetch = |a: i64, b: i64| -> Vec<u8> {
            let mut s = fa.fetch(contig, a, b).unwrap_or_default();
            s.make_ascii_uppercase();
            s
        };
        // share of full-chain reads within 10 bp of the commonest end (the first seen of equals), and that end
        let conc = |e: &IndexMap<i64, u64>| -> (f64, i64) {
            let Some(top) = e.values().max() else { return (0.0, -1) };
            let m = *e.iter().find(|x| x.1 == top).unwrap().0;
            (e.iter().filter(|x| (x.0 - m).abs() <= 10).map(|x| x.1).sum::<u64>() as f64 / e.values().sum::<u64>() as f64, m)
        };
        let mut rows = Vec::with_capacity(n);
        for (x, (c, v)) in cand.iter().enumerate() {
            let plus = v.strand == "+";
            let (full, mi) = (cnt.get(c).copied().unwrap_or(0), c.iter().map(sup).min().unwrap());
            let (mut wob, mut ret) = (0.0, 0.0);
            for i in c {
                let a = starts.partition_point(|j| j.0 < i.0 - 10);
                for j in starts[a..].iter().take_while(|j| j.0 <= i.0 + 10) {
                    if j != i && (j.1 - i.1).abs() <= 10 && sup(j) >= 5 * sup(i).max(1) {
                        wob = 1.0;
                    }
                }
            }
            for &(a, b) in &v.exons {
                for j in starts[starts.partition_point(|j| j.0 < a)..].iter().take_while(|j| j.0 < b) {
                    if j.1 <= b && sup(j) as f64 >= 5.0 * v.reads.max(1.0) {
                        ret = 1.0;
                    }
                }
            }
            let (c3, m3) = conc(if plus { &s.hi[at[x]] } else { &s.lo[at[x]] });
            let (c5, _) = conc(if plus { &s.lo[at[x]] } else { &s.hi[at[x]] });
            let (mut pas, mut arich) = (0.0, 0.0);
            if m3 >= 0 {
                let (up, dn) = if plus { (fetch((m3 - 40).max(0), m3), fetch(m3, len.min(m3 + 20))) } else { (revcomp(&fetch(m3, len.min(m3 + 40))), revcomp(&fetch((m3 - 20).max(0), m3))) };
                let u = &up[..up.len().saturating_sub(5)];
                pas = (has(u, b"AATAAA") || has(u, b"ATTAAA")) as u8 as f64;
                arich = dn.iter().filter(|&&b| b == b'A').count() as f64;
            }
            let (c5n, c3n) = if plus { (cl[x], cr[x]) } else { (cr[x], cl[x]) };
            let g = v.gene.as_str();
            let f = HashMap::from_iter([
                ("reads", v.reads),
                ("n_introns", c.len() as f64),
                ("length", v.exons.iter().map(|e| e.1 - e.0).sum::<i64>() as f64),
                ("full", full as f64),
                ("partial", part[x] as f64),
                ("cont5", c5n as f64),
                ("cont3", c3n as f64),
                ("min_isup", mi as f64),
                ("min_isup_rel", round(mi as f64 / gir[g].max(1) as f64, 4)),
                ("locus_frac", round(v.reads / gtop[g], 4)),
                ("locus_chains", gn[g] as f64),
                ("wobble", wob),
                ("retention", ret),
                ("end3_conc", round(c3, 3)),
                ("end5_conc", round(c5, 3)),
                ("pas", pas),
                ("a_rich", arich),
                ("mq0_share", if full > 0 { round(s.mq0[at[x]] as f64 / full as f64, 3) } else { 0.0 }),
                ("de", if full > 0 { round(s.de[at[x]] / full as f64, 5) } else { 0.0 }),
            ]);
            rows.push(Row { chrom: contig.to_string(), strand: v.strand.clone(), chain: c.clone(), f });
        }
        Ok(rows)
    }

    type PerContig<'a> = IndexMap<&'a str, IndexMap<Chain, &'a Cand>>;
    fn per_contig(d: &IndexMap<(String, Chain), Cand>) -> PerContig<'_> {
        let mut per: PerContig = IndexMap::default();
        for ((ctg, c), v) in d {
            per.entry(ctg).or_default().insert(c.clone(), v);
        }
        per
    }
    /// the scans of the contigs of `want`, the largest first (as the scripts order their contigs)
    fn scans(bam: &str, want: IndexMap<String, rustle::types::IndexSet<Chain>>, threads: usize) -> Result<HashMap<String, Scan>> {
        let mut jobs: Vec<_> = want.into_iter().collect();
        jobs.sort_by_key(|x| std::cmp::Reverse(x.1.len()));
        let pool = rustle::pool(threads)?;
        pool.install(|| jobs.into_par_iter().map(|(c, w)| Ok((c.clone(), scan(bam, &c, w)?))).collect())
    }
    /// rows of every contig of `per`, contigs in parallel, the largest first
    fn rows_all(fasta: &str, per: &PerContig, scanned: &HashMap<String, Scan>, threads: usize) -> Result<Vec<Row>> {
        let mut jobs: Vec<_> = per.iter().collect();
        jobs.sort_by_key(|x| std::cmp::Reverse(x.1.len()));
        let pool = rustle::pool(threads)?;
        // opened once: opening checks every record of the .fai, so once per contig grew with their square on a draft genome
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let rows: Result<Vec<Vec<Row>>> = pool.install(|| jobs.par_iter().map(|(ctg, cand)| rows(&fa, fasta, ctg, cand, scanned.get(**ctg).ok_or_else(|| anyhow!("chain-score: contig {ctg} was not scanned"))?)).collect());
        Ok(rows?.into_iter().flatten().collect())
    }
    fn want_of(per: &PerContig) -> IndexMap<String, rustle::types::IndexSet<Chain>> {
        per.iter().map(|(c, m)| (c.to_string(), m.keys().cloned().collect())).collect()
    }
    /// features of every multi-exon chain of a GTF
    pub(super) fn features(gtf: &str, bam: &str, fasta: &str, threads: usize) -> Result<Vec<Row>> {
        let d = load(gtf)?;
        let per = per_contig(&d);
        rows_all(fasta, &per, &scans(bam, want_of(&per), threads)?, threads)
    }

    /// one column of `design(raw=True)` for a row
    pub(super) fn raw(name: &str, r: &Row) -> Result<f64> {
        let d = |k: &str| r.f[k];
        Ok(match name {
            "l_reads" => d("reads").max(1.0).ln(),
            "l_locus_frac" => (d("locus_frac") + 1e-3).ln(),
            "l_min_isup_rel" => (d("min_isup_rel") + 1e-3).ln(),
            "r_cont5" => ((d("cont5") + 1.0) / (d("full") + 1.0)).ln(),
            "r_cont3" => ((d("cont3") + 1.0) / (d("full") + 1.0)).ln(),
            "r_partial" => ((d("partial") + 1.0) / (d("full") + 1.0)).ln(),
            "full0" => (d("full") == 0.0) as u8 as f64,
            n if n.starts_with("l_") && r.f.contains_key(&n[2..]) => d(&n[2..]).ln_1p(),
            n => *r.f.get(n).ok_or_else(|| anyhow!("the model names a feature this port lacks: {n}"))?,
        })
    }
    /// `intron_extras`: introns that are not GT-AG on the model's strand, and the shortest intron
    pub(super) fn extras(fa: &rustle::genome::IndexedFasta, r: &Row) -> (f64, i64) {
        let (mut nc, mut mi) = (0.0, i64::MAX);
        for &(a, b) in &r.chain {
            mi = mi.min(b - a);
            let mut dn = [fa.fetch(&r.chrom, a, a + 2).unwrap_or_default(), fa.fetch(&r.chrom, b - 2, b).unwrap_or_default()].concat();
            dn.make_ascii_uppercase();
            if r.strand == "-" {
                dn = revcomp(&dn);
            }
            nc += (dn != b"GTAG") as u8 as f64;
        }
        (nc, mi)
    }

    /// The score of each row.
    fn score(rows: &[Row], m: &Model, fasta: &str) -> Result<Vec<f64>> {
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        if m.design != Design::Frozen {
            if rows.is_empty() {
                return Ok(Vec::new());
            }
            let rows: Vec<&Row> = rows.iter().collect();
            let cols = super::one_read::sample_design(&rows, m.names.iter().map(String::as_str), (m.design == Design::Decile).then_some(&fa))?;
            return Ok(super::one_read::blas_gemv(&cols, &m.w, 1).into_iter().map(|z| 1.0 / (1.0 + (-z.clamp(-30.0, 30.0)).exp())).collect());
        }
        rows.iter()
            .map(|r| {
                let (mut z, mut k) = (0.0, 0);
                for (j, name) in m.names.iter().enumerate() {
                    let raw = raw(name, r)?;
                    let x = (raw - m.mu[j]) / m.sd[j];
                    for t in &m.thr[j] {
                        z += (x > *t) as u8 as f64 * m.w[k];
                        k += 1;
                    }
                    z += x * m.w[k];
                    k += 1;
                }
                let (nc, mi) = extras(&fa, r);
                z += nc.min(2.0) * m.w[k] + ((mi as f64).ln() - m.mi[0]) / m.mi[1] * m.w[k + 1] + m.w[k + 2];
                Ok(1.0 / (1.0 + (-z.clamp(-30.0, 30.0)).exp()))
            })
            .collect()
    }
    fn env(k: &str) -> Result<Option<f64>> {
        match std::env::var(k) {
            Ok(v) if !v.is_empty() => Ok(Some(v.trim().parse().with_context(|| format!("{k}={v}"))?)),
            _ => Ok(None),
        }
    }

    /// The fraction rescue run on the chain score's scan: (polish reasons, its output, cut, 5' truncation ratio).
    pub struct Frac<'a> {
        pub reasons: &'a str,
        pub out: &'a str,
        pub cut: f64,
        pub t5: f64,
    }
    /// The fraction-dropped chains of a polish-reasons table, per contig, in the score's 0-based form (what `frac_rescue` adds).
    fn frac_chains(reasons: &str) -> Result<Vec<(String, Chain)>> {
        let text = std::fs::read_to_string(reasons).with_context(|| format!("read {reasons}"))?;
        let mut out = Vec::new();
        for l in text.split_inclusive('\n').skip(1) {
            let f: Vec<&str> = l.strip_suffix('\n').unwrap_or(l).split('\t').collect();
            ensure!(f.len() > 5, "{reasons}: short line {l}");
            let e: Vec<Iv> = f[3].split(',').map(|x| x.split_once('-').ok_or_else(|| anyhow!("{reasons}: exons {x}")).and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect::<Result<_>>()?;
            if f[5] == "frac" && e.len() > 1 {
                out.push((f[1].to_string(), e.windows(2).map(|w| (w[0].1, w[1].0 - 1)).collect()));
            }
        }
        Ok(out)
    }

    pub fn apply(model_p: &str, gtf: &str, bam: &str, fasta: &str, out: &str, threads: usize, second: Option<(&str, &str)>, mut frac: Option<Frac>) -> Result<()> {
        let mut m = model(model_p)?;
        m.tau = env("RUSTLE_CHAINSCORE_TAU")?.filter(|x| *x != 0.0).unwrap_or(m.tau);
        let d = load(gtf)?;
        let per = per_contig(&d);
        let mut want = want_of(&per);
        // the rescue is a passenger: its failure leaves the filter as it is and no --frac output (the driver then runs frac-rescue)
        ensure!(frac.is_none() || second.is_some(), "--frac needs GTF2 and OUT2 (the final GTF the rescue is judged against)");
        match frac.as_ref().map(|fr| frac_chains(fr.reasons)) {
            Some(Ok(v)) => v.into_iter().for_each(|(c, ch)| { want.entry(c).or_default().insert(ch); }),
            Some(Err(e)) => {
                eprintln!("frac rescue skipped: {e:#}");
                frac = None;
            }
            None => {}
        }
        let scanned = scans(bam, want, threads)?;
        let rows = rows_all(fasta, &per, &scanned, threads)?;
        let p = score(&rows, &m, fasta)?;
        let mut bad: HashSet<(&str, &Chain)> = rows.iter().zip(&p).filter(|x| *x.1 < m.tau).map(|x| (x.0.chrom.as_str(), &x.0.chain)).collect();
        let (t5, n_score) = (env("RUSTLE_TRUNC5_RATIO")?.unwrap_or(0.0), bad.len());
        if t5 > 0.0 {
            bad.extend(rows.iter().filter(|r| (r.f["cont5"] + 1.0) / (r.f["full"] + 1.0) > t5).map(|r| (r.chrom.as_str(), &r.chain)));
        }
        let strip = |src: &str, dst: &str| -> Result<usize> {
            let text = std::fs::read_to_string(src).with_context(|| format!("read {src}"))?;
            let mut ex: IndexMap<(&str, &str), Vec<Iv>> = IndexMap::default();
            for l in text.split_inclusive('\n') {
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() > 8 && f[2] == "exon" {
                    ex.entry((f[0], tid(f[8])?)).or_default().push((int(f[3])? - 1, int(f[4])?));
                }
            }
            let mut drop = HashSet::default();
            for (k, mut e) in ex {
                e.sort_unstable();
                if e.len() > 1 && bad.contains(&(k.0, &rustle::introns_of(&e).collect::<Chain>())) {
                    drop.insert(k);
                }
            }
            let mut w = std::io::BufWriter::new(std::fs::File::create(dst).with_context(|| format!("write {dst}"))?);
            for l in text.split_inclusive('\n') {
                let f: Vec<&str> = l.split('\t').collect();
                if !(f.len() > 8 && rustle::whole_attr(f[8], "transcript_id").is_some_and(|t| drop.contains(&(f[0], t)))) {
                    w.write_all(l.as_bytes())?;
                }
            }
            w.flush()?;
            Ok(drop.len())
        };
        let n = strip(gtf, out)?;
        if let Some((g2, out2)) = second {
            println!("{g2}: dropped {} multi-exon transcripts by the same chain list", strip(g2, out2)?);
            if let Some(fr) = &frac {
                if let Err(e) = frac_rescue(gtf, fr.reasons, bam, fasta, out2, model_p, fr.out, threads, fr.cut, fr.t5, Some(&scanned)) {
                    eprintln!("frac rescue failed: {e:#}");
                    [fr.out.to_string(), format!("{}.tmp", fr.out), format!("{}.union.tmp", fr.out)].iter().for_each(|p| drop(std::fs::remove_file(p)));
                }
            }
        }
        let tail = if t5 > 0.0 { format!("; {} of these chains only by the 5' truncation rule (ratio > {t5})", bad.len() - n_score) } else { String::new() };
        println!("dropped {n} multi-exon transcripts ({} of {} chains) below score {}{tail}", bad.len(), rows.len(), pyfloat(m.tau));
        Ok(())
    }

    type Key = (String, Chain); // chain = 1-based (exon end, next exon start) introns
    /// cand: key -> (score, 5' truncation ratio); kept = score >= cut, ratio within t5, not in final, not a contiguous part of a longer final chain
    fn choose(cand: &HashMap<Key, (f64, f64)>, fin: &HashSet<Key>, cut: f64, t5: f64) -> Vec<Key> {
        let mut has: HashMap<(&str, Iv), Vec<&Chain>> = HashMap::default();
        for (c, ch) in fin {
            for i in ch {
                has.entry((c, *i)).or_default().push(ch);
            }
        }
        let inside = |c: &str, ch: &Chain| {
            has.get(&(c, ch[0])).is_some_and(|v| v.iter().any(|cu| cu.len() > ch.len() && is_run(ch, cu, cu.iter().position(|i| *i == ch[0]).unwrap())))
        };
        let mut good: Vec<Key> = cand.iter().filter(|(k, (s, r))| *s >= cut && (t5 <= 0.0 || *r <= t5) && !fin.contains(*k) && !inside(&k.0, &k.1)).map(|x| x.0.clone()).collect();
        good.sort();
        good
    }

    #[allow(clippy::too_many_arguments)]
    pub fn frac_rescue(base: &str, reasons: &str, bam: &str, fasta: &str, final_gtf: &str, model_p: &str, out: &str, threads: usize, cut: f64, t5: f64, scanned: Option<&HashMap<String, Scan>>) -> Result<()> {
        let m = model(model_p)?;
        ensure!(m.design == Design::Frozen, "frac-rescue: needs a frozen chain score model (design frozen9)");
        // {(chrom, introns): gene} of the multi-exon transcripts, in file order; a transcript id is one transcript whatever its contig
        let chains = |path: &str| -> Result<IndexMap<Key, String>> {
            let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
            let mut ex: IndexMap<&str, (Vec<Iv>, &str, &str)> = IndexMap::default();
            for l in text.split_inclusive('\n') {
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() > 8 && f[2] == "exon" {
                    let g = rustle::whole_attr(f[8], "gene_id").ok_or_else(|| anyhow!("no gene_id: {l}"))?;
                    let e = ex.entry(tid(f[8])?).or_insert((Vec::new(), "", ""));
                    e.0.push((int(f[3])?, int(f[4])?));
                    (e.1, e.2) = (f[0], g);
                }
            }
            let mut o = IndexMap::default();
            for (_, (mut e, c, g)) in ex {
                if e.len() > 1 {
                    e.sort_unstable();
                    o.insert((c.to_string(), rustle::introns_of(&e).collect()), g.to_string());
                }
            }
            Ok(o)
        };
        let have = chains(base)?;
        let mut gene: HashMap<(&str, Iv), &str> = HashMap::default();
        for ((c, ch), g) in &have {
            for i in ch {
                gene.insert((c, *i), g);
            }
        }
        let fin: HashSet<Key> = chains(final_gtf)?.into_keys().collect();
        // the fraction-dropped chains, written after the base GTF so that both are scored on the same BAM in one pass
        let tmp = format!("{out}.union.tmp");
        let mut rows: IndexMap<Key, (String, Vec<Iv>, i64, String, String)> = IndexMap::default();
        {
            let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("write {tmp}"))?);
            w.write_all(&std::fs::read(base)?)?;
            let text = std::fs::read_to_string(reasons).with_context(|| format!("read {reasons}"))?;
            for (n, l) in text.split_inclusive('\n').skip(1).enumerate() {
                let f: Vec<&str> = l.strip_suffix('\n').unwrap_or(l).split('\t').collect();
                ensure!(f.len() > 5, "{reasons}: short line {l}");
                let e: Vec<Iv> = f[3].split(',').map(|x| x.split_once('-').ok_or_else(|| anyhow!("{reasons}: exons {x}")).and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect::<Result<_>>()?;
                if f[5] != "frac" || e.len() < 2 {
                    continue;
                }
                let k: Key = (f[1].to_string(), rustle::introns_of(&e).collect());
                if have.contains_key(&k) || fin.contains(&k) || rows.contains_key(&k) {
                    continue;
                }
                let g = k.1.iter().find_map(|i| gene.get(&(f[1], *i))).map_or(format!("FR{n}"), |g| g.to_string());
                let at = format!("gene_id \"{g}\"; transcript_id \"{g}.fr{n}\"; reads \"{}\";", f[4]);
                writeln!(w, "{}\tRustle\ttranscript\t{}\t{}\t.\t{}\t.\t{at}", f[1], e[0].0, e[e.len() - 1].1, f[2])?;
                for (x, y) in &e {
                    writeln!(w, "{}\tRustle\texon\t{x}\t{y}\t.\t{}\t.\t{at}", f[1], f[2])?;
                }
                rows.insert(k, (f[2].to_string(), e, int(f[4])?, g.clone(), format!("{g}.fr{n}")));
            }
            w.flush()?;
        }
        let feat = match scanned {
            Some(sc) => load(&tmp).and_then(|d| rows_all(fasta, &per_contig(&d), sc, threads)),
            None => features(&tmp, bam, fasta, threads),
        };
        std::fs::remove_file(&tmp)?;
        let feat = feat?;
        let p = score(&feat, &m, fasta)?;
        let mut cand: HashMap<Key, (f64, f64)> = HashMap::default();
        for (r, x) in feat.iter().zip(&p) {
            let k: Key = (r.chrom.clone(), r.chain.iter().map(|i| (i.0, i.1 + 1)).collect()); // the score's key is 0-based half-open
            if rows.contains_key(&k) {
                cand.insert(k, (*x, (r.f["cont5"] + 1.0) / (r.f["full"] + 1.0)));
            }
        }
        let good = choose(&cand, &fin, cut, t5);
        let part = format!("{out}.tmp");
        {
            let mut w = std::io::BufWriter::new(std::fs::File::create(&part).with_context(|| format!("write {part}"))?);
            for k in &good {
                let (st, e, n, g, t) = &rows[k];
                let at = format!("gene_id \"{g}\"; transcript_id \"{t}\"; reads \"{n}\"; rescued \"frac\"; chain_score \"{:.3}\";", cand[k].0);
                writeln!(w, "{}\tRustle\ttranscript\t{}\t{}\t.\t{st}\t.\t{at}", k.0, e[0].0, e[e.len() - 1].1)?;
                for (x, y) in e {
                    writeln!(w, "{}\tRustle\texon\t{x}\t{y}\t.\t{st}\t.\t{at}", k.0)?;
                }
            }
            w.flush()?;
        }
        std::fs::rename(&part, out)?;
        println!("{} of {} fraction-dropped chains kept (chain score >= {cut})", good.len(), rows.len());
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn frac_chains_match_the_chains_load_makes_of_the_same_exons() {
            // the shared scan of chain-score --frac finds a frac chain only when both readers key it the same way
            let d = std::env::temp_dir().join(format!("frac_chains_{}", std::process::id()));
            std::fs::create_dir_all(&d).unwrap();
            let (r, g) = (d.join("r.tsv"), d.join("g.gtf"));
            std::fs::write(&r, "id\tchrom\tstrand\texons\treads\treason\nx\tc\t+\t101-200,301-400,501-600\t3\tfrac\ny\tc\t+\t101-200,301-400\t3\tsub\nz\tc\t-\t11-20\t3\tfrac\n").unwrap();
            let at = "gene_id \"G\"; transcript_id \"T\"; reads \"3\";";
            std::fs::write(&g, format!("c\tR\ttranscript\t101\t600\t.\t+\t.\t{at}\nc\tR\texon\t101\t200\t.\t+\t.\t{at}\nc\tR\texon\t301\t400\t.\t+\t.\t{at}\nc\tR\texon\t501\t600\t.\t+\t.\t{at}\n")).unwrap();
            let fc = frac_chains(r.to_str().unwrap()).unwrap();
            let loaded: Vec<(String, Chain)> = load(g.to_str().unwrap()).unwrap().into_keys().collect();
            std::fs::write(&r, "id\tchrom\tstrand\texons\treads\treason\nx\tc\t+\t101\t3\tfrac\n").unwrap();
            let bad = frac_chains(r.to_str().unwrap());
            std::fs::remove_dir_all(&d).unwrap(); // before the asserts: a failure leaves no folder behind
            assert_eq!(fc, loaded); // the `sub` row and the one-exon row are not frac chains
            assert!(bad.is_err()); // apply then drops --frac and the driver runs frac-rescue
        }

        #[test]
        fn choose_json_and_rounding_follow_the_scripts() {
            let k = |v: &[Iv]| ("c".to_string(), v.to_vec());
            let fin: HashSet<Key> = [k(&[(10, 20), (30, 40), (50, 60)])].into_iter().collect();
            let cand: HashMap<Key, (f64, f64)> = [
                (k(&[(30, 40), (50, 60)]), (0.9, 1.0)), // part of a final chain
                (k(&[(10, 20), (35, 40)]), (0.9, 1.0)), // kept
                (k(&[(10, 20), (36, 40)]), (0.4, 1.0)), // score under the cut
                (k(&[(10, 20), (37, 40)]), (0.9, 5.0)), // 5' truncation ratio
            ]
            .into_iter()
            .collect();
            assert_eq!(choose(&cand, &fin, 0.5, 3.22), vec![k(&[(10, 20), (35, 40)])]);
            assert_eq!(choose(&cand, &fin, 0.5, 0.0).len(), 2);
            let j = json(br#"{"design": "frozen9", "names": ["a\"b", "c"], "thr": [[0.1, -2e-3], []], "tau": 0.018, "x": null}"#, &mut 0).unwrap();
            assert!(matches!(j.get("tau"), Some(J::Num(t)) if *t == 0.018) && matches!(j.get("x"), Some(J::Other)));
            assert!(matches!(j.get("thr"), Some(J::Arr(v)) if v[0].nums().unwrap() == [0.1, -0.002] && v[1].nums().unwrap().is_empty()));
            assert!(matches!(j.get("names"), Some(J::Arr(v)) if v.len() == 2));
            assert_eq!((round(2.675, 2), round(0.12345, 4), round(1.0 / 3.0, 3)), (2.67, 0.1235, 0.333)); // as Python's round
            assert_eq!((pyfloat(0.018), pyfloat(1.0)), ("0.018".to_string(), "1.0".to_string()));
            assert_eq!(rustle::whole_attr("gene_id \"g\"; oneread_reads \"7\"; reads \"3\";", "reads"), Some("3"));
        }
    }
}

/// The seed pools (registers 1942, 2348): `seed-rule` and `pool-bam`. One pass over the BAM in file order, two for the rules
/// that look at where the sample's own primaries lie.
mod seed_pool {
    use anyhow::{bail, ensure, Context, Result};
    use rustle::types::IndexMap;
    use noodles_sam::alignment::record::cigar::op::Kind;
    use rayon::prelude::*;
    use rustle::types::{HashMap, HashSet};
    use std::io::Write as _;

    fn int(x: &str) -> Result<i64> {
        x.parse::<i64>().with_context(|| format!("score table: not a number: {x}"))
    }
    /// the table's header names its BAM's size: another BAM's scores would filter silently wrong
    fn same_bam(line: &str, tab: &str, bam: &str) -> Result<()> {
        if let Some(n) = line.split("\tbam_bytes=").nth(1).and_then(|x| x.split_whitespace().next()).and_then(|x| x.parse::<u64>().ok()) {
            ensure!(n == std::fs::metadata(bam)?.len(), "{tab} is not the table of {bam}");
        }
        Ok(())
    }
    /// seedrule_bam.py `load`: the best ms of a read that has a second place within `gap` of it, else None
    pub fn tie_ms(f: &[&str], gap: i64) -> Result<Option<i64>> {
        Ok(if f[3] != "1" && int(f[7])? >= int(f[6])? - gap { Some(int(f[6])?) } else { None })
    }
    /// the records of one contig, in file order (through the index, as pysam's fetch(contig))
    pub(super) fn scan(bam: &str, contig: &str, f: impl FnMut(&noodles_bam::Record) -> Result<()>) -> Result<()> {
        scan_span(bam, contig, (0, i64::MAX), f)
    }
    /// the records of `contig` whose alignment start (0-based) lies in [lo, hi), in file order
    pub(super) fn scan_span(bam: &str, contig: &str, (lo, hi): (i64, i64), mut f: impl FnMut(&noodles_bam::Record) -> Result<()>) -> Result<()> {
        rustle::bam::each_record(bam, contig, lo as u64, if hi == i64::MAX { u64::MAX } else { hi as u64 }, |r, _| f(r))
    }
    const WIN: i64 = 8_000_000;
    /// A contig is read in windows of record starts, so that several threads share a long chromosome (register 2356: one
    /// thread per contig left the whole run waiting for chr1). The last window is open-ended.
    pub fn windows(bam: &str, contig: &str, len: usize) -> Vec<(i64, i64)> {
        let mut w: Vec<(i64, i64)> = rustle::bam::windows(bam, contig, len.max(1) as u64, WIN as u64).into_iter().map(|(a, b)| (a as i64, b as i64)).collect();
        w.last_mut().unwrap().1 = i64::MAX;
        w
    }
    /// put(record, as primary): `true` writes the record with its secondary flag cleared (seed-rule --repick)
    type Put<'a> = &'a mut dyn FnMut(&noodles_bam::Record, bool) -> Result<()>;
    /// `prep(contig, id)` runs once per contig (contigs in parallel) and its result is handed to `job(state, contig, id, window, put)`,
    /// which runs once per window of every contig, in parallel; what it hands to `put` goes to OUT in header order, each
    /// contig's windows in order and each window's records in the order given (the scripts' per-contig parts joined). OUT is
    /// written beside itself first, then indexed. Records without a contig are never read.
    fn per_piece<S: Send + Sync, C: Send>(
        bam: &str,
        out: &str,
        threads: usize,
        prep: impl Fn(&str, usize) -> Result<S> + Sync,
        job: impl Fn(&S, &str, usize, (i64, i64), Put) -> Result<C> + Sync,
    ) -> Result<Vec<C>> {
        per_piece_edit(bam, out, threads, "RUSTLE_SEEDPOOL_KEEP", windows, prep, |s, c, id, win, w| {
            job(s, c, id, win, &mut |r, primary| {
                if !primary {
                    return w(r, None);
                }
                w(r, Some(&|b| b.flags_mut().remove(noodles_sam::alignment::record::Flags::SECONDARY)))
            })
        })
    }
    /// put(record, edit): `None` writes the record as it is, `Some(edit)` the record after `edit` changed it
    pub(super) type PutEdit<'a> = &'a mut dyn FnMut(&noodles_bam::Record, Option<&dyn Fn(&mut noodles_sam::alignment::RecordBuf)>) -> Result<()>;
    fn place(id: usize, r: &impl noodles_sam::alignment::Record) -> Result<rustle::bam_file::Place> {
        let beg = r.alignment_start().transpose()?.map_or(-1, |p| usize::from(p) as i64 - 1);
        let mapped = !r.flags()?.is_unmapped();
        let span = if mapped { (r.cigar().alignment_span()? as i64).max(1) } else { 1 };
        Ok(rustle::bam_file::Place { tid: id as i32, beg, end: beg + span, mapped })
    }
    /// Windows of WIN bases, whatever they hold: for a job whose result depends on where they are cut (the short-exon repair).
    pub(super) fn fixed_windows(_: &str, _: &str, len: usize) -> Vec<(i64, i64)> {
        let n = (len as i64 / WIN).max(1);
        (0..n).map(|i| (i * WIN, if i + 1 == n { i64::MAX } else { (i + 1) * WIN })).collect()
    }
    /// [`per_piece`] with edited records; `cut` = [`windows`] or [`fixed_windows`]; `keep` names the switch that asks for a normally compressed OUT.
    pub(super) fn per_piece_edit<S: Send + Sync, C: Send>(
        bam: &str,
        out: &str,
        threads: usize,
        keep: &str,
        cut: impl Fn(&str, &str, usize) -> Vec<(i64, i64)>,
        prep: impl Fn(&str, usize) -> Result<S> + Sync,
        job: impl Fn(&S, &str, usize, (i64, i64), PutEdit) -> Result<C> + Sync,
    ) -> Result<Vec<C>> {
        use rustle::bam_file;
        use std::io::{Read, Seek};
        let header = rustle::bam::shared_header(bam).with_context(|| format!("open {bam}"))?;
        let names: Vec<String> = header.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).to_string()).collect();
        // a part file holds one window of a chromosome, or as many scaffolds of a draft genome as make WIN bases
        // (one file each was 100,000 files). Contigs the index places no record on have no window.
        let counts = rustle::bam::contig_record_counts(bam)?;
        let mut pieces: Vec<Vec<(usize, (i64, i64))>> = Vec::new();
        let mut room = 0;
        for (id, s) in header.reference_sequences().values().enumerate().filter(|(id, _)| counts[*id].1 != Some(0)) {
            let len = usize::from(s.length());
            let wins = cut(bam, &names[id], len);
            let alone = wins.len() > 1;
            for w in wins {
                if room <= 0 {
                    pieces.push(Vec::new());
                    room = WIN;
                }
                pieces.last_mut().unwrap().push((id, w));
                room -= if alone { WIN } else { len as i64 };
            }
        }
        // OUT is a throw-away copy unless `keep` is set (RUSTLE_SEEDPOOL_KEEP for the pools): compressed fast, the records are the same
        let level = if std::env::var(keep).is_ok_and(|v| !v.is_empty() && v != "0") { noodles_bgzf::writer::CompressionLevel::default() } else { noodles_bgzf::writer::CompressionLevel::FAST };
        let bgzf = |path: &str| -> Result<noodles_bgzf::Writer<std::fs::File>> {
            Ok(noodles_bgzf::writer::Builder::default().set_compression_level(level).build_from_writer(std::fs::File::create(path).with_context(|| format!("write {path}"))?))
        };
        let part = |i: usize| format!("{out}.part.{i:06}");
        let pool = rustle::pool(threads)?;
        let states: Vec<S> = pool.install(|| names.par_iter().enumerate().map(|(id, c)| prep(c, id)).collect::<Result<_>>())?;
        let res: Result<Vec<(Vec<C>, bam_file::Index)>> = pool.install(|| {
            pieces
                .par_iter()
                .enumerate()
                .map(|(i, wins)| {
                    let mut w = noodles_bam::io::Writer::from(bgzf(&part(i))?);
                    let mut index = bam_file::Index::default();
                    let c = wins.iter().map(|&(id, win)| job(&states[id], &names[id], id, win, &mut |r, edit| {
                        use noodles_sam::alignment::io::Write as _;
                        let from = u64::from(w.get_ref().virtual_position());
                        let place = if let Some(edit) = edit {
                            let mut b = noodles_sam::alignment::RecordBuf::try_from_alignment_record(&header, r)?;
                            edit(&mut b);
                            w.write_alignment_record(&header, &b)?;
                            place(id, &b)? // where the edit put it
                        } else {
                            w.write_record(&header, r)?;
                            place(id, r)?
                        };
                        index.add(place, from, w.get_ref().virtual_position().into())
                    })).collect::<Result<Vec<C>>>()?;
                    w.into_inner().finish()?;
                    Ok((c, index))
                })
                .collect()
        });
        let clean = |r: Result<Vec<(Vec<C>, bam_file::Index)>>| r.inspect_err(|_| (0..pieces.len()).for_each(|i| drop(std::fs::remove_file(part(i)))));
        let res = clean(res)?;
        // header block + every part without its 28-byte end marker + one end marker
        const EOF: u64 = 28;
        let tmp = format!("{out}.tmp");
        let mut w = noodles_bam::io::Writer::from(bgzf(&tmp)?);
        w.write_header(&header)?;
        drop(w.into_inner().finish()?);
        let mut f = std::fs::OpenOptions::new().read(true).write(true).open(&tmp)?;
        let (len, mut eof) = (f.metadata()?.len(), [0u8; EOF as usize]);
        f.seek(std::io::SeekFrom::Start(len - EOF))?;
        f.read_exact(&mut eof)?;
        f.set_len(len - EOF)?;
        // every part goes to its own place in OUT, several at a time (register 2356: copied one after another, the parts
        // took longer than reading the BAM)
        use std::os::unix::fs::FileExt;
        let mut at = vec![len - EOF];
        for i in 0..pieces.len() {
            let n = std::fs::metadata(part(i))?.len();
            ensure!(n >= EOF, "{}: short part", part(i));
            at.push(at[i] + n - EOF);
        }
        f.set_len(at[pieces.len()] + EOF)?;
        pool.install(|| {
            (0..pieces.len()).into_par_iter().try_for_each(|i| -> Result<()> {
                let n = (at[i + 1] - at[i]) as usize;
                if n > 0 {
                    f.write_all_at(&std::fs::read(part(i))?[..n], at[i])?;
                }
                Ok(std::fs::remove_file(part(i))?)
            })
        })?;
        f.write_all_at(&eof, at[pieces.len()])?;
        drop(f);
        std::fs::rename(&tmp, out)?;
        let mut index = bam_file::Index::default();
        let mut found = Vec::new();
        for (i, (c, x)) in res.into_iter().enumerate() {
            found.extend(c);
            index.append(x, at[i]);
        }
        index.write(&format!("{out}.bai"), names.len())?;
        Ok(found)
    }

    /// repick_primary.py `parts`: the alignment cut at its N operations -> exons
    pub(super) fn exons(r: &noodles_bam::Record) -> Result<Vec<(i64, i64)>> {
        let Some(st) = r.alignment_start() else { return Ok(Vec::new()) };
        let mut p = usize::from(st?) as i64 - 1;
        let (mut s, mut ex) = (p, Vec::new());
        for op in r.cigar().iter() {
            let op = op?;
            let n = op.len() as i64;
            match op.kind() {
                Kind::Skip => {
                    ex.push((s, p));
                    p += n;
                    s = p;
                }
                Kind::Match | Kind::Deletion | Kind::SequenceMatch | Kind::SequenceMismatch => p += n,
                _ => {}
            }
        }
        ex.push((s, p));
        Ok(ex)
    }
    /// repick_primary.py `choose`: (is primary, ms, clear reads) per candidate, the primary first -> index of the choice
    pub fn choose(c: &[(bool, i64, usize)]) -> usize {
        let top = c.iter().map(|x| x.1).max().unwrap();
        let w: Vec<f64> = c.iter().map(|x| (x.2 as f64 + 0.5) * (-((top - x.1) as f64)).exp()).collect();
        let p = c.iter().position(|x| x.0).unwrap();
        let b = (0..c.len()).fold(0, |b, i| if w[i] > w[b] { i } else { b });
        if w[b] > w[p] * (1.0 + 1e-9) { b } else { p }
    }
    /// candidates (key, exons) of one contig against the exons of the clear reads there -> clear reads sharing an aligned base
    pub fn clear_counts(clear: &[Vec<(i64, i64)>], cands: &[Vec<(i64, i64)>]) -> Vec<usize> {
        const BIN: i64 = 50_000;
        let mut bins: HashMap<i64, Vec<usize>> = HashMap::default();
        for (i, ex) in clear.iter().enumerate() {
            let b: HashSet<i64> = ex.iter().flat_map(|&(s, e)| s / BIN..=(e - 1) / BIN).collect();
            b.into_iter().for_each(|b| bins.entry(b).or_default().push(i));
        }
        cands
            .iter()
            .map(|ex| {
                let ids: HashSet<usize> = ex.iter().flat_map(|&(s, e)| s / BIN..=(e - 1) / BIN).flat_map(|b| bins.get(&b).into_iter().flatten().copied()).collect();
                ids.into_iter().filter(|&i| ex.iter().any(|&(s, e)| clear[i].iter().any(|&(s2, e2)| s < e2 && s2 < e))).count()
            })
            .collect()
    }
    type Best = HashMap<Vec<u8>, (i64, Option<i64>, bool)>;
    type Move = (usize, i64, i64, usize);
    /// seedrule_bam.py `repick`: read -> (contig, start, end, clear reads there) of the tied reads that move
    fn repick(bam: &str, best: &Best, gap: i64, threads: usize) -> Result<IndexMap<Vec<u8>, Move>> {
        use rayon::prelude::*;
        let header = rustle::bam::shared_header(bam)?;
        let names: Vec<String> = header.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).to_string()).collect();
        let lens: Vec<usize> = header.reference_sequences().values().map(|s| usize::from(s.length())).collect();
        let pieces: Vec<(usize, (i64, i64))> = lens.iter().enumerate().flat_map(|(id, l)| windows(bam, &names[id], *l).into_iter().map(move |w| (id, w))).collect();
        let pool = rustle::pool(threads)?;
        // pass 1: the seed records of the reads with a tie: (ms, contig, start, end, is primary, exons)
        type Rec = (i64, usize, i64, i64, bool, Vec<(i64, i64)>);
        let tied: Result<Vec<Vec<(Vec<u8>, Rec)>>> = pool.install(|| {
            pieces
                .par_iter()
                .map(|&(id, win)| {
                    let mut o = Vec::new();
                    scan_span(bam, &names[id], win, |r| {
                        let Some((name, (_, Some(bm), _))) = r.name().and_then(|n| best.get_key_value(&n[..])) else { return Ok(()) };
                        let Some(ms) = rustle::bam::record_ms(r).map(i64::from).filter(|ms| !r.flags().is_supplementary() && *ms >= bm - gap) else { return Ok(()) };
                        let ex = exons(r)?;
                        o.push((name.clone(), (ms, id, ex[0].0, ex[ex.len() - 1].1, !r.flags().is_secondary(), ex)));
                        Ok(())
                    })?;
                    Ok(o)
                })
                .collect()
        });
        let mut recs: IndexMap<Vec<u8>, Vec<Rec>> = IndexMap::default();
        tied?.into_iter().flatten().for_each(|(q, x)| recs.entry(q).or_default().push(x));
        // the primary (when it has the read's best ms) and its alignments at another place: other contig or start > 5 kb away
        let mut cont: Vec<(&Vec<u8>, Vec<&Rec>)> = Vec::new();
        for (q, v) in &recs {
            let Some(p) = v.iter().position(|r| r.4).filter(|&p| v[p].0 >= best[q].1.unwrap()) else { continue };
            let riv: Vec<&Rec> = v.iter().enumerate().filter(|(i, r)| *i != p && (r.1 != v[p].1 || (r.2 - v[p].2).abs() > 5000)).map(|x| x.1).collect();
            if !riv.is_empty() {
                cont.push((q, std::iter::once(&v[p]).chain(riv).collect()));
            }
        }
        let mut jobs: std::collections::BTreeMap<usize, Vec<((usize, usize), &Vec<(i64, i64)>)>> = Default::default();
        for (qi, (_, cs)) in cont.iter().enumerate() {
            cs.iter().enumerate().for_each(|(i, c)| jobs.entry(c.1).or_default().push(((qi, i), &c.5)));
        }
        // pass 2: the clear primaries on the contigs with candidates
        let counts: Result<Vec<Vec<((usize, usize), usize)>>> = pool.install(|| {
            jobs.par_iter()
                .map(|(id, cands)| {
                    let mut spans: Vec<(i64, i64)> = cands.iter().map(|c| (c.1[0].0, c.1[c.1.len() - 1].1)).collect();
                    spans.sort_unstable();
                    let mut merged: Vec<(i64, i64)> = Vec::new();
                    for (s, e) in spans {
                        match merged.last_mut() {
                            Some(m) if s <= m.1 => m.1 = m.1.max(e),
                            _ => merged.push((s, e)),
                        }
                    }
                    let clear: Vec<Vec<(i64, i64)>> = windows(bam, &names[*id], lens[*id])
                        .par_iter()
                        .map(|&win| {
                    let mut clear = Vec::new();
                    scan_span(bam, &names[*id], win, |r| {
                        let fl = r.flags();
                        if fl.is_secondary() || fl.is_supplementary() || fl.is_unmapped() || !r.name().and_then(|n| best.get(&n[..])).is_some_and(|b| b.2) {
                            return Ok(());
                        }
                        let ex = exons(r)?;
                        let (s, e) = (ex[0].0, ex[ex.len() - 1].1);
                        let i = merged.partition_point(|m| m.1 <= s); // only reads on a candidate's span can share a base with it
                        if merged.get(i).is_some_and(|m| m.0 < e) {
                            clear.push(ex);
                        }
                        Ok(())
                    })?;
                    Ok(clear)
                        })
                        .collect::<Result<Vec<Vec<_>>>>()?
                        .into_iter()
                        .flatten()
                        .collect();
                    let ex: Vec<Vec<(i64, i64)>> = cands.iter().map(|c| c.1.clone()).collect();
                    Ok(cands.iter().map(|c| c.0).zip(clear_counts(&clear, &ex)).collect())
                })
                .collect()
        });
        let ab: HashMap<(usize, usize), usize> = counts?.into_iter().flatten().collect();
        let mut moves = IndexMap::default();
        for (qi, (q, cs)) in cont.iter().enumerate() {
            let n: Vec<usize> = (0..cs.len()).map(|i| ab[&(qi, i)]).collect();
            if n[0] != 0 || n[1..].iter().all(|x| *x == 0) {
                continue; // only "clear reads at another place only" moves a read
            }
            let i = choose(&cs.iter().zip(&n).map(|(c, k)| (c.4, c.0, *k)).collect::<Vec<_>>());
            if i != 0 {
                moves.insert((*q).clone(), (cs[i].1, cs[i].2, cs[i].3, n[i]));
            }
        }
        Ok(moves)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn seed_rule(bam: &str, tab: &str, out: &str, mode: &str, mapq: i32, gap: i64, ratio: f64, threads: usize, re_pick: bool) -> Result<()> {
        ensure!(mode == "strict" || mode == "two", "seed-rule: --mode must be strict or two");
        ensure!(!re_pick || mode == "strict", "seedrule_bam: --repick needs --mode strict");
        let two = mode == "two";
        // read -> (best AS, best ms when the read has a second place within `gap` of it, no other alignment within 10 ms)
        let mut best: Best = HashMap::default();
        // streamed (a human table is 4 GB); strict without --repick reads only the tied reads' entry, so only those are kept
        let keep_all = re_pick || two;
        let mut head = String::new();
        std::io::BufRead::read_line(&mut rustle::open_text(tab)?, &mut head)?;
        if head.starts_with('#') {
            same_bam(head.trim_end(), tab, bam)?;
        }
        best.extend(rustle::pool(threads)?.install(|| rustle::table_lines(tab, |l| {
            let f: Vec<&str> = l.splitn(10, '\t').collect();
            ensure!(f.len() > 7, "{tab}: short line {l}");
            let tie = tie_ms(&f, gap)?;
            if !keep_all && tie.is_none() {
                return Ok(None);
            }
            Ok(Some((f[0].as_bytes().to_vec(), (int(f[1])?, tie, f[3] == "1" || int(f[7])? < int(f[6])? - 10))))
        }))?);
        let (header, mut moves) = (rustle::bam::shared_header(bam)?, IndexMap::default());
        let names: Vec<String> = header.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).to_string()).collect();
        if re_pick {
            moves = repick(bam, &best, gap, threads)?;
            let mut rows: Vec<(&Vec<u8>, &Move)> = moves.iter().collect();
            rows.sort();
            let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{out}.repick.tsv.tmp"))?);
            writeln!(w, "read\tcontig\tstart\tend\tclear_reads")?;
            for (q, (c, s, e, k)) in rows {
                writeln!(w, "{}\t{}\t{s}\t{e}\t{k}", String::from_utf8_lossy(q), names[*c])?;
            }
            w.flush()?;
            std::fs::rename(format!("{out}.repick.tsv.tmp"), format!("{out}.repick.tsv"))?;
        }
        let lens: Vec<usize> = header.reference_sequences().values().map(|s| usize::from(s.length())).collect();
        let seed = |r: &noodles_bam::Record| {
            let strong = !r.flags().is_secondary() && r.mapping_quality().map_or(255, |q| u8::from(q) as i32) > mapq;
            strong || r.name().and_then(|n| best.get(&n[..]).and_then(|b| b.1)).zip(rustle::bam::record_ms(r)).is_some_and(|(b, ms)| ms as i64 >= b - gap)
        };
        // --mode two, pass 1: where a seed lies, and the seeds' introns
        let prep = |c: &str, id: usize| -> Result<(Runs, HashSet<(i64, i64)>)> {
            if !two {
                return Ok((Runs(Vec::new()), HashSet::default()));
            }
            let found: Vec<(Vec<(i64, i64)>, Vec<(i64, i64)>)> = windows(bam, c, lens[id])
                .par_iter()
                .map(|&w| {
                    let (mut bl, mut jn) = (Vec::new(), Vec::new());
                    scan_span(bam, c, w, |r| {
                        if seed(r) {
                            let (b, j) = parts(r)?;
                            bl.extend(b);
                            jn.extend(j);
                        }
                        Ok(())
                    })?;
                    Ok((bl, jn))
                })
                .collect::<Result<_>>()?;
            let own: HashSet<(i64, i64)> = found.iter().flat_map(|f| f.1.iter().copied()).collect();
            Ok((Runs::from_blocks(found.iter().flat_map(|f| f.0.iter().copied()), 1), own))
        };
        let n = per_piece(bam, out, threads, prep, |st, c, id, win, put| {
            let (runs, own) = st;
            // a re-placed read's records share their start, so they meet in one window
            let (mut n, mut done) = ([0u64; 3], HashSet::default()); // seeds, support, dropped
            scan_span(bam, c, win, |r| {
                if let Some((q, m)) = r.name().and_then(|q| moves.get_key_value(&q[..])).filter(|_| !r.flags().is_supplementary()) {
                    // --repick: the re-placed read keeps one alignment, as its primary
                    let ex = exons(r)?;
                    if ex.is_empty() || (id, ex[0].0, ex[ex.len() - 1].1) != (m.0, m.1, m.2) || !done.insert(q) {
                        n[2] += 1;
                        return Ok(());
                    }
                    n[0] += 1;
                    return put(r, true);
                }
                if seed(r) {
                    n[0] += 1;
                } else if two && {
                    let near = || r.name().and_then(|q| best.get(&q[..])).zip(rustle::bam::record_as(r)).is_some_and(|(b, a)| a as f64 >= ratio * b.0 as f64);
                    let (bl, jn) = parts(r)?;
                    (!r.flags().is_secondary() || near()) && bl.iter().map(|x| runs.within(x.0, x.1)).sum::<i64>() >= 50 && jn.iter().all(|j| own.contains(j))
                } {
                    n[1] += 1;
                } else {
                    n[2] += 1;
                    return Ok(());
                }
                put(r, false)
            })?;
            Ok(n)
        })?;
        let n = n.iter().fold([0u64; 3], |a, x| [a[0] + x[0], a[1] + x[1], a[2] + x[2]]);
        let moved = if re_pick { format!(", re-placed reads {}", moves.len()) } else { String::new() };
        println!("seedrule_bam ({mode}, MAPQ > {mapq}, ms gap {gap}, ratio {}): seeds {}, support {}, dropped {}{moved} -> {out}", super::chain_score::pyfloat(ratio), n[0], n[1], n[2]);
        Ok(())
    }

    /// the bases of a contig that at least k records cover, as sorted runs with the bases before each run
    pub struct Runs(Vec<(i64, i64, i64)>);
    impl Runs {
        #[cfg(test)]
        pub fn from_depth(d: &mut [i32], k: i32) -> Runs {
            let (mut v, mut acc, mut total, mut st) = (Vec::new(), 0i32, 0i64, None);
            for (i, x) in d.iter().enumerate() {
                acc += x;
                match (acc >= k, st) {
                    (true, None) => st = Some(i as i64),
                    (false, Some(s)) => {
                        v.push((s, i as i64, total));
                        total += i as i64 - s;
                        st = None;
                    }
                    _ => {}
                }
            }
            Runs(v)
        }
        /// the same runs from the blocks themselves ([x, y) each), without an array as long as the contig
        pub fn from_blocks(blocks: impl Iterator<Item = (i64, i64)>, k: i32) -> Runs {
            let mut ev: Vec<(i64, i32)> = blocks.flat_map(|(x, y)| [(x, 1), (y, -1)]).collect();
            ev.sort_unstable();
            let (mut v, mut acc, mut total, mut st, mut i) = (Vec::new(), 0i32, 0i64, None, 0);
            while i < ev.len() {
                let p = ev[i].0;
                while i < ev.len() && ev[i].0 == p {
                    acc += ev[i].1;
                    i += 1;
                }
                match (acc >= k, st) {
                    (true, None) => st = Some(p),
                    (false, Some(s)) => {
                        v.push((s, p, total));
                        total += p - s;
                        st = None;
                    }
                    _ => {}
                }
            }
            Runs(v)
        }
        /// covered bases before position p
        fn before(&self, p: i64) -> i64 {
            let i = self.0.partition_point(|r| r.0 < p);
            if i == 0 { 0 } else { self.0[i - 1].2 + (p.min(self.0[i - 1].1) - self.0[i - 1].0) }
        }
        pub fn within(&self, a: i64, b: i64) -> i64 {
            self.before(b) - self.before(a)
        }
    }
    /// (aligned blocks, introns) of a record: M / = / X stretches, and N operations
    fn parts(r: &noodles_bam::Record) -> Result<(Vec<(i64, i64)>, Vec<(i64, i64)>)> {
        let Some(st) = r.alignment_start() else { return Ok((Vec::new(), Vec::new())) };
        let (mut p, mut bl, mut jn) = (usize::from(st?) as i64 - 1, Vec::new(), Vec::new());
        for op in r.cigar().iter() {
            let op = op?;
            let n = op.len() as i64;
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    bl.push((p, p + n));
                    p += n;
                }
                Kind::Deletion => p += n,
                Kind::Skip => {
                    jn.push((p, p + n));
                    p += n;
                }
                _ => {}
            }
        }
        Ok((bl, jn))
    }

    /// The secondary alignments a rule admits (register 1942), beside every primary and supplementary record; the result is
    /// assembled with `--seed-pool all`. Each rule against the read's genome-wide best in the score table:
    ///   as:R      AS >= R x best AS      (as:0.98 = the `good` pool; the control that this emulation is faithful)
    ///   ms:R      ms >= R x best ms      (the same width on the score minimap2 ranks by)
    ///   msgap:N   ms >= best ms - N      (msgap:10 = the near-tie band of the labels)
    ///   ownties:as:R:K[:Q[:GAP]]   the `own` rule below, and every secondary that ties exactly on ms with the read's best is kept
    ///                        whatever the gates say (row 2204: exact ties are unresolvable, so they seed every place they fit)
    ///   asintron:R:G:P  the `good` pool PLUS the secondaries that tie on ms and lose on AS only by their introns (register
    ///             1953): kept when AS >= R x best AS, or when ms >= best ms - G and AS >= R x best AS - P x (introns of this
    ///             alignment). AS charges about 24 per intron and ms nothing, so a spliced alignment that fits as well as an
    ///             intronless one, base for base, is 24 x introns behind on AS and falls out of the AS pool.
    ///   anchor:S:R:K  (register 1961) the `good` pool PLUS the secondaries at >= R x the read's best on score S (as or ms) that
    ///             land where the sample has reads of its own: at least 50 of the alignment's bases lie where >= K primary
    ///             alignments with mapping quality >= 1 are stacked. A place nothing is placed at without a tie-break gets none.
    ///   janchor:S:R:K  as anchor, and every intron of the secondary must be an intron of one of those primary alignments (same
    ///             two ends): the secondary can add support to a structure the place's own reads show, never a new one.
    ///   own:S:R:K   (register 1984) own-evidence seeding: a secondary is kept ONLY when its score is >= R x the read's best on S AND
    ///             it is anchored (as `anchor`) AND every intron of it is an intron of a placed primary there (as `janchor`). No
    ///             unconditional band: with R = 0.98 this is today's pool minus the seeds at places the sample puts no read of
    ///             its own at. A fifth field sets the lowest mapping quality of a placed primary (default 1; `own:as:0.98:1:0` = any
    ///             primary, also one placed by the tie-break).
    /// A secondary without the tag, or of a read missing from the table, is kept (as the assembler does). Reads without a
    /// position (unmapped) are not copied: the assembler does not read them.
    pub fn pool_bam(bam: &str, tab: &str, out: &str, rule: &str, threads: usize) -> Result<()> {
        let f: Vec<&str> = rule.split(':').collect();
        let kind = f[0];
        let fl = |i: usize| -> Result<f64> { f.get(i).ok_or_else(|| anyhow::anyhow!("pool-bam: --rule {rule}: too few fields"))?.parse::<f64>().with_context(|| format!("--rule {rule}")) };
        let placed = matches!(kind, "anchor" | "janchor" | "own" | "ownties"); // rules that look at where the sample's own primaries lie
        ensure!(placed || matches!(kind, "as" | "ms" | "msgap" | "asintron"), "pool-bam: unknown rule {rule}");
        // S:R:K[:Q[:GAP]] of the placed rules; R (or N) of as / ms / msgap; R:G:P of asintron
        let (mut by_as, mut k, mut min_mapq, mut tiegap) = (kind == "as", 1i32, 1i64, 0i64);
        let ratio = if placed {
            ensure!((4..=6).contains(&f.len()) && (kind == "ownties" || f.len() < 6), "pool-bam: --rule {rule}: expected {kind}:S:R:K[:Q]");
            by_as = match f[1] { "as" => true, "ms" => false, _ => bail!("pool-bam: --rule {rule}: the score must be as or ms") };
            let r = fl(2)?;
            (k, min_mapq, tiegap) = (int(f[3])? as i32, f.get(4).map_or(Ok(1), |x| int(x))?, f.get(5).map_or(Ok(0), |x| int(x))?);
            r
        } else {
            ensure!(f.len() == if kind == "asintron" { 4 } else { 2 }, "pool-bam: --rule {rule}: wrong number of fields");
            fl(1)?
        };
        let (ai_gap, ai_pen) = if kind == "asintron" { (fl(2)?, fl(3)?) } else { (0.0, 0.0) };
        let (ties, own_rule, need_own) = (kind == "ownties", matches!(kind, "own" | "ownties"), matches!(kind, "janchor" | "own" | "ownties"));
        // pool_bam.py `load_best`: read -> (best AS, best ms); of the molecules whose one record is a primary only the first is kept
        let num = |x: &str| x.strip_prefix('-').unwrap_or(x).bytes().all(|c| c.is_ascii_digit()).then(|| x.parse::<i64>().ok()).flatten().filter(|_| !x.trim_start_matches('-').is_empty());
        let mut best: HashMap<Vec<u8>, (Option<i64>, Option<i64>)> = HashMap::default();
        let mut one = false;
        let text = std::fs::read_to_string(tab).with_context(|| format!("read {tab}"))?;
        for l in text.lines() {
            if l.starts_with('#') {
                same_bam(l, tab, bam)?;
                continue;
            }
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() > 1, "{tab}: short line {l}");
            let single = f.len() > 4 && f[3] == "1" && f[4] != "NA";
            if one && single {
                continue;
            }
            one = one || (single && f.len() > 6 && num(f[6]).is_some());
            best.insert(f[0].as_bytes().to_vec(), (num(f[1]), f.get(6).and_then(|x| num(x))));
        }
        ensure!(kind == "as" || best.values().any(|b| b.1.is_some()), "pool_bam: {tab} has no ms columns; --rule {rule} cannot be applied (rebuild the table with as_table)");
        let lens: Vec<usize> = rustle::bam::contig_lengths(bam)?.into_values().collect();
        // pass 1 (the placed rules): where at least k placed primaries lie, and their introns
        let prep = |c: &str, id: usize| -> Result<(Runs, HashSet<(i64, i64)>)> {
            if !placed {
                return Ok((Runs(Vec::new()), HashSet::default()));
            }
            let found: Vec<(Vec<(i64, i64)>, Vec<(i64, i64)>)> = windows(bam, c, lens[id])
                .par_iter()
                .map(|&w| {
                    let (mut bl, mut jn) = (Vec::new(), Vec::new());
                    scan_span(bam, c, w, |r| {
                        let fl = r.flags();
                        if fl.is_secondary() || fl.is_supplementary() || (r.mapping_quality().map_or(255, |q| u8::from(q) as i64) < min_mapq) {
                            return Ok(());
                        }
                        let (b, j) = parts(r)?;
                        bl.extend(b);
                        if need_own {
                            jn.extend(j);
                        }
                        Ok(())
                    })?;
                    Ok((bl, jn))
                })
                .collect::<Result<_>>()?;
            let own: HashSet<(i64, i64)> = found.iter().flat_map(|f| f.1.iter().copied()).collect();
            Ok((Runs::from_blocks(found.iter().flat_map(|f| f.0.iter().copied()), k), own))
        };
        let n = per_piece(bam, out, threads, prep, |st, c, _, win, put| {
            let (runs, own) = st;
            let (mut seen, mut kept) = (0u64, 0u64);
            scan_span(bam, c, win, |r| {
                if !r.flags().is_secondary() {
                    return put(r, false);
                }
                seen += 1;
                let b = r.name().and_then(|n| best.get(&n[..]).copied());
                let (a_s, ms) = (rustle::bam::record_as(r).map(i64::from), rustle::bam::record_ms(r).map(i64::from));
                let (t, top) = (if by_as { a_s } else { ms }, b.and_then(|b| if by_as { b.0 } else { b.1 }));
                let anchored = |r: &noodles_bam::Record| -> Result<(bool, bool)> {
                    let (bl, jn) = parts(r)?;
                    Ok((bl.iter().map(|x| runs.within(x.0, x.1)).sum::<i64>() >= 50, jn.iter().all(|j| own.contains(j))))
                };
                let drop_it = if own_rule {
                    let tied = ties && b.and_then(|b| b.1).zip(ms).is_some_and(|(top, m)| m >= top - tiegap);
                    match (tied, top.zip(t)) {
                        (false, Some((top, t))) => {
                            let (on, known) = anchored(r)?;
                            (t as f64) < ratio * top as f64 || !on || !known
                        }
                        _ => false,
                    }
                } else if placed {
                    // the good pool (AS >= 0.98 x best) is kept as it is; below it, the score and the place decide
                    match b.and_then(|b| b.0).zip(a_s) {
                        Some((b0, a)) if (a as f64) < 0.98 * b0 as f64 => {
                            let (on, known) = anchored(r)?;
                            !top.zip(t).is_some_and(|(top, t)| t as f64 >= ratio * top as f64) || !on || (need_own && !known)
                        }
                        _ => false,
                    }
                } else if kind == "asintron" {
                    match b.and_then(|b| b.0).zip(a_s) {
                        Some((b0, a)) if (a as f64) < ratio * b0 as f64 => {
                            let introns = parts(r)?.1.len() as f64;
                            !(b.and_then(|b| b.1).zip(ms).is_some_and(|(b1, m)| m as f64 >= b1 as f64 - ai_gap) && a as f64 >= ratio * b0 as f64 - ai_pen * introns)
                        }
                        _ => false,
                    }
                } else {
                    top.zip(t).is_some_and(|(top, t)| if kind == "msgap" { (t as f64) < top as f64 - ratio } else { (t as f64) < ratio * top as f64 })
                };
                if drop_it {
                    return Ok(());
                }
                kept += 1;
                put(r, false)
            })?;
            Ok((seen, kept))
        })?;
        let (seen, kept) = n.iter().fold((0u64, 0u64), |a, x| (a.0 + x.0, a.1 + x.1));
        println!("pool_bam ({rule}): {kept} of {seen} secondary alignments kept ({:.3}) -> {out}", kept as f64 / seen.max(1) as f64);
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn ties_and_anchored_bases_follow_the_scripts() {
            let row = |k: &'static str, ms2: &'static str| vec!["r", "100", "0", k, "c", "100", "100", ms2, "100", "0"];
            assert_eq!(tie_ms(&row("1", "0"), 0).unwrap(), None); // one record: no tie
            assert_eq!([0, 7_999_999, 16_000_000].map(|n| windows("no.bam", "c", n)), [vec![(0, i64::MAX)], vec![(0, i64::MAX)], vec![(0, 8_000_000), (8_000_000, i64::MAX)]]);
            assert_eq!(choose(&[(true, 100, 0), (false, 100, 2)]), 1); // seedrule_bam.py --selftest: clear reads at the other place only
            assert_eq!((choose(&[(true, 100, 1), (false, 100, 1)]), choose(&[(true, 100, 0), (false, 97, 2)])), (0, 0)); // equal: the primary stays; 3 ms behind: 2.5 x e^-3 < 0.5
            assert_eq!(clear_counts(&[vec![(8810, 8910)], vec![(8820, 8920)], vec![(100, 200), (60_000, 60_100)]], &[vec![(1000, 1100)], vec![(8800, 8900)], vec![(150, 160), (300, 400)]]), [0, 2, 1]);
            assert_eq!(tie_ms(&row("2", "100"), 0).unwrap(), Some(100)); // exact tie
            assert_eq!((tie_ms(&row("2", "98"), 0).unwrap(), tie_ms(&row("2", "98"), 2).unwrap()), (None, Some(100))); // within the gap only
            // depth: [10, 30) twice, [20, 50) once -> at least 2 on [10, 30), at least 1 on [10, 50)
            let depth = || {
                let mut d = vec![0i32; 62];
                for (x, y) in [(10, 30), (10, 30), (20, 50)] {
                    d[x] += 1;
                    d[y] -= 1;
                }
                d
            };
            let (two, one) = (Runs::from_depth(&mut depth(), 2), Runs::from_depth(&mut depth(), 1));
            let bl = [(10, 110), (60, 160), (300, 340), (340, 350), (20, 30), (20, 30)];
            let dense = |k| {
                let mut d = vec![0i32; 400];
                bl.iter().for_each(|&(x, y)| {
                    d[x as usize] += 1;
                    d[y as usize] -= 1;
                });
                Runs::from_depth(&mut d, k).0
            };
            assert!((1..=4).all(|k| Runs::from_blocks(bl.iter().copied(), k).0 == dense(k)) && dense(1) == [(10, 160, 0), (300, 350, 150)] && dense(3) == [(20, 30, 0)]);
            assert_eq!((two.within(0, 60), two.within(25, 40), two.within(30, 60)), (20, 5, 0));
            assert_eq!((one.within(0, 60), one.within(5, 15), one.within(45, 55)), (40, 5, 5));
        }
    }
}

/// Two more rules on the final GTF in Rust (user goal 2026-12-11, register 2352): `tools/end_rescue.py` and
/// `tools/echo_filter.py --fragments`. Same bytes out; the scripts stay the reference (and hold the echo mode).
mod final_rules {
    use super::chain_score::{int, is_run, tid};
    use super::seed_pool::scan;
    use anyhow::{anyhow, ensure, Context, Result};
    use rustle::types::IndexMap;
    use rayon::prelude::*;
    use rustle::types::{HashMap, HashSet};
    use std::io::Write;

    type Iv = (i64, i64);
    type Chain = Vec<Iv>;
    const INTO: i64 = 20;
    const WIN: i64 = 10;
    const A_READS: usize = 5;
    const A_TIGHT: f64 = 0.8;
    const B_READS: usize = 8;
    const B_TIGHT: f64 = 0.9;
    const PA_WIN: i64 = 20;
    const PA_MIN: usize = 12;

    /// (0-based start, end, introns as 0-based half-open) of a record
    fn span(r: &noodles_bam::Record) -> Result<Option<(i64, i64, Chain)>> {
        let Some(st) = r.alignment_start() else { return Ok(None) };
        let st = usize::from(st?) as i64 - 1;
        let (ch, p) = rustle::bam::cigar_introns(st, r)?;
        Ok(Some((st, p, ch)))
    }
    use super::pool;

    // ---- end_rescue.py ----
    /// -> (bp the left end lies inside an intron of the strongest container, same for the right end, exons before, after)
    pub fn reach(ch: &[Iv], l: i64, r: i64, containers: &[&(i64, Chain)]) -> Option<(i64, i64, usize, usize)> {
        let k = &containers.iter().filter(|c| c.1 != ch && super::one_read::run(ch, &c.1)).max()?.1;
        let i = k.iter().position(|x| *x == ch[0]).unwrap();
        // register 2276: any intron of the container on that side, not only the nearest
        let inl = k[..i].iter().filter(|x| x.0 < l && l < x.1).map(|x| x.1 - l).max().unwrap_or(0);
        let inr = k[i + ch.len()..].iter().filter(|x| x.0 < r && r < x.1).map(|x| r - x.0).max().unwrap_or(0);
        Some((inl, inr, i, k.len() - i - ch.len()))
    }
    /// ends = (start, end) of the exact primary reads -> the ends to emit
    pub fn decide(rule: &str, ch: &[Iv], ends: &[Iv], containers: &[&(i64, Chain)]) -> Option<Iv> {
        if ends.is_empty() {
            return None;
        }
        let common = |side: fn(&Iv) -> i64| {
            let mut c: IndexMap<i64, usize> = IndexMap::default();
            ends.iter().for_each(|x| *c.entry(side(x)).or_default() += 1);
            let top = *c.values().max().unwrap();
            *c.iter().find(|x| *x.1 == top).unwrap().0 // the first seen of equals, as Counter.most_common(1)
        };
        let (l, r) = (common(|x| x.0), common(|x| x.1));
        let tl = ends.iter().filter(|x| (x.0 - l).abs() <= WIN).count() as f64 / ends.len() as f64;
        let tr = ends.iter().filter(|x| (x.1 - r).abs() <= WIN).count() as f64 / ends.len() as f64;
        if rule == "ret" {
            return (ends.len() >= B_READS && tl.min(tr) >= B_TIGHT).then_some((l, r));
        }
        let (inl, inr, bef, aft) = reach(ch, l, r, containers)?;
        if ends.len() < A_READS {
            return None;
        }
        let tight = (bef == 0 || tl >= A_TIGHT) && (aft == 0 || tr >= A_TIGHT);
        (inl.max(inr) >= INTO && (bef > 0 || aft > 0) && tight).then_some((l, r))
    }
    /// 3' end inside the intron and A-rich genome after it
    fn primed(fa: &rustle::genome::IndexedFasta, c: &str, strand: &str, l: i64, r: i64, inl: i64, inr: i64) -> bool {
        let count = |a: i64, b: i64, base: u8| fa.fetch(c, a, b).unwrap_or_default().iter().filter(|x| x.to_ascii_uppercase() == base).count() >= PA_MIN;
        (strand == "+" && inr >= INTO && count(r, r + PA_WIN, b'A')) || (strand == "-" && inl >= INTO && count((l - 1 - PA_WIN).max(0), l - 1, b'T'))
    }
    /// first `reads "<digits>"` of an attribute string
    fn reads(s: &str) -> Option<i64> {
        s.match_indices("reads \"").find_map(|(i, m)| {
            let t = &s[i + m.len()..];
            let n = t.bytes().take_while(u8::is_ascii_digit).count();
            (n > 0 && t[n..].starts_with('"')).then(|| t[..n].parse().ok()).flatten()
        })
    }
    type Tx = IndexMap<(String, String), Vec<Iv>>;
    /// multi-exon transcripts (contig, id) -> sorted 1-based exons, in file order; reads per transcript
    fn gtf(path: &str) -> Result<(Tx, HashMap<(String, String), i64>)> {
        let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
        let (mut ex, mut rd): (Tx, HashMap<_, _>) = Default::default();
        for l in text.split_inclusive('\n') {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || (f[2] != "exon" && f[2] != "transcript") {
                continue;
            }
            let t = (f[0].to_string(), tid(f[8])?.to_string());
            if f[2] == "exon" {
                ex.entry(t).or_default().push((int(f[3])?, int(f[4])?));
            } else {
                rd.insert(t, reads(f[8]).unwrap_or(0));
            }
        }
        ex.retain(|_, e| e.len() > 1);
        ex.values_mut().for_each(|e| e.sort_unstable());
        Ok((ex, rd))
    }
    use rustle::guide::chain;
    struct Drop {
        ch: Chain,
        rule: String,
        reads: i64,
        strand: String,
        ex: Vec<Iv>,
    }

    pub fn end_rescue(base: &str, reasons: &str, bam: &str, final_gtf: &str, out: &str, threads: usize, fasta: Option<&str>) -> Result<()> {
        let (k, rd) = gtf(base)?;
        let mut kept: HashMap<&str, Vec<(i64, Chain)>> = HashMap::default();
        for (t, e) in &k {
            kept.entry(&t.0).or_default().push((rd.get(t).copied().unwrap_or(0), chain(e)));
        }
        let have: HashSet<(String, Chain)> = gtf(final_gtf)?.0.iter().map(|(t, e)| (t.0.clone(), chain(e))).collect();
        let mut drops: IndexMap<String, Vec<Drop>> = IndexMap::default();
        let mut seen: HashSet<(String, Chain)> = HashSet::default();
        let text = std::fs::read_to_string(reasons).with_context(|| format!("read {reasons}"))?;
        for l in text.split_inclusive('\n').skip(1) {
            let f: Vec<&str> = l.strip_suffix('\n').unwrap_or(l).split('\t').collect();
            ensure!(f.len() > 5, "{reasons}: short line {l}");
            if f[5] != "ism" && f[5] != "ret" {
                continue;
            }
            let ex: Vec<Iv> = f[3].split(',').map(|x| x.split_once('-').ok_or_else(|| anyhow!("{reasons}: exons {x}")).and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect::<Result<_>>()?;
            let key = (f[1].to_string(), chain(&ex));
            if key.1.is_empty() || seen.contains(&key) || have.contains(&key) {
                continue;
            }
            seen.insert(key.clone());
            drops.entry(key.0).or_default().push(Drop { ch: key.1, rule: f[5].to_string(), reads: int(f[4])?, strand: f[2].to_string(), ex });
        }
        let mut jobs: Vec<_> = drops.iter().collect();
        jobs.sort_by_key(|x| std::cmp::Reverse(x.1.len()));
        let none = Vec::new();
        let fa = fasta.map(|p| rustle::genome::IndexedFasta::open(p).with_context(|| format!("open {p} (+ .fai)"))).transpose()?;
        let work = |c: &String, drops: &Vec<Drop>| -> Result<Vec<(Vec<Iv>, usize)>> {
            // speed 2026-12-18: the contig in windows of record starts, read in parallel (chr1 alone set the step's wall);
            // each window's ends are kept in read order and appended window by window: the lists of one pass over the contig
            let mut idx: HashMap<&Chain, usize> = HashMap::default();
            for d in drops {
                let n = idx.len();
                idx.entry(&d.ch).or_insert(n);
            }
            let header = rustle::bam::shared_header(bam).with_context(|| format!("open {bam}"))?;
            let Some(len) = header.reference_sequences().get(c.as_bytes()).map(|s| usize::from(s.length())) else { anyhow::bail!("contig {c} is not in {bam}") };
            let parts: Vec<Vec<(usize, Iv)>> = super::seed_pool::windows(bam, c, len)
                .into_par_iter()
                .map(|w| {
                    let mut hit = Vec::new();
                    super::seed_pool::scan_span(bam, c, w, |r| {
                        let fl = r.flags();
                        if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() {
                            return Ok(());
                        }
                        if let Some((st, en, ch)) = span(r)? {
                            let ch: Chain = ch.iter().map(|i| (i.0, i.1 + 1)).collect(); // GTF convention: (exon end, next exon start)
                            if let Some(&i) = idx.get(&ch) {
                                hit.push((i, (st + 1, en)));
                            }
                        }
                        Ok(())
                    })?;
                    Ok(hit)
                })
                .collect::<Result<_>>()?;
            let mut lists = vec![Vec::new(); idx.len()];
            for (i, iv) in parts.into_iter().flatten() {
                lists[i].push(iv);
            }
            let ends: HashMap<&Chain, Vec<Iv>> = idx.iter().map(|(k, &i)| (*k, std::mem::take(&mut lists[i]))).collect();
            let kc = kept.get(c.as_str()).unwrap_or(&none);
            let mut by0: HashMap<Iv, Vec<&(i64, Chain)>> = HashMap::default();
            for x in kc {
                x.1.iter().for_each(|j| by0.entry(*j).or_default().push(x));
            }
            let mut o = Vec::new();
            for (di, d) in drops.iter().enumerate() {
                let cont = by0.get(&d.ch[0]).map_or(&[][..], |v| v);
                let Some(se) = decide(&d.rule, &d.ch, &ends[&d.ch], cont) else { continue };
                if let (Some(fa), "ism") = (&fa, d.rule.as_str()) {
                    let q = reach(&d.ch, se.0, se.1, cont).unwrap();
                    if primed(fa, c, &d.strand, se.0, se.1, q.0, q.1) {
                        continue;
                    }
                }
                let n = d.ex.len();
                if se.0 <= d.ex[0].1 && d.ex[n - 1].0 <= se.1 {
                    let mut ex = d.ex.clone();
                    (ex[0].0, ex[n - 1].1) = (se.0, se.1);
                    o.push((ex, di));
                }
            }
            Ok(o)
        };
        let rows: Result<Vec<_>> = pool(threads)?.install(|| jobs.par_iter().map(|(c, d)| work(c, d)).collect());
        let (mut ism, mut ret) = (0, 0);
        let tmp = format!("{out}.tmp");
        let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("write {tmp}"))?);
        for ((c, dr), (ex, di)) in jobs.iter().zip(rows?).flat_map(|(j, r)| r.into_iter().map(move |x| (*j, x))) {
            let d = &dr[di];
            if d.rule == "ism" { ism += 1 } else { ret += 1 }
            let t = format!("ER_{c}_{}_{}", ex[0].0, ism + ret);
            let at = format!("gene_id \"{t}\"; transcript_id \"{t}\"; reads \"{}\"; rescued \"ends_{}\";", d.reads, d.rule);
            writeln!(w, "{c}\tRustle\ttranscript\t{}\t{}\t.\t{}\t.\t{at}", ex[0].0, ex[ex.len() - 1].1, d.strand)?;
            for (x, y) in &ex {
                writeln!(w, "{c}\tRustle\texon\t{x}\t{y}\t.\t{}\t.\t{at}", d.strand)?;
            }
        }
        w.flush()?;
        std::fs::rename(&tmp, out)?;
        println!("{ism} sub-chain and {ret} retained-intron drops kept by their read ends");
        Ok(())
    }

    // ---- echo_filter.py --fragments ----
    type Key = (String, Chain);
    /// t: id -> (contig, chain); pc: preferring primaries with exactly this chain; tied: tied reads of the chain
    /// -> id -> (container, tied reads): a chain that is a contiguous part of a longer one that >= minpref primaries prefer
    pub fn fragments(t: &IndexMap<String, Key>, pc: &HashMap<Key, u64>, tied: &HashMap<Key, usize>, minpref: u64) -> IndexMap<String, (String, usize)> {
        let mut has: HashMap<(&str, Iv), Vec<&str>> = HashMap::default();
        for (id, k) in t {
            if pc.get(k).copied().unwrap_or(0) >= minpref {
                k.1.iter().for_each(|i| has.entry((&k.0, *i)).or_default().push(id));
            }
        }
        let mut out = IndexMap::default();
        for (id, k) in t {
            let n = tied.get(k).copied().unwrap_or(0);
            if k.1.is_empty() || pc.get(k).copied().unwrap_or(0) > 0 || n == 0 {
                continue;
            }
            for u in has.get(&(k.0.as_str(), k.1[0])).map_or(&[][..], |v| v) {
                let cu = &t[*u].1;
                if cu.len() > k.1.len() && is_run(&k.1, cu, cu.iter().position(|i| *i == k.1[0]).unwrap()) {
                    out.insert(id.clone(), (u.to_string(), n));
                    break;
                }
            }
        }
        out
    }

    /// t: id -> (contig, chain, start, end); pref: preferring primaries of the chain's gene; tied: names of the chain's tied reads
    /// -> id -> (partner, shared tied reads, tied reads): no read prefers its gene and at least `share` of its tied reads are
    /// tied reads of ONE transcript at another place whose gene at least `minpref` reads prefer.
    /// Equal partners: the first in file order (the script takes Python's set order there, which changes between runs).
    pub fn echoes(t: &IndexMap<String, (Key, i64, i64)>, pref: &HashMap<Key, u64>, tied: &HashMap<Key, HashSet<Vec<u8>>>, minpref: u64, share: f64) -> IndexMap<String, (String, usize, usize)> {
        let mut strong: HashMap<&[u8], Vec<usize>> = HashMap::default();
        for (x, (k, _, _)) in t.values().enumerate() {
            if !k.1.is_empty() && pref.get(k).copied().unwrap_or(0) >= minpref {
                tied.get(k).into_iter().flatten().for_each(|n| strong.entry(n).or_default().push(x));
            }
        }
        let mut out = IndexMap::default();
        for (id, (k, a, b)) in t {
            let Some(names) = tied.get(k).filter(|n| !n.is_empty() && !k.1.is_empty() && pref.get(k).copied().unwrap_or(0) == 0) else { continue };
            let mut cnt: std::collections::BTreeMap<usize, usize> = Default::default();
            for u in names.iter().flat_map(|n| strong.get(&n[..]).into_iter().flatten()) {
                let (ku, ua, ub) = &t[*u];
                if ku.0 != k.0 || ub <= a || b <= ua {
                    *cnt.entry(*u).or_default() += 1;
                }
            }
            let Some(top) = cnt.values().max().copied() else { continue };
            if top as f64 >= share * names.len() as f64 {
                let u = cnt.iter().find(|x| *x.1 == top).unwrap().0;
                out.insert(id.clone(), (t.get_index(*u).unwrap().0.clone(), top, names.len()));
            }
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    pub fn echo_filter(gtf: &str, bam: &str, tab: &str, out: &str, gap: i64, minpref: u64, share: f64, threads: usize, frag: bool) -> Result<()> {
        let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
        let mut ex: IndexMap<&str, (Vec<Iv>, &str, &str)> = IndexMap::default();
        for l in text.split_inclusive('\n') {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() > 8 && f[2] == "exon" {
                let g = rustle::whole_attr(f[8], "gene_id").ok_or_else(|| anyhow!("no gene_id: {l}"))?;
                let e = ex.entry(tid(f[8])?).or_insert((Vec::new(), "", ""));
                e.0.push((int(f[3])? - 1, int(f[4])?));
                (e.1, e.2) = (f[0], g);
            }
        }
        let mut gene_of: Vec<&str> = Vec::new();
        let t: IndexMap<String, (Key, i64, i64)> = ex
            .into_iter()
            .map(|(id, (mut e, c, g))| {
                e.sort_unstable();
                gene_of.push(g);
                (id.to_string(), ((c.to_string(), chain(&e)), e[0].0, e.iter().map(|x| x.1).max().unwrap()))
            })
            .collect();
        let mut want: HashMap<&str, HashSet<&Chain>> = HashMap::default();
        let mut imap: HashMap<&str, HashMap<Iv, Vec<&str>>> = HashMap::default(); // intron -> the genes that have it
        for ((k, _, _), g) in t.values().zip(&gene_of).filter(|x| !x.0 .0 .1.is_empty()) {
            want.entry(&k.0).or_default().insert(&k.1);
            for i in &k.1 {
                let v = imap.entry(&k.0).or_default().entry(*i).or_default();
                if !v.contains(g) {
                    v.push(g);
                }
            }
        }
        // read -> (best ms, second ms when the read has another place)
        let mut best: HashMap<&[u8], (i64, Option<i64>)> = HashMap::default();
        let table = std::fs::read_to_string(tab).with_context(|| format!("read {tab}"))?;
        for l in table.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.splitn(10, '\t').collect();
            ensure!(f.len() > 7, "{tab}: short line {l}");
            let digits = |x: &str| !x.trim_start_matches('-').is_empty() && x.trim_start_matches('-').bytes().all(|c| c.is_ascii_digit());
            best.insert(f[0].as_bytes(), (int(f[6])?, if f[3] != "1" && digits(f[7]) { Some(int(f[7])?) } else { None }));
        }
        let header = rustle::bam::shared_header(bam).with_context(|| format!("open {bam}"))?;
        let contigs: Vec<String> = header.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).to_string()).filter(|c| imap.contains_key(c.as_str())).collect();
        type Part<'a> = (HashMap<Chain, u64>, HashMap<Chain, HashSet<Vec<u8>>>, HashMap<&'a str, u64>);
        let work = |c: &String| -> Result<Part> {
            let (w, im) = (&want[c.as_str()], &imap[c.as_str()]);
            let (mut pc, mut tied, mut gp): Part = Default::default();
            scan(bam, c, |r| {
                let fl = r.flags();
                let (Some(ms), false) = (rustle::bam::record_ms(r), fl.is_unmapped() || fl.is_supplementary()) else { return Ok(()) };
                let Some((_, _, ch)) = span(r)? else { return Ok(()) };
                let name = r.name().map(|n| n.to_vec()).unwrap_or_default();
                match best.get(&name[..]) {
                    Some((b, Some(s))) if *s >= b - gap => {
                        if w.contains(&ch) && ms as i64 >= b - gap {
                            tied.entry(ch).or_default().insert(name);
                        }
                    }
                    _ if !fl.is_secondary() => {
                        let genes: HashSet<&str> = ch.iter().flat_map(|i| im.get(i).into_iter().flatten().copied()).collect();
                        genes.into_iter().for_each(|g| *gp.entry(g).or_default() += 1);
                        if w.contains(&ch) {
                            *pc.entry(ch).or_default() += 1;
                        }
                    }
                    _ => {}
                }
                Ok(())
            })?;
            Ok((pc, tied, gp))
        };
        let parts: Result<Vec<Part>> = pool(threads)?.install(|| contigs.par_iter().map(work).collect());
        let (mut pc, mut tied, mut gp): (HashMap<Key, u64>, HashMap<Key, HashSet<Vec<u8>>>, HashMap<&str, u64>) = Default::default();
        for (c, (p, td, g)) in contigs.iter().zip(parts?) {
            pc.extend(p.into_iter().map(|(k, v)| ((c.clone(), k), v)));
            tied.extend(td.into_iter().map(|(k, v)| ((c.clone(), k), v)));
            g.into_iter().for_each(|(g, n)| *gp.entry(g).or_default() += n);
        }
        // tsv rows: (transcript, partner, shared tied reads, tied reads, the partner's preferring reads)
        let rows: Vec<(String, String, usize, usize, u64)> = if frag {
            let keys: IndexMap<String, Key> = t.iter().map(|(id, x)| (id.clone(), x.0.clone())).collect();
            let n: HashMap<Key, usize> = tied.iter().map(|(k, v)| (k.clone(), v.len())).collect();
            fragments(&keys, &pc, &n, minpref).into_iter().map(|(id, (u, n))| (id, u.clone(), n, n, pc.get(&keys[&u]).copied().unwrap_or(0))).collect()
        } else {
            let mut pref: HashMap<Key, u64> = HashMap::default();
            for ((k, _, _), g) in t.values().zip(&gene_of) {
                let e = pref.entry(k.clone()).or_default();
                *e = (*e).max(gp.get(g).copied().unwrap_or(0));
            }
            echoes(&t, &pref, &tied, minpref, share).into_iter().map(|(id, (u, k, n))| (id, u.clone(), k, n, pref.get(&t[&u].0).copied().unwrap_or(0))).collect()
        };
        let e: HashSet<&str> = rows.iter().map(|r| r.0.as_str()).collect();
        let tmp = format!("{out}.tmp");
        let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("write {tmp}"))?);
        for l in text.split_inclusive('\n') {
            if !rustle::whole_attr(l, "transcript_id").is_some_and(|x| e.contains(x)) {
                w.write_all(l.as_bytes())?;
            }
        }
        w.flush()?;
        std::fs::rename(&tmp, out)?;
        let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{out}.echo.tsv"))?);
        writeln!(w, "transcript\tpartner\tshared_tied_reads\ttied_reads\tpartner_preferring_reads")?;
        let mut sorted: Vec<_> = rows.iter().collect();
        sorted.sort();
        for (id, u, k, n, p) in sorted {
            writeln!(w, "{id}\t{u}\t{k}\t{n}\t{p}")?;
        }
        w.flush()?;
        println!("echo_filter (gap {gap}, min {minpref}, share {}): {} of {} transcripts are {} -> {out}", super::chain_score::pyfloat(share), rows.len(), t.len(), if frag { "tied fragments" } else { "echoes" });
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn decide_reach_and_fragments_follow_the_scripts() {
            // end_rescue.py --selftest
            let big = (50i64, vec![(100, 200), (300, 400), (500, 600)]);
            let (sub, c) = (vec![(300, 400), (500, 600)], vec![&big]);
            assert_eq!(decide("ism", &sub, &[(150, 900); 5], &c), Some((150, 900))); // 50 bp inside the container's first intron, tight
            assert_eq!(decide("ism", &sub, &[(195, 900); 5], &c), None); // 5 bp inside: could be a truncation
            assert_eq!(decide("ism", &sub, &[(250, 900); 5], &c), None); // starts in the container's exon
            assert_eq!(decide("ism", &sub, &[(150, 900); 4], &c), None); // four reads
            assert_eq!(decide("ism", &sub, &[(150, 900), (150, 900), (150, 900), (120, 900), (110, 900)], &c), None); // ragged
            assert_eq!((decide("ret", &sub, &[(10, 900); 8], &[]), decide("ret", &sub, &[(10, 900); 7], &[])), (Some((10, 900)), None));
            assert_eq!(reach(&sub, 150, 900, &c), Some((50, 0, 1, 0)));
            assert_eq!(reach(&[(100, 200)], 50, 560, &c), Some((0, 60, 0, 2))); // end inside the second next intron
            assert_eq!((reads("gene_id \"g\"; reads \"x\"; reads \"12\";"), reads("gene_id \"g\";")), (Some(12), None));
            // echo_filter.py --selftest, the fragments part
            let k = |v: &[Iv]| ("c".to_string(), v.to_vec());
            let t: IndexMap<String, Key> = [("a", k(&[(10, 20)])), ("b", k(&[(110, 120)])), ("s", k(&[])), ("f", k(&[(10, 20), (40, 50)])), ("h", k(&[(40, 50)]))].into_iter().map(|(i, x)| (i.to_string(), x)).collect();
            let tied: HashMap<Key, usize> = [(k(&[(40, 50)]), 1), (k(&[(10, 20)]), 1)].into_iter().collect();
            let e = fragments(&t, &[(k(&[(10, 20), (40, 50)]), 2)].into_iter().collect(), &tied, 2);
            assert_eq!(e.iter().map(|(a, b)| (a.as_str(), b.0.as_str(), b.1)).collect::<Vec<_>>(), [("a", "f", 1), ("h", "f", 1)]);
            assert!(fragments(&t, &[(k(&[(10, 20), (40, 50)]), 2), (k(&[(40, 50)]), 1)].into_iter().collect(), &[(k(&[(40, 50)]), 1)].into_iter().collect(), 2).is_empty());
            let te: IndexMap<String, (Key, i64, i64)> = [("a", k(&[(10, 20)]), 0, 30), ("b", k(&[(110, 120)]), 100, 130), ("d", k(&[(210, 220)]), 200, 230), ("o", k(&[(12, 20)]), 0, 30), ("s", k(&[]), 300, 400)]
                .into_iter()
                .map(|(i, x, a, b)| (i.to_string(), (x, a, b)))
                .collect();
            let names = |v: &[&str]| v.iter().map(|n| n.as_bytes().to_vec()).collect::<HashSet<_>>();
            let tied: HashMap<Key, HashSet<Vec<u8>>> = [(k(&[(10, 20)]), names(&["r1", "r2", "r3"])), (k(&[(110, 120)]), names(&["r1", "r2", "x"])), (k(&[(210, 220)]), names(&["r1", "r2"])), (k(&[(12, 20)]), names(&["r1", "r2"]))].into_iter().collect();
            let pref: HashMap<Key, u64> = [(k(&[(10, 20)]), 2), (k(&[(210, 220)]), 1)].into_iter().collect();
            let e = echoes(&te, &pref, &tied, 2, 0.5); // d has its own preferring read; o overlaps a
            assert_eq!(e.iter().map(|(a, b)| (a.as_str(), b.0.as_str(), b.1, b.2)).collect::<Vec<_>>(), [("b", "a", 2, 3)]);
            assert!(echoes(&te, &[(k(&[(10, 20)]), 1)].into_iter().collect(), &tied, 2, 0.5).is_empty() && echoes(&te, &pref, &tied, 2, 0.9).is_empty());
        }
    }
}

/// The one-read list in Rust (user goal 2026-12-11, register 2353): `tools/one_read_loci.py` (both modes),
/// `tools/oneread.py`, the ranking of the one-read chains and `tools/ranked_list.py`. Scripts that are
/// still files are libraries of others.
mod check_reads {
    use anyhow::{Context, Result};
    use noodles_sam::alignment::record::cigar::op::Kind;

    #[derive(Default, Debug, PartialEq)]
    pub struct Flags {
        pub tail: bool,
        pub polyt: bool,
        pub spliced: bool,
        pub anti: bool,
        pub clip_tail: bool,
        pub ts_minus: bool,
        pub unspliced_no_ts: bool,
    }
    use rustle::seq_utils::revcomp_keep_case as rc; // BAM SEQ and the upper-cased motifs
    fn has(s: &[u8], c: u8) -> bool {
        s.windows(12).any(|w| w.iter().all(|x| *x == c))
    }
    /// seq: SEQ field; motifs: intron first 2 + last 2 genome bases, + strand; clip: soft-clipped bases at the left and right
    /// end of SEQ. The flags of one primary read.
    pub fn read_flags(reverse: bool, seq: &[u8], motifs: &[Vec<u8>], ts: Option<char>, clip: (usize, usize)) -> Flags {
        let own = if reverse { rc(seq) } else { seq.to_vec() }; // the read as sequenced
        let m: Vec<Vec<u8>> = motifs.iter().map(|m| if reverse { rc(m) } else { m.clone() }).collect();
        let count = |set: [&[u8]; 3]| m.iter().filter(|x| set.contains(&&x[..])).count();
        let (s, a) = (count([b"GTAG", b"GCAG", b"ATAC"]), count([b"CTAC", b"CTGC", b"GTAT"]));
        let (c5, c3) = if reverse { (clip.1, clip.0) } else { clip }; // a tail behind a primer sits in the soft clip (row 1973)
        let n = own.len();
        Flags {
            tail: own[n.saturating_sub(20)..].iter().filter(|c| **c == b'A').count() >= 16,
            polyt: has(&own[..n.min(30)], b'T'),
            spliced: !m.is_empty(),
            anti: ((a > s) != (ts == Some('-'))) && a != s,
            clip_tail: has(&own[n.saturating_sub(c3)..], b'A') || has(&own[..n.min(c5)], b'T'),
            ts_minus: ts == Some('-'),
            unspliced_no_ts: m.is_empty() && ts.is_none(),
        }
    }
    /// t: flag counts over n reads, in the order of `Flags`
    pub fn warnings(t: &[u64; 7], n: u64) -> Vec<String> {
        let [tail, polyt, spliced, anti, clip_tail, ts_minus, unspliced_no_ts] = *t;
        let sp = spliced.max(1);
        let f = |k: u64, d: u64| format!("{k} of {d} ({:.1}%)", k as f64 / d as f64 * 100.0);
        let mut w = Vec::new();
        if tail as f64 >= 0.01 * n as f64 {
            w.push(format!("{} reads end in a polyA run: tails look untrimmed (run isoseq refine / a polyA trimmer before aligning)", f(tail, n)));
        }
        if clip_tail as f64 >= 0.01 * n as f64 {
            w.push(format!("{} reads have a polyA (or leading polyT) run in a soft-clipped end: tails and primers look untrimmed (run isoseq refine, pychopper or a primer / polyA trimmer before aligning)", f(clip_tail, n)));
        }
        if polyt as f64 >= 0.01 * n as f64 {
            w.push(format!("{} reads start with a polyT run: reads look unoriented (reversed molecules keep their tail at the 5' end)", f(polyt, n)));
        }
        if anti as f64 >= 0.02 * sp as f64 {
            w.push(format!("{} spliced reads have mostly antisense introns that no ts tag corrects: reads look unoriented but were aligned as oriented (minimap2 -uf); those reads are on the wrong strand (align without -uf, or orient the reads first)", f(anti, sp)));
        }
        if ts_minus as f64 >= 0.02 * sp as f64 {
            w.push(format!("{} spliced reads carry ts:A:-: reads are not in transcript orientation; the {unspliced_no_ts} unspliced reads have no strand evidence and are taken at read orientation (orient the reads before aligning to place those)", f(ts_minus, sp)));
        }
        w
    }
    pub fn run(bam: &str, fasta: &str, limit: usize) -> Result<()> {
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let mut r = rustle::bam::open_bam(bam, 2).with_context(|| format!("open {bam}"))?;
        let header = r.read_header()?;
        let names: Vec<String> = header.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).to_string()).collect();
        let (mut t, mut n, mut rec) = ([0u64; 7], 0u64, noodles_bam::Record::default());
        while (n as usize) < limit && r.read_record(&mut rec)? > 0 {
            let fl = rec.flags();
            let seq: Vec<u8> = rec.sequence().iter().collect();
            let (Some(id), Some(st)) = (rec.reference_sequence_id().transpose()?, rec.alignment_start().transpose()?) else { continue };
            if fl.is_secondary() || fl.is_supplementary() || fl.is_unmapped() || seq.is_empty() {
                continue;
            }
            let ops = rec.cigar().iter().collect::<std::io::Result<Vec<_>>>()?;
            let soft = |o: Option<&noodles_sam::alignment::record::cigar::Op>| o.filter(|o| o.kind() == Kind::SoftClip).map_or(0, |o| o.len());
            let (mut pos, mut motifs) = (usize::from(st) as i64 - 1, Vec::new());
            for op in &ops {
                let ln = op.len() as i64;
                if op.kind() == Kind::Skip {
                    let mut m = [fa.fetch(&names[id], pos, pos + 2).unwrap_or_default(), fa.fetch(&names[id], pos + ln - 2, pos + ln).unwrap_or_default()].concat();
                    m.make_ascii_uppercase();
                    motifs.push(m);
                }
                if matches!(op.kind(), Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
                    pos += ln;
                }
            }
            let f = read_flags(fl.is_reverse_complemented(), &seq, &motifs, rustle::bam::record_ts(&rec), (soft(ops.first()), soft(ops.last())));
            for (c, v) in t.iter_mut().zip([f.tail, f.polyt, f.spliced, f.anti, f.clip_tail, f.ts_minus, f.unspliced_no_ts]) {
                *c += v as u64;
            }
            n += 1;
        }
        let w = if n > 0 { warnings(&t, n) } else { Vec::new() };
        w.iter().for_each(|x| eprintln!("[check_reads] WARNING: {x}"));
        eprintln!("[check_reads] {n} primary reads: polyA tail {}, tail in a soft clip {}, leading polyT {}, spliced {}, antisense-majority {}, ts:- {}; {} warning(s)", t[0], t[4], t[1], t[2], t[3], t[5], w.len());
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn flags_and_warnings_follow_the_script() {
            // check_reads.py --selftest
            let m = |v: &[&str]| v.iter().map(|x| x.as_bytes().to_vec()).collect::<Vec<_>>();
            let s = |a: &[(u8, usize)]| a.iter().flat_map(|(c, n)| std::iter::repeat(*c).take(*n)).collect::<Vec<u8>>();
            assert!(read_flags(false, &s(&[(b'C', 40), (b'A', 20)]), &m(&["GTAG"]), Some('+'), (0, 0)).tail && !read_flags(false, &s(&[(b'C', 60)]), &[], None, (0, 0)).tail);
            let r = read_flags(true, &s(&[(b'C', 40), (b'A', 20)]), &m(&["CTAC", "CTAC"]), Some('+'), (0, 0)); // reverse alignment: own start is polyT, introns sense
            assert!(r.polyt && !r.anti && !r.tail);
            let tc = s(&[(b'T', 20), (b'C', 40)]);
            assert!(read_flags(false, &tc, &m(&["CTAC"]), Some('+'), (0, 0)).anti && read_flags(false, &s(&[(b'C', 60)]), &[], None, (0, 0)).unspliced_no_ts);
            assert!(!read_flags(false, &tc, &m(&["CTAC"]), Some('-'), (0, 0)).anti); // unoriented, aligned without -uf: ts corrects the strand
            let x = [s(&[(b'C', 60), (b'A', 30)]), b"ACGTACGTACGTACGTACGTACGTA".to_vec()].concat();
            assert!(read_flags(false, &x, &[], None, (0, 55)).clip_tail && !read_flags(false, &x, &[], None, (0, 0)).tail); // tail behind a primer
            assert!(read_flags(true, &x, &[], None, (0, 55)).clip_tail && !read_flags(false, &x, &[], None, (0, 20)).clip_tail);
            assert!(read_flags(true, &s(&[(b'G', 25), (b'T', 30), (b'C', 60)]), &[], None, (55, 0)).clip_tail);
            let w = warnings(&[5, 0, 900, 30, 0, 0, 0], 1000);
            assert!(w.len() == 1 && w[0].starts_with("30 of 900 (3.3%) spliced reads have mostly antisense"));
            assert!(warnings(&[1, 1, 900, 1, 0, 0, 0], 1000).is_empty());
        }
    }
}

/// Long reads only (user 2026-12-19, before publishing): Rustle's rules are built for whole-molecule reads, and its copy,
/// family and haplotype steps read minimap2's secondary alignments, ms scores and =/X CIGARs. Short reads are refused at
/// the start of a run; a BAM made without the multimappers gets a warning and the driver offers stage `map` to realign.
mod check_bam {
    use anyhow::{Context, Result};
    use noodles_sam::alignment::record::cigar::op::Kind;
    use noodles_sam::header::record::value::map::program::tag as pg;

    /// The longest 5 % of short-read libraries stay under this (Illumina <= 300 bp, Ion Torrent ~600); the shortest long-read
    /// library on Fritz (ONT cDNA after pychopper, r1977 P1) has 1,681 bp there, PacBio FLNC 3.5-4.8 kb.
    pub const P95_MIN: usize = 700;
    /// Rustle's own `map` setting.
    pub const N_MIN: u32 = 50;

    #[derive(Default, Debug, Clone)]
    pub struct Seen {
        pub lens: Vec<usize>, // primary records with a sequence
        pub paired: u64,
        pub secondary: u64,
        pub records: u64,
        pub eqx: bool,
        pub ms: bool,
    }
    /// minimap2's command line -> (-N, --secondary=no, read type its preset points to)
    pub fn mm2_opts(cl: &str) -> (u32, bool, &'static str) {
        let t: Vec<&str> = cl.split_whitespace().collect();
        let mut n = 5; // minimap2's default
        for (i, x) in t.iter().enumerate() {
            let v = if *x == "-N" { t.get(i + 1).copied() } else { x.strip_prefix("-N") };
            if let Some(v) = v.and_then(|v| v.parse().ok()) {
                n = v;
            }
        }
        let has = |w: &str| t.iter().any(|x| x.contains(w));
        let uf = t.iter().any(|x| x.starts_with('-') && !x.starts_with("--") && x.contains("uf"));
        let kind = if has("splice:hq") { if uf { "flnc" } else { "ccs" } } else if has("splice") { if has("-k14") { "ont-drna" } else { "ont-cdna" } } else { "" };
        (n, t.contains(&"--secondary=no"), kind)
    }
    /// (short reads?, multimapper warnings). mm2 = minimap2's (-N, --secondary=no) when its @PG line is there.
    pub fn verdict(s: &Seen, mm2: Option<(u32, bool)>) -> (Option<String>, Vec<String>) {
        let n = s.lens.len();
        let mut l = s.lens.clone();
        l.sort_unstable();
        let p95 = if n > 0 { l[(n * 95 / 100).min(n - 1)] } else { 0 };
        let short = (n >= 50 && (p95 < P95_MIN || 2 * s.paired > n as u64)).then(|| {
            format!("these look like short reads (of the first {n} reads, 95 % are at most {p95} bp and {} are paired): Rustle assembles long reads only (PacBio Iso-Seq / Kinnex, ONT cDNA or direct RNA); for short reads use a short-read assembler such as StringTie", s.paired)
        });
        let mut w = Vec::new();
        if mm2.is_none() && !s.ms {
            w.push("the BAM was not made by minimap2 (no minimap2 @PG line, no ms tags): Rustle's copy and family steps read minimap2's secondary alignments and ms / AS scores".to_string());
        }
        // No secondary record is no fault when minimap2 was asked for them: at -p 0.8 a small BAM can hold none.
        if s.records >= 50 && (mm2.is_some_and(|m| m.1) || (s.secondary == 0 && !mm2.is_some_and(|m| m.0 >= N_MIN))) {
            w.push(format!("no secondary alignments in the first {} records: reads that fit several gene copies are seen at one copy only, so copies and families are missed (minimap2 -N {N_MIN} -p 0.8 --secondary=yes keeps them)", s.records));
        } else if let Some((k, _)) = mm2.filter(|m| m.0 < N_MIN) {
            w.push(format!("minimap2 kept at most {k} secondary alignments per read (-N {k}): reads of large gene families lose places (Rustle maps with -N {N_MIN} -p 0.8)"));
        }
        if s.records >= 50 && !s.eqx {
            w.push("no =/X CIGAR operations (minimap2 --eqx): the copy-difference (PSV) and haplotype steps of `all` need them".to_string());
        }
        (short, w)
    }
    pub fn run(bam: &str, limit: usize) -> Result<()> {
        let mut r = rustle::bam::open_bam(bam, 2).with_context(|| format!("open {bam}"))?;
        let header = r.read_header()?;
        // the last minimap2 @PG line: the run that made these alignments
        let cl = header.programs().as_ref().values().filter(|m| m.other_fields().get(&pg::NAME).is_some_and(|v| v.as_slice() == b"minimap2"))
            .filter_map(|m| m.other_fields().get(&pg::COMMAND_LINE).map(|v| v.to_string())).next_back();
        let mm = cl.as_deref().map(mm2_opts);
        let (mut s, mut rec) = (Seen::default(), noodles_bam::Record::default());
        while (s.records as usize) < limit && r.read_record(&mut rec)? > 0 {
            s.records += 1;
            let fl = rec.flags();
            if fl.is_secondary() {
                s.secondary += 1;
            }
            if !s.eqx {
                s.eqx = rec.cigar().iter().any(|o| o.is_ok_and(|o| matches!(o.kind(), Kind::SequenceMatch | Kind::SequenceMismatch)));
            }
            if fl.is_secondary() || fl.is_supplementary() || rec.sequence().is_empty() {
                continue;
            }
            s.lens.push(rec.sequence().len());
            s.paired += fl.is_segmented() as u64;
            s.ms |= rustle::bam::record_ms(&rec).is_some();
        }
        let (short, w) = verdict(&s, mm.map(|m| (m.0, m.1)));
        println!("{}", mm.map_or("", |m| m.2));
        if let Some(e) = short {
            eprintln!("[check_bam] ERROR: {e}");
            std::process::exit(3);
        }
        w.iter().for_each(|x| eprintln!("[check_bam] WARNING: {x}"));
        if !w.is_empty() {
            std::process::exit(4);
        }
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn long_short_and_multimappers() {
            assert_eq!(mm2_opts("minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes g.fa -"), (50, false, "flnc"));
            assert_eq!(mm2_opts("minimap2 -a -x splice -uf -k14 g.fa r.fq"), (5, false, "ont-drna"));
            assert_eq!(mm2_opts("minimap2 -ax splice:hq -N10 --secondary=no g.fa r.fq"), (10, true, "ccs"));
            assert_eq!(mm2_opts("minimap2 -a -x splice g.fa r.fq").2, "ont-cdna");
            let good = Seen { lens: (0..1000).map(|i| 200 + i * 3).collect(), secondary: 500, records: 1500, eqx: true, ms: true, ..Default::default() };
            assert_eq!(verdict(&good, Some((50, false))), (None, vec![])); // pychopper-like: median ~1.7 kb, many short
            let ill = Seen { lens: vec![150; 1000], paired: 1000, records: 1000, ..Default::default() };
            assert!(verdict(&ill, None).0.is_some());
            let ion = Seen { lens: (0..1000).map(|i| 100 + i % 500).collect(), records: 1000, ..Default::default() };
            assert!(verdict(&ion, None).0.is_some());
            assert!(verdict(&Seen { lens: vec![150; 10], records: 10, ..Default::default() }, None).0.is_none()); // too few to judge
            assert_eq!(verdict(&Seen { secondary: 0, ..good.clone() }, Some((50, false))), (None, vec![])); // asked for, none found
            assert_eq!(verdict(&Seen { secondary: 0, ..good.clone() }, None).1.len(), 1); // header lost: still a warning
            let w = verdict(&Seen { records: 1500, ..good }, Some((5, false))).1;
            assert!(w.len() == 1 && w[0].contains("-N 5"));
            let bare = Seen { lens: vec![2000; 1000], records: 1000, ..Default::default() }; // minimap2 defaults, no --eqx, PG lost
            assert_eq!(verdict(&bare, None).1.len(), 3);
        }
    }
}

pub mod one_read {
    use super::chain_score as cs;
    use super::seed_pool::scan;
    use super::chain_score::{int, is_run};
    use anyhow::{anyhow, bail, ensure, Context, Result};
    use rustle::types::IndexMap;
    use rayon::prelude::*;
    use rustle::types::{HashMap, HashSet};
    use std::io::Write;

    type Iv = (i64, i64);
    type Chain = Vec<Iv>;
    const MIN_ORF: usize = 900;
    const MIN_SHARE: f64 = 0.05;
    const MS_BAND: i64 = 10;

    pub(super) struct Tx<'a> {
        pub(super) chrom: &'a str,
        strand: &'a str,
        pub(super) ex: Vec<Iv>,
        pub(super) lines: Vec<&'a str>,
    }
    /// `oneread.models`: id -> transcript, in file order; exons 0-based half-open, sorted
    pub(super) fn models(text: &str) -> Result<IndexMap<&str, Tx<'_>>> {
        let mut t: IndexMap<&str, Tx> = IndexMap::default();
        for l in text.split_inclusive('\n') {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || (f[2] != "transcript" && f[2] != "exon") {
                continue;
            }
            let i = f[8].find("transcript_id \"").ok_or_else(|| anyhow!("no transcript_id: {l}"))? + 15;
            let n = f[8][i..].find('"').ok_or_else(|| anyhow!("no transcript_id: {l}"))?;
            let x = t.entry(&f[8][i..i + n]).or_insert(Tx { chrom: f[0], strand: f[6], ex: Vec::new(), lines: Vec::new() });
            x.lines.push(l);
            if f[2] == "exon" {
                x.ex.push((int(f[3])? - 1, int(f[4])?));
            }
        }
        t.values_mut().for_each(|x| x.ex.sort_unstable());
        Ok(t)
    }
    fn read(path: &str) -> Result<String> {
        std::fs::read_to_string(path).with_context(|| format!("read {path}"))
    }
    use rustle::guide::chain;
    /// a is a contiguous part of b
    pub(super) fn run(a: &[Iv], b: &[Iv]) -> bool {
        a.len() <= b.len() && b.iter().position(|x| *x == a[0]).is_some_and(|k| is_run(a, b, k))
    }
    fn stranded(s: &str) -> bool {
        matches!(s, "" | "+" | "-" | "+-") // the scripts' `s in '+-'`
    }
    fn is_tx(l: &str) -> bool {
        l.split('\t').nth(2) == Some("transcript")
    }
    /// the scripts' `re.sub(r'(transcript_id "[^"]+)', r'\1SUFFIX', l, 1)`
    fn tid_suffix(l: &str, suffix: &str) -> String {
        let (pat, mut at) = ("transcript_id \"", 0);
        while let Some(p) = l[at..].find(pat) {
            let a = at + p + pat.len();
            let n = l[a..].find('"').unwrap_or(l.len() - a);
            if n > 0 {
                return format!("{}{suffix}{}", &l[..a + n], &l[a + n..]);
            }
            at += p + 1;
        }
        l.to_string()
    }
    use super::pool;
    fn bam_contigs(bam: &str) -> Result<Vec<String>> {
        Ok(rustle::bam::contig_lengths(bam)?.into_keys().collect())
    }
    /// the intron chain of a primary record (None for another kind of record)
    fn primary_chain(r: &noodles_bam::Record) -> Result<Option<Chain>> {
        let fl = r.flags();
        if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() {
            return Ok(None);
        }
        let Some(st) = r.alignment_start() else { return Ok(None) };
        Ok(Some(rustle::bam::cigar_introns(usize::from(st?) as i64 - 1, r)?.0))
    }
    type Names = HashMap<Chain, Vec<Vec<u8>>>;
    /// prim_scan of every contig of `contigs`, each read in windows of record starts (seed_pool::windows) so that threads
    /// share a long chromosome (speed 2026-12-18: one thread per contig left the step waiting for chr1). A contig's windows
    /// are joined in order, so the counts and the first two names of each chain are those of one pass over the contig.
    fn prim_scans<'a>(
        bam: &str,
        contigs: &[String],
        threads: usize,
        arg: impl Fn(&str) -> (&'a HashSet<Iv>, Option<&'a HashSet<&'a Chain>>) + Sync,
    ) -> Result<Vec<(HashMap<Chain, u64>, Names)>> {
        let len = rustle::bam::contig_lengths(bam)?;
        let pieces: Vec<(usize, (i64, i64))> = contigs.iter().enumerate().flat_map(|(i, c)| super::seed_pool::windows(bam, c, len[c]).into_iter().map(move |w| (i, w))).collect();
        let parts: Vec<_> = pool(threads.max(1))?.install(|| {
            pieces.par_iter().map(|(i, w)| { let (want, exact) = arg(&contigs[*i]); prim_scan(bam, &contigs[*i], *w, want, exact) }).collect::<Result<Vec<_>>>()
        })?;
        let mut out: Vec<(HashMap<Chain, u64>, Names)> = contigs.iter().map(|_| Default::default()).collect();
        for ((i, _), (prim, names)) in pieces.iter().zip(parts) {
            let (p, n) = &mut out[*i];
            prim.into_iter().for_each(|(ch, k)| *p.entry(ch).or_default() += k);
            for (ch, v) in names {
                let e = n.entry(ch).or_default();
                e.extend(v.into_iter().take(2 - e.len().min(2)));
            }
        }
        Ok(out)
    }
    /// one contig: primary reads per chain for the chains that hold an intron of `want`; with `exact`, the names of the
    /// first two primary reads that have exactly one of those chains
    fn prim_scan(bam: &str, contig: &str, span: (i64, i64), want: &HashSet<Iv>, exact: Option<&HashSet<&Chain>>) -> Result<(HashMap<Chain, u64>, Names)> {
        let (mut prim, mut names): (HashMap<Chain, u64>, Names) = Default::default();
        super::seed_pool::scan_span(bam, contig, span, |r| {
            let Some(ch) = primary_chain(r)? else { return Ok(()) };
            if ch.is_empty() || !ch.iter().any(|i| want.contains(i)) {
                return Ok(());
            }
            if exact.is_some_and(|e| e.contains(&ch)) {
                let v = names.entry(ch.clone()).or_default();
                if v.len() < 2 {
                    v.push(r.name().map(|n| n.to_vec()).unwrap_or_default());
                }
            }
            *prim.entry(ch).or_default() += 1;
            Ok(())
        })?;
        Ok((prim, names))
    }
    /// {read chain: reads} of the reads sharing an intron with c
    fn others<'a>(c: &Chain, prim: &'a HashMap<Chain, u64>, has: &HashMap<Iv, Vec<&'a Chain>>) -> HashMap<&'a Chain, u64> {
        c.iter().flat_map(|i| has.get(i).into_iter().flatten()).map(|r| (*r, prim[*r])).collect()
    }
    fn by_intron(prim: &HashMap<Chain, u64>) -> HashMap<Iv, Vec<&Chain>> {
        let mut has: HashMap<Iv, Vec<&Chain>> = HashMap::default();
        for ch in prim.keys() {
            ch.iter().for_each(|i| has.entry(*i).or_default().push(ch));
        }
        has.values_mut().for_each(|v| {
            v.sort_unstable();
            v.dedup(); // a chain with one intron twice is still one chain
        });
        has
    }
    /// `one_read_loci.rivals`: the names with a second alignment within MS_BAND of the best ms, or whose primary is not their best record
    fn rivals(table: &str, names: &HashSet<&[u8]>) -> Result<HashSet<Vec<u8>>> {
        let digits = |x: &str| !x.trim_start_matches('-').is_empty() && x.trim_start_matches('-').bytes().all(|c| c.is_ascii_digit());
        let rows = rustle::table_lines(table, |l| {
            // the name first: few rows are wanted, and splitting every row of the table was most of this step
            if !names.contains(l.split('\t').next().unwrap_or("").as_bytes()) {
                return Ok(None);
            }
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || !digits(f[6]) {
                return Ok(None);
            }
            let b = int(f[6])?;
            let rival = (digits(f[7]) && int(f[7])? >= 0 && int(f[7])? >= b - MS_BAND) || (b > 0 && (f[8] == "NA" || int(f[8])? < b));
            Ok(rival.then(|| f[0].as_bytes().to_vec()))
        })?;
        Ok(rows.into_iter().collect())
    }
    fn write_atomic(out: &str, f: impl FnOnce(&mut std::io::BufWriter<std::fs::File>) -> Result<()>) -> Result<()> {
        let tmp = format!("{out}.tmp");
        let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("write {tmp}"))?);
        f(&mut w)?;
        w.flush()?;
        Ok(std::fs::rename(&tmp, out)?)
    }

    // ---- tools/one_read_loci.py clean ----
    /// exactly one read has c, every other read's chain is a contiguous part of c, and no assembled chain holds c
    pub fn clean_ok(c: &Chain, others: &HashMap<&Chain, u64>, base: &[&Chain]) -> bool {
        others.get(c) == Some(&1) && others.keys().all(|r| run(r, c)) && !base.iter().any(|b| run(c, b))
    }
    #[allow(clippy::too_many_arguments)]
    pub fn clean(base: &str, f1: &str, bam: &str, fasta: &str, out: &str, threads: usize, min_introns: &str, table: Option<&str>) -> Result<()> {
        let t0 = std::time::Instant::now(); let tm = std::env::var_os("RUSTLE_TIMING").is_some();
        let lap = |w: &str| if tm { eprintln!("[timing] one-read-clean {w}: {:.1}s", t0.elapsed().as_secs_f64()) };
        let (bt, ft) = (read(base)?, read(f1)?);
        let min: usize = min_introns.trim().parse().with_context(|| format!("MIN_INTRONS {min_introns}"))?;
        let (mut have, mut bhas): (HashSet<(&str, Chain)>, HashMap<(&str, Iv), Vec<Chain>>) = Default::default();
        for x in models(&bt)?.values().filter(|x| x.ex.len() > 1) {
            let ch = chain(&x.ex);
            if have.insert((x.chrom, ch.clone())) {
                ch.iter().for_each(|i| bhas.entry((x.chrom, *i)).or_default().push(ch.clone()));
            }
        }
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let f1m = models(&ft)?;
        lap("models");
        let mut cand: IndexMap<(&str, Chain), &Vec<&str>> = IndexMap::default();
        let mut seen = 0;
        // speed 2026-12-18: the reading frames in parallel (the genome is read with pread); the walk below stays in file order
        let f1v: Vec<_> = f1m.values().collect();
        let frames: Vec<Option<(usize, u8)>> = pool(threads)?.install(|| {
            f1v.par_iter()
                .map(|x| {
                    let ch = chain(&x.ex);
                    if ch.len() < min || !stranded(x.strand) || have.contains(&(x.chrom, ch)) {
                        return Ok(None);
                    }
                    super::gtf_ptc::call_fa(&fa, x.chrom, &x.ex, x.strand).map(Some)
                })
                .collect::<Result<Vec<_>>>()
        })?;
        for (x, f) in f1v.iter().zip(frames) {
            let Some((o, p)) = f else { continue };
            let k = (x.chrom, chain(&x.ex));
            if cand.contains_key(&k) {
                continue;
            }
            seen += 1;
            if p == 0 && o >= MIN_ORF {
                cand.insert(k, &x.lines);
            }
        }
        lap("models + ORF");
        let mut per: HashMap<&str, (HashSet<Iv>, HashSet<&Chain>)> = HashMap::default();
        for (c, ch) in cand.keys() {
            let e = per.entry(c).or_default();
            e.0.extend(ch);
            e.1.insert(ch);
        }
        let contigs: Vec<String> = bam_contigs(bam)?.into_iter().filter(|c| per.contains_key(c.as_str())).collect();
        let scans = prim_scans(bam, &contigs, threads, |c| (&per[c].0, Some(&per[c].1)))?;
        let scans: HashMap<&str, _> = contigs.iter().map(String::as_str).zip(scans).collect();
        lap("BAM scan");
        // speed 2026-12-18: per contig and per candidate in parallel; `ok` keeps the candidates' order
        let tp = pool(threads)?;
        let has: HashMap<&str, _> = tp.install(|| scans.par_iter().map(|(c, s)| (*c, by_intron(&s.0))).collect());
        let none = Vec::new();
        let keys: Vec<&(&str, Chain)> = cand.keys().collect();
        let keep: Vec<bool> = tp.install(|| {
            keys.par_iter()
                .map(|k| {
                    let Some((prim, _)) = scans.get(k.0) else { return false };
                    let b: Vec<&Chain> = k.1.iter().flat_map(|i| bhas.get(&(k.0, *i)).unwrap_or(&none)).collect();
                    clean_ok(&k.1, &others(&k.1, prim, &has[k.0]), &b)
                })
                .collect()
        });
        let mut ok: Vec<&(&str, Chain)> = keys.into_iter().zip(keep).filter_map(|(k, y)| y.then_some(k)).collect();
        let mut nr = 0;
        if let (Some(table), false) = (table.filter(|t| !t.is_empty()), ok.is_empty()) {
            let lone = |k: &(&str, Chain)| scans[k.0].1.get(&k.1).map(|v| v[0].as_slice());
            let tied = rivals(table, &ok.iter().filter_map(|k| lone(k)).collect())?;
            nr = ok.len();
            ok.retain(|k| lone(k).is_some_and(|n| !tied.contains(n)));
            nr -= ok.len();
        }
        lap("filter + rivals");
        write_atomic(out, |w| {
            w.write_all(bt.as_bytes())?;
            for k in &ok {
                for l in cand[*k] {
                    let l = l.replace("gene_id \"", "gene_id \"R1_").replace("transcript_id \"", "transcript_id \"R1_");
                    if is_tx(&l) {
                        writeln!(w, "{}; one_read_chain \"clean\";", l.trim_end_matches('\n').trim_end_matches(';'))?;
                    } else {
                        w.write_all(l.as_bytes())?;
                    }
                }
            }
            Ok(())
        })?;
        println!("{} one-read chains added (no conflicting read, complete reading frame, >= {min_introns} introns) of {seen} the assembly lacks, {} with the frame; {nr} left out for a rival placement of the read", ok.len(), cand.len());
        Ok(())
    }

    // ---- tools/one_read_loci.py (the side file) ----
    pub fn loci(base: &str, cand: &str, bam: &str, table: &str, out: &str, threads: usize, only: &str) -> Result<()> {
        ensure!(only.is_empty() || only == "supported", "one-read-loci: the last argument is `supported` or nothing (got {only})");
        let (bt, ct) = (read(base)?, read(cand)?);
        let c = models(&ct)?;
        let mut want: HashMap<&str, HashSet<Chain>> = HashMap::default();
        for x in c.values() {
            want.entry(x.chrom).or_default().insert(chain(&x.ex));
        }
        let contigs: Vec<String> = bam_contigs(bam)?.into_iter().filter(|c| want.contains_key(c.as_str())).collect();
        type Part = (Names, HashMap<Iv, u64>);
        // windows of each contig in parallel, as prim_scans (audit 2026-12-21: one thread per contig waited for chr1)
        let len = rustle::bam::contig_lengths(bam)?;
        let ins: HashMap<&str, HashSet<Iv>> = want.iter().map(|(c, w)| (*c, w.iter().flatten().copied().collect())).collect();
        let pieces: Vec<(usize, (i64, i64))> = contigs.iter().enumerate().flat_map(|(i, c)| super::seed_pool::windows(bam, c, len[c]).into_iter().map(move |w| (i, w))).collect();
        let work = |&(i, span): &(usize, (i64, i64))| -> Result<Part> {
            let contig = &contigs[i];
            let (w, ins) = (&want[contig.as_str()], &ins[contig.as_str()]);
            let (mut names, mut n): Part = Default::default();
            super::seed_pool::scan_span(bam, contig, span, |r| {
                let Some(ch) = primary_chain(r)?.filter(|ch| !ch.is_empty()) else { return Ok(()) };
                ch.iter().filter(|i| ins.contains(i)).for_each(|i| *n.entry(*i).or_default() += 1);
                if w.contains(&ch) {
                    let v = names.entry(ch).or_default();
                    if v.len() < 2 {
                        v.push(r.name().map(|n| n.to_vec()).unwrap_or_default());
                    }
                }
                Ok(())
            })?;
            Ok((names, n))
        };
        let got: Vec<Part> = pool(threads)?.install(|| pieces.par_iter().map(work).collect::<Result<_>>())?;
        let mut parts: HashMap<&str, Part> = HashMap::default();
        for ((i, _), (names, n)) in pieces.iter().zip(got) {
            let p = parts.entry(contigs[*i].as_str()).or_default();
            n.into_iter().for_each(|(iv, k)| *p.1.entry(iv).or_default() += k);
            for (ch, v) in names {
                let e = p.0.entry(ch).or_default();
                e.extend(v.into_iter().take(2 - e.len().min(2)));
            }
        }
        let reads = |x: &Tx| parts.get(x.chrom).and_then(|p| p.0.get(&chain(&x.ex)));
        let lone: HashSet<&[u8]> = parts.values().flat_map(|p| p.0.values()).filter(|v| v.len() == 1).map(|v| v[0].as_slice()).collect();
        let tied = rivals(table, &lone)?;
        let supported = |x: &Tx| chain(&x.ex).iter().all(|i| parts.get(x.chrom).and_then(|p| p.1.get(i)).copied().unwrap_or(0) >= 2);
        let mut keep: Vec<(&Tx, bool)> = c.values().filter(|x| reads(x).is_some_and(|r| r.len() == 1 && !tied.contains(&r[0]))).map(|x| (x, supported(x))).collect();
        let n_sup = keep.iter().filter(|k| k.1).count();
        if !only.is_empty() {
            keep.retain(|k| k.1);
        }
        write_atomic(out, |w| {
            w.write_all(bt.as_bytes())?;
            for (x, sup) in &keep {
                for l in &x.lines {
                    if is_tx(l) {
                        writeln!(w, "{}; one_read_locus \"{}\";", l.trim_end_matches('\n').trim_end_matches(';'), if *sup { "supported" } else { "1" })?;
                    } else {
                        w.write_all(l.as_bytes())?;
                    }
                }
            }
            Ok(())
        })?;
        println!("{} of {} one-read candidates kept as loci, {n_sup} with every intron in another read (lone read {}, of them with a rival within {MS_BAND} ms {})", keep.len(), c.len(), lone.len(), tied.len());
        Ok(())
    }

    // ---- tools/oneread.py ----
    /// others = {read chain: reads} for the reads sharing an intron with c -> c passes the read tests
    pub fn junction_ok(c: &Chain, others: &HashMap<&Chain, u64>) -> bool {
        if others.get(c) != Some(&1) || others.keys().any(|r| *r != c && !run(r, c) && run(c, r)) {
            return false; // not exactly one full read, or a longer read contains it
        }
        c.iter().all(|i| {
            let on: Vec<_> = others.iter().filter(|(r, _)| r.contains(i)).collect();
            let tot: u64 = on.iter().map(|x| x.1).sum();
            let agree: u64 = on.iter().filter(|(r, _)| **r == c || run(r, c)).map(|x| x.1).sum();
            tot >= 2 && agree as f64 / tot as f64 > MIN_SHARE
        })
    }
    pub fn admit(default: &str, floor1: &str, bam: &str, fasta: &str, out: &str, threads: usize) -> Result<()> {
        let (dt, ft) = (read(default)?, read(floor1)?);
        let have: HashSet<(&str, Chain)> = models(&dt)?.values().filter(|x| x.ex.len() > 1).map(|x| (x.chrom, chain(&x.ex))).collect();
        let f1m = models(&ft)?;
        let mut cand: IndexMap<(&str, Chain), &Tx> = IndexMap::default();
        for x in f1m.values() {
            let k = (x.chrom, chain(&x.ex));
            if x.ex.len() > 1 && stranded(x.strand) && !have.contains(&k) && !cand.contains_key(&k) {
                cand.insert(k, x);
            }
        }
        let mut want: HashMap<&str, HashSet<Iv>> = HashMap::default();
        for (c, ch) in cand.keys() {
            want.entry(c).or_default().extend(ch);
        }
        let contigs: Vec<String> = bam_contigs(bam)?.into_iter().filter(|c| want.contains_key(c.as_str())).collect();
        let scans = prim_scans(bam, &contigs, threads, |c| (&want[c], None))?;
        let scans: HashMap<&str, _> = contigs.iter().map(String::as_str).zip(scans).collect();
        let has: HashMap<&str, _> = scans.iter().map(|(c, s)| (*c, by_intron(&s.0))).collect();
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let mut n = 0;
        let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
        for ((c, ch), x) in &cand {
            let Some((prim, _)) = scans.get(c) else { continue };
            if prim.get(ch) != Some(&1) || !junction_ok(ch, &others(ch, prim, &has[c])) {
                continue;
            }
            let (o, p) = super::gtf_ptc::call_fa(&fa, c, &x.ex, x.strand)?;
            if p != 0 || o < MIN_ORF {
                continue;
            }
            n += 1;
            for l in &x.lines {
                // the 1-read run reuses ids of other default transcripts
                let l = tid_suffix(l, ".oneread");
                if is_tx(&l) {
                    let body = l.trim_end_matches('\n').trim_end();
                    writeln!(w, "{body}{} oneread \"1\";", if l.trim_end().ends_with(';') { "" } else { ";" })?;
                } else {
                    w.write_all(l.as_bytes())?;
                }
            }
        }
        w.flush()?;
        println!("{n} one-read chains admitted of {} chains the default lacks", cand.len());
        Ok(())
    }

    // ---- the ranking of the one-read chains ----
    pub use rustle::psum;
    /// (x - mean) / (standard deviation, 1 when it is 0), as numpy computes them
    /// numpy's `X @ w` for a column-major X, to the last bit (register 2357): OpenBLAS's dgemv for AVX-512 CPUs. The rows are
    /// shared out over the threads; in each share the rows up to a multiple of four take four columns at a time with fused
    /// multiply-adds in the kernel's order, the one to three rows left over a plain fused chain over all columns.
    // shortcut: this is the SKYLAKEX kernel of OpenBLAS 0.3.x only; on a CPU without AVX-512 (Haswell kernel: two accumulators) or
    // with another BLAS behind numpy the script's last bit differs and near-tied chains may change place: add that kernel then
    pub fn blas_gemv(cols: &[Vec<f64>], w: &[f64], threads: usize) -> Vec<f64> {
        let (m, n) = (cols[0].len(), w.len());
        let mut y = vec![0.0f64; m];
        let threads = if m * n < 2304 * 4 { 1 } else { threads.max(1) };
        let (mut lo, mut cpu) = (0, 0);
        while lo < m {
            let width = (m - lo).div_ceil(threads - cpu).max(4).min(m - lo);
            let full = lo + (width & !3);
            for i in lo..full {
                let mut j = 0;
                while j + 4 <= n {
                    let t = cols[j + 1][i] * w[j + 1];
                    let t = cols[j + 3][i].mul_add(w[j + 3], cols[j + 2][i].mul_add(w[j + 2], cols[j][i].mul_add(w[j], t)));
                    y[i] += t;
                    j += 4;
                }
                if n & 2 != 0 {
                    // not reached by the shipped model (233 columns); the kernel's two-column form by analogy
                    y[i] += cols[j][i].mul_add(w[j], cols[j + 1][i] * w[j + 1]);
                    j += 2;
                }
                if n & 1 != 0 {
                    y[i] += cols[j][i] * w[j];
                }
            }
            for i in full..lo + width {
                y[i] = (0..n).fold(0.0, |t, j| cols[j][i].mul_add(w[j], t));
            }
            lo += width;
            cpu += 1;
        }
        y
    }
    /// the number of threads OpenBLAS takes: its variables, else the cores this process may use
    pub fn blas_threads() -> usize {
        ["OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS"]
            .iter()
            .find_map(|v| std::env::var(v).ok()?.parse::<usize>().ok().filter(|n| *n > 0))
            .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
    }
    fn standardise(x: &[f64]) -> Vec<f64> {
        let n = x.len() as f64;
        let mean = psum(x) / n;
        let d: Vec<f64> = x.iter().map(|v| v - mean).collect();
        let sd = (psum(&d.iter().map(|v| v * v).collect::<Vec<_>>()) / n).sqrt();
        d.iter().map(|v| v / if sd == 0.0 { 1.0 } else { sd }).collect()
    }
    /// numpy.quantile(x, [0.1 .. 0.9]) (method linear)
    pub fn deciles(x: &[f64]) -> Vec<f64> {
        let mut s = x.to_vec();
        s.sort_by(|a, b| a.total_cmp(b));
        (0..9)
            .map(|i| {
                let v = (s.len() - 1) as f64 * (0.1 + i as f64 * 0.1);
                let (a, b, t) = (s[v.floor() as usize], s[(v.floor() as usize + 1).min(s.len() - 1)], v - v.floor());
                if t >= 0.5 { b - (b - a) * (1.0 - t) } else { a + (b - a) * t }
            })
            .collect()
    }
    /// The columns of a chain score design taken from the sample itself: each feature standardised over `rows`; with a genome (register
    /// 1769) its nine decile indicators before it, and the introns' columns after all; last the constant.
    pub fn sample_design<'a>(rows: &[&cs::Row], names: impl Iterator<Item = &'a str>, deciled: Option<&rustle::genome::IndexedFasta>) -> Result<Vec<Vec<f64>>> {
        let mut cols: Vec<Vec<f64>> = Vec::new();
        for name in names {
            let x = standardise(&rows.iter().map(|r| cs::raw(name, r)).collect::<Result<Vec<_>>>()?);
            if deciled.is_some() {
                cols.extend(deciles(&x).into_iter().map(|t| x.iter().map(|v| (*v > t) as u8 as f64).collect()));
            }
            cols.push(x);
        }
        if let Some(fa) = deciled {
            let ex: Vec<(f64, i64)> = rows.iter().map(|r| cs::extras(fa, r)).collect();
            cols.push(ex.iter().map(|e| e.0.min(2.0)).collect());
            cols.push(standardise(&ex.iter().map(|e| (e.1 as f64).ln()).collect::<Vec<_>>()));
        }
        cols.push(vec![1.0; rows.len()]);
        Ok(cols)
    }
    pub fn rank(model_p: &str, default: &str, floor1: &str, bam: &str, fasta: &str, out: &str, threads: usize) -> Result<()> {
        let j = cs::json(&std::fs::read(model_p).with_context(|| format!("read {model_p}"))?, &mut 0)?;
        let (Some(cs::J::Arr(names)), Some(w)) = (j.get("names"), j.get("w")) else { bail!("{model_p}: no names / w") };
        let (names, w): (Vec<&str>, Vec<f64>) = (names.iter().map(|x| if let cs::J::Str(s) = x { Ok(s.as_str()) } else { bail!("{model_p}: names") }).collect::<Result<_>>()?, w.nums()?);
        ensure!(w.len() == names.len() * 10 + 3, "feature set differs from the model");
        let have: HashSet<(String, Chain)> = cs::load(default)?.into_keys().collect();
        let rows = cs::features(floor1, bam, fasta, threads)?;
        let one: Vec<&cs::Row> = rows.iter().filter(|r| r.f["reads"] == 1.0).collect();
        if one.is_empty() {
            std::fs::File::create(out)?;
            println!("0 one-read chains");
            return Ok(());
        }
        // design as chain score r1769, over the sample's one-read chains
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let z = blas_gemv(&sample_design(&one, names.iter().copied(), Some(&fa))?, &w, blas_threads());
        let mut score: HashMap<(&str, &Chain), f64> = HashMap::default();
        for (i, r) in one.iter().enumerate() {
            let z = z[i];
            if !have.contains(&(r.chrom.clone(), r.chain.clone())) {
                score.insert((&r.chrom, &r.chain), 1.0 / (1.0 + (-z.clamp(-30.0, 30.0)).exp()));
            }
        }
        // one model per chain: the first in file order with reads "1"
        let ft = read(floor1)?;
        let mut tx: IndexMap<(&str, &str), (Vec<Iv>, Vec<&str>)> = IndexMap::default();
        for l in ft.split_inclusive('\n') {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || (f[2] != "transcript" && f[2] != "exon") {
                continue;
            }
            let t = tx.entry((f[0], cs::tid(f[8])?)).or_default();
            t.1.push(l);
            if f[2] == "exon" {
                t.0.push((int(f[3])? - 1, int(f[4])?));
            }
        }
        let mut best: IndexMap<(&str, Chain), (f64, &Vec<&str>)> = IndexMap::default();
        for ((c, _), (e, lines)) in tx.iter_mut() {
            e.sort_unstable();
            let ch = chain(e);
            if let (Some(s), true) = (score.get(&(*c, &ch)).copied(), lines[0].contains(" reads \"1\";")) {
                best.entry((c, ch)).or_insert((s, lines));
            }
        }
        let mut order: Vec<&(f64, &Vec<&str>)> = best.values().collect();
        order.sort_by(|a, b| b.0.total_cmp(&a.0)); // stable: equal scores keep the file's order
        let mut wr = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
        for (rank, (s, lines)) in order.iter().enumerate() {
            for l in lines.iter() {
                let l = tid_suffix(l, ".oneread");
                if is_tx(&l) {
                    writeln!(wr, "{}; oneread_score \"{s:.4}\"; oneread_rank \"{}\";", l.trim_end().trim_end_matches(';'), rank + 1)?;
                } else {
                    wr.write_all(l.as_bytes())?;
                }
            }
        }
        wr.flush()?;
        println!("{} one-read chains the default lacks, ranked (model {})", best.len(), std::path::Path::new(model_p).file_name().map(|x| x.to_string_lossy()).unwrap_or_default());
        Ok(())
    }

    // ---- tools/oneread_cut.py ----
    /// (transcript line, exon lines) per transcript id, in file order
    fn cut_blocks(text: &str) -> Result<Vec<(Option<&str>, Vec<&str>)>> {
        let mut by: IndexMap<&str, (Option<&str>, Vec<&str>)> = IndexMap::default();
        for l in text.split_inclusive('\n') {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || (f[2] != "transcript" && f[2] != "exon") {
                continue;
            }
            let b = by.entry(cs::tid(f[8])?).or_default();
            if f[2] == "transcript" {
                b.0 = Some(l);
            } else {
                b.1.push(l);
            }
        }
        Ok(by.into_values().collect())
    }
    /// contig + introns of a model's exon lines (strand ignored, as in oneread.py)
    fn cut_chain<'a>(ex: &[&'a str]) -> Result<(&'a str, Chain)> {
        let mut e = ex.iter().map(|l| l.split('\t').collect::<Vec<_>>()).map(|f| Ok((int(f[3])?, int(f[4])?))).collect::<Result<Vec<Iv>>>()?;
        e.sort_unstable();
        Ok((ex[0].split('\t').next().unwrap(), chain(&e)))
    }
    /// the models with a scored chain at or above the cut -> (transcript line with oneread_score, exon lines)
    pub fn cut_keep<'a, 'b>(models: &'b [(Option<&'a str>, Vec<&'a str>)], ranked: &[(Option<&'a str>, Vec<&'a str>)], cut: f64) -> Result<Vec<(String, &'b [&'a str])>> {
        let mut sc: HashMap<(&str, Chain), f64> = HashMap::default();
        for (t, ex) in ranked {
            if let (Some(s), true) = (t.and_then(|t| rustle::whole_attr(t, "oneread_score")), ex.len() > 1) {
                sc.insert(cut_chain(ex)?, s.parse().with_context(|| format!("oneread_score {s}"))?);
            }
        }
        let mut out = Vec::new();
        for (t, ex) in models {
            let (Some(t), true) = (t, ex.len() > 1) else { continue };
            if let Some(s) = sc.get(&cut_chain(ex)?).filter(|s| **s >= cut) {
                out.push((format!("{}; oneread_score \"{s:.3}\";\n", t.trim_end_matches('\n').trim_end_matches(';')), &ex[..]));
            }
        }
        Ok(out)
    }
    pub fn cut(one: &str, ranked: &str, cut: f64, out: &str) -> Result<()> {
        let (ot, rt) = (read(one)?, read(ranked)?);
        let (m, r) = (cut_blocks(&ot)?, cut_blocks(&rt)?);
        let k = cut_keep(&m, &r, cut)?;
        let tmp = format!("{out}.tmp");
        let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("write {tmp}"))?);
        for (t, ex) in &k {
            w.write_all(t.as_bytes())?;
            ex.iter().try_for_each(|l| w.write_all(l.as_bytes()))?;
        }
        w.flush()?;
        std::fs::rename(&tmp, out)?;
        // shortcut: Python prints the cut with %g; the same text for the cuts in use (0.15, 0.25, 1), not for 1e-05
        println!("{} of {} one-read models kept (one-read score >= {cut})", k.len(), m.len());
        Ok(())
    }

    // ---- tools/multicopy_rescue.py candidates ----
    /// merged transcript spans (1-based, closed) per (contig, strand)
    pub fn spans(text: &str) -> Result<HashMap<(String, String), Vec<Iv>>> {
        let mut iv: HashMap<(String, String), Vec<Iv>> = HashMap::default();
        for l in text.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() > 8 && f[2] == "transcript" {
                iv.entry((f[0].to_string(), f[6].to_string())).or_default().push((int(f[3])?, int(f[4])?));
            }
        }
        for v in iv.values_mut() {
            v.sort_unstable();
            let mut m: Vec<Iv> = Vec::new();
            for &(a, b) in v.iter() {
                match m.last_mut() {
                    Some(l) if a <= l.1 => l.1 = l.1.max(b),
                    _ => m.push((a, b)),
                }
            }
            *v = m;
        }
        Ok(iv)
    }
    pub fn occupied(sp: &HashMap<(String, String), Vec<Iv>>, chrom: &str, strand: &str, a: i64, b: i64) -> bool {
        sp.get(&(chrom.to_string(), strand.to_string())).is_some_and(|m| m.partition_point(|x| x.0 <= b).checked_sub(1).is_some_and(|i| m[i].1 >= a))
    }
    pub fn candidates(base: &str, floor1: &str, out: &str, mono: bool) -> Result<()> {
        let (sp, ft) = (spans(&read(base)?)?, read(floor1)?);
        let mut tx: IndexMap<&str, Vec<&str>> = IndexMap::default();
        for l in ft.split_inclusive('\n') {
            if let Some(t) = l.split('\t').nth(8).filter(|_| l.split('\t').count() > 8).and_then(|a| rustle::whole_attr(a, "transcript_id")) {
                tx.entry(t).or_default().push(l);
            }
        }
        let (mut w, mut n) = (std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?), 0);
        for lines in tx.values() {
            let ex: Vec<Vec<&str>> = lines.iter().map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f[2] == "exon").collect();
            if ex.is_empty() || (ex.len() < 2 && !mono) {
                continue; // a transcript line without exon lines is no candidate
            }
            let (mut a, mut b) = (i64::MAX, i64::MIN);
            for e in &ex {
                (a, b) = (a.min(int(e[3])?), b.max(int(e[4])?));
            }
            let (c, s) = (ex[0][0], ex[0][6]);
            // a strandless single exon under any model (Python: `strand not in '+-'`, a substring test)
            if occupied(&sp, c, s, a, b) || (ex.len() < 2 && !"+-".contains(s) && (occupied(&sp, c, "+", a, b) || occupied(&sp, c, "-", a, b))) {
                continue;
            }
            n += 1;
            for l in lines {
                w.write_all(l.replacen("gene_id \"", "gene_id \"MC_", 1).replacen("transcript_id \"", "transcript_id \"MC_", 1).as_bytes())?;
            }
        }
        w.flush()?;
        println!("{n} {} floor-1 transcripts where the assembly has none on that strand", if mono { "spliced or single-exon" } else { "spliced" });
        Ok(())
    }

    /// Python's repr of a float (json.dump)
    pub fn pyrepr(x: f64) -> String {
        let s = format!("{x:?}");
        match s.split_once('e') {
            Some((m, e)) => format!("{m}e{}{:02}", if e.starts_with('-') { '-' } else { '+' }, e.trim_start_matches('-').parse::<u32>().unwrap()),
            None => s,
        }
    }
    /// a x = b by elimination with partial pivoting (numpy.linalg.solve is LAPACK's: the same method, not the same order of additions)
    pub fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Result<Vec<f64>> {
        let n = b.len();
        for k in 0..n {
            let p = (k..n).fold(k, |p, i| if a[i][k].abs() > a[p][k].abs() { i } else { p });
            ensure!(a[p][k] != 0.0, "one-read-fit: singular system");
            a.swap(k, p);
            b.swap(k, p);
            for i in k + 1..n {
                let f = a[i][k] / a[k][k];
                if f != 0.0 {
                    let (top, rest) = a.split_at_mut(i);
                    rest[0][k..].iter_mut().zip(&top[k][k..]).for_each(|(x, y)| *x -= f * y);
                    b[i] -= f * b[k];
                }
            }
        }
        for k in (0..n).rev() {
            b[k] = (b[k] - (k + 1..n).map(|j| a[k][j] * b[j]).sum::<f64>()) / a[k][k];
        }
        Ok(b)
    }
    const FIT_NAMES: [&str; 23] = ["a_rich", "de", "end3_conc", "end5_conc", "full0", "l_cont3", "l_cont5", "l_full", "l_length", "l_locus_chains", "l_locus_frac", "l_min_isup", "l_min_isup_rel", "l_n_introns", "l_partial", "l_reads", "mq0_share", "pas", "r_cont3", "r_cont5", "r_partial", "retention", "wobble"];
    /// The pooled logistic fit (40 Newton steps, ridge 1e-3) on the one-read chains of labelled feature
    /// tables (columns of the chain score's features + noncanon, min_intron, y), each table's design standardised within the table
    pub fn fit(model: &str, tables: &[String]) -> Result<()> {
        use rayon::prelude::*;
        ensure!(!tables.is_empty(), "one-read-fit MODEL.json FEAT.tsv ...");
        let (mut x, mut y): (Vec<Vec<f64>>, Vec<f64>) = Default::default();
        for p in tables {
            let text = read(p)?;
            let mut lines = text.lines();
            let cols: Vec<&'static str> = lines.next().unwrap_or("").split('\t').map(|c| &*Box::leak(c.to_string().into_boxed_str())).collect(); // a few names per table, kept for the run
            let mut rows: Vec<cs::Row> = Vec::new();
            for l in lines {
                let mut f: HashMap<&'static str, f64> = HashMap::default();
                for (c, v) in cols.iter().zip(l.split('\t')).filter(|x| !matches!(*x.0, "chrom" | "strand" | "key")) {
                    f.insert(c, v.parse().with_context(|| format!("{p}: {c} = {v}"))?);
                }
                ensure!(["reads", "default_reads", "noncanon", "min_intron", "y"].iter().all(|k| f.contains_key(k)), "{p}: not a labelled feature table");
                if f["reads"] == 1.0 {
                    f.insert("reads", f["default_reads"]); // the script's design reads `default_reads` there
                    rows.push(cs::Row { chrom: String::new(), strand: String::new(), chain: Vec::new(), f });
                }
            }
            ensure!(!rows.is_empty(), "{p}: no one-read chain");
            let mut d = vec![Vec::with_capacity(233); rows.len()];
            for name in FIT_NAMES {
                let v = standardise(&rows.iter().map(|r| cs::raw(name, r)).collect::<Result<Vec<_>>>()?);
                for t in deciles(&v) {
                    d.iter_mut().zip(&v).for_each(|(d, v)| d.push((*v > t) as u8 as f64));
                }
                d.iter_mut().zip(&v).for_each(|(d, v)| d.push(*v));
            }
            let mi = standardise(&rows.iter().map(|r| r.f["min_intron"].ln()).collect::<Vec<_>>());
            for ((d, r), mi) in d.iter_mut().zip(&rows).zip(mi) {
                d.extend([r.f["noncanon"].min(2.0), mi, 1.0]);
            }
            y.extend(rows.iter().map(|r| r.f["y"]));
            x.extend(d);
        }
        let k = x[0].len();
        let mut w = vec![0.0; k];
        for _ in 0..40 {
            let p: Vec<f64> = x.iter().map(|r| 1.0 / (1.0 + (-r.iter().zip(&w).map(|(a, b)| a * b).sum::<f64>().clamp(-30.0, 30.0)).exp())).collect();
            // fixed blocks summed in order: the same result with any number of threads
            let blocks: Vec<(Vec<f64>, Vec<f64>)> = (0..x.len())
                .collect::<Vec<_>>()
                .par_chunks(2048)
                .map(|ids| {
                    let (mut h, mut g) = (vec![0.0; k * k], vec![0.0; k]);
                    for &i in ids {
                        let (r, s) = (&x[i], p[i] * (1.0 - p[i]));
                        for a in 0..k {
                            g[a] += r[a] * (y[i] - p[i]);
                            let ra = r[a] * s;
                            if ra != 0.0 {
                                h[a * k + a..(a + 1) * k].iter_mut().zip(&r[a..]).for_each(|(h, rb)| *h += ra * rb);
                            }
                        }
                    }
                    (h, g)
                })
                .collect();
            let (mut h, mut g) = (vec![vec![0.0; k]; k], vec![0.0; k]);
            for (bh, bg) in blocks {
                for a in 0..k {
                    g[a] += bg[a];
                    for b in a..k {
                        h[a][b] += bh[a * k + b];
                    }
                }
            }
            for a in 0..k {
                for b in 0..a {
                    h[a][b] = h[b][a];
                }
                h[a][a] += 1e-3;
                g[a] -= 1e-3 * w[a];
            }
            w.iter_mut().zip(solve(h, g)?).for_each(|(w, s)| *w += s);
        }
        let list = |v: Vec<String>| format!("[\n{}\n ]", v.iter().map(|x| format!("  {x}")).collect::<Vec<_>>().join(",\n"));
        let base = |p: &String| format!("\"{}\"", std::path::Path::new(p).file_name().map(|x| x.to_string_lossy()).unwrap_or_default());
        let js = format!("{{\n \"names\": {},\n \"w\": {},\n \"fit\": {}\n}}", list(FIT_NAMES.iter().map(|n| format!("\"{n}\"")).collect()), list(w.iter().map(|x| pyrepr(*x)).collect()), list(tables.iter().map(base).collect()));
        std::fs::write(model, js).with_context(|| format!("write {model}"))?;
        println!("{} one-read chains, {} correct, {} weights", y.len(), y.iter().sum::<f64>() as i64, w.len());
        Ok(())
    }

    /// Primary reads per wanted chain and per wanted intron of one BAM, contig by contig.
    type Seen = HashMap<String, (HashMap<Chain, u64>, HashMap<Iv, u64>)>;
    fn chain_reads(bam: &str, want: &HashMap<&str, (HashSet<Chain>, HashSet<Iv>)>) -> Result<Seen> {
        let contigs: Vec<String> = bam_contigs(bam)?.into_iter().filter(|c| want.contains_key(c.as_str())).collect();
        pool(8)?.install(|| {
            contigs
                .par_iter()
                .map(|c| {
                    let (chains, introns) = &want[c.as_str()];
                    let (mut n, mut m) = (HashMap::default(), HashMap::default());
                    scan(bam, c, |r| {
                        if let Some(ch) = primary_chain(r)? {
                            for x in ch.iter().filter(|x| introns.contains(x)) {
                                *m.entry(*x).or_insert(0) += 1;
                            }
                            if chains.contains(&ch) {
                                *n.entry(ch).or_insert(0) += 1;
                            }
                        }
                        Ok(())
                    })?;
                    Ok((c.clone(), (n, m)))
                })
                .collect()
        })
    }

    /// `rustle partner-drop`: see Cmd::PartnerDrop
    pub fn partner_drop(gtf: &str, bam: &str, partners: &[String], out: &str, reads: u64, near: u64) -> Result<()> {
        let text = read(gtf)?;
        let t = models(&text)?;
        let chains: Vec<(&str, Chain)> = t.values().map(|x| (x.chrom, chain(&x.ex))).collect();
        let mut want: HashMap<&str, (HashSet<Chain>, HashSet<Iv>)> = HashMap::default();
        for (c, ch) in chains.iter().filter(|x| !x.1.is_empty()) {
            let w = want.entry(c).or_default();
            w.1.extend(ch.iter().copied());
            w.0.insert(ch.clone());
        }
        let own = chain_reads(bam, &want)?;
        let other = partners.iter().map(|b| chain_reads(b, &want)).collect::<Result<Vec<_>>>()?;
        let exact = |s: &Seen, c: &str, ch: &Chain| s.get(c).and_then(|x| x.0.get(ch)).copied().unwrap_or(0);
        let intron = |s: &Seen, c: &str, x: &Iv| s.get(c).and_then(|y| y.1.get(x)).copied().unwrap_or(0);
        let weak = |c: &str, ch: &Chain| {
            !ch.is_empty()
                && exact(&own, c, ch) <= reads
                && other.iter().all(|s| exact(s, c, ch) == 0)
                && ch.iter().map(|x| other.iter().map(|s| intron(s, c, x)).sum::<u64>()).max() >= Some(near)
        };
        let drop: HashSet<&str> = t.keys().zip(&chains).filter(|(_, (c, ch))| weak(c, ch)).map(|(id, _)| *id).collect();
        let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
        for l in text.split_inclusive('\n') {
            if !rustle::whole_attr(l, "transcript_id").is_some_and(|id| drop.contains(id)) {
                w.write_all(l.as_bytes())?;
            }
        }
        w.flush()?;
        println!("partner_drop: {} of {} transcripts with at most {reads} reads and none in {} partner libraries that have >= {near} on one of their introns removed", drop.len(), t.len(), partners.len());
        Ok(())
    }

    /// The models of RANKED in the best 20% of the ranking whose exact intron chain a primary
    /// alignment of a partner library has; chains of STRICT are left out
    pub fn promote(ranked: &str, strict: &str, out: &str, bams: &[String]) -> Result<()> {
        let skip: HashSet<(String, Chain)> = cs::load(strict)?.into_keys().collect();
        let rt = read(ranked)?;
        let mut t: IndexMap<&str, (&str, Vec<Iv>, Vec<&str>, i64)> = IndexMap::default();
        for l in rt.split_inclusive('\n') {
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() > 8, "{ranked}: short line {l}");
            let x = t.entry(cs::tid(f[8])?).or_insert((f[0], Vec::new(), Vec::new(), 0));
            x.2.push(l);
            if f[2] == "exon" {
                x.1.push((int(f[3])? - 1, int(f[4])?));
            } else {
                let r = rustle::whole_attr(f[8], "oneread_rank").filter(|r| r.bytes().all(|c| c.is_ascii_digit())).ok_or_else(|| anyhow!("no oneread_rank: {l}"))?;
                x.3 = int(r)?;
            }
        }
        let top = 0.2 * t.len() as f64;
        let mut cand: IndexMap<(&str, Chain), &Vec<&str>> = IndexMap::default();
        for (c, e, lines, rank) in t.values_mut() {
            e.sort_unstable();
            let k = (*c, chain(e));
            ensure!(!k.1.is_empty(), "{ranked}: a single-exon model");
            if *rank as f64 <= top && !skip.contains(&(k.0.to_string(), k.1.clone())) {
                cand.insert(k, lines);
            }
        }
        let mut per: HashMap<&str, HashSet<&Chain>> = HashMap::default();
        cand.keys().for_each(|(c, ch)| {
            per.entry(c).or_default().insert(ch);
        });
        let mut seen: HashSet<(&str, &Chain)> = HashSet::default();
        for b in bams {
            let contigs: Vec<String> = bam_contigs(b)?.into_iter().filter(|c| per.contains_key(c.as_str())).collect();
            let found: Result<Vec<Vec<&Chain>>> = pool(8)?.install(|| {
                contigs
                    .par_iter()
                    .map(|c| {
                        let (w, mut o) = (&per[c.as_str()], HashSet::default());
                        scan(b, c, |r| {
                            if let Some(x) = primary_chain(r)?.and_then(|ch| w.get(&ch).copied()) {
                                o.insert(x);
                            }
                            Ok(())
                        })?;
                        Ok(o.into_iter().collect())
                    })
                    .collect()
            });
            for (c, v) in contigs.iter().zip(found?) {
                let c = *per.get_key_value(c.as_str()).unwrap().0;
                seen.extend(v.into_iter().map(|ch| (c, ch)));
            }
        }
        let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
        for (k, lines) in &cand {
            if seen.contains(&(k.0, &k.1)) {
                for l in lines.iter() {
                    if is_tx(l) {
                        writeln!(w, "{} oneread_promoted \"1\";", l.trim_end())?;
                    } else {
                        w.write_all(l.as_bytes())?;
                    }
                }
            }
        }
        w.flush()?;
        println!("{} one-read chains promoted of {} in the best 20% of the ranking ({} partner libraries)", seen.len(), cand.len(), bams.len());
        Ok(())
    }

    // ---- tools/ranked_list.py ----
    type Key = (String, String, Chain);
    struct Block<'a> {
        key: (&'a str, &'a str, &'a str),
        head: Option<&'a str>,
        rest: Vec<&'a str>,
    }
    /// transcripts of a GTF in file order, keyed (contig, strand, id); only those with a transcript line
    fn blocks(text: &str) -> Vec<Block<'_>> {
        let mut by: IndexMap<(&str, &str, &str), Block> = IndexMap::default();
        for line in text.split_inclusive('\n').filter(|l| !l.starts_with('#')) {
            let c: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
            if c.len() < 9 {
                continue;
            }
            let Some(i) = c[8].find("transcript_id \"") else { continue };
            let Some(n) = c[8][i + 15..].find('"') else { continue };
            let key = (c[0], c[6], &c[8][i + 15..i + 15 + n]);
            let b = by.entry(key).or_insert(Block { key, head: None, rest: Vec::new() });
            if c[2] == "transcript" { b.head = Some(line) } else { b.rest.push(line) }
        }
        by.into_values().filter(|b| b.head.is_some()).collect()
    }
    fn block_chain(b: &Block) -> Result<Key> {
        let mut ex = Vec::new();
        for l in &b.rest {
            let c: Vec<&str> = l.split('\t').collect();
            if c[2] == "exon" {
                ex.push((int(c[3])?, int(c[4])?));
            }
        }
        ex.sort_unstable();
        Ok((b.key.0.to_string(), b.key.1.to_string(), ex.windows(2).map(|w| (w[0].1, w[1].0 - 1)).collect()))
    }
    /// the scripts' `number`: the value of `NAME "..."` as a float, 0 when absent or not a number
    fn number(line: &str, name: &str) -> f64 {
        let pat = format!("{name} \"");
        let mut at = 0;
        while let Some(p) = line[at..].find(&pat) {
            let a = at + p + pat.len();
            if !line[..at + p].chars().next_back().is_some_and(|c| c.is_alphanumeric() || c == '_') {
                return line[a..].find('"').and_then(|n| line[a..a + n].trim().parse().ok()).unwrap_or(0.0);
            }
            at += p + 1;
        }
        0.0
    }
    fn tag(line: &str, tier: u8, rank: usize, sensitive: bool) -> String {
        format!("{} list_tier \"{tier}\"; list_rank \"{rank}\";{}\n", line.trim_end_matches('\n').trim_end(), if sensitive { " list_sensitive \"1\";" } else { "" })
    }
    /// multi-exon rows of the dropped-transcript tables: chain -> (table, reads, transcript line, exon lines); the first table wins a chain
    fn table_tail(paths: &[&str]) -> Result<HashMap<Key, (usize, i64, String, Vec<String>)>> {
        let mut best: HashMap<Key, (usize, i64, String, Vec<String>)> = HashMap::default();
        for (n, path) in paths.iter().enumerate() {
            for line in read(path)?.split_inclusive('\n') {
                let c: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
                if c.len() < 6 || c[0] == "transcript" || !c[3].contains(',') {
                    continue;
                }
                let mut ex: Vec<Iv> = c[3].split(',').map(|x| x.split_once('-').ok_or_else(|| anyhow!("{path}: exons {x}")).and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect::<Result<_>>()?;
                ex.sort_unstable();
                let key: Key = (c[1].to_string(), c[2].to_string(), ex.windows(2).map(|w| (w[0].1, w[1].0 - 1)).collect());
                let reads = int(c[4])?;
                if best.get(&key).is_some_and(|b| b.0 < n || b.1 >= reads) {
                    continue;
                }
                let tid = format!("{}{}", c[0], if n == 0 { ".tail" } else { ".tail.f1" });
                let attr = format!("gene_id \"{tid}\"; transcript_id \"{tid}\";");
                let head = format!("{}\trustle\ttranscript\t{}\t{}\t.\t{}\t.\t{attr} reads \"{reads}\"; dropped_by \"{}\";{}\n", c[1], ex[0].0, ex[ex.len() - 1].1, c[2], c[5], if n > 0 { " dropped_run \"floor1\";" } else { "" });
                let body = ex.iter().enumerate().map(|(i, (a, b))| format!("{}\trustle\texon\t{a}\t{b}\t.\t{}\t.\t{attr} exon_number \"{}\";\n", c[1], c[2], i + 1)).collect();
                best.insert(key, (n, reads, head, body));
            }
        }
        Ok(best)
    }
    pub fn ranked_list(final_gtf: &str, ranked: &str, out: &str, tail_tables: Option<&str>, tail: Option<&str>) -> Result<()> {
        ensure!(tail.is_none() || tail_tables.is_none(), "ranked-list: --tail and --tail-tables exclude each other");
        let tt = tail.map(read).transpose()?.unwrap_or_default();
        let (ft, rt) = (read(final_gtf)?, read(ranked)?);
        let (t1, t2) = (blocks(&ft), blocks(&rt));
        ensure!(!t1.is_empty(), "ranked_list: no transcript line in {final_gtf}");
        let mut have: HashSet<Key> = t1.iter().map(block_chain).collect::<Result<_>>()?;
        let by = |t: &[&Block], name: &str| {
            let mut o: Vec<usize> = (0..t.len()).collect();
            let v: Vec<f64> = t.iter().map(|b| number(b.head.unwrap(), name)).collect();
            o.sort_by(|a, b| v[*b].total_cmp(&v[*a])); // stable: ties keep the file's order
            o
        };
        let all1: Vec<&Block> = t1.iter().collect();
        let first = by(&all1, "reads");
        let mut extra: Vec<&Block> = Vec::new();
        let mut extra_chains = Vec::new();
        for b in &t2 {
            let c = block_chain(b)?;
            if !have.contains(&c) {
                extra.push(b);
                extra_chains.push(c);
            }
        }
        let second = by(&extra, "oneread_score");
        let n_sens = (0.1 * second.len() as f64) as usize;
        let mut third: Vec<(Key, (usize, i64, String, Vec<String>))> = Vec::new();
        // --tail: the multi-exon chains of one more assembly that neither earlier tier holds, most reads first
        let (t3, mut third_gtf) = (blocks(&tt), Vec::new());
        if tail.is_some() {
            let mut seen: HashSet<Key> = have.iter().cloned().chain(extra_chains.iter().cloned()).collect();
            for b in &t3 {
                let c = block_chain(b)?;
                if !c.2.is_empty() && seen.insert(c) {
                    third_gtf.push(b);
                }
            }
            third_gtf = by(&third_gtf, "reads").into_iter().map(|i| third_gtf[i]).collect();
        }
        if let Some(t) = tail_tables {
            have.extend(extra_chains);
            third = table_tail(&t.split(',').collect::<Vec<_>>())?.into_iter().filter(|r| !have.contains(&r.0)).collect();
            third.sort_by(|a, b| (b.1 .1, &a.0).cmp(&(a.1 .1, &b.0)));
        }
        let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
        writeln!(w, "# ranked list (tools/ranked_list.py): tier 1 = {} transcripts of the default output by reads; tier 2 = {} one-read chains by oneread_score; list_sensitive = tier 1 + the best {n_sens} of tier 2", first.len(), second.len())?;
        let mut rank = 0;
        for (tier, order, t) in [(1u8, &first, &all1), (2, &second, &extra)] {
            for (j, i) in order.iter().enumerate() {
                rank += 1;
                w.write_all(tag(t[*i].head.unwrap(), tier, rank, tier == 1 || j < n_sens).as_bytes())?;
                t[*i].rest.iter().try_for_each(|l| w.write_all(l.as_bytes()))?;
            }
        }
        // a second assembly reuses transcript ids of the first: tier 3 gets its own (".tail")
        let rename = |l: &str| match l.find("transcript_id \"").and_then(|i| l[i + 15..].find('"').map(|n| i + 15 + n)) {
            Some(e) => format!("{}.tail{}", &l[..e], &l[e..]),
            None => l.to_string(),
        };
        for b in &third_gtf {
            rank += 1;
            w.write_all(tag(&rename(b.head.unwrap()), 3, rank, false).as_bytes())?;
            b.rest.iter().try_for_each(|l| w.write_all(rename(l).as_bytes()))?;
        }
        for (_, (_, _, head, body)) in &third {
            rank += 1;
            w.write_all(tag(head, 3, rank, false).as_bytes())?;
            body.iter().try_for_each(|l| w.write_all(l.as_bytes()))?;
        }
        w.flush()?;
        println!("{} transcripts in tier 1, {} one-read chains in tier 2 ({} already in tier 1), sensitive cut = tier 1 + {n_sens}{}", first.len(), second.len(), t2.len() - extra.len(), if tail_tables.is_some() { format!(", {} dropped chains of the tables in tier 3", third.len()) } else if tail.is_some() { format!(", {} rule-dropped chains in tier 3", third_gtf.len()) } else { String::new() });
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn the_read_tests_and_the_numpy_parts_follow_the_scripts() {
            // the matrix product: kernel order for the rows in fours, fused chain for a share's last rows, shares per thread
            let cols: Vec<Vec<f64>> = (0..5).map(|j| (0..6).map(|i| 0.1 + (i * 7 + j * 3) as f64 / 9.0).collect()).collect();
            let w = [0.3, -1.7, 2.9, 0.7, -0.11];
            let kern = |i: usize| cols[3][i].mul_add(w[3], cols[2][i].mul_add(w[2], cols[0][i].mul_add(w[0], cols[1][i] * w[1]))) + cols[4][i] * w[4];
            let chain = |i: usize| (0..5).fold(0.0, |t, j| cols[j][i].mul_add(w[j], t));
            assert_eq!(blas_gemv(&cols, &w, 72), [kern(0), kern(1), kern(2), kern(3), chain(4), chain(5)]); // small: one share
            let big: Vec<Vec<f64>> = (0..5).map(|j| (0..2000).map(|i| cols[j][i % 6] + i as f64).collect()).collect();
            let (one, two) = (blas_gemv(&big, &w, 1), blas_gemv(&big, &w, 3)); // shares of 667, 667, 666: rows 664-666, 1331-1333, 1998-1999 chained
            let ch = |i: usize| (0..5).fold(0.0, |t, j| big[j][i].mul_add(w[j], t));
            assert!([664, 665, 666, 1331, 1332, 1333, 1998, 1999].iter().all(|&i| two[i] == ch(i)) && (0..664).all(|i| two[i] == one[i]));
            // oneread.py --selftest
            let c: Chain = vec![(10, 20), (30, 40), (50, 60)];
            let (main_iso, tail, head): (Chain, Chain, Chain) = (vec![(10, 20), (30, 60)], vec![(30, 40), (50, 60)], vec![(10, 20), (30, 40)]);
            fn m<'a>(v: &[(&'a Chain, u64)]) -> HashMap<&'a Chain, u64> {
                v.iter().copied().collect()
            }
            assert!(run(&[(30, 40)], &c) && !run(&main_iso, &c));
            assert!(junction_ok(&c, &m(&[(&c, 1), (&tail, 1), (&head, 1), (&main_iso, 5)])));
            assert!(!junction_ok(&c, &m(&[(&c, 2)]))); // two full reads
            assert!(!junction_ok(&c, &m(&[(&c, 1), (&vec![(10, 20)], 3), (&vec![(30, 40)], 1)]))); // last junction only in the full read
            let longer: Chain = [&[(5, 8)][..], &c].concat();
            assert!(!junction_ok(&c, &m(&[(&c, 1), (&tail, 1), (&head, 1), (&main_iso, 5), (&longer, 1)]))); // a longer read contains it
            assert!(!junction_ok(&c, &m(&[(&c, 1), (&head, 1), (&tail, 1), (&main_iso, 60)]))); // junction 1: 2 of 62 colinear
            // one_read_loci.py --selftest
            assert!(clean_ok(&c, &m(&[(&c, 1), (&tail, 3)]), &[]) && !clean_ok(&c, &m(&[(&c, 2)]), &[]));
            assert!(!clean_ok(&c, &m(&[(&c, 1), (&vec![(10, 20), (30, 45)], 1)]), &[]) && !clean_ok(&c, &m(&[(&c, 1), (&longer, 1)]), &[]));
            let over: Chain = [&c[..], &[(70, 80)]].concat();
            assert!(!clean_ok(&c, &m(&[(&c, 1)]), &[&over]) && clean_ok(&c, &m(&[(&c, 1)]), &[&tail]));
            // numpy: sum, quantile
            let x: Vec<f64> = (0..300).map(|i| 0.1 * i as f64).collect();
            assert_eq!(psum(&x), 4485.0); // numpy.sum(0.1 * numpy.arange(300))
            // oneread_cut.py --selftest
            let g = |t: &str, ex: &[(i64, i64)], a: &str| format!("c\tR\ttranscript\t{}\t{}\t.\t+\t.\ttranscript_id \"{t}\";{a}\n", ex[0].0, ex[ex.len() - 1].1) + &ex.iter().map(|(x, y)| format!("c\tR\texon\t{x}\t{y}\t.\t+\t.\ttranscript_id \"{t}\";\n")).collect::<String>();
            let (o, r) = (g("a", &[(1, 10), (20, 30)], "") + &g("b", &[(1, 10), (25, 30)], "") + &g("c", &[(1, 10), (26, 30)], ""), g("x", &[(1, 10), (20, 30)], " oneread_score \"0.2\";") + &g("y", &[(1, 10), (25, 30)], " oneread_score \"0.1\";"));
            let (ob, rb) = (cut_blocks(&o).unwrap(), cut_blocks(&r).unwrap());
            let k = cut_keep(&ob, &rb, 0.15).unwrap();
            assert!(k.len() == 1 && k[0].0 == "c\tR\ttranscript\t1\t30\t.\t+\t.\ttranscript_id \"a\"; oneread_score \"0.200\";\n" && k[0].1.len() == 2);
            // multicopy_rescue.py: a place is taken when a merged span of that strand reaches it
            let sp = spans("c\tR\ttranscript\t100\t200\t.\t+\t.\tx\nc\tR\ttranscript\t150\t300\t.\t+\t.\tx\nc\tR\ttranscript\t500\t600\t.\t-\t.\tx\n").unwrap();
            assert_eq!(sp[&("c".to_string(), "+".to_string())], [(100, 300)]);
            assert!(occupied(&sp, "c", "+", 300, 400) && !occupied(&sp, "c", "+", 301, 400) && !occupied(&sp, "c", "+", 10, 99) && occupied(&sp, "c", "+", 10, 100));
            assert!(!occupied(&sp, "c", "-", 100, 300) && !occupied(&sp, "d", "+", 100, 300) && occupied(&sp, "c", "-", 550, 560));
            assert_eq!([pyrepr(0.00005), pyrepr(1e16), pyrepr(0.0001), pyrepr(-2.5), pyrepr(1.5e-7)], ["5e-05", "1e+16", "0.0001", "-2.5", "1.5e-07"]);
            assert_eq!(solve(vec![vec![0.0, 2.0], vec![4.0, 1.0]], vec![2.0, 6.0]).unwrap(), [1.25, 1.0]);
            assert_eq!(deciles(&[1.0, 2.0, 3.0, 4.0]), [1.3, 1.6, 1.9000000000000001, 2.2, 2.5, 2.8, 3.1, 3.4000000000000004, 3.7]);
            assert_eq!(tid_suffix("gene_id \"g\"; transcript_id \"t\"; x", ".oneread"), "gene_id \"g\"; transcript_id \"t.oneread\"; x");
            assert_eq!((number("a reads \"7\"; oneread_reads \"9\";", "reads"), number("oneread_reads \"9\";", "reads")), (7.0, 0.0));
        }
    }
}

/// tools/orient_reads.py in Rust (user goal 2026-12-11). Same bytes out on stdout and stderr.
/// shortcut: a FASTQ with \r\n line ends keeps its \r here (Python's text mode drops it); convert such a file first.
mod orient_reads {
    use anyhow::Result;
    use std::io::{BufRead, Write};
    const WINDOW: usize = 200;
    const MIN_A: usize = 15;

    /// -> (start of the last polyA run in the last WINDOW bases, its A count), or (None, 0).
    /// A run is the script's `(?:A{6,}[^A]?)+`: stretches of >= 6 A with single other bases between them.
    fn tail(seq: &[u8]) -> (Option<usize>, usize) {
        let n = seq.len();
        let mut best = (None, 0usize);
        let mut p = n.saturating_sub(WINDOW);
        while p < n {
            let (mut q, mut count, mut matched) = (p, 0usize, false);
            loop {
                let mut r = q;
                while r < n && seq[r] == b'A' {
                    r += 1;
                }
                if r - q < 6 {
                    break;
                }
                count += r - q;
                matched = true;
                q = if r < n { r + 1 } else { r }; // the optional other base
            }
            if matched {
                if count >= MIN_A {
                    best = (Some(p), count);
                }
                p = q;
            } else {
                p += 1;
            }
        }
        let (mut s, mut cnt) = best;
        while let Some(sv) = s.filter(|&v| v > 0) {
            // a tail longer than the window, or broken by a read error: follow it leftwards
            let mut j = sv;
            while j > 0 && sv - j < 2 && seq[j - 1] != b'A' {
                j -= 1; // up to two other bases inside the tail
            }
            let mut k = j;
            while k > 0 && seq[k - 1] == b'A' {
                k -= 1;
            }
            if j - k < 6 {
                break;
            }
            cnt += j - k;
            s = Some(k);
        }
        (s, cnt)
    }

    /// -> (sequence, qualities, 0 forward | 1 reversed | 2 none | 3 both)
    pub fn orient(seq: &[u8], qual: &[u8]) -> (Vec<u8>, Vec<u8>, usize) {
        let up = seq.to_ascii_uppercase();
        let rc: Vec<u8> = up
            .iter()
            .rev()
            .map(|&c| match c {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                o => o,
            })
            .collect();
        let ((f, fnum), (r, rnum)) = (tail(&up), tail(&rc));
        if fnum > 0 && rnum > 0 && fnum.abs_diff(rnum) < 5 {
            return (seq.to_vec(), qual.to_vec(), 3);
        }
        if fnum > rnum {
            let f = f.unwrap_or(0);
            return (seq[..f.min(seq.len())].to_vec(), qual[..f.min(qual.len())].to_vec(), 0);
        }
        if rnum > 0 {
            let r = r.unwrap_or(0);
            let q: Vec<u8> = qual.iter().rev().take(r).copied().collect();
            return (rc[..r.min(rc.len())].to_vec(), q, 1);
        }
        (seq.to_vec(), qual.to_vec(), 2)
    }

    pub fn run() -> Result<()> {
        let stdin = std::io::stdin();
        let mut rd = stdin.lock();
        let mut w = std::io::BufWriter::with_capacity(1 << 20, std::io::stdout().lock());
        let (mut h, mut s, mut plus, mut q) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut n = [0u64; 4];
        let strip = |v: &mut Vec<u8>| {
            while v.last() == Some(&b'\n') {
                v.pop();
            }
        };
        loop {
            h.clear();
            if rd.read_until(b'\n', &mut h)? == 0 {
                break;
            }
            s.clear();
            rd.read_until(b'\n', &mut s)?;
            plus.clear();
            rd.read_until(b'\n', &mut plus)?;
            q.clear();
            rd.read_until(b'\n', &mut q)?;
            strip(&mut s);
            strip(&mut q);
            let (mut s2, mut q2, k) = orient(&s, &q);
            n[k] += 1;
            if s2.is_empty() {
                s2 = b"N".to_vec();
                q2 = b"!".to_vec();
            }
            w.write_all(&h)?;
            w.write_all(&s2)?;
            w.write_all(b"\n+\n")?;
            w.write_all(&q2)?;
            w.write_all(b"\n")?;
        }
        w.flush()?;
        eprintln!(
            "[orient_reads] {} reads: tail cut, kept as read {}; tail cut, reverse-complemented {}; no tail found {}; tail at both ends, left alone {}",
            n.iter().sum::<u64>(), n[0], n[1], n[2], n[3]
        );
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn orient_follows_the_script() {
            let mut x = 3u64;
            let body: Vec<u8> = (0..900)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"CGT"[(x >> 33) as usize % 3] // no A: no run of the body's own can be mistaken for a tail
                })
                .collect();
            let primer = b"GTACTCTGCGTTGATACCACTGCTT";
            let raw = [&b"AAGCAGTGGTATCAACGCAGAGTACATGGG"[..], &body, &[b'A'; 30], primer].concat();
            let q: Vec<u8> = (0..raw.len()).map(|i| 33 + (i % 40) as u8).collect();
            let (s, ql, k) = orient(&raw, &q);
            assert!(k == 0 && s.ends_with(&body) && ql == q[..s.len()]);
            // the reversed molecule gives the same read
            let rc: Vec<u8> = raw.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', o => o }).collect();
            let qr: Vec<u8> = q.iter().rev().copied().collect();
            assert_eq!(orient(&rc, &qr), (s.clone(), ql.clone(), 1));
            // errors in the tail
            let noisy = [&body[..], b"AAAAAAAGAAAAAAACAAAAAAATAAAAAA", primer].concat();
            assert_eq!(orient(&noisy, &vec![b'I'; noisy.len()]).0, body);
            assert_eq!(orient(&body, &[b'I'; 900]).2, 2);
            let both = [&[b'T'; 20][..], &body, &[b'A'; 20]].concat();
            assert_eq!(orient(&both, &vec![b'I'; both.len()]).2, 3);
            // a run far from the end is not a tail
            let inner = [&body[..400], &[b'A'; 25], &body[400..]].concat();
            assert_eq!(orient(&inner, &vec![b'I'; inner.len()]).2, 2);
            // a tail longer than the window
            let long = [&body[..], &[b'A'; 150], b"GC", &[b'A'; 150], primer].concat();
            assert_eq!(orient(&long, &vec![b'I'; long.len()]).0, body);
        }
    }
}

mod gff_to_gtf {
    use anyhow::{Context, Result};
    use rustle::types::HashMap;
    use std::io::{BufRead, BufReader, Write};

    pub fn run(src: &str, chrom: &str, out: &str) -> Result<()> {
        let file = std::fs::File::open(src).with_context(|| format!("opening {src}"))?;
        let reader: Box<dyn BufRead> = if src.ends_with(".gz") {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
        } else {
            Box::new(BufReader::new(file))
        };

        let mut exons: HashMap<String, Vec<(u64, u64, String, String)>> = HashMap::default();
        let mut order: Vec<String> = Vec::new();
        let mut info: HashMap<String, (String, String)> = HashMap::default();
        // gene / pseudogene features: an exon whose Parent is one of these (a pseudogene with no transcript) is its own
        // transcript of that gene; it used to get gene_id "" and locus-bed merged all of them into one locus
        let mut genes: HashMap<String, String> = HashMap::default();

        for line in reader.lines() {
            let line = line?;
            if line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 9 || f[0] != chrom {
                continue;
            }
            let a: HashMap<&str, &str> = rustle::attr_pairs(f[8]).1.into_iter().collect();
            if f[2] == "exon" {
                let (Ok(s), Ok(e)) = (f[3].parse::<u64>(), f[4].parse::<u64>()) else {
                    continue;
                };
                for pid in a.get("Parent").copied().unwrap_or("").split(',') {
                    if pid.is_empty() {
                        continue;
                    }
                    let v = exons.entry(pid.to_string()).or_insert_with(|| {
                        order.push(pid.to_string());
                        Vec::new()
                    });
                    v.push((s, e, f[1].to_string(), f[6].to_string()));
                }
            } else if let Some(id) = a.get("ID") {
                if matches!(f[2], "gene" | "pseudogene") {
                    let name = a.get("gene").or_else(|| a.get("Name")).copied().unwrap_or("");
                    genes.insert(id.to_string(), name.to_string());
                } else if !matches!(f[2], "CDS" | "region") {
                    let gene = a
                        .get("gene")
                        .or_else(|| a.get("Name"))
                        .copied()
                        .unwrap_or("");
                    info.insert(
                        id.to_string(),
                        (
                            a.get("Parent").copied().unwrap_or("").to_string(),
                            gene.to_string(),
                        ),
                    );
                }
            }
        }

        let mut fo = std::io::BufWriter::new(
            std::fs::File::create(out).with_context(|| format!("creating {out}"))?,
        );
        let mut n = 0usize;
        for tid in &order {
            let ex = exons.get_mut(tid).expect("ordered id must have exons");
            ex.sort();
            let (gid, gname) = match (info.get(tid), genes.get(tid)) {
                (Some(i), _) => i.clone(),
                (None, Some(name)) => (tid.clone(), name.clone()),
                (None, None) => Default::default(),
            };
            let (src_f, strand) = (ex[0].2.clone(), ex[0].3.clone());
            let at = format!("transcript_id \"{tid}\"; gene_id \"{gid}\"; gene_name \"{gname}\"");
            writeln!(
                fo,
                "{chrom}\t{src_f}\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at}",
                ex[0].0,
                ex[ex.len() - 1].1
            )?;
            for (i, (s, e, _, _)) in ex.iter().enumerate() {
                writeln!(
                    fo,
                    "{chrom}\t{src_f}\texon\t{s}\t{e}\t.\t{strand}\t.\t{at}; exon_number \"{}\";",
                    i + 1
                )?;
            }
            n += 1;
        }
        fo.flush()?;
        eprintln!("{chrom}: {n} transcripts");
        Ok(())
    }
}

mod locus_bed {
    use anyhow::{Context, Result};
    use rustle::types::HashMap;
    use std::io::{BufRead, BufReader, Write};

    type Locus = (String, i64, i64, String, u64, u32);

    use rustle::whole_attr as attr;

    fn loci(path: &str) -> Result<(Vec<String>, HashMap<String, Locus>)> {
        let f = std::fs::File::open(path).with_context(|| format!("opening {path}"))?;
        let mut tx: HashMap<String, Vec<(String, i64, i64, String)>> = HashMap::default();
        let mut gene_of: HashMap<String, String> = HashMap::default();
        let mut reads_of: HashMap<String, u64> = HashMap::default();
        let mut tx_order: Vec<String> = Vec::new();
        for line in BufReader::new(f).lines() {
            let line = line?;
            if line.starts_with('#') {
                continue;
            }
            let fs: Vec<&str> = line.split('\t').collect();
            if fs.len() < 9 {
                continue;
            }
            let Some(t) = attr(fs[8], "transcript_id") else {
                continue;
            };
            if let Some(g) = attr(fs[8], "gene_id").filter(|g| !g.is_empty()) {
                gene_of
                    .entry(t.to_string())
                    .or_insert_with(|| g.to_string());
            }
            if let Some(r) = attr(fs[8], "reads").and_then(|v| v.parse::<u64>().ok()) {
                let e = reads_of.entry(t.to_string()).or_insert(0);
                *e = (*e).max(r);
            }
            if fs[2] == "exon" {
                let (Ok(a), Ok(b)) = (fs[3].parse::<i64>(), fs[4].parse::<i64>()) else {
                    continue;
                };
                tx.entry(t.to_string())
                    .or_insert_with(|| {
                        tx_order.push(t.to_string());
                        Vec::new()
                    })
                    .push((fs[0].to_string(), a - 1, b, fs[6].to_string()));
            }
        }
        let mut order: Vec<String> = Vec::new();
        let mut out: HashMap<String, Locus> = HashMap::default();
        for t in &tx_order {
            let ex = tx.get_mut(t).expect("ordered tid must have exons");
            ex.sort_by_key(|x| x.1);
            let g = gene_of.get(t).cloned().unwrap_or_else(|| t.clone());
            let (c, s, e, st) = (
                ex[0].0.clone(),
                ex[0].1,
                ex[ex.len() - 1].2,
                ex[0].3.clone(),
            );
            let r = reads_of.get(t).copied().unwrap_or(0);
            match out.get_mut(&g) {
                Some(v) => {
                    v.1 = v.1.min(s);
                    v.2 = v.2.max(e);
                    v.4 += r;
                    v.5 += 1;
                }
                None => {
                    order.push(g.clone());
                    out.insert(g, (c, s, e, st, r, 1));
                }
            }
        }
        Ok((order, out))
    }

    fn write_bed(order: &[String], d: &HashMap<String, Locus>, path: &str) -> Result<()> {
        let mut rows: Vec<(&String, &Locus)> = order.iter().map(|g| (g, &d[g])).collect();
        rows.sort_by(|a, b| a.1 .0.cmp(&b.1 .0).then(a.1 .1.cmp(&b.1 .1)));
        let mut fo = std::io::BufWriter::new(std::fs::File::create(path)?);
        for (g, (c, s, e, st, r, _)) in rows {
            let strand = if st == "+" || st == "-" {
                st.as_str()
            } else {
                "."
            };
            writeln!(fo, "{c}\t{s}\t{e}\t{g}\t{}\t{strand}", (*r).min(1000))?;
        }
        fo.flush()?;
        Ok(())
    }

    pub fn run(pred: &str, out: &str, refgtf: Option<&str>, min_ov: f64) -> Result<()> {
        let (porder, p) = loci(pred)?;
        write_bed(&porder, &p, &format!("{out}.loci.bed"))?;
        eprintln!("  {} predicted loci -> {out}.loci.bed", p.len());
        if refgtf.is_none() {
            return Ok(());
        }
        let refgtf = refgtf.unwrap();
        let (rorder, r) = loci(refgtf)?;
        write_bed(&rorder, &r, &format!("{out}.ref_loci.bed"))?;
        eprintln!("  {} annotated loci -> {out}.ref_loci.bed", r.len());

        let mut bych: HashMap<&str, Vec<&String>> = HashMap::default();
        for g in &rorder {
            bych.entry(r[g].0.as_str()).or_default().push(g);
        }
        let mut cands: Vec<(f64, &String, &String)> = Vec::new();
        for pg in &porder {
            let pv = &p[pg];
            for rg in bych.get(pv.0.as_str()).map(|v| v.as_slice()).unwrap_or(&[]) {
                let rv = &r[*rg];
                let ov = pv.2.min(rv.2) - pv.1.max(rv.1);
                if ov <= 0 {
                    continue;
                }
                let rec = (ov as f64 / (pv.2 - pv.1).max(1) as f64)
                    .min(ov as f64 / (rv.2 - rv.1).max(1) as f64);
                if rec >= min_ov {
                    cands.push((rec, pg, rg));
                }
            }
        }
        cands.sort_by(|a, b| {
            b.0.partial_cmp(&a.0)
                .unwrap()
                .then(a.1.cmp(b.1))
                .then(a.2.cmp(b.2))
        });
        let (mut usedp, mut usedr) = (
            rustle::types::HashSet::default(),
            rustle::types::HashSet::default(),
        );
        let mut pairs: Vec<(&String, &String, f64)> = Vec::new();
        for (rec, pg, rg) in &cands {
            if usedp.contains(*pg) || usedr.contains(*rg) {
                continue;
            }
            usedp.insert(*pg);
            usedr.insert(*rg);
            pairs.push((pg, rg, *rec));
        }

        let mut fo =
            std::io::BufWriter::new(std::fs::File::create(format!("{out}.locus_match.tsv"))?);
        writeln!(fo, "pred_locus\tref_locus\tchrom\tpred_start\tpred_end\tref_start\tref_end\tpred_span\tref_span\tsize_ratio\trecip_overlap\tpred_reads\tpred_n_tx")?;
        pairs.sort_by(|a, b| a.0.cmp(b.0));
        let mut ratios: Vec<f64> = Vec::new();
        for (pg, rg, rec) in &pairs {
            let (pc, ps, pe, _, pr, pn) = &p[*pg];
            let (_, rs, re_, _, _, _) = &r[*rg];
            let (psp, rsp) = (pe - ps, re_ - rs);
            let ratio = if rsp != 0 {
                psp as f64 / rsp as f64
            } else {
                f64::NAN
            };
            ratios.push(ratio);
            writeln!(fo, "{pg}\t{rg}\t{pc}\t{ps}\t{pe}\t{rs}\t{re_}\t{psp}\t{rsp}\t{ratio:.4}\t{rec:.4}\t{pr}\t{pn}")?;
        }
        fo.flush()?;
        ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let n = ratios.len();
        let within = |lo: f64, hi: f64| ratios.iter().filter(|&&x| x >= lo && x <= hi).count();
        println!(
            "\n  GREEDY one-to-one matching (evaluation only), min reciprocal overlap {min_ov}"
        );
        println!(
            "    matched pairs            : {n}  of {} predicted / {} annotated",
            p.len(),
            r.len()
        );
        println!(
            "    predicted loci unmatched : {}    annotated loci unmatched: {}",
            p.len() - n,
            r.len() - n
        );
        if n > 0 {
            println!(
                "    size ratio pred/ref      : median {:.3}  q25 {:.3}  q75 {:.3}",
                ratios[n / 2],
                ratios[n / 4],
                ratios[3 * n / 4]
            );
            for (lo, hi) in [(0.9, 1.1), (0.8, 1.25), (0.5, 2.0)] {
                let w = within(lo, hi);
                println!(
                    "      within [{lo},{hi}]        : {w} ({:.1}%)",
                    100.0 * w as f64 / n as f64
                );
            }
        }
        println!("    -> {out}.locus_match.tsv");
        Ok(())
    }
}

mod mcl_port {
    use rustle::types::HashMap;

    #[derive(Clone)]
    struct Csc {
        n: usize,
        indptr: Vec<usize>,
        indices: Vec<usize>,
        data: Vec<f64>,
    }

    impl Csc {
        fn from_coo(n: usize, rows: &[usize], cols: &[usize], vals: &[f64]) -> Self {
            let mut per_col: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
            for k in 0..rows.len() {
                per_col[cols[k]].push((rows[k], vals[k]));
            }
            let (mut indptr, mut indices, mut data) = (vec![0usize; n + 1], Vec::new(), Vec::new());
            for j in 0..n {
                let col = &mut per_col[j];
                col.sort_by_key(|e| e.0);
                let mut k = 0;
                while k < col.len() {
                    let (i, mut v) = col[k];
                    let mut m = k + 1;
                    while m < col.len() && col[m].0 == i {
                        v += col[m].1;
                        m += 1;
                    }
                    indices.push(i);
                    data.push(v);
                    k = m;
                }
                indptr[j + 1] = indices.len();
            }
            Csc {
                n,
                indptr,
                indices,
                data,
            }
        }

        fn matmul(&self, b: &Csc) -> Csc {
            let n = self.n;
            let mut sums = vec![0.0f64; n];
            let mut next = vec![usize::MAX; n];
            const HEAD_END: usize = usize::MAX - 1;
            let (mut indptr, mut indices, mut data) = (vec![0usize; n + 1], Vec::new(), Vec::new());
            for j in 0..n {
                let mut head = HEAD_END;
                let mut length = 0usize;
                for kk in b.indptr[j]..b.indptr[j + 1] {
                    let k = b.indices[kk];
                    let v = b.data[kk];
                    for ii in self.indptr[k]..self.indptr[k + 1] {
                        let i = self.indices[ii];
                        sums[i] += v * self.data[ii];
                        if next[i] == usize::MAX {
                            next[i] = head;
                            head = i;
                            length += 1;
                        }
                    }
                }
                for _ in 0..length {
                    if sums[head] != 0.0 {
                        indices.push(head);
                        data.push(sums[head]);
                    }
                    let temp = head;
                    head = next[head];
                    next[temp] = usize::MAX;
                    sums[temp] = 0.0;
                }
                indptr[j + 1] = indices.len();
            }
            Csc {
                n,
                indptr,
                indices,
                data,
            }
        }

        fn norm(&self) -> Csc {
            let n = self.n;
            let mut inv = vec![0.0f64; n];
            for j in 0..n {
                let mut s = 0.0f64;
                for kk in self.indptr[j]..self.indptr[j + 1] {
                    s += self.data[kk];
                }
                if s == 0.0 {
                    s = 1.0;
                }
                inv[j] = 1.0 / s;
            }
            let (mut indptr, mut indices, mut data) = (vec![0usize; n + 1], Vec::new(), Vec::new());
            for j in 0..n {
                let s = self.indptr[j];
                let e = self.indptr[j + 1];
                for kk in (s..e).rev() {
                    let v = inv[j] * self.data[kk];
                    if v != 0.0 {
                        indices.push(self.indices[kk]);
                        data.push(v);
                    }
                }
                indptr[j + 1] = indices.len();
            }
            Csc {
                n,
                indptr,
                indices,
                data,
            }
        }

        fn diff_stats(&self, m: &Csc) -> (bool, f64) {
            let mut any = false;
            let mut mx = 0.0f64;
            let mut row: HashMap<usize, f64> = HashMap::default();
            for j in 0..self.n {
                row.clear();
                for kk in self.indptr[j]..self.indptr[j + 1] {
                    *row.entry(self.indices[kk]).or_insert(0.0) += self.data[kk];
                }
                for kk in m.indptr[j]..m.indptr[j + 1] {
                    *row.entry(m.indices[kk]).or_insert(0.0) -= m.data[kk];
                }
                for &d in row.values() {
                    if d != 0.0 {
                        any = true;
                        let a = d.abs();
                        if a > mx {
                            mx = a;
                        }
                    }
                }
            }
            (!any, mx)
        }
    }

    fn mcl(
        nodes: &[String],
        edges: &[(usize, usize, f64)],
        inflation: f64,
        prune: f64,
        max_iter: usize,
    ) -> Vec<Vec<String>> {
        let n = nodes.len();
        if n == 0 {
            return Vec::new();
        }
        let (mut rows, mut cols, mut vals): (Vec<usize>, Vec<usize>, Vec<f64>) =
            ((0..n).collect(), (0..n).collect(), vec![1.0; n]);
        for &(a, b, w) in edges {
            if a == b {
                continue;
            }
            rows.extend([a, b]);
            cols.extend([b, a]);
            vals.extend([w, w]);
        }
        let mut m = Csc::from_coo(n, &rows, &cols, &vals).norm();
        for _ in 0..max_iter {
            let mut nn = m.matmul(&m);
            for x in nn.data.iter_mut() {
                *x = x.powf(inflation);
            }
            let mut keep_ip = vec![0usize; n + 1];
            let (mut ki, mut kd) = (
                Vec::with_capacity(nn.indices.len()),
                Vec::with_capacity(nn.data.len()),
            );
            for j in 0..n {
                for kk in nn.indptr[j]..nn.indptr[j + 1] {
                    let v = if nn.data[kk] < prune {
                        0.0
                    } else {
                        nn.data[kk]
                    };
                    if v != 0.0 {
                        ki.push(nn.indices[kk]);
                        kd.push(v);
                    }
                }
                keep_ip[j + 1] = ki.len();
            }
            nn = Csc {
                n,
                indptr: keep_ip,
                indices: ki,
                data: kd,
            }
            .norm();
            let (empty, mx) = nn.diff_stats(&m);
            let done = empty || mx < 1e-7;
            m = nn;
            if done {
                break;
            }
        }
        let mut parent: Vec<usize> = (0..n).collect();
        use rustle::uf_find as find;
        for j in 0..n {
            let (s, e) = (m.indptr[j], m.indptr[j + 1]);
            if s == e {
                continue;
            }
            let mut best = s;
            for kk in s + 1..e {
                if m.data[kk] > m.data[best] {
                    best = kk;
                }
            }
            let r = m.indices[best];
            let (ra, rb) = (find(&mut parent, j), find(&mut parent, r));
            if ra != rb {
                parent[ra.max(rb)] = ra.min(rb);
            }
        }
        let mut order: Vec<usize> = Vec::new();
        let mut groups: HashMap<usize, Vec<String>> = HashMap::default();
        for i in 0..n {
            let r = find(&mut parent, i);
            if !groups.contains_key(&r) {
                order.push(r);
            }
            groups.entry(r).or_default().push(nodes[i].clone());
        }
        order
            .into_iter()
            .map(|r| groups.remove(&r).unwrap())
            .collect()
    }

    /// Clusters of an undirected weighted graph, in the order of their first node; nodes and members sorted by name.
    pub fn clusters(raw: &[(&str, &str, f64)], inflation: f64, prune: f64, max_iter: usize) -> Vec<Vec<String>> {
        let mut nodes: Vec<String> = raw.iter().flat_map(|(u, v, _)| [u.to_string(), v.to_string()]).collect();
        nodes.sort();
        nodes.dedup();
        let ix: HashMap<&str, usize> = nodes.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
        let edges: Vec<(usize, usize, f64)> = raw.iter().map(|(u, v, w)| (ix[u], ix[v], *w)).collect();
        mcl(&nodes, &edges, inflation, prune, max_iter)
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn two_triangles_joined_by_one_weak_edge_split_at_the_bridge() {
            let nodes: Vec<String> = ["a", "b", "c", "d", "e", "f"]
                .iter()
                .map(|s| s.to_string())
                .collect();
            let edges = vec![
                (0, 1, 1.0),
                (1, 2, 1.0),
                (0, 2, 1.0),
                (3, 4, 1.0),
                (4, 5, 1.0),
                (3, 5, 1.0),
                (2, 3, 0.05),
            ];
            let c = mcl(&nodes, &edges, 2.8, 1e-9, 100);
            assert_eq!(c, vec![vec!["a", "b", "c"], vec!["d", "e", "f"]]);
            let n4: Vec<String> = ["p", "q", "r", "s"].iter().map(|s| s.to_string()).collect();
            let cyc = vec![(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)];
            let c4 = mcl(&n4, &cyc, 2.8, 1e-9, 100);
            assert_eq!(c4.iter().map(|c| c.len()).sum::<usize>(), 4);
            assert!(c4.iter().all(|c| !c.is_empty()));
        }
    }
}

mod parcn {
    use anyhow::{Context, Result};
    use rustle::types::HashMap;
    use std::collections::BTreeMap;
    use std::io::Write;

    use rustle::genome_projection::project_with_cs;
    use rustle::parcn::{
        assign_locus, dedup_loci, format_family_row, format_parcn_row, parse_copies_fa,
        sun_positions, tabulate, Assignment, CopySun, Locus,
    };

    pub fn run(
        copies_fa: &str,
        mat: &str,
        pat: &str,
        out: &str,
        minimap2: &str,
        threads: usize,
    ) -> Result<()> {
        if std::process::Command::new(minimap2)
            .arg("--version")
            .output()
            .is_err()
        {
            anyhow::bail!("minimap2 ('{minimap2}') not found on PATH — parcn requires minimap2");
        }

        let fams = parse_copies_fa(copies_fa).with_context(|| format!("parsing {}", copies_fa))?;

        let mut queries: Vec<(String, Vec<u8>)> = Vec::new();
        for (fam_id, copies) in &fams {
            for c in copies {
                queries.push((format!("{fam_id}|{}", c.copy_id), c.seq.clone()));
            }
        }

        let suns_by_fam: BTreeMap<String, Vec<CopySun>> = fams
            .iter()
            .map(|(f, c)| (f.clone(), sun_positions(c, band_for(c))))
            .collect();

        let mat_by_fam = project_and_assign(&queries, mat, minimap2, threads, &suns_by_fam)
            .with_context(|| format!("projecting onto maternal haplotype {mat}"))?;
        let pat_by_fam = project_and_assign(&queries, pat, minimap2, threads, &suns_by_fam)
            .with_context(|| format!("projecting onto paternal haplotype {pat}"))?;

        let parcn_path = format!("{}.parcn.tsv", out);
        let fam_path = format!("{}.parcn_families.tsv", out);
        let mut pw =
            std::fs::File::create(&parcn_path).with_context(|| format!("creating {parcn_path}"))?;
        let mut fw =
            std::fs::File::create(&fam_path).with_context(|| format!("creating {fam_path}"))?;
        writeln!(
            pw,
            "family_id\tcopy_id\tsun_tier\tloci_mat\tloci_pat\tparCN\tassign_method"
        )?;
        writeln!(fw, "family_id\tn_copies\tfamCN_diploid\tn_unresolved_loci")?;

        let empty: Vec<Assignment> = Vec::new();
        for (fam_id, copies) in &fams {
            let suns = &suns_by_fam[fam_id];
            let mat_assign = mat_by_fam.get(fam_id).unwrap_or(&empty);
            let pat_assign = pat_by_fam.get(fam_id).unwrap_or(&empty);
            let (rows, n_unresolved) = tabulate(fam_id, copies, suns, mat_assign, pat_assign);
            for r in &rows {
                writeln!(pw, "{}", format_parcn_row(r))?;
            }
            writeln!(fw, "{}", format_family_row(fam_id, &rows, n_unresolved))?;
        }

        Ok(())
    }

    fn band_for(copies: &[rustle::parcn::Copy]) -> usize {
        let lens = copies.iter().map(|c| c.seq.len());
        let (lo, hi) = lens.fold((usize::MAX, 0usize), |(lo, hi), l| (lo.min(l), hi.max(l)));
        (if hi < lo { 64 } else { (hi - lo) + 64 }).min(8192)
    }

    fn project_and_assign(
        queries: &[(String, Vec<u8>)],
        target: &str,
        minimap2: &str,
        threads: usize,
        suns_by_fam: &BTreeMap<String, Vec<CopySun>>,
    ) -> Result<HashMap<String, Vec<Assignment>>> {
        let hits = project_with_cs(queries, target, 0.95, 0.90, minimap2, threads)?;
        if hits.is_empty() {
            eprintln!("[parcn] WARNING: no projection hits against haplotype target '{target}' (0 loci this side)");
            return Ok(HashMap::default());
        }
        let mut by_fam: HashMap<String, Vec<Locus>> = HashMap::default();
        for h in &hits {
            let Some((fam, copy)) = h.qname.split_once('|') else {
                continue;
            };
            by_fam.entry(fam.to_string()).or_default().push(Locus {
                chrom: h.chrom.clone(),
                start: h.start,
                end: h.end,
                best_copy: copy.to_string(),
                identity: h.identity,
                runner_up_identity: 0.0,
                cs: h.cs.clone(),
                qs: h.qs,
                qe: h.qe,
                strand: h.strand,
            });
        }
        let mut out: HashMap<String, Vec<Assignment>> = HashMap::default();
        for (fam, loci) in by_fam {
            let Some(suns) = suns_by_fam.get(&fam) else {
                continue;
            };
            let deduped = dedup_loci(loci);
            let mut assignments = Vec::with_capacity(deduped.len());
            for locus in &deduped {
                let Some(sun) = suns.iter().find(|s| s.copy_id == locus.best_copy) else {
                    continue;
                };
                assignments.push(assign_locus(locus, sun));
            }
            out.insert(fam, assignments);
        }
        Ok(out)
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn parcn_end_to_end_heterozygous_mat_pat_split() {
            if std::process::Command::new("minimap2")
                .arg("--version")
                .output()
                .is_err()
            {
                panic!("minimap2 is not on PATH: run the tests under pixi (a silent skip counted as passed)");
            }
            let dir = std::env::temp_dir();
            let tag = std::process::id();
            let splitmix = |i: u64| -> u64 {
                let mut z = i.wrapping_add(0x9E3779B97F4A7C15);
                z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
                z ^ (z >> 31)
            };
            let bases = [b'A', b'C', b'G', b'T'];
            let gen_seq = |seed: u64, len: u64| -> Vec<u8> {
                (0..len)
                    .map(|i| {
                        bases[(splitmix(seed.wrapping_mul(0x2545_F491_4F6C_DD1D).wrapping_add(i))
                            % 4) as usize]
                    })
                    .collect::<Vec<u8>>()
            };
            let base = gen_seq(1, 400);
            let c0 = base.clone();
            let mut c1 = base.clone();
            let mut p = 4usize;
            while p < 400 {
                let cur_idx = bases.iter().position(|&b| b == c0[p]).unwrap();
                c1[p] = bases[(cur_idx + 1) % 4];
                p += 8;
            }
            let copies_fa = dir.join(format!("parcn_e2e_copies_{tag}.fa"));
            std::fs::write(
                &copies_fa,
                format!(
                    ">F|0|c:1-1|+|nexon=1\n{}\n>F|1|c:1-1|+|nexon=1\n{}\n",
                    String::from_utf8_lossy(&c0),
                    String::from_utf8_lossy(&c1)
                ),
            )
            .unwrap();
            let pad = gen_seq(99, 300);
            let mut mat_seq = c0.clone();
            mat_seq.extend(&pad);
            mat_seq.extend(&c1);
            mat_seq.extend(&pad);
            let mut pat_seq = c0.clone();
            pat_seq.extend(&pad);
            let write_hap = |name: &str, seq: &[u8]| {
                let p = dir.join(format!("parcn_e2e_{name}_{tag}.fa"));
                std::fs::write(&p, format!(">h_{name}\n{}\n", String::from_utf8_lossy(seq)))
                    .unwrap();
                p
            };
            let mat = write_hap("mat", &mat_seq);
            let pat = write_hap("pat", &pat_seq);
            let out = dir.join(format!("parcn_e2e_out_{tag}"));
            run(
                copies_fa.to_string_lossy().as_ref(),
                mat.to_string_lossy().as_ref(),
                pat.to_string_lossy().as_ref(),
                out.to_string_lossy().as_ref(),
                "minimap2",
                2,
            )
            .unwrap();
            let parcn =
                std::fs::read_to_string(format!("{}.parcn.tsv", out.to_string_lossy())).unwrap();

            let row = |cp: &str| -> Vec<String> {
                parcn
                    .lines()
                    .find(|l| {
                        let f: Vec<&str> = l.split('\t').collect();
                        f.len() > 1 && f[0] == "F" && f[1] == cp
                    })
                    .unwrap_or_else(|| panic!("no row for copy {cp} in:\n{parcn}"))
                    .split('\t')
                    .map(|s| s.to_string())
                    .collect()
            };
            let r0 = row("0");
            assert_eq!(r0[3], "1", "c0 loci_mat: {r0:?}");
            assert_eq!(r0[4], "1", "c0 loci_pat: {r0:?}");
            assert_eq!(r0[5], "2", "c0 parCN: {r0:?}");
            assert_eq!(r0[6], "SUN", "c0 method: {r0:?}");
            let r1 = row("1");
            assert_eq!(r1[3], "1", "c1 loci_mat: {r1:?}");
            assert_eq!(r1[4], "0", "c1 loci_pat: {r1:?}");
            assert_eq!(r1[5], "1", "c1 parCN: {r1:?}");
            assert_eq!(r1[6], "SUN", "c1 method: {r1:?}");
            assert_ne!(r1[3], r1[4], "c1 must show a real mat/pat split: {r1:?}");

            for p in [copies_fa, mat, pat] {
                std::fs::remove_file(p).ok();
            }
            std::fs::remove_file(format!("{}.parcn.tsv", out.to_string_lossy())).ok();
            std::fs::remove_file(format!("{}.parcn_families.tsv", out.to_string_lossy())).ok();
        }
    }
}

/// Augment the genome, copies table, copies FASTA and regions with flagged missing candidates
/// (spec `docs/superpowers/specs/2026-10-02-missing-candidates-design.md` §4, §7).
mod candidate_augment {
    use anyhow::{anyhow, bail, Context, Result};
    use rustle::types::{HashMap, HashSet};
    use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};

    const COPY_REQUIRED: &[&str] = &[
        "family_id",
        "copy_idx",
        "tid",
        "chrom",
        "start",
        "end",
        "n_exon",
        "strand",
        "n_reads",
        "exons",
    ];
    const CAND_REQUIRED: &[&str] = &["family", "candidate", "flagged", "union_len"];

    pub fn run(
        fasta: &str,
        copies: &str,
        copies_fa: &str,
        regions: &str,
        cand: &str,
        out: &str,
    ) -> Result<()> {
        let cand_path = format!("{cand}.candidates.tsv");
        let contigs_path = format!("{cand}.contigs.fa");

        let cand_table = read_table(&cand_path, CAND_REQUIRED, "candidates table")?;
        let flagged: Vec<usize> = cand_table
            .rows
            .iter()
            .enumerate()
            .filter(|(_, r)| cand_table.get_by_row(r, "flagged") == Some("1"))
            .map(|(i, _)| i)
            .collect();
        if flagged.is_empty() {
            bail!("{cand_path} has no flagged candidate: nothing to augment");
        }
        let contigs = read_fasta(&contigs_path, "contigs")?;
        let (genome_names, names_src) = genome_names(fasta)?;

        let mut seen: HashSet<&str> = HashSet::default();
        for &ri in &flagged {
            let r = &cand_table.rows[ri];
            let cid = cand_table.get_by_row(r, "candidate").unwrap();
            if genome_names.contains(cid) {
                bail!("candidate {cid} already names a sequence of {fasta} ({names_src}); refusing to write {out}.*");
            }
            if !seen.insert(cid) {
                bail!("candidate {cid} is flagged twice in {cand_path}");
            }
            let seq = contigs.get(cid).with_context(|| {
                format!("flagged candidate {cid} has no record in {contigs_path}")
            })?;
            let union_len = cand_table.get_by_row(r, "union_len").unwrap();
            if !union_len.chars().all(|c| c.is_ascii_digit())
                || union_len.parse::<usize>().unwrap_or(0) != seq.len()
                || seq.is_empty()
            {
                bail!(
                    "{cid}: contig of {} bp but union_len {union_len:?} in {cand_path}",
                    seq.len()
                );
            }
        }

        let copy_table = read_table(copies, COPY_REQUIRED, "copies table")?;
        let mut next_idx: HashMap<String, usize> = HashMap::default();
        for r in &copy_table.rows {
            let fid = copy_table.get_by_row(r, "family_id").unwrap().to_string();
            let idx_str = copy_table.get_by_row(r, "copy_idx").unwrap();
            let idx = idx_str
                .parse::<usize>()
                .with_context(|| format!("{copies}: bad copy_idx {idx_str:?} for {fid}"))?;
            next_idx
                .entry(fid)
                .and_modify(|v| *v = (*v).max(idx + 1))
                .or_insert(idx + 1);
        }

        let mut new_rows: Vec<String> = Vec::new();
        let mut new_fa: Vec<String> = Vec::new();
        let mut cand_regions: Vec<String> = Vec::new();
        let mut families: Vec<String> = Vec::new();
        let mut families_set: HashSet<&str> = HashSet::default();

        for &ri in &flagged {
            let r = &cand_table.rows[ri];
            let fid = cand_table.get_by_row(r, "family").unwrap();
            let cid = cand_table.get_by_row(r, "candidate").unwrap();
            let n = contigs[cid].len();
            let idx = *next_idx
                .get(fid)
                .ok_or_else(|| anyhow!("candidate {cid}: family {fid} has no row in {copies}"))?;
            next_idx.insert(fid.to_string(), idx + 1);

            let mut val: HashMap<String, String> = HashMap::default();
            val.insert("family_id".to_string(), fid.to_string());
            val.insert("copy_idx".to_string(), idx.to_string());
            val.insert("tid".to_string(), cid.to_string());
            val.insert("chrom".to_string(), cid.to_string());
            val.insert("start".to_string(), "0".to_string());
            val.insert("end".to_string(), n.to_string());
            val.insert("n_exon".to_string(), "1".to_string());
            val.insert("strand".to_string(), "+".to_string());
            val.insert("n_reads".to_string(), "0".to_string());
            val.insert("exons".to_string(), format!("0-{n}"));
            val.insert("max_family_identity".to_string(), "0".to_string());
            val.insert("source".to_string(), "missing_candidate".to_string());
            val.insert("gene_id".to_string(), ".".to_string());
            val.insert("core_hull".to_string(), "NA".to_string());
            val.insert("sd_depth".to_string(), "0".to_string());
            val.insert("core_bp".to_string(), "0".to_string());
            val.insert("rep_frac".to_string(), "0".to_string());
            val.insert("member_status".to_string(), "candidate".to_string());
            val.insert("locus_start".to_string(), "0".to_string());
            val.insert("locus_end".to_string(), n.to_string());

            new_rows.push(
                copy_table
                    .header
                    .iter()
                    .map(|c| val.get(c).unwrap_or(&"NA".to_string()).clone())
                    .collect::<Vec<_>>()
                    .join("\t"),
            );
            new_fa.push(format!(
                ">{fid}|{idx}|{cid}:0-{n}|+|nexon=1\n{}\n",
                contigs[cid]
            ));
            cand_regions.push(format!("{cid}:0-{n}"));
            if families_set.insert(fid) {
                families.push(fid.to_string());
            }
        }

        let fam_set: HashSet<String> = families.iter().cloned().collect();
        let mut intervals: Vec<(String, i64, i64)> = Vec::new();
        let mut with_region: HashSet<String> = HashSet::default();
        let reg_file = std::fs::File::open(regions)
            .with_context(|| format!("cannot read --regions {regions}"))?;
        for (n, line) in BufReader::new(reg_file).lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let fs: Vec<&str> = line.split('\t').collect();
            if fs.len() < 2 {
                bail!(
                    "{regions} line {}: expected `family<TAB>chrom:start-end`",
                    n + 1
                );
            }
            if fam_set.contains(fs[0]) {
                intervals.push(parse_region(fs[1], &format!("{regions} line {}", n + 1))?);
                with_region.insert(fs[0].to_string());
            }
        }
        let lost: Vec<&str> = families
            .iter()
            .map(|s| s.as_str())
            .filter(|f| !with_region.contains(*f))
            .collect();
        if !lost.is_empty() {
            let suffix = if lost.len() == 1 { "y" } else { "ies" };
            bail!(
                "{regions} has no region for the candidate famil{suffix} {}",
                lost.join(", ")
            );
        }

        // Write every product to `.tmp`, then rename them all. An I/O error removes every `.tmp`
        // file and every product already renamed, then exits 2.
        let mut tmp_files: Vec<(String, String)> = Vec::new();
        let mut done_files: Vec<String> = Vec::new();

        let r: Result<()> = (|| {
            // P.aug.fa
            let fa_tmp = format!("{out}.fa.tmp");
            {
                let mut g = std::fs::File::open(fasta)
                    .with_context(|| format!("cannot read --fasta {fasta}"))?;
                let mut w = std::fs::File::create(&fa_tmp)
                    .with_context(|| format!("cannot create {fa_tmp}"))?;
                let size = std::io::copy(&mut g, &mut w)
                    .with_context(|| format!("cannot copy --fasta {fasta}"))?;
                if size > 0 {
                    g.seek(SeekFrom::End(-1))?;
                    let mut buf = [0u8; 1];
                    g.read_exact(&mut buf)?;
                    if buf[0] != b'\n' {
                        w.write_all(b"\n")?;
                    }
                }
                for &ri in &flagged {
                    let r = &cand_table.rows[ri];
                    let cid = cand_table.get_by_row(r, "candidate").unwrap();
                    let seq = &contigs[cid];
                    write!(w, ">{cid}\n{seq}\n")?;
                }
            }
            tmp_files.push(("fa".to_string(), fa_tmp));

            // P.aug.copies.tsv and P.aug.copies.fa
            for (suffix, src, extra) in [
                ("copies.tsv", copies, &new_rows as &[String]),
                ("copies.fa", copies_fa, &new_fa as &[String]),
            ] {
                let tmp = format!("{out}.{suffix}.tmp");
                let text =
                    std::fs::read_to_string(src).with_context(|| format!("cannot read {src}"))?;
                let mut w =
                    std::fs::File::create(&tmp).with_context(|| format!("cannot create {tmp}"))?;
                w.write_all(text.as_bytes())?;
                if !text.is_empty() && !text.ends_with('\n') {
                    w.write_all(b"\n")?;
                }
                for line in extra {
                    w.write_all(line.as_bytes())?;
                    if !line.ends_with('\n') {
                        w.write_all(b"\n")?;
                    }
                }
                tmp_files.push((suffix.to_string(), tmp));
            }

            // P.aug.regions.txt
            let reg_tmp = format!("{out}.regions.txt.tmp");
            {
                let mut w = std::fs::File::create(&reg_tmp)
                    .with_context(|| format!("cannot create {reg_tmp}"))?;
                for line in merge_regions(&mut intervals) {
                    writeln!(w, "{line}")?;
                }
                for reg in &cand_regions {
                    writeln!(w, "{reg}")?;
                }
            }
            tmp_files.push(("regions.txt".to_string(), reg_tmp));

            // P.aug.families.txt
            let fam_tmp = format!("{out}.families.txt.tmp");
            {
                let mut w = std::fs::File::create(&fam_tmp)
                    .with_context(|| format!("cannot create {fam_tmp}"))?;
                for fid in &families {
                    writeln!(w, "{fid}")?;
                }
            }
            tmp_files.push(("families.txt".to_string(), fam_tmp));

            // Commit: rename every `.tmp` to its final path.
            for (suffix, tmp) in &tmp_files {
                let final_path = format!("{out}.{suffix}");
                std::fs::rename(tmp, &final_path)
                    .with_context(|| format!("cannot rename {tmp} to {final_path}"))?;
                done_files.push(final_path);
            }
            Ok(())
        })();

        if let Err(e) = r {
            for p in &done_files {
                let _ = std::fs::remove_file(p);
            }
            for (_, p) in &tmp_files {
                let _ = std::fs::remove_file(p);
            }
            bail!("cannot make {out}.*: {e} (nothing written)");
        }

        let family_word = if families.len() == 1 {
            "family"
        } else {
            "families"
        };
        eprintln!(
            "candidate_augment: {} candidate contig(s) of {} {family_word} -> {out}.{{fa,copies.tsv,copies.fa,regions.txt,families.txt}}",
            flagged.len(),
            families.len()
        );
        Ok(())
    }

    struct Table {
        header: Vec<String>,
        rows: Vec<Vec<String>>,
    }

    impl Table {
        fn get_by_row<'a>(&'a self, row: &'a [String], col: &str) -> Option<&'a str> {
            self.header
                .iter()
                .position(|h| h == col)
                .map(|i| row[i].as_str())
        }
    }

    fn read_table(path: &str, required: &[&str], what: &str) -> Result<Table> {
        let content =
            std::fs::read_to_string(path).with_context(|| format!("cannot read {what} {path}"))?;
        let mut lines = content.lines();
        let header_line = lines
            .next()
            .ok_or_else(|| anyhow!("{what} {path} is empty (expected a header line)"))?;
        if header_line.is_empty() {
            bail!("{what} {path} is empty (expected a header line)");
        }
        let header: Vec<String> = header_line.split('\t').map(String::from).collect();
        let missing: Vec<_> = required
            .iter()
            .filter(|c| !header.contains(&c.to_string()))
            .copied()
            .collect();
        if !missing.is_empty() {
            bail!(
                "{what} {path} has no column {} (header: {header_line:?})",
                missing.join(", ")
            );
        }
        let mut rows = Vec::new();
        for (n, line) in lines.enumerate() {
            if line.trim().is_empty() {
                continue;
            }
            let fields: Vec<String> = line.split('\t').map(String::from).collect();
            if fields.len() < header.len() {
                bail!(
                    "{what} {path} line {} has {} fields, the header {}",
                    n + 2,
                    fields.len(),
                    header.len()
                );
            }
            rows.push(fields);
        }
        Ok(Table { header, rows })
    }

    fn read_fasta(path: &str, what: &str) -> Result<HashMap<String, String>> {
        let content =
            std::fs::read_to_string(path).with_context(|| format!("cannot read {what} {path}"))?;
        let mut seqs: HashMap<String, String> = HashMap::default();
        let mut name: Option<String> = None;
        let mut seq = String::new();
        for line in content.lines() {
            let line = line.trim();
            if line.starts_with('>') {
                if let Some(n) = name.take() {
                    seqs.insert(n, std::mem::take(&mut seq));
                }
                let new_name = line[1..]
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                if seqs.contains_key(&new_name) {
                    bail!("{what} {path} holds {new_name} twice");
                }
                name = Some(new_name);
            } else if !line.is_empty() {
                if name.is_none() {
                    bail!("{what} {path} has sequence before its first header");
                }
                seq.push_str(line);
            }
        }
        if let Some(n) = name.take() {
            seqs.insert(n, seq);
        }
        Ok(seqs)
    }

    fn genome_names(fasta: &str) -> Result<(HashSet<String>, String)> {
        let mut g =
            std::fs::File::open(fasta).with_context(|| format!("cannot read --fasta {fasta}"))?;
        let mut magic = [0u8; 2];
        let n = g
            .read(&mut magic)
            .with_context(|| format!("cannot read --fasta {fasta}"))?;
        if n == 2 && magic == [0x1f, 0x8b] {
            bail!("{fasta} is compressed: the augmentation appends contigs to a plain FASTA");
        }
        drop(g);
        let fai = format!("{fasta}.fai");
        if std::path::Path::new(&fai).exists() {
            let f = std::fs::File::open(&fai)
                .with_context(|| format!("cannot read the sequence names of --fasta {fasta}"))?;
            let mut names = HashSet::default();
            for line in BufReader::new(f).lines() {
                let line = line?;
                if line.trim().is_empty() {
                    continue;
                }
                let name = line.split('\t').next().unwrap_or("").to_string();
                names.insert(name);
            }
            return Ok((names, fai));
        }
        let f = std::fs::File::open(fasta)
            .with_context(|| format!("cannot read the sequence names of --fasta {fasta}"))?;
        let mut names = HashSet::default();
        for line in BufReader::new(f).lines() {
            let line = line?;
            if line.starts_with('>') {
                let name = line[1..]
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                names.insert(name);
            }
        }
        Ok((names, format!("the headers of {fasta}")))
    }

    fn parse_region(text: &str, where_: &str) -> Result<(String, i64, i64)> {
        let (chrom, span) = text
            .rsplit_once(':')
            .ok_or_else(|| anyhow!("bad region {text:?} in {where_} (expected chrom:start-end)"))?;
        let (lo, hi) = span
            .split_once('-')
            .ok_or_else(|| anyhow!("bad region {text:?} in {where_} (expected chrom:start-end)"))?;
        if chrom.is_empty()
            || !lo.chars().all(|c| c.is_ascii_digit())
            || !hi.chars().all(|c| c.is_ascii_digit())
        {
            bail!("bad region {text:?} in {where_} (expected chrom:start-end)");
        }
        Ok((chrom.to_string(), lo.parse()?, hi.parse()?))
    }

    fn merge_regions(intervals: &mut Vec<(String, i64, i64)>) -> Vec<String> {
        intervals.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        let mut out: Vec<(String, i64, i64)> = Vec::new();
        for (c, lo, hi) in intervals.drain(..) {
            if let Some(last) = out.last_mut() {
                if last.0 == c && lo <= last.2 {
                    last.2 = last.2.max(hi);
                    continue;
                }
            }
            out.push((c, lo, hi));
        }
        out.into_iter()
            .map(|(c, lo, hi)| format!("{c}:{lo}-{hi}"))
            .collect()
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn merge_regions_merges_touching_and_preserves_sort() {
            let mut v = vec![
                ("c1".to_string(), 10, 20),
                ("c1".to_string(), 20, 30),
                ("c2".to_string(), 5, 15),
                ("c1".to_string(), 40, 50),
            ];
            assert_eq!(
                merge_regions(&mut v),
                vec!["c1:10-30", "c1:40-50", "c2:5-15"]
            );
        }

        #[test]
        fn parse_region_splits_on_last_colon() {
            assert_eq!(
                parse_region("chr1:2-3", "test").unwrap(),
                ("chr1".to_string(), 2, 3)
            );
            assert_eq!(
                parse_region("chr1:foo:2-3", "test").unwrap(),
                ("chr1:foo".to_string(), 2, 3)
            );
        }
    }
}

/// `rustle psv-discover` (docs/archive/2026-11/LEDGER_COPIES.md:731 (PREREG_psv_semiglobal_engine_2026-10-12.md)): copy_assign's PSV column discovery on a
/// catalog, no reads, families in parallel. Each family's copies are its catalog rows in file order (as `copy_assign
/// --families` hands them to `build_family_profiles`), each a transcript of its exon blocks and `--copies-fa` sequence.
fn psv_discover(
    families: &str,
    copies_fa: &str,
    out: &str,
    engine: &str,
    blocks: bool,
    only: Option<&str>,
    threads: usize,
) -> Result<()> {
    use anyhow::{bail, Context};
    use rayon::prelude::*;
    use rustle::catalog_input::{group_families, parse_copies_fa, parse_copies_tsv};
    use rustle::copy_assign::copy_assign_pipeline::{discover_psvs_oriented_with, exon_map, PsvEngine};
    use rustle::family_detect::DenovoTranscript;
    use std::io::Write;

    let engine = match engine {
        "global" => PsvEngine::Global,
        "semiglobal" => PsvEngine::Semiglobal,
        e => bail!("--engine {e:?}: expected global or semiglobal"),
    };
    let blocks = blocks || engine == PsvEngine::Semiglobal;
    let rows = parse_copies_tsv(&std::fs::read_to_string(families).with_context(|| format!("reading {families}"))?)?;
    let seqs = parse_copies_fa(&std::fs::read_to_string(copies_fa).with_context(|| format!("reading {copies_fa}"))?)?;
    let keep: Option<std::collections::BTreeSet<String>> = only
        .map(|p| std::fs::read_to_string(p).map(|t| t.split_whitespace().map(String::from).collect()))
        .transpose()?;
    let fams: Vec<_> = group_families(rows)?
        .into_iter()
        .filter(|f| f.copies.len() >= 2 && keep.as_ref().map_or(true, |k| k.contains(&f.family_id)))
        .collect();
    let pool = rustle::pool(threads)?;
    // per family: (cols lines, copies lines, pos lines, time line)
    let results: Vec<Result<(String, String, String, String)>> = pool.install(|| {
        fams.par_iter()
            .map(|f| -> Result<(String, String, String, String)> {
                let mut txs: Vec<DenovoTranscript> = Vec::with_capacity(f.copies.len());
                for c in &f.copies {
                    let s = seqs
                        .get(&(c.family_id.clone(), c.copy_idx))
                        .with_context(|| format!("{} copy {}: no --copies-fa sequence", c.family_id, c.copy_idx))?;
                    txs.push(DenovoTranscript {
                        tid: c.tid.clone(),
                        chrom: c.chrom.clone(),
                        start: c.start,
                        end: c.end,
                        n_reads: c.n_reads,
                        strand: c.strand,
                        introns: rustle::introns_of(&c.exons).collect(),
                        seq: s.seq.clone(),
                        ..Default::default()
                    });
                }
                let refs: Vec<&DenovoTranscript> = txs.iter().collect();
                let maps: Vec<Vec<u64>> = refs.iter().map(|t| exon_map(t)).collect();
                if maps.iter().zip(&refs).any(|(m, t)| m.len() != t.seq.len()) {
                    bail!("{}: a copy's exon blocks and sequence lengths disagree", f.family_id);
                }
                let t0 = std::time::Instant::now();
                let (cols, flipped) = discover_psvs_oriented_with(&refs, &maps, engine, blocks);
                let secs = t0.elapsed().as_secs_f64();
                let fid = &f.family_id;
                let (mut lc, mut lp, mut lk) = (String::new(), String::new(), String::new());
                for (j, col) in cols.iter().enumerate() {
                    let g0 = col[0].map_or(-1, |(g, _)| g as i64);
                    lc.push_str(&format!("{fid}\t{j}\t{g0}\n"));
                    for (c, e) in col.iter().enumerate() {
                        if let Some((g, b)) = e {
                            lp.push_str(&format!("{fid}\t{j}\t{c}\t{g}\t{}\n", *b as char));
                        }
                    }
                }
                for (c, t) in refs.iter().enumerate() {
                    let alleles: String =
                        cols.iter().map(|col| col[c].map_or('.', |(_, b)| b as char)).collect();
                    let strand = match (flipped[c], t.strand) {
                        (true, '-') => '+',
                        (true, _) => '-',
                        (false, s) => s,
                    };
                    lk.push_str(&format!("{fid}\t{c}\t{}\t{alleles}\t{strand}\n", t.tid));
                }
                let len: usize = refs.iter().map(|t| t.seq.len()).sum();
                let lt = format!("{fid}\t{}\t{len}\t{}\t{secs:.4}\n", refs.len(), cols.len());
                Ok((lc, lk, lp, lt))
            })
            .collect()
    });
    let open = |suffix: &str, header: &str| -> Result<std::io::BufWriter<std::fs::File>> {
        let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{out}.{suffix}"))?);
        writeln!(w, "{header}")?;
        Ok(w)
    };
    let mut wc = open("psv_cols.tsv", "family_id\tcol_index\tgenome_pos")?;
    let mut wk = open("psv_copies.tsv", "family_id\tcopy_index\tcopy_tid\talleles\tstrand")?;
    let mut wp = open("psv_pos.tsv", "family_id\tcol_index\tcopy_index\tgenome_pos\tbase")?;
    let mut wt = open("time.tsv", "family_id\tn_copies\ttotal_bp\tn_cols\tseconds")?;
    let mut total = 0.0;
    for r in results {
        let (lc, lk, lp, lt) = r?;
        wc.write_all(lc.as_bytes())?;
        wk.write_all(lk.as_bytes())?;
        wp.write_all(lp.as_bytes())?;
        wt.write_all(lt.as_bytes())?;
        total += lt.trim_end().rsplit('\t').next().and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.0);
    }
    for w in [&mut wc, &mut wk, &mut wp, &mut wt] {
        w.flush()?;
    }
    eprintln!("[psv-discover] {} families, engine {engine:?}, blocks {blocks}: {total:.2} s summed over families", fams.len());
    Ok(())
}

/// Each copy's read window, copy +- pad, clipped to the region holding the copy when `regions` is given (copy_assign's
/// clip); a copy no region holds keeps the unclipped window.
fn clip_copy_windows(rows: &[(String, String, u64, u64)], pad: u64, regions: &[(String, u64, u64)]) -> Vec<(String, String, u64, u64)> {
    rows.iter()
        .map(|(f, c, s, e)| {
            let (mut lo, mut hi) = (s.saturating_sub(pad), e + pad);
            if let Some((_, rlo, rhi)) = regions.iter().find(|(rc, rlo, rhi)| rc == c && rlo <= s && e <= rhi) {
                (lo, hi) = (lo.max(*rlo), hi.min(*rhi));
            }
            (f.clone(), c.clone(), lo, hi)
        })
        .collect()
}

fn window_depth(
    bam: &str,
    copies: &str,
    max: u64,
    molecules: Option<&str>,
    pad: u64,
    exact: bool,
    regions: Option<&str>,
    out: &str,
) -> Result<()> {
    let text = std::fs::read_to_string(copies)?;
    let mut lines = text.lines();
    let hdr: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    let col = |name: &str| -> Result<usize> {
        hdr.iter().position(|h| *h == name).ok_or_else(|| anyhow::anyhow!("{copies}: no column {name}"))
    };
    let (cf, cc, cs, ce) = (col("family_id")?, col("chrom")?, col("start")?, col("end")?);
    let mut rows = Vec::new();
    for l in lines.filter(|l| !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        rows.push((f[cf].to_string(), f[cc].to_string(), f[cs].parse::<u64>()?, f[ce].parse::<u64>()?));
    }
    let (rows, pad) = match regions {
        Some(path) => {
            let mut regs = Vec::new();
            for l in std::fs::read_to_string(path)?.lines().filter(|l| !l.trim().is_empty()) {
                // the first token, as copy_assign's parse_region reads a --regions line
                let tok = l.split_whitespace().next().unwrap_or_default();
                let (c, r) = tok.rsplit_once(':').ok_or_else(|| anyhow::anyhow!("{path}: bad region {l}"))?;
                let (a, b) = r.split_once('-').ok_or_else(|| anyhow::anyhow!("{path}: bad region {l}"))?;
                regs.push((c.to_string(), a.parse::<u64>()?, b.parse::<u64>()?));
            }
            (clip_copy_windows(&rows, pad, &regs), 0)
        }
        None => (rows, pad),
    };
    let multi = molecules.map(rustle::denovo_assemble::MultiPlacement::from_path).transpose()?;
    let t0 = std::time::Instant::now();
    let deep = if exact {
        rustle::denovo_assemble::deep_families(bam, &rows, pad, max, multi.as_ref())?
    } else {
        anyhow::ensure!(multi.is_none(), "--molecules needs --exact (the index estimate counts every record)");
        rustle::denovo_assemble::deep_families_estimate(bam, &rows, pad, max)?
    };
    let mut o = String::new();
    for (f, n) in &deep {
        o.push_str(&format!("{f}\t{n}\n"));
    }
    std::fs::write(out, o)?;
    eprintln!(
        "[window-depth] {} of {} families have a copy window over {max} records{} ({:.0} s) -> {out}",
        deep.len(),
        rows.iter().map(|r| r.0.as_str()).collect::<std::collections::BTreeSet<_>>().len(),
        if multi.is_some() { " (multi-placement molecules only)" } else if exact { "" } else { " (index estimate)" },
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

#[cfg(test)]
mod audit_tests {
    /// `reads` is read as a whole attribute (not inside `matched_reads`); pseudogene exons whose Parent is the gene keep
    /// that gene, and locus-bed keeps two such pseudogenes apart (audit 2026-11-07, third pass).
    #[test]
    fn whole_attributes_and_pseudogene_genes() {
        let a = r#"transcript_id "t1"; matched_reads "7"; reads "3"; ref_transcript_id "x""#;
        assert_eq!(rustle::whole_attr(a, "reads"), Some("3"));
        assert_eq!(rustle::whole_attr(a, "transcript_id"), Some("t1"));
        assert_eq!(rustle::whole_attr(r#"matched_reads "7""#, "reads"), None);

        let dir = tempfile::tempdir().unwrap();
        let gff = dir.path().join("a.gff");
        std::fs::write(
            &gff,
            "c1\tRefSeq\tpseudogene\t10000\t11000\t.\t+\t.\tID=gene-AP1;Name=AP1\n\
             c1\tRefSeq\texon\t10000\t11000\t.\t+\t.\tID=exon-1;Parent=gene-AP1\n\
             c1\tRefSeq\tpseudogene\t90000\t91000\t.\t-\t.\tID=gene-BP2;Name=BP2\n\
             c1\tRefSeq\texon\t90000\t91000\t.\t-\t.\tID=exon-2;Parent=gene-BP2\n",
        )
        .unwrap();
        let gtf = dir.path().join("a.gtf");
        super::gff_to_gtf::run(gff.to_str().unwrap(), "c1", gtf.to_str().unwrap()).unwrap();
        let text = std::fs::read_to_string(&gtf).unwrap();
        assert!(text.contains(r#"gene_id "gene-AP1"; gene_name "AP1""#), "{text}");
        assert!(text.contains(r#"gene_id "gene-BP2"; gene_name "BP2""#), "{text}");
        let bed = dir.path().join("a.bed");
        super::locus_bed::run(gtf.to_str().unwrap(), bed.to_str().unwrap(), None, 0.5).unwrap();
        let rows = std::fs::read_to_string(format!("{}.loci.bed", bed.display())).unwrap();
        assert_eq!(rows.lines().filter(|l| !l.starts_with('#')).count(), 2, "{rows}");
    }
}

#[cfg(test)]
mod window_depth_tests {
    /// copy_assign reads a copy's window clipped to the region holding the copy; window-depth counts the same window.
    #[test]
    fn a_copy_window_is_clipped_to_the_region_holding_the_copy() {
        let rows = vec![("F".to_string(), "c5".to_string(), 1_000_000, 1_002_000), ("F".to_string(), "c9".to_string(), 500, 900)];
        let regs = vec![("c5".to_string(), 995_000, 1_017_000)];
        let w = super::clip_copy_windows(&rows, 50_000, &regs);
        assert_eq!((w[0].2, w[0].3), (995_000, 1_017_000));
        assert_eq!((w[1].2, w[1].3), (0, 50_900), "no region holds it: the unclipped window");
    }
}

fn guide_run(gtf: &str, guide: &str, bam: &str, out: &str, threads: usize) -> Result<()> {
    use anyhow::{ensure, Context};
    use rustle::guide::{chain, verdict, Chain, GuideSet, Verdict};
    use rustle::types::HashMap;
    use std::collections::BTreeMap;
    use std::io::{BufRead, Write};
    // guide: transcript -> (chrom, strand, exons), in file order
    let rd: Box<dyn BufRead> = if guide.ends_with(".gz") {
        Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(guide).with_context(|| format!("open {guide}"))?)))
    } else {
        Box::new(std::io::BufReader::new(std::fs::File::open(guide).with_context(|| format!("open {guide}"))?))
    };
    let mut gtx: Vec<(String, String, char, Vec<(i64, i64)>)> = Vec::new();
    let mut at: HashMap<String, usize> = HashMap::default();
    for line in rd.lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let Some(t) = rustle::whole_attr(f[8], "transcript_id") else { continue };
        let i = *at.entry(t.to_string()).or_insert_with(|| {
            gtx.push((t.to_string(), f[0].to_string(), f[6].chars().next().unwrap_or('.'), Vec::new()));
            gtx.len() - 1
        });
        gtx[i].3.push((f[3].parse::<i64>()? - 1, f[4].parse::<i64>()?));
    }
    ensure!(!gtx.is_empty(), "guide: {guide} has no exon line with a transcript_id (a GTF is needed; convert GFF3 with `rustle gff-to-gtf`)");
    let mut sets: HashMap<(String, char), GuideSet> = HashMap::default();
    let mut want: HashMap<String, HashMap<Chain, u32>> = HashMap::default(); // chrom -> guide chain -> full-chain primary alignments
    let gaps = match rustle::env_opt::<u8>("RUSTLE_GUIDE_CLOSE_GAPS") {
        None | Some(1) => true,
        Some(0) => false,
        Some(v) => anyhow::bail!("RUSTLE_GUIDE_CLOSE_GAPS={v} must be 0 or 1"),
    };
    let mut closed = 0u64;
    for (_, c, s, ex) in gtx.iter_mut() {
        ex.sort_unstable();
        if gaps {
            let n = ex.len();
            rustle::guide::close_gaps(ex);
            closed += u64::from(ex.len() < n);
        }
        let ch = chain(ex);
        if !ch.is_empty() {
            want.entry(c.clone()).or_default().insert(ch.clone(), 0);
            sets.entry((c.clone(), *s)).or_default().insert(ch);
        }
    }
    // de novo: lines grouped by transcript, in file order
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut order: Vec<&str> = Vec::new();
    let mut tx: HashMap<&str, (Vec<&str>, Vec<(i64, i64)>, u32, &str, char)> = HashMap::default();
    let mut head: Vec<&str> = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let t = if f.len() >= 9 { rustle::whole_attr(f[8], "transcript_id") } else { None };
        let Some(t) = t else {
            head.push(line);
            continue;
        };
        let e = tx.entry(t).or_insert_with(|| {
            order.push(t);
            (Vec::new(), Vec::new(), 0, f[0], f[6].chars().next().unwrap_or('.'))
        });
        e.0.push(line);
        if f[2] == "exon" {
            e.1.push((f[3].parse::<i64>()? - 1, f[4].parse::<i64>()?));
        } else if f[2] == "transcript" {
            e.2 = rustle::whole_attr(f[8], "reads").and_then(|x| x.parse().ok()).unwrap_or(0);
        }
    }
    for e in tx.values_mut() {
        e.1.sort_unstable();
    }
    // RUSTLE_GUIDE_PARTIAL=1 (register 2327, Amendment 2; unset = off): per contig the paths a read can fit = guide chains
    // and assembled chains the guide does not explain; (strand, chain, from the guide)
    let partial = rustle::env_on("RUSTLE_GUIDE_PARTIAL");
    // DEFAULT since 2026-12-10 (user, register 2328; RUSTLE_GUIDE_JUNCTIONS=0 = the product before): a guide chain is also
    // added when every intron of it is in a primary read and a primary read fits it (`guide::gated`); it needs the guide
    // chains as paths, not the assembled ones
    let junctions = match rustle::env_opt::<u8>("RUSTLE_GUIDE_JUNCTIONS") {
        None | Some(1) => true,
        Some(0) => false,
        Some(v) => anyhow::bail!("RUSTLE_GUIDE_JUNCTIONS={v} must be 0 or 1"),
    };
    let mut paths: HashMap<String, Vec<(char, Chain, bool)>> = HashMap::default();
    if partial || junctions {
        for (c, s) in sets.keys() {
            paths.entry(c.clone()).or_default().extend(sets[&(c.clone(), *s)].chains.iter().map(|ch| (*s, ch.clone(), true)));
        }
    }
    if partial {
        for e in tx.values() {
            let ch = chain(&e.1);
            let g = sets.get(&(e.3.to_string(), e.4));
            if !ch.is_empty() && !g.is_some_and(|g| g.chains.contains(&ch)) && verdict(g, &ch, u32::MAX) == Verdict::Keep {
                paths.entry(e.3.to_string()).or_default().push((e.4, ch, false));
            }
        }
        for v in paths.values_mut() {
            v.sort();
            v.dedup();
        }
    }
    // one reader per guide contig, through the .bai: the pass is bgzf-bound, so contigs in parallel are the speedup
    type Counted = (HashMap<Chain, u32>, Vec<u32>, Vec<u32>, rustle::types::HashSet<(i64, i64)>);
    let count = |c: &String, w: &HashMap<Chain, u32>| -> Result<Counted> {
        let mut w = w.clone();
        let pp: &[(char, Chain, bool)] = paths.get(c).map_or(&[], |v| v.as_slice());
        let mut uniq = vec![0u32; pp.len()]; // primary reads that fit this path and no other
        let mut fit = vec![0u32; pp.len()]; // primary reads that fit this path
        let mut seen = rustle::types::HashSet::default(); // introns of the paths that a primary read has
        let mut by: HashMap<(i64, i64), Vec<(usize, usize)>> = HashMap::default();
        for (i, p) in pp.iter().enumerate() {
            for (j, x) in p.1.iter().enumerate() {
                by.entry(*x).or_default().push((i, j));
            }
        }
        let mut reader = rustle::bam::open_bam(bam, 1).with_context(|| format!("open {bam}"))?;
        let header = reader.read_header()?;
        if header.reference_sequences().get_index_of(c.as_bytes()).is_none() {
            return Ok((w, uniq, fit, seen)); // a guide contig the BAM lacks (alt, patch, chrM) has no alignments
        }
        let Some(id) = rustle::bam::seek_to_contig(&mut reader, &header, bam, c)? else { return Ok((w, uniq, fit, seen)) };
        for r in reader.records() {
            let r = r.with_context(|| format!("guide: read {bam}"))?;
            if r.reference_sequence_id().transpose()? != Some(id) {
                break;
            }
            let fl = r.flags();
            if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() {
                continue;
            }
            let Some(st) = r.alignment_start() else { continue };
            let st0 = usize::from(st?) as i64 - 1;
            let (ch, p): (Chain, i64) = rustle::bam::cigar_introns(st0, &r)?;
            if let Some(n) = w.get_mut(&ch) {
                *n += 1;
            }
            if junctions {
                seen.extend(ch.iter().filter(|x| by.contains_key(x)));
            }
            if let Some(cand) = ch.first().and_then(|x| by.get(x)) {
                let hit: Vec<usize> = cand.iter().filter(|&&(i, j)| rustle::guide::fits(&pp[i].1, j, &ch, st0, p)).map(|&(i, _)| i).collect();
                for &i in &hit {
                    fit[i] += 1;
                }
                if let [i] = hit[..] {
                    uniq[i] += 1;
                }
            }
        }
        Ok((w, uniq, fit, seen))
    };
    let pool = rustle::pool(threads)?;
    let counted: Vec<(String, Result<Counted>)> = pool.install(|| {
        use rayon::prelude::*;
        want.par_iter().map(|(c, w)| (c.clone(), count(c, w))).collect()
    });
    let mut want: HashMap<String, HashMap<Chain, u32>> = HashMap::default();
    let mut fit1: HashMap<(&str, char, &Chain), u32> = HashMap::default(); // guide chain -> reads that fit it alone
    let mut fitj: HashMap<(&str, char, &Chain), u32> = HashMap::default(); // guide chain that passes the junction gate -> reads that fit it
    for (c, w) in counted {
        let (w, uniq, fit, seen) = w?;
        if let Some((cs, pp)) = paths.get_key_value(&c) {
            if partial {
                fit1.extend(pp.iter().zip(uniq).filter(|(p, n)| p.2 && *n > 0).map(|(p, n)| ((cs.as_str(), p.0, &p.1), n)));
            }
            if junctions {
                fitj.extend(pp.iter().zip(fit).filter(|(p, n)| p.2 && rustle::guide::gated(&p.1, &seen, *n)).map(|(p, n)| ((cs.as_str(), p.0, &p.1), n)));
            }
        }
        want.insert(c, w);
    }
    // one verdict per chain: the best-supported de novo model of the chain decides for all of them
    let mut best: HashMap<(&str, char, Chain), u32> = HashMap::default();
    for e in tx.values() {
        let k = (e.3, e.4, chain(&e.1));
        let b = best.entry(k).or_insert(0);
        *b = (*b).max(e.2);
    }
    // reads and tag of a guide chain that is added when no de novo model has it
    let support = |c: &str, s: char, ch: &Chain| {
        let full = want.get(c).and_then(|m| m.get(ch)).copied().unwrap_or(0);
        let key = (c, s, ch);
        match (full, fit1.get(&key), fitj.get(&key)) {
            (1.., _, _) => Some((full, "rescued")),
            (_, Some(&n), _) => Some((n, "partial")),
            (_, _, Some(&n)) => Some((n, "junctions")),
            _ => None,
        }
    };
    // RUSTLE_GUIDE_FRAGMENTS=N (opt-in, register 2676; unset or 0 = off): a fragment with >= N reads stays when no guide
    // chain that contains it is written
    let fragments = rustle::env_parse::<u32>("RUSTLE_GUIDE_FRAGMENTS", 0);
    let mut kept_fragments = 0u64;
    let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("create {out}"))?);
    for l in &head {
        writeln!(w, "{l}")?;
    }
    let mut tally: BTreeMap<String, u64> = BTreeMap::new();
    for t in &order {
        let e = &tx[t];
        let ch = chain(&e.1);
        let g = sets.get(&(e.3.to_string(), e.4));
        let reads = best[&(e.3, e.4, ch.clone())];
        let v = verdict(g, &ch, reads);
        *tally.entry(format!("{v:?}")).or_default() += 1;
        let alone = fragments > 0 && v == Verdict::Fragment && reads >= fragments
            && !g.is_some_and(|g| g.containers(&ch).any(|x| best.contains_key(&(e.3, e.4, x.clone())) || support(e.3, e.4, x).is_some()));
        kept_fragments += u64::from(alone);
        if v == Verdict::Keep || alone {
            for l in &e.0 {
                writeln!(w, "{l}")?;
            }
        }
    }
    let (mut added, mut added_partial, mut added_junctions) = (0u64, 0u64, 0u64);
    let mut done: rustle::types::HashSet<(&str, char, Chain)> = rustle::types::HashSet::default();
    for (t, c, s, ex) in &gtx {
        let ch = chain(ex);
        let Some((n, how)) = support(c, *s, &ch) else { continue };
        if best.contains_key(&(c.as_str(), *s, ch.clone())) || !done.insert((c.as_str(), *s, ch)) {
            continue;
        }
        added += 1;
        added_partial += u64::from(how == "partial");
        added_junctions += u64::from(how == "junctions");
        let a = format!("gene_id \"{t}\"; transcript_id \"{t}\"; reads \"{n}\"; guide \"{how}\";");
        writeln!(w, "{c}\tguide\ttranscript\t{}\t{}\t.\t{s}\t.\t{a}", ex[0].0 + 1, ex[ex.len() - 1].1)?;
        for (x, y) in ex {
            writeln!(w, "{c}\tguide\texon\t{}\t{y}\t.\t{s}\t.\t{a}", x + 1)?;
        }
    }
    w.flush()?;
    let mut note = String::new();
    if partial {
        note += &format!("; {added_partial} of them by RUSTLE_GUIDE_PARTIAL=1: no full-chain read, reads that fit no other path");
    }
    if junctions {
        note += &format!("; {added_junctions} of them by the junction gate (RUSTLE_GUIDE_JUNCTIONS=0 = off): no full-chain read, every intron in a read and a read that fits");
    }
    if closed > 0 {
        note += &format!("; {closed} guide transcripts had gaps < {} bases, closed (RUSTLE_GUIDE_CLOSE_GAPS=0 = off)", rustle::guide::MIN_INTRON);
    }
    if fragments > 0 {
        note += &format!("; {kept_fragments} fragments kept by RUSTLE_GUIDE_FRAGMENTS={fragments}: no guide transcript that contains them is written");
    }
    eprintln!("[guide] de novo models {}: {tally:?}; guide transcripts added {added} (full-chain primary alignments, chain not assembled{note})", order.len());
    Ok(())
}

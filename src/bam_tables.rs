//! The hub of the commands that read the BAM (stage copies, haplotypes, placed, usage); `rustle --help` lists them.
//! BAM passes cut the contigs into windows (20 Mb and 5 Mb) and read them in parallel: a record belongs to the window its
//! start is in. Reading each contig whole on one thread gave no gain in a pipeline run on 64 threads (register 2365).

use anyhow::{Context, Result};
use rustle::seq_utils::revcomp_keep_case as rc; // callers pass upper-case sequence
use rustle::{int, quoted};
use clap::{Parser, Subcommand};
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record::data::field::Value;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Write};

#[derive(Parser)]
#[command(name = "bam_tables", about = "Commands that read the BAM")]
pub struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
pub enum Cmd {
    /// Which loci each multimapping read can sit at.
    TieTable {
        gtf: String,
        bam: String,
        tab: String,
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Nested starts with a capped read cluster, nested early ends with a polyA signal.
    CapStage {
        gtf: String,
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 16)]
        threads: usize,
        /// only the self-check of the cap signature, nothing written
        #[arg(long)]
        check_only: bool,
        /// early ends in place of capped starts
        #[arg(long)]
        ends: bool,
        /// the early ends too, from the same pass, into this file (and its .log)
        #[arg(long)]
        ends_out: Option<String>,
    },
    /// Per locus, do tied reads carry its own bases where the exons of the copies differ (row 2206; exons only: row 2636; settings PSV_RULE, PSV_EPS, PSV_MINLACK, PSV_SITES).
    PsvColumn {
        gtf: String,
        ties: String,
        bam: String,
        out: String,
        #[arg(default_value_t = 8)]
        threads: usize,
    },
    /// Per primary alignment the transcript it supports and what was changed on the way.
    Provenance {
        gtf: String,
        bam: String,
        out: String,
        #[arg(long)]
        fasta: Option<String>,
        /// PREFIX.copies.ties.tsv.gz of the same BAM: its reads have a rival within 10 ms
        #[arg(long)]
        ties: Option<String>,
        #[arg(long)]
        shortexons: Option<String>,
        #[arg(long)]
        sequences: Option<String>,
        #[arg(long)]
        copies: Option<String>,
        #[arg(long)]
        polish_reasons: Option<String>,
        /// the score table of the BAM: the reads with a rival within 10 ms, when there is no --ties
        #[arg(long)]
        as_table: Option<String>,
        #[arg(long, default_value_t = 10)]
        window: i64,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Per read near-tied between loci, shared (nothing in the read tells the places apart) or contested.
    ReadClass {
        gtf: String,
        bam: String,
        ties: String,
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        /// the tables of stage `placed`: mark the reads on a sequence the reference lacks
        #[arg(long, value_name = "PREFIX.placed")]
        placed: Option<String>,
        /// also write psv-column's table (same pass over the BAM); its failure is reported and the read classes go on
        #[arg(long, value_name = "OUT.tsv")]
        psv: Option<String>,
    },
    /// The EM over the reads tied between loci, and each locus's copies_status: expressed, shared or homology_only (rows 1905, 1921).
    EmLabel {
        gtf: String,
        bam: String,
        tab: String,
        out: String,
        /// the tie table of the same inputs; made when it is missing or from other inputs
        #[arg(long)]
        ties: String,
        #[arg(long, default_value_t = 2.0)]
        min_em: f64,
        /// T: a place within 10 ms of the read's best has weight exp(-gap / T); 0 = counts only, exact ties alone
        #[arg(long, default_value_t = 1.0)]
        weighted: f64,
        /// leave out the transcripts of the loci under --min-em (else all are kept and labelled)
        #[arg(long)]
        drop: bool,
        /// also per tied read the share the EM gives each candidate locus (not with --weighted 0)
        #[arg(long, value_name = "FILE.tsv.gz")]
        shares: Option<String>,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Two haplotypes per gene from the reads: report | hom-rows | models | compare (stages haplotypes and hapcompare)
    HapPhase {
        #[command(subcommand)]
        cmd: hap::Cmd,
    },
    /// Reads tied between loci (two bands on ms), per-locus count ranges, tie groups.
    EqClasses {
        gtf: String,
        bam: String,
        tab: String,
        out: String,
        /// the wide band: scores within this of the read's best
        #[arg(long, default_value_t = 10.0)]
        window: f64,
        /// the wide band as scores >= this x the best, in place of --window
        #[arg(long)]
        ratio: Option<f64>,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// loci mostly inside this BED are `repeat` and link nothing
        #[arg(long)]
        exclude: Option<String>,
        /// only these contigs (comma-separated)
        #[arg(long)]
        contigs: Option<String>,
        /// also FW_PREFIX.reads.tsv and .placed.tsv, the input of `famwise`
        #[arg(long, value_name = "FW_PREFIX")]
        famwise: Option<String>,
    },
    /// Transcripts joined across loci by tied molecules, from the tables of `eq-classes --famwise`.
    Famwise {
        gtf: String,
        prefix: String,
        #[arg(long)]
        eq_loci: Option<String>,
        #[arg(long, default_value_t = 10.0)]
        window: f64,
        #[arg(long, default_value_t = 1)]
        min_link: i64,
        /// join two transcripts only when the reads tied between them are this share of those reaching the one with fewer (0 = any)
        #[arg(long, default_value_t = 0.5)]
        min_share: f64,
    },
    /// PSI of introns within bunches, with the range placement ties allow.
    PsiBunches {
        gtf: String,
        bam: String,
        tab: String,
        out: String,
        #[arg(long, default_value_t = 10.0)]
        window: f64,
        #[arg(long)]
        ratio: Option<f64>,
        #[arg(long, default_value_t = 3)]
        min_reads: i64,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        #[arg(long)]
        contigs: Option<String>,
        /// also the four counts of every intron, those OUT.tsv drops too
        #[arg(long)]
        introns: Option<String>,
    },
    /// The psi rows keyed by the exon columns of a family.
    PsiFamily {
        psi: String,
        columns: String,
        gff: String,
        out: String,
        #[arg(long, default_value_t = 20)]
        min_bunch: i64,
        /// psi-bunches' --introns dump: with --paf, adds the rows of copies under the read floor
        #[arg(long)]
        introns: Option<String>,
        #[arg(long)]
        paf: Option<String>,
    },
    /// The loci where noncanon-admit can add anything (non-canonical introns passing the read + U12 parts), padded and merged,
    /// as `NAME:START-END` lines for copy_assign --regions (src/noncanon.rs; the driver's RUSTLE_NONCANON second assembly).
    NoncanonRegions {
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 4)]
        threads: usize,
        #[arg(default_value_t = 200_000)]
        pad: i64,
    },
    /// Register 2449 (opt-in, human-only claim): BASE.gtf plus the MAJORITY.gtf transcripts whose chain BASE lacks and whose
    /// every non-canonical intron has a clean, strand-voted, non-sliding read support, a U12 donor + branch point, and an ORF
    /// across it (src/noncanon.rs).
    NoncanonAdmit {
        base: String,
        majority: String,
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 4)]
        threads: usize,
    },
    /// Each end of a multi-exon transcript moves to the most extended end that enough reads reach.
    EndChoice {
        gtf: String,
        bam: String,
        out: String,
        #[arg(default_value = "both")]
        which: String,
        #[arg(default_value_t = 4)]
        threads: usize,
        /// with a genome, a chain also gets a second model at its main 3' end
        #[arg(default_value = "")]
        fasta: String,
    },
    /// `calls DET DUMP OUT`, `reps CALLS GTF BAM PREFIX GENOME | --read`, `table CALLS GTF BAM REPS NEW.bam OUT [ORIG.bam]`.
    PlacedSequences {
        mode: String,
        #[arg(required = true)]
        args: Vec<String>,
        #[arg(long, default_value_t = 1.0)]
        min_subkb: f64,
        #[arg(long, default_value_t = 20)]
        min_reads: i64,
        #[arg(long, default_value_t = 20)]
        min_primaries: i64,
        #[arg(long, default_value_t = 0.01)]
        max_pull: f64,
        #[arg(long, default_value_t = 20)]
        min_other: i64,
        /// reps: the contig is the cluster's read of median length, not the genome with the linked sites written in
        #[arg(long)]
        read: bool,
    },
    /// `confirm CALLS SECOND_DUMP OUT`: is each called cluster seen in a second individual.
    SecondIndividual {
        mode: String,
        calls: String,
        dump: String,
        out: String,
        /// share of sites, cluster reads, other reads
        #[arg(long, default_value = "0.5,5,0")]
        bar: String,
    },
    /// A family's models projected onto its other members, tiered by reads.
    ProjectModels {
        gtf: String,
        copies: String,
        fasta: String,
        bam: String,
        out: String,
        #[arg(long)]
        targets: Option<String>,
        #[arg(long, default_value_t = 16)]
        threads: usize,
        #[arg(long, default_value_t = 0.9)]
        min_cov: f64,
        #[arg(long, default_value_t = 0.85)]
        min_id: f64,
        /// the run's score table (the script's default: ~/runs/human_A119b/a1.molecules.tsv)
        #[arg(long)]
        as_table: Option<String>,
    },
    /// `firstpass BAM GENOME PREFIX [THREADS]`, `gtf PREFIX.tsv OUT.gtf` (SAM on stdin).
    FlairLike {
        mode: String,
        #[arg(required = true)]
        args: Vec<String>,
    },
    /// More expressed sequences than two alleles per locus (register 1983).
    LocusSequences {
        gtf: String,
        bam: String,
        tab: String,
        fasta: String,
        out: String,
        #[arg(long, default_value_t = 3)]
        min_seq_reads: usize,
        #[arg(long, default_value_t = 0.01)]
        alpha: f64,
        /// a last column with the names of the group's primary reads
        #[arg(long)]
        names: bool,
        /// conflicts (register 1985): per cell, the largest set of sequences that pairwise disagree
        #[arg(long, default_value = "sequences", value_parser = ["sequences", "conflicts"])]
        count: String,
        /// every counted sequence: locus, isoform, reads, alleles, read names
        #[arg(long)]
        dump: Option<String>,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        /// RNA editing (register 2011): fold a sequence into the one it differs from only at >= K A>G sites
        #[arg(long, default_value_t = 0)]
        editing: usize,
        #[arg(long, default_value = "AG")]
        editing_change: String,
    },
    /// The places every expressed locus's reads also align to (stage members).
    MemberDiscovery {
        gtf: String,
        bam: String,
        out: String,
        #[arg(long, default_value_t = 5)]
        min_reads: usize,
        #[arg(long, default_value_t = 100)]
        min_bases: i64,
        #[arg(long, default_value_t = 0.3)]
        min_ratio: f64,
        #[arg(long, default_value_t = 0)]
        merge: i64,
        /// the run's score table: each read's best AS (without it a first pass finds it)
        #[arg(long)]
        as_table: Option<String>,
        /// records that start inside an interval of this BED are not read
        #[arg(long)]
        exclude: Option<String>,
        /// a BED of interspersed repeats: column repeat_share, rows at --max-repeat or more left out
        #[arg(long)]
        repeats: Option<String>,
        #[arg(long, default_value_t = 0.5)]
        max_repeat: f64,
        #[arg(long, default_value_t = 1_000_000)]
        neighbour_bp: i64,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Tied reads decided for a cluster of near-identical loci (needs minimap2 on PATH).
    ClusterVerdict {
        gtf: String,
        fasta: String,
        ties: String,
        out: String,
        #[arg(long, default_value_t = 0.99)]
        identity: f64,
        #[arg(long, default_value_t = 10)]
        lead: i64,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        #[arg(long, default_value = "transcript", value_parser = ["transcript", "genomic"])]
        sequence: String,
        #[arg(long, default_value = "single", value_parser = ["single", "complete"])]
        linkage: String,
        #[arg(long)]
        snv: bool,
        /// the paper's criterion: genomic sequence, substitutions only, complete linkage at 1 - 1.5 x 15.3 / 10000
        #[arg(long)]
        paper: bool,
    },
    /// Reads per group of near-identical copies of a family table; --expressed: copies with reads that lead by >= 10 (rows 2613, 2615).
    GroupCounts {
        /// PREFIX.fam.copies.tsv
        copies: String,
        /// PREFIX.fam.copies.fa
        fasta: String,
        bam: String,
        out: String,
        #[arg(long, default_value_t = 0.8)]
        cover: f64,
        #[arg(long, default_value_t = 0.99)]
        identity: f64,
        /// the tie table (PREFIX.copies.ties.tsv.gz): columns clear_reads and expressed
        #[arg(long)]
        expressed: Option<String>,
        #[arg(long, default_value_t = 3)]
        min_clear: u64,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Reads whose primary another copy's known alleles explain better (row 2604): `table GENES.tsv GENOME.fa OUT.tsv ALLELES.fa ...`,
    /// `label TABLE.tsv IN.bam OUT.tsv [--bam OUT.bam]`.
    PanelPsv {
        mode: String,
        #[arg(required = true)]
        args: Vec<String>,
        /// label: also a copy of IN.bam with the moved reads' primaries at their new places
        #[arg(long)]
        bam: Option<String>,
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
    /// Partial copies of named genes, located from the genes' own reads, and which are exons there (rows 2614, 2616, 2617).
    PartialCopies(partial_copies::Args),
    /// Copies of known genes that the annotation does not have, from gene models or family graphs on the genome (row 2621).
    UnannotatedCopies(unannotated::Args),
    /// What `unannotated-copies` finds of copies that are known: annotated ones hidden, or planted ones with simulated reads.
    UnannotatedBench {
        #[command(subcommand)]
        step: unannotated_bench::Step,
    },
    /// IsoCon's test on the tied reads of each group of loci (register 1926).
    RecurrenceTest {
        gtf: String,
        bam: String,
        tab: String,
        fasta: String,
        out: String,
        #[arg(long, default_value_t = 0.01)]
        alpha: f64,
        #[arg(long, default_value_t = 5.0)]
        min_test_ratio: f64,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        #[arg(long, default_value_t = 2)]
        min_reads: usize,
        /// an isoform with more distinct variant patterns is not tested (0 = no limit)
        #[arg(long, default_value_t = 1000)]
        max_patterns: usize,
        /// the shared tie table (rustle tie-table)
        #[arg(long)]
        ties: Option<String>,
        /// RNA editing (register 2011): a sequence that differs from another only at >= K A>G sites joins it
        #[arg(long, default_value_t = 0)]
        editing: usize,
        #[arg(long, default_value = "AG")]
        editing_change: String,
    },
    /// Reads of known origin planted at gene families, and the scores of assemblies of them (stage `copies_bench`).
    CopiesBench {
        #[command(subcommand)]
        step: copies_bench::Step,
    },
    /// Members of multi-copy families that have reads but no transcript in FINAL.gtf (row 2605; needs mmseqs and minimap2 on PATH).
    FamilyMembers {
        gtf: String,
        /// PREFIX.ranked.gtf: its tiers 2 and 3 are candidates
        ranked: String,
        bam: String,
        fasta: String,
        /// the added models only
        out: String,
        #[arg(default_value_t = 8)]
        threads: usize,
    },
    /// The assembled loci that the reads of each rescued transcript also align to: attribute rescue_group and a table (rows 2591 / 2592).
    RescueGroup {
        gtf: String,
        bam: String,
        out: String,
        tsv: String,
        #[arg(default_value_t = 4)]
        threads: usize,
    },
    /// Reads and CPM per family and per group of near-identical copies, every read counted once (stage copies, RUSTLE_COPIES_CLUSTERS=1).
    FamilyExpression {
        prefix: String,
        /// default PREFIX.copies.cluster_loci.tsv
        #[arg(long)]
        clusters: Option<String>,
        /// the tables of stage `placed`: also a row per sequence the genome lacks; needs --bam
        #[arg(long, value_name = "PREFIX.placed")]
        placed: Option<String>,
        #[arg(long)]
        bam: Option<String>,
        /// default PREFIX.copies.family_expression.tsv
        #[arg(long)]
        out: Option<String>,
    },
    /// Families between samples: reads, fold change of a family, share of its groups, on the loci of one pooled run.
    FamilyCompare(family_compare::Args),
    /// Per family the share of its reads that fit several places (PREFIX.copies.copies.tsv, PREFIX.copies.merged_counts.tsv).
    FamilyReadClasses { copies: String, merged_counts: String, out: String },
    /// Expression of named gene families counted on annotated genes, straight from the BAM.
    AnnotExpression {
        #[command(subcommand)]
        cmd: annot_expression::Cmd,
    },
    /// Is a sequence the genome lacks (stage placed) an allele or an extra copy, looked up in other people's haplotypes (one FASTA per line of PANEL).
    PlacedLabel {
        prefix: String,
        fasta: String,
        bam: String,
        panel: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// SAM text on stdin (minimap2 -a) -> OUT.bam in coordinate order and OUT.bam.bai; prints the number of primary alignments.
    BamSort {
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        /// memory for the records, in GB; more input goes through files beside OUT
        #[arg(long, default_value_t = 16)]
        mem_gb: usize,
    },
    /// Write BAM.bai.
    BamIndex {
        bam: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Sorted BAMs of the same genome -> one sorted BAM and its index.
    BamMerge {
        out: String,
        #[arg(required = true)]
        bams: Vec<String>,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Records on the regions of a BED (each once), of the reads named in a file, without some flags -> OUT.bam and its index.
    BamSelect {
        bam: String,
        out: String,
        #[arg(long)]
        bed: Option<String>,
        /// one read name per line
        #[arg(long)]
        names: Option<String>,
        /// leave out records with any of these flags (2304 = all but the primary line of a read)
        #[arg(long, default_value_t = 0)]
        exclude: u16,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// The reads of a BAM as FASTQ on stdout, each once, as they were sequenced.
    BamFastq {
        bam: String,
        /// only the reads' names, one per line
        #[arg(long)]
        names: bool,
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
    /// Contig, length and records (mapped and unmapped) from the header and the index; --primary counts primary alignments, reading the BAM.
    BamContigs {
        bam: String,
        #[arg(long)]
        primary: bool,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Write FASTA.fai.
    FastaIndex { fasta: String },
    /// BED12 of the reads for `flair collapse -q`, as `flair align` writes it, from an existing BAM: FLAIR sees the other tools' alignments.
    BamToBed12 { bam: String, bed: String },
}

/// `bam-contigs`
fn bam_contigs(bam: &str, primary: bool, threads: usize) -> Result<String> {
    let counts: Vec<String> = if primary {
        let mut r = rustle::bam_file::Raw::open(bam, threads)?;
        let (mut n, mut b) = (vec![0usize; r.contigs.len()], Vec::new());
        while r.next(&mut b)? {
            let p = rustle::bam_file::place(&b);
            if p.tid >= 0 && rustle::bam_file::flag(&b) & 0x904 == 0 {
                n[p.tid as usize] += 1;
            }
        }
        n.iter().map(|x| x.to_string()).collect()
    } else if std::path::Path::new(&format!("{bam}.bai")).exists() {
        rustle::bam::contig_record_counts(bam)?.iter().map(|x| x.1.map_or("NA".into(), |n| n.to_string())).collect()
    } else {
        vec!["NA".into(); rustle::bam::contig_lengths(bam)?.len()]
    };
    Ok(rustle::bam::contig_lengths(bam)?.iter().zip(counts).map(|((c, l), n)| format!("{c}\t{l}\t{n}\n")).collect())
}

pub fn main(argv: Vec<String>) -> Result<()> {
    use rustle::bam_file;
    match Cli::parse_from(argv).cmd {
        Cmd::BamSort { out, threads, mem_gb } => {
            let n = rustle::pool(threads)?.install(|| bam_file::sort(std::io::stdin(), &out, mem_gb.max(1) << 30))?;
            println!("{n}");
            Ok(())
        }
        Cmd::BamIndex { bam, threads } => bam_file::index(&bam, threads),
        Cmd::BamMerge { out, bams, threads } => rustle::pool(threads)?.install(|| bam_file::merge(&bams, bam_file::joined_header(&bams)?.as_bytes(), &out)),
        Cmd::BamSelect { bam, out, bed, names, exclude, threads } => {
            let bed = bed.map(|p| -> Result<Vec<(String, i64, i64)>> {
                let t = std::fs::read_to_string(&p).with_context(|| format!("read {p}"))?;
                t.lines().filter(|l| !l.is_empty()).map(|l| {
                    let f: Vec<&str> = l.split('\t').collect();
                    anyhow::ensure!(f.len() >= 3, "{p}: not a BED line: {l}");
                    Ok((f[0].to_string(), int(f[1])?, int(f[2])?))
                }).collect()
            }).transpose()?;
            let names = names.map(|p| std::fs::read(&p).with_context(|| format!("read {p}"))).transpose()?;
            let names: Option<HashSet<Vec<u8>>> = names.map(|t| t.split(|c| *c == b'\n').filter(|l| !l.is_empty()).map(<[u8]>::to_vec).collect());
            let n = rustle::pool(threads)?.install(|| bam_file::select(&bam, &out, bed.as_deref(), names.as_ref(), exclude, threads.min(16)))?;
            eprintln!("bam-select: {n} records -> {out}");
            Ok(())
        }
        Cmd::BamFastq { bam, names, threads } => {
            let mut w = BufWriter::with_capacity(1 << 20, std::io::stdout().lock());
            bam_file::fastq(&bam, names, threads, &mut w)?;
            Ok(w.flush()?)
        }
        Cmd::BamContigs { bam, primary, threads } => {
            print!("{}", bam_contigs(&bam, primary, threads)?);
            Ok(())
        }
        Cmd::FastaIndex { fasta } => bam_file::fasta_index(&fasta),
        Cmd::TieTable { gtf, bam, tab, out, threads } => tie_table(&gtf, &bam, &tab, &out, threads, false).map(|_| ()),
        Cmd::CapStage { gtf, bam, fasta, out, threads, check_only, ends, ends_out } => cap_stage(&gtf, &bam, &fasta, &out, threads, check_only, ends, ends_out.as_deref()),
        Cmd::PsvColumn { gtf, ties, bam, out, threads } => psv_column(&gtf, &ties, &bam, &out, threads),
        Cmd::Provenance { gtf, bam, out, fasta, ties, shortexons, sequences, copies, polish_reasons, as_table, window, threads } => {
            if let Some(t) = &as_table {
                check_table(t, &bam)?;
            }
            provenance(&gtf, &bam, &out, fasta.as_deref(), as_table.as_deref(), [ties.as_deref(), shortexons.as_deref(), sequences.as_deref(), copies.as_deref(), polish_reasons.as_deref()], window, threads)
        }
        Cmd::ReadClass { gtf, bam, ties, out, threads, placed, psv } => read_class(&gtf, &bam, &ties, &out, threads, placed.as_deref(), psv.as_deref()),
        Cmd::BamToBed12 { bam, bed } => bed12::bam_to_bed12(&bam, &bed),
        Cmd::CopiesBench { step } => copies_bench::run(step),
        Cmd::EmLabel { gtf, bam, tab, out, ties, min_em, weighted, drop, shares, threads } => em_label(&gtf, &bam, &tab, &out, &ties, min_em, weighted, drop, shares.as_deref(), threads),
        Cmd::HapPhase { cmd } => hap::main(cmd),
        Cmd::EqClasses { gtf, bam, tab, out, window, ratio, threads, exclude, contigs, famwise } => {
            if famwise.is_some() && ratio.is_some() {
                eprintln!("rustle eq-classes: --famwise needs the window band (no --ratio)");
                std::process::exit(2);
            }
            eq_classes::eq_classes(&gtf, &bam, &tab, &out, eq_classes::Band { window, ratio }, threads, exclude.as_deref(), contigs.as_deref(), famwise.as_deref())
        }
        Cmd::Famwise { gtf, prefix, eq_loci, window, min_link, min_share } => eq_classes::famwise(&gtf, &prefix, eq_loci.as_deref(), window, min_link, min_share),
        Cmd::PsiBunches { gtf, bam, tab, out, window, ratio, min_reads, threads, contigs, introns } => {
            let band = eq_classes::Band { window, ratio };
            psi::psi_bunches(&gtf, &bam, &eq_classes::load_ties(&tab, band)?, &out, band, min_reads, threads, contigs.as_deref(), introns.as_deref())
        }
        Cmd::PsiFamily { psi, columns, gff, out, min_bunch, introns, paf } => psi::psi_family(&psi, &columns, &gff, &out, min_bunch, introns.as_deref(), paf.as_deref()),
        Cmd::EndChoice { gtf, bam, out, which, threads, fasta } => end_choice(&gtf, &bam, &out, &which, threads, &fasta),
        Cmd::NoncanonRegions { bam, fasta, out, threads, pad } => noncanon::noncanon_regions(&bam, &fasta, &out, threads, pad),
        Cmd::NoncanonAdmit { base, majority, bam, fasta, out, threads } => noncanon::noncanon_admit(&base, &majority, &bam, &fasta, &out, threads),
        Cmd::PlacedSequences { mode, args, min_subkb, min_reads, min_primaries, max_pull, min_other, read } => match (mode.as_str(), &args[..]) {
            ("calls", [det, dump, out]) => placed::calls(det, dump, out, min_subkb, min_reads, min_primaries),
            ("reps", [calls, gtf, bam, out]) if read => placed::reps(calls, gtf, bam, out, None),
            ("reps", [calls, gtf, bam, out, genome]) if !read => placed::reps(calls, gtf, bam, out, Some(genome)),
            ("reps", _) => anyhow::bail!("placed_sequences reps: CALLS.tsv ASSEMBLY.gtf BAM OUT_PREFIX GENOME.fa, or the first four with --read"),
            ("table", [calls, gtf, bam, reps, new, out, rest @ ..]) => placed::table(calls, gtf, bam, reps, new, out, rest.first().map(String::as_str), max_pull, min_other),
            _ => anyhow::bail!("placed-sequences: calls DET DUMP OUT | reps CALLS GTF BAM PREFIX [GENOME] | table CALLS GTF BAM REPS NEW.bam OUT [ORIG.bam]"),
        },
        Cmd::SecondIndividual { mode, calls, dump, out, bar } => {
            anyhow::ensure!(mode == "confirm", "second-individual: only `confirm CALLS SECOND_DUMP OUT` is in Rust");
            placed::confirm(&calls, &dump, &out, &bar)
        }
        Cmd::ProjectModels { gtf, copies, fasta, bam, out, targets, threads, min_cov, min_id, as_table } => {
            let tab = as_table.unwrap_or_else(|| format!("{}/runs/human_A119b/a1.molecules.tsv", std::env::var("HOME").unwrap_or_default()));
            project_models::project_models(&gtf, &copies, &fasta, &bam, &out, &project_models::Opt { targets: targets.as_deref(), threads, min_cov, min_id, as_table: &tab })
        }
        Cmd::FlairLike { mode, args } => match (mode.as_str(), &args[..]) {
            ("firstpass", [bam, fasta, pre, rest @ ..]) => flair_like::firstpass(bam, fasta, pre, rest.first().map_or(Ok(32), |t| t.parse())?),
            ("gtf", [tsv, out]) => flair_like::gtf(tsv, out),
            _ => anyhow::bail!("flair-like: firstpass BAM GENOME PREFIX [THREADS] | gtf PREFIX.tsv OUT.gtf"),
        },
        Cmd::LocusSequences { gtf, bam, tab, fasta, out, min_seq_reads, alpha, names, count, dump, threads, editing, editing_change } => locus_sequences::locus_sequences(&locus_sequences::Args {
            gtf: &gtf,
            bam: &bam,
            tab: &tab,
            fasta: &fasta,
            out: &out,
            min_seq_reads,
            alpha,
            names,
            conflicts: count == "conflicts",
            dump: dump.as_deref(),
            threads,
            editing,
            change: &editing_change,
        }),
        Cmd::MemberDiscovery { gtf, bam, out, min_reads, min_bases, min_ratio, merge, as_table, exclude, repeats, max_repeat, neighbour_bp, threads } => member_discovery::member_discovery(&member_discovery::Args {
            gtf: &gtf,
            bam: &bam,
            out: &out,
            min_reads,
            min_bases,
            min_ratio,
            merge,
            as_table: as_table.as_deref(),
            exclude: exclude.as_deref(),
            repeats: repeats.as_deref(),
            max_repeat,
            neighbour_bp,
            threads,
        }),
        Cmd::ClusterVerdict { gtf, fasta, ties, out, identity, lead, threads, sequence, linkage, snv, paper } => cluster_verdict::cluster_verdict(&cluster_verdict::Args {
            gtf: &gtf,
            fasta: &fasta,
            ties: &ties,
            out: &out,
            identity: if paper { 1.0 - 1.5 * 15.3 / 10000.0 } else { identity },
            lead,
            threads,
            genomic: paper || sequence == "genomic",
            complete: paper || linkage == "complete",
            snv: paper || snv,
        }),
        Cmd::GroupCounts { copies, fasta, bam, out, cover, identity, expressed, min_clear, threads } => group_counts::group_counts(&group_counts::Args {
            copies: &copies,
            fasta: &fasta,
            bam: &bam,
            out: &out,
            cover,
            identity,
            expressed: expressed.as_deref(),
            min_clear,
            threads,
        }),
        Cmd::PanelPsv { mode, args, bam, threads } => match (mode.as_str(), &args[..]) {
            ("table", [genes, genome, out, alleles @ ..]) if !alleles.is_empty() => panel_psv::table(genes, genome, out, alleles),
            ("label", [tab, input, out]) => panel_psv::label(tab, input, out, bam.as_deref(), threads),
            _ => anyhow::bail!("panel-psv: table GENES.tsv GENOME.fa OUT.tsv ALLELES.fa [...] | label TABLE.tsv IN.bam OUT.tsv [--bam OUT.bam] [--threads N]"),
        },
        Cmd::PartialCopies(a) => partial_copies::run(&a),
        Cmd::UnannotatedCopies(a) => unannotated::run(&a),
        Cmd::UnannotatedBench { step } => unannotated_bench::run(step),
        Cmd::RecurrenceTest { gtf, bam, tab, fasta, out, alpha, min_test_ratio, threads, min_reads, max_patterns, ties, editing, editing_change } => recurrence::recurrence_test(&recurrence::Args {
            gtf: &gtf,
            bam: &bam,
            tab: &tab,
            fasta: &fasta,
            out: &out,
            alpha,
            ratio: min_test_ratio,
            threads,
            min_reads,
            max_patterns,
            ties: ties.as_deref(),
            editing,
            change: &editing_change,
        }),
        Cmd::FamilyMembers { gtf, ranked, bam, fasta, out, threads } => rustle::pool(threads)?.install(|| family_members::family_members(&gtf, &ranked, &bam, &fasta, &out, threads)),
        Cmd::RescueGroup { gtf, bam, out, tsv, threads } => rustle::pool(threads)?.install(|| rescue_group::rescue_group(&gtf, &bam, &out, &tsv)),
        Cmd::FamilyExpression { prefix, clusters, placed, bam, out } => family_expression::family_expression(&prefix, clusters, placed.as_deref(), bam.as_deref(), out),
        Cmd::FamilyCompare(a) => family_compare::run(a),
        Cmd::FamilyReadClasses { copies, merged_counts, out } => family_read_classes::family_read_classes(&copies, &merged_counts, &out),
        Cmd::AnnotExpression { cmd } => annot_expression::run(cmd),
        Cmd::PlacedLabel { prefix, fasta, bam, panel, threads } => placed_label::placed_label(&prefix, &fasta, &bam, &panel, threads),
    }
}

mod annot_expression;
mod family_compare;
mod family_expression;
mod family_read_classes;
pub(crate) mod placed_label;
pub mod eq_classes;
mod family_members;
pub mod hap; // hap::stats: Fisher and chi-square for the usage tests
mod noncanon;
pub mod psi;
mod cluster_verdict;
pub(crate) mod copies_bench;
mod bed12;
mod group_counts;
mod panel_psv;
mod partial_copies;
mod unannotated;
mod unannotated_bench;
mod locus_sequences;
mod member_discovery;
pub mod recurrence;
mod rescue_group;

type Iv = (i64, i64);
const BAND: i64 = 10;
const OUTSIDE: u32 = u32::MAX;


use rustle::open_text as lines;

/// The windows of every contig of `contigs` (name, length): (contig, lo, hi), 0-based half-open, in header order.
fn windows<'a>(bam: &str, contigs: &'a [(String, u64)], step: u64) -> Vec<(&'a str, u64, u64)> {
    contigs.iter().flat_map(|(c, n)| rustle::bam::windows(bam, c, *n, step).into_iter().map(move |(lo, hi)| (c.as_str(), lo, hi))).collect()
}

/// Contig names and lengths of a BAM, in header order.
fn contigs_of(bam: &str) -> Result<Vec<(String, u64)>> {
    Ok(rustle::bam::contig_lengths(bam)?.into_iter().map(|(k, n)| (k, n as u64)).collect())
}

/// The mapped records of `contig` that overlap [a, z), in file order, with their starts (pysam's fetch).
pub(crate) fn fetch(bam: &str, contig: &str, a: i64, z: i64, mut f: impl FnMut(&noodles_bam::Record, i64) -> Result<()>) -> Result<()> {
    let a = a.max(0);
    rustle::bam::records_before(bam, contig, a as u64, 0, z.max(0) as u64, |r, start| {
        if r.flags().is_unmapped() || rustle::bam::cigar_introns(start, r)?.1 <= a { Ok(()) } else { f(r, start) }
    })
}

/// A sorted SAM text as an indexed BAM.
#[cfg(test)]
pub(crate) fn toy_bam(path: &std::path::Path, sam: &str) -> String {
    use noodles_sam::alignment::io::Write as _;
    let mut r = noodles_sam::io::Reader::new(sam.as_bytes());
    let header = r.read_header().unwrap();
    let mut w = noodles_bam::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_header(&header).unwrap();
    for x in r.records() {
        w.write_alignment_record(&header, &x.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
    let mut r = noodles_bam::io::Reader::new(std::fs::File::open(path).unwrap());
    r.read_header().unwrap();
    let (mut ix, mut at, mut rec) = (noodles_csi::binning_index::Indexer::default(), r.get_ref().virtual_position(), noodles_bam::Record::default());
    while r.read_record(&mut rec).unwrap() != 0 {
        let end = r.get_ref().virtual_position();
        let ctx = (rec.reference_sequence_id().unwrap().unwrap(), rec.alignment_start().unwrap().unwrap(), noodles_sam::alignment::Record::alignment_end(&rec).unwrap().unwrap(), true);
        ix.add_record(Some(ctx), noodles_csi::binning_index::index::reference_sequence::bin::Chunk::new(at, end)).unwrap();
        at = end;
    }
    let ix: noodles_bam::bai::Index = ix.build(header.reference_sequences().len());
    noodles_bam::bai::write(format!("{}.bai", path.display()), &ix).unwrap();
    path.display().to_string()
}

use rustle::bam::{each_record, records_before};

/// The loci of an assembly as eq_classes.load_loci reads them.
struct Loci {
    names: Vec<String>,
    /// contig -> strand -> exons sorted by (start, end, locus name) with the locus, their starts, the longest exon; 1-based
    /// closed (nested, so a record's lookup borrows its contig and strand instead of building a key)
    gex: HashMap<String, HashMap<String, (Vec<(i64, i64, u32)>, Vec<i64>, i64)>>,
    /// per locus: its transcripts' junctions (exon end, next exon start), 1-based
    junc: Vec<HashSet<Iv>>,
}

impl Loci {
    fn name(&self, g: u32) -> &str {
        if g == OUTSIDE { "outside" } else { &self.names[g as usize] }
    }
    /// per locus its exons (all transcripts, joined), 1-based closed, sorted
    fn exons(&self) -> Vec<Vec<Iv>> {
        let mut ex = vec![Vec::new(); self.names.len()];
        self.gex.values().flat_map(|m| m.values()).flat_map(|v| &v.0).for_each(|&(a, b, g)| ex[g as usize].push((a, b)));
        ex.iter_mut().for_each(|e| {
            e.sort_unstable();
            *e = crate::annot_utils::merge_exons(e);
        });
        ex
    }
}

fn load_loci(gtf: &str) -> Result<Loci> {
    let mut id: HashMap<String, u32> = HashMap::new();
    let mut names: Vec<String> = Vec::new();
    let mut ex: Vec<HashSet<Iv>> = Vec::new();
    let mut loc: Vec<(String, String)> = Vec::new();
    let mut txex: HashMap<(u32, String), Vec<Iv>> = HashMap::new();
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue; // transcript lines only give the locus its display name, which no table here prints
        }
        let g = quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: an exon line without gene_id: {l}"))?;
        let g = *id.entry(g.to_string()).or_insert_with(|| {
            names.push(g.to_string());
            ex.push(HashSet::new());
            loc.push(Default::default());
            names.len() as u32 - 1
        });
        let e = (int(f[3])?, int(f[4])?);
        ex[g as usize].insert(e);
        loc[g as usize] = (f[0].to_string(), f[6].to_string());
        if let Some(t) = quoted(f[8], "transcript_id \"") {
            txex.entry((g, t.to_string())).or_default().push(e);
        }
    }
    let mut junc = vec![HashSet::new(); names.len()];
    for ((g, _), mut e) in txex {
        e.sort_unstable();
        junc[g as usize].extend(rustle::introns_of(&e));
    }
    let union = std::env::var("RUSTLE_LOCUS_EXON_UNION").map_or(true, |v| v != "0");
    let mut by: HashMap<(String, String), Vec<(i64, i64, u32)>> = HashMap::new();
    for (g, e) in ex.iter().enumerate() {
        let mut e: Vec<Iv> = e.iter().copied().collect();
        e.sort_unstable();
        if union {
            e = crate::annot_utils::merge_exons(&e);
        }
        let (c, st) = &loc[g];
        for s in crate::annot_utils::strands(st) {
            by.entry((c.clone(), s.to_string())).or_default().extend(e.iter().map(|&(a, b)| (a, b, g as u32)));
        }
    }
    let mut gex: HashMap<String, HashMap<String, _>> = HashMap::new();
    for ((c, s), mut v) in by {
        v.sort_unstable_by(|x, y| (x.0, x.1, &names[x.2 as usize]).cmp(&(y.0, y.1, &names[y.2 as usize])));
        let (starts, longest) = (v.iter().map(|x| x.0).collect(), v.iter().map(|x| x.1 - x.0).max().unwrap());
        gex.entry(c).or_default().insert(s, (v, starts, longest));
    }
    Ok(Loci { names, gex, junc })
}

/// eq_classes.load_ties for `ms` and the 10-wide band: {read: best score} for the reads a second record can tie or whose
/// primary is not their best record.
fn load_ties(tab: &str) -> Result<HashMap<Vec<u8>, i64>> {
    let mut out = HashMap::new();
    for l in lines(tab)?.lines() {
        let l = l?;
        if l.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() <= 8 {
            eprintln!("eq_classes: {tab} has no ms columns ({} fields); rebuild it with as_table or pass --score AS", f.len());
            std::process::exit(1);
        }
        let (b, s) = (int(f[6])?, int(f[7])?);
        if b > 0 && (s >= b - BAND || f[8] == "NA" || int(f[8])? < b) {
            out.insert(f[0].as_bytes().to_vec(), b); // NA: the BAM holds only secondaries of the molecule
        }
    }
    Ok(out)
}

/// One record as the scan needs it.
pub(crate) struct Rec {
    pub blocks: Vec<Iv>, // aligned blocks, 1-based closed
    pub junctions: Vec<Iv>, // (exon end, next exon start), 1-based
    pub secondary: bool,
    ms: Option<i64>,
    pub strand: &'static str,
}

pub(crate) fn parse(r: &noodles_bam::Record) -> Result<Option<Rec>> {
    let fl = r.flags();
    if fl.is_unmapped() || fl.is_supplementary() {
        return Ok(None);
    }
    let Some(st) = r.alignment_start() else { return Ok(None) };
    let start = usize::from(st?) as i64 - 1;
    let (mut p, mut blocks, mut junctions) = (start, Vec::<(i64, i64)>::new(), Vec::new());
    for op in r.cigar().iter() {
        let op = op?;
        let n = op.len() as i64;
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                // touching blocks (=/X runs, an insertion between) are one: the same bases for locus_of's overlap sums
                match blocks.last_mut() {
                    Some(b) if b.1 == p => b.1 = p + n,
                    _ => blocks.push((p + 1, p + n)),
                }
                p += n;
            }
            Kind::Deletion => p += n,
            Kind::Skip => {
                junctions.push((p, p + n + 1));
                p += n;
            }
            _ => {}
        }
    }
    let data = r.data();
    let ms = match data.get(b"ms") {
        Some(v) => Some(v?.as_int().context("the ms tag is not a whole number")?),
        None => None,
    };
    // minimap2's ts:A:- says the transcript runs against the read
    let against = match data.get(b"ts") {
        Some(v) => match v? {
            Value::Character(c) => c == b'-',
            Value::String(s) => { let s: &[u8] = s.as_ref(); s == b"-" },
            _ => false,
        },
        None => false,
    };
    Ok(Some(Rec { blocks, junctions, secondary: fl.is_secondary(), ms, strand: if fl.is_reverse_complemented() != against { "-" } else { "+" } }))
}

/// The locus of a record: the most exon bases on the transcript's strand, but for a spliced read a locus whose transcripts
/// hold EVERY intron of the read comes first (eq_classes.pick_locus; RUSTLE_LOCUS_BY_JUNCTIONS=0 = bases alone).
fn locus_of(loci: &Loci, contig: &str, r: &Rec, by_junctions: bool) -> u32 {
    let Some((ivs, starts, longest)) = loci.gex.get(contig).and_then(|m| m.get(r.strand)) else { return OUTSIDE };
    let mut ov: Vec<(u32, i64)> = Vec::new();
    for &(s, e) in &r.blocks {
        let mut i = starts.partition_point(|x| *x < s - longest);
        while i < ivs.len() && ivs[i].0 <= e {
            let o = e.min(ivs[i].1) - s.max(ivs[i].0) + 1;
            if o > 0 {
                match ov.iter_mut().find(|x| x.0 == ivs[i].2) {
                    Some(x) => x.1 += o,
                    None => ov.push((ivs[i].2, o)),
                }
            }
            i += 1;
        }
    }
    if ov.len() > 1 && by_junctions && !r.junctions.is_empty() {
        let full: Vec<(u32, i64)> = ov.iter().copied().filter(|(g, _)| r.junctions.iter().all(|j| loci.junc[*g as usize].contains(j))).collect();
        if !full.is_empty() && full.len() < ov.len() {
            ov = full;
        }
    }
    ov.iter().max_by(|a, b| (a.1, loci.name(a.0)).cmp(&(b.1, loci.name(b.0)))).map_or(OUTSIDE, |x| x.0)
}

/// What one contig gives: reads placed alone per locus, the (read, locus, gap, of a primary) rows in file order.
type Part = (HashMap<u32, u64>, Vec<(Vec<u8>, u32, i64, bool)>);

fn scan(bam: &str, (contig, lo, hi): (&str, u64, u64), loci: &Loci, ties: &HashMap<Vec<u8>, i64>, by_junctions: bool) -> Result<Part> {
    let (mut placed, mut pairs): Part = (HashMap::new(), Vec::new());
    each_record(bam, contig, lo, hi, |rec, _| {
        let name: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
        let best = ties.get(name).copied();
        if best.is_none() && rec.flags().is_secondary() {
            return Ok(()); // most secondaries: dropped before their CIGAR is read
        }
        let Some(r) = parse(rec)? else { return Ok(()) };
        match best {
            None if r.secondary => return Ok(()),
            Some(b) if r.secondary && r.ms.with_context(|| format!("a secondary record of {} has no ms tag", String::from_utf8_lossy(name)))? < b - BAND => return Ok(()),
            _ => {}
        }
        let g = locus_of(loci, contig, &r, by_junctions);
        match best {
            None => *placed.entry(g).or_default() += 1,
            Some(b) => pairs.push((name.to_vec(), g, r.ms.map_or(0, |m| (b - m).max(0)), !r.secondary)),
        }
        Ok(())
    })?;
    Ok((placed, pairs))
}

/// Python's json.dumps of a string.
fn json_str(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o += "\\\"",
            '\\' => o += "\\\\",
            '\n' => o += "\\n",
            '\r' => o += "\\r",
            '\t' => o += "\\t",
            '\u{8}' => o += "\\b",
            '\u{c}' => o += "\\f",
            c if (c as u32) < 0x20 || (c as u32) > 0x7e => {
                let mut b = [0u16; 2];
                c.encode_utf16(&mut b).iter().for_each(|u| o += &format!("\\u{u:04x}"));
            }
            c => o.push(c),
        }
    }
    o + "\""
}

/// tie_table.signature as json.dumps writes it: path, size and time of each input, the score, the band, the rule version.
fn signature(paths: [&str; 3]) -> Result<String> {
    let mut parts = Vec::new();
    for p in paths {
        let md = std::fs::metadata(p).with_context(|| format!("stat {p}"))?;
        // os.path.abspath: joined to the working directory and normalised by its text, links not followed
        let mut abs: Vec<String> = Vec::new();
        let full = if p.starts_with('/') { p.to_string() } else { format!("{}/{p}", std::env::current_dir()?.display()) };
        for c in full.split('/') {
            match c {
                "" | "." => {}
                ".." => {
                    abs.pop();
                }
                c => abs.push(c.to_string()),
            }
        }
        let mtime = md.modified()?.duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0);
        parts.push(format!("[{}, {}, {mtime}]", json_str(&format!("/{}", abs.join("/"))), md.len()));
    }
    let env = |k: &str| std::env::var(k).unwrap_or_else(|_| "1".to_string());
    let version = format!("{}{}", if env("RUSTLE_LOCUS_EXON_UNION") == "0" { "v1" } else { "v4" }, if env("RUSTLE_LOCUS_BY_JUNCTIONS") != "0" { "" } else { "-bases" });
    Ok(format!("[{}, \"ms\", {BAND}, \"{version}\"]", parts.join(", ")))
}

/// tie_table.check_table: stop when the score table was made from another BAM (its header records the BAM's size)
fn check_table(tab: &str, bam: &str) -> Result<()> {
    let mut first = String::new();
    lines(tab)?.read_line(&mut first)?;
    if let Some(n) = first.split("\tbam_bytes=").nth(1).map(|x| x.chars().take_while(|c| c.is_ascii_digit()).collect::<String>()).filter(|n| !n.is_empty()) {
        let size = std::fs::metadata(bam).with_context(|| format!("stat {bam}"))?.len();
        if n.parse::<u64>().ok() != Some(size) {
            eprintln!("tie_table: {tab} was made from a BAM of {n} bytes; {bam} has {size}");
            std::process::exit(1);
        }
    }
    Ok(())
}

/// -> true when a table of the same inputs was found; with `quiet_reuse` its summary line is then left to the caller, which
/// parses the table anyway.
fn tie_table(gtf: &str, bam: &str, tab: &str, out: &str, threads: usize, quiet_reuse: bool) -> Result<bool> {
    check_table(tab, bam)?;
    let sig = format!("#tie_table\t{}", signature([gtf, bam, tab])?);
    let placed_path = format!("{out}.placed.tsv");
    // a table made from the same inputs is read, not made again
    if std::path::Path::new(out).exists() && std::path::Path::new(&placed_path).exists() {
        let mut r = lines(out)?;
        let mut head = String::new();
        r.read_line(&mut head)?;
        if head.trim_end_matches('\n') == sig {
            if quiet_reuse {
                eprintln!("tie_table: read from {out}");
                return Ok(true);
            }
            let (mut reads, mut rows): (HashSet<String>, usize) = (HashSet::new(), 0);
            for l in r.lines().skip(1) {
                reads.insert(l?.split('\t').next().unwrap_or("").to_string());
                rows += 1;
            }
            let mut alone = 0;
            for l in lines(&placed_path)?.lines().skip(1) {
                alone += int(l?.split('\t').nth(1).context("a short line in the placed table")?)?;
            }
            eprintln!("tie_table: read from {out}");
            println!("tie_table: {} reads with a rival within 10 ms, {rows} (read, locus) rows, {alone} reads placed alone -> {out}", reads.len());
            return Ok(true);
        }
    }
    let loci = load_loci(gtf)?;
    let ties = load_ties(tab)?;
    let by_junctions = std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0");
    let contigs = contigs_of(bam)?;
    let pool = rustle::pool(threads)?;
    let parts: Vec<Part> = pool.install(|| windows(bam, &contigs, 20_000_000).par_iter().map(|w| scan(bam, *w, &loci, &ties, by_junctions)).collect::<Result<_>>())?;
    let mut placed: HashMap<u32, u64> = HashMap::new();
    let mut prim: HashSet<(&[u8], u32)> = HashSet::new(); // (read, locus) of the primaries listed: the column `primary`
    for (pl, pairs) in &parts {
        pl.iter().for_each(|(g, n)| *placed.entry(*g).or_default() += n);
        prim.extend(pairs.iter().filter(|x| x.3).map(|x| (x.0.as_slice(), x.1)));
    }
    let tmp = format!("{out}.tmp");
    let mut w = BufWriter::new(flate2::write::GzEncoder::new(std::fs::File::create(&tmp).with_context(|| format!("create {tmp}"))?, flate2::Compression::new(3)));
    writeln!(w, "{sig}\nread\tlocus\tgap\tbest_ms\tprimary")?;
    let mut rows = 0usize;
    for (q, g, gap, _) in parts.iter().flat_map(|p| &p.1) {
        w.write_all(q)?;
        writeln!(w, "\t{}\t{gap}\t{}\t{}", loci.name(*g), ties[q], prim.contains(&(q.as_slice(), *g)) as u8)?;
        rows += 1;
    }
    w.into_inner().map_err(|e| anyhow::anyhow!("write {tmp}: {e}"))?.finish()?;
    let mut by_name: Vec<(&str, u64)> = placed.iter().map(|(g, n)| (loci.name(*g), *n)).collect();
    by_name.sort_unstable();
    let ptmp = format!("{placed_path}.tmp");
    let mut text = String::from("locus\treads_placed_alone\n");
    by_name.iter().for_each(|(g, n)| text += &format!("{g}\t{n}\n"));
    std::fs::write(&ptmp, text).with_context(|| format!("write {ptmp}"))?;
    std::fs::rename(&ptmp, &placed_path)?;
    std::fs::rename(&tmp, out)?;
    eprintln!("tie_table: written to {out}");
    println!("tie_table: {} reads with a rival within 10 ms, {rows} (read, locus) rows, {} reads placed alone -> {out}", ties.len(), placed.values().sum::<u64>());
    Ok(false)
}

const W: i64 = 10;

/// end_choice.supported (rustle::supported_end, shared with `rustle unspliced-relatives`)
fn supported(v: &[i64], up: i64) -> i64 {
    rustle::supported_end(v, up, W)
}

/// end_choice.new_ends: (start, end) of the transcript after the rule, 0-based half-open; inward only, inside the end exons.
fn new_ends(ex: &[Iv], strand: &str, starts: &[i64], ends: &[i64], which: &str) -> Iv {
    let (mut a, mut b) = (ex[0].0, ex[ex.len() - 1].1);
    if starts.len() < 2 {
        return (a, b);
    }
    let (left, right) = if strand == "+" { ('5', '3') } else { ('3', '5') };
    if which.contains(left) {
        a = a.max(supported(starts, -1)).min(ex[0].1 - 1);
    }
    if which.contains(right) {
        b = b.min(supported(ends, 1)).max(ex[ex.len() - 1].0 + 1);
    }
    (a, b)
}

/// end_choice.secondary: (position, reads) of the best supported cluster of read ends >= 50 bases inside `primary`.
fn secondary(v: &[i64], up: i64, primary: i64) -> Option<(i64, usize)> {
    let mut c: std::collections::BTreeMap<i64, usize> = Default::default();
    v.iter().for_each(|x| *c.entry(*x).or_default() += 1);
    let mut best: Option<(i64, usize)> = None;
    for (&x, &cx) in &c {
        if up * (primary - x) < 50 {
            continue;
        }
        let (k, top) = c.range(x - W..=x + W).fold((0, 0), |(k, top), (_, n)| (k + n, top.max(*n)));
        if k >= 3 && 2 * k >= v.len() && cx == top && best.is_none_or(|b| (k, up * x) > (b.1, up * b.0)) {
            best = Some((x, k));
        }
    }
    best
}

/// end_choice.polya_context: (polyA signal 5-40 bases upstream, A-rich genome after) of a 3' end, in transcript sense.
fn polya_context(fetch: &dyn Fn(i64, i64) -> Result<Vec<u8>>, pos: i64, plus: bool) -> Result<(bool, bool)> {
    let (up, down) = if plus {
        (fetch((pos - 40).max(0), (pos - 5).max(0))?.to_ascii_uppercase(), fetch(pos, pos + 20)?.to_ascii_uppercase())
    } else {
        (rc(&fetch(pos + 5, pos + 40)?.to_ascii_uppercase()), rc(&fetch((pos - 20).max(0), pos)?.to_ascii_uppercase()))
    };
    let has = |h: &[u8], n: &[u8]| h.windows(n.len()).any(|w| w == n);
    Ok((has(&up, b"AATAAA") || has(&up, b"ATTAAA"), down.iter().filter(|c| **c == b'A').count() >= 12 || has(&down, b"AAAAAA")))
}

/// One transcript as oneread.models reads it: contig and strand of its first line, sorted 0-based half-open exons.
struct Model {
    contig: String,
    strand: String,
    ex: Vec<Iv>,
    one_read: bool,
}

fn tid_of(attrs: &str) -> Option<&str> {
    quoted(attrs, "transcript_id \"")
}

fn end_choice(gtf: &str, bam: &str, out: &str, which: &str, threads: usize, fasta: &str) -> Result<()> {
    let which = match which {
        "both" => "53",
        "3" => "3",
        "5" => "5",
        "0" => "",
        w => anyhow::bail!("end-choice: the ends to move must be 0, 3, 5 or both (got {w})"),
    };
    let fa = if fasta.is_empty() { None } else { Some(rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?) };
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut models: indexmap::IndexMap<&str, Model> = Default::default();
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !matches!(f[2], "transcript" | "exon") {
            continue;
        }
        let t = tid_of(f[8]).with_context(|| format!("{gtf}: a line without transcript_id: {l}"))?;
        let m = models.entry(t).or_insert_with(|| Model { contig: f[0].to_string(), strand: f[6].to_string(), ex: Vec::new(), one_read: l.contains("one_read_") });
        if f[2] == "exon" {
            m.ex.push((int(f[3])? - 1, int(f[4])?));
        }
    }
    models.values_mut().for_each(|m| m.ex.sort_unstable());
    // the rule applies to stranded multi-exon transcripts that are not one-read models ("+-" and "" pass, as Python's `s in '+-'`)
    let applies = |m: &Model| m.ex.len() > 1 && matches!(m.strand.as_str(), "" | "+" | "-" | "+-") && !m.one_read;
    let chain = |ex: &[Iv]| -> Vec<Iv> { rustle::introns_of(&ex).collect() };
    let mut want: HashMap<&str, HashSet<Vec<Iv>>> = HashMap::new();
    for m in models.values().filter(|m| applies(m)) {
        want.entry(m.contig.as_str()).or_default().insert(chain(&m.ex));
    }
    // per contig: chain -> (starts, ends) of the primary alignments with exactly that chain
    type Ends = HashMap<Vec<Iv>, (Vec<i64>, Vec<i64>)>;
    let contigs: Vec<(String, u64)> = contigs_of(bam)?.into_iter().filter(|(c, _)| want.contains_key(c.as_str())).collect();
    let pool = rustle::pool(threads)?;
    let jobs = windows(bam, &contigs, 5_000_000);
    let scanned: Vec<Ends> = pool.install(|| {
        jobs.par_iter()
            .map(|&(c, lo, hi)| -> Result<Ends> {
                let (mut got, want) = (Ends::new(), &want[c]);
                each_record(bam, c, lo, hi, |rec, start| {
                    if u16::from(rec.flags()) & 0x904 != 0 {
                        return Ok(());
                    }
                    let (ch, p) = rustle::bam::cigar_introns(start, rec)?;
                    if !ch.is_empty() && want.contains(&ch) {
                        let e = got.entry(ch).or_default();
                        e.0.push(start);
                        e.1.push(p);
                    }
                    Ok(())
                })?;
                Ok(got)
            })
            .collect::<Result<_>>()
    })?;
    // the windows of a contig joined, in order
    let mut reads: HashMap<&str, Ends> = HashMap::new();
    for ((c, _, _), part) in jobs.iter().zip(scanned) {
        let all = reads.entry(c).or_default();
        for (ch, (st, en)) in part {
            let e = all.entry(ch).or_default();
            e.0.extend(st);
            e.1.extend(en);
        }
    }
    let none = (Vec::new(), Vec::new());
    let mut moved: HashMap<&str, (Iv, Iv, i64, i64, String)> = HashMap::new(); // first exon, last exon, new start, new end, tag
    let mut alt: HashMap<&str, (i64, usize, usize)> = HashMap::new(); // position, reads there, reads of the chain
    for (t, m) in models.iter().filter(|(_, m)| applies(m)) {
        let (st, en) = reads.get(m.contig.as_str()).and_then(|r| r.get(&chain(&m.ex))).unwrap_or(&none);
        let (first, last, plus) = (m.ex[0], m.ex[m.ex.len() - 1], m.strand == "+");
        let (a, b) = new_ends(&m.ex, &m.strand, st, en, which);
        if let (Some(fa), true) = (&fa, st.len() >= 2) {
            let (v, up, prim) = if plus { (en, 1, b) } else { (st, -1, a) };
            if let Some((pos, k)) = secondary(v, up, prim) {
                let fetch = |s: i64, e: i64| fa.fetch(&m.contig, s, e).with_context(|| format!("{fasta} has no contig {}", m.contig));
                if polya_context(&fetch, pos, plus)? == (true, false) {
                    alt.insert(t, (pos, k, v.len()));
                }
            }
        }
        if (a, b) != (first.0, last.1) {
            let (left, right) = (a != first.0, b != last.1); // which genomic side moved; the strand says which end that is
            let tag = [("5", if plus { left } else { right }), ("3", if plus { right } else { left })].iter().filter(|x| x.1).map(|x| x.0).collect();
            moved.insert(t, (first, last, a, b, tag));
        }
    }
    let tmp = format!("{out}.tmp");
    let mut w = BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("create {tmp}"))?);
    let mut extra: Vec<String> = Vec::new(); // the second model of the current transcript: written after the first model's lines
    let mut last_t: Option<&str> = None;
    // a field keeps its line end; `; KEY "V";` goes after the attributes with the last `;` and the line end taken off
    let tagged = |attrs: &str, add: &str| format!("{}; {add};\n", attrs.strip_suffix('\n').unwrap_or(attrs).trim_end_matches(';'));
    for l in text.split_inclusive('\n') {
        let mut f: Vec<String> = l.split('\t').map(|x| x.to_string()).collect();
        let t = if f.len() > 8 { tid_of(l.split('\t').nth(8).unwrap()) } else { None };
        if t != last_t && last_t.is_some() {
            extra.drain(..).try_for_each(|x| w.write_all(x.as_bytes()))?;
        }
        last_t = t;
        let Some(t) = t else {
            w.write_all(l.as_bytes())?;
            continue;
        };
        if let (Some(&(pos, k, tot)), true) = (alt.get(t), matches!(f[2].as_str(), "transcript" | "exon")) {
            let (m, mut g) = (&models[t], f.clone());
            g[8] = g[8].replace(&format!("transcript_id \"{t}\""), &format!("transcript_id \"{t}.a3\""));
            let lastx = if m.strand == "+" { m.ex[m.ex.len() - 1] } else { m.ex[0] };
            if g[2] == "transcript" || (int(&g[3])? - 1, int(&g[4])?) == lastx {
                if m.strand == "+" {
                    g[4] = pos.to_string();
                } else {
                    g[3] = (pos + 1).to_string();
                }
            }
            if g[2] == "transcript" {
                g[8] = tagged(&g[8], &format!("alt_end \"3\"; alt_end_reads \"{k}/{tot}\""));
            }
            extra.push(g.join("\t"));
        }
        match moved.get(t) {
            None => w.write_all(l.as_bytes())?,
            Some((first, last, a, b, tag)) => {
                if f[2] == "transcript" {
                    f[3] = (a + 1).to_string();
                    f[4] = b.to_string();
                    f[8] = tagged(&f[8], &format!("ends_moved \"{tag}\""));
                } else if f[2] == "exon" {
                    let e = (int(&f[3])? - 1, int(&f[4])?);
                    if e == *first {
                        f[3] = (a + 1).to_string();
                    }
                    if e == *last {
                        f[4] = b.to_string();
                    }
                }
                w.write_all(f.join("\t").as_bytes())?;
            }
        }
    }
    extra.drain(..).try_for_each(|x| w.write_all(x.as_bytes()))?;
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, out)?;
    let n = |e: char| moved.values().filter(|m| m.4.contains(e)).count();
    let second = if fa.is_some() { format!("; second models for a main 3' end {}", alt.len()) } else { String::new() };
    println!("supported ends: {} of {} spliced chains moved (5' end {}, 3' end {}; W = {W} bp){second}", moved.len(), want.values().map(|v| v.len()).sum::<usize>(), n('5'), n('3'));
    Ok(())
}

/// capg.clusters: capped / informative reads per position -> (position, capped, informative) of the capped clusters,
/// largest first; a cluster = the positions within 10 of the commonest one left (ties: the smaller position).
fn cap_clusters(cap: &HashMap<i64, u64>, inf: &HashMap<i64, u64>) -> Vec<(i64, u64, u64)> {
    let mut c: std::collections::BTreeMap<i64, u64> = cap.iter().filter(|x| *x.1 > 0).map(|(p, v)| (*p, *v)).collect();
    let mut out = Vec::new();
    while let Some((&m, _)) = c.iter().max_by_key(|(p, v)| (**v, -**p)) {
        let n: u64 = c.range(m - 10..=m + 10).map(|x| *x.1).sum();
        let ni: u64 = inf.iter().filter(|(p, _)| (**p - m).abs() <= 10).map(|x| *x.1).sum();
        c.retain(|p, _| (*p - m).abs() > 10);
        if n >= 3 && 2 * n >= ni {
            out.push((m, n, ni));
        }
    }
    out.sort_by_key(|x| std::cmp::Reverse(x.1)); // stable: equal sizes stay in the order found
    out
}

/// What the reads of one contig say per intron chain.
#[derive(Default)]
struct CapCounts {
    cnt: HashMap<Vec<Iv>, u64>,
    end3: HashMap<Vec<Iv>, HashMap<i64, u64>>,
    inf: HashMap<Vec<Iv>, HashMap<i64, u64>>,
    cap: HashMap<Vec<Iv>, HashMap<i64, u64>>,
    /// [first exon, internal exon] x [capped, not capped]: reads starting there, for the self-check
    chk: [[u64; 2]; 2],
}

use rustle::merge_ivs as joined;

fn in_any(v: &[Iv], p: i64) -> bool {
    let i = v.partition_point(|x| x.0 <= p);
    i > 0 && p < v[i - 1].1
}

/// One model of the assembly per intron chain of a contig: strand, start, end (0-based half-open), gene id.
type Chains = indexmap::IndexMap<Vec<Iv>, (String, i64, i64, String)>;

#[allow(clippy::too_many_arguments)]
fn cap_stage(gtf: &str, bam: &str, fasta: &str, out: &str, threads: usize, check_only: bool, ends: bool, ends_out: Option<&str>) -> Result<()> {
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut ex: indexmap::IndexMap<(&str, &str, &str, &str), Vec<Iv>> = Default::default();
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let t = tid_of(f[8]).with_context(|| format!("{gtf}: an exon line without transcript_id: {l}"))?;
            let g = quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: an exon line without gene_id: {l}"))?;
            ex.entry((f[0], f[6], t, g)).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
    }
    let mut chains: indexmap::IndexMap<&str, Chains> = Default::default();
    for ((c, s, _, g), mut e) in ex {
        e.sort_unstable();
        if e.len() > 1 {
            anyhow::ensure!(matches!(s, "+" | "-"), "{gtf}: a multi-exon transcript of gene {g} without a strand");
            let ch: Vec<Iv> = rustle::introns_of(&e).collect();
            let d = chains.entry(c).or_default();
            // the same chain twice: the widest span, strand and gene of the later one, the place of the first
            let (a, b) = d.get(&ch).map_or((e[0].0, e[e.len() - 1].1), |o| (o.1.min(e[0].0), o.2.max(e[e.len() - 1].1)));
            d.insert(ch, (s.to_string(), a, b, g.to_string()));
        }
    }
    // both = the capped starts and the early ends from one pass (--ends-out)
    let (want_cap, want_ends) = (!ends || ends_out.is_some(), ends || ends_out.is_some());
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let lengths: HashMap<String, u64> = contigs_of(bam)?.into_iter().collect();
    let mut names: Vec<&str> = chains.keys().copied().filter(|c| lengths.contains_key(*c)).collect();
    names.sort_unstable();
    let contigs: Vec<(String, u64)> = names.iter().map(|c| (c.to_string(), lengths[*c])).collect();
    // per contig and strand: where a first exon and where an internal exon lies
    let zones: HashMap<&str, [[Vec<Iv>; 2]; 2]> = names
        .iter()
        .map(|c| {
            let (mut first, mut inner) = ([Vec::new(), Vec::new()], [Vec::new(), Vec::new()]);
            for (k, (s, ks, ke, _)) in &chains[c] {
                let i = (s == "-") as usize;
                first[i].push(if i == 0 { (*ks, k[0].0) } else { (k[k.len() - 1].1, *ke) });
                inner[i].extend(rustle::introns_of(&k));
            }
            (*c, [first.map(joined), inner.map(joined)])
        })
        .collect();
    // the only chains `build` looks up: every model chain and each of its prefixes / suffixes (other read chains are not held)
    let want: HashMap<&str, HashSet<&[Iv]>> = names.iter().map(|c| (*c, chains[c].keys().flat_map(|k| (0..k.len()).flat_map(move |i| [&k[i..], &k[..=i]])).collect())).collect();
    let jobs = windows(bam, &contigs, 5_000_000);
    let pool = rustle::pool(threads)?;
    let parts: Vec<CapCounts> = pool.install(|| {
        jobs.par_iter()
            .map(|&(c, lo, hi)| -> Result<CapCounts> {
                let mut n = CapCounts::default();
                let (zone, want) = (&zones[c], &want[c]);
                // the genome under the window, one base more on each side; a read ending further on asks the file
                let from = lo.saturating_sub(1) as i64;
                let seq = if want_cap { fa.fetch(c, from, hi as i64 + 1).with_context(|| format!("{fasta} has no contig {c}"))? } else { Vec::new() };
                let base = |p: i64| -> Option<u8> {
                    if p < 0 {
                        return None;
                    }
                    match seq.get((p - from) as usize).filter(|_| p >= from) {
                        Some(b) => Some(*b),
                        None => fa.fetch(c, p, p + 1).and_then(|v| v.first().copied()),
                    }
                };
                each_record(bam, c, lo, hi, |rec, start| {
                    let fl = rec.flags();
                    if fl.is_secondary() || fl.is_supplementary() {
                        return Ok(());
                    }
                    let (mut p, mut ch) = (start, Vec::new());
                    let (mut first_op, mut last_op) = (None, None);
                    for op in rec.cigar().iter() {
                        let op = op?;
                        let len = op.len() as i64;
                        first_op.get_or_insert((op.kind(), op.len()));
                        last_op = Some((op.kind(), op.len()));
                        match op.kind() {
                            Kind::Skip => {
                                ch.push((p, p + len));
                                p += len;
                            }
                            Kind::Match | Kind::Deletion | Kind::SequenceMatch | Kind::SequenceMismatch => p += len,
                            _ => {}
                        }
                    }
                    if ch.is_empty() {
                        return Ok(());
                    }
                    let rev = fl.is_reverse_complemented();
                    let kept = want.contains(&ch[..]);
                    if kept {
                        *n.cnt.entry(ch.clone()).or_default() += 1;
                    }
                    if want_ends && kept {
                        *n.end3.entry(ch.clone()).or_default().entry(if rev { start } else { p }).or_default() += 1;
                    }
                    if !want_cap {
                        return Ok(());
                    }
                    // the read's 5' end: capped = a soft clip of 1-3 bases, all G in the read's sense; uninformative when
                    // the genome base before it is G (the extra G would align)
                    let (p5, up) = if rev { (p - 1, base(p).map(|b| b.eq_ignore_ascii_case(&b'C'))) } else { (start, if start > 0 { base(start - 1).map(|b| b.eq_ignore_ascii_case(&b'G')) } else { None }) };
                    let sq = rec.sequence();
                    let capped = match if rev { last_op } else { first_op } {
                        Some((Kind::SoftClip, k)) if (1..=3).contains(&k) && k <= sq.len() => {
                            if rev { (sq.len() - k..sq.len()).all(|i| sq.get(i) == Some(b'C')) } else { (0..k).all(|i| sq.get(i) == Some(b'G')) }
                        }
                        _ => false,
                    };
                    if !capped && up == Some(true) {
                        return Ok(());
                    }
                    if kept {
                        *n.inf.entry(ch.clone()).or_default().entry(p5).or_default() += 1;
                        *n.cap.entry(ch).or_default().entry(p5).or_default() += capped as u64;
                    }
                    let (f, i) = (in_any(&zone[0][rev as usize], p5), in_any(&zone[1][rev as usize], p5));
                    if f != i {
                        n.chk[i as usize][!capped as usize] += 1;
                    }
                    Ok(())
                })?;
                Ok(n)
            })
            .collect::<Result<_>>()
    })?;
    // the windows of a contig added up
    let mut per: HashMap<&str, CapCounts> = HashMap::new();
    let mut chk = [[0u64; 2]; 2];
    for ((c, _, _), part) in jobs.iter().zip(parts) {
        let all = per.entry(c).or_default();
        part.cnt.into_iter().for_each(|(k, v)| *all.cnt.entry(k).or_default() += v);
        for (from, to) in [(part.end3, &mut all.end3), (part.inf, &mut all.inf), (part.cap, &mut all.cap)] {
            for (k, m) in from {
                let t = to.entry(k).or_default();
                m.into_iter().for_each(|(p, v)| *t.entry(p).or_default() += v);
            }
        }
        (0..4).for_each(|i| chk[i / 2][i % 2] += part.chk[i / 2][i % 2]);
    }
    // the nested models of one mode
    let build = |ends: bool| -> Result<Vec<String>> {
        let mut lines = Vec::new();
        for c in &names {
            let (d, empty) = (&chains[c], CapCounts::default());
            let n = per.get(c).unwrap_or(&empty);
            let count = |k: &[Iv]| n.cnt.get(k).copied().unwrap_or(0);
            // a terminal sub-run of an emitted chain that is no model itself and has >= 5 reads; of several parents the
            // one with the most reads (the later of equals)
            let mut best: std::collections::BTreeMap<&[Iv], (u64, &(String, i64, i64, String))> = Default::default();
            for (k, v) in d {
                for i in 1..k.len() {
                    let m = if (v.0 == "+") != ends { &k[i..] } else { &k[..i] };
                    if !d.contains_key(m) && count(m) >= 5 && best.get(m).is_none_or(|b| count(k) >= b.0) {
                        best.insert(m, (count(k), v));
                    }
                }
            }
            let mut made = 0usize;
            for (m, (_, (strand, ks, ke, gid))) in best {
                let plus = strand == "+";
                let (at, reads, a, b) = if ends {
                    // commonest read end (ties to the more extended), peaked, polyA signal upstream, no A-rich run after
                    let e = &n.end3[m];
                    let (&pos, &k) = e.iter().max_by_key(|(p, v)| (**v, if plus { **p } else { -**p })).unwrap();
                    let fetch = |s: i64, t: i64| fa.fetch(c, s, t).with_context(|| format!("{fasta} has no contig {c}"));
                    let (sig, rich) = polya_context(&fetch, pos, plus)?;
                    if 2 * e.iter().filter(|(p, _)| (**p - pos).abs() <= 10).map(|x| *x.1).sum::<u64>() < count(m) || !sig || rich {
                        continue;
                    }
                    if plus { (pos, k, *ks, pos) } else { (pos, k, pos, *ke) }
                } else {
                    let none = HashMap::new();
                    let cl = cap_clusters(n.cap.get(m).unwrap_or(&none), n.inf.get(m).unwrap_or(&none));
                    let Some(&(pos, k, _)) = cl.first() else { continue };
                    if plus { (pos, k, pos, *ke) } else { (pos, k, *ks, pos + 1) }
                };
                if !(a < m[0].0 && b > m[m.len() - 1].1) {
                    continue;
                }
                let (kind, tag) = if ends { ("END", "end_reads") } else { ("CAP", "cap_reads") };
                let ids = format!("gene_id \"{gid}\"; transcript_id \"{kind}_{c}_{at}_{}_{made}\";", m.len());
                let mut t = format!("{c}\trustle\ttranscript\t{}\t{b}\t.\t{strand}\t.\t{ids} reads \"{}\"; {tag} \"{reads}\"; {} \"true\";\n", a + 1, count(m), if ends { "earlyend" } else { "capstart" });
                let starts = std::iter::once(a).chain(m.iter().map(|i| i.1));
                let stops = m.iter().map(|i| i.0).chain(std::iter::once(b));
                for (i, (x, y)) in starts.zip(stops).enumerate() {
                    t += &format!("{c}\trustle\texon\t{}\t{y}\t.\t{strand}\t.\t{ids} exon_number \"{}\";\n", x + 1, i + 1);
                }
                lines.push(t);
                made += 1;
            }
        }
        Ok(lines)
    };
    let write = |path: &str, new: &[String]| -> Result<()> {
        let mut w = BufWriter::new(std::fs::File::create(path).with_context(|| format!("create {path}"))?);
        w.write_all(text.as_bytes())?;
        new.iter().try_for_each(|l| w.write_all(l.as_bytes()))?;
        Ok(w.flush()?)
    };
    const ENDS: &str = "early ends: peaked read end, polyA signal, no A-rich run";
    if let Some(eo) = ends_out {
        let e = build(true)?;
        write(eo, &e)?;
        std::fs::write(format!("{eo}.log"), format!("{ENDS}; added {} nested early ends\n", e.len()))?;
    }
    let share = |g: usize| chk[g][0] as f64 / 1.max(chk[g][0] + chk[g][1]) as f64;
    let msg = if ends { ENDS.to_string() } else { format!("self-check: capped share of reads starting in a first exon {:.3} (needs >= 0.5), inside an internal exon {:.3} (needs <= 0.15)", share(0), share(1)) };
    if !ends && !(share(0) >= 0.5 && share(1) <= 0.15) {
        eprintln!("capstarts refused: this library has no usable cap G; {msg}");
        std::process::exit(3); // 3 = refused, not failed
    }
    let new = build(ends)?;
    if !check_only {
        write(out, &new)?;
    }
    println!("{msg}; added {} nested {}", new.len(), if ends { "early ends" } else { "starts with a capped cluster" });
    Ok(())
}

extern "C" {
    fn lgamma(x: f64) -> f64;
}

/// P(Binomial(n, p) >= k), summed in logs as psv_labels.sf does.
fn binom_sf(k: u64, n: u64, p: f64) -> f64 {
    // shortcut: libm's lgamma, the script uses Python's own; they can differ in the last bit, which moves a label only
    // when the tail sits on ALPHA itself. Port Python's m_lgamma if a table ever differs.
    let lg = |x: u64| unsafe { lgamma(x as f64 + 1.0) };
    let below: f64 = (0..k).map(|i| (lg(n) - lg(i) - lg(n - i) + i as f64 * p.ln() + (n - i) as f64 * (-p).ln_1p()).exp()).sum();
    (1.0 - below).max(0.0)
}

/// psv_labels.base_test for one locus: reads that carry it, fit it, lack it -> (label, upper bound of its own share).
/// eps = chance that an error makes a read carry a copy; min_lack: 59 reads without the base = own share <= 0.05 at 95 %
fn base_label(o: u64, f: u64, l: u64, eps: f64, min_lack: u64) -> (&'static str, String) {
    let bound = if f == 0 && l > 0 { format!("{:.3}", 1.0 - 0.05f64.powf(1.0 / l as f64)) } else { ".".to_string() };
    let lab = if o >= MINREC && binom_sf(o, o + l, eps) < 1e-3 {
        "supported"
    } else if o > 0 {
        "unconfirmed"
    } else if f > 0 || l == 0 {
        "identical"
    } else if l >= min_lack {
        "not_carried"
    } else {
        "unconfirmed"
    };
    (lab, bound)
}

/// One record as the per-copy test needs it: the read positions (original orientation) it matches (= runs, sorted,
/// half-open, with the reference position of their first read position) and the ones it mismatches (X, sorted, with their
/// reference positions); one kept per tied (read, locus), so no hash set per record.
#[derive(Default)]
struct Marks {
    runs: Vec<(i32, i32, i32)>,
    xs: Vec<(i32, i32)>,
    rev: bool,
}
impl Marks {
    /// (mismatch?, reference position) of a read position, None where it is not covered by = or X
    fn at(&self, q: i32) -> Option<(bool, i32)> {
        if let Ok(i) = self.xs.binary_search_by_key(&q, |x| x.0) {
            return Some((true, self.xs[i].1));
        }
        let (s, e, r) = *self.runs[..self.runs.partition_point(|r| r.0 <= q)].last()?;
        (q < e).then_some((false, if self.rev { r - (q - s) } else { r + (q - s) }))
    }
}
/// Does the 0-based position lie in one of the exons (1-based closed, sorted, joined)?
fn in_exon(exons: &[Iv], p: i32) -> bool {
    let p = p as i64 + 1;
    exons[..exons.partition_point(|e| e.0 <= p)].last().is_some_and(|e| p <= e.1)
}
/// Reads voting for a locus against a partner there (row 2074)
const MINREC: u64 = 2;

/// psv_labels.private: the loci with the fewest mismatches over the read positions that every record covers by = or X
/// and not all mismatch, and the loci with more. A position counts only when `site` holds for one of its records' reference bases.
fn carried(recs: &[(u32, Marks)], site: impl Fn(u32, i32) -> bool) -> (Vec<u32>, Vec<u32>) {
    if recs.len() < 2 {
        return (Vec::new(), Vec::new());
    }
    let positions: HashSet<i32> = recs.iter().flat_map(|r| r.1.xs.iter().map(|x| x.0)).collect();
    let mut mm = vec![0u64; recs.len()];
    for q in positions {
        let Some(st) = recs.iter().map(|r| r.1.at(q)).collect::<Option<Vec<_>>>() else { continue };
        if st.iter().all(|x| x.0) || !recs.iter().zip(&st).any(|(r, x)| site(r.0, x.1)) {
            continue;
        }
        st.iter().zip(&mut mm).for_each(|(x, m)| *m += x.0 as u64);
    }
    let lo = *mm.iter().min().unwrap();
    let pick = |more: bool| recs.iter().zip(&mm).filter(|(_, m)| (**m > lo) == more).map(|(r, _)| r.0).collect();
    (pick(false), pick(true))
}

/// The first 2,000 aligned records have M and no = / X in their CIGARs: the file was not written with --eqx
/// (psv_labels.check_eqx, read_class.py).
fn lacks_eqx(bam: &str) -> Result<bool> {
    let mut reader = rustle::bam::open_bam(bam, 1).with_context(|| format!("open {bam}"))?;
    reader.read_header()?;
    let (mut rec, mut seen, mut m, mut eqx) = (noodles_bam::Record::default(), 0, false, false);
    while seen < 2000 && reader.read_record(&mut rec)? > 0 {
        if rec.flags().is_unmapped() || rec.cigar().is_empty() {
            continue;
        }
        seen += 1;
        for op in rec.cigar().iter() {
            match op?.kind() {
                Kind::Match => m = true,
                Kind::SequenceMatch | Kind::SequenceMismatch => eqx = true,
                _ => {}
            }
        }
    }
    Ok(m && !eqx)
}
/// Per (read, locus) the record each table keeps, with the rank it was kept by.
type PsvBest = indexmap::IndexMap<(Vec<u8>, u32), ((bool, i64), Marks)>;
type RcBest = indexmap::IndexMap<(Vec<u8>, u32), (i64, bool, Shape)>;

/// The loci each read of the tie table is listed at within the band, for the reads at two or more.
fn tied_at(loci: &Loci, ties: &str) -> Result<HashMap<Vec<u8>, Vec<u32>>> {
    let id: HashMap<&str, u32> = loci.names.iter().enumerate().map(|(i, n)| (n.as_str(), i as u32)).collect();
    let mut at: HashMap<Vec<u8>, Vec<u32>> = HashMap::new();
    for l in lines(ties)?.lines() {
        let l = l?;
        if l.starts_with('#') || l.starts_with("read\t") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() >= 3, "{ties}: a line with fewer than three fields: {l}");
        if let Some(&g) = id.get(f[1]) {
            if int(f[2])? <= BAND {
                let v = at.entry(f[0].as_bytes().to_vec()).or_default();
                if !v.contains(&g) {
                    v.push(g);
                }
            }
        }
    }
    at.retain(|_, v| v.len() >= 2);
    Ok(at)
}

/// One pass over the BAM for both tables (psv-column, read-class): per tied locus its contig and span (0-based half-open),
/// and per (read, locus it is tied at) the record each table keeps by its own rule. A table not asked for comes back empty;
/// a table whose rule fails on a record comes back as that error and the other goes on.
#[allow(clippy::type_complexity)]
fn scan_tied<'a>(loci: &'a Loci, at: &HashMap<Vec<u8>, Vec<u32>>, bam: &str, threads: usize, want_rc: bool, want_psv: bool) -> Result<(HashMap<u32, (&'a str, i64, i64)>, Result<RcBest>, Result<PsvBest>)> {
    let by_junctions = std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0");
    // the scripts read every locus span on their own; a record belongs to one locus, so the joined spans of the loci that
    // hold tied reads are read once, in pieces of 5 Mb
    let mut wanted = vec![false; loci.names.len()];
    at.values().flatten().for_each(|g| wanted[*g as usize] = true);
    // whole locus spans, not their exons: a piece per exon reads the same 16 kb of file again for every exon
    let mut span: HashMap<u32, (&str, i64, i64)> = HashMap::new();
    for (c, ivs) in loci.gex.iter().flat_map(|(c, m)| m.values().map(move |v| (c, &v.0))) {
        for x in ivs.iter().filter(|x| wanted[x.2 as usize]) {
            let e = span.entry(x.2).or_insert((c.as_str(), x.0 - 1, x.1));
            (e.1, e.2) = (e.1.min(x.0 - 1), e.2.max(x.1));
        }
    }
    let mut spans: indexmap::IndexMap<&str, Vec<Iv>> = Default::default();
    span.values().for_each(|(c, a, b)| spans.entry(c).or_default().push((*a, *b)));
    spans.sort_keys();
    let mut pieces: Vec<(&str, i64, i64, bool)> = Vec::new(); // contig, from, to, the first piece of its region
    for (c, iv) in spans {
        for (a, b) in joined(iv) {
            pieces.extend((a..b).step_by(5_000_000).map(|x| (c, x, b.min(x + 5_000_000), x == a)));
        }
    }
    let pool = rustle::pool(threads)?;
    let parts: Vec<(Result<RcBest>, Result<PsvBest>)> = pool.install(|| {
        pieces
            .par_iter()
            .map(|&(c, lo, hi, head)| -> Result<(Result<RcBest>, Result<PsvBest>)> {
                let (mut rb, mut pb): (Result<RcBest>, Result<PsvBest>) = (Ok(Default::default()), Ok(Default::default()));
                // the first piece of a region also takes the records that start before it
                records_before(bam, c, lo as u64, if head { 0 } else { lo as u64 }, hi as u64, |rec, _| {
                    let name: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
                    let Some(want) = at.get(name) else { return Ok(()) };
                    let Some(r) = parse(rec)? else { return Ok(()) };
                    let g = locus_of(loci, c, &r, by_junctions);
                    if !want.contains(&g) {
                        return Ok(());
                    }
                    let x = match &mut rb {
                        Ok(b) if want_rc => rc_rec(b, rec, &r, name, g),
                        _ => Ok(()),
                    };
                    if let Err(e) = x {
                        rb = Err(e);
                    }
                    let x = match &mut pb {
                        Ok(b) if want_psv => psv_rec(b, rec, &r, name, g),
                        _ => Ok(()),
                    };
                    if let Err(e) = x {
                        pb = Err(e);
                    }
                    Ok(())
                })?;
                Ok((rb, pb))
            })
            .collect::<Result<_>>()
    })?;
    let (rs, ps): (Vec<_>, Vec<_>) = parts.into_iter().unzip();
    // 1.6 M keys per table on a human sample: the two joins side by side
    let (rcb, psb) = pool.install(|| {
        rayon::join(
            || rs.into_iter().collect::<Result<Vec<_>>>().map(|v| keep_best(v, |b: &(i64, bool, Shape), v| (b.1, b.0) >= (v.1, v.0))),
            || ps.into_iter().collect::<Result<Vec<_>>>().map(|v| keep_best(v, |b: &((bool, i64), Marks), v| b.0 >= v.0)),
        )
    });
    Ok((span, rcb, psb))
}

/// The pieces' maps joined in order: of two equal records of a (read, locus) the first in the file stays.
fn keep_best<V>(parts: Vec<indexmap::IndexMap<(Vec<u8>, u32), V>>, not_worse: impl Fn(&V, &V) -> bool) -> indexmap::IndexMap<(Vec<u8>, u32), V> {
    let mut all = indexmap::IndexMap::with_capacity(parts.iter().map(|p| p.len()).sum());
    for (k, v) in parts.into_iter().flatten() {
        if !all.get(&k).is_some_and(|b| not_worse(b, &v)) {
            all.insert(k, v);
        }
    }
    all
}

/// read_class.py: per (read, locus) the best record there: a primary before a secondary, then the higher score, then the
/// first in the file.
fn rc_rec(best: &mut RcBest, rec: &noodles_bam::Record, r: &Rec, name: &[u8], g: u32) -> Result<()> {
    // ms, else AS, else 0: the score the script ranks a read's records by
    let score = match (r.ms, rec.data().get(b"AS")) {
        (Some(m), _) => m,
        (None, Some(v)) => v?.as_int().context("the AS tag is not a whole number")?,
        (None, None) => 0,
    };
    let (pri, key) = (!r.secondary, (name.to_vec(), g));
    if best.get(&key).is_some_and(|b| (b.1, b.0) >= (pri, score)) {
        return Ok(());
    }
    best.insert(key, (score, pri, shape(rec)?));
    Ok(())
}

/// psv_labels.py: the record the tie table gives the locus (a primary first, then best ms, the first of equals); a record
/// without AS is skipped.
fn psv_rec(best: &mut PsvBest, rec: &noodles_bam::Record, r: &Rec, name: &[u8], g: u32) -> Result<()> {
    let Some(score) = rec.data().get(b"AS").transpose()?.and_then(|v| v.as_int()) else { return Ok(()) };
    let a = (!r.secondary, r.ms.unwrap_or(score));
    if best.get(&(name.to_vec(), g)).is_some_and(|b| b.0 >= a) {
        return Ok(());
    }
    // psv_labels.compact: read positions of the = runs and of the X bases, in the read's own direction
    let ops: Vec<(Kind, i64)> = rec.cigar().iter().map(|op| op.map(|o| (o.kind(), o.len() as i64))).collect::<std::io::Result<_>>()?;
    let len: i64 = ops.iter().filter(|o| !matches!(o.0, Kind::Deletion | Kind::Skip | Kind::Pad)).map(|o| o.1).sum();
    let rev = rec.flags().is_reverse_complemented();
    let (mut q, mut runs, mut xs) = (0i64, Vec::new(), Vec::new());
    let mut p = usize::from(rec.alignment_start().transpose()?.context("a record without a position")?) as i64 - 1;
    for (kind, n) in ops {
        match kind {
            Kind::SequenceMatch => runs.push(if rev { ((len - q - n) as i32, (len - q) as i32, (p + n - 1) as i32) } else { (q as i32, (q + n) as i32, p as i32) }),
            Kind::SequenceMismatch => xs.extend((0..n).map(|i| ((if rev { len - 1 - q - i } else { q + i }) as i32, (p + i) as i32))),
            _ => {}
        }
        if matches!(kind, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion | Kind::Skip) {
            p += n;
        }
        if matches!(kind, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Insertion | Kind::SoftClip) {
            q += n;
        }
    }
    runs.sort_unstable();
    xs.sort_unstable();
    best.insert((name.to_vec(), g), (a, Marks { runs, xs, rev }));
    Ok(())
}

fn psv_column(gtf: &str, ties: &str, bam: &str, out: &str, threads: usize) -> Result<()> {
    anyhow::ensure!(!lacks_eqx(bam)?, "{bam} has M in its CIGARs and no = / X: it needs alignments written with --eqx. Nothing written.");
    let loci = load_loci(gtf)?;
    let at = tied_at(&loci, ties)?;
    let (span, _, best) = scan_tied(&loci, &at, bam, threads, false, true)?;
    print!("{}", psv_table(&loci, &at, &span, best?, psv_meta(gtf, ties)?, out)?);
    Ok(())
}

type PsvMeta = (HashMap<String, String>, HashMap<String, String>);

/// The per-copy test's columns from outside the BAM: per locus the EM status on its lines (the last one) and its placed
/// reads (`{ties}.placed.tsv`).
fn psv_meta(gtf: &str, ties: &str) -> Result<PsvMeta> {
    let mut status: HashMap<String, String> = HashMap::new();
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !matches!(f[2], "exon" | "transcript") {
            continue;
        }
        if let (Some(g), Some(v)) = (quoted(f[8], "gene_id \""), quoted(f[8], "copies_status \"")) {
            status.insert(g.to_string(), v.to_string());
        }
    }
    let mut placed: HashMap<String, String> = HashMap::new();
    let placed_path = format!("{ties}.placed.tsv");
    for l in BufReader::new(std::fs::File::open(&placed_path).with_context(|| format!("open {placed_path}"))?).lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() >= 2 && !f[1].is_empty() && f[1].bytes().all(|b| b.is_ascii_digit()) {
            placed.insert(f[0].to_string(), int(f[1])?.to_string());
        }
    }
    Ok((status, placed))
}

/// The per-copy test's table from the records psv_rec kept -> its two summary lines.
fn psv_table(loci: &Loci, at: &HashMap<Vec<u8>, Vec<u32>>, span: &HashMap<u32, (&str, i64, i64)>, best: PsvBest, (status, placed): PsvMeta, out: &str) -> Result<String> {
    let mut tied = vec![0u64; loci.names.len()];
    at.values().flatten().for_each(|g| tied[*g as usize] += 1);
    let mut reads: HashMap<Vec<u8>, Vec<(u32, Marks)>> = HashMap::new();
    best.into_iter().for_each(|((q, g), (_, m))| reads.entry(q).or_default().push((g, m)));
    let env = |k: &str, d: f64| std::env::var(k).map_or(Ok(d), |v| v.trim().parse::<f64>().with_context(|| format!("{k}={v}")));
    let (rule, eps, min_lack) = (env("PSV_RULE", 3.0)?, env("PSV_EPS", 0.002)?, env("PSV_MINLACK", 59.0)? as u64);
    // row 2636 (user 2026-12-25): a PSV is exonic, in an exon of one of the compared loci or more (a model can lack an exon)
    let exons = loci.exons();
    let exonic = |g: u32, p: i32| in_exon(&exons[g as usize], p);
    if rule != 3.0 {
        return one_sided(loci, &tied, span, reads, &status, &placed, rule == 2.0, exonic, out);
    }
    // row 2439: PSV_SITES=FILE, lines `contig<TAB>0-based position`: only these reference bases count
    let sites: Option<HashSet<(String, i32)>> = match std::env::var("PSV_SITES").ok().filter(|p| !p.is_empty()) {
        Some(p) => Some(rustle::read_text(&p)?.lines().filter_map(|l| { let mut f = l.split('\t'); Some((f.next()?.to_string(), f.next()?.parse().ok()?)) }).collect()),
        None => None,
    };
    let site = |g: u32, p: i32| exonic(g, p) && sites.as_ref().is_none_or(|s| s.contains(&(span[&g].0.to_string(), p)));
    let n = loci.names.len();
    let (mut own, mut fit, mut lack, mut shared) = (vec![0u64; n], vec![0u64; n], vec![0u64; n], vec![false; n]);
    for recs in reads.values() {
        if recs.len() < 2 {
            continue;
        }
        recs.iter().for_each(|r| shared[r.0 as usize] = true);
        let (o, ls) = carried(recs, site);
        if o.len() == 1 {
            own[o[0] as usize] += 1;
        }
        if !ls.is_empty() {
            // a read that tells no copy from another says nothing
            o.iter().for_each(|g| fit[*g as usize] += 1);
        }
        ls.iter().for_each(|g| lack[*g as usize] += 1);
    }
    let mut got: Vec<usize> = (0..n).filter(|g| shared[*g]).collect();
    got.sort_unstable_by_key(|g| &loci.names[*g]);
    let mut w = BufWriter::new(std::fs::File::create(out).with_context(|| format!("create {out}"))?);
    writeln!(w, "locus\tchrom\tstart\tend\tem_status\tplaced_reads\ttied_reads\tpsv_label\tdetail\town_reads\tfit_reads\tlack_reads\town_share_max")?;
    let mut count: HashMap<&str, usize> = HashMap::new();
    for &g in &got {
        let (c, s, e) = span[&(g as u32)];
        let (o, f, l) = (own[g], fit[g], lack[g]);
        let (lab, bound) = base_label(o, f, l, eps, min_lack);
        *count.entry(lab).or_default() += 1;
        let name = &loci.names[g];
        writeln!(w, "{name}\t{c}\t{s}\t{e}\t{}\t{}\t{}\t{lab}\treads that carry it {o}, fit it {f}, lack it {l}\t{o}\t{f}\t{l}\t{bound}", status.get(name).map_or("None", |x| x), placed.get(name).map_or("0", |x| x), tied[g])?;
    }
    w.flush()?;
    let c = |k: &str| count.get(k).copied().unwrap_or(0);
    Ok(format!("# loci read {}, loci labelled {}: supported {}, not_carried {}, identical {}, unconfirmed {}\n# S0 every locus with a shared tied read labelled: {1} of {1} -> HOLDS\n", span.len(), got.len(), c("supported"), c("not_carried"), c("identical"), c("unconfirmed")))
}

/// PSV_RULE=1 (row 2074) or 2 (row 2075): every pair of loci that share a tied read is judged on its own. A read votes for the
/// locus it matches where its record at the other one mismatches; a locus has support against a partner when >= MINREC reads
/// vote for it at one reference position. `supported` = support against every partner with a vote, `identical` = no partner has
/// one, `unconfirmed` = the rest: against some partner only single votes, or lost to it (rule 1: the partner has support and
/// this locus none; rule 2: >= 5 reads vote for the partner and none for this locus).
#[allow(clippy::too_many_arguments)]
fn one_sided(loci: &Loci, tied: &[u64], span: &HashMap<u32, (&str, i64, i64)>, reads: HashMap<Vec<u8>, Vec<(u32, Marks)>>, status: &HashMap<String, String>, placed: &HashMap<String, String>, rule2: bool, exonic: impl Fn(u32, i32) -> bool, out: &str) -> Result<String> {
    // (locus, partner) -> reads that vote for the locus; the same per reference position; the pairs that share a read
    let (mut votes, mut at, mut partners): (HashMap<(u32, u32), u64>, HashMap<(u32, u32, i32), u64>, HashMap<u32, HashSet<u32>>) = Default::default();
    for recs in reads.values() {
        for (w, mw) in recs {
            for (l, ml) in recs.iter().filter(|r| r.0 != *w) {
                partners.entry(*w).or_default().insert(*l);
                let mut any = false;
                for (_, p) in ml.xs.iter().filter_map(|x| mw.at(x.0).filter(|y| !y.0 && (exonic(*w, y.1) || exonic(*l, x.1)))) {
                    *at.entry((*w, *l, p)).or_default() += 1;
                    any = true;
                }
                if any {
                    *votes.entry((*w, *l)).or_default() += 1;
                }
            }
        }
    }
    let backed: HashSet<(u32, u32)> = at.iter().filter(|x| *x.1 >= MINREC).map(|((w, l, _), _)| (*w, *l)).collect();
    let mut got: Vec<(&u32, &HashSet<u32>)> = partners.iter().collect();
    got.sort_unstable_by_key(|g| &loci.names[*g.0 as usize]);
    let mut w = BufWriter::new(std::fs::File::create(out).with_context(|| format!("create {out}"))?);
    writeln!(w, "locus\tchrom\tstart\tend\tem_status\tplaced_reads\ttied_reads\tpsv_label\tdetail")?;
    let mut count = [0; 3];
    for (g, ps) in &got {
        let n = |a: u32, b: u32| votes.get(&(a, b)).copied().unwrap_or(0);
        let covered: Vec<u32> = ps.iter().copied().filter(|y| n(**g, *y) + n(*y, **g) > 0).collect();
        let lost = covered.iter().filter(|y| if rule2 { n(**y, **g) >= 5 && n(**g, **y) == 0 } else { backed.contains(&(**y, **g)) && !backed.contains(&(**g, **y)) }).count();
        let won = covered.iter().filter(|y| backed.contains(&(**g, **y))).count();
        let k = if covered.is_empty() { 1 } else if lost == 0 && won == covered.len() { 0 } else { 2 };
        count[k] += 1;
        let detail = if covered.is_empty() { "none covered".to_string() } else { format!("covered {}, supported against {won}, lost to {lost}", covered.len()) };
        let ((c, s, e), name) = (span[*g], &loci.names[**g as usize]);
        writeln!(
            w,
            "{name}\t{c}\t{s}\t{e}\t{}\t{}\t{}\t{}\tpartners {}, {detail}",
            status.get(name).map_or("None", |x| x),
            placed.get(name).map_or("0", |x| x),
            tied[**g as usize],
            ["supported", "identical", "unconfirmed"][k],
            ps.len()
        )?;
    }
    w.flush()?;
    Ok(format!("# loci read {}, loci labelled {}: supported {}, identical {}, unconfirmed {}\n# S0 every locus with a shared tied read labelled: {1} of {1} -> HOLDS\n", span.len(), got.len(), count[0], count[1], count[2]))
}

/// One transcript of the assembly.
struct PTx {
    id: String,
    strand: String,
    gene: String,
    reads: String,
    label: String,
    exons: Vec<Iv>, // 1-based closed, sorted
    chain: Vec<Iv>, // introns, 0-based half-open
}

/// The value of ` reads "..."` (the key at the start or after a blank or `;`), as the script's pattern finds it.
fn reads_attr(a: &str) -> Option<&str> {
    let mut from = 0;
    while let Some(p) = a[from..].find("reads \"") {
        let (k, v) = (from + p, from + p + 7);
        if k == 0 || matches!(a.as_bytes()[k - 1], b' ' | b';') {
            if let Some(n) = a[v..].find('"').filter(|n| *n > 0) {
                return Some(&a[v..v + n]);
            }
        }
        from = k + 1;
    }
    None
}

/// Transcripts per contig, in the order of their transcript lines; a transcript without exon lines is left out.
fn provenance_gtf(gtf: &str) -> Result<HashMap<String, Vec<PTx>>> {
    let mut tx: indexmap::IndexMap<String, (String, PTx)> = Default::default();
    let mut ex: HashMap<String, Vec<Iv>> = HashMap::new();
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !matches!(f[2], "transcript" | "exon") {
            continue;
        }
        let Some(t) = quoted(f[8], "transcript_id \"") else { continue };
        if f[2] == "exon" {
            ex.entry(t.to_string()).or_default().push((int(f[3])?, int(f[4])?));
        } else {
            let gene = quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: a transcript line without gene_id: {l}"))?.to_string();
            let (reads, label) = (reads_attr(f[8]).unwrap_or(".").to_string(), quoted(f[8], "copies_status \"").unwrap_or(".").to_string());
            tx.insert(t.to_string(), (f[0].to_string(), PTx { id: t.to_string(), strand: f[6].to_string(), gene, reads, label, exons: Vec::new(), chain: Vec::new() }));
        }
    }
    let mut out: HashMap<String, Vec<PTx>> = HashMap::new();
    for (id, (contig, mut t)) in tx {
        let Some(mut e) = ex.remove(&id) else { continue };
        e.sort_unstable();
        t.chain = e.windows(2).map(|w| (w[0].1, w[1].0 - 1)).collect();
        t.exons = e;
        out.entry(contig).or_default().push(t);
    }
    Ok(out)
}

/// Spans (start, end, transcript) sorted by start, end, transcript name, with their starts and the longest span.
type Spans = (Vec<(i64, i64, u32)>, Vec<i64>, i64);

/// What one strand of a contig offers a read (read_provenance.contig_index); transcripts by their place in the contig's list.
#[derive(Default)]
struct StrandIndex {
    chain: HashMap<Vec<Iv>, Vec<u32>>,
    junctions: Vec<Iv>, // sorted
    has: HashMap<Iv, Vec<u32>>,
    mono: Spans,
    exons: Spans,
}

fn strand_index(txs: &[PTx], strand: &str) -> StrandIndex {
    let mut x = StrandIndex::default();
    let spans = |mut v: Vec<(i64, i64, u32)>| -> Spans {
        v.sort_unstable_by(|a, b| (a.0, a.1, &txs[a.2 as usize].id).cmp(&(b.0, b.1, &txs[b.2 as usize].id)));
        let (starts, longest) = (v.iter().map(|s| s.0).collect(), v.iter().map(|s| s.1 - s.0).max().unwrap_or(0));
        (v, starts, longest)
    };
    let (mut mono, mut exons) = (Vec::new(), Vec::new());
    for (i, t) in txs.iter().enumerate() {
        // a model without a strand is in both strands' index
        if t.strand != strand && t.strand != "." {
            continue;
        }
        let i = i as u32;
        if t.chain.is_empty() {
            mono.push((t.exons[0].0, t.exons[0].1, i));
        } else {
            x.chain.entry(t.chain.clone()).or_default().push(i);
            for j in &t.chain {
                let v = x.has.entry(*j).or_default();
                if v.last() != Some(&i) {
                    v.push(i);
                }
            }
            exons.extend(t.exons.iter().map(|e| (e.0, e.1, i)));
        }
    }
    x.junctions = x.has.keys().copied().collect();
    x.junctions.sort_unstable();
    (x.mono, x.exons) = (spans(mono), spans(exons));
    x
}

/// The span that covers most of [a, b] (1-based closed) with the covered share; the first of equals.
fn most_inside(a: i64, b: i64, (spans, starts, longest): &Spans) -> (f64, Option<u32>) {
    let (mut best, len) = ((0.0, None), (b - a + 1) as f64);
    for &(s, e, t) in &spans[starts.partition_point(|x| *x < a - longest)..] {
        if s > b {
            break;
        }
        if e < a {
            continue;
        }
        let share = (b.min(e) - a.max(s) + 1) as f64 / len;
        if share > best.0 {
            best = (share, Some(t));
        }
    }
    best
}

/// The junction of the index within `w` bases of `j` at both sides, the nearest (the first of equals).
fn near_junction(j: Iv, js: &[Iv], w: i64) -> Option<Iv> {
    let mut best: Option<(i64, Iv)> = None;
    for &k in &js[js.partition_point(|x| x.0 < j.0 - w)..] {
        if k.0 > j.0 + w {
            break;
        }
        let d = (k.0 - j.0).abs() + (k.1 - j.1).abs();
        if (k.1 - j.1).abs() <= w && best.is_none_or(|b| d < b.0) {
            best = Some((d, k));
        }
    }
    best.map(|b| b.1)
}

const RELATIONS: [&str; 8] = ["exact", "exact_after_replacement", "partial", "partial_after_replacement", "partial_ambiguous", "unspliced_model", "unspliced_in_exon", "none"];

/// One primary alignment, placed.
struct PRow {
    name: String,
    a: i64,
    b: i64,
    minus: bool,
    introns: usize,
    rel: usize,
    tids: Vec<u32>,
    replaced: Vec<(Iv, Iv)>,
    /// the chain after replacement, of a spliced read
    key: Option<Vec<Iv>>,
    /// false: an intron of the chain is not GT-AG, GC-AG or AT-AC (looked up only when no transcript carries the chain)
    canonical: Option<bool>,
}

#[derive(Default)]
struct PCount {
    rel: [u64; 8],
    shortexon: u64,
    rival: u64,
    replaced: indexmap::IndexMap<String, u64>,
}

/// The first field of every line after `skip` lines; a line without a tab counts whole, its newline included (the script's
/// `l.split('\t', 1)[0]`).
fn first_fields(path: &str, skip: usize, gz: bool) -> Result<HashSet<String>> {
    let mut text = String::new();
    if gz {
        std::io::Read::read_to_string(&mut flate2::read::MultiGzDecoder::new(std::fs::File::open(path).with_context(|| format!("open {path}"))?), &mut text)?;
    } else {
        text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    }
    Ok(text.split_inclusive('\n').skip(skip).filter(|l| gz && !l.starts_with('#') || !gz).map(|l| l.split('\t').next().unwrap().to_string()).collect())
}

/// Where each read went: from its alignment to the transcript it supports, with what was changed on the way.
///
/// RECONSTRUCTED after the run from the alignments and the assembly; the assembler itself keeps no per-read record. What is
/// read off exactly and what is inferred is said per column. One row per PRIMARY alignment.
///
/// OUT_PREFIX.reads.tsv.gz
///   read, contig, start, end, strand, introns          the alignment (1-based closed span; strand of the transcript)
///   relation       exact                    its intron chain is a transcript's chain                                   [exact]
///                  exact_after_replacement  after replacing junctions (below) its chain is a transcript's              [inferred]
///                  partial                  its chain is a contiguous piece of exactly one transcript (a shorter read) [exact]
///                  partial_after_replacement, partial_ambiguous (a piece of several transcripts: listed, up to 5)
///                  unspliced_model          no intron; >= 80% of it inside a single-exon transcript                    [exact]
///                  unspliced_in_exon        no intron; >= 80% of it inside one exon of a spliced transcript (not counted as support)
///                  none                     no transcript carries its chain
///   transcript, gene                        the transcript(s) and their gene
///   replaced       junctions of the read that are in no transcript but lie within --window bases of one that is, old>new.
///                  The assembler snaps and replaces weak junctions by a supported neighbour; this column infers that from
///                  the outcome, it does not read the assembler's decision                                               [inferred]
///   shortexon_rewrite   yes when the short-exon repair rewrote this read's alignment before assembly (--shortexons)     [exact]
///   rival_within_10ms   yes when another alignment of the read is within 10 ms of its best (--as-table): a near-tied multimapper [exact]
///   label          copies_status of the gene (expressed / shared / homology_only), when the assembly carries it            [exact]
///   sequence       for a tied read, the sequence it supports in PREFIX.copies.sequences.tsv: locus read at / number (--sequences) [exact]
///   reason         for relation none, why no transcript carries the chain:                                              [inferred]
///                  non-canonical junction   an intron that is not GT-AG, GC-AG or AT-AC (the assembler's strict gate; --fasta)
///                  under the read floor     fewer than 2 distinct alignments (start, end) share this chain on the contig
///                  removed by the rule R    with --polish-reasons (the assembler's own table, PREFIX.polish_reasons.tsv): the chain
///                                           was a transcript when the rules ran and R removed it                            [exact]
///                  removed by a later rule  the chain had N distinct alignments and passed the floor: isoform fraction,
///                                           retained intron, spliced share or the final filter removed it (not resolved)
///                  unspliced, no model here
///   A tied read is not given a copy of origin: `sequence` and `label` are all that can be said (docs/COPIES_FAMILY_BENCHMARK.md).
/// OUT_PREFIX.transcripts.tsv   one row per transcript: the reads behind it by relation, the reads the assembler counted
///   (attribute `reads`), reads rewritten by the short-exon repair, near-tied reads, the three most frequent junction replacements.
/// OUT_PREFIX.family_reads.tsv.gz (with --copies)   the rows of reads on a gene of a multi-copy family, or with a rival within 10 ms.
#[allow(clippy::too_many_arguments)]
fn provenance(gtf: &str, bam: &str, out: &str, fasta: Option<&str>, tab: Option<&str>, [ties, shortexons, sequences, copies, polish]: [Option<&str>; 5], w: i64, threads: usize) -> Result<()> {
    let exists = |p: &Option<&str>| p.is_some_and(|p| std::path::Path::new(p).exists());
    let txs = provenance_gtf(gtf)?;
    let contigs = contigs_of(bam)?;
    // the tie table of the same BAM names the reads the score table would give, without reading that (larger) table
    let tie: Option<HashSet<String>> = match tab {
        _ if exists(&ties) => Some(first_fields(ties.unwrap(), 0, true)?),
        Some(t) => Some(load_ties(t)?.into_keys().map(|q| String::from_utf8_lossy(&q).into_owned()).collect()),
        None => None,
    };
    let se: HashSet<String> = if exists(&shortexons) { first_fields(shortexons.unwrap(), 1, false)? } else { HashSet::new() };
    let header = |text: &str, path: &str, cols: &[&str]| -> Result<Vec<usize>> {
        let h: Vec<&str> = text.split('\n').next().unwrap_or("").split('\t').collect();
        cols.iter().map(|c| h.iter().position(|x| x == c).with_context(|| format!("{path} has no column {c}"))).collect()
    };
    let mut sq: HashMap<String, String> = HashMap::new();
    if exists(&sequences) {
        let (p, text) = (sequences.unwrap(), std::fs::read_to_string(sequences.unwrap())?);
        let i = header(&text, p, &["read_at", "candidate", "read_names"])?;
        for l in text.lines().skip(1) {
            let x: Vec<&str> = l.split('\t').collect();
            anyhow::ensure!(x.len() > *i.iter().max().unwrap(), "{p}: a short row: {l}");
            x[i[2]].split(',').for_each(|q| drop(sq.insert(q.to_string(), format!("{}/{}", x[i[0]], x[i[1]]))));
        }
    }
    let fam: Option<HashSet<String>> = match copies {
        Some(p) => {
            let text = std::fs::read_to_string(p).with_context(|| format!("read {p}"))?;
            let i = header(&text, p, &["gene_id"])?[0];
            // as the script: the row is cut at tabs with its newline on, so a last column never matches
            Some(text.split_inclusive('\n').skip(1).map(|l| l.split('\t').nth(i).map(str::to_string).with_context(|| format!("{p}: a short row: {l}"))).collect::<Result<_>>()?)
        }
        None => None,
    };
    // the assembler's own table: the rule that removed a chain, per contig and (strand, chain); the first row of a chain stays
    let mut removed: HashMap<String, HashMap<(String, Vec<Iv>), String>> = HashMap::new();
    if exists(&polish) {
        let p = polish.unwrap();
        for l in std::fs::read_to_string(p)?.lines().skip(1) {
            let x: Vec<&str> = l.split('\t').collect();
            anyhow::ensure!(x.len() > 5, "{p}: a short row: {l}");
            let ex: Vec<Iv> = x[3].split(',').map(|e| e.split_once('-').with_context(|| format!("{p}: not START-END: {e}")).and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect::<Result<_>>()?;
            if ex.len() > 1 {
                removed.entry(x[1].to_string()).or_default().entry((x[2].to_string(), ex.windows(2).map(|v| (v[0].1, v[1].0 - 1)).collect())).or_insert_with(|| x[5].to_string());
            }
        }
    }
    let fa = match fasta {
        Some(f) => Some(rustle::genome::IndexedFasta::open(f).with_context(|| format!("open {f}"))?),
        None => None,
    };
    let gz = |text: &[u8]| -> Result<Vec<u8>> {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(3));
        e.write_all(text)?;
        Ok(e.finish()?)
    };
    const COLS: &str = "read\tcontig\tstart\tend\tstrand\tintrons\trelation\ttranscript\tgene\treplaced\tshortexon_rewrite\trival_within_10ms\tlabel\tsequence\treason\n";
    let tmp = |f: &str| format!("{out}.{f}.tmp");
    let mut reads_out = BufWriter::new(std::fs::File::create(tmp("reads.tsv.gz")).with_context(|| format!("create {}", tmp("reads.tsv.gz")))?);
    let mut tx_out = BufWriter::new(std::fs::File::create(tmp("transcripts.tsv"))?);
    let mut fam_out = match fam {
        Some(_) => Some(BufWriter::new(std::fs::File::create(tmp("family_reads.tsv.gz"))?)),
        None => None,
    };
    reads_out.write_all(&gz(COLS.as_bytes())?)?;
    if let Some(o) = fam_out.as_mut() {
        o.write_all(&gz(COLS.as_bytes())?)?;
    }
    writeln!(tx_out, "transcript\tgene\tcontig\tstart\tend\tstrand\tintrons\treads_in_gtf\texact\texact_after_replacement\tpartial\tpartial_ambiguous\tunspliced\tshortexon_rewritten\trival_within_10ms\treplaced_junctions\tlabel")?;
    let pool = rustle::pool(threads)?;
    let mut total: indexmap::IndexMap<usize, u64> = Default::default();
    let none: Vec<PTx> = Vec::new();
    let pair = |(j, k): &(Iv, Iv)| format!("{}-{}>{}-{}", j.0 + 1, j.1, k.0 + 1, k.1);
    // contigs in batches of about 4 million records (1 to 2 GB of rows): the windows of a batch run together, and only a batch's rows
    // are held at once. Batches of 500 Mb left most threads waiting for the last window six times on a human library (audit 2026-12-26)
    let mut batches: Vec<Vec<(String, u64)>> = vec![Vec::new()];
    let mut held = 0;
    for (c, (_, n)) in contigs.iter().zip(rustle::bam::contig_record_counts(bam)?) {
        if held >= 4_000_000 {
            batches.push(Vec::new());
            held = 0;
        }
        held += n.unwrap_or(4_000_000);
        batches.last_mut().unwrap().push(c.clone());
    }
    for batch in &batches {
        let of: HashMap<&str, usize> = batch.iter().enumerate().map(|(i, c)| (c.0.as_str(), i)).collect();
        let lists: Vec<&Vec<PTx>> = batch.iter().map(|c| txs.get(&c.0).unwrap_or(&none)).collect();
        let indexes: Vec<[StrandIndex; 2]> = lists.iter().map(|t| [strand_index(t, "+"), strand_index(t, "-")]).collect();
        let jobs = windows(bam, batch, 5_000_000);
        type Ends = HashMap<(bool, Vec<Iv>), HashSet<Iv>>;
        // pass 1: every primary alignment that starts in the window, placed
        let parts: Vec<(Vec<PRow>, Ends)> = pool.install(|| {
            jobs.par_iter()
                .map(|&(c, lo, hi)| -> Result<(Vec<PRow>, Ends)> {
                    let (t, ix) = (lists[of[c]], &indexes[of[c]]);
                    let by_id = |v: &mut Vec<u32>| v.sort_unstable_by_key(|i| &t[*i as usize].id);
                    let (mut rows, mut ends, mut canon): (Vec<PRow>, Ends, HashMap<(bool, Vec<Iv>), bool>) = Default::default();
                    each_record(bam, c, lo, hi, |rec, start| {
                        let fl = rec.flags();
                        if fl.is_secondary() {
                            return Ok(());
                        }
                        let Some(r) = parse(rec)? else { return Ok(()) };
                        let minus = r.strand == "-";
                        let x = &ix[minus as usize];
                        let (ch, p) = rustle::bam::cigar_introns(start, rec)?;
                        let (a, b) = (start + 1, p);
                        let name = String::from_utf8_lossy(rec.name().map(|n| n.as_ref()).unwrap_or(b"")).into_owned();
                        let mut row = PRow { name, a, b, minus, introns: ch.len(), rel: 7, tids: Vec::new(), replaced: Vec::new(), key: None, canonical: None };
                        if ch.is_empty() {
                            match most_inside(a, b, &x.mono) {
                                (sh, Some(t)) if sh >= 0.8 => (row.rel, row.tids) = (5, vec![t]),
                                _ => {
                                    if let (sh, Some(t)) = most_inside(a, b, &x.exons) {
                                        if sh >= 0.8 {
                                            (row.rel, row.tids) = (6, vec![t]);
                                        }
                                    }
                                }
                            }
                        } else {
                            // a junction no transcript has is replaced by the nearest one within the window
                            let cc: Vec<Iv> = ch
                                .iter()
                                .map(|j| match x.has.contains_key(j).then_some(*j).or_else(|| near_junction(*j, &x.junctions, w).inspect(|k| row.replaced.push((*j, *k)))) {
                                    Some(k) => k,
                                    None => *j,
                                })
                                .collect();
                            ends.entry((minus, cc.clone())).or_default().insert((a, b));
                            let after = !row.replaced.is_empty() as usize;
                            if let Some(v) = x.chain.get(&cc) {
                                (row.rel, row.tids) = (after, v.clone());
                                by_id(&mut row.tids);
                            } else {
                                // transcripts whose chain holds this one as a contiguous piece
                                let mut pc: Vec<u32> = x.has.get(&cc[0]).map_or(Vec::new(), |v| v.iter().copied().filter(|i| { let full = &t[*i as usize].chain; full.len() > cc.len() && full.windows(cc.len()).any(|p| p == cc) }).collect());
                                by_id(&mut pc);
                                if pc.is_empty() {
                                    if let Some(fa) = &fa {
                                        if fa.contig_length(c).is_none() {
                                            anyhow::bail!("{} has no contig {c}", fasta.unwrap_or_default()); // not 'non-canonical' (audit 2026-12-12)
                                        }
                                        let key = (minus, cc.clone());
                                        row.canonical = Some(match canon.get(&key) {
                                            Some(ok) => *ok,
                                            None => {
                                                let two = |s: i64| fa.fetch(c, s.max(0), s + 2).unwrap_or_default().to_ascii_uppercase();
                                                let ok = cc.iter().all(|&(i0, i1)| {
                                                    let (d, ac) = (two(i0), two(i1 - 2));
                                                    let (d, ac) = if minus { (rc(&ac), rc(&d)) } else { (d, ac) };
                                                    matches!((d.as_slice(), ac.as_slice()), (b"GT", b"AG") | (b"GC", b"AG") | (b"AT", b"AC"))
                                                });
                                                canon.insert(key, ok);
                                                ok
                                            }
                                        });
                                    }
                                } else if pc.iter().all(|i| t[*i as usize].chain == t[pc[0] as usize].chain) {
                                    (row.rel, row.tids) = (2 + after, pc);
                                } else {
                                    pc.truncate(5);
                                    (row.rel, row.tids) = (4, pc);
                                }
                            }
                            row.key = Some(cc);
                        }
                        rows.push(row);
                        Ok(())
                    })?;
                    Ok((rows, ends))
                })
                .collect::<Result<_>>()
        })?;
        // distinct alignments per chain over the whole contig
        let mut all_ends: Vec<Ends> = batch.iter().map(|_| HashMap::new()).collect();
        let mut rows_of = Vec::new();
        for ((c, _, _), (rows, e)) in jobs.iter().zip(parts) {
            e.into_iter().for_each(|(k, v)| all_ends[of[c]].entry(k).or_default().extend(v));
            rows_of.push((of[*c], rows));
        }
        // pass 2: the rows as text, and what they add up to per transcript
        type Text = (Vec<u8>, Vec<u8>, HashMap<u32, PCount>, indexmap::IndexMap<usize, u64>);
        let texts: Vec<Text> = pool.install(|| {
            rows_of
                .par_iter()
                .map(|(k, rows)| -> Result<Text> {
                    let (contig, t, ends, gone) = (&batch[*k].0, lists[*k], &all_ends[*k], removed.get(&batch[*k].0));
                    let (mut text, mut famtext, mut agg, mut n): (String, String, HashMap<u32, PCount>, indexmap::IndexMap<usize, u64>) = Default::default();
                    for r in rows {
                        *n.entry(r.rel).or_default() += 1;
                        let s = if r.minus { "-" } else { "+" };
                        let mut genes: Vec<&str> = r.tids.iter().map(|i| t[*i as usize].gene.as_str()).collect();
                        genes.sort_unstable();
                        genes.dedup();
                        let reason = match (&r.key, r.rel) {
                            (_, rel) if rel != 7 => ".".to_string(),
                            (None, _) => "unspliced, no model here".to_string(),
                            (Some(cc), _) => {
                                let k = ends[&(r.minus, cc.clone())].len();
                                if r.canonical == Some(false) {
                                    "non-canonical junction".to_string()
                                } else if let Some(rule) = gone.and_then(|g| g.get(&(s.to_string(), cc.clone()))) {
                                    format!("removed by the rule {rule}")
                                } else if k < 2 {
                                    "under the read floor (1 distinct alignment)".to_string()
                                } else {
                                    format!("removed by a later rule ({k} distinct alignments)")
                                }
                            }
                        };
                        let rival = tie.as_ref().map(|x| x.contains(&r.name));
                        let short = se.contains(&r.name);
                        let dot = |v: String| if v.is_empty() { ".".to_string() } else { v };
                        let line = format!(
                            "{}\t{contig}\t{}\t{}\t{s}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{reason}\n",
                            r.name,
                            r.a,
                            r.b,
                            r.introns,
                            RELATIONS[r.rel],
                            dot(r.tids.iter().map(|i| t[*i as usize].id.as_str()).collect::<Vec<_>>().join(",")),
                            dot(genes.join(",")),
                            dot(r.replaced.iter().map(pair).collect::<Vec<_>>().join(";")),
                            if short { "yes" } else if shortexons.is_some() { "no" } else { "." },
                            match rival { None => ".", Some(true) => "yes", Some(false) => "no" },
                            r.tids.first().map_or(".", |i| t[*i as usize].label.as_str()),
                            sq.get(&r.name).map_or(".", |x| x),
                        );
                        if fam.as_ref().is_some_and(|f| rival == Some(true) || genes.iter().any(|g| f.contains(*g))) {
                            famtext += &line;
                        }
                        text += &line;
                        for i in &r.tids {
                            let c = agg.entry(*i).or_default();
                            c.rel[r.rel] += 1;
                            c.shortexon += short as u64;
                            c.rival += (rival == Some(true)) as u64;
                            if r.rel != 4 {
                                r.replaced.iter().for_each(|x| *c.replaced.entry(pair(x)).or_default() += 1);
                            }
                        }
                    }
                    Ok((gz(text.as_bytes())?, if fam.is_some() { gz(famtext.as_bytes())? } else { Vec::new() }, agg, n))
                })
                .collect::<Result<_>>()
        })?;
        let mut agg: HashMap<u32, PCount> = HashMap::new();
        for (j, (text, famtext, a, n)) in texts.into_iter().enumerate() {
            reads_out.write_all(&text)?;
            if let Some(o) = fam_out.as_mut() {
                o.write_all(&famtext)?;
            }
            n.into_iter().for_each(|(k, v)| *total.entry(k).or_default() += v);
            for (i, c) in a {
                let to = agg.entry(i).or_default();
                (0..8).for_each(|k| to.rel[k] += c.rel[k]);
                to.shortexon += c.shortexon;
                to.rival += c.rival;
                c.replaced.into_iter().for_each(|(k, v)| *to.replaced.entry(k).or_default() += v);
            }
            // the contig's windows are summed first
            let k = rows_of[j].0;
            if rows_of.get(j + 1).is_some_and(|next| next.0 == k) {
                continue;
            }
            let (contig, t, zero) = (&batch[k].0, lists[k], PCount::default());
            for (i, x) in t.iter().enumerate() {
            let c = agg.get(&(i as u32)).unwrap_or(&zero);
            // the three commonest replacements, the first seen of equals
            let mut top: Vec<(&String, &u64)> = c.replaced.iter().collect();
            top.sort_by_key(|x| std::cmp::Reverse(*x.1));
            let top: Vec<String> = top.iter().take(3).map(|(q, v)| format!("{q} x{v}")).collect();
            writeln!(tx_out, "{}\t{}\t{contig}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", x.id, x.gene, x.exons[0].0, x.exons[x.exons.len() - 1].1, x.strand, x.chain.len(), x.reads, c.rel[0], c.rel[1], c.rel[2] + c.rel[3], c.rel[4], c.rel[5], c.shortexon, c.rival, if top.is_empty() { ".".to_string() } else { top.join(";") }, x.label)?;
            }
            agg.clear();
        }
    }
    reads_out.flush()?;
    tx_out.flush()?;
    std::fs::rename(tmp("reads.tsv.gz"), format!("{out}.reads.tsv.gz"))?;
    std::fs::rename(tmp("transcripts.tsv"), format!("{out}.transcripts.tsv"))?;
    if let Some(mut o) = fam_out {
        o.flush()?;
        std::fs::rename(tmp("family_reads.tsv.gz"), format!("{out}.family_reads.tsv.gz"))?;
    }
    let n: u64 = total.values().sum();
    let mut by: Vec<(usize, u64)> = total.into_iter().collect();
    by.sort_by_key(|x| std::cmp::Reverse(x.1));
    let parts: Vec<String> = by.iter().map(|(k, v)| format!("{} {v} ({:.3})", RELATIONS[*k], *v as f64 / n.max(1) as f64)).collect();
    println!("read_provenance: {n} reads: {} -> {out}.reads.tsv.gz, {out}.transcripts.tsv", parts.join(", "));
    Ok(())
}

/// The CIGAR as the read sees it: read orientation, intron lengths dropped. Two records of one read with the same shape
/// differ in no matched or mismatched base, no indel, no clipped base and no intron position.
/// One u32 per op (length << 4 | kind; BAM op lengths have 28 bits): a quarter of a (Kind, usize) pair, kept per tied
/// (read, locus) pair.
type Shape = Vec<u32>;
fn op_code(kind: Kind, len: usize) -> u32 {
    (if kind == Kind::Skip { 0 } else { len as u32 }) << 4 | kind as u32
}

fn shape(r: &noodles_bam::Record) -> Result<Shape> {
    let mut c = Vec::new();
    for op in r.cigar().iter() {
        let op = op?;
        c.push(op_code(op.kind(), op.len()));
    }
    if r.flags().is_reverse_complemented() {
        c.reverse();
    }
    Ok(c)
}

/// A read's best record per locus (ms, is the primary, shape) -> (class, primary locus, identical loci, different loci);
/// None without a primary on a listed locus or without a rival within the band.
fn classify<'a>(recs: &[(&'a str, i64, bool, &Shape)]) -> Option<(&'static str, &'a str, Vec<&'a str>, Vec<&'a str>)> {
    // shortcut: with two primaries of one read name (a BAM with repeated names) the script takes the locus whose job
    // ended first; here the first by name
    let &(pl, pms, _, psh) = recs.iter().filter(|x| x.2).min_by_key(|x| x.0)?;
    let side = |same: bool| {
        let mut v: Vec<&str> = recs.iter().filter(|x| x.0 != pl && x.1 >= pms - BAND && (x.3 == psh) == same).map(|x| x.0).collect();
        v.sort_unstable();
        v
    };
    let (same, diff) = (side(true), side(false));
    let class = match (same.is_empty(), diff.is_empty()) {
        (true, true) => return None,
        (false, false) => "shared_contested",
        (true, false) => "contested",
        (false, true) => "shared",
    };
    Some((class, pl, same, diff))
}

/// read_class.load_placed: {read: (contig:call, locus)} for the reads ON a placed sequence (ms lead above 0).
fn load_placed(prefix: &str) -> Result<HashMap<String, (String, String)>> {
    let path = format!("{prefix}.tsv");
    let mut it = lines(&path)?.lines();
    let head = it.next().with_context(|| format!("{path} is empty"))??;
    let col = |name: &str| head.split('\t').position(|x| x == name).with_context(|| format!("{path} has no column {name}"));
    let (call, locus) = (col("call")?, col("locus")?);
    let mut info: HashMap<String, (String, String)> = HashMap::new();
    for l in it {
        let l = l?;
        let x: Vec<&str> = l.split('\t').collect();
        info.insert(x[0].to_string(), (x.get(call).context("a short line in the placed table")?.to_string(), x.get(locus).context("a short line in the placed table")?.to_string()));
    }
    let mut on = HashMap::new();
    for l in lines(&format!("{prefix}.reads.tsv.gz"))?.lines().skip(1) {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() == 3, "{prefix}.reads.tsv.gz: a line without three fields: {l}");
        if let (Some((call, locus)), Ok(lead)) = (info.get(f[1]), f[2].parse::<i64>()) {
            if lead > 0 {
                on.insert(f[0].to_string(), (format!("{}:{call}", f[1]), locus.clone()));
            }
        }
    }
    Ok(on)
}

fn read_class(gtf: &str, bam: &str, ties: &str, out: &str, threads: usize, placed: Option<&str>, psv: Option<&str>) -> Result<()> {
    if lacks_eqx(bam)? {
        eprintln!("rustle read-class: {bam} has M in its CIGARs and no = / X: it needs alignments written with --eqx (the pipeline stage `map` writes them). Nothing written.");
        std::process::exit(1);
    }
    // --psv: the per-copy test's table from the same pass, its other columns read meanwhile; its failure leaves the read classes standing
    let meta = psv.map(|_| {
        let (g, t) = (gtf.to_string(), ties.to_string());
        std::thread::spawn(move || psv_meta(&g, &t))
    });
    let loci = load_loci(gtf)?;
    // the loci each read is listed at within the band; a read at two or more is looked up in the BAM
    let at = tied_at(&loci, ties)?;
    let (span, best, psv_best) = scan_tied(&loci, &at, bam, threads, true, psv.is_some())?;
    let (l, a, sp) = (&loci, &at, &span);
    std::thread::scope(|s| {
        let job = psv.zip(meta).map(|(p, m)| (p, s.spawn(move || psv_table(l, a, sp, psv_best?, m.join().expect("the psv-column thread panicked")?, p))));
        let done = rc_tables(l, best, out, placed);
        if let Some((p, job)) = job {
            match job.join().expect("the psv-column thread panicked") {
                Ok(msg) => print!("{msg}"),
                Err(e) => {
                    eprintln!("rustle read-class --psv: {e:#}; no {p}");
                    let _ = std::fs::remove_file(p);
                }
            }
        }
        println!("{}", done?);
        Ok(())
    })
}

/// The read classes' two tables from the records rc_rec kept -> the summary line.
fn rc_tables(loci: &Loci, best: Result<RcBest>, out: &str, placed: Option<&str>) -> Result<String> {
    let best = best?;
    let mut reads: HashMap<&[u8], Vec<(&str, i64, bool, &Shape)>> = HashMap::new();
    for ((q, g), (ms, pri, sh)) in &best {
        reads.entry(q.as_slice()).or_default().push((loci.name(*g), *ms, *pri, sh));
    }
    let on = match placed {
        Some(p) => load_placed(p)?,
        None => HashMap::new(),
    };
    let col = |q: &[u8]| match (placed, std::str::from_utf8(q).ok().and_then(|q| on.get(q))) {
        (None, _) => String::new(),
        (Some(_), Some(x)) => format!("\t{}", x.0),
        (Some(_), None) => "\t.".to_string(),
    };
    let mut per: std::collections::BTreeMap<&str, [u64; 3]> = Default::default(); // locus -> shared, contested, on a placed sequence
    on.values().for_each(|(_, g)| per.entry(g.as_str()).or_default()[2] += 1);
    let mut names: Vec<&[u8]> = reads.keys().copied().chain(on.keys().map(|q| q.as_bytes())).collect();
    names.sort_unstable();
    names.dedup();
    let (mut n, mut unclassed, mut clear_placed, mut tied_placed) = ([0u64; 3], 0u64, 0u64, 0u64);
    let tmp = format!("{out}.read_class.tsv.gz.tmp");
    let mut w = BufWriter::new(flate2::write::GzEncoder::new(std::fs::File::create(&tmp).with_context(|| format!("create {tmp}"))?, flate2::Compression::default()));
    writeln!(w, "read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci{}", if placed.is_some() { "\tplaced_sequence" } else { "" })?;
    let list = |v: &[&str]| if v.is_empty() { ".".to_string() } else { v.join(",") };
    for q in names {
        let placed_at = std::str::from_utf8(q).ok().and_then(|q| on.get(q));
        match reads.get(q).and_then(|r| classify(r)) {
            None => {
                unclassed += reads.contains_key(q) as u64;
                if let Some((_, g)) = placed_at {
                    clear_placed += 1;
                    w.write_all(q)?;
                    writeln!(w, "\tclear\t{g}\t.\t.{}", col(q))?;
                }
            }
            Some((class, pl, same, diff)) => {
                n[["shared", "contested", "shared_contested"].iter().position(|x| *x == class).unwrap()] += 1;
                let e = per.entry(pl).or_default();
                e[0] += !same.is_empty() as u64;
                e[1] += !diff.is_empty() as u64;
                tied_placed += placed_at.is_some() as u64;
                w.write_all(q)?;
                writeln!(w, "\t{class}\t{pl}\t{}\t{}{}", list(&same), list(&diff), col(q))?;
            }
        }
    }
    w.into_inner().map_err(|e| anyhow::anyhow!("write {tmp}: {e}"))?.finish()?;
    let ltmp = format!("{out}.read_class.loci.tsv.tmp");
    let mut text = format!("locus\treads_shared\treads_contested{}\n", if placed.is_some() { "\treads_on_placed" } else { "" });
    for (g, c) in &per {
        text += &format!("{g}\t{}\t{}{}\n", c[0], c[1], if placed.is_some() { format!("\t{}", c[2]) } else { String::new() });
    }
    std::fs::write(&ltmp, text).with_context(|| format!("write {ltmp}"))?;
    std::fs::rename(&tmp, format!("{out}.read_class.tsv.gz"))?;
    std::fs::rename(&ltmp, format!("{out}.read_class.loci.tsv"))?;
    let on_placed = if placed.is_some() { format!("; on a placed sequence {} (clear {clear_placed}, tied {tied_placed})", on.len()) } else { String::new() };
    Ok(format!("read_class: {} reads at two or more loci: shared {}, contested {}, shared_contested {}, not classed {unclassed}{on_placed} -> {out}.read_class.tsv.gz", reads.len(), n[0], n[1], n[2]))
}

/// eq_classes.em_weighted: theta = placed + expected class reads; a read of a class is shared in proportion to
/// theta x weight (by weight alone while every theta of the class is 0). The sums run in the order numpy's bincount adds
/// them, so the result is the script's to the last bit. -> (theta per name, rounds, last step).
fn em_weighted(classes: &[(Vec<(&str, f64)>, f64)], placed: &HashMap<String, i64>, rounds: usize, tol: f64) -> (HashMap<String, f64>, usize, f64) {
    let mut names: Vec<&str> = classes.iter().flat_map(|c| c.0.iter().map(|x| x.0)).collect();
    names.sort_unstable();
    names.dedup();
    if names.is_empty() {
        return (HashMap::new(), 0, 0.0);
    }
    let ix: HashMap<&str, usize> = names.iter().enumerate().map(|(i, n)| (*n, i)).collect();
    let p: Vec<f64> = names.iter().map(|l| placed.get(*l).copied().unwrap_or(0) as f64).collect();
    // the classes by connected set of loci, in their order: a set's numbers depend on its own classes alone, so one that a round
    // leaves as it was (to the bit) stays so and is not computed again
    let mut uf: Vec<usize> = (0..names.len()).collect();
    for (c, _) in classes {
        c.windows(2).for_each(|x| rustle::uf_union(&mut uf, ix[x[0].0], ix[x[1].0]));
    }
    struct Set {
        loci: Vec<usize>,
        /// first entry of each class and the class's reads
        classes: Vec<(usize, f64)>,
        /// locus, weight, share by weight alone
        entries: Vec<(usize, f64, f64)>,
    }
    let mut sets: indexmap::IndexMap<usize, Set> = Default::default();
    for i in 0..names.len() {
        sets.entry(rustle::uf_find(&mut uf, i)).or_insert_with(|| Set { loci: vec![], classes: vec![], entries: vec![] }).loci.push(i);
    }
    for (c, n) in classes.iter().filter(|(c, _)| !c.is_empty()) {
        let s = &mut sets[&rustle::uf_find(&mut uf, ix[c[0].0])];
        let sum = c.iter().fold(0.0, |a, x| a + x.1);
        s.classes.push((s.entries.len(), *n));
        s.entries.extend(c.iter().map(|(l, w)| (ix[l], *w, w / sum)));
    }
    let mut add = vec![0.0; names.len()];
    // one round over a set: `theta` = None shares by weight alone
    let mut round = |s: &Set, theta: Option<&[f64]>| {
        s.loci.iter().for_each(|l| add[*l] = 0.0);
        for (k, (from, n)) in s.classes.iter().enumerate() {
            let e = &s.entries[*from..s.classes.get(k + 1).map_or(s.entries.len(), |x| x.0)];
            let z = theta.map_or(0.0, |t| e.iter().fold(0.0, |a, (l, w, _)| a + t[*l] * w));
            match theta {
                Some(t) if z > 0.0 => e.iter().for_each(|(l, w, _)| add[*l] += n * (t[*l] * w / z)),
                _ => e.iter().for_each(|(l, _, flat)| add[*l] += n * flat),
            }
        }
        s.loci.iter().map(|l| p[*l] + add[*l]).collect::<Vec<f64>>()
    };
    let mut theta = p.clone();
    let mut active: Vec<Set> = sets.into_values().collect();
    for s in &active {
        let new = round(s, None);
        s.loci.iter().zip(new).for_each(|(l, x)| theta[*l] = x);
    }
    let (mut r, mut d) = (0, 0.0);
    while r < rounds {
        r += 1;
        d = 0.0;
        active.retain(|s| {
            let new = round(s, Some(&theta));
            let mut same = true;
            for (l, x) in s.loci.iter().zip(new) {
                d = f64::max(d, (x - theta[*l]).abs());
                same &= x.to_bits() == theta[*l].to_bits();
                theta[*l] = x;
            }
            !same
        });
        if d < tol {
            break;
        }
    }
    (names.iter().map(|n| n.to_string()).zip(theta).collect(), r, d)
}

/// How the EM divides one read between its candidate loci (abundance x weight; by weight alone when every abundance is 0),
/// the largest share first. Not a statement of where the read came from.
fn read_shares<'a>(c: &'a [(String, i64)], theta: &HashMap<String, f64>, weight: impl Fn(i64) -> f64) -> Vec<(&'a str, i64, f64)> {
    let mut w: Vec<(&str, i64, f64)> = c.iter().map(|(l, g)| (l.as_str(), *g, theta.get(l).copied().unwrap_or(0.0) * weight(*g))).collect();
    let mut z = recurrence::py_sum(w.iter().map(|x| x.2));
    if z <= 0.0 {
        w.iter_mut().for_each(|x| x.2 = weight(x.1));
        z = recurrence::py_sum(w.iter().map(|x| x.2));
    }
    w.iter_mut().for_each(|x| x.2 /= z);
    w.sort_by(|a, b| b.2.total_cmp(&a.2));
    w
}

/// Python's `{x:.2g}`: two significant digits, trailing zeros dropped, an exponent below 1e-4 and from 100 on.
fn two_digits(x: f64) -> String {
    let sci = format!("{x:.1e}");
    let (m, e) = sci.split_once('e').unwrap();
    let e: i32 = e.parse().unwrap();
    let trim = |v: String| if v.contains('.') { v.trim_end_matches('0').trim_end_matches('.').to_string() } else { v };
    if (-4..2).contains(&e) {
        trim(format!("{x:.*}", (1 - e) as usize))
    } else {
        format!("{}e{}{:02}", trim(m.to_string()), if e < 0 { '-' } else { '+' }, e.abs())
    }
}

/// Remove every ` reads_em "..."; copies_status "...";` an earlier run left on a line (em_filter.py's `old` pattern).
fn strip_em_pair(line: &mut String) {
    const MID: &str = "\"; copies_status \"";
    let mut from = 0;
    while let Some(p) = line[from..].find(" reads_em \"") {
        let a = from + p;
        let end = line[a + 11..].find('"').and_then(|q| line[a + 11 + q..].strip_prefix(MID).map(|rest| (a + 11 + q + MID.len(), rest))).and_then(|(b, rest)| rest.find("\";").map(|q| b + q + 2));
        match end {
            Some(e) => line.replace_range(a..e, ""),
            None => from = a + 1,
        }
    }
}
#[allow(clippy::too_many_arguments)]
fn em_label(gtf: &str, bam: &str, tab: &str, out: &str, ties: &str, min_em: f64, t: f64, drop_under: bool, shares: Option<&str>, threads: usize) -> Result<()> {
    anyhow::ensure!(t >= 0.0, "--weighted must be 0 (counts only) or above");
    anyhow::ensure!(t > 0.0 || shares.is_none(), "--shares needs --weighted T");
    let reused = tie_table(gtf, bam, tab, ties, threads, true)?; // read when it is of these inputs, made otherwise
    // the loci of the assembly: contig and first exon start, for the order of the table
    let mut meta: indexmap::IndexMap<String, (String, i64)> = Default::default();
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let g = quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: an exon line without gene_id: {l}"))?;
            let s = int(f[3])?;
            let e = meta.entry(g.to_string()).or_insert_with(|| (f[0].to_string(), s));
            *e = (f[0].to_string(), e.1.min(s));
        }
    }
    let mut placed: HashMap<String, i64> = HashMap::new();
    for l in lines(&format!("{ties}.placed.tsv"))?.lines().skip(1) {
        let l = l?;
        let (g, n) = l.split_once('\t').with_context(|| format!("{ties}.placed.tsv: not two columns: {l}"))?;
        placed.insert(g.to_string(), int(n)?);
    }
    let alone: i64 = placed.values().sum();
    placed.remove("outside");
    let (mut rows, mut rivals) = (0usize, HashSet::new());
    // per read, in the order of the table: its candidate loci with the smallest gap, and the loci it is exactly tied at
    let mut gaps: indexmap::IndexMap<String, (indexmap::IndexMap<String, i64>, HashSet<String>)> = Default::default();
    for l in lines(ties)?.lines().skip(2) {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() == 5, "{ties}: not five columns: {l}");
        rows += 1;
        let gap = int(f[2])?;
        if t == 0.0 {
            rivals.insert(f[0].to_string());
            if gap != 0 {
                continue; // counts only: the scores decide nothing but which ties are exact
            }
        }
        let e = gaps.entry(f[0].to_string()).or_default();
        let g = e.0.entry(f[1].to_string()).or_insert(gap);
        *g = gap.min(*g);
        if gap == 0 {
            e.1.insert(f[1].to_string());
        }
    }
    if reused {
        println!("tie_table: {} reads with a rival within 10 ms, {rows} (read, locus) rows, {alone} reads placed alone -> {ties}", gaps.len().max(rivals.len()));
    }
    // classes of reads with the same candidates at the same gaps, in the order first seen; a candidate outside every locus
    // is the class's own no-locus member
    let (mut solo, mut classes): (HashMap<String, i64>, indexmap::IndexMap<Vec<(String, i64)>, f64>) = Default::default();
    let mut members: Vec<(&str, Vec<(String, i64)>)> = Vec::new(); // --shares: read, its candidates in the order of the tie table
    for (q, (d, tied)) in &gaps {
        if d.len() == 1 {
            d.keys().filter(|k| *k != "outside").for_each(|k| *placed.entry(k.clone()).or_default() += 1);
            continue;
        }
        if tied.len() == 1 {
            tied.iter().filter(|k| *k != "outside").for_each(|k| *solo.entry(k.clone()).or_default() += 1); // best score at one locus alone
        }
        let mut inside: Vec<&str> = d.keys().map(String::as_str).filter(|k| *k != "outside").collect();
        inside.sort_unstable();
        let mut class: Vec<(String, i64)> = d.iter().map(|(k, g)| (if k == "outside" { format!("outside#{}", inside.join(",")) } else { k.clone() }, *g)).collect();
        if shares.is_some() {
            members.push((q, class.clone()));
        }
        class.sort_unstable();
        class.dedup();
        *classes.entry(class).or_default() += 1.0;
    }
    // two classes that differ only in gaps whose weights both underflow to 0 (a small T) are one class
    let weight = |gap: i64| if gap == 0 { 1.0 } else { (-(gap as f64) / t).exp() };
    let mut by_weight: indexmap::IndexMap<Vec<(&str, u64)>, f64> = Default::default();
    for (c, n) in &classes {
        *by_weight.entry(c.iter().map(|(l, g)| (l.as_str(), weight(*g).to_bits())).collect()).or_default() += n;
    }
    let weighted: Vec<(Vec<(&str, f64)>, f64)> = by_weight.into_iter().map(|(c, n)| (c.into_iter().map(|(l, x)| (l, f64::from_bits(x))).collect(), n)).collect();
    let limit = rustle::env_parse("RUSTLE_EM_ROUNDS", 5000usize);
    let (theta, rounds, step) = em_weighted(&weighted, &placed, limit, 1e-6);
    if let Some(p) = shares {
        let mut w = flate2::write::GzEncoder::new(BufWriter::new(std::fs::File::create(format!("{p}.tmp")).with_context(|| format!("create {p}.tmp"))?), flate2::Compression::new(3));
        writeln!(w, "read\tlocus\tgap\tshare")?;
        for (q, c) in &members {
            for (l, g, x) in read_shares(c, &theta, weight) {
                writeln!(w, "{q}\t{l}\t{g}\t{x:.3}")?;
            }
        }
        w.finish()?.flush()?;
        std::fs::rename(format!("{p}.tmp"), p)?;
    }
    let mut mx = placed.clone();
    for (c, n) in &classes {
        c.iter().for_each(|(l, _)| *mx.entry(l.clone()).or_default() += *n as i64);
    }
    solo.into_iter().for_each(|(l, n)| *placed.entry(l).or_default() += n); // for the `expressed` label and the placed column only
    let here = |l: &str| placed.get(l).copied().unwrap_or(0);
    let em = |l: &str| theta.get(l).copied().unwrap_or(here(l) as f64);
    // kept at the precision the table prints
    let keep = |l: &str| format!("{:.2}", em(l)).parse::<f64>().unwrap() >= min_em;
    let status = |l: &str| if !keep(l) { "homology_only" } else if here(l) >= 1 { "expressed" } else { "shared" };
    let mut order: Vec<&String> = meta.keys().collect();
    order.sort_unstable_by_key(|l| (&meta[*l].0, meta[*l].1, *l));
    let mut text = String::from("locus\tplaced\tmax\tem\tkept\tstatus\n");
    for l in order {
        text += &format!("{l}\t{}\t{}\t{:.2}\t{}\t{}\n", here(l), mx.get(l).copied().unwrap_or(0), em(l), keep(l) as u8, status(l));
    }
    std::fs::write(format!("{out}.em.tsv.tmp"), text)?;
    std::fs::rename(format!("{out}.em.tsv.tmp"), format!("{out}.em.tsv"))?;
    // every transcript line of a locus gets its EM count and label; labels of an earlier run are replaced
    let gtf_text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut w = BufWriter::new(std::fs::File::create(format!("{out}.gtf.tmp"))?);
    let mut dropped = 0;
    for l in gtf_text.split_inclusive('\n') {
        let f: Vec<&str> = l.trim_end_matches('\n').split('\t').collect();
        if drop_under && f.len() > 8 && quoted(f[8], "gene_id \"").is_some_and(|g| meta.contains_key(g) && !keep(g)) {
            dropped += (f[2] == "transcript") as usize;
            continue;
        }
        match (f.len() > 8 && f[2] == "transcript").then(|| quoted(f[8], "gene_id \"")).flatten().filter(|g| meta.contains_key(*g)) {
            Some(g) => {
                let mut line = l.to_string();
                strip_em_pair(&mut line);
                writeln!(w, "{}; reads_em \"{:.1}\"; copies_status \"{}\";", line.trim_end_matches('\n').trim_end_matches(';'), em(g), status(g))?;
            }
            None => w.write_all(l.as_bytes())?,
        }
    }
    w.flush()?;
    std::fs::rename(format!("{out}.gtf.tmp"), format!("{out}.gtf"))?;
    let n = |s: &str| meta.keys().filter(|l| status(l) == s).count();
    if step < 1e-6 {
        println!("em_filter: EM converged in {rounds} rounds");
    } else {
        println!("em_filter: EM NOT converged: stopped at the limit of {limit} rounds, still moving by {} reads a round (loci near the threshold can change label with more rounds; RUSTLE_EM_ROUNDS raises the limit)", two_digits(step));
    }
    println!("em_filter: {} loci: expressed {}, shared {}, homology_only {} (under {min_em} reads by EM; {}) -> {out}.gtf", meta.len(), n("expressed"), n("shared"), n("homology_only"), if drop_under { format!("{dropped} transcripts dropped") } else { "kept and labelled".into() });
    Ok(())
}

// register 2570: the placed-side stages
mod flair_like;
mod placed;
mod project_models;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_spliced_read_goes_to_the_locus_with_all_its_introns() {
        // the cases of tools/tie_table.py --selftest: A shares 60 exon bases and holds the read's intron, B shares 100
        let names = vec!["A".to_string(), "B".to_string()];
        let ex = vec![(101, 130, 0), (101, 150, 1), (352, 381, 0), (352, 401, 1)];
        let gex = HashMap::from([("c".to_string(), HashMap::from([("+".to_string(), (ex.clone(), ex.iter().map(|x| x.0).collect(), 49))]))]);
        let mut loci = Loci { names, gex, junc: vec![HashSet::from([(150, 351)]), HashSet::from([(150, 400)])] };
        let spliced = Rec { blocks: vec![(101, 150), (351, 400)], junctions: vec![(150, 351)], secondary: false, ms: None, strand: "+" };
        let mono = Rec { blocks: vec![(101, 400)], junctions: vec![], secondary: false, ms: None, strand: "+" };
        assert_eq!((loci.name(locus_of(&loci, "c", &spliced, true)), loci.name(locus_of(&loci, "c", &mono, true))), ("A", "B"));
        assert_eq!(loci.name(locus_of(&loci, "c", &spliced, false)), "B"); // bases alone
        loci.junc = vec![HashSet::new(), HashSet::new()];
        assert_eq!(loci.name(locus_of(&loci, "c", &spliced, true)), "B"); // no locus holds the intron
        assert_eq!(loci.name(locus_of(&loci, "other", &spliced, true)), "outside");
        let two = [("a".to_string(), 45u64), ("b".to_string(), 20)];
        assert_eq!(windows("no.bam", &two, 20), vec![("a", 0, 20), ("a", 20, 40), ("a", 40, 45), ("b", 0, 20)]);
        assert_eq!(json_str("/a b/\"x\"\\é"), "\"/a b/\\\"x\\\"\\\\\\u00e9\"");
    }

    #[test]
    fn supported_ends_follow_the_script() {
        // the cases of tools/end_choice.py --selftest
        let v = [100, 500, 502, 505, 505, 507, 900, 905];
        assert_eq!((supported(&v, -1), supported(&v, 1)), (500, 905));
        let mut many = vec![10; 30];
        many.push(300);
        assert_eq!((supported(&many, 1), supported(&[5, 400, 900], -1)), (10, 5)); // no supported end: densest window, most extended on ties
        let ex = [(100, 200), (300, 400), (500, 900)];
        assert_eq!((new_ends(&ex, "+", &[100, 150, 152], &[900, 700, 705], "53"), new_ends(&ex, "+", &[100, 150, 152], &[900, 700, 705], "3")), ((150, 705), (100, 705)));
        assert_eq!((new_ends(&ex, "-", &[100, 150, 152], &[900, 700, 705], "5"), new_ends(&ex, "+", &[100], &[900], "53")), ((100, 705), (100, 900)));
        assert_eq!(new_ends(&ex, "+", &[50, 60, 62], &[950, 940, 941], "53"), (100, 900)); // never outward
        let v = [1000, 1000, 1000, 1000, 700, 700, 700, 700, 700, 702];
        assert_eq!(secondary(&v, 1, 1000), Some((700, 6)));
        let mut far = vec![1000; 20];
        far.extend([700; 5]);
        assert_eq!((secondary(&far, 1, 1000), secondary(&[100, 100, 100, 100, 400, 400, 400, 400, 400], -1, 100)), (None, Some((400, 5))));
        let seq = [vec![b'C'; 60], b"AATAAA".to_vec(), vec![b'C'; 14], vec![b'G'; 40]].concat();
        let rich = [vec![b'C'; 80], vec![b'A'; 20]].concat();
        let cut = |s: &[u8], a: i64, b: i64| Ok(s[(a as usize).min(s.len())..(b as usize).min(s.len())].to_vec());
        assert_eq!(polya_context(&|a, b| cut(&seq, a, b), 80, true).unwrap(), (true, false));
        assert_eq!(polya_context(&|a, b| cut(&rich, a, b), 80, true).unwrap(), (false, true));
    }

    #[test]
    fn capped_clusters_follow_the_script() {
        // capg.clusters: the commonest capped position takes its neighbours within 10; a cluster needs 3 capped reads
        // and half of the informative ones there; largest first
        let m = |v: &[(i64, u64)]| v.iter().copied().collect::<HashMap<i64, u64>>();
        let cap = m(&[(100, 4), (105, 1), (300, 2), (500, 3), (508, 3), (700, 0)]);
        let inf = m(&[(100, 5), (105, 2), (300, 2), (500, 3), (508, 3), (505, 20), (700, 9)]);
        assert_eq!(cap_clusters(&cap, &inf), vec![(100, 5, 7)]); // 300: 2 reads; 500 (ties go to the smaller position): 6 capped of 26
        assert_eq!(cap_clusters(&m(&[(10, 3), (40, 5)]), &m(&[(10, 3), (40, 5)])), vec![(40, 5, 5), (10, 3, 3)]);
        assert!(in_any(&[(1, 4), (5, 12)], 3) && !in_any(&[(1, 4), (5, 12)], 4) && !in_any(&[(1, 4)], 0));
    }

    #[test]
    fn per_copy_test_follows_the_script() {
        // psv_labels --selftest, the row 2206 part
        // xs sorted, as the scan leaves them; read position q lies at reference position q
        let m = |runs: &[(i32, i32)], xs: &[i32]| Marks { runs: runs.iter().map(|r| (r.0, r.1, r.0)).collect(), xs: xs.iter().map(|x| (*x, *x)).collect(), rev: false };
        let carried = |r: &[(u32, Marks)]| super::carried(r, |_, _| true);
        // locus 0 matches 0-20; locus 1 mismatches at 5 and 9; locus 2 mismatches at 5
        let r = vec![(0, m(&[(0, 20)], &[])), (1, m(&[(0, 5), (6, 9), (10, 20)], &[5, 9])), (2, m(&[(0, 5), (6, 20)], &[5]))];
        assert_eq!(carried(&r), (vec![0], vec![1, 2]));
        assert_eq!(carried(&r[..1]), (vec![], vec![]));
        // position 3: one record does not cover it; position 2: all mismatch; both say nothing
        let r = vec![(0, m(&[(4, 10)], &[2, 3])), (1, m(&[(4, 10)], &[2, 3])), (2, m(&[(4, 10)], &[2]))];
        assert_eq!(carried(&r), (vec![0, 1, 2], vec![]));
        // row 2439: the = record's reference base at a site is enough, one X record's too; no record at a site: the position is dropped
        let r = vec![(0, m(&[(0, 10)], &[])), (1, Marks { runs: vec![(0, 3, 90), (4, 10, 94)], xs: vec![(3, 93)], rev: false })];
        let at = |site: (u32, i32)| super::carried(&r, move |g, p| (g, p) == site);
        assert_eq!((at((0, 3)), at((1, 93)), at((0, 4))), ((vec![0], vec![1]), (vec![0], vec![1]), (vec![0, 1], vec![])));
        // row 2636: the position (3 in locus 0, 93 in locus 1) counts when it is in an exon of one of the two, not when it is in none
        let ex = |e: [Vec<Iv>; 2]| super::carried(&r, move |g, p| in_exon(&e[g as usize], p));
        assert_eq!((ex([vec![(1, 4)], vec![]]), ex([vec![], vec![(50, 60), (94, 94)]])), ((vec![0], vec![1]), (vec![0], vec![1])));
        assert_eq!(ex([vec![(1, 3), (5, 9)], vec![(95, 99)]]), (vec![0, 1], vec![]));
        let back = Marks { runs: vec![(0, 10, 59)], xs: vec![], rev: true };
        assert_eq!((back.at(3), back.at(10)), (Some((false, 56)), None)); // a record on the reverse strand
        assert!((binom_sf(2, 2, 0.5) - 0.25).abs() < 1e-9 && binom_sf(0, 5, 0.1) == 1.0 && binom_sf(900, 5000, 0.002) < 1e-9 && binom_sf(2, 5000, 0.002) > 0.99);
        let base_label = |o, f, l| super::base_label(o, f, l, 0.002, 59);
        let lab = |o, f, l| base_label(o, f, l).0;
        assert_eq!([lab(3, 3, 0), lab(1, 1, 0), lab(0, 0, 60), lab(0, 0, 5), lab(0, 0, 0), lab(2, 2, 400), lab(0, 9, 300)], ["supported", "unconfirmed", "not_carried", "unconfirmed", "identical", "unconfirmed", "identical"]);
        assert_eq!((base_label(0, 0, 60).1.as_str(), base_label(0, 9, 300).1.as_str()), ("0.049", "."));
    }

    #[test]
    fn the_one_sided_label_needs_support_against_every_partner() {
        // psv_labels --selftest, rows 2074 / 2075: reads x, y match A and mismatch B at one position; C is identical to A
        let d = tempfile::tempdir().unwrap();
        let out = d.path().join("o").display().to_string();
        let loci = Loci { names: ["A", "B", "C"].map(String::from).to_vec(), gex: HashMap::new(), junc: vec![] };
        let span = (0..3).map(|g| (g, ("c", 0, 100))).collect();
        let eq = || Marks { runs: vec![(0, 10, 50)], xs: vec![], rev: false };
        let off = || Marks { runs: vec![(0, 3, 90), (4, 10, 94)], xs: vec![(3, 93)], rev: false };
        let labels = |n: usize, rule2: bool| {
            let mut reads: HashMap<Vec<u8>, Vec<(u32, Marks)>> = (0..n).map(|i| (vec![i as u8], vec![(0, eq()), (1, off())])).collect();
            reads.insert(b"ac".to_vec(), vec![(0, eq()), (2, eq())]);
            one_sided(&loci, &[2, 2, 1], &span, reads, &HashMap::new(), &HashMap::new(), rule2, |_, _| true, &out).unwrap();
            std::fs::read_to_string(&out).unwrap().lines().skip(1).map(|l| l.split('\t').skip(7).collect::<Vec<_>>().join(" ")).collect::<Vec<_>>()
        };
        let a = "supported partners 2, covered 1, supported against 1, lost to 0";
        assert_eq!(labels(2, false), [a, "unconfirmed partners 1, covered 1, supported against 0, lost to 1", "identical partners 1, none covered"]);
        assert_eq!(labels(1, false)[0], "unconfirmed partners 2, covered 1, supported against 0, lost to 0"); // one read = possible error
        assert_eq!(labels(4, true)[1], "unconfirmed partners 1, covered 1, supported against 0, lost to 0"); // rule 2 needs five
        assert_eq!(labels(5, true)[1], "unconfirmed partners 1, covered 1, supported against 0, lost to 1");
    }

    #[test]
    fn provenance_helpers_follow_the_script() {
        assert_eq!(reads_attr("gene_id \"g\"; reads \"7\";"), Some("7"));
        assert_eq!(reads_attr("cap_reads \"3\"; x \"1\";reads \"9\""), Some("9")); // cap_reads is another key
        assert_eq!(reads_attr("cap_reads \"3\";"), None);
        // nearest junction within 10 at both sides; the first of equals; none when one side is further
        let js = [(100, 200), (104, 205), (108, 200), (300, 400)];
        assert_eq!(near_junction((106, 200), &js, 10), Some((108, 200)));
        assert_eq!(near_junction((102, 203), &js, 10), Some((104, 205)));
        assert_eq!(near_junction((100, 215), &js, 10), Some((104, 205)));
        assert_eq!(near_junction((320, 400), &js, 10), None);
        // the span covering most of the read; the first of equals
        let sp: Spans = (vec![(1, 50, 0), (40, 200, 1), (40, 200, 2)], vec![1, 40, 40], 160);
        assert_eq!(most_inside(41, 140, &sp), (1.0, Some(1)));
        assert_eq!(most_inside(1, 100, &sp).1, Some(1));
        assert_eq!(most_inside(300, 400, &sp), (0.0, None));
    }

    #[test]
    fn read_classes_follow_the_script() {
        // the cases of tools/read_class.py --selftest
        let (a, b): (Shape, Shape) = (vec![op_code(Kind::SequenceMatch, 16)], vec![op_code(Kind::SequenceMatch, 10), op_code(Kind::SequenceMismatch, 1), op_code(Kind::SequenceMatch, 5)]);
        assert_ne!(op_code(Kind::Skip, 500), op_code(Kind::Match, 0)); // an intron's length is dropped, its kind kept
        assert_eq!(classify(&[("A", 100, true, &a), ("B", 100, false, &a)]), Some(("shared", "A", vec!["B"], vec![])));
        assert_eq!(classify(&[("A", 100, true, &a), ("B", 95, false, &b)]), Some(("contested", "A", vec![], vec!["B"])));
        assert_eq!(classify(&[("C", 93, false, &b), ("B", 100, false, &a), ("A", 100, true, &a)]), Some(("shared_contested", "A", vec!["B"], vec!["C"])));
        assert_eq!((classify(&[("A", 100, true, &a), ("B", 80, false, &b)]), classify(&[("B", 80, false, &b)])), (None, None)); // out of the band; no primary on a locus
    }

    #[test]
    fn em_shares_tied_reads_as_the_script() {
        // two loci, 10 reads tied at equal weight, 5 placed at A alone: the tied reads follow the placed ones
        let placed: HashMap<String, i64> = [("A".to_string(), 5)].into_iter().collect();
        let (theta, rounds, step) = em_weighted(&[(vec![("A", 1.0), ("B", 1.0)], 10.0)], &placed, 5000, 1e-6);
        assert!(step < 1e-6 && rounds > 1 && (theta["A"] + theta["B"] - 15.0).abs() < 1e-9 && theta["A"] > 14.9, "{theta:?} {rounds}");
        // nothing placed: shared by weight, exp(0) against exp(-5)
        let (theta, _, _) = em_weighted(&[(vec![("A", 1.0), ("B", (-5.0f64).exp())], 4.0)], &HashMap::new(), 5000, 1e-6);
        assert!(theta["A"] > 3.99 && theta["B"] < 0.01);
        assert_eq!(em_weighted(&[], &placed, 5000, 1e-6).1, 0);
        // a read's shares: one substitution behind at a 10-fold abundance keeps the nearer place; no abundance at all = by weight
        let (c, w) = (vec![("A".to_string(), 5), ("B".to_string(), 0)], |g: i64| (-g as f64).exp());
        let s = read_shares(&c, &[("A".to_string(), 30.0), ("B".to_string(), 3.0)].into(), w);
        assert!(s[0].0 == "B" && s[0].2 > 0.9 && (s[0].2 + s[1].2 - 1.0).abs() < 1e-9, "{s:?}");
        assert_eq!(read_shares(&[("A".to_string(), 0), ("B".to_string(), 0)], &HashMap::new(), w).iter().map(|x| x.2).collect::<Vec<_>>(), [0.5, 0.5]);
        // an earlier run's pair goes whole (audit 2026-12-13: the cut stopped 4 bytes early and left `ed";`)
        let mut l = "gene_id \"g\"; reads_em \"12.0\"; copies_status \"expressed\"; x \"1\"; reads_em \"3\"; y \"2\";".to_string();
        strip_em_pair(&mut l);
        assert_eq!(l, "gene_id \"g\"; x \"1\"; reads_em \"3\"; y \"2\";");
        assert_eq!([1e-5, 0.19, 1.26e-5, 0.000123, 3.0, 12.4, 150.0, 0.00096].map(two_digits), ["1e-05", "0.19", "1.3e-05", "0.00012", "3", "12", "1.5e+02", "0.00096"]);
    }
}

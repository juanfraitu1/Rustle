//! Small utility commands merged into one multi-call binary.
//!
//! Subcommands preserve the old standalone CLIs:
//!   utilities gff-to-gtf REFSEQ.gff[.gz] CHROM OUT.gtf
//!   utilities locus-bed PRED.gtf --out PREFIX [--ref REF.gtf] [--min-overlap 0.10]
//!   utilities mcl-port --graph EDGES.tsv [--inflation 2.8] [--prune 1e-9] [--max-iter 100]
//!   utilities parcn --copies-fa FA --mat FA --pat FA --out PREFIX [--minimap2 PATH] [--threads 4]
//!   utilities candidate-augment --fasta G.fa --copies P.fam.copies.tsv --copies-fa P.fam.copies.fa
//!                        --regions P.fam.copies.regions --cand P.cand --out P.aug
//!   utilities sd-scan --genome FA --out PREFIX [--threads 4]     (or --version-key)
//!   utilities sample-counts --gtf FINAL.gtf --bam A.bam,B.bam --samples A,B --out COUNTS.tsv
//!   utilities guide --gtf DENOVO.gtf --guide GUIDE.gtf[.gz] --bam BAM --out GUIDED.gtf
//!   utilities end-artifacts --gtf FINAL.gtf --fasta G.fa --out OUT.gtf [--mode drop|tag] [--flags FLAGS.tsv]

use anyhow::Result;
use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "utilities", about = "Small utility subcommands")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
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
    /// Bit-faithful port of bench/mcl_port.py (the Python MCL comparator).
    MclPort {
        /// Edge file: u<TAB>v<TAB>w per undirected edge.
        #[arg(long)]
        graph: String,
        #[arg(long, default_value_t = 2.8)]
        inflation: f64,
        #[arg(long, default_value_t = 1e-9)]
        prune: f64,
        #[arg(long, default_value_t = 100)]
        max_iter: usize,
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
    /// Families whose copy windows hold more than --max records (docs/archive/2026-11/LEDGER_O1.md:3502 (GENOMEWIDE_FAST_2026-10-12.md)): writes OUT as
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
    /// PSV columns of every family of a copy catalog, WITHOUT reads (docs/archive/2026-11/LEDGER_O2.md:731 (PREREG_psv_semiglobal_engine_2026-10-12.md)):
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
    /// docs/superpowers/specs/2026-10-13-o1-layered-hierarchy-design.md): seed -> chain -> refine -> decompose, written as
    /// OUT.sd.{candidates,blocks,pairs,segments,families,duplicons,params}.tsv + OUT.sd.anchors.bin, with the sandbox
    /// CLI's default parameters. `--version-key` prints the line the driver's `sd` stage keys its cache on, and exits.
    ///
    /// Gates in docs/archive/2026-11/LEDGER_O1.md:4038 (PREREG_sedef_rs_layers_2026-10-13.md) (register 1278-1280): sd-scan's SD calls failed V1/V1b (recall
    /// about 0.40 against SEDEF) and its duplicons failed V2 (held-out family score 0.5153 against DupMasker), so its
    /// tables feed `mcl_families --sd-cache` as an opt-in, unvalidated alternative to `--hierarchy-sd` /
    /// `--hierarchy-duplicons`; the SD layer built from them uses every `ok` pair (no identity or length floor). Measured
    /// cost with 4 threads: about 18 min and 10 GiB peak per human genome, about 55 min and 19 GiB for gorilla.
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
        /// BISER's mode instead of SEDEF's: search the genome without its soft-masked bases (no unmasked-seed rule, no
        /// unmasked-base filter).
        #[arg(long)]
        masked_space: bool,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::GffToGtf { gff, chrom, out } => gff_to_gtf::run(&gff, &chrom, &out),
        Cmd::Guide { gtf, guide, bam, out, threads } => guide_run(&gtf, &guide, &bam, &out, threads),
        Cmd::SampleCounts { gtf, bam, samples, out, split } => sample_counts_run(&gtf, &bam, &samples, &out, split),
        Cmd::EndArtifacts { gtf, fasta, out, mode, flags, rule } => end_artifacts_run(&gtf, &fasta, &out, &mode, flags.as_deref(), &rule),
        Cmd::LocusBed {
            pred,
            out,
            r#ref,
            min_overlap,
        } => locus_bed::run(&pred, &out, r#ref.as_deref(), min_overlap),
        Cmd::MclPort {
            graph,
            inflation,
            prune,
            max_iter,
        } => mcl_port::run(&graph, inflation, prune, max_iter),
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
        Cmd::SdScan { genome, out, threads, version_key, pairs_only, masked_space } => {
            let mut p = rustle::sedef::scan::ScanParams::default();
            if masked_space {
                (p.masked_space, p.seed_uppercase, p.min_uppercase) = (true, false, 0);
            }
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
    }
}

/// GTF attribute `key "value"` as a whole attribute: `reads` never matches inside `matched_reads "..."`, nor
/// `transcript_id` the tail of `ref_transcript_id` (audit 2026-11-07, third pass: three readers, one rule).
fn gtf_attr<'a>(s: &'a str, k: &str) -> Option<&'a str> {
    s.split(';').map(str::trim).find_map(|a| a.strip_prefix(k)?.strip_prefix(" \"")?.split('"').next())
}

fn end_artifacts_run(gtf: &str, fasta: &str, out: &str, mode: &str, flags: Option<&str>, rule: &str) -> Result<()> {
    use anyhow::Context;
    use rayon::prelude::*;
    use rustle::end_artifacts as ea;
    use std::collections::{BTreeMap, HashSet};
    use std::io::Write;
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let attr = |s: &str, k: &str| gtf_attr(s, k).map(String::from);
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
    let mut sup_j: std::collections::HashMap<Locus, HashSet<(i64, i64)>> = Default::default();
    let mut sup_end: std::collections::HashMap<Locus, Vec<i64>> = Default::default();
    for (t, (_, s, r, ex)) in m.iter() {
        if *r > ea::MAX_READS && !ex.is_empty() {
            let l = locus(t);
            sup_j.entry(l.clone()).or_default().extend(ex.windows(2).map(|w| (w[0].1, w[1].0)));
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
    let mut flagged: HashSet<&str> = HashSet::new();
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

fn sample_counts_run(gtf: &str, bams: &str, samples: &str, out: &str, split: rustle::sample_counts::Split) -> Result<()> {
    use anyhow::{ensure, Context};
    use noodles_sam::alignment::record::cigar::op::Kind;
    use rustle::sample_counts::{count, Tx};
    use std::collections::BTreeMap;
    use std::io::Write;
    let (bams, names): (Vec<&str>, Vec<&str>) = (bams.split(',').collect(), samples.split(',').collect());
    ensure!(bams.len() == names.len(), "sample-counts: {} BAMs but {} sample names", bams.len(), names.len());
    let attr = |s: &str, k: &str| gtf_attr(s, k).map(String::from);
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
    let txs: Vec<Tx> = order
        .iter()
        .map(|t| {
            let mut x = by.remove(t).unwrap();
            x.exons.sort_unstable();
            x
        })
        .collect();
    let mut cols = Vec::new();
    for (bam, name) in bams.iter().zip(&names) {
        let mut reader = rustle::bam::open_bam(bam, rustle::bam::bgzf_workers()).with_context(|| format!("open {bam}"))?;
        let header = reader.read_header()?;
        let refs: Vec<String> = header.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).to_string()).collect();
        let reads = reader.records().filter_map(|r| {
            let r = r.unwrap_or_else(|e| panic!("sample-counts: {bam}: {e}"));
            let fl = r.flags();
            if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() || fl.is_qc_fail() {
                return None;
            }
            let (Some(id), Some(st)) = (r.reference_sequence_id(), r.alignment_start()) else { return None };
            let (id, mut p) = (id.ok()?, usize::from(st.ok()?) as i64 - 1);
            let mut ex = vec![(p, p)];
            for op in r.cigar().iter() {
                let op = op.ok()?;
                match op.kind() {
                    Kind::Match | Kind::Deletion | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        p += op.len() as i64;
                        ex.last_mut().unwrap().1 = p;
                    }
                    Kind::Skip => {
                        p += op.len() as i64;
                        ex.push((p, p));
                    }
                    _ => {}
                }
            }
            ex.retain(|e| e.1 > e.0);
            (!ex.is_empty()).then(|| (refs[id].clone(), ex))
        });
        let (c, seen, comp) = count(&txs, reads, split);
        eprintln!("[sample-counts] {name}: seen {seen}, compatible {comp}, unassigned {}", seen - comp);
        cols.push(c);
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

mod gff_to_gtf {
    use anyhow::{Context, Result};
    use std::collections::HashMap;
    use std::io::{BufRead, BufReader, Write};

    fn attrs(s: &str) -> HashMap<&str, &str> {
        let mut d = HashMap::new();
        for kv in s.trim_end_matches(';').split(';') {
            if let Some((k, v)) = kv.split_once('=') {
                d.insert(k.trim(), v.trim());
            }
        }
        d
    }

    pub fn run(src: &str, chrom: &str, out: &str) -> Result<()> {
        let file = std::fs::File::open(src).with_context(|| format!("opening {src}"))?;
        let reader: Box<dyn BufRead> = if src.ends_with(".gz") {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
        } else {
            Box::new(BufReader::new(file))
        };

        let mut exons: HashMap<String, Vec<(u64, u64, String, String)>> = HashMap::new();
        let mut order: Vec<String> = Vec::new();
        let mut info: HashMap<String, (String, String)> = HashMap::new();
        // gene / pseudogene features: an exon whose Parent is one of these (a pseudogene with no transcript) is its own
        // transcript of that gene; it used to get gene_id "" and locus-bed merged all of them into one locus
        let mut genes: HashMap<String, String> = HashMap::new();

        for line in reader.lines() {
            let line = line?;
            if line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 9 || f[0] != chrom {
                continue;
            }
            let a = attrs(f[8]);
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
    use std::collections::HashMap;
    use std::io::{BufRead, BufReader, Write};

    type Locus = (String, i64, i64, String, u64, u32);

    use super::gtf_attr as attr;

    fn loci(path: &str) -> Result<(Vec<String>, HashMap<String, Locus>)> {
        let f = std::fs::File::open(path).with_context(|| format!("opening {path}"))?;
        let mut tx: HashMap<String, Vec<(String, i64, i64, String)>> = HashMap::new();
        let mut gene_of: HashMap<String, String> = HashMap::new();
        let mut reads_of: HashMap<String, u64> = HashMap::new();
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
        let mut out: HashMap<String, Locus> = HashMap::new();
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

        let mut bych: HashMap<&str, Vec<&String>> = HashMap::new();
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
            std::collections::HashSet::new(),
            std::collections::HashSet::new(),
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
    use anyhow::{Context, Result};
    use std::collections::HashMap;
    use std::io::{BufRead, BufReader, Write};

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
            let mut row: HashMap<usize, f64> = HashMap::new();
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
        fn find(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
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
        let mut groups: HashMap<usize, Vec<String>> = HashMap::new();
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

    pub fn run(graph: &str, inflation: f64, prune: f64, max_iter: usize) -> Result<()> {
        let f = std::fs::File::open(graph).with_context(|| format!("opening {}", graph))?;
        let mut raw: Vec<(String, String, f64)> = Vec::new();
        for line in BufReader::new(f).lines() {
            let line = line?;
            let fs: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
            if fs.len() >= 3 {
                raw.push((fs[0].to_string(), fs[1].to_string(), fs[2].parse::<f64>()?));
            }
        }
        let mut nodes: Vec<String> = raw
            .iter()
            .flat_map(|(u, v, _)| [u.clone(), v.clone()])
            .collect();
        nodes.sort();
        nodes.dedup();
        let ix: HashMap<&str, usize> = nodes
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();
        let edges: Vec<(usize, usize, f64)> = raw
            .iter()
            .map(|(u, v, w)| (ix[u.as_str()], ix[v.as_str()], *w))
            .collect();
        let out = std::io::stdout();
        let mut w = std::io::BufWriter::new(out.lock());
        for c in mcl(&nodes, &edges, inflation, prune, max_iter) {
            writeln!(w, "{}", c.join("\t"))?;
        }
        Ok(())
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
    use std::collections::{BTreeMap, HashMap};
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
            return Ok(HashMap::new());
        }
        let mut by_fam: HashMap<String, Vec<Locus>> = HashMap::new();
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
        let mut out: HashMap<String, Vec<Assignment>> = HashMap::new();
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
                return;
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

/// Augment the genome, copies table, copies FASTA and regions with flagged o3 candidates
/// (spec `docs/superpowers/specs/2026-10-02-o3-candidates-design.md` §4, §7).
mod candidate_augment {
    use anyhow::{anyhow, bail, Context, Result};
    use std::collections::{HashMap, HashSet};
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

        let mut seen: HashSet<&str> = HashSet::new();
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
        let mut next_idx: HashMap<String, usize> = HashMap::new();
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
        let mut families_set: HashSet<&str> = HashSet::new();

        for &ri in &flagged {
            let r = &cand_table.rows[ri];
            let fid = cand_table.get_by_row(r, "family").unwrap();
            let cid = cand_table.get_by_row(r, "candidate").unwrap();
            let n = contigs[cid].len();
            let idx = *next_idx
                .get(fid)
                .ok_or_else(|| anyhow!("candidate {cid}: family {fid} has no row in {copies}"))?;
            next_idx.insert(fid.to_string(), idx + 1);

            let mut val: HashMap<String, String> = HashMap::new();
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
            val.insert("source".to_string(), "o3_candidate".to_string());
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
        let mut with_region: HashSet<String> = HashSet::new();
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
        let mut seqs: HashMap<String, String> = HashMap::new();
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
            let mut names = HashSet::new();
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
        let mut names = HashSet::new();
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

/// `utilities psv-discover` (docs/archive/2026-11/LEDGER_O2.md:731 (PREREG_psv_semiglobal_engine_2026-10-12.md)): copy_assign's PSV column discovery on a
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
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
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
                        introns: c.exons.windows(2).map(|w| (w[0].1, w[1].0)).collect(),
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
        assert_eq!(super::gtf_attr(a, "reads"), Some("3"));
        assert_eq!(super::gtf_attr(a, "transcript_id"), Some("t1"));
        assert_eq!(super::gtf_attr(r#"matched_reads "7""#, "reads"), None);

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
    use noodles_sam::alignment::record::cigar::op::Kind;
    use rustle::guide::{chain, verdict, Chain, GuideSet, Verdict};
    use std::collections::{BTreeMap, HashMap};
    use std::io::{BufRead, Write};
    // guide: transcript -> (chrom, strand, exons), in file order
    let rd: Box<dyn BufRead> = if guide.ends_with(".gz") {
        Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(guide).with_context(|| format!("open {guide}"))?)))
    } else {
        Box::new(std::io::BufReader::new(std::fs::File::open(guide).with_context(|| format!("open {guide}"))?))
    };
    let mut gtx: Vec<(String, String, char, Vec<(i64, i64)>)> = Vec::new();
    let mut at: HashMap<String, usize> = HashMap::new();
    for line in rd.lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let Some(t) = gtf_attr(f[8], "transcript_id") else { continue };
        let i = *at.entry(t.to_string()).or_insert_with(|| {
            gtx.push((t.to_string(), f[0].to_string(), f[6].chars().next().unwrap_or('.'), Vec::new()));
            gtx.len() - 1
        });
        gtx[i].3.push((f[3].parse::<i64>()? - 1, f[4].parse::<i64>()?));
    }
    ensure!(!gtx.is_empty(), "guide: {guide} has no exon line with a transcript_id (a GTF is needed; convert GFF3 with `utilities gff-to-gtf`)");
    let mut sets: HashMap<(String, char), GuideSet> = HashMap::new();
    let mut want: HashMap<String, HashMap<Chain, u32>> = HashMap::new(); // chrom -> guide chain -> full-chain primary alignments
    for (_, c, s, ex) in gtx.iter_mut() {
        ex.sort_unstable();
        let ch = chain(ex);
        if !ch.is_empty() {
            want.entry(c.clone()).or_default().insert(ch.clone(), 0);
            sets.entry((c.clone(), *s)).or_default().insert(ch);
        }
    }
    // de novo: lines grouped by transcript, in file order
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut order: Vec<&str> = Vec::new();
    let mut tx: HashMap<&str, (Vec<&str>, Vec<(i64, i64)>, u32, &str, char)> = HashMap::new();
    let mut head: Vec<&str> = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let t = if f.len() >= 9 { gtf_attr(f[8], "transcript_id") } else { None };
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
            e.2 = gtf_attr(f[8], "reads").and_then(|x| x.parse().ok()).unwrap_or(0);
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
    let mut paths: HashMap<String, Vec<(char, Chain, bool)>> = HashMap::new();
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
    type Counted = (HashMap<Chain, u32>, Vec<u32>, Vec<u32>, std::collections::HashSet<(i64, i64)>);
    let count = |c: &String, w: &HashMap<Chain, u32>| -> Result<Counted> {
        let mut w = w.clone();
        let pp: &[(char, Chain, bool)] = paths.get(c).map_or(&[], |v| v.as_slice());
        let mut uniq = vec![0u32; pp.len()]; // primary reads that fit this path and no other
        let mut fit = vec![0u32; pp.len()]; // primary reads that fit this path
        let mut seen = std::collections::HashSet::new(); // introns of the paths that a primary read has
        let mut by: HashMap<(i64, i64), Vec<(usize, usize)>> = HashMap::new();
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
            let mut p = st0;
            let mut ch: Chain = Vec::new();
            for op in r.cigar().iter() {
                let op = op?;
                match op.kind() {
                    Kind::Match | Kind::Deletion | Kind::SequenceMatch | Kind::SequenceMismatch => p += op.len() as i64,
                    Kind::Skip => {
                        ch.push((p, p + op.len() as i64));
                        p += op.len() as i64;
                    }
                    _ => {}
                }
            }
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
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let counted: Vec<(String, Result<Counted>)> = pool.install(|| {
        use rayon::prelude::*;
        want.par_iter().map(|(c, w)| (c.clone(), count(c, w))).collect()
    });
    let mut want: HashMap<String, HashMap<Chain, u32>> = HashMap::new();
    let mut fit1: HashMap<(&str, char, &Chain), u32> = HashMap::new(); // guide chain -> reads that fit it alone
    let mut fitj: HashMap<(&str, char, &Chain), u32> = HashMap::new(); // guide chain that passes the junction gate -> reads that fit it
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
    let mut best: HashMap<(&str, char, Chain), u32> = HashMap::new();
    for e in tx.values() {
        let k = (e.3, e.4, chain(&e.1));
        let b = best.entry(k).or_insert(0);
        *b = (*b).max(e.2);
    }
    let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("create {out}"))?);
    for l in &head {
        writeln!(w, "{l}")?;
    }
    let mut tally: BTreeMap<String, u64> = BTreeMap::new();
    for t in &order {
        let e = &tx[t];
        let ch = chain(&e.1);
        let v = verdict(sets.get(&(e.3.to_string(), e.4)), &ch, best[&(e.3, e.4, ch.clone())]);
        *tally.entry(format!("{v:?}")).or_default() += 1;
        if v == Verdict::Keep {
            for l in &e.0 {
                writeln!(w, "{l}")?;
            }
        }
    }
    let (mut added, mut added_partial, mut added_junctions) = (0u64, 0u64, 0u64);
    let mut done: std::collections::HashSet<(&str, char, Chain)> = std::collections::HashSet::new();
    for (t, c, s, ex) in &gtx {
        let ch = chain(ex);
        let full = want.get(c).and_then(|m| m.get(&ch)).copied().unwrap_or(0);
        let key = (c.as_str(), *s, &ch);
        let (n, how) = match (full, fit1.get(&key), fitj.get(&key)) {
            (1.., _, _) => (full, "rescued"),
            (_, Some(&n), _) => (n, "partial"),
            (_, _, Some(&n)) => (n, "junctions"),
            _ => continue,
        };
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
    eprintln!("[guide] de novo models {}: {tally:?}; guide transcripts added {added} (full-chain primary alignments, chain not assembled{note})", order.len());
    Ok(())
}

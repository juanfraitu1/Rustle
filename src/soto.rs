//! Rust version of the Soto 2025 replication (Cell 188:5363) in bench/soto/soto_replication.py, the reconciled recipe:
//! SD98 regions -> SD98 genes (+ the curation rule) -> exon map-back edges -> per-pair famCN MAD families -> score.
//!
//!   soto genesets --out-full g2334.tsv --out-eligible g1793.tsv              (from Soto's Table S1C)
//!   soto regions  --sedef SEDEF.bed [--identity-col 21] > sd98.bed            (SEDEF rows >= 0.98, both sides, merged)
//!   soto curate   --annot cat_v4.bed --sd98-bed sd98.bed --out-eligible E --out-full F [--full-source s1c|sd98]
//!   soto edges    --annot cat_v4.bed --sd98-bed sd98.bed --genome v1.fa --out-shared edges.tsv [--work DIR]
//!   soto famcn    --annot cat_v4.bed --sd98-bed sd98.bed --wssd-dir wssd --interval sd98 --samples all --out famcn.tsv
//!   soto cluster  --shared edges.tsv --geneset E --full-geneset F (--famcn T [--famcn-col C] | --no-cn-gate) --out fam.tsv
//!   soto score    --predicted fam.tsv [--truth S1C] [--split S --half heldout] [--drop-family ID]
//!
//! Same rules and output text as the Python subcommands of the same names (`edges` = `edges --exon-mapback`,
//! `cluster` = `cluster --pair-mad`, `famcn` = `famcn --interval`, `score` = `score --only pairs`); TSVs are written
//! with LF line ends where Python's csv module writes CRLF. `--annot` takes the CAT v4 BED (gene id column 19) or a GTF
//! (name ending .gtf / .gtf.gz), so the recipe runs on any annotated genome.
//!   soto famcn-intervals --intervals v2.tsv --wssd-dir wssd --out cn.tsv   (= famcn --intervals, the S1E v2.0 -> v1.0 liftover)
//!   soto ladder --shared edges.tsv --geneset E --full-geneset F [--famcn-ours T] [--split S] [--drop-family ID_356]
//!   soto nesting --shared edges.tsv --geneset E --full-geneset F [--famcn-ours T]   (Soto families inside our clusters)
//!   soto dennislab --shared edges.tsv --geneset E --famcn S1C --out dl.tsv          (the notebook algorithm, parked arm)
//!   soto score --only all|pairs|bipartite                                            (bipartite = Hungarian matching)
//! `score` prints the pairs block by default (the driver's score.txt); `--only all` = Python's default. The bipartite
//! matching is scipy's linear_sum_assignment (shortest augmenting path, Crouse 2016) step for step, so ties pick the
//! same partners. Not ported (Python only): the SEDEF-CIGAR edges path, the component split `cluster` without
//! --pair-mad, streaming the WSSD tracks from UCSC (famcn-intervals needs a local --wssd-dir), `curate --out-features`.

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::genome::IndexedFasta;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead, BufWriter, Read, Write};

const S1C: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/bench/soto/soto_famCN_S1C.tsv");
const S1E: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/bench/soto/soto_parCN_S1E.tsv");
const GAP_GUARD: i64 = 50_000; // v2 bp around a regime switch treated as unmappable
const ELIGIBLE: [&str; 4] =
    ["protein_coding", "unprocessed_pseudogene", "transcribed_unprocessed_pseudogene", "translated_unprocessed_pseudogene"];
const MM2_EXON_ARGS: [&str; 8] = ["-c", "--end-bonus", "5", "--eqx", "-N", "50", "-p", "0.5"]; // Soto's A_SD98_regions.md
const WSSD_OUTLIER: &str = "LP6005442-DNA_A08"; // removed in Soto's code: "outlier copy numbers"

#[derive(Parser)]
#[command(about = "Soto 2025 SD98 gene families: Rust version of bench/soto/soto_replication.py (reconciled recipe)")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// S1C -> the 2,334-gene universe (--out-full) and the 1,793 family-eligible genes (--out-eligible)
    Genesets {
        #[arg(long, default_value = S1C)]
        truth: String,
        #[arg(long)]
        out_full: Option<String>,
        #[arg(long)]
        out_eligible: Option<String>,
    },
    /// SD98 regions from a native SEDEF table: rows with identity >= --min-identity, both sides, merged (BED to stdout)
    Regions {
        #[arg(long)]
        sedef: String,
        #[arg(long, default_value_t = 0.98)]
        min_identity: f64,
        /// 1-based identity column (24 on the UCSC sedefSegDups track); default: SEDEF's fracMatch, column 21 in the
        /// published layout, 22 in upstream SEDEF's own (an align_length column 14), told from the first row
        #[arg(long)]
        identity_col: Option<usize>,
    },
    /// SD98 gene set (>= 1 exon fully inside a region) + the explicit curation rule -> eligible + full genesets
    Curate {
        #[command(flatten)]
        g: GenomeArgs,
        #[arg(long, default_value = S1C)]
        truth: String,
        /// none | redundant | contained | contained_or_flag | contained_outranked | contained_or_flag_outranked
        #[arg(long, default_value = "contained_outranked")]
        rule: String,
        #[arg(long, default_value_t = 0.3)]
        contain: f64,
        /// s1c: S1C's genes UNION the curated eligible set; sd98: every SD98 gene of any biotype minus the dropped
        #[arg(long, default_value = "s1c")]
        full_source: String,
        #[arg(long)]
        out_eligible: Option<String>,
        #[arg(long)]
        out_full: Option<String>,
        #[arg(long)]
        out_dropped: Option<String>,
    },
    /// Soto's exon map-back: SD98 exons -> minimap2 to the genome -> same-strand >= --min-cov covers -> gene pairs
    Edges {
        #[command(flatten)]
        g: GenomeArgs,
        /// samtools-indexed FASTA (the .fai is required)
        #[arg(long)]
        genome: String,
        #[arg(long)]
        mm2_index: Option<String>,
        #[arg(long, default_value = "minimap2")]
        minimap2: String,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        #[arg(long, default_value_t = 0.99)]
        min_cov: f64,
        /// keep only pairs with both genes in this geneset
        #[arg(long)]
        geneset: Option<String>,
        /// directory for the exon BED / FASTA / PAF (default: OUT_SHARED without extension + _work)
        #[arg(long)]
        work: Option<String>,
        #[arg(long)]
        out_shared: String,
    },
    /// Soto's per-pair rule: keep pairs with famCN MAD < --mad, grow families through eligible genes (cover, collapsed)
    Cluster {
        #[arg(long)]
        shared: String,
        #[arg(long)]
        geneset: String,
        #[arg(long)]
        full_geneset: Option<String>,
        #[arg(long, required_unless_present = "no_cn_gate")]
        famcn: Option<String>,
        #[arg(long)]
        famcn_col: Option<String>,
        #[arg(long)]
        no_cn_gate: bool,
        #[arg(long, default_value_t = 1.0)]
        mad: f64,
        #[arg(long)]
        out: String,
        #[arg(long)]
        out_cover: Option<String>,
    },
    /// WSSD read-depth famCN per autosomal SD98 gene over all SGDP tracks (reads the bigBeds with bigBedToBed)
    Famcn {
        #[command(flatten)]
        g: GenomeArgs,
        #[arg(long)]
        wssd_dir: String,
        /// exons = the gene's CAT exons merged; sd98 = Soto's gene body ∩ SD98, one row per piece
        #[arg(long, default_value = "sd98")]
        interval: String,
        /// all = every SGDP track minus --outlier; N = the first N sorted tracks
        #[arg(long, default_value = "all")]
        samples: String,
        #[arg(long, default_value = WSSD_OUTLIER)]
        outlier: String,
        #[arg(long)]
        geneset: Option<String>,
        /// per-sample values of both interval sets, read when present, written otherwise
        #[arg(long)]
        matrix: Option<String>,
        #[arg(long, default_value = "bigBedToBed")]
        bigbedtobed: String,
        #[arg(long, default_value_t = 4)]
        jobs: usize,
        #[arg(long)]
        out: String,
    },
    /// WSSD famCN at arbitrary CHM13 v2.0 intervals, lifted to v1.0 with the piecewise map fitted on S1E's dual coordinates
    FamcnIntervals {
        /// TSV with chrom / start / end (v2.0) and any id columns
        #[arg(long)]
        intervals: String,
        #[arg(long)]
        wssd_dir: String,
        /// N = the first N sorted *_wssd.bb tracks; all = every track
        #[arg(long, default_value = "8")]
        samples: String,
        #[arg(long, default_value = S1E)]
        s1e: String,
        /// extra (chrom, v2_pos, offset) anchors, e.g. bench/soto/acro_extra_anchors.tsv
        #[arg(long)]
        extra_anchors: Option<String>,
        #[arg(long, default_value = "family_id")]
        id_col: String,
        #[arg(long, default_value = "bigBedToBed")]
        bigbedtobed: String,
        #[arg(long, default_value_t = 8)]
        jobs: usize,
        #[arg(long)]
        out: String,
    },
    /// the copy-number ladder: sequence only -> our famCN tables -> S1C famCN, on the same edges and per-pair rule
    Ladder {
        #[arg(long)]
        shared: String,
        #[arg(long)]
        geneset: String,
        #[arg(long)]
        full_geneset: Option<String>,
        /// table with columns famCN (merged exons) and famCN_sotoiv (Soto's interval), 268 samples
        #[arg(long)]
        famcn_ours: Option<String>,
        /// the 10-sample table (column famCN)
        #[arg(long)]
        famcn_ours10: Option<String>,
        /// an extra rung LABEL=TABLE[:COLUMN] (repeatable)
        #[arg(long)]
        arm: Vec<String>,
        #[arg(long, default_value = S1C)]
        truth: String,
        #[arg(long)]
        split: Option<String>,
        #[arg(long)]
        drop_family: Vec<String>,
        #[arg(long, default_value_t = 1.0)]
        mad: f64,
    },
    /// fixed-universe ARI, exact families and pair precision / recall / F1 against S1C
    Score {
        #[arg(long)]
        predicted: String,
        #[arg(long, default_value = S1C)]
        truth: String,
        #[arg(long)]
        eligible_only_universe: Option<String>,
        #[arg(long, requires = "half")]
        split: Option<String>,
        #[arg(long, requires = "split")]
        half: Option<String>,
        #[arg(long)]
        drop_family: Vec<String>,
        /// pairs (default: ARI, exact, pair P/R/F1), bipartite (Hungarian 1:1 family matching) or all (both)
        #[arg(long, default_value = "pairs", value_parser = ["all", "pairs", "bipartite"])]
        only: String,
        /// bipartite: this many largest undetected true families
        #[arg(long, default_value_t = 5)]
        show_worst: usize,
    },
    /// Soto families inside our clusters / our clusters as unions of Soto families, per copy-number rung
    Nesting {
        #[arg(long)]
        shared: String,
        #[arg(long)]
        geneset: String,
        #[arg(long)]
        full_geneset: Option<String>,
        /// table with column famCN_sotoiv (268 samples)
        #[arg(long)]
        famcn_ours: Option<String>,
        #[arg(long, default_value = S1C)]
        truth: String,
        #[arg(long, default_value = "1,2,4,8,16")]
        mad_grid: String,
    },
    /// the Dennis-lab notebook algorithm (MAD gate on raw shared-exon components, coding bridges); parked arm
    Dennislab {
        #[arg(long)]
        shared: String,
        #[arg(long)]
        geneset: String,
        #[arg(long)]
        famcn: String,
        #[arg(long, default_value_t = 1.0)]
        mad: f64,
        #[arg(long, default_value = "median", value_parser = ["mean", "median"])]
        mad_statistic: String,
        #[arg(long)]
        out: String,
    },
}

#[derive(clap::Args)]
struct GenomeArgs {
    /// CAT v4 BED (37 columns, gene id in column 19) or a GTF (.gtf / .gtf.gz)
    #[arg(long)]
    annot: String,
    /// merged SD98 regions BED (or give --sedef)
    #[arg(long, required_unless_present = "sedef")]
    sd98_bed: Option<String>,
    /// native SEDEF table instead of --sd98-bed (rows >= --min-identity at --identity-col, both sides, merged)
    #[arg(long)]
    sedef: Option<String>,
    #[arg(long, default_value_t = 0.98)]
    min_identity: f64,
    /// default: SEDEF's fracMatch, column 21 or 22 told from the first row (see `regions`)
    #[arg(long)]
    identity_col: Option<usize>,
    /// the X chromosome: kept out of the gene set (a curation partner only), its exons never map back
    #[arg(long, default_value = "chrX")]
    x_chrom: String,
    /// chromosomes that never count (comma-separated)
    #[arg(long, default_value = "chrY,chrM")]
    skip_chroms: String,
}

type Iv = (i64, i64);

// ------------------------------------------------------------------------------------------------- files

use rustle::open_text;

/// A header TSV as (column index, rows); CR stripped, short rows padded (csv.DictReader gives None, here "").
struct Tsv {
    col: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}
impl Tsv {
    fn read(path: &str) -> Result<Tsv> {
        let mut lines = open_text(path)?.lines();
        let head = lines.next().with_context(|| format!("{path} is empty"))??;
        let col = head.trim_end_matches('\r').split('\t').enumerate().map(|(i, c)| (c.to_string(), i)).collect();
        let mut rows = Vec::new();
        for l in lines {
            let l = l?;
            let l = l.trim_end_matches('\r');
            if !l.is_empty() {
                rows.push(l.split('\t').map(str::to_string).collect());
            }
        }
        Ok(Tsv { col, rows })
    }
    fn get<'a>(&self, row: &'a [String], c: &str) -> Option<&'a str> {
        self.col.get(c).map(|&i| row.get(i).map(String::as_str).unwrap_or(""))
    }
    fn need(&self, c: &str) -> Result<()> {
        if !self.col.contains_key(c) {
            bail!("column {c:?} missing");
        }
        Ok(())
    }
}

use rustle::create as writer;

/// Python's float(): surrounding whitespace allowed, nan / inf accepted.
fn pyfloat(s: &str) -> Option<f64> {
    s.trim().parse().ok()
}

/// Python's f"{x:.{p}f}" (nan / inf spelled as Python does).
fn fmt(x: f64, p: usize) -> String {
    if x.is_nan() {
        "nan".into()
    } else if x.is_infinite() {
        if x > 0.0 { "inf".into() } else { "-inf".into() }
    } else {
        format!("{x:.p$}")
    }
}

/// gene_id -> biotype of a geneset TSV (`gene_id`, optional `biotype`).
fn load_geneset(path: &str) -> Result<BTreeMap<String, String>> {
    let t = Tsv::read(path)?;
    t.need("gene_id")?;
    Ok(t.rows.iter().map(|r| (t.get(r, "gene_id").unwrap().to_string(), t.get(r, "biotype").unwrap_or("").to_string())).collect())
}

fn write_geneset(path: &str, rows: &[(String, String)]) -> Result<()> {
    let mut w = writer(path)?;
    writeln!(w, "gene_id\tbiotype")?;
    for (g, b) in rows {
        writeln!(w, "{g}\t{b}")?;
    }
    Ok(w.flush()?)
}

/// gene -> famCN of S1C (`Gene ID` / `Median famCN`) or a `gene_id` + `famCN` / `famCN_median` table; `column` names one.
fn load_famcn(path: &str, column: Option<&str>) -> Result<HashMap<String, f64>> {
    let t = Tsv::read(path)?;
    fn truthy(v: Option<&str>) -> Option<&str> {
        v.filter(|s| !s.is_empty())
    }
    let mut out = HashMap::new();
    for r in &t.rows {
        let gid = truthy(t.get(r, "gene_id")).or(t.get(r, "Gene ID")).unwrap_or("").to_string();
        let v = match column {
            Some(c) => t.get(r, c),
            None => truthy(t.get(r, "famCN")).or(truthy(t.get(r, "famCN_median"))).or(t.get(r, "Median famCN")),
        };
        if let Some(x) = v.and_then(pyfloat) {
            out.insert(gid, x);
        }
    }
    Ok(out)
}

/// S1C -> (full, eligible) as sorted (gene_id, biotype); eligible = `In Table S1 (SD98 gene set)` = Yes.
fn soto_genesets(truth: &str) -> Result<(Vec<(String, String)>, Vec<(String, String)>)> {
    let t = Tsv::read(truth)?;
    for c in ["Gene ID", "Biotype", "In Table S1 (SD98 gene set)"] {
        t.need(c)?;
    }
    let (mut bt, mut elig) = (BTreeMap::new(), HashSet::new());
    for r in &t.rows {
        let g = t.get(r, "Gene ID").unwrap();
        if g.is_empty() {
            continue;
        }
        bt.entry(g.to_string()).or_insert_with(|| t.get(r, "Biotype").unwrap().to_string());
        if t.get(r, "In Table S1 (SD98 gene set)") == Some("Yes") {
            elig.insert(g.to_string());
        }
    }
    let full: Vec<_> = bt.into_iter().collect();
    let el = full.iter().filter(|(g, _)| elig.contains(g)).cloned().collect();
    Ok((full, el))
}

// ------------------------------------------------------------------------------------------------- intervals

use rustle::merge_ivs as merge;

fn overlap_bp(u1: &[Iv], u2: &[Iv]) -> i64 {
    let (mut i, mut j, mut t) = (0, 0, 0);
    while i < u1.len() && j < u2.len() {
        let (a, b) = (u1[i].0.max(u2[j].0), u1[i].1.min(u2[j].1));
        if b > a {
            t += b - a;
        }
        if u1[i].1 < u2[j].1 { i += 1 } else { j += 1 }
    }
    t
}

/// [s, e) inside one merged region.
fn contained(regs: &[Iv], s: i64, e: i64) -> bool {
    let i = regs.partition_point(|r| r.0 <= s);
    i > 0 && regs[i - 1].0 <= s && e <= regs[i - 1].1
}

type Regions = HashMap<String, Vec<Iv>>;

fn load_regions_bed(path: &str) -> Result<Regions> {
    let mut per: HashMap<String, Vec<Iv>> = HashMap::new();
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.trim_end().split('\t').collect();
        if f.len() < 3 || l.starts_with('#') {
            continue;
        }
        per.entry(f[0].into()).or_default().push((f[1].parse()?, f[2].parse()?));
    }
    Ok(per.into_iter().map(|(c, v)| (c, merge(v))).collect())
}

/// SEDEF rows with identity >= min_identity (1-based column `col`): both sides, merged per chromosome. Without `col`,
/// fracMatch: column 21 when the first data row's field 21 is a fraction (published layout, CHM13 / gorilla tables),
/// else 22 (upstream SEDEF's own layout, tools/sedef/run_sedef.sh), as annot_utils sd-core and tools/sdcore.py decide.
fn sd98_regions_from_sedef(path: &str, min_identity: f64, col: Option<usize>) -> Result<Regions> {
    let mut per: HashMap<String, Vec<Iv>> = HashMap::new();
    let mut col = col;
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.trim_end_matches(['\r', '\n']).split('\t').collect();
        if l.starts_with('#') || (f.len() < 22 && col.is_none()) {
            continue;
        }
        let col = *col.get_or_insert_with(|| {
            let c = if f[20].contains('.') { 21 } else { 22 };
            eprintln!("[regions] identity = column {c} of {path}");
            c
        });
        if f.len() < col.max(6) {
            continue;
        }
        let Some(ident) = pyfloat(f[col - 1]) else { continue };
        if ident < min_identity {
            continue;
        }
        let (Ok(s1), Ok(e1), Ok(s2), Ok(e2)) = (f[1].parse(), f[2].parse(), f[4].parse(), f[5].parse()) else { continue };
        per.entry(f[0].into()).or_default().push((s1, e1));
        per.entry(f[3].into()).or_default().push((s2, e2));
    }
    Ok(per.into_iter().map(|(c, v)| (c, merge(v))).collect())
}

impl GenomeArgs {
    fn regions(&self) -> Result<Regions> {
        match (&self.sedef, &self.sd98_bed) {
            (Some(s), _) => sd98_regions_from_sedef(s, self.min_identity, self.identity_col),
            (None, Some(b)) => load_regions_bed(b),
            _ => bail!("give --sd98-bed or --sedef"),
        }
    }
    fn skip(&self) -> HashSet<String> {
        self.skip_chroms.split(',').filter(|s| !s.is_empty()).map(str::to_string).collect()
    }
}

// ------------------------------------------------------------------------------------------------- annotation

struct Tx {
    start: i64,
    end: i64,
    strand: String,
    exons: Vec<Iv>,
    cds: Vec<Iv>,
}

struct Gene {
    name: String,
    biotype: String,
    chrom: String,
    strand: String,
    start: i64,
    end: i64,
    tx: Vec<Tx>,
    exon_set: Vec<Iv>, // distinct exons (the `-f 1` test is per exon)
    exons: Vec<Iv>,    // merged exonic union
    cds: Vec<Iv>,
}

type Genes = IndexMap<String, Gene>;

fn add_tx(genes: &mut Genes, gid: &str, name: &str, biotype: &str, chrom: &str, tx: Tx) {
    let g = genes.entry(gid.to_string()).or_insert_with(|| Gene {
        name: name.into(),
        biotype: biotype.into(),
        chrom: chrom.into(),
        strand: tx.strand.clone(),
        start: tx.start,
        end: tx.end,
        tx: vec![],
        exon_set: vec![],
        exons: vec![],
        cds: vec![],
    });
    g.start = g.start.min(tx.start);
    g.end = g.end.max(tx.end);
    g.tx.push(tx);
}

fn finish(mut genes: Genes) -> Genes {
    for g in genes.values_mut() {
        let mut ex: Vec<Iv> = g.tx.iter().flat_map(|t| t.exons.iter().copied()).collect();
        ex.sort_unstable();
        ex.dedup();
        g.exons = merge(ex.clone());
        g.exon_set = ex;
        g.cds = merge(g.tx.iter().flat_map(|t| t.cds.iter().copied()).collect());
    }
    genes
}

/// CAT v4 BED (>= 21 columns: blocks in 11 / 12, name 13, gene id 19, biotype 20), GTF or GFF3 (by extension, .gz
/// allowed), genes in first-seen order.
fn load_genes(path: &str) -> Result<Genes> {
    let base = path.strip_suffix(".gz").unwrap_or(path);
    let gtf = base.ends_with(".gtf");
    let gff3 = base.ends_with(".gff3") || base.ends_with(".gff");
    let mut genes = Genes::new();
    if gff3 {
        return load_gff3(path);
    }
    if !gtf {
        for l in open_text(path)?.lines() {
            let l = l?;
            let f: Vec<&str> = l.trim_end_matches(['\r', '\n']).split('\t').collect();
            if f.len() < 21 {
                continue;
            }
            let (s, ts, te): (i64, i64, i64) = (f[1].parse()?, f[6].parse()?, f[7].parse()?);
            let ints = |x: &str| -> Result<Vec<i64>> { Ok(x.trim_end_matches(',').split(',').filter(|v| !v.is_empty()).map(str::parse).collect::<Result<_, _>>()?) };
            let exons: Vec<Iv> = ints(f[10])?.iter().zip(ints(f[11])?).map(|(sz, so)| (s + so, s + so + sz)).collect();
            let cds = exons.iter().filter(|(a, b)| te > ts && (*b).min(te) > (*a).max(ts)).map(|(a, b)| ((*a).max(ts), (*b).min(te))).collect();
            let tx = Tx { start: s, end: f[2].parse()?, strand: f[5].into(), exons, cds };
            add_tx(&mut genes, f[18], f[12], f[19], f[0], tx);
        }
        return Ok(finish(genes));
    }
    // GTF: exon / CDS lines grouped by transcript_id, in first-seen order
    let mut txs: IndexMap<String, (String, String, String, String, Tx)> = IndexMap::new();
    let mut gene_line: HashMap<String, (Option<String>, Option<String>)> = HashMap::new(); // gene_id -> (name, biotype) of its gene line
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') || f.len() < 9 || (f[2] != "exon" && f[2] != "CDS" && f[2] != "gene") {
            continue;
        }
        let attr = |k: &str| -> Option<String> {
            f[8].split(';').map(str::trim).find_map(|a| a.strip_prefix(k).and_then(|v| v.strip_prefix(' ')).map(|v| v.trim_matches('"').to_string()))
        };
        if f[2] == "gene" {
            // Liftoff / CAT GTFs carry name and biotype on the gene line only
            if let Some(g) = attr("gene_id") {
                gene_line.insert(g, (attr("gene_name").or_else(|| attr("gene")), attr("gene_type").or_else(|| attr("gene_biotype"))));
            }
            continue;
        }
        let (Some(gid), Some(tid)) = (attr("gene_id"), attr("transcript_id")) else { continue };
        let (s, e): (i64, i64) = (f[3].parse::<i64>()? - 1, f[4].parse()?);
        let t = txs.entry(tid).or_insert_with(|| {
            let name = attr("gene_name").or_else(|| attr("gene")).unwrap_or_else(|| gid.clone());
            let bt = attr("gene_type").or_else(|| attr("gene_biotype")).or_else(|| attr("transcript_type")).or_else(|| attr("transcript_biotype")).unwrap_or_default();
            (gid.clone(), name, bt, f[0].to_string(), Tx { start: s, end: e, strand: f[6].into(), exons: vec![], cds: vec![] })
        });
        if f[2] == "exon" {
            t.4.start = t.4.start.min(s);
            t.4.end = t.4.end.max(e);
            t.4.exons.push((s, e));
        } else {
            t.4.cds.push((s, e));
        }
    }
    for (_, (gid, mut name, mut bt, chrom, mut tx)) in txs {
        if tx.exons.is_empty() {
            continue;
        }
        if let Some((n, b)) = gene_line.get(&gid) {
            if name == gid {
                name = n.clone().unwrap_or(name);
            }
            if bt.is_empty() {
                bt = b.clone().unwrap_or(bt);
            }
        }
        tx.exons.sort_unstable();
        add_tx(&mut genes, &gid, &name, &bt, &chrom, tx);
    }
    Ok(finish(genes))
}

/// GFF3: exon / CDS lines -> their Parent transcripts -> the transcripts' Parent genes (gene lines give Name and
/// gene_biotype / gene_type / biotype); a transcript without a gene line is its own gene.
fn load_gff3(path: &str) -> Result<Genes> {
    let (mut gene_info, mut tx_gene): (HashMap<String, (String, String)>, HashMap<String, String>) = Default::default();
    let mut parts: IndexMap<String, (String, String, Vec<Iv>, Vec<Iv>)> = IndexMap::new(); // tx -> chrom, strand, exons, cds
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') || f.len() < 9 {
            continue;
        }
        let attr = |k: &str| f[8].trim_end().split(';').find_map(|a| a.strip_prefix(k).and_then(|v| v.strip_prefix('='))).map(str::to_string);
        let (s, e): (i64, i64) = (f[3].parse::<i64>()? - 1, f[4].parse()?);
        match f[2] {
            "exon" | "CDS" => {
                for t in attr("Parent").unwrap_or_default().split(',').filter(|t| !t.is_empty()) {
                    let x = parts.entry(t.to_string()).or_insert_with(|| (f[0].to_string(), f[6].to_string(), vec![], vec![]));
                    if f[2] == "exon" { x.2.push((s, e)) } else { x.3.push((s, e)) }
                }
            }
            _ => {
                let Some(id) = attr("ID") else { continue };
                match attr("Parent") {
                    Some(p) => {
                        tx_gene.insert(id, p.split(',').next().unwrap().to_string());
                    }
                    None => {
                        let bt = attr("gene_biotype").or_else(|| attr("gene_type")).or_else(|| attr("biotype")).unwrap_or_default();
                        gene_info.insert(id.clone(), (attr("Name").or_else(|| attr("gene_name")).unwrap_or(id), bt));
                    }
                }
            }
        }
    }
    let mut genes = Genes::new();
    for (t, (chrom, strand, mut exons, cds)) in parts {
        if exons.is_empty() {
            continue; // CDS-only parents (no exon lines) are not transcripts here
        }
        exons.sort_unstable();
        let gid = tx_gene.get(&t).cloned().unwrap_or(t);
        let (name, bt) = gene_info.get(&gid).cloned().unwrap_or_else(|| (gid.clone(), String::new()));
        let tx = Tx { start: exons[0].0, end: exons.iter().map(|x| x.1).max().unwrap(), strand, exons, cds };
        add_tx(&mut genes, &gid, &name, &bt, &chrom, tx);
    }
    Ok(finish(genes))
}

/// Soto's step 2: genes with >= 1 exon fully inside an SD98 region; skip chromosomes never, X only when !autosomal.
fn sd98_gene_set(genes: &Genes, regions: &Regions, a: &GenomeArgs, autosomal: bool) -> IndexMap<String, usize> {
    let skip = a.skip();
    let mut out = IndexMap::new();
    for (gid, g) in genes {
        if skip.contains(&g.chrom) || (autosomal && g.chrom == a.x_chrom) {
            continue;
        }
        let Some(regs) = regions.get(&g.chrom) else { continue };
        let n = g.exon_set.iter().filter(|(s, e)| contained(regs, *s, *e)).count();
        if n > 0 {
            out.insert(gid.clone(), n);
        }
    }
    out
}

fn is_eligible_grep(bt: &str) -> bool {
    bt.contains("protein_coding") || bt.contains("unprocessed_pseudogene")
}

// ------------------------------------------------------------------------------------------------- curate

/// `prefix` then digits of length in `nd`, '.', one or more digits.
fn accession(rest: &str, nd: std::ops::RangeInclusive<usize>) -> bool {
    let d = rest.bytes().take_while(u8::is_ascii_digit).count();
    let tail = &rest[d..];
    nd.contains(&d) && tail.len() >= 2 && tail.starts_with('.') && tail[1..].bytes().all(|c| c.is_ascii_digit())
}

/// Python name_class: clone accessions, GENE1-GENE2 readthroughs, MSTRG / LOC / ENSG placeholders, else named.
fn name_class(name: &str) -> &'static str {
    for p in ["MSTRG", "LOC", "ENSG"] {
        if name.starts_with(p) {
            return p;
        }
    }
    let clone1 = ["AC", "AL", "AP", "AF", "BX", "CR", "CU", "FP", "Z"].iter().any(|p| name.strip_prefix(p).is_some_and(|r| accession(r, 5..=6)));
    let up = name.bytes().take_while(u8::is_ascii_uppercase).count();
    let clone2 = (1..=2).contains(&up) && accession(&name[up..], 6..=6);
    if clone1 || clone2 {
        return "clone";
    }
    // -(AS\d*|DT|IT\d*|OT\d*)$ anywhere after a '-'
    let suffix = name.match_indices('-').any(|(i, _)| {
        let r = &name[i + 1..];
        r == "DT" || ["AS", "IT", "OT"].iter().any(|p| r.strip_prefix(p).is_some_and(|d| d.bytes().all(|c| c.is_ascii_digit())))
    });
    if name.contains('-') && !suffix {
        let (a, b) = name.split_once('-').unwrap();
        let digits_or_letter = b.bytes().all(|c| c.is_ascii_digit()) || (b.len() == 1 && b.as_bytes()[0].is_ascii_uppercase());
        if a.len() >= 2 && b.len() >= 2 && !digits_or_letter {
            return "readthrough";
        }
    }
    "named"
}

struct Feat {
    flag_by: HashSet<String>,
    partners: Vec<(String, f64)>, // (partner, fraction of this gene's exonic bp inside it)
    rank: (i32, i32, usize, i64),
}

fn curation_features(genes: &Genes, elig: &[String]) -> HashMap<String, Feat> {
    let mut by_key: HashMap<(&str, &str), Vec<&str>> = HashMap::new();
    for gid in elig {
        let g = &genes[gid];
        by_key.entry((&g.chrom, &g.strand)).or_default().push(gid);
    }
    let rank = |g: &Gene| {
        let b = match g.biotype.as_str() {
            "transcribed_unprocessed_pseudogene" | "translated_unprocessed_pseudogene" => 1,
            "protein_coding" => 2,
            _ => 0,
        };
        let n = match name_class(&g.name) {
            "readthrough" => 1,
            "named" => 2,
            _ => 0,
        };
        (b, n, g.tx.len(), g.end - g.start)
    };
    elig.par_iter()
        .map(|gid| {
            let g = &genes[gid];
            let ex_len: i64 = g.exons.iter().map(|(a, b)| b - a).sum();
            let (mut partners, mut flag_by) = (vec![], HashSet::new());
            for h in &by_key[&(g.chrom.as_str(), g.strand.as_str())] {
                let gh = &genes[*h];
                if *h == gid || !(gh.start < g.end && gh.end > g.start) {
                    continue;
                }
                let ov = overlap_bp(&g.exons, &gh.exons);
                if ov > 0 {
                    partners.push((h.to_string(), ov as f64 / ex_len as f64));
                }
                let inside = |t: &Tx| gh.tx.iter().any(|u| (t.end.min(u.end) - t.start.max(u.start)) as f64 >= 0.9 * (t.end - t.start) as f64);
                if g.tx.iter().any(inside) {
                    flag_by.insert(h.to_string());
                }
            }
            (gid.clone(), Feat { flag_by, partners, rank: rank(g) })
        })
        .collect()
}

fn curation_drop(feats: &HashMap<String, Feat>, rule: &str, contain: f64) -> Result<HashSet<String>> {
    let rules = ["none", "redundant", "contained", "contained_or_flag", "contained_outranked", "contained_or_flag_outranked"];
    if !rules.contains(&rule) {
        bail!("--rule {rule}: one of {}", rules.join(", "));
    }
    let mut drop = HashSet::new();
    if rule == "none" {
        return Ok(drop);
    }
    for (gid, f) in feats {
        if rule == "redundant" {
            if !f.flag_by.is_empty() {
                drop.insert(gid.clone());
            }
            continue;
        }
        let or_flag = rule.contains("or_flag");
        let outranked = rule.ends_with("outranked");
        if f.partners.iter().any(|(h, fr)| (*fr >= contain || (or_flag && f.flag_by.contains(h))) && (!outranked || feats[h].rank > f.rank)) {
            drop.insert(gid.clone());
        }
    }
    Ok(drop)
}

#[allow(clippy::too_many_arguments)]
fn cmd_curate(a: &GenomeArgs, truth: &str, rule: &str, contain: f64, full_source: &str, out_el: Option<&str>, out_full: Option<&str>, out_dropped: Option<&str>) -> Result<()> {
    let genes = load_genes(&a.annot)?;
    let regions = a.regions()?;
    let skip = a.skip();
    let bp: i64 = regions.iter().filter(|(c, _)| !skip.contains(*c) && **c != a.x_chrom).flat_map(|(_, v)| v.iter().map(|(s, e)| e - s)).sum();
    eprintln!("[regions] {} merged SD98 regions, {bp} autosomal bp", regions.values().map(Vec::len).sum::<usize>());
    let sd_auto = sd98_gene_set(&genes, &regions, a, true);
    let sd_x = sd98_gene_set(&genes, &regions, a, false);
    let elig_x: Vec<String> = sd_x.keys().filter(|g| is_eligible_grep(&genes[*g].biotype)).cloned().collect();
    let elig_auto: BTreeSet<&String> = elig_x.iter().filter(|g| sd_auto.contains_key(*g)).collect();
    eprintln!("[genes] {} autosomal SD98 genes (all biotypes), {} family-eligible ({} more on {}, used only as curation partners)",
        sd_auto.len(), elig_auto.len(), elig_x.len() - elig_auto.len(), a.x_chrom);
    let feats = curation_features(&genes, &elig_x);
    let drop: HashSet<String> = curation_drop(&feats, rule, contain)?.into_iter().filter(|g| elig_auto.contains(g)).collect();
    let n_univ = elig_auto.iter().filter(|g| !feats[**g].partners.is_empty()).count();
    eprintln!("[curate] rule={rule} contain={contain}: {n_univ} eligible genes have a same-strand exon-sharing partner (curation universe); {} dropped -> {} eligible",
        drop.len(), elig_auto.len() - drop.len());
    let eligible: Vec<(String, String)> = elig_auto.iter().filter(|g| !drop.contains(**g)).map(|g| ((*g).clone(), genes[*g].biotype.clone())).collect();
    if let Some(p) = out_el {
        write_geneset(p, &eligible)?;
    }
    if let Some(p) = out_full {
        let full: BTreeMap<String, String> = match full_source {
            "s1c" => {
                let mut m: BTreeMap<_, _> = soto_genesets(truth)?.0.into_iter().collect();
                for (g, b) in &eligible {
                    m.entry(g.clone()).or_insert_with(|| b.clone());
                }
                m
            }
            "sd98" => sd_auto.keys().filter(|g| !drop.contains(*g)).map(|g| (g.clone(), genes[g].biotype.clone())).collect(),
            x => bail!("--full-source {x}: s1c or sd98"),
        };
        write_geneset(p, &full.into_iter().collect::<Vec<_>>())?;
        eprintln!("[full] genes ({full_source}) -> {p}");
    }
    if let Some(p) = out_dropped {
        let mut w = writer(p)?;
        writeln!(w, "gene_id\tgene_name\tbiotype\tname_class\tn_tx\tflag\texon_contain_frac\tbest_partner\tbest_partner_name")?;
        for g in drop.iter().collect::<BTreeSet<_>>() {
            let f = &feats[g];
            // Python max(): the first partner with the largest fraction
            let best = f.partners.iter().fold(None::<&(String, f64)>, |b, p| match b { Some(q) if q.1 >= p.1 => Some(q), _ => Some(p) });
            let frac = f.partners.iter().map(|p| p.1).fold(0.0, f64::max);
            let gg = &genes[g];
            writeln!(w, "{g}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}", gg.name, gg.biotype, name_class(&gg.name), gg.tx.len(), u8::from(!f.flag_by.is_empty()), frac,
                best.map_or("", |b| b.0.as_str()), best.map_or("", |b| genes[&b.0].name.as_str()))?;
        }
        w.flush()?;
    }
    eprintln!("[done] {} eligible genes{}", eligible.len(), out_el.map(|p| format!(" -> {p}")).unwrap_or_default());
    Ok(())
}

// ------------------------------------------------------------------------------------------------- edges

type Exon = (String, i64, i64, String, String); // chrom, start, end, strand, gene

use rustle::seq_utils::revcomp_keep_case as revcomp;

/// Every annotated exon fully inside one merged SD98 region (X and the skip chromosomes never), sorted, deduplicated.
fn sd98_exons(genes: &Genes, regions: &Regions, a: &GenomeArgs) -> Vec<Exon> {
    let skip = a.skip();
    let mut ex = BTreeSet::new();
    for (gid, g) in genes {
        if skip.contains(&g.chrom) || g.chrom == a.x_chrom {
            continue;
        }
        let Some(regs) = regions.get(&g.chrom) else { continue };
        for t in &g.tx {
            for &(s, e) in &t.exons {
                if contained(regs, s, e) {
                    ex.insert((g.chrom.clone(), s, e, t.strand.clone(), gid.clone()));
                }
            }
        }
    }
    ex.into_iter().collect()
}

/// `bedtools intersect -f MIN -s` of exons with the mappings (chrom, start, end, strand, query gene): a hit is a
/// same-strand mapping covering >= min of the exon; other-gene hits with an eligible member give a pair.
fn exon_mapback_pairs(exons: &[Exon], maps: &[(String, i64, i64, String, String)], biotype: &HashMap<String, String>, min: f64) -> (BTreeSet<(String, String)>, usize, usize, usize) {
    let mut by: HashMap<(&str, &str), Vec<(i64, i64, &str)>> = HashMap::new();
    for (c, s, e, st, g) in exons {
        by.entry((c, st)).or_default().push((*s, *e, g));
    }
    for v in by.values_mut() {
        v.sort_unstable();
    }
    let maxlen = exons.iter().map(|x| x.2 - x.1).max().unwrap_or(0);
    let num = (min * 100.0).round() as i64;
    let elig = |g: &str| biotype.get(g).is_some_and(|b| ELIGIBLE.contains(&b.as_str()));
    let (mut pairs, mut hits, mut same, mut nonelig) = (BTreeSet::new(), 0, 0, 0);
    for (c, ts, te, st, gq) in maps {
        let Some(v) = by.get(&(c.as_str(), st.as_str())) else { continue };
        let lo = v.partition_point(|x| x.0 < ts - maxlen);
        let hi = v.partition_point(|x| x.0 < *te);
        for &(s, e, ga) in &v[lo..hi.max(lo)] {
            let ov = e.min(*te) - s.max(*ts);
            if ov <= 0 || 100 * ov < num * (e - s) {
                continue;
            }
            hits += 1;
            if ga == gq {
                same += 1;
            } else if !elig(ga) && !elig(gq) {
                nonelig += 1;
            } else {
                let (x, y) = if ga < gq.as_str() { (ga, gq.as_str()) } else { (gq.as_str(), ga) };
                pairs.insert((x.to_string(), y.to_string()));
            }
        }
    }
    (pairs, hits, same, nonelig)
}

#[allow(clippy::too_many_arguments)]
fn cmd_edges(a: &GenomeArgs, genome: &str, mm2_index: Option<&str>, minimap2: &str, threads: usize, min_cov: f64, geneset: Option<&str>, work: Option<&str>, out_shared: &str) -> Result<()> {
    let work = work.map(str::to_string).unwrap_or_else(|| format!("{}_work", out_shared.rsplit_once('.').map_or(out_shared, |x| x.0)));
    std::fs::create_dir_all(&work)?;
    let genes = load_genes(&a.annot)?;
    let regions = a.regions()?;
    let exons = sd98_exons(&genes, &regions, a);
    let biotype: HashMap<String, String> = genes.iter().map(|(g, x)| (g.clone(), x.biotype.clone())).collect();
    let (bed, fa, paf) = (format!("{work}/sd98_exons.bed"), format!("{work}/sd98_exons.fa"), format!("{work}/sd98_exons.paf"));
    eprintln!("[exons] {} SD98 exons of {} genes, {} bp -> {bed}, {fa}", exons.len(), exons.iter().map(|x| &x.4).collect::<HashSet<_>>().len(), exons.iter().map(|x| x.2 - x.1).sum::<i64>());
    let mut w = writer(&bed)?;
    for (c, s, e, st, g) in &exons {
        writeln!(w, "{c}\t{s}\t{e}\t{g}|{c}:{s}-{e}|{st}\t0\t{st}")?;
    }
    w.flush()?;
    let fasta = IndexedFasta::open(genome).with_context(|| format!("{genome} needs a .fai (samtools faidx)"))?;
    let mut w = writer(&fa)?;
    for strand in ["+", "-"] {
        for (c, s, e, st, g) in exons.iter().filter(|x| x.3 == strand) {
            let seq = fasta.fetch(c, *s, *e).with_context(|| format!("{c} is not in {genome}"))?;
            if seq.len() as i64 != e - s {
                bail!("sequence length mismatch at {c}:{s}-{e}: {}", seq.len());
            }
            let seq = if strand == "-" { revcomp(&seq) } else { seq };
            writeln!(w, ">{g}|{c}:{s}-{e}|{st}")?;
            w.write_all(&seq)?;
            writeln!(w)?;
        }
    }
    w.flush()?;
    let mut cmd = std::process::Command::new(minimap2);
    cmd.args(MM2_EXON_ARGS).args(["-t", &threads.to_string(), mm2_index.unwrap_or(genome), &fa]);
    eprintln!("[minimap2] {cmd:?}");
    let st = cmd.stdout(std::fs::File::create(&paf)?).stderr(std::fs::File::create(format!("{paf}.log"))?).status().with_context(|| format!("run {minimap2}"))?;
    if !st.success() {
        bail!("minimap2 failed ({st}); see {paf}.log");
    }
    let mut maps = vec![];
    for l in open_text(&paf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            bail!("short PAF line in {paf}");
        }
        maps.push((f[5].to_string(), f[7].parse()?, f[8].parse()?, f[4].to_string(), f[0].split('|').next().unwrap().to_string()));
    }
    let (mut pairs, hits, same, nonelig) = exon_mapback_pairs(&exons, &maps, &biotype, min_cov);
    eprintln!("[intersect] {} mappings; {hits} exon x mapping hits (-f {min_cov} -s); {same} same-gene; {nonelig} both non-eligible", maps.len());
    if let Some(p) = geneset {
        let keep = load_geneset(p)?;
        pairs.retain(|(x, y)| keep.contains_key(x) && keep.contains_key(y));
    }
    let mut w = writer(out_shared)?;
    writeln!(w, "gene_a\tgene_b")?;
    for (x, y) in &pairs {
        writeln!(w, "{x}\t{y}")?;
    }
    w.flush()?;
    eprintln!("[done] {} unique shared-exon edges over {} genes -> {out_shared}", pairs.len(), pairs.iter().flat_map(|(x, y)| [x, y]).collect::<HashSet<_>>().len());
    Ok(())
}

// ------------------------------------------------------------------------------------------------- cluster

/// Median absolute deviation about the median, unscaled (scipy's median_abs_deviation, Soto's notebook).
fn mad_median(vals: &[f64]) -> f64 {
    if vals.len() < 2 {
        return 0.0;
    }
    let med = |v: &mut Vec<f64>| {
        v.sort_by(f64::total_cmp);
        let n = v.len();
        if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
    };
    let m = med(&mut vals.to_vec());
    med(&mut vals.iter().map(|v| (v - m).abs()).collect())
}

/// Soto's released per-pair rule (B_SD98_families.ipynb cells 4-11, completed as a closure): returns the cover (sets of
/// size >= 2 sorted by smallest member), the kept pairs and, per non-eligible gene, its kept pairs per eligible gene.
#[allow(clippy::type_complexity)]
fn pair_families<'a>(edges: &'a [(String, String)], elig: &BTreeMap<String, String>, full: &HashSet<String>, famcn: &HashMap<String, f64>, gate: bool, thr: f64)
    -> (Vec<BTreeSet<&'a str>>, usize, BTreeMap<&'a str, BTreeMap<&'a str, usize>>) {
    let mut kept = 0;
    let mut adj: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    let mut leaf_of: BTreeMap<&str, BTreeMap<&str, usize>> = BTreeMap::new();
    for (a, b) in edges {
        if !full.contains(a) || !full.contains(b) || a == b {
            continue;
        }
        let (ea, eb) = (elig.contains_key(a), elig.contains_key(b));
        if !(ea || eb) {
            continue;
        }
        if gate {
            let vals: Vec<f64> = [a, b].iter().filter_map(|g| famcn.get(*g).copied()).collect();
            if vals.is_empty() || !(mad_median(&vals) < thr) {
                continue;
            }
        }
        kept += 1;
        if ea && eb {
            adj.entry(a).or_default().insert(b);
            adj.entry(b).or_default().insert(a);
        } else {
            let (e, x) = if ea { (a, b) } else { (b, a) };
            adj.entry(e).or_default();
            *leaf_of.entry(x).or_default().entry(e).or_default() += 1;
        }
    }
    let mut comp_of: HashMap<&str, usize> = HashMap::new();
    let mut fam: Vec<BTreeSet<&str>> = vec![];
    for g in adj.keys() {
        if comp_of.contains_key(g) {
            continue;
        }
        let (mut stack, mut comp) = (vec![*g], BTreeSet::new());
        comp_of.insert(g, fam.len());
        while let Some(x) = stack.pop() {
            comp.insert(x);
            for y in &adj[x] {
                if !comp_of.contains_key(y) {
                    comp_of.insert(y, fam.len());
                    stack.push(y);
                }
            }
        }
        fam.push(comp);
    }
    for (x, es) in &leaf_of {
        for e in es.keys() {
            fam[comp_of[e]].insert(x);
        }
    }
    let mut cover: Vec<_> = fam.into_iter().filter(|f| f.len() >= 2).collect();
    cover.sort_by(|p, q| p.first().cmp(&q.first()));
    (cover, kept, leaf_of)
}

/// Cover -> partition `P<i>` (i = rank of the smallest member); a non-eligible gene in >= 2 families goes to the one
/// it has the most kept pairs with, ties to the lowest index.
fn collapse_cover<'a>(cover: &[BTreeSet<&'a str>], leaf_of: &BTreeMap<&'a str, BTreeMap<&'a str, usize>>, elig: &BTreeMap<String, String>) -> HashMap<&'a str, usize> {
    let mut pred = HashMap::new();
    for (i, f) in cover.iter().enumerate() {
        for g in f {
            if elig.contains_key(*g) {
                pred.insert(*g, i);
            }
        }
    }
    for (x, es) in leaf_of {
        let mut cnt: BTreeMap<usize, usize> = BTreeMap::new();
        for (e, n) in es {
            if let Some(&i) = pred.get(e) {
                *cnt.entry(i).or_default() += n;
            }
        }
        if let Some(&best) = cnt.values().max() {
            let i = *cnt.iter().find(|(_, n)| **n == best).unwrap().0;
            pred.insert(x, i);
        }
    }
    pred
}

#[allow(clippy::too_many_arguments)]
fn cmd_cluster(shared: &str, geneset: &str, full_geneset: Option<&str>, famcn_path: Option<&str>, famcn_col: Option<&str>, no_gate: bool, thr: f64, out: &str, out_cover: Option<&str>) -> Result<()> {
    let genes = load_geneset(geneset)?;
    let mut biotype = genes.clone();
    let full: HashSet<String> = match full_geneset {
        Some(p) => {
            let f = load_geneset(p)?;
            biotype.extend(f.iter().map(|(g, b)| (g.clone(), b.clone())));
            f.into_keys().collect()
        }
        None => genes.keys().cloned().collect(),
    };
    let t = Tsv::read(shared)?;
    t.need("gene_a")?;
    t.need("gene_b")?;
    let edges: Vec<(String, String)> = t.rows.iter().map(|r| (t.get(r, "gene_a").unwrap().to_string(), t.get(r, "gene_b").unwrap().to_string())).collect();
    let mut famcn = HashMap::new();
    if !no_gate {
        let all = load_famcn(famcn_path.context("cluster needs --famcn (or --no-cn-gate)")?, famcn_col)?;
        let n_all = all.len();
        famcn = all.into_iter().filter(|(g, _)| genes.contains_key(g)).collect();
        eprintln!("[famcn] {} --geneset genes valued ({} values for other genes ignored, as in Soto's coding-only WSSD table)", famcn.len(), n_all - famcn.len());
    }
    let (cover, kept, leaf_of) = pair_families(&edges, &genes, &full, &famcn, !no_gate, thr);
    let pred = collapse_cover(&cover, &leaf_of, &genes);
    let mut n_in: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, f) in cover.iter().enumerate() {
        for g in f {
            n_in.entry(g).or_default().push(i);
        }
    }
    let mut size: HashMap<usize, usize> = HashMap::new();
    for i in pred.values() {
        *size.entry(*i).or_default() += 1;
    }
    let sorted: BTreeSet<&String> = full.iter().collect();
    let mut w = writer(out)?;
    writeln!(w, "gene_id\tbiotype\tfamily_id\tn_members\tfamCN\tstatus")?;
    for g in &sorted {
        let n = n_in.get(g.as_str()).map_or(0, Vec::len);
        let (fid, nm, status) = match pred.get(g.as_str()) {
            Some(i) => (format!("P{i}"), size[i], if genes.contains_key(*g) { "family" } else if n > 1 { "cover_collapsed" } else { "attached_noncoding_member" }),
            None => (String::new(), 1, "singleton"),
        };
        writeln!(w, "{g}\t{}\t{fid}\t{nm}\t{}\t{status}", biotype.get(*g).map_or("", String::as_str), famcn.get(*g).map_or(String::new(), |v| fmt(*v, 2)))?;
    }
    w.flush()?;
    if let Some(p) = out_cover {
        let mut w = writer(p)?;
        writeln!(w, "gene_id\tn_families\tfamily_ids")?;
        for g in &sorted {
            if let Some(v) = n_in.get(g.as_str()) {
                writeln!(w, "{g}\t{}\t{}", v.len(), v.iter().map(|i| format!("P{i}")).collect::<Vec<_>>().join(","))?;
            }
        }
        w.flush()?;
    }
    eprintln!("[pair-mad] {} edges, {kept} kept pairs, {} families (cover) over {} genes, {} genes in >= 2 families -> {out}",
        edges.len(), cover.len(), n_in.len(), n_in.values().filter(|v| v.len() > 1).count());
    Ok(())
}

// ------------------------------------------------------------------------------------------------- famcn

/// numpy's pairwise summation (DOUBLE_pairwise_sum, blocks of 128, 8 accumulators), so sums match `ndarray.sum()`.
fn np_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        a.iter().fold(0.0, |r, x| r + x)
    } else if n <= 128 {
        let mut r = [0.0; 8];
        r.copy_from_slice(&a[..8]);
        let mut i = 8;
        while i < n - n % 8 {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for x in &a[i..] {
            res += x;
        }
        res
    } else {
        let n2 = n / 2 - (n / 2) % 8;
        np_sum(&a[..n2]) + np_sum(&a[n2..])
    }
}

fn np_median(v: &mut [f64]) -> f64 {
    if v.is_empty() || v.iter().any(|x| x.is_nan()) {
        return f64::NAN; // numpy: a nan anywhere gives nan
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
}

/// One WSSD track: per interval (chrom, start, end, kind, idx) the length-weighted mean of the window CN (last BED
/// field); returns (exon values per gene, values per SD98 row, unparsable CN fields).
fn famcn_one(bb: &str, tool: &str, per: &HashMap<String, Vec<(i64, i64, u8, usize)>>, n_genes: usize, n_rows: usize) -> Result<(Vec<f64>, Vec<f64>, usize)> {
    let mut child = std::process::Command::new(tool).args([bb, "stdout"]).stdout(std::process::Stdio::piped()).spawn().with_context(|| format!("run {tool}"))?;
    let mut text = String::new();
    child.stdout.take().unwrap().read_to_string(&mut text)?;
    if !child.wait()?.success() {
        bail!("{tool} {bb} failed");
    }
    let mut win: HashMap<&str, Vec<(i64, i64, f64)>> = HashMap::new();
    let mut nbad = 0;
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 4 || !per.contains_key(f[0]) {
            continue;
        }
        match pyfloat(f[f.len() - 1]) {
            Some(cn) => win.entry(f[0]).or_default().push((f[1].parse()?, f[2].parse()?, cn)),
            None => nbad += 1,
        }
    }
    let (mut gs, mut gb, mut rs, mut rb) = (vec![0.0; n_genes], vec![0i64; n_genes], vec![0.0; n_rows], vec![0i64; n_rows]);
    for (c, ivs) in per {
        let Some(w) = win.get_mut(c.as_str()) else { continue };
        w.sort_by_key(|x| x.0); // stable, as numpy's argsort(kind="stable"); exact repeats dropped below
        w.dedup_by(|b, a| a.0 == b.0 && a.1 == b.1);
        let mut wmax = Vec::with_capacity(w.len());
        let mut m = i64::MIN;
        for x in w.iter() {
            m = m.max(x.1);
            wmax.push(m);
        }
        for &(s, e, kind, idx) in ivs {
            let i0 = wmax.partition_point(|x| *x <= s);
            let i1 = w.partition_point(|x| x.0 < e);
            let (mut terms, mut n) = (vec![], 0i64);
            for x in &w[i0..i1.max(i0)] {
                let ov = x.1.min(e) - x.0.max(s);
                if ov > 0 {
                    terms.push(x.2 * ov as f64);
                    n += ov;
                }
            }
            let t = np_sum(&terms);
            if n > 0 {
                if kind == 0 { gs[idx] += t; gb[idx] += n } else { rs[idx] += t; rb[idx] += n }
            }
        }
    }
    let div = |s: Vec<f64>, b: Vec<i64>| s.iter().zip(b).map(|(s, b)| if b > 0 { s / b as f64 } else { f64::NAN }).collect();
    Ok((div(gs, gb), div(rs, rb), nbad))
}

#[allow(clippy::too_many_arguments)]
fn cmd_famcn(a: &GenomeArgs, wssd_dir: &str, interval: &str, samples_arg: &str, outlier: &str, geneset: Option<&str>, matrix: Option<&str>, tool: &str, jobs: usize, out: &str) -> Result<()> {
    if interval != "exons" && interval != "sd98" {
        bail!("--interval {interval}: exons or sd98");
    }
    let genes = load_genes(&a.annot)?;
    let regions = a.regions()?;
    let sd = sd98_gene_set(&genes, &regions, a, true);
    let mut gene_ids: Vec<&String> = genes.keys().filter(|g| sd.contains_key(*g)).collect();
    if let Some(p) = geneset {
        let keep = load_geneset(p)?;
        gene_ids.retain(|g| keep.contains_key(*g));
    }
    // per gene: merged exons (kind 0); gene body ∩ merged SD98, one row per piece (kind 1)
    let mut per: HashMap<String, Vec<(i64, i64, u8, usize)>> = HashMap::new();
    let mut row_gene: Vec<usize> = vec![];
    for (gi, g) in gene_ids.iter().enumerate() {
        let gd = &genes[*g];
        for &(s, e) in &gd.exons {
            per.entry(gd.chrom.clone()).or_default().push((s, e, 0, gi));
        }
        let regs = &regions[&gd.chrom];
        let mut i = regs.partition_point(|r| r.0 <= gd.start).saturating_sub(1);
        while i < regs.len() && regs[i].0 < gd.end {
            let (s, e) = (regs[i].0.max(gd.start), regs[i].1.min(gd.end));
            if e > s {
                per.entry(gd.chrom.clone()).or_default().push((s, e, 1, row_gene.len()));
                row_gene.push(gi);
            }
            i += 1;
        }
    }
    let mut files: Vec<String> = std::fs::read_dir(wssd_dir)?.filter_map(|e| e.ok()?.file_name().into_string().ok())
        .filter(|f| f.ends_with("_wssd.bb") && (f.starts_with("LP") || f.starts_with("SS"))).collect();
    files.sort();
    if files.is_empty() {
        bail!("no SGDP (LP…/SS…) *_wssd.bb in {wssd_dir}");
    }
    let key = format!("#genes\t{}\t{}", gene_ids.iter().map(|g| g.as_str()).collect::<Vec<_>>().join(","), row_gene.len());
    // cached matrix: the key line, then per sample `sample<TAB>nbad<TAB>exon values<TAB>row values` (shortest round-trip floats)
    let mut mat: BTreeMap<String, (Vec<f64>, Vec<f64>)> = BTreeMap::new();
    if let Some(p) = matrix.filter(|p| std::path::Path::new(p).exists()) {
        let mut lines = open_text(p)?.lines();
        if lines.next().transpose()?.as_deref() != Some(key.as_str()) {
            bail!("{p} was made for other genes or SD98 rows: remove it to recompute");
        }
        for l in lines {
            let l = l?;
            let f: Vec<&str> = l.split('\t').collect();
            let v = |s: &str| s.split(',').filter(|x| !x.is_empty()).map(|x| x.parse::<f64>()).collect::<Result<Vec<_>, _>>();
            mat.insert(f[0].to_string(), (v(f[2])?, v(f[3])?));
        }
        eprintln!("[matrix] {p}: {} samples (cached)", mat.len());
    } else {
        eprintln!("[intervals] {} autosomal SD98 genes, {} gene-body ∩ SD98 rows; {} SGDP tracks, {jobs} workers", gene_ids.len(), row_gene.len(), files.len());
        let pool = rayon::ThreadPoolBuilder::new().num_threads(jobs).build()?;
        let res: Vec<(String, Vec<f64>, Vec<f64>, usize)> = pool.install(|| {
            files.par_iter().map(|f| famcn_one(&format!("{wssd_dir}/{f}"), tool, &per, gene_ids.len(), row_gene.len()).map(|(g, r, n)| (f.clone(), g, r, n))).collect::<Result<_>>()
        })?;
        eprintln!("[matrix] {} unparsable CN fields", res.iter().map(|x| x.3).sum::<usize>());
        if let Some(p) = matrix {
            let tmp = format!("{p}.tmp.{}", std::process::id());
            let mut w = writer(&tmp)?;
            writeln!(w, "{key}")?;
            let j = |v: &[f64]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
            for (s, g, r, n) in &res {
                writeln!(w, "{s}\t{n}\t{}\t{}", j(g), j(r))?;
            }
            w.flush()?;
            std::fs::rename(&tmp, p)?;
            eprintln!("[matrix] cached -> {p}");
        }
        mat = res.into_iter().map(|(s, g, r, _)| (s, (g, r))).collect();
    }
    let samples: Vec<&String> = mat.keys().collect();
    let keep: Vec<&String> = if samples_arg == "all" {
        samples.into_iter().filter(|s| outlier.is_empty() || **s != format!("{outlier}_wssd.bb")).collect()
    } else {
        samples.into_iter().take(samples_arg.parse().context("--samples: all or a number")?).collect()
    };
    let stat = |vals: Vec<f64>| {
        let mut v = vals;
        let m = np_median(&mut v);
        (m, np_median(&mut v.iter().map(|x| (x - m).abs()).collect::<Vec<_>>()))
    };
    let mut w = writer(out)?;
    if interval == "exons" {
        writeln!(w, "gene_id\tfamCN\tfamCN_mad\tn_samples")?;
        for (gi, g) in gene_ids.iter().enumerate() {
            let (m, d) = stat(keep.iter().map(|s| mat[*s].0[gi]).collect());
            writeln!(w, "{g}\t{}\t{}\t{}", fmt(m, 3), fmt(d, 3), keep.len())?;
        }
    } else {
        writeln!(w, "gene_id\tfamCN\tfamCN_mad\tn_samples\tn_rows")?;
        let mut byg: Vec<Vec<(f64, f64)>> = vec![vec![]; gene_ids.len()];
        for (ri, gi) in row_gene.iter().enumerate() {
            byg[*gi].push(stat(keep.iter().map(|s| mat[*s].1[ri]).collect()));
        }
        // statistics.median over the gene's rows (shortcut: a nan row sorts by total order here, Python's order is undefined)
        let smed = |mut v: Vec<f64>| {
            v.sort_by(f64::total_cmp);
            let n = v.len();
            if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
        };
        for (gi, g) in gene_ids.iter().enumerate() {
            let v = &byg[gi];
            if v.is_empty() {
                writeln!(w, "{g}\t\t\t{}\t0", keep.len())?;
            } else {
                let (m, d) = (smed(v.iter().map(|x| x.0).collect()), smed(v.iter().map(|x| x.1).collect()));
                writeln!(w, "{g}\t{}\t{}\t{}\t{}", fmt(m, 3), fmt(d, 3), keep.len(), v.len())?;
            }
        }
    }
    w.flush()?;
    eprintln!("[done] {} genes, {} samples ({interval}) -> {out}", gene_ids.len(), keep.len());
    Ok(())
}

/// `chrN:start-end` at the start of a field (Python `re.match(r"(chr[\w]+):(\d+)-(\d+)")`).
fn parse_region(s: &str) -> Option<(&str, i64)> {
    let rest = s.strip_prefix("chr")?;
    let n = rest.bytes().take_while(|c| c.is_ascii_alphanumeric() || *c == b'_').count();
    if n == 0 || rest.as_bytes().get(n) != Some(&b':') {
        return None;
    }
    let tail = &rest[n + 1..];
    let d = tail.bytes().take_while(u8::is_ascii_digit).count();
    let e = tail[d..].strip_prefix('-')?;
    if d == 0 || !e.starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    Some((&s[..3 + n], tail[..d].parse().ok()?))
}

type Liftover = (HashMap<String, Vec<(i64, i64)>>, HashMap<String, Vec<(i64, i64)>>);

/// Piecewise-constant v2.0 -> v1.0 map from S1E's dual SD98 coordinates (+ extra anchors): per chromosome the regimes
/// (v2_from, offset) and the uncertain spans between the last anchor of one regime and the first of the next.
fn build_liftover(s1e: &str, extra: Option<&str>) -> Result<Liftover> {
    let t = Tsv::read(s1e)?;
    let mut anchors: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    for r in &t.rows {
        let (Some((c1, p1)), Some((c2, p2))) = (t.get(r, "SD98_v1.0").and_then(parse_region), t.get(r, "SD98_v2.0").and_then(parse_region)) else { continue };
        if c1 == c2 {
            anchors.entry(c1.into()).or_default().push((p2, p1 - p2));
        }
    }
    if let Some(p) = extra {
        let e = Tsv::read(p)?;
        for r in &e.rows {
            let g = |c: &str| e.get(r, c).unwrap_or("").to_string();
            anchors.entry(g("chrom")).or_default().push((g("v2_pos").parse()?, g("offset").parse()?));
        }
    }
    let (mut table, mut spans) = (HashMap::new(), HashMap::new());
    for (c, mut pts) in anchors {
        pts.sort_unstable();
        let mut regimes: Vec<(i64, i64)> = vec![];
        for &(v2, off) in &pts {
            if regimes.last().map(|r| r.1) != Some(off) {
                regimes.push((v2, off));
            }
        }
        let bounds = (1..regimes.len()).map(|i| (pts.iter().filter(|p| p.1 == regimes[i - 1].1).map(|p| p.0).max().unwrap(), regimes[i].0)).collect();
        table.insert(c.clone(), regimes);
        spans.insert(c, bounds);
    }
    Ok((table, spans))
}

/// v2.0 interval -> v1.0, None near a regime switch or on a chromosome without anchors.
fn lift(lo: &Liftover, chrom: &str, start: i64, end: i64) -> Option<(i64, i64)> {
    let regimes = lo.0.get(chrom).filter(|r| !r.is_empty())?;
    if lo.1.get(chrom).into_iter().flatten().any(|&(a, b)| start < b + GAP_GUARD && end > a - GAP_GUARD) {
        return None;
    }
    let off = regimes.iter().filter(|r| start >= r.0).last().map_or(regimes[0].1, |r| r.1);
    Some((start + off, end + off))
}

/// Length-weighted mean CN of the WSSD windows over [start, end) (bigBedToBed column 10), None without a window.
fn cn_for_interval(bb: &str, tool: &str, chrom: &str, start: i64, end: i64) -> Option<f64> {
    let out = std::process::Command::new(tool).args([&format!("-chrom={chrom}"), &format!("-start={start}"), &format!("-end={end}"), bb, "/dev/stdout"]).output().ok()?;
    let (mut tot, mut n) = (0.0, 0.0);
    for l in String::from_utf8_lossy(&out.stdout).lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 10 {
            continue;
        }
        let (Ok(s), Ok(e), Ok(cn)) = (f[1].parse::<i64>(), f[2].parse::<i64>(), f[9].parse::<f64>()) else { continue };
        let w = e.min(end) - s.max(start);
        if w > 0 {
            tot += cn * w as f64;
            n += w as f64;
        }
    }
    (n > 0.0).then(|| tot / n)
}

#[allow(clippy::too_many_arguments)]
fn cmd_famcn_intervals(intervals: &str, wssd_dir: &str, samples: &str, s1e: &str, extra: Option<&str>, id_col: &str, tool: &str, jobs: usize, out: &str) -> Result<()> {
    let lo = build_liftover(s1e, extra)?;
    eprintln!("[liftover] fitted over {} chromosomes; {} regime switches guarded", lo.0.len(), lo.1.values().map(Vec::len).sum::<usize>());
    let mut bbs: Vec<String> = std::fs::read_dir(wssd_dir)?.filter_map(|e| e.ok()?.file_name().into_string().ok()).filter(|f| f.ends_with("_wssd.bb")).map(|f| format!("{wssd_dir}/{f}")).collect();
    bbs.sort();
    if bbs.is_empty() {
        bail!("no *_wssd.bb in {wssd_dir}");
    }
    if samples != "all" {
        bbs.truncate(samples.parse().context("--samples: all or a number")?);
    }
    eprintln!("[wssd] {} sample track(s)", bbs.len());
    let t = Tsv::read(intervals)?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(jobs).build()?;
    let mut w = writer(out)?;
    writeln!(w, "{id_col}\tchrom\tstart\tend\tv1_start\tv1_end\tfamCN_median\tfamCN_mad\tn_samples\tstatus")?;
    let (mut done, mut unmapped) = (0, 0);
    let smed = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        let n = v.len();
        if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
    };
    for r in &t.rows {
        let chrom = t.get(r, "chrom").unwrap_or("");
        if chrom.is_empty() {
            continue;
        }
        let (s, e): (i64, i64) = (t.get(r, "start").unwrap_or("").parse()?, t.get(r, "end").unwrap_or("").parse()?);
        let id = t.get(r, id_col).unwrap_or("");
        let Some((v1s, v1e)) = lift(&lo, chrom, s, e) else {
            writeln!(w, "{id}\t{chrom}\t{s}\t{e}\t\t\t\t\t0\tUNMAPPED_v1")?;
            unmapped += 1;
            continue;
        };
        let vals: Vec<f64> = pool.install(|| bbs.par_iter().map(|bb| cn_for_interval(bb, tool, chrom, v1s, v1e)).collect::<Vec<_>>()).into_iter().flatten().collect();
        if vals.is_empty() {
            writeln!(w, "{id}\t{chrom}\t{s}\t{e}\t{v1s}\t{v1e}\t\t\t0\tNO_CN")?;
            continue;
        }
        let med = smed(vals.clone());
        let mad = smed(vals.iter().map(|v| (v - med).abs()).collect());
        writeln!(w, "{id}\t{chrom}\t{s}\t{e}\t{v1s}\t{v1e}\t{}\t{}\t{}\tOK", fmt(med, 3), fmt(mad, 3), vals.len())?;
        done += 1;
    }
    w.flush()?;
    eprintln!("[done] {done} with CN, {unmapped} unmappable -> {out}");
    Ok(())
}

// ------------------------------------------------------------------------------------------------- score

/// Adjusted Rand index (Hubert & Arabie), the stdlib formula of the Python module.
fn ari(t: &[String], p: &[String]) -> f64 {
    let c2 = |k: usize| (k * k.saturating_sub(1) / 2) as f64;
    let (mut cont, mut a, mut b): (HashMap<(&str, &str), usize>, HashMap<&str, usize>, HashMap<&str, usize>) = Default::default();
    for (x, y) in t.iter().zip(p) {
        *cont.entry((x, y)).or_default() += 1;
        *a.entry(x).or_default() += 1;
        *b.entry(y).or_default() += 1;
    }
    let n = t.len();
    let (sij, sa, sb): (f64, f64, f64) = (cont.values().map(|v| c2(*v)).sum(), a.values().map(|v| c2(*v)).sum(), b.values().map(|v| c2(*v)).sum());
    if n < 2 || (sa == sb && sb == sij && sij == c2(n)) || (sa == 0.0 && sb == 0.0) {
        return 1.0;
    }
    let exp = sa * sb / c2(n);
    (sij - exp) / ((sa + sb) / 2.0 - exp)
}

/// S1C -> (gene -> its one Family ID, for genes with exactly one; the genes with several).
fn load_truth(truth: &str) -> Result<(BTreeMap<String, String>, BTreeSet<String>)> {
    let t = Tsv::read(truth)?;
    t.need("Gene ID")?;
    t.need("Family ID")?;
    let mut fams: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for r in &t.rows {
        let f = t.get(r, "Family ID").unwrap();
        if !f.is_empty() {
            fams.entry(t.get(r, "Gene ID").unwrap().to_string()).or_default().insert(f.to_string());
        }
    }
    let amb = fams.iter().filter(|(_, f)| f.len() > 1).map(|(g, _)| g.clone()).collect();
    Ok((fams.into_iter().filter(|(_, f)| f.len() == 1).map(|(g, f)| (g, f.into_iter().next().unwrap())).collect(), amb))
}

struct Stats {
    n: usize,
    ari: f64,
    exact: usize,
    n_truth: usize,
    n_pred: usize,
    prec: f64,
    rec: f64,
    f1: f64,
}

/// The Python score(): fixed universe, unplaced genes as singletons, ARI / exact families / pair P-R-F1.
fn score_stats(clean: &BTreeMap<String, String>, pred: &HashMap<String, String>, universe: &BTreeSet<&String>) -> Stats {
    let (mut tl, mut pl) = (vec![], vec![]);
    for (i, g) in universe.iter().enumerate() {
        let x = &clean[*g];
        tl.push(if !x.is_empty() && !x.starts_with("Unassigned") { x.clone() } else { format!("__s{i}") });
        pl.push(pred.get(*g).cloned().unwrap_or_else(|| format!("__o{i}")));
    }
    fn group<'a>(universe: &BTreeSet<&'a String>, labels: &'a [String], skip: &str) -> BTreeMap<&'a str, BTreeSet<&'a str>> {
        let mut m: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
        for (g, l) in universe.iter().zip(labels) {
            if !l.starts_with(skip) {
                m.entry(l.as_str()).or_default().insert(g.as_str());
            }
        }
        m
    }
    let (tf, pf) = (group(universe, &tl, "__s"), group(universe, &pl, "__o"));
    let psets: HashSet<&BTreeSet<&str>> = pf.values().collect();
    let exact = tf.values().filter(|v| psets.contains(v)).count();
    let pairs = |m: &BTreeMap<&str, BTreeSet<&str>>| m.values().map(|v| v.len() * (v.len() - 1) / 2).sum::<usize>();
    let mut cont: HashMap<(&str, &str), usize> = HashMap::new();
    for (x, y) in tl.iter().zip(&pl) {
        if !x.starts_with("__") && !y.starts_with("__") {
            *cont.entry((x, y)).or_default() += 1;
        }
    }
    let tp: usize = cont.values().map(|v| v * (v - 1) / 2).sum();
    let (np, nt) = (pairs(&pf), pairs(&tf));
    let prec = if np > 0 { tp as f64 / np as f64 } else { 0.0 };
    let rec = if nt > 0 { tp as f64 / nt as f64 } else { 0.0 };
    let f1 = if prec + rec > 0.0 { 2.0 * prec * rec / (prec + rec) } else { 0.0 };
    Stats { n: universe.len(), ari: ari(&tl, &pl), exact, n_truth: tf.len(), n_pred: pf.len(), prec, rec, f1 }
}

fn load_halves(split: &str) -> Result<HashMap<String, String>> {
    let st = Tsv::read(split)?;
    Ok(st.rows.iter().map(|r| (st.get(r, "gene_id").unwrap_or("").to_string(), st.get(r, "half").unwrap_or("").to_string())).collect())
}

#[allow(clippy::too_many_arguments)]
fn cmd_score(predicted: &str, truth: &str, eligible_only: Option<&str>, split: Option<&str>, half: Option<&str>, drop: &[String], only: &str, show_worst: usize) -> Result<()> {
    let (clean, amb) = load_truth(truth)?;
    let n_amb = amb.len();
    let p = Tsv::read(predicted)?;
    p.need("gene_id")?;
    let pred: HashMap<String, String> = p.rows.iter().filter_map(|r| {
        let f = p.get(r, "family_id").filter(|s| !s.is_empty())?;
        Some((p.get(r, "gene_id").unwrap().to_string(), f.to_string()))
    }).collect();
    let mut universe: BTreeSet<&String> = clean.keys().collect();
    if let Some(e) = eligible_only {
        let keep = load_geneset(e)?;
        universe.retain(|g| keep.contains_key(*g));
    }
    if let (Some(s), Some(h)) = (split, half) {
        let halves = load_halves(s)?;
        universe.retain(|g| halves.get(*g).map(String::as_str) == Some(h));
    }
    universe.retain(|g| !drop.contains(&clean[*g]));
    if only != "pairs" && only != "all" {
        return bipartite_score(&clean, n_amb, &pred, &universe, show_worst);
    }
    let r = score_stats(&clean, &pred, &universe);
    println!("scored universe: {} genes ({n_amb} ambiguous multi-family genes excluded from all scoring, {})", r.n,
        if eligible_only.is_some() { "restricted to --eligible-only-universe" } else { "full truth universe" });
    println!("ARI: {:.4}", r.ari);
    println!("exact family match: {}/{} = {:.1}%", r.exact, r.n_truth, 100.0 * r.exact as f64 / r.n_truth as f64);
    println!("pair precision/recall/F1: {:.3}/{:.3}/{:.3}", r.prec, r.rec, r.f1);
    println!("predicted families: {}", r.n_pred);
    if only == "all" {
        bipartite_score(&clean, n_amb, &pred, &universe, show_worst)?;
    }
    Ok(())
}

/// scipy.optimize.linear_sum_assignment (scipy/optimize/rectangular_lsap/rectangular_lsap.cpp, nr <= nc, minimize),
/// step for step so tied optima resolve to the same assignment: column of each row.
fn linear_sum_assignment(cost: &[Vec<f64>]) -> Vec<usize> {
    let (nr, nc) = (cost.len(), cost.first().map_or(0, Vec::len));
    assert!(nr <= nc, "linear_sum_assignment: more rows than columns");
    let (mut u, mut v) = (vec![0.0f64; nr], vec![0.0f64; nc]);
    let (mut spc, mut path) = (vec![f64::INFINITY; nc], vec![usize::MAX; nc]);
    let (mut col4row, mut row4col) = (vec![usize::MAX; nr], vec![usize::MAX; nc]);
    let (mut sr, mut sc, mut remaining) = (vec![false; nr], vec![false; nc], vec![0usize; nc]);
    for cur in 0..nr {
        // augmenting_path
        let mut min_val = 0.0f64;
        let mut i = cur;
        let mut n_rem = nc;
        for (it, r) in remaining.iter_mut().enumerate() {
            *r = nc - it - 1;
        }
        sr.iter_mut().for_each(|x| *x = false);
        sc.iter_mut().for_each(|x| *x = false);
        spc.iter_mut().for_each(|x| *x = f64::INFINITY);
        let mut sink = usize::MAX;
        while sink == usize::MAX {
            let (mut index, mut lowest) = (usize::MAX, f64::INFINITY);
            sr[i] = true;
            for (it, &j) in remaining.iter().enumerate().take(n_rem) {
                let r = min_val + cost[i][j] - u[i] - v[j];
                if r < spc[j] {
                    path[j] = i;
                    spc[j] = r;
                }
                if spc[j] < lowest || (spc[j] == lowest && row4col[j] == usize::MAX) {
                    lowest = spc[j];
                    index = it;
                }
            }
            min_val = lowest;
            assert!(min_val.is_finite(), "linear_sum_assignment: infeasible cost matrix");
            let j = remaining[index];
            if row4col[j] == usize::MAX {
                sink = j;
            } else {
                i = row4col[j];
            }
            sc[j] = true;
            n_rem -= 1;
            remaining[index] = remaining[n_rem];
        }
        // update the dual variables, then augment along the path
        u[cur] += min_val;
        for i in 0..nr {
            if sr[i] && i != cur {
                u[i] += min_val - spc[col4row[i]];
            }
        }
        for j in 0..nc {
            if sc[j] {
                v[j] -= min_val - spc[j];
            }
        }
        let mut j = sink;
        loop {
            let i = path[j];
            row4col[j] = i;
            std::mem::swap(&mut col4row[i], &mut j);
            if i == cur {
                break;
            }
        }
    }
    col4row
}

/// The Python bipartite_score(): predicted and true families (Soto's `Unassigned*` singletons are not families) matched
/// 1:1 for the largest total gene overlap; MICRO / MACRO precision-recall and the undetected true families.
fn bipartite_score(clean: &BTreeMap<String, String>, n_amb: usize, pred: &HashMap<String, String>, universe: &BTreeSet<&String>, show_worst: usize) -> Result<()> {
    let (mut tf, mut pf): (BTreeMap<&str, BTreeSet<&str>>, BTreeMap<&str, BTreeSet<&str>>) = Default::default();
    for g in universe {
        let t = &clean[*g];
        if !t.is_empty() && !t.starts_with("Unassigned") {
            tf.entry(t).or_default().insert(g);
        }
        if let Some(p) = pred.get(*g).filter(|p| !p.is_empty()) {
            pf.entry(p).or_default().insert(g);
        }
    }
    let (tids, pids): (Vec<&str>, Vec<&str>) = (tf.keys().copied().collect(), pf.keys().copied().collect());
    let (nt, np) = (tids.len(), pids.len());
    println!("scored universe: {} genes ({n_amb} ambiguous multi-family genes excluded)", universe.len());
    println!("true families: {nt}   predicted families: {np}");
    let n = nt.max(np);
    let mut ov = vec![vec![0usize; n]; n];
    for (i, p) in pids.iter().enumerate() {
        for (j, t) in tids.iter().enumerate() {
            ov[i][j] = pf[p].intersection(&tf[t]).count();
        }
    }
    let cost: Vec<Vec<f64>> = ov.iter().map(|r| r.iter().map(|&x| -(x as f64)).collect()).collect();
    let col = linear_sum_assignment(&cost);
    let (mut np_num, mut np_den, mut nr_num, mut nr_den) = (0usize, 0usize, 0usize, 0usize);
    let (mut mp, mut mr, mut zero): (Vec<f64>, Vec<f64>, Vec<(&str, usize, Option<&str>)>) = Default::default();
    for (i, &j) in col.iter().enumerate() {
        if j >= nt {
            continue;
        }
        let (t, o) = (tids[j], ov[i][j]);
        let p = (i < np).then(|| pids[i]);
        let ts = tf[t].len();
        nr_num += o;
        nr_den += ts;
        match p {
            Some(p) => {
                let ps = pf[p].len();
                np_num += o;
                np_den += ps;
                mp.push(if ps > 0 { o as f64 / ps as f64 } else { 0.0 });
            }
            None => mp.push(0.0),
        }
        mr.push(if ts > 0 { o as f64 / ts as f64 } else { 0.0 });
        if o == 0 {
            zero.push((t, ts, p));
        }
    }
    let ratio = |a: usize, b: usize| if b > 0 { a as f64 / b as f64 } else { 0.0 };
    let mean = |v: &[f64]| if v.is_empty() { 0.0 } else { v.iter().sum::<f64>() / v.len() as f64 };
    println!();
    println!("=== bipartite-matched (Hungarian algorithm, max total overlap) ===");
    println!("MICRO (gene-weighted)  precision={}  recall/sensitivity={}", fmt(ratio(np_num, np_den), 3), fmt(ratio(nr_num, nr_den), 3));
    println!("MACRO (family-weighted) precision={}  recall/sensitivity={}", fmt(mean(&mp), 3), fmt(mean(&mr), 3));
    println!("true families with ZERO overlap in their matched predicted partner (structurally undetected): {}/{nt} ({}%)",
        zero.len(), fmt(100.0 * zero.len() as f64 / nt as f64, 1));
    if show_worst > 0 && !zero.is_empty() {
        let mut by = zero.clone();
        by.sort_by_key(|z| std::cmp::Reverse(z.1)); // stable, as Python's sorted
        println!("\nlargest undetected true families (up to {show_worst}):");
        for (t, size, p) in by.into_iter().take(show_worst) {
            let pr = p.map_or("None".to_string(), |p| format!("'{p}'"));
            println!("  {t}: {size} members, matched to predicted family {pr} (0 shared genes)");
        }
    }
    Ok(())
}

/// The copy-number ladder: the same edges and per-pair rule with no famCN gate, with each --famcn-ours / --arm table,
/// and with S1C's famCN; one markdown row per rung (ALL, + DEV / HELD-OUT with --split, + ALL without --drop-family).
#[allow(clippy::too_many_arguments)]
fn cmd_ladder(shared: &str, geneset: &str, full_geneset: Option<&str>, ours: Option<&str>, ours10: Option<&str>, arm: &[String], truth: &str, split: Option<&str>, drop: &[String], thr: f64) -> Result<()> {
    let genes = load_geneset(geneset)?;
    let full: HashSet<String> = match full_geneset {
        Some(p) => load_geneset(p)?.into_keys().collect(),
        None => genes.keys().cloned().collect(),
    };
    let t = Tsv::read(shared)?;
    let edges: Vec<(String, String)> = t.rows.iter().map(|r| (t.get(r, "gene_a").unwrap_or("").to_string(), t.get(r, "gene_b").unwrap_or("").to_string())).collect();
    let (clean, _) = load_truth(truth)?;
    let all: BTreeSet<&String> = clean.keys().collect();
    let mut halves: Vec<(&str, BTreeSet<&String>)> = vec![("ALL", all.clone())];
    if let Some(s) = split {
        let h = load_halves(s)?;
        for (name, key) in [("DEV", "dev"), ("HELD-OUT", "heldout")] {
            halves.push((name, all.iter().filter(|g| h.get(**g).map(String::as_str) == Some(key)).copied().collect()));
        }
    }
    let mut arms: Vec<(String, Option<String>, Option<String>)> = vec![("sequence only (no copy-number gate)".into(), None, None)];
    if let Some(p) = ours10 {
        arms.push(("our famCN, 10 samples, exons".into(), Some(p.into()), Some("famCN".into())));
    }
    if let Some(p) = ours {
        arms.push(("our famCN, 268 samples, exons".into(), Some(p.into()), Some("famCN".into())));
        arms.push(("our famCN, 268 samples, Soto's interval (gene body ∩ SD98)".into(), Some(p.into()), Some("famCN_sotoiv".into())));
    }
    for spec in arm {
        let (label, rest) = spec.split_once('=').unwrap_or((spec, ""));
        let (path, col) = rest.split_once(':').unwrap_or((rest, ""));
        arms.push((label.into(), Some(path.into()), (!col.is_empty()).then(|| col.into())));
    }
    arms.push(("S1C famCN (Soto's published values)".into(), Some(truth.into()), Some("Median famCN".into())));
    let mut drop_sorted = drop.to_vec();
    drop_sorted.sort();
    let mut cols: Vec<String> = halves.iter().map(|(h, _)| format!("{h} ARI / exact")).collect();
    if !drop.is_empty() {
        cols.push(format!("ALL ARI without {}", drop_sorted.join(",")));
    }
    println!("| rung | {} |", cols.join(" | "));
    println!("|---|{}", "---|".repeat(cols.len()));
    for (label, path, col) in &arms {
        let famcn: HashMap<String, f64> = match path {
            None => HashMap::new(),
            Some(p) => load_famcn(p, col.as_deref())?.into_iter().filter(|(g, _)| genes.contains_key(g)).collect(),
        };
        let (cover, _, leaf_of) = pair_families(&edges, &genes, &full, &famcn, path.is_some(), thr);
        let pred: HashMap<String, String> = collapse_cover(&cover, &leaf_of, &genes).into_iter().map(|(g, i)| (g.to_string(), format!("P{i}"))).collect();
        let mut cells: Vec<String> = halves.iter().map(|(_, u)| {
            let r = score_stats(&clean, &pred, u);
            format!("{:.4} / {}/{}", r.ari, r.exact, r.n_truth)
        }).collect();
        if !drop.is_empty() {
            let u: BTreeSet<&String> = all.iter().filter(|g| !drop.contains(&clean[**g])).copied().collect();
            cells.push(format!("{:.4}", score_stats(&clean, &pred, &u).ari));
        }
        println!("| {label} | {} |", cells.join(" | "));
    }
    Ok(())
}

fn read_edges(shared: &str) -> Result<Vec<(String, String)>> {
    let t = Tsv::read(shared)?;
    t.need("gene_a")?;
    t.need("gene_b")?;
    Ok(t.rows.iter().map(|r| (t.get(r, "gene_a").unwrap().to_string(), t.get(r, "gene_b").unwrap().to_string())).collect())
}

/// The Python cmd_nesting(): per copy-number rung, Soto's multi-gene families wholly inside one of our clusters and our
/// clusters that are unions of whole Soto families; the sequence-only rung's exceptions and its clusters Soto splits.
fn cmd_nesting(shared: &str, geneset: &str, full_geneset: Option<&str>, ours: Option<&str>, truth: &str, grid: &str) -> Result<()> {
    let genes = load_geneset(geneset)?;
    let full: HashSet<String> = match full_geneset {
        Some(p) => load_geneset(p)?.into_keys().collect(),
        None => genes.keys().cloned().collect(),
    };
    let edges = read_edges(shared)?;
    let (clean, amb) = load_truth(truth)?;
    let t = Tsv::read(truth)?;
    let mut names: HashMap<String, String> = HashMap::new();
    for r in &t.rows {
        let g = t.get(r, "Gene ID").unwrap_or("");
        let nm = t.get(r, "Gene Name").filter(|s| !s.is_empty()).unwrap_or(g);
        names.insert(g.to_string(), nm.to_string());
    }
    let name = |g: &str| names.get(g).cloned().unwrap_or_else(|| g.to_string());
    let mut soto: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    for (g, f) in &clean {
        if !f.is_empty() && !f.starts_with("Unassigned") {
            soto.entry(f).or_default().insert(g);
        }
    }
    soto.retain(|_, m| m.len() >= 2);
    let g2f: HashMap<&str, &str> = soto.iter().flat_map(|(f, m)| m.iter().map(move |g| (*g, *f))).collect();
    let universe: BTreeSet<&str> = full.iter().map(String::as_str).chain(genes.keys().map(String::as_str)).filter(|g| !amb.contains(*g)).collect();
    let grid: Vec<f64> = grid.split(',').map(|x| x.trim().parse()).collect::<std::result::Result<_, _>>().context("--mad-grid")?;
    let mut arms: Vec<(String, Option<(&str, &str)>, f64)> = vec![("sequence only (no copy-number gate)".into(), None, 1.0)];
    let mut tables: Vec<(&str, &str, &str)> = vec![];
    if let Some(p) = ours {
        tables.push(("our famCN, 268 samples, Soto's interval", p, "famCN_sotoiv"));
    }
    tables.push(("S1C famCN (Soto's published values)", truth, "Median famCN"));
    for (label, path, col) in tables {
        for &m in &grid {
            arms.push((format!("{label}, MAD < {m}"), Some((path, col)), m));
        }
    }
    println!("Soto families with >= 2 clean members: {}", soto.len());
    println!("| rung | Soto families inside one of our clusters | our clusters that are unions of whole Soto families |");
    println!("|---|---|---|");
    let pct = |x: usize, n: usize| if n > 0 { format!("{x}/{n} ({}%)", fmt(100.0 * x as f64 / n as f64, 1)) } else { "0/0".into() };
    let (mut exceptions, mut split): (Vec<String>, Vec<(usize, usize, Vec<&str>, BTreeSet<&str>)>) = Default::default();
    for (label, table, m) in &arms {
        let famcn: HashMap<String, f64> = match table {
            None => HashMap::new(),
            Some((p, c)) => load_famcn(p, Some(c))?.into_iter().filter(|(g, _)| genes.contains_key(g)).collect(),
        };
        let (cover, _, leaf_of) = pair_families(&edges, &genes, &full, &famcn, table.is_some(), *m);
        let pred = collapse_cover(&cover, &leaf_of, &genes);
        let lab = |g: &str| pred.get(g).map_or(format!("__o{g}"), |i| format!("P{i}"));
        let inside: BTreeSet<&str> = soto.iter()
            .filter(|(_, mem)| mem.iter().map(|g| lab(g)).collect::<HashSet<_>>().len() == 1 && pred.contains_key(*mem.first().unwrap()))
            .map(|(f, _)| *f).collect();
        let mut clusters: BTreeMap<usize, BTreeSet<&str>> = BTreeMap::new();
        for g in &universe {
            if let Some(&i) = pred.get(*g) {
                clusters.entry(i).or_default().insert(g);
            }
        }
        let clusters: Vec<BTreeSet<&str>> = clusters.into_values().filter(|v| v.len() >= 2).collect();
        let touched = |v: &BTreeSet<&str>| v.iter().filter_map(|g| g2f.get(g).copied()).collect::<BTreeSet<&str>>();
        let union = clusters.iter().filter(|v| touched(v).iter().all(|f| soto[f].is_subset(v))).count();
        println!("| {label} | {} | {} |", pct(inside.len(), soto.len()), pct(union, clusters.len()));
        if table.is_none() {
            for v in &clusters {
                let mut tf: Vec<&str> = touched(v).into_iter().collect();
                if tf.len() >= 2 {
                    tf.sort_by_key(|f| (std::cmp::Reverse(soto[f].len()), *f));
                    split.push((tf.len(), v.len(), tf, v.clone()));
                }
            }
            split.sort_by_key(|t| (std::cmp::Reverse(t.0), std::cmp::Reverse(t.1), *t.3.first().unwrap()));
            for (f, mem) in &soto {
                if inside.contains(f) {
                    continue;
                }
                let mut pieces: BTreeMap<String, Vec<String>> = BTreeMap::new();
                for g in mem {
                    pieces.entry(lab(g)).or_default().push(name(g));
                }
                let mut pv: Vec<Vec<String>> = pieces.into_values().map(|mut v| { v.sort(); v }).collect();
                pv.sort();
                let shown: Vec<String> = pv.iter().map(|v| v.iter().take(5).cloned().collect::<Vec<_>>().join(",") + if v.len() > 5 { "..." } else { "" }).collect();
                exceptions.push(format!("  {f} ({} genes, {} pieces): {}", mem.len(), pv.len(), shown.join(" / ")));
            }
        }
    }
    println!();
    println!("Exceptions of the sequence-only rung (Soto families NOT inside one of our clusters):");
    println!("{}", if exceptions.is_empty() { "  none".to_string() } else { exceptions.join("\n") });
    println!();
    println!("Sequence-only clusters that Soto splits into >= 2 of its families: {} (holding {} Soto families; the rest of our clusters hold <= 1)",
        split.len(), split.iter().map(|t| t.0).sum::<usize>());
    println!("Largest (Soto families in the cluster, genes in the cluster, the Soto families by size, example genes):");
    for (k, n, fams, v) in split.iter().take(10) {
        let mut ex: Vec<String> = v.iter().map(|g| name(g)).collect();
        ex.sort();
        println!("  {k} Soto families / {n} genes: {}{}  e.g. {}", fams.iter().take(6).copied().collect::<Vec<_>>().join(","),
            if fams.len() > 6 { "..." } else { "" }, ex.into_iter().take(4).collect::<Vec<_>>().join(","));
    }
    Ok(())
}

/// Mean absolute deviation about the mean (the paper's prose; `--mad-statistic mean`).
fn mad_mean(vals: &[f64]) -> f64 {
    if vals.len() < 2 {
        return 0.0;
    }
    let m = vals.iter().sum::<f64>() / vals.len() as f64;
    vals.iter().map(|v| (v - m).abs()).sum::<f64>() / vals.len() as f64
}

/// The Python cmd_dennislab(): raw components of the UNFILTERED shared-exon graph pass a MAD < thr gate (high-dispersion
/// ones are dropped, never split); a family grows from each coding seed through low-dispersion components joined by
/// coding genes. Components are disjoint, so each family is one low-dispersion component holding an eligible gene.
fn cmd_dennislab(shared: &str, geneset: &str, famcn_path: &str, thr: f64, stat: &str, out: &str) -> Result<()> {
    let mad = if stat == "mean" { mad_mean } else { mad_median };
    let genes = load_geneset(geneset)?;
    let famcn = load_famcn(famcn_path, None)?;
    let mut adj: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    let edges = read_edges(shared)?;
    for (a, b) in &edges {
        adj.entry(a).or_default().insert(b);
        adj.entry(b).or_default().insert(a);
    }
    let mut seen: HashSet<&str> = HashSet::new();
    let mut comps: Vec<BTreeSet<&str>> = vec![];
    for g in adj.keys() {
        if !seen.insert(g) {
            continue;
        }
        let (mut stack, mut comp) = (vec![*g], BTreeSet::new());
        while let Some(x) = stack.pop() {
            comp.insert(x);
            for y in &adj[x] {
                if seen.insert(y) {
                    stack.push(y);
                }
            }
        }
        comps.push(comp);
    }
    let eligible = |g: &str| genes.get(g).is_some_and(|b| ELIGIBLE.contains(&b.as_str()));
    let (mut low, mut high): (Vec<&BTreeSet<&str>>, BTreeSet<&str>) = Default::default();
    for c in &comps {
        let vals: Vec<f64> = c.iter().filter_map(|g| famcn.get(*g).copied()).collect();
        if vals.len() < 2 || mad(&vals) < thr {
            low.push(c);
        } else {
            high.extend(c.iter().copied());
        }
    }
    let mut families: Vec<&BTreeSet<&str>> = low.iter().copied().filter(|c| c.iter().any(|g| eligible(g))).collect();
    families.sort(); // Python sorts the families by their sorted member lists
    let in_family: HashSet<&str> = families.iter().flat_map(|f| f.iter().copied()).collect();
    let low_genes: HashSet<&str> = low.iter().flat_map(|c| c.iter().copied()).collect();
    let mut w = writer(out)?;
    writeln!(w, "gene_id\tbiotype\tfamily_id\tn_members\tfamCN\tstatus")?;
    let cn = |g: &str| famcn.get(g).map_or(String::new(), |v| fmt(*v, 2));
    let bt = |g: &str| genes.get(g).cloned().unwrap_or_default();
    for (i, f) in families.iter().enumerate() {
        for g in f.iter() {
            writeln!(w, "{g}\t{}\tDENNISFAM{i}\t{}\t{}\tfamily", bt(g), f.len(), cn(g))?;
        }
    }
    for g in genes.keys().filter(|g| !in_family.contains(g.as_str())) {
        let st = if low_genes.contains(g.as_str()) { "low_dispersion_no_coding_bridge" } else if high.contains(g.as_str()) { "high_dispersion_discarded" } else { "singleton" };
        writeln!(w, "{g}\t{}\t\t1\t{}\t{st}", bt(g), cn(g))?;
    }
    w.flush()?;
    let n_low = low.len();
    eprintln!("[step4-input] {} SD98 genes, {} genes with >=1 shared exon, {} raw components ({n_low} low-dispersion, {} high-dispersion)",
        genes.len(), adj.len(), comps.len(), comps.len() - n_low);
    eprintln!("[done] {} families (mad-statistic={stat}), {} low-dispersion-but-no-coding-bridge, {} high-dispersion-discarded -> {out}",
        families.len(), low_genes.difference(&in_family).count(), high.iter().filter(|g| !in_family.contains(*g)).count());
    Ok(())
}

pub fn main(argv: Vec<String>) -> Result<()> {
    match Cli::parse_from(argv).cmd {
        Cmd::Genesets { truth, out_full, out_eligible } => {
            let (full, el) = soto_genesets(&truth)?;
            if let Some(p) = &out_full {
                write_geneset(p, &full)?;
            }
            if let Some(p) = &out_eligible {
                write_geneset(p, &el)?;
            }
            eprintln!("[genesets] {} genes in the S1C universe, {} family-eligible (In Table S1 = Yes)", full.len(), el.len());
            Ok(())
        }
        Cmd::Regions { sedef, min_identity, identity_col } => {
            let r = sd98_regions_from_sedef(&sedef, min_identity, identity_col)?;
            let mut out = BufWriter::new(std::io::stdout().lock());
            for (c, v) in r.iter().collect::<BTreeMap<_, _>>() {
                for (s, e) in v {
                    writeln!(out, "{c}\t{s}\t{e}")?;
                }
            }
            Ok(out.flush()?)
        }
        Cmd::Curate { g, truth, rule, contain, full_source, out_eligible, out_full, out_dropped } => {
            cmd_curate(&g, &truth, &rule, contain, &full_source, out_eligible.as_deref(), out_full.as_deref(), out_dropped.as_deref())
        }
        Cmd::Edges { g, genome, mm2_index, minimap2, threads, min_cov, geneset, work, out_shared } => {
            cmd_edges(&g, &genome, mm2_index.as_deref(), &minimap2, threads, min_cov, geneset.as_deref(), work.as_deref(), &out_shared)
        }
        Cmd::Cluster { shared, geneset, full_geneset, famcn, famcn_col, no_cn_gate, mad, out, out_cover } => {
            cmd_cluster(&shared, &geneset, full_geneset.as_deref(), famcn.as_deref(), famcn_col.as_deref(), no_cn_gate, mad, &out, out_cover.as_deref())
        }
        Cmd::Famcn { g, wssd_dir, interval, samples, outlier, geneset, matrix, bigbedtobed, jobs, out } => {
            cmd_famcn(&g, &wssd_dir, &interval, &samples, &outlier, geneset.as_deref(), matrix.as_deref(), &bigbedtobed, jobs, &out)
        }
        Cmd::FamcnIntervals { intervals, wssd_dir, samples, s1e, extra_anchors, id_col, bigbedtobed, jobs, out } => {
            cmd_famcn_intervals(&intervals, &wssd_dir, &samples, &s1e, extra_anchors.as_deref(), &id_col, &bigbedtobed, jobs, &out)
        }
        Cmd::Ladder { shared, geneset, full_geneset, famcn_ours, famcn_ours10, arm, truth, split, drop_family, mad } => {
            cmd_ladder(&shared, &geneset, full_geneset.as_deref(), famcn_ours.as_deref(), famcn_ours10.as_deref(), &arm, &truth, split.as_deref(), &drop_family, mad)
        }
        Cmd::Score { predicted, truth, eligible_only_universe, split, half, drop_family, only, show_worst } => {
            cmd_score(&predicted, &truth, eligible_only_universe.as_deref(), split.as_deref(), half.as_deref(), &drop_family, &only, show_worst)
        }
        Cmd::Nesting { shared, geneset, full_geneset, famcn_ours, truth, mad_grid } => {
            cmd_nesting(&shared, &geneset, full_geneset.as_deref(), famcn_ours.as_deref(), &truth, &mad_grid)
        }
        Cmd::Dennislab { shared, geneset, famcn, mad, mad_statistic, out } => cmd_dennislab(&shared, &geneset, &famcn, mad, &mad_statistic, &out),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn name_classes() {
        for (n, c) in [("AC012345.1", "clone"), ("AL627309.3", "clone"), ("Z12345.1", "clone"), ("AB123456.2", "clone"), ("NPIPA1", "named"),
            ("GOLGA8A-AS1", "named"), ("FAM90A1-DT", "named"), ("HERC2-GOLGA8", "readthrough"), ("HLA-A", "named"), ("TBC1D3-2", "named"),
            ("LOC1234", "LOC"), ("MSTRG.5", "MSTRG")] {
            assert_eq!(name_class(n), c, "{n}");
        }
    }

    #[test]
    fn mad_and_merge() {
        assert_eq!(mad_median(&[2.0, 5.0]), 1.5);
        assert_eq!(mad_median(&[7.0]), 0.0);
        assert_eq!(merge(vec![(5, 9), (1, 3), (3, 4), (8, 12)]), vec![(1, 4), (5, 12)]);
        assert!(contained(&[(1, 4), (5, 12)], 6, 12) && !contained(&[(1, 4), (5, 12)], 3, 6));
    }

    #[test]
    fn pair_rule() {
        // A-B coding pair within MAD, B-C split by famCN (|6 - 2| / 2 = 2 >= 1), lnc X joins A's family by one kept pair
        let s = |x: &str| x.to_string();
        let edges = vec![(s("A"), s("B")), (s("B"), s("C")), (s("A"), s("X"))];
        let elig: BTreeMap<String, String> = ["A", "B", "C"].iter().map(|g| (s(g), s("protein_coding"))).collect();
        let full: HashSet<String> = ["A", "B", "C", "X"].iter().map(|g| s(g)).collect();
        let cn: HashMap<String, f64> = [("A", 2.0), ("B", 2.5), ("C", 6.0)].iter().map(|(g, v)| (s(g), *v)).collect();
        let (cover, kept, leaf) = pair_families(&edges, &elig, &full, &cn, true, 1.0);
        assert_eq!(kept, 2);
        assert_eq!(cover, vec![["A", "B", "X"].into_iter().collect::<BTreeSet<_>>()]);
        assert_eq!(collapse_cover(&cover, &leaf, &elig).get("X"), Some(&0));
    }

    #[test]
    /// Tie-heavy matrices: the assignments scipy 1.18.1's linear_sum_assignment returns (rng seed 7, values 0..2).
    fn lsap_matches_scipy_on_ties() {
        let cases: Vec<(Vec<Vec<f64>>, Vec<usize>)> = vec![
            (vec![vec![-1.0, -2.0, -2.0, -1.0, -2.0, -2.0, 0.0], vec![0.0, 0.0, 0.0, -2.0, -2.0, 0.0, -1.0], vec![-2.0, 0.0, -2.0, 0.0, -1.0, -2.0, 0.0], vec![-1.0, 0.0, -2.0, 0.0, -2.0, -1.0, -1.0], vec![-1.0, -1.0, -1.0, -1.0, -2.0, -2.0, -2.0], vec![-2.0, -1.0, -1.0, -2.0, -1.0, 0.0, -2.0], vec![0.0, -2.0, -1.0, 0.0, 0.0, -1.0, 0.0]], vec![5, 3, 0, 2, 4, 6, 1]),
            (vec![vec![-1.0, -2.0, -1.0], vec![-2.0, -2.0, -2.0], vec![-1.0, -1.0, -1.0]], vec![1, 0, 2]),
            (vec![vec![-1.0, -1.0, 0.0, -2.0], vec![0.0, 0.0, 0.0, -2.0], vec![-2.0, -2.0, 0.0, -2.0], vec![-1.0, -1.0, 0.0, -1.0]], vec![1, 3, 0, 2]),
            (vec![vec![-1.0, 0.0, -1.0, 0.0, -2.0, -2.0, 0.0], vec![-1.0, -2.0, -2.0, -2.0, -1.0, 0.0, -2.0], vec![-1.0, 0.0, 0.0, -1.0, -2.0, -1.0, -1.0], vec![-2.0, -2.0, -1.0, -1.0, -1.0, 0.0, 0.0], vec![-1.0, -1.0, -1.0, 0.0, 0.0, 0.0, -1.0], vec![-2.0, -1.0, -1.0, -1.0, -2.0, -1.0, -1.0], vec![-1.0, -1.0, -1.0, -1.0, -1.0, -2.0, -2.0]], vec![5, 3, 4, 1, 2, 0, 6]),
            (vec![vec![-1.0, -1.0, -1.0], vec![0.0, 0.0, -1.0], vec![-2.0, 0.0, -1.0]], vec![1, 2, 0]),
            (vec![vec![-2.0, 0.0, 0.0, -2.0, 0.0, 0.0, -1.0], vec![-2.0, 0.0, -1.0, -1.0, 0.0, -2.0, -2.0], vec![-1.0, -2.0, -1.0, -2.0, -2.0, -1.0, 0.0], vec![0.0, -1.0, 0.0, -2.0, -2.0, 0.0, -1.0], vec![0.0, 0.0, -1.0, -2.0, -2.0, -1.0, -1.0], vec![-1.0, 0.0, -1.0, -2.0, -1.0, 0.0, 0.0], vec![-2.0, 0.0, -2.0, -2.0, -1.0, -1.0, -2.0]], vec![0, 5, 1, 3, 4, 2, 6]),
        ];
        for (m, want) in cases {
            assert_eq!(linear_sum_assignment(&m), want);
        }
    }

    #[test]
    fn liftover_guard() {
        assert_eq!(parse_region("chr13:1000-2000 x"), Some(("chr13", 1000)));
        assert_eq!(parse_region("chrX:5-"), None);
        // chr1: offset -100 up to v2 50,000, then +300 from 200,000; switch zone 50,000-200,000 widened by GAP_GUARD
        let lo: Liftover = ([("chr1".to_string(), vec![(10, -100), (200_000, 300)])].into_iter().collect(),
            [("chr1".to_string(), vec![(50_000, 200_000)])].into_iter().collect());
        assert_eq!(lift(&lo, "chr1", 20, 30), None); // < 50,000 bp before the zone
        assert_eq!(lift(&lo, "chr1", 300_000, 300_100), Some((300_300, 300_400)));
        assert_eq!(lift(&lo, "chr2", 1, 2), None);
    }

    #[test]
    fn gtf_and_gff3_agree() {
        let d = std::env::temp_dir().join(format!("soto_test_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let (gtf, gff) = (d.join("a.gtf"), d.join("a.gff3"));
        std::fs::write(&gtf, "c1\tx\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"NPIPA1\"; gene_type \"protein_coding\";\n\
c1\tx\tCDS\t151\t200\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";\n\
c1\tx\texon\t301\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n").unwrap();
        std::fs::write(&gff, "##gff-version 3\nc1\tx\tgene\t101\t400\t.\t+\t.\tID=G1;Name=NPIPA1;gene_biotype=protein_coding\n\
c1\tx\tmRNA\t101\t400\t.\t+\t.\tID=T1;Parent=G1\nc1\tx\texon\t101\t200\t.\t+\t.\tParent=T1\n\
c1\tx\tCDS\t151\t200\t.\t+\t0\tParent=T1\nc1\tx\texon\t301\t400\t.\t+\t.\tParent=T1\n").unwrap();
        let (a, b) = (load_genes(gtf.to_str().unwrap()).unwrap(), load_genes(gff.to_str().unwrap()).unwrap());
        std::fs::remove_dir_all(&d).ok();
        for g in [&a["G1"], &b["G1"]] {
            assert_eq!((g.name.as_str(), g.biotype.as_str(), g.start, g.end), ("NPIPA1", "protein_coding", 100, 400));
            assert_eq!((g.exons.clone(), g.cds.clone()), (vec![(100, 200), (300, 400)], vec![(150, 200)]));
        }
    }

    #[test]
    fn gtf_gene_line_biotype() {
        // Liftoff-style GTF: name and biotype only on the gene line (row 2523 found 0 eligible genes without this)
        let d = std::env::temp_dir().join(format!("soto_test_gl_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let gtf = d.join("a.gtf");
        std::fs::write(&gtf, "c1\tx\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
c1\tx\tgene\t101\t200\t.\t+\t.\tgene_id \"G1\"; gene_name \"NPIPA1\"; gene_biotype \"protein_coding\";\n\
c1\tx\texon\t301\t400\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_type \"lncRNA\";\n\
c1\tx\tgene\t301\t400\t.\t+\t.\tgene_id \"G2\"; gene_biotype \"protein_coding\";\n").unwrap();
        let a = load_genes(gtf.to_str().unwrap()).unwrap();
        std::fs::remove_dir_all(&d).ok();
        assert_eq!((a["G1"].name.as_str(), a["G1"].biotype.as_str()), ("NPIPA1", "protein_coding"));
        assert_eq!((a["G2"].name.as_str(), a["G2"].biotype.as_str()), ("G2", "lncRNA")); // exon-line value wins
    }

    #[test]
    fn mapback_cover() {
        let ex = vec![(s("c"), 100, 200, s("+"), s("A")), (s("c"), 500, 600, s("+"), s("B"))];
        fn s(x: &str) -> String { x.to_string() }
        let bt: HashMap<String, String> = [(s("A"), s("protein_coding")), (s("B"), s("lncRNA"))].into_iter().collect();
        // B's exon maps over A's exon (99 of 100 bp: kept), and onto the wrong strand (dropped)
        let maps = vec![(s("c"), 101, 200, s("+"), s("B")), (s("c"), 100, 200, s("-"), s("B")), (s("c"), 500, 600, s("+"), s("B"))];
        let (pairs, hits, same, _) = exon_mapback_pairs(&ex, &maps, &bt, 0.99);
        assert_eq!((pairs.len(), hits, same), (1, 2, 1));
    }
}

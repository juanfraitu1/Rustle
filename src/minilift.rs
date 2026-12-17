//! minilift: Rust version of tools/minilift.py, a readable re-implementation of Liftoff's core (logic read from
//! liftoff 1.6.3). Same steps, numbers and output as the Python; see its docstring for the method.
//!
//!   minilift lift SOURCE.fa ANNOTATION.gff3 TARGET.fa OUT.gff3 [--threads N] [-a 0.5] [-s 0.5] [--index T.mmi] [--keep DIR]
//!   minilift transmap ANNOTATION.gff3 GENOME.paf OUT.gff3 [-a 0.5] [-s 0.5]
//!   minilift compare A.gff3 B.gff3
//!   minilift psv SOURCE.fa ANNOTATION.gff3 TARGET.fa OUT.gff3 OUT.psv.tsv [lift options] [--copy-id 0.9]
//!   minilift selftest
//!
//! Copies mode (`lift --copies`, always on in `psv`): besides the best placement (written as before, plus
//! extra_copy_number=0;copy_num_ID=ID_0), every other alignment of the gene that alone reaches coverage -a and identity
//! --copy-id is a copy, written with every ID / Parent suffixed _N and extra_copy_number=N. Copies are taken by identity
//! (then alignment order) and may not overlap the gene's own placement or a kept copy on the same strand. Unlike Liftoff,
//! a copy that lands on ANOTHER lifted gene is kept (those are the paralogs PSVs are about) and tagged copy_overlaps=IDS.
//!
//! PSV table (`psv`): for every base of the gene's merged exons, the base each copy (0..N) carries, read through that
//! copy's alignment path (a star alignment through the source); bases in the SOURCE gene's orientation. Columns:
//!   family  source_pos  source_base  label  diagnostic_copies  copies (N:contig:pos:strand:base, comma separated)
//! Only rows where the copies differ are written. label: PSV (>= 2 different bases among the copies), DIAGNOSTIC (a PSV
//! where all copies but one share a base; with two copies every PSV), INDEL (a copy has no base here or an insertion
//! right after it: flagged, not called), N (a copy has a non-ACGT base). diagnostic_copies = copies whose base no other
//! copy carries. --all-columns writes every exon column (label SAME where the copies agree). OUT.psv.tsv.copies.tsv, per copy: family, copy, place, identity, exon bases read, PSV rows where it
//! differs from another copy, diagnostic rows (its base carried by no other copy; 0 = reads can never tell it apart).
//!
//! Gene sequences come from SOURCE.fa through its .fai (no samtools). minimap2 = `RUSTLE_MINIMAP2` or `minimap2`.
//! shortcut: Liftoff's out-of-order neighbour test in the overlap tie-break is skipped (identity, then length decide).

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use indexmap::IndexMap;
use rustle::genome::IndexedFasta;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;

const MISMATCH: i64 = 2;
const GAP_OPEN: i64 = 2;
const GAP_EXTEND: i64 = 1;
const DIST: f64 = 2.0;
const MAX_OVERLAP: f64 = 0.1;
const MM2: [&str; 8] = ["-c", "--eqx", "--end-bonus", "5", "-N", "50", "-p", "0.5"];

#[derive(Parser)]
#[command(about = "Liftoff's core in Rust (= tools/minilift.py)")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Liftoff: each gene's span aligned on its own
    Lift {
        source: String,
        gff: String,
        target: String,
        out: String,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        #[arg(short = 'a', default_value_t = 0.5)]
        min_cov: f64,
        #[arg(short = 's', default_value_t = 0.5)]
        min_id: f64,
        /// minimap2 index of TARGET, built there once when missing
        #[arg(long)]
        index: Option<String>,
        #[arg(long)]
        keep: Option<String>,
        /// also write other placements reaching this identity as copies GENE_N (Liftoff --copies -sc)
        #[arg(long)]
        copies: bool,
        #[arg(long, default_value_t = 0.9)]
        copy_id: f64,
    },
    /// transMap idea: genes follow a whole-genome alignment (minimap2 -cx asm10 --eqx TARGET SOURCE), primary records only
    Transmap {
        gff: String,
        paf: String,
        out: String,
        #[arg(short = 'a', default_value_t = 0.5)]
        min_cov: f64,
        #[arg(short = 's', default_value_t = 0.5)]
        min_id: f64,
    },
    /// per-gene agreement of two lifted annotations
    Compare { a: String, b: String },
    /// lift in copies mode and write the PSV table of every gene with two or more copies
    Psv {
        source: String,
        gff: String,
        target: String,
        out: String,
        psv: String,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        #[arg(short = 'a', default_value_t = 0.5)]
        min_cov: f64,
        #[arg(short = 's', default_value_t = 0.5)]
        min_id: f64,
        /// identity a copy needs (Liftoff -sc)
        #[arg(long, default_value_t = 0.9)]
        copy_id: f64,
        #[arg(long)]
        index: Option<String>,
        #[arg(long)]
        keep: Option<String>,
        /// write every exon column, label SAME where the copies agree (for matching copies between genomes)
        #[arg(long)]
        all_columns: bool,
    },
    Selftest,
}

// ---------- GFF3 ----------
struct Feat {
    chrom: String,
    ty: String,
    start: i64,
    end: i64,
    strand: String,
    phase: String,
    attrs: String,
    id: Option<String>,
    parent: Option<String>,
}

struct Gff {
    feats: Vec<Feat>,
    kids: HashMap<String, Vec<usize>>,
    genes: Vec<usize>,
    leaves: HashMap<usize, Vec<usize>>, // gene -> leaf features (what Liftoff lifts)
}

fn attr_map(s: &str) -> HashMap<&str, &str> {
    s.split(';').filter_map(|kv| kv.split_once('=')).collect()
}

fn read_gff3(path: &str) -> Result<Gff> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    let mut feats = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            bail!("{path}: a line with fewer than 9 columns: {line}");
        }
        let a = attr_map(f[8]);
        let parent = a.get("Parent").map(|p| p.split(',').next().unwrap_or("")).filter(|p| !p.is_empty());
        feats.push(Feat {
            chrom: f[0].into(),
            ty: f[2].into(),
            start: f[3].parse().with_context(|| format!("{path}: start {}", f[3]))?,
            end: f[4].parse().with_context(|| format!("{path}: end {}", f[4]))?,
            strand: f[6].into(),
            phase: f[7].into(),
            attrs: f[8].into(),
            id: a.get("ID").filter(|x| !x.is_empty()).map(|x| x.to_string()),
            parent: parent.map(String::from),
        });
    }
    let mut kids: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, f) in feats.iter().enumerate() {
        if let Some(p) = &f.parent {
            kids.entry(p.clone()).or_default().push(i);
        }
    }
    let genes: Vec<usize> = (0..feats.len()).filter(|&i| feats[i].parent.is_none() && feats[i].id.is_some()).collect();
    let mut leaves = HashMap::new();
    for &g in &genes {
        let (mut out, mut stack) = (Vec::new(), vec![g]);
        while let Some(x) = stack.pop() {
            let ch = feats[x].id.as_ref().and_then(|id| kids.get(id)).filter(|c| !c.is_empty());
            match ch {
                Some(c) => stack.extend(c),
                None if x != g => out.push(x),
                None => {}
            }
        }
        leaves.insert(g, if out.is_empty() { vec![g] } else { out });
    }
    Ok(Gff { feats, kids, genes, leaves })
}

fn merged(feats: &[Feat], leaves: &[usize]) -> Vec<(i64, i64)> {
    let mut iv: Vec<(i64, i64)> = leaves.iter().map(|&l| (feats[l].start, feats[l].end)).collect();
    iv.sort();
    let mut out = vec![iv[0]];
    for &(s, e) in &iv[1..] {
        let last = out.last_mut().unwrap();
        if s <= last.1 {
            last.1 = last.1.max(e);
        } else {
            out.push((s, e));
        }
    }
    out
}

/// Liftoff get_relative_child_coord: query position in the alignment's orientation
fn rel(g: &Feat, coord: i64, rev: bool) -> i64 {
    if rev {
        g.end - coord
    } else {
        coord - g.start
    }
}

// ---------- alignments -> blocks ----------
#[derive(Clone)]
struct Block {
    aln: usize,
    chrom: u32,
    rev: bool,
    qs: i64,
    qe: i64,
    ts: i64,
    te: i64,
    mm: Vec<i64>,
}

#[derive(Default)]
struct Names {
    names: Vec<String>,
    ids: HashMap<String, u32>,
}

impl Names {
    fn id(&mut self, n: &str) -> u32 {
        if let Some(&i) = self.ids.get(n) {
            return i;
        }
        self.names.push(n.to_string());
        self.ids.insert(n.to_string(), self.names.len() as u32 - 1);
        self.names.len() as u32 - 1
    }
}

/// {query name: [Block]}; query coords 0-based in alignment orientation, inclusive, like Liftoff's aligned_seg.
fn paf_blocks(paf: &str, primary_only: bool, names: &mut Names) -> Result<HashMap<String, Vec<Block>>> {
    let text = std::fs::read_to_string(paf).with_context(|| format!("read {paf}"))?;
    let mut out: HashMap<String, Vec<Block>> = HashMap::new();
    let mut n = 0usize;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            continue;
        }
        if primary_only && !f[12..].contains(&"tp:A:P") {
            continue;
        }
        let Some(cg) = f[12..].iter().find_map(|x| x.strip_prefix("cg:Z:")) else { continue };
        n += 1;
        let (l, qs, qe, t0): (i64, i64, i64, i64) = (f[1].parse()?, f[2].parse()?, f[3].parse()?, f[7].parse()?);
        let rev = f[4] == "-";
        let chrom = names.id(f[5]);
        let (mut q, mut t) = (if rev { l - qe } else { qs }, t0);
        let (mut bq, mut bt, mut mm) = (q, t, Vec::new());
        let blocks = out.entry(f[0].to_string()).or_default();
        let mut num: i64 = 0;
        for c in cg.bytes() {
            if c.is_ascii_digit() {
                num = num * 10 + (c - b'0') as i64;
                continue;
            }
            let ln = std::mem::take(&mut num);
            match c {
                b'M' => bail!("minilift: {paf} has M in its CIGAR: align with --eqx so mismatches are known"),
                b'=' | b'X' => {
                    if c == b'X' {
                        mm.extend(q..q + ln);
                    }
                    q += ln;
                    t += ln;
                }
                b'I' | b'D' => {
                    if q > bq {
                        blocks.push(Block { aln: n, chrom, rev, qs: bq, qe: q - 1, ts: bt, te: t - 1, mm: std::mem::take(&mut mm) });
                    }
                    if c == b'I' {
                        q += ln
                    } else {
                        t += ln
                    }
                    bq = q;
                    bt = t;
                    mm.clear();
                }
                _ => {}
            }
        }
        if q > bq {
            blocks.push(Block { aln: n, chrom, rev, qs: bq, qe: q - 1, ts: bt, te: t - 1, mm });
        }
    }
    Ok(out)
}

/// transMap-like: the source genome's whole-genome alignment (primary records) cut to each gene's span, in the gene's
/// own query coordinates.
fn transmap_blocks(gff: &Gff, paf: &str, names: &mut Names) -> Result<HashMap<String, Vec<Block>>> {
    let mut qlen: HashMap<String, i64> = HashMap::new();
    for line in std::fs::read_to_string(paf).with_context(|| format!("read {paf}"))?.lines() {
        let mut f = line.split('\t');
        if let (Some(a), Some(b)) = (f.next(), f.next()) {
            qlen.insert(a.to_string(), b.parse()?);
        }
    }
    let raw = paf_blocks(paf, true, names)?;
    let mut idx: HashMap<&str, (Vec<i64>, Vec<(i64, i64, &Block)>, i64)> = HashMap::new();
    for (c, bl) in &raw {
        let l = qlen[c];
        let mut fw: Vec<(i64, i64, &Block)> =
            bl.iter().map(|b| if b.rev { (l - 1 - b.qe, l - 1 - b.qs, b) } else { (b.qs, b.qe, b) }).collect();
        fw.sort_by_key(|x| (x.0, x.1));
        let mx = fw.iter().map(|x| x.1 - x.0).max().unwrap_or(0);
        idx.insert(c.as_str(), (fw.iter().map(|x| x.0).collect(), fw, mx));
    }
    let mut out = HashMap::new();
    for &gi in &gff.genes {
        let g = &gff.feats[gi];
        let Some((starts, fw, mx)) = idx.get(g.chrom.as_str()) else { continue };
        let (gs, ge, glen, l) = (g.start - 1, g.end - 1, g.end - g.start + 1, qlen[&g.chrom]);
        let lo = starts.partition_point(|&s| s < gs - mx);
        let hi = starts.partition_point(|&s| s <= ge);
        let mut got = Vec::new();
        for &(_, fe, b) in &fw[lo..hi] {
            if fe < gs {
                continue;
            }
            let off = if b.rev { l - g.end } else { gs };
            let (qs, qe) = ((b.qs - off).max(0), (b.qe - off).min(glen - 1));
            if qs > qe {
                continue;
            }
            let ts = b.ts + qs - (b.qs - off);
            let mm = b.mm.iter().map(|m| m - off).filter(|m| qs <= *m && *m <= qe).collect();
            got.push(Block { aln: b.aln, chrom: b.chrom, rev: b.rev, qs, qe, ts, te: ts + qe - qs, mm });
        }
        out.insert(g.id.clone().unwrap(), got);
    }
    Ok(out)
}

// ---------- best path (Liftoff find_best_mapping) ----------
fn node_w(b: &Block, exr: &[(i64, i64)]) -> i64 {
    b.mm.iter().map(|&m| exr.iter().filter(|&&(s, e)| s <= m && m <= e).count() as i64).sum::<i64>() * MISMATCH
}

fn edge_w(a: Option<&Block>, b: Option<&Block>, exr: &[(i64, i64)], qlen: i64) -> i64 {
    let ov = match (a, b) {
        (Some(a), Some(b)) => (a.qe - b.qs + 1).max(0),
        _ => 0,
    };
    let lo = a.map_or(0, |a| a.qe + 1);
    let hi = b.map_or(qlen - 1, |b| b.qs + ov - 1);
    let mut cost = 0;
    for &(s, e) in exr {
        let o = e.min(lo.max(hi)) - s.max(lo.min(hi)) + 1;
        match (a, b) {
            (Some(a), Some(b)) if o == 1 && lo == hi + 1 && a.chrom == b.chrom => cost += (b.ts + ov - a.te - 1) * GAP_EXTEND,
            _ => cost += o.max(0) * GAP_EXTEND,
        }
    }
    cost + if cost > 0 { GAP_OPEN - GAP_EXTEND } else { 0 }
}

type Prev = Option<(u32, i64, i64)>; // previous lifted gene: target contig, target start (0-based), source start

fn best_path(gff: &Gff, gi: usize, blocks: &[&Block], prev: Prev) -> Vec<Block> {
    if blocks.is_empty() {
        return vec![];
    }
    let g = &gff.feats[gi];
    let qlen = g.end - g.start + 1;
    let ex = merged(&gff.feats, &gff.leaves[&gi]);
    let exr_of = |r: bool| -> Vec<(i64, i64)> {
        ex.iter().map(|&(s, e)| { let (x, y) = (rel(g, s, r), rel(g, e, r)); (x.min(y), x.max(y)) }).collect()
    };
    let exr = [exr_of(false), exr_of(true)];
    let mut bl: Vec<&Block> = blocks.to_vec();
    bl.sort_by_key(|b| (b.aln, b.qs));
    let mut heads: Vec<usize> = Vec::new(); // first block of each alignment, in alignment order
    for i in 0..bl.len() {
        if i == 0 || bl[i].aln != bl[i - 1].aln {
            heads.push(i);
        }
    }
    let mut succ: Vec<Vec<usize>> = vec![Vec::new(); bl.len()];
    for i in 0..bl.len().saturating_sub(1) {
        if bl[i].aln == bl[i + 1].aln {
            succ[i].push(i + 1);
        }
    }
    for &h in &heads {
        let to = bl[h];
        for (i, fr) in bl.iter().enumerate() {
            if fr.aln == to.aln || fr.qe >= to.qe || fr.rev != to.rev || fr.chrom != to.chrom {
                continue;
            }
            if to.ts < fr.te || (to.te - fr.ts) as f64 > DIST * (to.qe - fr.qs) as f64 {
                continue;
            }
            succ[i].push(h);
        }
    }
    let syn = |b: &Block| -> (bool, i64) {
        match prev {
            None => (false, 0),
            Some((c, pt, ps)) => (b.chrom != c, ((g.start - ps) - (b.ts - b.qs - pt)).abs()),
        }
    };
    let nw: Vec<i64> = bl.iter().map(|b| node_w(b, &exr[b.rev as usize])).collect();
    type Best = (i64, (bool, i64), Option<usize>);
    let mut best: Vec<Option<Best>> = vec![None; bl.len()];
    for &h in &heads {
        let b = bl[h];
        best[h] = Some((edge_w(None, Some(b), &exr[b.rev as usize], qlen) + nw[h], syn(b), None));
    }
    let mut order: Vec<usize> = (0..bl.len()).collect();
    order.sort_by_key(|&i| bl[i].qe);
    let mut end: Option<Best> = None;
    for &i in &order {
        let Some((c, s, _)) = best[i] else { continue };
        let ex_i = &exr[bl[i].rev as usize];
        if succ[i].is_empty() {
            let cand = (c + edge_w(Some(bl[i]), None, ex_i, qlen), s, Some(i));
            if end.map_or(true, |e| (cand.0, cand.1) < (e.0, e.1)) {
                end = Some(cand);
            }
        }
        for &j in &succ[i] {
            let cand = (c + edge_w(Some(bl[i]), Some(bl[j]), ex_i, qlen) + nw[j], s, Some(i));
            if best[j].map_or(true, |b| (cand.0, cand.1) < (b.0, b.1)) {
                best[j] = Some(cand);
            }
        }
    }
    let mut path = Vec::new();
    let mut i = end.unwrap().2;
    while let Some(k) = i {
        path.push(k);
        i = best[k].unwrap().2;
    }
    let mut path: Vec<Block> = path.into_iter().rev().map(|k| bl[k].clone()).collect();
    for n in 1..path.len() {
        // trim_path_boundaries
        let ov = (path[n - 1].qe - path[n].qs + 1).max(0);
        path[n].qs += ov;
        path[n].ts += ov;
    }
    path
}

/// Liftoff convert_all_children_coords -> ({leaf: (start, end)} 1-based, coverage, identity)
fn lift_leaves(gff: &Gff, gi: usize, path: &[Block]) -> (BTreeMap<usize, (i64, i64)>, f64, f64) {
    let g = &gff.feats[gi];
    let rev = path[0].rev;
    let (mut total, mut mis, mut ins, mut dele) = (0i64, 0i64, 0i64, 0i64);
    let mut out = BTreeMap::new();
    let conv = |r: i64| {
        let (mut t, mut k) = (0, 0);
        for (n, b) in path.iter().enumerate() {
            if b.qs <= r && r <= b.qe {
                t = b.ts + r - b.qs;
                k = n;
            }
        }
        (t, k)
    };
    for &li in &gff.leaves[&gi] {
        let leaf = &gff.feats[li];
        let len = leaf.end - leaf.start + 1;
        total += len;
        let (x, y) = (rel(g, leaf.start, rev), rel(g, leaf.end, rev));
        let (rs, re) = (x.min(y), x.max(y));
        let mut ns = -1;
        for b in path {
            if rs <= b.qe {
                ns = if rs >= b.qs { rs } else if b.qs < re { b.qs } else { -1 };
                break;
            }
        }
        let mut ne = -1;
        let mut broke = false;
        for (n, b) in path.iter().enumerate() {
            if re <= b.qe {
                if re >= b.qs {
                    ne = re;
                } else if n > 0 && path[n - 1].qe > rs {
                    ne = path[n - 1].qe;
                }
                broke = true;
                break;
            }
        }
        if !broke {
            let last = path.last().unwrap();
            if last.qe < re && last.qe > rs {
                ne = last.qe;
            }
        }
        if ns == -1 || ne == -1 {
            dele += len;
            continue;
        }
        let ((ts, ks), (te, ke)) = (conv(ns), conv(ne));
        for n in ks + 1..=ke {
            dele += path[n].qs - path[n - 1].qe - 1;
            ins += path[n].ts - path[n - 1].te - 1;
        }
        dele += (ns - rs) + (re - ne);
        mis += path.iter().map(|b| b.mm.iter().filter(|&&m| rs <= m && m <= re).count() as i64).sum::<i64>();
        out.insert(li, (ts.min(te) + 1, ts.max(te) + 1));
    }
    let alen = total + ins;
    (out, (total - dele) as f64 / total as f64, (alen - ins - mis - dele) as f64 / alen as f64)
}

// ---------- whole run ----------
#[derive(Clone)]
struct Placed {
    chrom: u32,
    start: i64,
    end: i64,
    strand: String,
    ex: BTreeMap<usize, (i64, i64)>,
    cov: f64,
    ident: f64,
    path: Vec<Block>,
}

fn flip(s: &str) -> String {
    match s {
        "+" => "-".into(),
        "-" => "+".into(),
        o => o.into(),
    }
}

fn minimap2() -> String {
    std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".to_string())
}

fn run_mm2(args: &[&str]) -> Result<()> {
    let o = std::process::Command::new(minimap2())
        .args(args)
        .output()
        .with_context(|| format!("start {} (set RUSTLE_MINIMAP2)", minimap2()))?;
    if !o.status.success() {
        let err = String::from_utf8_lossy(&o.stderr);
        let tail: Vec<&str> = err.lines().rev().take(5).collect();
        bail!("minilift: failed: {} {}\n{}", minimap2(), args.join(" "), tail.into_iter().rev().collect::<Vec<_>>().join("\n"));
    }
    Ok(())
}

fn work_dir(keep: Option<&str>) -> Result<String> {
    let d = match keep {
        Some(k) => k.to_string(),
        None => {
            let ns = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)?.as_nanos();
            std::env::temp_dir().join(format!("minilift.{}.{ns}", std::process::id())).to_string_lossy().into_owned()
        }
    };
    std::fs::create_dir_all(&d).with_context(|| format!("create {d}"))?;
    Ok(d)
}

/// Liftoff: each gene's span cut from SOURCE (flank 0) and aligned to TARGET on its own
fn gene_blocks(gff: &Gff, src_fa: &str, tgt_fa: &str, threads: usize, d: &str, index: Option<&str>, names: &mut Names) -> Result<HashMap<String, Vec<Block>>> {
    let fa = IndexedFasta::open(src_fa).with_context(|| format!("open {src_fa} (needs a current .fai: samtools faidx)"))?;
    let path = format!("{d}/genes.fa");
    let mut w = std::io::BufWriter::new(std::fs::File::create(&path)?);
    for &gi in &gff.genes {
        let g = &gff.feats[gi];
        let s = fa.fetch(&g.chrom, g.start - 1, g.end).with_context(|| format!("{src_fa} has no contig {}", g.chrom))?;
        if s.is_empty() {
            bail!("{src_fa}: empty sequence for gene {} at {}:{}-{}", g.id.as_ref().unwrap(), g.chrom, g.start, g.end);
        }
        writeln!(w, ">{}", g.id.as_ref().unwrap())?;
        w.write_all(&s)?;
        writeln!(w)?;
    }
    w.flush()?;
    drop(w);
    let t = threads.to_string();
    if let Some(ix) = index {
        if !std::path::Path::new(ix).exists() {
            // index build is ~80 % of a whole-genome run: build once, reuse
            let tmp = format!("{ix}.tmp.{}", std::process::id());
            run_mm2(&["-t", &t, "-d", &tmp, tgt_fa])?;
            std::fs::rename(&tmp, ix)?;
        }
    }
    let paf = format!("{d}/genes.paf");
    let mut args: Vec<&str> = vec!["-t", &t, "-o", &paf];
    args.extend(MM2);
    args.extend([index.unwrap_or(tgt_fa), path.as_str()]);
    run_mm2(&args)?;
    paf_blocks(&paf, false, names)
}

struct LiftArgs<'a> {
    src_fa: Option<&'a str>,
    gff: &'a str,
    tgt_fa: Option<&'a str>,
    out: &'a str,
    threads: usize,
    min_cov: f64,
    min_id: f64,
    keep: Option<&'a str>,
    wga: Option<&'a str>,
    index: Option<&'a str>,
    copies: Option<f64>, // copy identity; None = copies mode off
    psv: Option<&'a str>,
    all_columns: bool,
}

fn lift(a: LiftArgs) -> Result<usize> {
    let gff = read_gff3(a.gff)?;
    if gff.genes.is_empty() {
        bail!("minilift: no top-level features with ID in {}", a.gff);
    }
    let d = work_dir(a.keep)?;
    let mut names = Names::default();
    let blocks = match a.wga {
        Some(w) => transmap_blocks(&gff, w, &mut names)?,
        None => gene_blocks(&gff, a.src_fa.unwrap(), a.tgt_fa.unwrap(), a.threads, &d, a.index, &mut names)?,
    };
    let empty = Vec::new();
    let id = |gi: usize| gff.feats[gi].id.as_deref().unwrap();
    let place = |gi: usize, prev: Prev, banned: &HashSet<usize>| -> Option<Placed> {
        let bl: Vec<&Block> = blocks.get(id(gi)).unwrap_or(&empty).iter().filter(|b| !banned.contains(&b.aln)).collect();
        let path = best_path(&gff, gi, &bl, prev);
        if path.is_empty() {
            return None;
        }
        let (ex, cov, ident) = lift_leaves(&gff, gi, &path);
        if ex.is_empty() || cov < a.min_cov || ident < a.min_id {
            return None;
        }
        let g = &gff.feats[gi];
        Some(Placed {
            chrom: path[0].chrom,
            start: ex.values().map(|x| x.0).min().unwrap(),
            end: ex.values().map(|x| x.1).max().unwrap(),
            strand: if path[0].rev { flip(&g.strand) } else { g.strand.clone() },
            ex,
            cov,
            ident,
            path,
        })
    };
    let mut order = gff.genes.clone();
    order.sort_by(|&x, &y| (&gff.feats[x].chrom, gff.feats[x].start).cmp(&(&gff.feats[y].chrom, gff.feats[y].start)));
    let gid: HashMap<&str, usize> = gff.genes.iter().map(|&g| (id(g), g)).collect();
    let mut res: IndexMap<String, Placed> = IndexMap::new();
    let mut prev: Prev = None;
    let none = HashSet::new();
    for &g in &order {
        if let Some(p) = place(g, prev, &none) {
            prev = Some((p.chrom, p.start - 1, gff.feats[g].start)); // Liftoff: previous lifted gene's target / source start
            res.insert(id(g).to_string(), p);
        }
    }
    let src_overlap = |x: &str, y: &str| {
        let (a, b) = (&gff.feats[gid[x]], &gff.feats[gid[y]]);
        a.chrom == b.chrom && a.strand == b.strand && a.end.min(b.end) >= a.start.max(b.start)
    };
    // (chrom, start, end, strand) of a candidate against every placed gene, in placement order
    let clashes = |res: &IndexMap<String, Placed>, i: &str, p: (u32, i64, i64, &str), frac: f64| -> Vec<String> {
        let mut out = Vec::new();
        for (j, q) in res {
            if j == i || q.chrom != p.0 || q.strand != p.3 || src_overlap(i, j) {
                continue;
            }
            let o = p.2.min(q.end) - p.1.max(q.start) + 1;
            if o > 0 && o as f64 / ((p.2 - p.1).min(q.end - q.start) + 1) as f64 > frac {
                out.push(j.clone());
            }
        }
        out
    };
    let key = |p: &Placed| (p.chrom, p.start, p.end, p.strand.clone());
    let mut tries: HashMap<String, usize> = HashMap::new();
    let mut todo: BTreeSet<String> = res
        .iter()
        .filter(|(i, p)| { let k = key(p); !clashes(&res, i, (k.0, k.1, k.2, &k.3), MAX_OVERLAP).is_empty() })
        .map(|(i, _)| i.clone())
        .collect();
    while !todo.is_empty() {
        let mut loser: BTreeSet<String> = BTreeSet::new();
        for i in &todo {
            let Some(a) = res.get(i) else { continue };
            let k = key(a);
            for j in clashes(&res, i, (k.0, k.1, k.2, &k.3), MAX_OVERLAP) {
                let b = &res[&j];
                let better = (a.ident, -(a.end - a.start)).partial_cmp(&(b.ident, -(b.end - b.start))) == Some(std::cmp::Ordering::Greater);
                loser.insert(if better { j } else { i.clone() });
            }
        }
        todo.clear();
        for i in loser {
            let p_old = res.shift_remove(&i);
            let t = tries.entry(i.clone()).or_default();
            *t += 1;
            if p_old.is_none() || *t > 10 {
                continue;
            }
            let g = gid[i.as_str()];
            let gs = &gff.feats[g].strand;
            let mut spans: IndexMap<usize, (u32, i64, i64, String)> = IndexMap::new(); // Liftoff: drop whole alignments touching a placed gene
            for b in blocks.get(&i).unwrap_or(&empty) {
                let s = spans.entry(b.aln).or_insert_with(|| (b.chrom, b.ts + 1, b.te + 1, if b.rev { flip(gs) } else { gs.clone() }));
                s.1 = s.1.min(b.ts + 1);
                s.2 = s.2.max(b.te + 1);
            }
            let banned: HashSet<usize> =
                spans.iter().filter(|(_, s)| !clashes(&res, &i, (s.0, s.1, s.2, &s.3), 0.0).is_empty()).map(|(n, _)| *n).collect();
            if let Some(p) = place(g, None, &banned) {
                res.insert(i.clone(), p);
                todo.insert(i);
            }
        }
    }
    // copies: every other alignment that alone reaches coverage and the copy identity
    let mut copies: HashMap<String, Vec<(Placed, Vec<String>)>> = HashMap::new();
    if let Some(copy_id) = a.copies {
        for &g in &order {
            let Some(p0) = res.get(id(g)) else { continue };
            let used: HashSet<usize> = p0.path.iter().map(|b| b.aln).collect();
            let mut by_aln: BTreeMap<usize, Vec<&Block>> = BTreeMap::new();
            for b in blocks.get(id(g)).unwrap_or(&empty) {
                if !used.contains(&b.aln) {
                    by_aln.entry(b.aln).or_default().push(b);
                }
            }
            let mut cand: Vec<Placed> = Vec::new();
            for bl in by_aln.values() {
                let path = best_path(&gff, g, bl, None);
                if path.is_empty() {
                    continue;
                }
                let (ex, cov, ident) = lift_leaves(&gff, g, &path);
                if ex.is_empty() || cov < a.min_cov || ident < copy_id {
                    continue;
                }
                let gs = &gff.feats[g].strand;
                cand.push(Placed {
                    chrom: path[0].chrom,
                    start: ex.values().map(|x| x.0).min().unwrap(),
                    end: ex.values().map(|x| x.1).max().unwrap(),
                    strand: if path[0].rev { flip(gs) } else { gs.clone() },
                    ex,
                    cov,
                    ident,
                    path,
                });
            }
            cand.sort_by(|x, y| y.ident.partial_cmp(&x.ident).unwrap().then(x.path[0].aln.cmp(&y.path[0].aln)));
            let hit = |x: &Placed, y: &Placed| x.chrom == y.chrom && x.strand == y.strand && x.end.min(y.end) >= x.start.max(y.start);
            let mut kept: Vec<(Placed, Vec<String>)> = Vec::new();
            for c in cand {
                if hit(&c, p0) || kept.iter().any(|(k, _)| hit(&c, k)) {
                    continue;
                }
                let over: Vec<String> = res.iter().filter(|(j, q)| j.as_str() != id(g) && hit(&c, q)).map(|(j, _)| j.clone()).collect();
                kept.push((c, over));
            }
            if !kept.is_empty() {
                copies.insert(id(g).to_string(), kept);
            }
        }
    }
    // write
    let src = if a.wga.is_some() { "minilift_tm" } else { "minilift" };
    let mut w = std::io::BufWriter::new(std::fs::File::create(a.out).with_context(|| format!("create {}", a.out))?);
    writeln!(w, "##gff-version 3")?;
    // copy N > 0: every ID and Parent value suffixed _N
    let renamed = |attrs: &str, n: usize| -> String {
        attrs
            .split(';')
            .map(|kv| match kv.split_once('=') {
                Some((k, v)) if k == "ID" || k == "Parent" => format!("{k}={}", v.split(',').map(|x| format!("{x}_{n}")).collect::<Vec<_>>().join(",")),
                _ => kv.to_string(),
            })
            .collect::<Vec<_>>()
            .join(";")
    };
    for &g in &order {
        let Some(p0) = res.get(id(g)) else { continue };
        let mut all: Vec<(&Placed, usize, &[String])> = vec![(p0, 0, &[])];
        for (n, (c, over)) in copies.get(id(g)).map(|v| v.as_slice()).unwrap_or(&[]).iter().enumerate() {
            all.push((c, n + 1, over.as_slice()));
        }
        for (p, n, over) in all {
        let mut span: HashMap<usize, (i64, i64)> = HashMap::new();
        fn walk(x: usize, gff: &Gff, p: &Placed, span: &mut HashMap<usize, (i64, i64)>) -> Option<(i64, i64)> {
            if let Some(&v) = p.ex.get(&x) {
                span.insert(x, v);
                return Some(v);
            }
            let kids: Vec<usize> = gff.feats[x].id.as_ref().and_then(|id| gff.kids.get(id)).cloned().unwrap_or_default();
            let got: Vec<(i64, i64)> = kids.into_iter().filter_map(|c| walk(c, gff, p, span)).collect();
            if !got.is_empty() {
                span.insert(x, (got.iter().map(|v| v.0).min().unwrap(), got.iter().map(|v| v.1).max().unwrap()));
            }
            span.get(&x).copied()
        }
        walk(g, &gff, p, &mut span);
        let mut lines = vec![g];
        lines.extend(feats_of(&gff, g));
        lines[1..].sort();
        for x in lines {
            let Some(&(s, e)) = span.get(&x) else { continue };
            let f = &gff.feats[x];
            let base = if n > 0 { renamed(&f.attrs, n) } else { f.attrs.clone() };
            let mut attrs = if x == g { format!("{base};coverage={:.3};sequence_ID={:.3}", p.cov, p.ident) } else { base };
            if x == g && a.copies.is_some() {
                attrs += &format!(";extra_copy_number={n};copy_num_ID={}_{n}", id(g));
                if !over.is_empty() {
                    attrs += &format!(";copy_overlaps={}", over.join(","));
                }
            }
            writeln!(w, "{}\t{src}\t{}\t{s}\t{e}\t.\t{}\t{}\t{attrs}", names.names[p.chrom as usize], f.ty, p.strand, f.phase)?;
        }
        }
    }
    w.flush()?;
    if let Some(psv_out) = a.psv {
        let (sf, tf) = (a.src_fa.context("psv needs the source FASTA")?, a.tgt_fa.context("psv needs the target FASTA")?);
        let (sfa, tfa) = (IndexedFasta::open(sf).with_context(|| format!("open {sf}"))?, IndexedFasta::open(tf).with_context(|| format!("open {tf}"))?);
        let mut rows = std::io::BufWriter::new(std::fs::File::create(psv_out).with_context(|| format!("create {psv_out}"))?);
        let mut per = std::io::BufWriter::new(std::fs::File::create(format!("{psv_out}.copies.tsv"))?);
        writeln!(rows, "family\tsource_pos\tsource_base\tlabel\tdiagnostic_copies\tcopies")?;
        writeln!(per, "family\tcopy\tplace\tidentity\texon_bases\tpsv\tdiagnostic")?;
        for &g in &order {
            let (Some(p0), Some(cs)) = (res.get(id(g)), copies.get(id(g))) else { continue };
            let all: Vec<&Placed> = std::iter::once(p0).chain(cs.iter().map(|(c, _)| c)).collect();
            psv_rows(&gff, g, &all, &sfa, &tfa, &names, a.all_columns, &mut rows, &mut per)?;
        }
        rows.flush()?;
        per.flush()?;
    }
    let unmapped: Vec<&str> = gff.genes.iter().map(|&g| id(g)).filter(|g| !res.contains_key(*g)).collect();
    let mut u = std::fs::File::create(format!("{}.unmapped.txt", a.out))?;
    for g in &unmapped {
        writeln!(u, "{g}")?;
    }
    if a.keep.is_none() {
        std::fs::remove_dir_all(&d).ok(); // gene spans + PAF of the whole annotation: not left in $TMPDIR
        eprintln!("minilift: {} of {} genes lifted, {} unmapped", res.len(), gff.genes.len(), unmapped.len());
    } else {
        eprintln!("minilift: {} of {} genes lifted, {} unmapped; intermediates in {d}", res.len(), gff.genes.len(), unmapped.len());
    }
    Ok(res.len())
}

fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        o => o,
    }
}

/// One family's PSV rows (see the module doc): every merged-exon base of the source gene, read through each copy's path.
#[allow(clippy::too_many_arguments)]
fn psv_rows(gff: &Gff, gi: usize, all: &[&Placed], sfa: &IndexedFasta, tfa: &IndexedFasta, names: &Names, all_columns: bool, rows: &mut impl Write, per: &mut impl Write) -> Result<()> {
    let g = &gff.feats[gi];
    let gid = g.id.as_deref().unwrap();
    let src = sfa.fetch(&g.chrom, g.start - 1, g.end).with_context(|| format!("source has no contig {}", g.chrom))?;
    // each copy's target stretch, fetched once
    let mut tseq: Vec<(i64, Vec<u8>)> = Vec::new();
    for p in all {
        let (lo, hi) = (p.path.iter().map(|b| b.ts).min().unwrap(), p.path.iter().map(|b| b.te).max().unwrap());
        let name = &names.names[p.chrom as usize];
        tseq.push((lo, tfa.fetch(name, lo, hi + 1).with_context(|| format!("target has no contig {name}"))?));
    }
    // copy k's base (source orientation), target position 0-based, insertion right after it
    let at = |k: usize, coord: i64| -> Option<(u8, i64, bool)> {
        let p = all[k];
        let rev = p.path[0].rev;
        let r = rel(g, coord, rev);
        let n = p.path.partition_point(|b| b.qe < r);
        let b = p.path.get(n).filter(|b| b.qs <= r)?;
        let t = b.ts + r - b.qs;
        let raw = tseq[k].1[(t - tseq[k].0) as usize].to_ascii_uppercase();
        let ins = r == b.qe && p.path.get(n + 1).is_some_and(|nb| nb.ts > b.te + 1);
        Some((if rev { comp(raw) } else { raw }, t, ins))
    };
    let k = all.len();
    let (mut bases, mut npsv, mut ndiag) = (vec![0usize; k], vec![0usize; k], vec![0usize; k]);
    for (s, e) in merged(&gff.feats, &gff.leaves[&gi]) {
        // only the gene span is aligned: annotation exons reaching past it (3 CAT genes of row 2436's panel) have no copy bases there
        for coord in s.max(g.start)..=e.min(g.end) {
            let got: Vec<Option<(u8, i64, bool)>> = (0..k).map(|c| at(c, coord)).collect();
            for (c, x) in got.iter().enumerate() {
                bases[c] += x.is_some() as usize;
            }
            let label;
            let mut diag: Vec<usize> = Vec::new();
            if got.iter().any(|x| x.is_none() || x.unwrap().2) {
                label = "INDEL";
            } else if got.iter().any(|x| !b"ACGT".contains(&x.unwrap().0)) {
                label = "N";
            } else {
                let b: Vec<u8> = got.iter().map(|x| x.unwrap().0).collect();
                if b.iter().all(|&x| x == b[0]) {
                    if !all_columns {
                        continue;
                    }
                    label = "SAME";
                } else {
                diag = (0..k).filter(|&c| b.iter().filter(|&&x| x == b[c]).count() == 1).collect();
                for c in 0..k {
                    if b.iter().any(|&x| x != b[c]) {
                        npsv[c] += 1;
                    }
                }
                for &c in &diag {
                    ndiag[c] += 1;
                }
                // all copies but one share a base (two copies: every PSV)
                label = if diag.len() == 2 && k == 2 || diag.len() == 1 && b.iter().filter(|&&x| x != b[diag[0]]).all(|&x| x == b[(diag[0] + 1) % k]) { "DIAGNOSTIC" } else { "PSV" };
                }
            }
            let cols: Vec<String> = got
                .iter()
                .enumerate()
                .map(|(c, x)| match x {
                    Some((b, t, _)) => format!("{c}:{}:{}:{}:{}", names.names[all[c].chrom as usize], t + 1, all[c].strand, *b as char),
                    None => format!("{c}:-:-:{}:-", all[c].strand),
                })
                .collect();
            let d: Vec<String> = diag.iter().map(|c| c.to_string()).collect();
            let sb = src[(coord - g.start) as usize].to_ascii_uppercase() as char;
            writeln!(rows, "{gid}\t{}:{coord}\t{sb}\t{label}\t{}\t{}", g.chrom, if d.is_empty() { "-".into() } else { d.join(",") }, cols.join(","))?;
        }
    }
    for c in 0..k {
        let p = all[c];
        writeln!(per, "{gid}\t{c}\t{}:{}-{}{}\t{:.4}\t{}\t{}\t{}", names.names[p.chrom as usize], p.start, p.end, p.strand, p.ident, bases[c], npsv[c], ndiag[c])?;
    }
    Ok(())
}

fn feats_of(gff: &Gff, g: usize) -> Vec<usize> {
    let kids = |x: usize| gff.feats[x].id.as_ref().and_then(|id| gff.kids.get(id)).cloned().unwrap_or_default();
    let (mut out, mut stack) = (Vec::new(), kids(g));
    while let Some(x) = stack.pop() {
        out.push(x);
        stack.extend(kids(x));
    }
    out
}

// ---------- compare ----------
type Chains = HashMap<String, (String, i64, i64, String, HashMap<String, Vec<(i64, i64)>>)>;

fn chains(path: &str) -> Result<Chains> {
    let gff = read_gff3(path)?;
    let mut out: Chains = HashMap::new();
    for &gi in &gff.genes {
        let g = &gff.feats[gi];
        if g.attrs.contains("partial_mapping=True") || g.attrs.contains("low_identity=True") {
            continue; // Liftoff: below -a / -s
        }
        let id = g.id.clone().unwrap();
        let suffixed = id.rsplit_once('_').is_some_and(|(_, d)| !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()));
        let key = if suffixed && g.attrs.contains("extra_copy_number") { id.rsplit_once('_').unwrap().0.to_string() } else { id.clone() };
        let mut tx = HashMap::new();
        for &t in gff.kids.get(&id).map(|v| v.as_slice()).unwrap_or(&[]) {
            let tid = gff.feats[t].id.clone();
            let mut ex: Vec<(i64, i64)> = tid
                .as_ref()
                .and_then(|x| gff.kids.get(x))
                .map(|v| v.iter().filter(|&&e| gff.feats[e].ty == "exon").map(|&e| (gff.feats[e].start, gff.feats[e].end)).collect())
                .unwrap_or_default();
            ex.sort();
            if !ex.is_empty() {
                tx.insert(tid.unwrap_or_default(), ex);
            }
        }
        out.entry(key).or_insert((g.chrom.clone(), g.start, g.end, g.strand.clone(), tx));
    }
    Ok(out)
}

fn compare(a_path: &str, b_path: &str) -> Result<()> {
    let (a, b) = (chains(a_path)?, chains(b_path)?);
    let both: Vec<&String> = a.keys().filter(|k| b.contains_key(*k)).collect();
    let same: Vec<&String> = both
        .iter()
        .copied()
        .filter(|g| { let (x, y) = (&a[*g], &b[*g]); x.0 == y.0 && x.3 == y.3 && x.2.min(y.2) >= x.1.max(y.1) })
        .collect();
    let introns = |e: &[(i64, i64)]| -> Vec<(i64, i64)> { e.windows(2).map(|w| (w[0].1, w[1].0)).collect() };
    let (mut tx, mut ex_same, mut intron_same) = (0usize, 0usize, 0usize);
    for g in &same {
        for (t, ea) in &a[*g].4 {
            let Some(eb) = b[*g].4.get(t) else { continue };
            tx += 1;
            ex_same += (ea == eb) as usize;
            intron_same += (introns(ea) == introns(eb)) as usize;
        }
    }
    let r = |x: usize, y: usize| x as f64 / y.max(1) as f64;
    println!(
        "genes lifted   A {}  B {}  both {}  only A {}  only B {}",
        a.len(), b.len(), both.len(), a.len() - both.len(), b.len() - both.len()
    );
    println!("same place     {} of {} ({:.4})", same.len(), both.len(), r(same.len(), both.len()));
    println!(
        "transcripts    {tx} at the same place: identical exons {ex_same} ({:.4}), identical intron chain {intron_same} ({:.4})",
        r(ex_same, tx), r(intron_same, tx)
    );
    Ok(())
}

// ---------- self-check (needs minimap2) ----------
fn selftest() -> Result<()> {
    let mut x: u64 = 7;
    let mut seq = |n: usize| -> String {
        (0..n).map(|_| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b"ACGT"[(x % 4) as usize] as char }).collect()
    };
    let (up, e1, intr, e2, down) = (seq(3000), seq(300), seq(2000), seq(400), seq(3000));
    let src = format!("{up}{e1}{intr}{e2}{down}");
    let (s1, s2) = (up.len() as i64 + 1, (up.len() + e1.len() + intr.len()) as i64 + 1);
    let tgt = format!("{}{up}{e1}{}{}{}{e2}{down}", seq(5000), &intr[..1000], seq(50), &intr[1000..]); // 50-base insertion in the intron
    let d = work_dir(None)?;
    let fasta = |p: &str, name: &str, s: &str| -> Result<()> {
        std::fs::write(p, format!(">{name}\n{s}\n"))?;
        std::fs::write(format!("{p}.fai"), format!("{name}\t{}\t{}\t{}\t{}\n", s.len(), name.len() + 2, s.len(), s.len() + 1))?;
        Ok(())
    };
    fasta(&format!("{d}/src.fa"), "s", &src)?;
    fasta(&format!("{d}/tgt.fa"), "t", &tgt)?;
    let (e1e, e2e) = (s1 + e1.len() as i64 - 1, s2 + e2.len() as i64 - 1);
    std::fs::write(
        format!("{d}/a.gff3"),
        format!("s\tx\tgene\t{s1}\t{e2e}\t.\t+\t.\tID=G\ns\tx\tmRNA\t{s1}\t{e2e}\t.\t+\t.\tID=T;Parent=G\ns\tx\texon\t{s1}\t{e1e}\t.\t+\t.\tID=E1;Parent=T\ns\tx\texon\t{s2}\t{e2e}\t.\t+\t.\tID=E2;Parent=T\n"),
    )?;
    let exons = |p: &str| -> Vec<(i64, i64, String)> {
        let mut v: Vec<(i64, i64, String)> = std::fs::read_to_string(p).unwrap().lines()
            .map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f.len() > 8 && f[2] == "exon")
            .map(|f| (f[3].parse().unwrap(), f[4].parse().unwrap(), f[6].to_string())).collect();
        v.sort();
        v
    };
    let want = vec![(5000 + s1, 5000 + e1e, "+".to_string()), (5050 + s2, 5050 + e2e, "+".to_string())];
    let go = |wga: Option<&str>, out: &str| -> Result<usize> {
        lift(LiftArgs { src_fa: Some(&format!("{d}/src.fa")), gff: &format!("{d}/a.gff3"), tgt_fa: Some(&format!("{d}/tgt.fa")), out, threads: 1, min_cov: 0.5, min_id: 0.5, keep: Some(&d), wga, index: None, copies: None, psv: None, all_columns: false })
    };
    go(None, &format!("{d}/out.gff3"))?;
    if exons(&format!("{d}/out.gff3")) != want {
        bail!("selftest lift: {:?} != {want:?}", exons(&format!("{d}/out.gff3")));
    }
    run_mm2(&["-cx", "asm10", "--eqx", "-o", &format!("{d}/wga.paf"), &format!("{d}/tgt.fa"), &format!("{d}/src.fa")])?;
    go(Some(&format!("{d}/wga.paf")), &format!("{d}/tm.gff3"))?;
    if exons(&format!("{d}/tm.gff3")) != want {
        bail!("selftest transmap: {:?} != {want:?}", exons(&format!("{d}/tm.gff3")));
    }
    let rc: String = tgt.bytes().rev().map(|c| match c { b'A' => 'T', b'C' => 'G', b'G' => 'C', _ => 'A' }).collect();
    fasta(&format!("{d}/tgt.fa"), "t", &rc)?; // target = reverse complement: the gene must flip strand
    let t = tgt.len() as i64;
    let mut want_rc: Vec<(i64, i64, String)> = want.iter().map(|(s, e, _)| (t + 1 - e, t + 1 - s, "-".to_string())).collect();
    want_rc.sort();
    run_mm2(&["-cx", "asm10", "--eqx", "-o", &format!("{d}/wga.paf"), &format!("{d}/tgt.fa"), &format!("{d}/src.fa")])?;
    go(Some(&format!("{d}/wga.paf")), &format!("{d}/tm.gff3"))?;
    go(None, &format!("{d}/out.gff3"))?;
    for (k, p) in [("transmap", "tm"), ("lift", "out")] {
        if exons(&format!("{d}/{p}.gff3")) != want_rc {
            bail!("selftest {k}, reverse: {:?} != {want_rc:?}", exons(&format!("{d}/{p}.gff3")));
        }
    }
    // PSVs: one genome with three copies of the gene (A annotated, B forward, C reverse complement) and four planted
    // substitutions: B only, C only, B and C sharing a base (A's base is then the diagnostic one), all three different
    let region = format!("{e1}{intr}{e2}");
    let (g0, gl) = (3000i64, region.len() as i64);
    let swap = |c: u8, k: usize| -> u8 { let o: Vec<u8> = b"ACGT".iter().copied().filter(|&x| x != c).collect(); o[k] };
    let (p1, p2, p3, p4) = (50usize, 2400usize, 150usize, 2500usize);
    let (mut rb, mut rcc) = (region.clone().into_bytes(), region.clone().into_bytes());
    rb[p1] = swap(rb[p1], 0);
    rcc[p2] = swap(rcc[p2], 0);
    rb[p3] = swap(rb[p3], 1);
    rcc[p3] = rb[p3];
    rb[p4] = swap(rb[p4], 0);
    rcc[p4] = swap(rcc[p4], 1);
    let (rb, rcc) = (String::from_utf8(rb)?, String::from_utf8(rcc)?);
    let rc_of = |x: &str| -> String { x.bytes().rev().map(|c| comp(c) as char).collect() };
    let (f1, f2, f3, f4) = (seq(3000), seq(3000), seq(3000), seq(3000));
    let genome = format!("{f1}{region}{f2}{rb}{f3}{}{f4}", rc_of(&rcc));
    let (b0, c0) = (g0 + gl + 3000, g0 + 2 * gl + 6000);
    fasta(&format!("{d}/three.fa"), "c", &genome)?;
    let (a1, a2) = (g0 + 1, g0 + gl);
    std::fs::write(
        format!("{d}/three.gff3"),
        format!("c\tx\tgene\t{a1}\t{a2}\t.\t+\t.\tID=G\nc\tx\tmRNA\t{a1}\t{a2}\t.\t+\t.\tID=T;Parent=G\nc\tx\texon\t{a1}\t{}\t.\t+\t.\tID=E1;Parent=T\nc\tx\texon\t{}\t{a2}\t.\t+\t.\tID=E2;Parent=T\n",
            g0 + e1.len() as i64, g0 + (e1.len() + intr.len()) as i64 + 1),
    )?;
    let three = format!("{d}/three.fa");
    lift(LiftArgs { src_fa: Some(&three), gff: &format!("{d}/three.gff3"), tgt_fa: Some(&three), out: &format!("{d}/three.out.gff3"), threads: 1, min_cov: 0.5, min_id: 0.5, keep: Some(&d), wga: None, index: None, copies: Some(0.9), psv: Some(&format!("{d}/three.psv.tsv")), all_columns: false })?;
    let place = |pos: i64| -> char { if pos > c0 { 'C' } else if pos > b0 { 'B' } else { 'A' } };
    let mut got: Vec<(i64, String, String)> = Vec::new();
    for l in std::fs::read_to_string(format!("{d}/three.psv.tsv"))?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        let pos: i64 = f[1].rsplit(':').next().unwrap().parse()?;
        let at: Vec<i64> = f[5].split(',').map(|c| c.split(':').nth(2).unwrap().parse().unwrap()).collect();
        let mut diag: Vec<char> = if f[4] == "-" { vec![] } else { f[4].split(',').map(|c| place(at[c.parse::<usize>().unwrap()])).collect() };
        diag.sort();
        got.push((pos - g0 - 1, f[3].to_string(), diag.into_iter().collect()));
    }
    got.sort();
    let mut want = vec![
        (p1 as i64, "DIAGNOSTIC".to_string(), "B".to_string()),
        (p2 as i64, "DIAGNOSTIC".to_string(), "C".to_string()),
        (p3 as i64, "DIAGNOSTIC".to_string(), "A".to_string()),
        (p4 as i64, "PSV".to_string(), "ABC".to_string()),
    ];
    want.sort();
    if got != want {
        bail!("selftest psv: {got:?} != {want:?}");
    }
    let copies_txt = std::fs::read_to_string(format!("{d}/three.psv.tsv.copies.tsv"))?;
    if copies_txt.lines().count() != 4 {
        bail!("selftest psv: expected three copies, got\n{copies_txt}");
    }
    std::fs::remove_dir_all(&d).ok();
    println!("minilift selftest: OK (lift and transmap, both strands; psv: 4 planted PSVs of 3 copies found, none extra)");
    Ok(())
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Lift { source, gff, target, out, threads, min_cov, min_id, index, keep, copies, copy_id } => {
            let copies = copies.then_some(copy_id);
            lift(LiftArgs { src_fa: Some(&source), gff: &gff, tgt_fa: Some(&target), out: &out, threads, min_cov, min_id, keep: keep.as_deref(), wga: None, index: index.as_deref(), copies, psv: None, all_columns: false })?;
        }
        Cmd::Psv { source, gff, target, out, psv, threads, min_cov, min_id, copy_id, index, keep, all_columns } => {
            lift(LiftArgs { src_fa: Some(&source), gff: &gff, tgt_fa: Some(&target), out: &out, threads, min_cov, min_id, keep: keep.as_deref(), wga: None, index: index.as_deref(), copies: Some(copy_id), psv: Some(&psv), all_columns })?;
        }
        Cmd::Transmap { gff, paf, out, min_cov, min_id } => {
            lift(LiftArgs { src_fa: None, gff: &gff, tgt_fa: None, out: &out, threads: 1, min_cov, min_id, keep: None, wga: Some(&paf), index: None, copies: None, psv: None, all_columns: false })?;
        }
        Cmd::Compare { a, b } => compare(&a, &b)?,
        Cmd::Selftest => selftest()?,
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gff_two_exons() -> Gff {
        let f = |ty: &str, s: i64, e: i64, id: &str, parent: Option<&str>| Feat {
            chrom: "s".into(), ty: ty.into(), start: s, end: e, strand: "+".into(), phase: ".".into(), attrs: String::new(),
            id: Some(id.into()), parent: parent.map(String::from),
        };
        let feats = vec![f("gene", 101, 1000, "G", None), f("mRNA", 101, 1000, "T", Some("G")), f("exon", 101, 200, "E1", Some("T")), f("exon", 901, 1000, "E2", Some("T"))];
        let mut kids = HashMap::new();
        kids.insert("G".to_string(), vec![1]);
        kids.insert("T".to_string(), vec![2, 3]);
        let mut leaves = HashMap::new();
        leaves.insert(0, vec![3, 2]);
        Gff { feats, kids, genes: vec![0], leaves }
    }

    /// Gene of 900 bases, exons at query 0-99 and 800-899; one alignment with a 50-base target gap in the intron and one
    /// mismatch in exon 2: exon 2 moves by 50, coverage 1, identity 199/200.
    #[test]
    fn path_and_lift_move_exons_through_a_gap() {
        let gff = gff_two_exons();
        let b1 = Block { aln: 1, chrom: 0, rev: false, qs: 0, qe: 399, ts: 1000, te: 1399, mm: vec![] };
        let b2 = Block { aln: 1, chrom: 0, rev: false, qs: 400, qe: 899, ts: 1450, te: 1949, mm: vec![850] };
        let path = best_path(&gff, 0, &[&b1, &b2], None);
        let (ex, cov, ident) = lift_leaves(&gff, 0, &path);
        assert_eq!(ex[&2], (1001, 1100));
        assert_eq!(ex[&3], (1851, 1950));
        assert_eq!(cov, 1.0);
        assert_eq!(ident, 199.0 / 200.0);
    }

    /// Two alignments cover the gene equally well; the one where the previous gene predicts wins the tie.
    #[test]
    fn synteny_breaks_ties() {
        let gff = gff_two_exons();
        let far = Block { aln: 1, chrom: 0, rev: false, qs: 0, qe: 899, ts: 900_000, te: 900_899, mm: vec![] };
        let near = Block { aln: 2, chrom: 0, rev: false, qs: 0, qe: 899, ts: 10_000, te: 10_899, mm: vec![] };
        // previous gene: source start 1 lifted to target 9,899 -> this gene (source 101) expected at 9,999
        let path = best_path(&gff, 0, &[&far, &near], Some((0, 9_899, 1)));
        assert_eq!(path[0].aln, 2);
        let path = best_path(&gff, 0, &[&near, &far], Some((0, 899_899, 1)));
        assert_eq!(path[0].aln, 1);
    }

    /// Two copies of a 10-base one-exon gene: copy 0 forward, copy 1 reverse with one substitution and one target
    /// insertion. Rows: the substitution (DIAGNOSTIC for both) and the insertion's anchor base (INDEL); bases are read
    /// in the source gene's orientation.
    #[test]
    fn psv_rows_read_reverse_copies_and_flag_indels() {
        let dir = std::env::temp_dir().join(format!("minilift_psv_test.{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = |name: &str, seq: &str| -> IndexedFasta {
            let p = dir.join(format!("{name}.fa"));
            std::fs::write(&p, format!(">{name}\n{seq}\n")).unwrap();
            std::fs::write(dir.join(format!("{name}.fa.fai")), format!("{name}\t{}\t{}\t{}\t{}\n", seq.len(), name.len() + 2, seq.len(), seq.len() + 1)).unwrap();
            IndexedFasta::open(p.to_str().unwrap()).unwrap()
        };
        let src = fa("s", "ACGTACGTAA");
        // target: copy 0 = source at 0-9; copy 1 = reverse complement of the source with A->G at source position 3
        // (source T at offset 3 -> copy base C, complement G on the target) and one inserted base after source offset 6
        let s_seq = b"ACGTACGTAA";
        let mut c1: Vec<u8> = s_seq.to_vec();
        c1[3] = b'C';
        let mut c1_ins = c1[..7].to_vec();
        c1_ins.push(b'G');
        c1_ins.extend_from_slice(&c1[7..]);
        let rc: String = c1_ins.iter().rev().map(|&c| comp(c) as char).collect();
        let tgt = fa("t", &format!("ACGTACGTAA{rc}"));
        let f = |ty: &str, id: &str, parent: Option<&str>| Feat {
            chrom: "s".into(), ty: ty.into(), start: 1, end: 10, strand: "+".into(), phase: ".".into(), attrs: String::new(),
            id: Some(id.into()), parent: parent.map(String::from),
        };
        let mut kids = HashMap::new();
        kids.insert("G".to_string(), vec![1]);
        let mut leaves = HashMap::new();
        leaves.insert(0, vec![1]);
        let gff = Gff { feats: vec![f("gene", "G", None), f("exon", "E", Some("G"))], kids, genes: vec![0], leaves };
        let mut names = Names::default();
        let t = names.id("t");
        let blk = |rev, qs, qe, ts, te| Block { aln: 1, chrom: t, rev, qs, qe, ts, te, mm: vec![] };
        let pl = |path: Vec<Block>, strand: &str| Placed { chrom: t, start: 1, end: 1, strand: strand.into(), ex: BTreeMap::new(), cov: 1.0, ident: 1.0, path };
        // reverse copy in oriented query coords r = end - coord: source offsets 9..7 -> r 0..2 at target 10..12,
        // inserted base at 13, source offsets 6..0 -> r 3..9 at target 14..20
        let copies = [pl(vec![blk(false, 0, 9, 0, 9)], "+"), pl(vec![blk(true, 0, 2, 10, 12), blk(true, 3, 9, 14, 20)], "-")];
        let all: Vec<&Placed> = copies.iter().collect();
        let (mut rows, mut per) = (Vec::new(), Vec::new());
        psv_rows(&gff, 0, &all, &src, &tgt, &names, false, &mut rows, &mut per).unwrap();
        let rows = String::from_utf8(rows).unwrap();
        let got: Vec<(String, String, String)> = rows.lines().map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[1].into(), f[3].into(), f[4].into()) }).collect();
        // r = 3 is the first base after the insertion; the anchor with the insertion right after it is r = 2 = source offset 7
        assert_eq!(got, vec![("s:4".into(), "DIAGNOSTIC".into(), "0,1".into()), ("s:8".into(), "INDEL".into(), "-".into())]);
        assert!(rows.contains("1:t:"), "{rows}");
        let per = String::from_utf8(per).unwrap();
        assert!(per.lines().all(|l| l.ends_with("\t10\t1\t1")), "{per}");
    }

    #[test]
    fn paf_blocks_split_at_indels_and_record_mismatches() {
        let dir = std::env::temp_dir().join(format!("minilift_test.{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("x.paf");
        std::fs::write(&p, "G\t100\t0\t100\t+\tT\t1000\t500\t605\t95\t105\t60\tcg:Z:40=1X9=5D50=\n").unwrap();
        let mut n = Names::default();
        let b = paf_blocks(p.to_str().unwrap(), false, &mut n).unwrap();
        let g = &b["G"];
        assert_eq!(g.len(), 2);
        assert_eq!((g[0].qs, g[0].qe, g[0].ts, g[0].te, g[0].mm.clone()), (0, 49, 500, 549, vec![40]));
        assert_eq!((g[1].qs, g[1].qe, g[1].ts, g[1].te), (50, 99, 555, 604));
    }
}

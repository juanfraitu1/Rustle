//! `annot_utils xlift lift | compare | merge`: tools/xlift.py in Rust (register 2551), same bytes. The script stays the
//! readable reference, documents the rules and keeps `graphs`; this file follows it function by function (same names).
//! Python orders that matter: transcripts in file order (dicts), sums of read counts in that order, the first
//! transcript on a tie of reads (`max`), `x in '+-'` is a substring test (an empty strand passes).
use anyhow::{bail, Context, Result};
use clap::Subcommand;
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::genome::IndexedFasta;
use rustle::{put_file, quoted, read_text};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::process::{Command, Stdio};

const E0: f64 = 8.0;
const BIN: i64 = 50000;
const WINDOW: u64 = 8_000_000; // BAM pass: contig pieces read in parallel

#[derive(Subcommand)]
pub enum Cmd {
    /// A's transcripts in B's coordinates: OUT.lifted.gtf, OUT.lift.tsv, OUT.lift.introns.tsv (--copies: OUT.copies.*)
    Lift {
        a_gtf: String,
        a_fa: String,
        b_fa: String,
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        #[arg(long)]
        index: Option<String>,
        /// folder of the minilift binary (else beside this binary, else on PATH)
        #[arg(long)]
        bin: Option<String>,
        #[arg(long)]
        copies: bool,
    },
    /// After lift: OUT.xcmp.junctions.tsv, OUT.xcmp.transcripts.tsv, OUT.xcmp.summary.tsv
    Compare {
        out: String,
        b_gtf: String,
        #[arg(long)]
        bam: Option<String>,
        /// A.gtf,A.fa,B.fa (minimap2 on PATH)
        #[arg(long)]
        boundary: Option<String>,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// OUT.estimate.gtf from the lifts PREFIX... to one genome
    Merge {
        out: String,
        #[arg(required = true)]
        prefixes: Vec<String>,
        #[arg(long, default_value_t = 1)]
        min: usize,
    },
    /// = tools/pan_junctions.py union: OUT.gtf = human chains + the ape chains of the lifts TAG=PREFIX...
    PanUnion { out: String, hsa: String, lifts: Vec<String> },
    /// = tools/pan_junctions.py table: ./pan.junctions.tsv + summary, from the union's compares TAG=PREFIX...
    PanTable { union_gtf: String, cmps: Vec<String> },
}

pub fn run(cmd: Cmd) -> Result<()> {
    match cmd {
        Cmd::Lift { a_gtf, a_fa, b_fa, out, threads, index, bin, copies } => lift(&a_gtf, &a_fa, &b_fa, &out, threads, index.as_deref(), bin.as_deref(), copies),
        Cmd::Compare { out, b_gtf, bam, boundary, threads } => {
            let b: Option<Vec<&str>> = boundary.as_deref().filter(|b| !b.is_empty()).map(|b| b.split(',').collect());
            if b.as_ref().is_some_and(|b| b.len() != 3) {
                bail!("--boundary takes A.gtf,A.fa,B.fa");
            }
            compare(&out, &b_gtf, bam.as_deref(), threads, b.as_deref())
        }
        Cmd::Merge { out, prefixes, min } => merge(&out, &prefixes, min),
        Cmd::PanUnion { out, hsa, lifts } => pan::union(&out, &hsa, &lifts),
        Cmd::PanTable { union_gtf, cmps } => pan::table(&union_gtf, &cmps),
    }
}

#[path = "xlift_pan.rs"]
mod pan;

type Iv = (i64, i64);

#[derive(Clone, Debug, Default)]
struct Tx {
    c: String,
    strand: String,
    gene: String,
    reads: f64,
    attrs: String,
    ex: Vec<Iv>,
}

/// `x in '+-'`
fn pm(s: &str) -> bool {
    "+-".contains(s)
}

/// Python's format(v, 'g'); Rust's exponent formatting rounds the exact value half to even, as Python does
fn g(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return if v == 0.0 { "0".into() } else { format!("{v}").to_lowercase() };
    }
    let e = format!("{v:.5e}");
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i64 = exp.parse().unwrap();
    let strip = |s: &str| if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() };
    if (-4..6).contains(&exp) {
        strip(&format!("{:.*}", (5 - exp) as usize, v))
    } else {
        format!("{}e{}{:02}", strip(mant), if exp < 0 { '-' } else { '+' }, exp.abs())
    }
}

fn int(s: &str) -> Result<i64> {
    rustle::int(s)
}

/// transcript -> Tx (exons 0-based half-open, sorted), in file order; transcripts without an exon line are left out
fn read_gtf(p: &str) -> Result<IndexMap<String, Tx>> {
    let mut t: IndexMap<String, Tx> = IndexMap::new();
    for l in read_text(p)?.split('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !(f[2] == "transcript" || f[2] == "exon") {
            continue;
        }
        let Some(id) = quoted(f[8], "transcript_id \"") else { continue };
        let x = t.entry(id.to_string()).or_insert_with(|| Tx { c: f[0].into(), strand: f[6].into(), gene: id.into(), reads: 1.0, ..Default::default() });
        if let Some(gn) = quoted(f[8], "gene_id \"") {
            x.gene = gn.to_string();
        }
        if f[2] == "exon" {
            x.ex.push((int(f[3])? - 1, int(f[4])?));
        } else {
            x.attrs = f[8].to_string();
            if let Some(r) = quoted(f[8], "reads \"") {
                x.reads = r.trim().parse().with_context(|| format!("reads {r:?} in {p}"))?;
            }
        }
    }
    t.retain(|_, x| !x.ex.is_empty());
    t.values_mut().for_each(|x| x.ex.sort());
    Ok(t)
}

/// gene key -> transcripts; a gene id on two contigs / strands is split (GENE, GENE.2, ...)
fn genes_of(t: &IndexMap<String, Tx>) -> IndexMap<String, Vec<String>> {
    let mut gs: IndexMap<String, Vec<String>> = IndexMap::new();
    let mut place: HashMap<&str, Vec<(&str, &str)>> = HashMap::new();
    for (id, x) in t {
        let pl = place.entry(&x.gene).or_default();
        let k = (x.c.as_str(), x.strand.as_str());
        let i = pl.iter().position(|p| *p == k).unwrap_or_else(|| {
            pl.push(k);
            pl.len() - 1
        });
        gs.entry(if i == 0 { x.gene.clone() } else { format!("{}.{}", x.gene, i + 1) }).or_default().push(id.clone());
    }
    gs
}

fn introns(ex: &[Iv]) -> Vec<Iv> {
    ex.windows(2).map(|w| (w[0].1, w[1].0)).collect()
}

/// reads of the transcripts whose span contains an interval, same strand
struct Span(HashMap<String, HashMap<String, HashMap<i64, Vec<(i64, i64, f64)>>>>);

impl Span {
    fn new<'a>(t: impl Iterator<Item = &'a Tx>) -> Span {
        let mut b: HashMap<String, HashMap<String, HashMap<i64, Vec<(i64, i64, f64)>>>> = HashMap::new();
        for x in t {
            let (s, e) = (x.ex[0].0, x.ex[x.ex.len() - 1].1);
            let m = b.entry(x.c.clone()).or_default().entry(x.strand.clone()).or_default();
            for k in s.div_euclid(BIN)..=e.div_euclid(BIN) {
                m.entry(k).or_default().push((s, e, x.reads));
            }
        }
        Span(b)
    }
    fn depth(&self, c: &str, strand: &str, s: i64, e: i64) -> f64 {
        let v = self.0.get(c).and_then(|m| m.get(strand)).and_then(|m| m.get(&s.div_euclid(BIN)));
        v.map_or(0.0, |v| v.iter().filter(|x| x.0 <= s && x.1 >= e).fold(0.0, |a, x| a + x.2))
    }
}

fn fetch(fa: &IndexedFasta, c: &str, s: i64, e: i64) -> Result<Vec<u8>> {
    fa.fetch(c, s, e).with_context(|| format!("contig {c} is not in the genome (or its .fai)"))
}

/// GT / GC .. AG at intron (start0, end)
fn site(fa: &IndexedFasta, c: &str, strand: &str, s: i64, e: i64) -> Result<i64> {
    let (d, a) = (fetch(fa, c, s, s + 2)?.to_ascii_uppercase(), fetch(fa, c, e - 2, e)?.to_ascii_uppercase());
    let fwd = (d == b"GT" || d == b"GC") && a == b"AG";
    let rev = (a == b"AC" || a == b"GC") && d == b"CT";
    Ok(match strand {
        "+" => fwd,
        "-" => rev,
        _ => fwd || rev,
    } as i64)
}

fn minilift_exe(bindir: Option<&str>) -> Result<std::path::PathBuf> {
    let me = std::env::current_exe().ok().and_then(|p| p.parent().map(|d| d.to_path_buf()));
    let path = std::env::var_os("PATH").unwrap_or_default();
    let dirs = bindir.map(std::path::PathBuf::from).into_iter().chain(me).chain(std::env::split_paths(&path));
    for d in dirs {
        let p = d.join("minilift");
        if p.is_file() {
            return Ok(p);
        }
    }
    bail!("xlift: no minilift binary (--bin DIR, beside annot_utils, or on PATH)")
}

fn write(p: &str, head: &str, rows: &[String]) -> Result<()> {
    let mut s = String::with_capacity(head.len() + 1 + rows.iter().map(|r| r.len() + 1).sum::<usize>());
    for l in std::iter::once(head).chain(rows.iter().map(|r| r.as_str())) {
        s.push_str(l);
        s.push('\n');
    }
    put_file(p, &s)
}

/// numeric ids: any transcript name is safe in GFF3. -> gene id G.. per gene (in order), {T..: transcript}
fn to_gff3(t: &IndexMap<String, Tx>, gs: &IndexMap<String, Vec<String>>, path: &str) -> Result<HashMap<String, String>> {
    let (mut tid, mut s) = (HashMap::new(), String::new());
    for (n, ts) in gs.values().enumerate() {
        let x = &t[&ts[0]];
        let st = if pm(&x.strand) { x.strand.as_str() } else { "+" };
        let (lo, hi) = (ts.iter().map(|i| t[i].ex[0].0).min().unwrap() + 1, ts.iter().map(|i| t[i].ex[t[i].ex.len() - 1].1).max().unwrap());
        s += &format!("{}\txlift\tgene\t{lo}\t{hi}\t.\t{st}\t.\tID=G{n}\n", x.c);
        for i in ts {
            let (k, ex) = (format!("T{}", tid.len()), &t[i].ex);
            s += &format!("{}\txlift\ttranscript\t{}\t{}\t.\t{st}\t.\tID={k};Parent=G{n}\n", x.c, ex[0].0 + 1, ex[ex.len() - 1].1);
            for (j, (a, b)) in ex.iter().enumerate() {
                s += &format!("{}\txlift\texon\t{}\t{b}\t.\t{st}\t.\tID={k}.e{j};Parent={k}\n", x.c, a + 1);
            }
            tid.insert(k, i.clone());
        }
    }
    std::fs::write(path, s).with_context(|| format!("write {path}"))?;
    Ok(tid)
}

type Placed = (String, String, Vec<Iv>); // contig, strand, exons
type Lifted = (HashMap<String, Placed>, BTreeMap<(String, u64), Placed>, HashMap<String, (String, String)>);

/// lifted GFF3 -> {transcript: place}, extra copies (minilift --copies: ids end _N) under (transcript, N), {gene id G..: (coverage, identity)}
fn from_gff3(path: &str, tid: &HashMap<String, String>) -> Result<Lifted> {
    let (mut l, mut x, mut q): Lifted = Default::default();
    for line in read_text(path)?.split('\n') {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || line.starts_with('#') {
            continue;
        }
        let a: HashMap<&str, &str> = f[8].split(';').filter_map(|kv| kv.split_once('=')).collect();
        if f[2] == "gene" {
            let id = a.get("ID").with_context(|| format!("gene line without ID in {path}"))?;
            q.insert(id.to_string(), (a.get("coverage").unwrap_or(&"").to_string(), a.get("sequence_ID").unwrap_or(&"").to_string()));
        } else if f[2] == "exon" {
            let p = a.get("Parent").copied().unwrap_or("");
            let new = || (f[0].to_string(), f[6].to_string(), Vec::new());
            let ex = || Ok::<Iv, anyhow::Error>((int(f[3])? - 1, int(f[4])?));
            if let Some(t) = tid.get(p) {
                l.entry(t.clone()).or_insert_with(new).2.push(ex()?);
            } else if let Some((b, n)) = p.rsplit_once('_') {
                if let (Some(t), true, Ok(n)) = (tid.get(b), !n.is_empty() && n.bytes().all(|c| c.is_ascii_digit()), n.parse()) {
                    x.entry((t.clone(), n)).or_insert_with(new).2.push(ex()?);
                }
            }
        }
    }
    l.values_mut().for_each(|v| v.2.sort());
    x.values_mut().for_each(|v| v.2.sort());
    Ok((l, x, q))
}

/// re.sub(r'gene_id "[^"]+"', 'gene_id "GENE"', attrs)
fn gene_sub(s: &str, gene: &str) -> String {
    let (key, mut out, mut i) = ("gene_id \"", String::new(), 0);
    while let Some(p) = s[i..].find(key) {
        let v = i + p + key.len();
        match s[v..].find('"') {
            Some(0) => {
                out.push_str(&s[i..i + p + 1]);
                i += p + 1;
            }
            Some(n) => {
                out.push_str(&s[i..i + p]);
                out += &format!("gene_id \"{gene}\"");
                i = v + n + 1;
            }
            None => break,
        }
    }
    out + &s[i..]
}

#[allow(clippy::too_many_arguments)]
fn lift(a_gtf: &str, a_fa: &str, b_fa: &str, out: &str, threads: usize, index: Option<&str>, bindir: Option<&str>, copies: bool) -> Result<()> {
    let t = read_gtf(a_gtf)?;
    let gs = genes_of(&t);
    let gene: HashMap<&str, &str> = gs.iter().flat_map(|(gk, ts)| ts.iter().map(move |i| (i.as_str(), gk.as_str()))).collect();
    let gnum: HashMap<&str, String> = gs.keys().enumerate().map(|(n, gk)| (gk.as_str(), format!("G{n}"))).collect();
    let tid = to_gff3(&t, &gs, &format!("{out}.src.gff3"))?;
    let log = std::fs::File::create(format!("{out}.lift.log")).with_context(|| format!("create {out}.lift.log"))?;
    let mut cmd = Command::new(minilift_exe(bindir)?);
    cmd.args(["lift", a_fa, &format!("{out}.src.gff3"), b_fa, &format!("{out}.lifted.gff3"), "--threads", &threads.to_string()]);
    cmd.args(index.iter().flat_map(|i| ["--index", *i])).args(copies.then_some("--copies"));
    if !cmd.stdout(log.try_clone()?).stderr(log).status().context("run minilift")?.success() {
        bail!("xlift: minilift failed (see {out}.lift.log)");
    }
    let (l, xc, q) = from_gff3(&format!("{out}.lifted.gff3"), &tid)?;
    let open = |p: &str| IndexedFasta::open(p).with_context(|| format!("open {p} (needs a current .fai: samtools faidx)"));
    let (fa, fb) = (open(a_fa)?, open(b_fa)?);
    let span = Span::new(t.values());
    // -> B's strand, chain kept, [(A intron, B intron, site in B)]; a gene can land on the other strand
    let placed = |x: &Tx, c: &str, raw: &str, lx: &[Iv]| -> Result<(String, i64, Vec<(Iv, Iv, i64)>)> {
        let st = if pm(&x.strand) { raw } else { "." };
        let (ia, mut ib) = (introns(&x.ex), introns(lx));
        let kept = lx.len() == x.ex.len() && ib.iter().all(|(s, e)| e > s);
        if raw != if pm(&x.strand) { x.strand.as_str() } else { "+" } {
            ib.reverse(); // exon order along the genome is reversed
        }
        let pr = if kept { ia.into_iter().zip(ib).map(|(pa, pb)| Ok((pa, pb, site(&fb, c, st, pb.0, pb.1)?))).collect::<Result<_>>()? } else { Vec::new() };
        Ok((st.to_string(), kept as i64, pr))
    };
    if copies {
        let (mut s, mut crow) = (String::new(), BTreeSet::new());
        for ((id, n), (c, raw, lx)) in &xc {
            let x = &t[id];
            let (st, kept, pr) = placed(x, c, raw, lx)?;
            let gn = gene[id.as_str()];
            let sk = (kept == 1 && pr.iter().all(|p| p.2 != 0)) as i64;
            s += &format!("{c}\txlift\ttranscript\t{}\t{}\t.\t{st}\t.\tgene_id \"{gn}@{n}\"; transcript_id \"{id}@{n}\"; copy \"{n}\"; reads \"{}\"; chain_kept \"{kept}\"; sites_kept \"{sk}\";\n", lx[0].0 + 1, lx[lx.len() - 1].1, g(x.reads));
            for (a, b) in lx {
                s += &format!("{c}\txlift\texon\t{}\t{b}\t.\t{st}\t.\tgene_id \"{gn}@{n}\"; transcript_id \"{id}@{n}\";\n", a + 1);
            }
            crow.extend(pr.into_iter().map(|(pa, pb, qb)| (x.c.clone(), x.strand.clone(), pa.0, pa.1, c.clone(), st.clone(), pb.0, pb.1, qb, *n, gn.to_string())));
        }
        put_file(&format!("{out}.copies.gtf"), &s)?;
        let rows: Vec<String> = crow.iter().map(|r| format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.0, r.1, r.2, r.3, r.4, r.5, r.6, r.7, r.8, r.9, r.10)).collect();
        write(&format!("{out}.copies.introns.tsv"), "a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_b\tcopy\ta_gene", &rows)?;
    }
    type Key = (String, String, i64, i64, String, String, i64, i64);
    let mut im: BTreeMap<Key, (i64, i64, f64, f64, BTreeSet<&str>)> = BTreeMap::new();
    let (mut rows, mut s) = (Vec::new(), String::new());
    let (mut n_lifted, mut multi, mut multi_kept) = (0, 0, 0);
    for (id, x) in &t {
        let (ex, gn) = (&x.ex, gene[id.as_str()]);
        let src = format!("{}:{}-{}:{}", x.c, ex[0].0 + 1, ex[ex.len() - 1].1, x.strand);
        let sa: Vec<i64> = introns(ex).iter().map(|(a, b)| site(&fa, &x.c, &x.strand, *a, *b)).collect::<Result<_>>()?;
        let ssa: i64 = sa.iter().sum();
        multi += (ex.len() > 1) as usize;
        let Some((c, raw, lx)) = l.get(id) else {
            rows.push(format!("{id}\t{gn}\t{src}\t{}\tunlifted\t\t\t\t{}\t0\t0\t{ssa}\t", g(x.reads), ex.len()));
            continue;
        };
        let (cov, idy) = q.get(&gnum[gn]).map_or(("", ""), |v| (v.0.as_str(), v.1.as_str()));
        let (st, kept, pr) = placed(x, c, raw, lx)?;
        for ((pa, pb, qb), qa) in pr.iter().zip(&sa) {
            let k = (x.c.clone(), x.strand.clone(), pa.0, pa.1, c.clone(), st.clone(), pb.0, pb.1);
            let v = im.entry(k).or_insert_with(|| (*qa, *qb, 0.0, span.depth(&x.c, &x.strand, pa.0, pa.1), BTreeSet::new()));
            v.2 += x.reads;
            v.4.insert(gn);
        }
        let ssb = if kept == 1 { pr.iter().map(|p| p.2).sum::<i64>().to_string() } else { String::new() };
        let (b0, b1) = (lx[0].0 + 1, lx[lx.len() - 1].1);
        rows.push(format!("{id}\t{gn}\t{src}\t{}\tlifted\t{c}:{b0}-{b1}:{st}\t{cov}\t{idy}\t{}\t{}\t{kept}\t{ssa}\t{ssb}", g(x.reads), ex.len(), lx.len()));
        n_lifted += 1;
        multi_kept += if ex.len() > 1 { kept } else { 0 };
        let at = if x.attrs.contains("gene_id \"") { gene_sub(&x.attrs, gn) } else { format!("gene_id \"{gn}\"; transcript_id \"{id}\";") };
        let at = at.trim_end().trim_end_matches(';');
        s += &format!("{c}\txlift\ttranscript\t{b0}\t{b1}\t.\t{st}\t.\t{at}; lifted_from \"{src}\"; lift_coverage \"{cov}\"; lift_identity \"{idy}\"; chain_kept \"{kept}\";\n");
        for (a, b) in lx {
            s += &format!("{c}\txlift\texon\t{}\t{b}\t.\t{st}\t.\tgene_id \"{gn}\"; transcript_id \"{id}\";\n", a + 1);
        }
    }
    put_file(&format!("{out}.lifted.gtf"), &s)?;
    write(&format!("{out}.lift.tsv"), "transcript\tgene\tsource\treads\tstatus\ttarget\tgene_coverage\tgene_identity\texons\texons_lifted\tchain_kept\tsites_source\tsites_target", &rows)?;
    let irows: Vec<String> = im
        .iter()
        .map(|(k, v)| format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", k.0, k.1, k.2, k.3, k.4, k.5, k.6, k.7, v.0, v.1, g(v.2), g(v.3), v.4.iter().copied().collect::<Vec<_>>().join(",")))
        .collect();
    write(&format!("{out}.lift.introns.tsv"), "a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_a\tsite_b\ta_reads\ta_span_reads\ta_genes", &irows)?;
    let (ca, cb): (i64, i64) = im.values().fold((0, 0), |a, v| (a.0 + v.0, a.1 + if v.0 != 0 { v.1 } else { 0 }));
    if copies {
        println!("xlift lift --copies: {} extra placements of {} transcripts -> {out}.copies.gtf", xc.len(), xc.keys().map(|k| &k.0).collect::<HashSet<_>>().len());
    }
    println!(
        "xlift lift: {n_lifted} of {} transcripts lifted; multi-exon with the chain kept {multi_kept} of {multi} ({:.3}); introns with the site in A that have it in B {cb} of {ca} ({:.3}) -> {out}.lifted.gtf",
        rows.len(),
        multi_kept as f64 / multi.max(1) as f64,
        cb as f64 / ca.max(1) as f64
    );
    Ok(())
}

/// a table with a header line; `get` = the row's value in the named column
struct Tsv {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
    path: String,
}

impl Tsv {
    fn read(p: &str) -> Result<Tsv> {
        let text = read_text(p)?;
        let mut it = text.split_terminator('\n').map(|l| l.split('\t').map(String::from).collect::<Vec<_>>());
        let cols = it.next().unwrap_or_default().into_iter().enumerate().map(|(i, h)| (h, i)).collect();
        Ok(Tsv { cols, rows: it.collect(), path: p.to_string() })
    }
    fn get<'a>(&self, row: &'a [String], name: &str) -> Result<&'a str> {
        self.cols.get(name).and_then(|i| row.get(*i)).map(|s| s.as_str()).with_context(|| format!("no column {name} in a row of {}", self.path))
    }
}

/// primary alignments of contig `c` that start in [lo, hi): {intron: reads with it}
fn bam_window(bam: &str, c: &str, lo: u64, hi: u64) -> Result<HashMap<Iv, u64>> {
    use noodles_bgzf::io::Seek as _;
    use noodles_csi::binning_index::BinningIndex as _;
    // one thread per reader; the start is the linear index's (as htslib), see bam_tables' records_before
    let mut reader = noodles_bam::io::Reader::new(std::io::BufReader::with_capacity(1 << 17, std::fs::File::open(bam).with_context(|| format!("open {bam}"))?));
    let header = reader.read_header()?;
    let mut m = HashMap::new();
    let Some(id) = header.reference_sequences().get_index_of(c.as_bytes()) else { return Ok(m) };
    let index = rustle::bam::shared_bai(&format!("{bam}.bai")).with_context(|| format!("read {bam}.bai"))?;
    let from = noodles_core::Position::try_from(lo as usize + 1)?;
    let mut at = index.reference_sequences()[id].min_offset(index.min_shift(), index.depth(), from);
    if at == noodles_bgzf::VirtualPosition::default() {
        let Some(first) = index.query(id, noodles_core::region::Interval::from(from..))?.iter().map(|c| c.start()).min() else { return Ok(m) };
        at = first;
    }
    reader.get_mut().seek_to_virtual_position(at)?;
    let mut rec = noodles_bam::Record::default();
    while reader.read_record(&mut rec)? > 0 && rec.reference_sequence_id().transpose()? == Some(id) {
        let Some(st) = rec.alignment_start() else { continue };
        let start = usize::from(st?) as u64 - 1;
        if start >= hi {
            break;
        }
        let f = rec.flags();
        if start < lo || f.is_secondary() || f.is_supplementary() || f.is_unmapped() {
            continue;
        }
        for i in rustle::bam::cigar_introns(start as i64, &rec)?.0 {
            *m.entry(i).or_insert(0) += 1;
        }
    }
    Ok(m)
}

/// primary alignments: {(contig, start0, end): reads with that intron}
fn bam_pass(bam: &str, threads: usize) -> Result<BTreeMap<(String, i64, i64), u64>> {
    let header = rustle::bam::open_bam(bam, 1).with_context(|| format!("open {bam}"))?.read_header()?;
    let wins: Vec<(String, u64, u64)> = header
        .reference_sequences()
        .iter()
        .flat_map(|(k, v)| {
            let (c, n) = (String::from_utf8_lossy(k).to_string(), usize::from(v.length()) as u64);
            (0..n).step_by(WINDOW as usize).map(move |lo| (c.clone(), lo, (lo + WINDOW).min(n)))
        })
        .collect();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let parts: Vec<HashMap<Iv, u64>> = pool.install(|| wins.par_iter().map(|(c, lo, hi)| bam_window(bam, c, *lo, *hi)).collect::<Result<_>>())?;
    let mut r = BTreeMap::new();
    for ((c, _, _), m) in wins.iter().zip(parts) {
        for ((s, e), n) in m {
            *r.entry((c.clone(), s, e)).or_insert(0) += n;
        }
    }
    Ok(r)
}

/// the BAM's intron table, made once per OUT
fn target_introns(out: &str, bam: &str, threads: usize) -> Result<HashMap<(String, i64, i64), i64>> {
    let p = format!("{out}.target_introns.tsv");
    if !std::path::Path::new(&p).exists() {
        let rows: Vec<String> = bam_pass(bam, threads)?.iter().map(|((c, s, e), n)| format!("{c}\t{s}\t{e}\t{n}")).collect();
        write(&p, "contig\tstart\tend\tprimary_reads", &rows)?;
    }
    let t = Tsv::read(&p)?;
    t.rows.iter().map(|r| Ok(((t.get(r, "contig")?.to_string(), int(t.get(r, "start")?)?, int(t.get(r, "end")?)?), int(t.get(r, "primary_reads")?)?))).collect()
}

type Near = HashMap<(String, i64), Vec<(i64, i64)>>;

/// a junction B's assembly lacks, by B's reads -> (reads, dropped | weak | shifted | lacks)
fn read_class(c: &str, s: i64, e: i64, r: &HashMap<(String, i64, i64), i64>, near: &Near) -> (i64, &'static str) {
    let n = r.get(&(c.to_string(), s, e)).copied().unwrap_or(0);
    if n != 0 {
        return (n, if n >= 2 { "dropped" } else { "weak" });
    }
    let m: i64 = (-10..=10).filter_map(|d| near.get(&(c.to_string(), s + d))).flatten().filter(|(x, _)| (x - e).abs() <= 10).map(|x| x.1).sum();
    (0, if m >= 2 { "shifted" } else { "lacks" })
}

/// the target intron a spliced alignment (PAF cg) has at query offset q; Ok(None) = aligned through; Err(()) = q not aligned
fn intron_at(cg: &str, strand: &str, qs: i64, qe: i64, qlen: i64, ts: i64, q: i64) -> std::result::Result<Option<Iv>, ()> {
    if !(qs < q && q < qe) {
        return Err(());
    }
    let (qq, mut qp, mut p) = if strand == "+" { (q, qs, ts) } else { (qlen - q, qlen - qe, ts) };
    let mut n: Option<i64> = None;
    for ch in cg.bytes() {
        if ch.is_ascii_digit() {
            n = Some(n.unwrap_or(0) * 10 + (ch - b'0') as i64);
            continue;
        }
        let Some(k) = n.take() else { continue };
        match ch {
            b'N' => {
                if (qp - qq).abs() <= 3 {
                    return Ok(Some((p, p + k)));
                }
                p += k;
            }
            b'M' | b'=' | b'X' => {
                qp += k;
                p += k;
            }
            b'I' => qp += k,
            b'D' => p += k,
            _ => {}
        }
    }
    Ok(None)
}

type Kb = (String, String, i64, i64);

/// [(A intron, B intron key)] -> {B key: (agrees | moved | no_intron | unaligned, aligned intron)}
fn boundary_check(items: &[((String, i64, i64), Kb)], b: &[&str], out: &str, threads: usize) -> Result<HashMap<Kb, (&'static str, String)>> {
    if Command::new("minimap2").arg("--version").stdout(Stdio::null()).stderr(Stdio::null()).status().is_err() {
        bail!("xlift compare --boundary needs minimap2 on PATH");
    }
    let (s, lg) = (read_gtf(b[0])?, read_gtf(&format!("{out}.lifted.gtf"))?);
    let mut byi: HashMap<(&str, i64, i64), Vec<&str>> = HashMap::new();
    for (t, x) in &s {
        for i in introns(&x.ex) {
            byi.entry((&x.c, i.0, i.1)).or_default().push(t);
        }
    }
    let open = |p: &str| IndexedFasta::open(p).with_context(|| format!("open {p} (needs a current .fai: samtools faidx)"));
    let (fa, fb) = (open(b[1])?, open(b[2])?);
    let ns = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.subsec_nanos());
    let d = std::env::temp_dir().join(format!("xlift.{}.{ns}", std::process::id()));
    std::fs::create_dir(&d).with_context(|| format!("create {}", d.display()))?;
    let dir = d.to_str().context("temporary folder")?;
    let one = |(n, (ka, kb)): (usize, &((String, i64, i64), Kb))| -> Result<Option<(&'static str, String)>> {
        let ts = byi.get(&(ka.0.as_str(), ka.1, ka.2)).map(|v| v.as_slice()).unwrap_or_default();
        let mut best: Option<&str> = None; // max(): the first on a tie
        for t in ts.iter().filter(|t| lg.get(**t).is_some_and(|x| x.c == kb.0)) {
            if best.map_or(true, |b| s[*t].reads > s[b].reads) {
                best = Some(t);
            }
        }
        let Some(t) = best else { return Ok(None) };
        let (x, lx) = (&s[t], &lg[t]);
        let mut seq = Vec::new();
        for (a, e) in &x.ex {
            seq.extend(fetch(&fa, &x.c, *a, *e)?);
        }
        let len = fb.contig_length(&kb.0).with_context(|| format!("contig {} is not in {}", kb.0, b[2]))? as i64;
        let (w0, w1) = ((lx.ex[0].0 - 20000).max(0), len.min(lx.ex[lx.ex.len() - 1].1 + 20000));
        let (qf, tf) = (format!("{dir}/{n}.q.fa"), format!("{dir}/{n}.t.fa"));
        std::fs::write(&qf, [b">q\n", seq.as_slice(), b"\n"].concat())?;
        std::fs::write(&tf, [b">t\n", fetch(&fb, &kb.0, w0, w1)?.as_slice(), b"\n"].concat())?;
        let q: i64 = x.ex.iter().filter(|e| e.1 <= ka.1).map(|e| e.1 - e.0).sum();
        let o = Command::new("minimap2").args(["-x", "splice:hq", "-ub", "-c", "--secondary=no", &tf, &qf]).stderr(Stdio::null()).output().context("run minimap2")?;
        let _ = (std::fs::remove_file(&qf), std::fs::remove_file(&tf));
        for l in String::from_utf8_lossy(&o.stdout).lines() {
            let f: Vec<&str> = l.split('\t').collect();
            let Some(cg) = f.iter().skip(12).find_map(|v| v.strip_prefix("cg:Z:")) else { continue };
            match intron_at(cg, f[4], int(f[2])?, int(f[3])?, seq.len() as i64, int(f[7])?, q) {
                Ok(None) => return Ok(Some(("no_intron", String::new()))),
                Ok(Some(h)) => {
                    let h = (h.0 + w0, h.1 + w0);
                    return Ok(Some((if h == (kb.2, kb.3) { "agrees" } else { "moved" }, format!("{}-{}", h.0, h.1))));
                }
                Err(()) => {}
            }
        }
        Ok(Some(("unaligned", String::new())))
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let got: Result<Vec<Option<(&'static str, String)>>> = pool.install(|| items.par_iter().enumerate().map(one).collect());
    let _ = std::fs::remove_dir_all(&d);
    let got = got?;
    let mut r: HashMap<Kb, (&'static str, String)> = items.iter().map(|(_, kb)| (kb.clone(), ("unaligned", String::new()))).collect();
    for ((_, kb), v) in items.iter().zip(got) {
        if let Some(v) = v {
            r.insert(kb.clone(), v); // in the order of the items: the last one of a B junction stands
        }
    }
    Ok(r)
}

struct Row {
    a: [String; 4],
    kb: Kb,
    site_b: String,
    a_reads: String,
    mid: String, // share, depth, expected
    judged: bool,
    b_reads: String,
    status: &'static str,
    a_genes: String,
    nb: Option<i64>,
    boundary: Option<&'static str>,
}

fn compare(out: &str, b_gtf: &str, bam: Option<&str>, threads: usize, boundary: Option<&[&str]>) -> Result<()> {
    let r = bam.map(|b| target_introns(out, b, threads)).transpose()?;
    let mut near: Near = HashMap::new();
    for ((c, s, e), n) in r.iter().flatten() {
        near.entry((c.clone(), *s)).or_default().push((*e, *n));
    }
    let bt = read_gtf(b_gtf)?;
    let span = Span::new(bt.values());
    let (mut usage, mut chains): (HashMap<Kb, f64>, HashSet<(&str, &str, Vec<Iv>)>) = Default::default();
    for x in bt.values() {
        let ib = introns(&x.ex);
        for (s, e) in &ib {
            *usage.entry((x.c.clone(), x.strand.clone(), *s, *e)).or_insert(0.0) += x.reads;
        }
        if !ib.is_empty() {
            chains.insert((&x.c, &x.strand, ib));
        }
    }
    let (mut status, mut rows, mut lifted): (HashMap<Kb, &'static str>, Vec<Row>, HashSet<Kb>) = Default::default();
    let li = Tsv::read(&format!("{out}.lift.introns.tsv"))?;
    for row in &li.rows {
        let v = |k: &str| li.get(row, k);
        let kb: Kb = (v("b_contig")?.into(), v("b_strand")?.into(), int(v("b_start")?)?, int(v("b_end")?)?);
        lifted.insert(kb.clone());
        let num = |k: &str| -> Result<f64> { v(k)?.trim().parse().with_context(|| format!("{k} in {}", li.path)) };
        let (ar, asr) = (num("a_reads")?, num("a_span_reads")?);
        let den = if ar > asr { ar } else { asr };
        if den == 0.0 {
            bail!("{}: a junction without reads", li.path);
        }
        let (share, depth) = (ar / den, span.depth(&kb.0, &kb.1, kb.2, kb.3));
        let (exp, site_b) = (share * depth, v("site_b")?);
        let mut s = if usage.contains_key(&kb) { "shared" } else if site_b != "1" { "no_site" } else if exp >= E0 { "lacks" } else { "not_judged" };
        let mut nb = r.as_ref().map(|r| r.get(&(kb.0.clone(), kb.2, kb.3)).copied().unwrap_or(0));
        if let (Some(r), "lacks") = (&r, s) {
            let (n, c) = read_class(&kb.0, kb.2, kb.3, r, &near);
            (nb, s) = (Some(n), c);
        }
        if status.get(&kb) != Some(&"shared") {
            status.insert(kb.clone(), s);
        }
        rows.push(Row {
            a: [v("a_contig")?.into(), v("a_strand")?.into(), v("a_start")?.into(), v("a_end")?.into()],
            site_b: site_b.into(),
            a_reads: v("a_reads")?.into(),
            mid: format!("{share:.3}\t{}\t{exp:.2}", g(depth)),
            judged: exp >= E0 && site_b == "1",
            b_reads: g(usage.get(&kb).copied().unwrap_or(0.0)),
            status: s,
            a_genes: v("a_genes")?.into(),
            nb,
            boundary: None,
            kb,
        });
    }
    let mut head = "a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_b\ta_reads\ta_share\tb_span_reads\texpected\tjudged\tb_reads\tstatus\ta_genes\tb_primary_reads".to_string();
    if let Some(b) = boundary {
        let items = rows.iter().filter(|r| r.status == "lacks").map(|r| Ok(((r.a[0].clone(), int(&r.a[2])?, int(&r.a[3])?), r.kb.clone()))).collect::<Result<Vec<_>>>()?;
        let bd = boundary_check(&items, b, out, threads)?;
        head += "\tboundary";
        for r in &mut rows {
            let b = if r.status == "lacks" { bd[&r.kb].0 } else { "" };
            r.boundary = Some(b);
            if b == "moved" || b == "no_intron" {
                r.status = "moved";
                status.insert(r.kb.clone(), "moved");
            }
        }
    }
    let lines: Vec<String> = rows
        .iter()
        .map(|r| {
            let nb = r.nb.map(|n| n.to_string()).unwrap_or_default();
            let l = format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.a.join("\t"), r.kb.0, r.kb.1, r.kb.2, r.kb.3, r.site_b, r.a_reads, r.mid, r.judged as i64, r.b_reads, r.status, r.a_genes, nb);
            r.boundary.map_or(l.clone(), |b| format!("{l}\t{b}"))
        })
        .collect();
    write(&format!("{out}.xcmp.junctions.tsv"), &head, &lines)?;
    let l = read_gtf(&format!("{out}.lifted.gtf"))?;
    let lt = Tsv::read(&format!("{out}.lift.tsv"))?;
    let mut kept: IndexMap<&str, &Vec<String>> = IndexMap::new();
    for row in &lt.rows {
        kept.insert(lt.get(row, "transcript")?, row);
    }
    let (mut trows, mut cc): (Vec<String>, HashMap<&str, usize>) = Default::default();
    for (t, row) in &kept {
        let c = if lt.get(row, "status")? != "lifted" {
            "unlifted"
        } else if lt.get(row, "exons")? == "1" {
            "single_exon"
        } else if lt.get(row, "chain_kept")? != "1" {
            "chain_broken"
        } else {
            let x = l.get(*t).with_context(|| format!("{t} is not in {out}.lifted.gtf"))?;
            let ib = introns(&x.ex);
            let st: Vec<&str> = ib.iter().map(|(s, e)| status.get(&(x.c.clone(), x.strand.clone(), *s, *e)).copied().unwrap_or("not_judged")).collect();
            let has = |k: &str| st.contains(&k);
            if chains.contains(&(x.c.as_str(), x.strand.as_str(), ib)) {
                "same_chain"
            } else if has("no_site") {
                "no_site"
            } else if has("lacks") {
                "lacks"
            } else if has("dropped") || has("weak") || has("shifted") {
                "dropped"
            } else if !st.is_empty() && st.iter().all(|s| *s == "shared") {
                "junctions_shared"
            } else {
                "not_judged"
            }
        };
        trows.push(format!("{t}\t{}\t{}\t{c}", lt.get(row, "gene")?, lt.get(row, "reads")?));
        *cc.entry(c).or_default() += 1;
    }
    write(&format!("{out}.xcmp.transcripts.tsv"), "transcript\tgene\treads\tclass", &trows)?;
    let lspan = Span::new(l.values());
    let b_only = usage.keys().filter(|k| !lifted.contains(*k) && lspan.depth(&k.0, &k.1, k.2, k.3) > 0.0).count();
    let j = |k: &str| rows.iter().filter(|r| r.status == k).count();
    let c = |k: &str| cc.get(k).copied().unwrap_or(0);
    let count = |judged: bool, shared: bool| rows.iter().filter(|r| if judged { r.judged } else { !r.judged && r.site_b == "1" }).filter(|r| !shared || r.status == "shared").count();
    let mut sm: Vec<(String, usize)> = vec![("junctions_lifted".into(), rows.len())];
    let kinds = ["shared", "lacks", "not_judged", "no_site"].iter().chain(if r.is_some() { &["dropped", "weak", "shifted"][..] } else { &[] }).chain(if boundary.is_some() { &["moved"][..] } else { &[] });
    sm.extend(kinds.map(|k| (format!("junctions_{k}"), j(k))));
    let (jd, ju, lo, lu) = (count(true, false), count(true, true), count(false, false), count(false, true));
    sm.extend([("judged", jd), ("judged_used", ju), ("below_rule", lo), ("below_rule_used", lu), ("b_junctions_inside_lifted_spans_not_from_a", b_only)].map(|(k, v)| (k.to_string(), v)));
    if r.is_some() {
        sm.push(("shared_with_a_read".into(), rows.iter().filter(|r| r.status == "shared" && r.nb.unwrap_or(0) != 0).count()));
    }
    sm.extend(["same_chain", "junctions_shared", "lacks", "dropped", "no_site", "not_judged", "chain_broken", "single_exon", "unlifted"].iter().map(|k| (format!("transcripts_{k}"), c(k))));
    write(&format!("{out}.xcmp.summary.tsv"), "measure\tcount", &sm.iter().map(|(k, v)| format!("{k}\t{v}")).collect::<Vec<_>>())?;
    if boundary.is_some() {
        println!("xlift compare --boundary: of {} lacks junctions, a spliced alignment of A's transcript puts {} elsewhere (moved); {} stay lacks", j("lacks") + j("moved"), j("moved"), j("lacks"));
    }
    if r.is_some() {
        println!(
            "xlift compare --bam: of {} junctions B's assembly lacks, the reads carry {} (>= 2 reads), {} (1 read), {} shifted; {} stay lacks",
            j("lacks") + j("dropped") + j("weak") + j("shifted"),
            j("dropped"),
            j("weak"),
            j("shifted"),
            j("lacks")
        );
    }
    println!(
        "xlift compare: {} lifted junctions: shared {}, lacks {}, not judged {}, no site {}; judged junctions B uses {ju} of {jd} ({:.3}), below the rule {lu} of {lo} ({:.3}); transcripts with the same chain in B {} -> {out}.xcmp.*.tsv",
        rows.len(),
        j("shared"),
        j("lacks"),
        j("not_judged"),
        j("no_site"),
        ju as f64 / jd.max(1) as f64,
        lu as f64 / lo.max(1) as f64,
        c("same_chain")
    );
    Ok(())
}

type Chain = (String, String, Vec<Iv>);

/// a lift's estimate: (contig, strand, introns) -> exons of the first multi-exon transcript lifted whole with every site
fn estimate_chains(prefix: &str) -> Result<IndexMap<Chain, Vec<Iv>>> {
    let lt = Tsv::read(&format!("{prefix}.lift.tsv"))?;
    let mut ok = HashSet::new();
    for r in &lt.rows {
        if lt.get(r, "chain_kept")? == "1" && lt.get(r, "exons")? != "1" && int(lt.get(r, "sites_target")?)? == int(lt.get(r, "exons")?)? - 1 {
            ok.insert(lt.get(r, "transcript")?);
        }
    }
    let mut c = IndexMap::new();
    for (t, x) in read_gtf(&format!("{prefix}.lifted.gtf"))? {
        if ok.contains(t.as_str()) && pm(&x.strand) {
            c.entry((x.c, x.strand, introns(&x.ex))).or_insert(x.ex);
        }
    }
    Ok(c)
}

fn merge(out: &str, prefixes: &[String], k: usize) -> Result<()> {
    let mut s: BTreeMap<Chain, (Vec<usize>, Vec<Iv>)> = BTreeMap::new();
    for (i, p) in prefixes.iter().enumerate() {
        for (key, e) in estimate_chains(p)? {
            s.entry(key).or_insert_with(|| (Vec::new(), e)).0.push(i + 1);
        }
    }
    let mut n: BTreeMap<usize, usize> = BTreeMap::new();
    s.values().for_each(|v| *n.entry(v.0.len()).or_default() += 1);
    let mut text = String::new();
    for (j, (key, (src, e))) in s.iter().filter(|(_, v)| v.0.len() >= k).enumerate() {
        let a = format!("gene_id \"EST_{0}\"; transcript_id \"EST_{0}\";", j + 1);
        let from = src.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
        text += &format!("{}\txlift\ttranscript\t{}\t{}\t.\t{}\t.\t{a} sources \"{}\"; from \"{from}\";\n", key.0, e[0].0 + 1, e[e.len() - 1].1, key.1, src.len());
        for (x, y) in e {
            text += &format!("{}\txlift\texon\t{}\t{y}\t.\t{}\t.\t{a}\n", key.0, x + 1, key.1);
        }
    }
    put_file(&format!("{out}.estimate.gtf"), &text)?;
    println!(
        "xlift merge: {} chains from {} lifts; by number of sources {}; kept at >= {k}: {} -> {out}.estimate.gtf",
        s.len(),
        prefixes.len(),
        n.iter().map(|(i, v)| format!("{i}: {v}")).collect::<Vec<_>>().join(", "),
        n.iter().filter(|(i, _)| **i >= k).map(|(_, v)| v).sum::<usize>()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    type GtfRow<'a> = (&'a str, &'a str, i64, i64, &'a str, &'a str, &'a str, i64);
    fn gtf(rows: &[GtfRow]) -> String {
        rows.iter().map(|(c, k, s, e, st, gn, t, r)| format!("{c}\tt\t{k}\t{s}\t{e}\t.\t{st}\t.\tgene_id \"{gn}\"; transcript_id \"{t}\";{}\n", if *k == "transcript" { format!(" reads \"{r}\";") } else { String::new() })).collect()
    }
    fn col(p: &str, name: &str) -> Vec<String> {
        let t = Tsv::read(p).unwrap();
        t.rows.iter().map(|r| t.get(r, name).unwrap().to_string()).collect()
    }

    /// the cases of `xlift.py --selftest`
    #[test]
    fn pieces_equal_the_script() -> Result<()> {
        let d = tempfile::tempdir()?;
        let o = format!("{}/x", d.path().display());
        let put = |p: String, s: String| std::fs::write(p, s).unwrap();
        put(format!("{o}.a.gtf"), gtf(&[("c1", "transcript", 1, 100, "+", "g", "t1", 30), ("c1", "exon", 1, 10, "+", "g", "t1", 0), ("c1", "exon", 51, 100, "+", "g", "t1", 0),
            ("c1", "transcript", 1, 100, "+", "g", "t2", 10), ("c1", "exon", 1, 100, "+", "g", "t2", 0), ("c2", "exon", 5, 9, "-", "g", "t3", 0)]));
        let t = read_gtf(&format!("{o}.a.gtf"))?;
        let gs = genes_of(&t);
        assert!(t["t1"].ex == [(0, 10), (50, 100)] && t["t1"].reads == 30.0 && t["t3"].reads == 1.0 && introns(&t["t1"].ex) == [(10, 50)]);
        assert_eq!(gs.iter().map(|(k, v)| (k.as_str(), v.join(" "))).collect::<Vec<_>>(), [("g", "t1 t2".to_string()), ("g.2", "t3".to_string())]);
        let sp = Span::new(t.values());
        assert!(sp.depth("c1", "+", 10, 50) == 40.0 && sp.depth("c1", "-", 10, 50) == 0.0);
        let tid = to_gff3(&t, &gs, &format!("{o}.gff3"))?; // an unchanged GFF3 is the identity lift
        let (l, x, q) = from_gff3(&format!("{o}.gff3"), &tid)?;
        assert!(q.contains_key("G0") && q.contains_key("G1") && q.len() == 2 && x.is_empty() && l.len() == t.len() && t.iter().all(|(k, v)| l[k].2 == v.ex));
        assert!(l["t3"].0 == "c2" && l["t3"].1 == "-");
        // GT..AG on + at (10, 50); the same intron read on - is CT..AC
        let s = format!("{}GT{}AG{}CT{}AC", "A".repeat(10), "A".repeat(36), "A".repeat(50), "A".repeat(6));
        put(format!("{o}.fa"), format!(">c\n{s}\n"));
        put(format!("{o}.fa.fai"), format!("c\t{0}\t3\t{0}\t{1}\n", s.len(), s.len() + 1));
        let fa = IndexedFasta::open(&format!("{o}.fa"))?;
        assert!(site(&fa, "c", "+", 10, 50)? == 1 && site(&fa, "c", "-", 10, 50)? == 0 && site(&fa, "c", "-", 100, 110)? == 1 && site(&fa, "c", ".", 100, 110)? == 1);
        // compare: four lifted junctions; B uses the first, has depth 20 (expected 15) at the second, depth 4 (expected 3) at the third, no site at the fourth
        let rows = |v: &[&str]| v.iter().map(|r| r.replace(' ', "\t")).collect::<Vec<_>>();
        write(&format!("{o}.lift.introns.tsv"), "a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_a\tsite_b\ta_reads\ta_span_reads\ta_genes",
            &rows(&["c1 + 10 50 k + 110 150 1 1 30 40 g", "c1 + 60 70 k + 160 170 1 1 30 40 g", "c1 + 80 90 k + 1080 1090 1 1 30 40 g", "c1 + 95 99 k + 195 199 1 0 30 40 g"]))?;
        write(&format!("{o}.lift.tsv"), "transcript\tgene\tsource\treads\tstatus\ttarget\tgene_coverage\tgene_identity\texons\texons_lifted\tchain_kept\tsites_source\tsites_target",
            &rows(&["t1 g  30 lifted    2 2 1 1 1", "t4 g  30 lifted    2 2 1 1 1", "t2 g  10 lifted    1 1 0 0 ", "t9 g  1 unlifted    2 0 0 0 "]))?;
        put(format!("{o}.lifted.gtf"), gtf(&[("k", "exon", 101, 110, "+", "g", "t1", 0), ("k", "exon", 151, 200, "+", "g", "t1", 0), ("k", "exon", 101, 160, "+", "g", "t4", 0), ("k", "exon", 171, 200, "+", "g", "t4", 0), ("k", "exon", 101, 200, "+", "g", "t2", 0)]));
        put(format!("{o}.b.gtf"), gtf(&[("k", "transcript", 101, 200, "+", "h", "b1", 20), ("k", "exon", 101, 110, "+", "h", "b1", 0), ("k", "exon", 151, 200, "+", "h", "b1", 0),
            ("k", "transcript", 1001, 1200, "+", "h", "b2", 4), ("k", "exon", 1001, 1200, "+", "h", "b2", 0)]));
        compare(&o, &format!("{o}.b.gtf"), None, 1, None)?;
        assert_eq!(col(&format!("{o}.xcmp.junctions.tsv"), "status"), ["shared", "lacks", "not_judged", "no_site"]);
        assert_eq!(col(&format!("{o}.xcmp.transcripts.tsv"), "transcript"), ["t1", "t4", "t2", "t9"]);
        assert_eq!(col(&format!("{o}.xcmp.transcripts.tsv"), "class"), ["same_chain", "lacks", "single_exon", "unlifted"]);
        let sm: HashMap<String, String> = col(&format!("{o}.xcmp.summary.tsv"), "measure").into_iter().zip(col(&format!("{o}.xcmp.summary.tsv"), "count")).collect();
        assert!(sm["judged"] == "2" && sm["judged_used"] == "1" && sm["below_rule"] == "1", "{sm:?}");
        let r: HashMap<(String, i64, i64), i64> = [(("k".to_string(), 160, 170), 3), (("k".to_string(), 1083, 1088), 2)].into();
        let near: Near = r.iter().map(|((c, s, e), n)| ((c.clone(), *s), vec![(*e, *n)])).collect();
        assert!(read_class("k", 160, 170, &r, &near) == (3, "dropped") && read_class("k", 1080, 1090, &r, &near) == (0, "shifted") && read_class("k", 500, 600, &r, &near) == (0, "lacks"));
        // a spliced alignment: 10 query bases, intron of 40 at target 110, 20 more; the junction at query offset 10 (and 20 on the reverse strand)
        assert!(intron_at("10M40N20M", "+", 0, 30, 30, 100, 10) == Ok(Some((110, 150))) && intron_at("10M40N20M", "-", 0, 30, 30, 100, 20) == Ok(Some((110, 150))));
        assert!(intron_at("30M", "+", 0, 30, 30, 100, 10) == Ok(None) && intron_at("10M40N20M", "+", 12, 30, 30, 100, 10) == Err(()) && intron_at("10M2I40N18M", "+", 0, 30, 30, 100, 10) == Ok(Some((110, 150))));
        let one: HashMap<String, String> = [("T0".to_string(), "t1".to_string())].into();
        let (l, x, _) = from_gff3(&format!("{o}.gff3"), &one)?;
        assert!(l.len() == 1 && x.is_empty() && l["t1"] == ("c1".to_string(), "+".to_string(), vec![(0, 10), (50, 100)]));
        put(format!("{o}.c.gff3"), "c9\tm\texon\t5\t9\t.\t-\t.\tID=T0.e0_2;Parent=T0_2\n".into());
        let (l, x, _) = from_gff3(&format!("{o}.c.gff3"), &one)?;
        assert!(l.is_empty() && x.len() == 1 && x[&("t1".to_string(), 2)] == ("c9".to_string(), "-".to_string(), vec![(4, 9)]));
        // two lifts to one genome: t1's chain in both, t4's in one
        for (p, ts) in [(o.clone(), "t1 t4"), (format!("{o}2"), "t1")] {
            write(&format!("{p}.lift.tsv"), "transcript\tstatus\texons\tchain_kept\tsites_target", &ts.split(' ').map(|t| format!("{t}\tlifted\t2\t1\t1")).collect::<Vec<_>>())?;
            if p != o {
                std::fs::copy(format!("{o}.lifted.gtf"), format!("{p}.lifted.gtf"))?;
            }
        }
        let both = [o.clone(), format!("{o}2")];
        merge(&o, &both, 2)?;
        let e = read_gtf(&format!("{o}.estimate.gtf"))?;
        assert!(e.len() == 1 && e[0].ex == [(100, 110), (150, 200)], "{e:?}");
        merge(&o, &both, 1)?;
        assert_eq!(read_gtf(&format!("{o}.estimate.gtf"))?.len(), 2);
        // formats and the attribute rewrite
        assert_eq!([g(30.0), g(0.0), g(2.5), g(1234567.0), g(0.00001234), g(100000.0), g(999999.5)], ["30", "0", "2.5", "1.23457e+06", "1.234e-05", "100000", "1e+06"]);
        assert_eq!(gene_sub("gene_id \"a\"; x \"1\"; ref_gene_id \"b\"; gene_id \"\"; gene_id \"c", "G"), "gene_id \"G\"; x \"1\"; ref_gene_id \"G\"; gene_id \"\"; gene_id \"c");
        assert!(pm("+") && pm("-") && pm("") && !pm("."));
        Ok(())
    }
}

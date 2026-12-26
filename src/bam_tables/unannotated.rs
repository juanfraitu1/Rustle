//! `rustle unannotated-copies` (stage `unannotated`): places of the genome that look like a copy of a known gene and that the
//! annotation does not have (register 2621). -> PREFIX.unannotated.tsv (one row per place) and PREFIX.unannotated.gtf
//! (its source's transcripts there, up to --top).
//!
//! The gene models of --models (an annotation, or an assembly such as PREFIX.final.gtf) are aligned spliced to the genome with
//! minimap2. `-s 0`: with two places within 10 % of each other minimap2 re-scores its hits and `-s` then drops diverged copies of
//! duplicated genes (register 2616). Soft-masked bases of a model are aligned as N, so an Alu in a UTR reaches nothing by itself.
//!
//! record     one alignment: identity >= --min-identity (matches / matches + mismatches + gaps, N left out), >= --min-plain bases
//!            compared that are not masked in the model, and >= --min-cover of the model aligned
//! known      a record is left out when >= 0.1 of its bases lie on an annotated exon (same strand) or on the model's own locus, or
//!            when it lies inside a gene (same strand) whose exons the same gene's models reach: a missing exon, not a copy
//! place      the records that share a base on one strand; the one with most matches, first among those with `support`, names the place's `source`
//! extent     `complete`: >= 0.8 of the source transcript is there; else `partial`
//! structure  `spliced`: an intron of the source stands at its junctions; `intronless`: >= 2 junctions (all, when the source has one)
//!            are crossed without a gap; `one_exon`: the source has no intron; `fragment`: no junction is crossed
//! support    `junctions`: two junctions of the source are spliced or crossed there, or its only one (or none to have) with the
//!            whole transcript there; the others are `weak` and left out without --weak: on hidden annotated copies a place with
//!            that evidence lay on a gene in 0.86, one without in 0.13. Copies of non-coding genes need --noncoding (0.005)
//! orf_share  longest ATG..stop frame of the place / of the source transcript
//! reads      with --bam: primaries on the strand with half of their aligned bases in the place's blocks; clear_reads: MAPQ >= 20
//! expressed  `yes`: >= 3 reads; `in_gene`: as many, but a known gene spans the place on its strand and the reads may be that gene's
//!            unspliced ones (14 of the 15 such places of A119b that two annotations lack)
//!
//! --graphs DIR (the folder of `rustle graph stage`: one spliced variation graph per family, transcripts as paths): the records of
//! different members at one place are laid on the family graph. Records meet where they hold the same node at the same genome
//! position, and the best walk may change member there. A place that no member covers far enough but a walk does is `graph` in
//! column `evidence` (none in any run so far); for the others the walk's cover and identity stand beside the best member's. Its
//! identity is nearer the true one for a copy made of two members (155 of 220 planted); its cover does not decide `extent`,
//! because it also calls partial copies complete (register 2621).
//! shortcut: the graph is aligned through its paths, not base by base; a sequence that needs a node no aligned member has at that
//! place is not found. Upgrade when a family's graph holds alleles that no transcript path spells.
//!
//! A place is homologous sequence, not proof of a gene.
use super::{fetch, Iv};
use crate::graph;
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use rustle::genome::IndexedFasta;
use rustle::{attr_pairs, cigar_ops, int, introns_of, last_attr, merge_ivs, open_text, shared_bases, uf_find, uf_union};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};
use std::process::{Command, Stdio};

const KNOWN: f64 = 0.1; // share of a record's bases on known exons
const COMPLETE: f64 = 0.8;
const GAP: i64 = 30; // a deletion this long stands for an intron, a shorter one stays inside a block
const NEAR: i64 = 10; // bases around a junction
const EXPRESSED: usize = 3;
const CODING: usize = 300; // bases of the longest frame of a gene without a biotype

#[derive(clap::Args)]
pub struct Args {
    /// genome, soft-masked, with its .fai
    #[arg(long)]
    fasta: String,
    /// GTF or GFF3 whose transcripts are searched for (an annotation or an assembly)
    #[arg(long)]
    models: String,
    /// GTF or GFF3 of the known genes (default: --models)
    #[arg(long)]
    annot: Option<String>,
    /// folder of `rustle graph stage` made with the same --models
    #[arg(long)]
    graphs: Option<String>,
    /// the sample's reads on this genome, indexed
    #[arg(long)]
    bam: Option<String>,
    #[arg(long, value_name = "PREFIX")]
    out: String,
    /// minimap2 splice index of the genome
    #[arg(long)]
    index: Option<String>,
    /// transcripts per gene: most reads, then most exons, then longest
    #[arg(long, default_value_t = 3)]
    top: usize,
    #[arg(long, default_value_t = 0.8)]
    min_identity: f64,
    #[arg(long, default_value_t = 0.1)]
    min_cover: f64,
    #[arg(long, default_value_t = 150)]
    min_plain: i64,
    /// a gene with more places than this holds a repeat, its places are not copies
    #[arg(long, default_value_t = 50)]
    max_places: usize,
    /// also the places without the evidence of exon structure (`support` = weak)
    #[arg(long)]
    weak: bool,
    /// also copies of non-coding genes
    #[arg(long)]
    noncoding: bool,
    /// minimap2 -p: the smallest chaining score of a hit, as a share of the model's own
    #[arg(long, default_value_t = 0.02)]
    secondary_ratio: f64,
    /// the alignments: written here, or read when the file exists
    #[arg(long)]
    paf: Option<String>,
    #[arg(long, default_value_t = 8)]
    threads: usize,
}

// ---------- gene models ----------

#[derive(Clone, Debug, Default)]
pub(super) struct Tx {
    pub gene: String,
    pub contig: String,
    pub plus: bool,
    pub exons: Vec<Iv>, // 0-based half-open, sorted
    pub reads: f64,
}

impl Tx {
    pub fn len(&self) -> i64 {
        self.exons.iter().map(|e| e.1 - e.0).sum()
    }
}

#[derive(Default)]
pub(super) struct Models {
    pub tx: IndexMap<String, Tx>,
    pub name: HashMap<String, String>, // gene -> symbol
    pub bare: Vec<(String, bool, Iv, String)>, // genes and pseudogenes given without exons
    pub biotype: HashMap<String, String>,      // gene -> gene_biotype / gene_type
}

/// GTF or GFF3; a GFF3 exon belongs to the gene above its transcript, or to its Parent when nothing is known above it.
pub(super) fn read_models(path: &str) -> Result<Models> {
    let (mut m, mut up, mut genes) = (Models::default(), HashMap::<String, String>::new(), Vec::new());
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') || f.len() < 9 {
            continue;
        }
        let at = attr_pairs(f[8]).1;
        let a = |k: &str| last_attr(&at, k).filter(|x| !x.is_empty());
        let iv = || -> Result<Iv> { Ok((int(f[3])? - 1, int(f[4])?)) };
        match f[2] {
            "exon" => {
                let parent = a("Parent").map(|p| p.split(',').next().unwrap());
                let Some(t) = parent.or(a("transcript_id")) else { bail!("{path}: an exon without transcript_id or Parent: {l}") };
                let x = m.tx.entry(t.to_string()).or_insert_with(|| Tx { contig: f[0].into(), plus: f[6] != "-", ..Default::default() });
                if parent.is_none() && x.gene.is_empty() {
                    x.gene = a("gene_id").unwrap_or(t).to_string();
                }
                if x.contig == f[0] {
                    x.exons.push(iv()?);
                }
            }
            "gene" | "pseudogene" => {
                if let Some(g) = a("ID").or(a("gene_id")) {
                    if let Some(n) = a("gene_name").or(a("Name")).or(a("gene")) {
                        m.name.insert(g.into(), n.into());
                    }
                    if let Some(b) = a("gene_biotype").or(a("gene_type")) {
                        m.biotype.insert(g.into(), b.into());
                    }
                    genes.push((f[0].to_string(), f[6] != "-", iv()?, g.to_string()));
                }
            }
            "CDS" => {}
            _ => {
                if let (Some(i), Some(p)) = (a("ID"), a("Parent")) {
                    up.insert(i.into(), p.into());
                } else if let (Some(t), Some(r)) = (a("transcript_id"), a("reads").and_then(|r| r.parse().ok())) {
                    let x = m.tx.entry(t.to_string()).or_insert_with(|| Tx { gene: a("gene_id").unwrap_or(t).into(), contig: f[0].into(), plus: f[6] != "-", ..Default::default() });
                    x.reads = r;
                }
            }
        }
    }
    m.tx.retain(|_, x| !x.exons.is_empty());
    for (t, x) in m.tx.iter_mut() {
        x.exons = merge_ivs(std::mem::take(&mut x.exons));
        if x.gene.is_empty() {
            x.gene = up.get(t).unwrap_or(t).clone();
        }
    }
    let with: HashSet<&str> = m.tx.values().map(|x| x.gene.as_str()).collect();
    m.bare = genes.into_iter().filter(|g| !with.contains(g.3.as_str())).collect();
    Ok(m)
}

/// up to k transcripts per gene with distinct intron chains
fn pick<'a>(m: &'a Models, k: usize, wanted: &dyn Fn(&str) -> bool) -> Vec<&'a str> {
    let mut by: IndexMap<&str, Vec<(&str, &Tx)>> = IndexMap::new();
    for (t, x) in m.tx.iter().filter(|x| wanted(&x.1.gene)) {
        by.entry(&x.gene).or_default().push((t, x));
    }
    let mut out = Vec::new();
    for v in by.values_mut() {
        v.sort_by(|a, b| b.1.reads.total_cmp(&a.1.reads).then(b.1.exons.len().cmp(&a.1.exons.len())).then(b.1.len().cmp(&a.1.len())).then(a.0.cmp(b.0)));
        let mut seen = HashSet::new();
        out.extend(v.iter().filter(|x| seen.insert(introns_of(&x.1.exons).collect::<Vec<_>>())).take(k).map(|x| x.0));
    }
    out
}

/// the bases under the exons on the transcript's strand, soft-masking kept
pub(super) fn bases(fa: &IndexedFasta, contig: &str, plus: bool, ex: &[Iv]) -> Result<Vec<u8>> {
    let mut s = Vec::new();
    for &(a, b) in ex {
        s.extend(fa.fetch(contig, a, b).with_context(|| format!("contig {contig} is not in the genome FASTA"))?);
    }
    Ok(if plus { s } else { rustle::seq_utils::revcomp_keep_case(&s) })
}

// ---------- known genes ----------

/// contig -> per strand (+, -) the sorted intervals with a payload, and the longest of them
struct Index<'a>(HashMap<&'a str, [(Vec<(Iv, &'a str)>, i64); 2]>);

impl<'a> Index<'a> {
    fn new(v: impl Iterator<Item = (&'a str, bool, Iv, &'a str)>) -> Index<'a> {
        let mut m: HashMap<&str, [(Vec<(Iv, &str)>, i64); 2]> = HashMap::new();
        for (c, p, iv, g) in v {
            let e = &mut m.entry(c).or_default()[!p as usize];
            e.1 = e.1.max(iv.1 - iv.0);
            e.0.push((iv, g));
        }
        m.values_mut().flatten().for_each(|e| {
            e.0.sort_unstable();
            e.0.dedup();
        });
        Index(m)
    }
    fn hits<'s>(&'s self, c: &str, plus: bool, s: i64, e: i64) -> impl Iterator<Item = (Iv, &'a str)> + 's {
        let (v, long) = self.0.get(c).map_or((&[][..], 0), |x| (&x[!plus as usize].0[..], x[!plus as usize].1));
        v[v.partition_point(|x| x.0 .0 < s - long)..].iter().take_while(move |x| x.0 .0 < e).filter(move |x| x.0 .1 > s).copied()
    }
    /// bases of the sorted disjoint `blocks` on the intervals, and whose they are
    fn over(&self, c: &str, plus: bool, blocks: &[Iv]) -> (i64, BTreeSet<&'a str>) {
        let h: Vec<(Iv, &str)> = blocks.iter().flat_map(|b| self.hits(c, plus, b.0, b.1)).collect();
        (shared_bases(blocks, &merge_ivs(h.iter().map(|x| x.0).collect())), h.into_iter().map(|x| x.1).collect())
    }
}

/// every exon, and the whole of a gene given without exons
fn exons(m: &Models) -> impl Iterator<Item = (&str, bool, Iv, &str)> {
    let ex = m.tx.values().flat_map(|x| x.exons.iter().map(move |e| (x.contig.as_str(), x.plus, *e, x.gene.as_str())));
    ex.chain(m.bare.iter().map(|b| (b.0.as_str(), b.1, b.2, b.3.as_str())))
}

/// the span of every gene, one per contig and strand
fn spans(m: &Models) -> Vec<(&str, bool, Iv, &str)> {
    let mut s: IndexMap<(&str, bool, &str), Iv> = IndexMap::new();
    for x in m.tx.values() {
        let e = s.entry((&x.contig, x.plus, &x.gene)).or_insert((i64::MAX, 0));
        *e = (e.0.min(x.exons[0].0), e.1.max(x.exons[x.exons.len() - 1].1));
    }
    s.into_iter().map(|((c, p, g), iv)| (c, p, iv, g)).chain(m.bare.iter().map(|b| (b.0.as_str(), b.1, b.2, b.3.as_str()))).collect()
}

// ---------- alignments ----------

/// a run of an alignment inside which query and genome move together: bases (`=` or `X`), query start in the direction of the
/// alignment on the genome's forward strand, genome start
#[derive(Clone, Copy, Debug, PartialEq)]
struct Run {
    same: bool,
    q: i64, // first query base of the run (for a minus alignment the run walks down from q)
    t: i64,
    n: i64,
}

#[derive(Clone, Debug, Default)]
struct Rec {
    tx: usize,
    contig: String,
    plus: bool,
    runs: Vec<Run>,
    blocks: Vec<Iv>,
    m: i64,
    x: i64,
    gaps: i64,
    aligned: i64, // query bases in runs, masked ones too
    spliced: usize,
    clean: usize,
}

impl Walk {
    fn cover(&self) -> f64 {
        self.aligned as f64 / self.len.max(1) as f64
    }
    fn identity(&self) -> f64 {
        self.m as f64 / (self.m + self.x + self.gaps).max(1) as f64
    }
}

impl Rec {
    fn identity(&self) -> f64 {
        self.m as f64 / (self.m + self.x + self.gaps).max(1) as f64
    }
    fn score(&self) -> i64 {
        self.m - self.x - self.gaps
    }
}

/// One PAF line against query `q` (soft-masked) whose exons join at `juncs`.
fn record(tx: usize, f: &[&str], cg: &str, q: &[u8], juncs: &[i64]) -> Result<Rec> {
    let (qs, qe, ts, plus) = (int(f[2])?, int(f[3])?, int(f[7])?, f[4] == "+");
    let mut r = Rec { tx, contig: f[5].into(), plus, ..Default::default() };
    let (mut p, mut t, mut cuts, mut breaks) = (if plus { qs } else { qe - 1 }, ts, Vec::new(), Vec::new());
    let dir = if plus { 1 } else { -1 };
    let mut from = ts;
    for (n, op) in cigar_ops(cg, b"=XIDN") {
        // between query bases: the junction coordinate of p on the query's forward strand
        let edge = if plus { p } else { p + 1 };
        match op {
            b'=' | b'X' => {
                r.runs.push(Run { same: op == b'=', q: p, t, n });
                r.aligned += n;
                if op == b'=' {
                    r.m += n;
                } else {
                    r.x += (0..n).filter(|i| !q[(p + dir * i) as usize].is_ascii_lowercase()).count() as i64;
                }
                p += dir * n;
                t += n;
            }
            b'I' => {
                r.gaps += 1;
                if n >= NEAR {
                    breaks.push((edge.min(edge + dir * n), edge.max(edge + dir * n)));
                }
                p += dir * n;
            }
            _ => {
                if op == b'N' || n >= GAP {
                    r.blocks.push((from, t));
                    from = t + n;
                    cuts.push(edge);
                } else {
                    r.gaps += 1;
                    if n >= NEAR {
                        breaks.push((edge, edge));
                    }
                }
                t += n;
            }
        }
    }
    r.blocks.push((from, t));
    r.blocks.retain(|b| b.1 > b.0);
    for &j in juncs.iter().filter(|&&j| qs <= j - NEAR && qe >= j + NEAR) {
        if cuts.iter().any(|c| (c - j).abs() <= NEAR) {
            r.spliced += 1;
        } else if !breaks.iter().any(|&(a, b)| a <= j + NEAR && b >= j - NEAR) {
            r.clean += 1;
        }
    }
    Ok(r)
}

struct Query<'a> {
    id: &'a str,
    tx: &'a Tx,
    seq: Vec<u8>, // soft-masked
    juncs: Vec<i64>,
}

fn queries<'a>(m: &'a Models, ids: Vec<&'a str>, fa: &IndexedFasta) -> Result<Vec<Query<'a>>> {
    let v: Vec<Query> = ids
        .into_par_iter()
        .map(|id| {
            let tx = &m.tx[id];
            let mut len: Vec<i64> = tx.exons.iter().map(|e| e.1 - e.0).collect();
            if !tx.plus {
                len.reverse();
            }
            len.pop();
            let juncs = len.iter().scan(0, |a, n| { *a += n; Some(*a) }).collect();
            Ok(Query { id, tx, seq: bases(fa, &tx.contig, tx.plus, &tx.exons)?, juncs })
        })
        .collect::<Result<_>>()?;
    Ok(v)
}

/// The PAF of the queries (masked bases as N), one line at a time.
fn aligned(a: &Args, qs: &[Query], mut each: impl FnMut(&str) -> Result<()>) -> Result<()> {
    if let Some(p) = a.paf.as_ref().filter(|p| std::path::Path::new(p).exists()) {
        for l in open_text(p)?.lines() {
            each(&l?)?;
        }
        return Ok(());
    }
    let fq = format!("{}.unannotated.{}.fa", a.out, std::process::id());
    let mut w = rustle::create(&fq)?;
    for (i, q) in qs.iter().enumerate() {
        let s: Vec<u8> = q.seq.iter().map(|b| if b.is_ascii_lowercase() { b'N' } else { *b }).collect();
        writeln!(w, ">{i}\n{}", std::str::from_utf8(&s)?)?;
    }
    w.flush()?;
    let mut keep = a.paf.as_ref().map(|p| rustle::create(&format!("{p}.tmp"))).transpose()?;
    let mut c = Command::new(rustle::minimap2())
        .args(["-c", "-x", "splice", "-uf", "--eqx", "--secondary=yes", "-N", "1000", "-p", &a.secondary_ratio.to_string(), "-s", "0", "-t", &a.threads.to_string()])
        .args([a.index.as_ref().unwrap_or(&a.fasta), &fq])
        .stdout(Stdio::piped())
        .spawn()
        .context("run minimap2")?;
    let read = (|| -> Result<()> {
        for l in std::io::BufReader::with_capacity(1 << 20, c.stdout.take().unwrap()).lines() {
            let l = l?;
            each(&l)?;
            if let Some(k) = &mut keep {
                writeln!(k, "{l}")?;
            }
        }
        Ok(())
    })();
    let st = c.wait()?;
    let _ = std::fs::remove_file(&fq);
    read?;
    ensure!(st.success(), "minimap2 failed ({st})");
    if let (Some(mut k), Some(p)) = (keep, &a.paf) {
        k.flush()?;
        std::fs::rename(format!("{p}.tmp"), p)?;
    }
    Ok(())
}

// ---------- the family graph ----------

type Node = u32; // node and orientation: 2 * node + (reverse)

/// transcript -> family, and the node and offset in it of every base
#[derive(Default)]
struct Walks(HashMap<String, (usize, Vec<(Node, i32)>)>);

/// The transcript paths of every DIR/FAMILY/spliced.gfa. A path that does not spell its transcript in `len` bases is left out.
fn walks(dir: &str, len: &HashMap<&str, usize>) -> Result<Walks> {
    let mut w = Walks::default();
    let mut dirs: Vec<_> = std::fs::read_dir(dir).with_context(|| format!("read {dir}"))?.collect::<std::io::Result<Vec<_>>>()?.into_iter().map(|d| d.path()).filter(|d| d.join("spliced.gfa").exists()).collect();
    ensure!(!dirs.is_empty(), "{dir} holds no FAMILY/spliced.gfa (make it with `rustle graph stage`)");
    dirs.sort();
    let mut next = 0;
    for (k, d) in dirs.iter().enumerate() {
        let text = rustle::read_text(d.join("spliced.gfa").to_str().context("path is not UTF-8")?)?;
        let g = graph::gfa(&text)?;
        let id: HashMap<&str, Node> = g.seq.keys().enumerate().map(|(i, n)| (*n, next + i as Node)).collect();
        next += g.seq.len() as Node;
        for (p, steps) in &g.paths {
            // vg rna names the path LOCUS|TRANSCRIPT_R1
            let Some(t) = p.split_once('|').and_then(|x| x.1.rsplit_once("_R")).map(|x| x.0) else { continue };
            let at: Vec<(Node, i32)> = steps.iter().flat_map(|s| (0..g.seq[s.0].len() as i32).map(|i| (2 * id[s.0] + (s.1 == '-') as Node, i))).collect();
            if len.get(t) == Some(&at.len()) {
                w.0.insert(t.into(), (k, at));
            }
        }
    }
    Ok(w)
}

/// a stretch of one graph node on the genome
#[derive(Clone, Debug, Default)]
struct Vertex {
    m: i64,
    x: i64,
    masked: i64,
    t: Iv,
}

#[derive(Clone, Debug, Default, PartialEq)]
struct Walk {
    m: i64,
    x: i64,
    gaps: i64,
    aligned: i64,
    members: usize, // records the walk uses
    len: i64,       // bases of the longest transcript among them
    blocks: Vec<Iv>,
}

/// The best walk through the records of one family at one place. A vertex is a node at a genome position; records are chains of
/// vertices, and two records that hold the same vertex can be left there for one another. Score = matches - mismatches - gaps.
fn best_walk(recs: &[(&Rec, &[(Node, i32)], &[u8])]) -> Walk {
    let mut id: IndexMap<(Node, i64), Vertex> = IndexMap::new();
    let mut edges: HashMap<(usize, usize), (i64, usize)> = HashMap::new(); // -> gaps, record
    for (k, (r, at, q)) in recs.iter().enumerate() {
        let dir = if r.plus { 1 } else { -1 };
        let mut mine: IndexMap<usize, Vertex> = IndexMap::new();
        let (mut last, mut end) = (None::<usize>, (0, 0));
        for run in &r.runs {
            for i in 0..run.n {
                let (qp, t) = (run.q + dir * i, run.t + i);
                let (node, off) = at[qp as usize];
                // the position of the node's first base, whatever the direction
                let v = id.insert_full((node, t - dir * off as i64), Vertex::default()).0;
                let e = mine.entry(v).or_insert_with(|| Vertex { t: (t, t), ..Default::default() });
                e.t.1 = t + 1;
                if run.same {
                    e.m += 1;
                } else if q[qp as usize].is_ascii_lowercase() {
                    e.masked += 1;
                } else {
                    e.x += 1;
                }
                if let Some(l) = last.filter(|l| *l != v) {
                    let gap = (end != (qp - dir, t) && t - end.1 < GAP) as i64;
                    let x = edges.entry((l, v)).or_insert((gap, k));
                    x.0 = x.0.min(gap);
                }
                (last, end) = (Some(v), (qp, t + 1));
            }
        }
        for (v, x) in mine {
            // the same node at the same position compares the same bases; keep the record that aligned more of them
            let old = &mut id[v];
            if x.m - x.x > old.m - old.x || old.t == (0, 0) {
                *old = x;
            }
        }
    }
    let mut order: Vec<usize> = (0..id.len()).collect();
    order.sort_by_key(|&v| (id[v].t, v));
    let mut rank = vec![0; id.len()];
    order.iter().enumerate().for_each(|(i, &v)| rank[v] = i);
    let mut into: Vec<Vec<(usize, i64, usize)>> = vec![Vec::new(); id.len()];
    for (&(a, b), &(g, k)) in edges.iter().filter(|x| rank[x.0 .0] < rank[x.0 .1]) {
        into[b].push((a, g, k));
    }
    into.iter_mut().for_each(|v| v.sort_unstable());
    let mut best: Vec<(i64, Option<(usize, i64, usize)>)> = vec![(0, None); id.len()];
    for &v in &order {
        let from = into[v].iter().map(|&(a, g, k)| (best[a].0 - g, (a, g, k))).max_by_key(|x| (x.0, std::cmp::Reverse(x.1))).filter(|x| x.0 > 0);
        best[v] = (id[v].m - id[v].x + from.map_or(0, |x| x.0), from.map(|x| x.1));
    }
    let mut w = Walk::default();
    let (mut at, mut used) = (order.iter().copied().max_by_key(|&v| (best[v].0, std::cmp::Reverse(v))), BTreeSet::new());
    while let Some(v) = at {
        let x = &id[v];
        w.m += x.m;
        w.x += x.x;
        w.aligned += x.m + x.x + x.masked;
        w.blocks.push(x.t);
        at = best[v].1.map(|(a, g, k)| {
            w.gaps += g;
            used.insert(k);
            a
        });
    }
    if used.is_empty() {
        used.insert((0..recs.len()).max_by_key(|&k| recs[k].0.score()).unwrap_or(0)); // one node: any record that holds it
    }
    w.members = used.len();
    w.len = used.iter().map(|&k| recs[k].2.len() as i64).max().unwrap_or(1);
    let mut b: Vec<Iv> = Vec::new();
    for iv in merge_ivs(std::mem::take(&mut w.blocks)) {
        match b.last_mut() {
            Some(l) if iv.0 - l.1 < GAP => l.1 = iv.1,
            _ => b.push(iv),
        }
    }
    w.blocks = b;
    w
}

// ---------- places ----------

struct Place<'a> {
    best: &'a Rec,
    more: Vec<&'a Rec>, // other transcripts of the same gene there
    walk: Option<Walk>,
    by_graph: bool,
    genes: BTreeSet<&'a str>,
}

impl Place<'_> {
    fn blocks(&self) -> &[Iv] {
        if self.by_graph { &self.walk.as_ref().unwrap().blocks } else { &self.best.blocks }
    }
    /// the bases of all its transcripts
    fn all(&self) -> Vec<Iv> {
        merge_ivs(self.blocks().iter().chain(self.more.iter().flat_map(|r| &r.blocks)).copied().collect())
    }
}

/// records that share a base on one strand, as groups of indices in genome order
fn groups(recs: &[Rec]) -> Vec<Vec<usize>> {
    let mut b: Vec<(&str, bool, Iv, usize)> = recs.iter().enumerate().flat_map(|(i, r)| r.blocks.iter().map(move |iv| (r.contig.as_str(), r.plus, *iv, i))).collect();
    b.par_sort_unstable();
    let mut p: Vec<usize> = (0..recs.len()).collect();
    let mut open: Option<(&str, bool, i64, usize)> = None;
    for (c, s, iv, i) in b {
        open = match open {
            Some((oc, os, end, o)) if oc == c && os == s && iv.0 < end => {
                uf_union(&mut p, o, i);
                Some((c, s, end.max(iv.1), i))
            }
            _ => Some((c, s, iv.1, i)),
        };
    }
    let mut g: IndexMap<usize, Vec<usize>> = IndexMap::new();
    for i in 0..recs.len() {
        g.entry(uf_find(&mut p, i)).or_default().push(i);
    }
    g.into_values().collect()
}

/// longest ATG..stop frame, bases
fn orf(s: &[u8]) -> usize {
    crate::utilities::gtf_ptc::orf(&s.to_ascii_uppercase()).0
}

/// Is the exon structure of the source there: two of its junctions, spliced or crossed without a gap; the only one it has, or none
/// to have, when the whole transcript is there.
fn strong(r: &Rec, junctions: usize, cover: f64) -> bool {
    r.spliced + r.clean >= 2 || (r.spliced + r.clean == junctions && cover >= COMPLETE)
}

fn structure(r: &Rec, junctions: usize) -> &'static str {
    match (junctions, r.spliced, r.clean) {
        (0, ..) => "one_exon",
        (_, s, c) if s > 0 && s >= c => "spliced",
        (j, _, c) if c >= 2.min(j) => "intronless",
        _ => "fragment",
    }
}

/// primaries on the strand with half of their aligned bases in `blocks`: all of them, and those with MAPQ >= 20
fn reads_at(bam: &str, contig: &str, plus: bool, blocks: &[Iv]) -> Result<(usize, usize)> {
    let (mut n, mut clear) = (0, 0);
    fetch(bam, contig, blocks[0].0, blocks[blocks.len() - 1].1, |r, start| {
        let fl = r.flags();
        if fl.is_secondary() || fl.is_supplementary() {
            return Ok(());
        }
        let (mut p, mut ex) = (start, Vec::new());
        for op in r.cigar().iter() {
            let op = op?;
            let l = op.len() as i64;
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    ex.push((p, p + l));
                    p += l;
                }
                Kind::Deletion | Kind::Skip => p += l,
                _ => {}
            }
        }
        let forward = !fl.is_reverse_complemented() ^ (rustle::bam::record_ts(r) == Some('-'));
        if forward == plus && 2 * shared_bases(blocks, &ex) >= ex.iter().map(|x| x.1 - x.0).sum::<i64>() {
            n += 1;
            clear += r.mapping_quality().is_some_and(|q| q.get() >= 20) as usize;
        }
        Ok(())
    })?;
    Ok((n, clear))
}

pub fn run(a: &Args) -> Result<()> {
    rustle::pool(a.threads)?.install(|| find(a))
}

fn find(a: &Args) -> Result<()> {
    let say = |s: String| eprintln!("[unannotated-copies] {s}");
    let fa = IndexedFasta::open(&a.fasta).with_context(|| format!("open {} and its .fai (rustle fasta-index)", a.fasta))?;
    let models = read_models(&a.models)?;
    ensure!(!models.tx.is_empty(), "{} has no exon lines", a.models);
    let other = a.annot.as_ref().filter(|x| **x != a.models).map(|x| read_models(x)).transpose()?;
    let known = other.as_ref().unwrap_or(&models);
    ensure!(!known.tx.is_empty(), "{:?} has no exon lines", a.annot);
    if let Some(c) = known.tx.values().find(|x| fa.contig_length(&x.contig).is_none()) {
        bail!("contig {} of the annotation is not in {}", c.contig, a.fasta);
    }
    let (known_ex, known_span) = (Index::new(exons(known)), Index::new(spans(known).into_iter()));
    let own_span = Index::new(spans(&models).into_iter());

    // an assembly has no biotypes: there a gene counts as coding by the longest frame of its transcripts (below)
    let coding = |g: &str| a.noncoding || models.biotype.get(g).is_none_or(|b| b == "protein_coding");
    let mut ids = pick(&models, a.top, &coding);
    let graph = match &a.graphs {
        None => Walks::default(),
        Some(d) => {
            let len: HashMap<&str, usize> = models.tx.iter().map(|(t, x)| (t.as_str(), x.len() as usize)).collect();
            let w = walks(d, &len)?;
            ensure!(!w.0.is_empty(), "no path of the graphs in {d} is a transcript of {}", a.models);
            let have: HashSet<&str> = ids.iter().copied().collect();
            ids.extend(models.tx.keys().map(String::as_str).filter(|t| w.0.contains_key(*t) && !have.contains(t) && coding(&models.tx[*t].gene)));
            say(format!("{} transcripts lie on family graphs", w.0.len()));
            w
        }
    };
    let mut qs = queries(&models, ids, &fa)?;
    if !a.noncoding && models.biotype.is_empty() {
        let yes: HashSet<&str> = qs.par_iter().filter(|q| orf(&q.seq) >= CODING).map(|q| q.tx.gene.as_str()).collect();
        qs.retain(|q| yes.contains(q.tx.gene.as_str()));
    }
    say(format!("{} transcripts of {} genes", qs.len(), qs.iter().map(|q| &q.tx.gene).collect::<HashSet<_>>().len()));

    // records; `reach`: the known genes that each source gene's records lie on
    let (mut recs, mut reach, mut seen): (Vec<Rec>, HashMap<&str, HashSet<&str>>, usize) = Default::default();
    let floor = if a.graphs.is_some() { a.min_cover / 2.0 } else { a.min_cover }; // a walk may add short records up
    aligned(a, &qs, |l| {
        seen += 1;
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 12, "a PAF line with {} columns", f.len());
        let i = int(f[0])? as usize;
        let q = qs.get(i).with_context(|| format!("query {i} of the PAF is not one of this run (delete {:?})", a.paf))?;
        ensure!(int(f[1])? == q.seq.len() as i64, "query {i} of the PAF has another length (delete {:?})", a.paf);
        let cg = f[12..].iter().find_map(|t| t.strip_prefix("cg:Z:")).context("a PAF line without cg:Z:")?;
        let r = record(i, &f, cg, &q.seq, &q.juncs)?;
        if r.identity() < a.min_identity || r.m + r.x < a.min_plain {
            return Ok(());
        }
        let bp = r.blocks.iter().map(|b| b.1 - b.0).sum::<i64>() as f64;
        let on = |s: i64| s as f64 >= KNOWN * bp;
        let (n, g) = known_ex.over(&r.contig, r.plus, &r.blocks);
        if on(n) {
            reach.entry(&q.tx.gene).or_default().extend(g);
        } else if r.aligned as f64 >= floor * q.seq.len() as f64 && !(r.contig == q.tx.contig && r.plus == q.tx.plus && on(shared_bases(&r.blocks, &q.tx.exons))) {
            recs.push(r);
        }
        Ok(())
    })?;
    recs.retain(|r| {
        let (s, e) = (r.blocks[0].0, r.blocks[r.blocks.len() - 1].1);
        let g = &qs[r.tx].tx.gene;
        !known_span.hits(&r.contig, r.plus, s, e).any(|(iv, h)| iv.0 <= s && iv.1 >= e && (h == g || reach.get(g.as_str()).is_some_and(|x| x.contains(h))))
    });
    say(format!("{seen} alignments, {} off the known genes", recs.len()));

    let cover = |r: &Rec| r.aligned as f64 / qs[r.tx].seq.len() as f64;
    let mut places: Vec<Place> = groups(&recs)
        .into_par_iter()
        .filter_map(|g| {
            let best = g.iter().map(|&i| &recs[i]).max_by(|x, y| (x.score(), &qs[y.tx].id).cmp(&(y.score(), &qs[x.tx].id)))?;
            // the graph of the family with the best member here
            let on: Vec<(usize, &Rec, &[(Node, i32)])> = g.iter().filter_map(|&i| graph.0.get(qs[recs[i].tx].id).map(|w| (w.0, &recs[i], &w.1[..]))).collect();
            let fam = on.iter().max_by_key(|x| x.1.score()).map(|x| x.0);
            let mine: Vec<(&Rec, &[(Node, i32)], &[u8])> = on.iter().filter(|x| Some(x.0) == fam).map(|x| (x.1, x.2, &qs[x.1.tx].seq[..])).collect();
            let walk = (!mine.is_empty()).then(|| best_walk(&mine));
            // a transcript whose junctions are there goes before a longer one without (a retained intron, a long UTR)
            let firm = |r: &Rec| strong(r, qs[r.tx].juncs.len(), cover(r));
            let single = g.iter().map(|&i| &recs[i]).filter(|r| cover(r) >= a.min_cover).max_by(|x, y| (firm(x), x.score(), &qs[y.tx].id).cmp(&(firm(y), y.score(), &qs[x.tx].id)));
            let by_graph = single.is_none();
            if by_graph {
                let w = walk.as_ref()?;
                let ok = w.members > 1 && w.cover() >= a.min_cover && w.m + w.x >= a.min_plain && w.identity() >= a.min_identity;
                if !ok {
                    return None;
                }
            }
            let best = single.unwrap_or(best);
            let mut more: Vec<&Rec> = g.iter().map(|&i| &recs[i]).filter(|r| qs[r.tx].tx.gene == qs[best.tx].tx.gene && r.tx != best.tx && cover(r) >= a.min_cover && firm(r)).collect();
            more.sort_by(|x, y| y.score().cmp(&x.score()).then(x.tx.cmp(&y.tx)));
            let mut seen = HashSet::from([introns_of(&best.blocks).collect::<Vec<_>>()]);
            more.retain(|r| seen.insert(introns_of(&r.blocks).collect()));
            more.truncate(a.top.saturating_sub(1));
            Some(Place { best, more, walk, by_graph, genes: g.iter().map(|&i| qs[recs[i].tx].tx.gene.as_str()).collect() })
        })
        .collect();
    let good = |p: &Place| strong(p.best, qs[p.best.tx].juncs.len(), cover(p.best));
    let before = places.len();
    places.retain(|p| a.weak || good(p));
    say(format!("{} of {before} places kept{}", places.len(), if a.weak { "" } else { " (the others show less than two junctions of their source)" }));
    let mut per: HashMap<&str, usize> = HashMap::new();
    places.iter().filter(|p| good(p)).for_each(|p| *per.entry(&qs[p.best.tx].tx.gene).or_default() += 1);
    let count = |p: &Place| per.get(qs[p.best.tx].tx.gene.as_str()).copied().unwrap_or(0);
    let before = places.len();
    places.retain(|p| count(p) <= a.max_places);
    say(format!("{} places left out: their genes have more than {} each", before - places.len(), a.max_places));
    places.sort_by(|x, y| (&x.best.contig, x.blocks()[0].0, x.best.plus).cmp(&(&y.best.contig, y.blocks()[0].0, y.best.plus)));

    let symbol = |g: &str| models.name.get(g).or(known.name.get(g)).cloned().unwrap_or_else(|| g.to_string());
    let rows: Vec<(String, String, bool)> = places
        .par_iter()
        .enumerate()
        .map(|(i, p)| {
            let (r, q, b) = (p.best, &qs[p.best.tx], p.blocks());
            let (s, e, strand) = (b[0].0, b[b.len() - 1].1, if r.plus { '+' } else { '-' });
            let (here, there) = (orf(&bases(&fa, &r.contig, r.plus, b)?), orf(&q.seq));
            let (n, clear) = a.bam.as_ref().map(|x| reads_at(x, &r.contig, r.plus, &p.all())).transpose()?.unwrap_or_default();
            let list = |v: BTreeSet<&str>| if v.is_empty() { ".".to_string() } else { v.into_iter().map(&symbol).collect::<BTreeSet<_>>().into_iter().collect::<Vec<_>>().join(",") };
            let host = list(known_span.hits(&r.contig, r.plus, s, e).map(|x| x.1).collect());
            let anti = list(known_ex.over(&r.contig, !r.plus, b).1);
            let model = list(own_span.hits(&r.contig, r.plus, s, e).map(|x| x.1).collect());
            let (cov, ident) = match &p.walk {
                Some(w) if p.by_graph => (w.cover(), w.identity()),
                _ => (cover(r), r.identity()),
            };
            let walk = p.walk.as_ref().map_or(".\t.\t.".into(), |w| format!("{:.3}\t{:.4}\t{}", w.cover(), w.identity(), w.members));
            let (id, st, ext) = (format!("UC{:06}", i + 1), structure(r, q.juncs.len()), if cov >= COMPLETE { "complete" } else { "partial" });
            let expr = if a.bam.is_none() { "." } else if n < EXPRESSED { "no" } else if host == "." { "yes" } else { "in_gene" };
            let share = if there == 0 { ".".into() } else { format!("{:.2}", here as f64 / there as f64) };
            let row = format!(
                "{id}\t{}\t{s}\t{e}\t{strand}\t{ext}\t{st}\t{}\t{}\t{}\t{ident:.4}\t{cov:.3}\t{}\t{}/{}/{}\t{share}\t{}\t{}\t{}\t{host}\t{anti}\t{model}\t{}\t{}\t{walk}\t{n}\t{clear}\t{expr}\n",
                r.contig,
                q.tx.gene,
                symbol(&q.tx.gene),
                q.id,
                b.len(),
                r.spliced,
                r.clean,
                q.juncs.len(),
                r.m + r.x,
                p.genes.len(),
                count(p),
                if good(p) { "junctions" } else { "weak" },
                if p.by_graph { "graph" } else { "model" },
            );
            let mut g = String::new();
            for (k, b) in std::iter::once(b).chain(p.more.iter().map(|r| &r.blocks[..])).enumerate() {
                let at = format!("gene_id \"{id}\"; transcript_id \"{id}.{}\"; copy_of \"{}\"; extent \"{ext}\"; structure \"{st}\"; identity \"{ident:.4}\"; reads \"{n}\";", k + 1, symbol(&q.tx.gene));
                g += &format!("{}\trustle\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at}\n", r.contig, b[0].0 + 1, b[b.len() - 1].1);
                for (x, y) in b {
                    g += &format!("{}\trustle\texon\t{}\t{y}\t.\t{strand}\t.\t{at}\n", r.contig, x + 1);
                }
            }
            Ok((row, g, expr == "yes"))
        })
        .collect::<Result<_>>()?;
    let head = "copy\tcontig\tstart\tend\tstrand\textent\tstructure\tsource_gene\tsource_name\tsource_transcript\tidentity\tcover\texons\tspliced/clean/junctions\torf_share\tcompared_bp\tsource_genes\tplaces_of_source\tinside_gene\tantisense_gene\tmodel_here\tsupport\tevidence\tgraph_cover\tgraph_identity\tgraph_members\treads\tclear_reads\texpressed\n";
    rustle::put_file(&format!("{}.unannotated.tsv", a.out), &(head.to_string() + &rows.iter().map(|r| r.0.as_str()).collect::<String>()))?;
    rustle::put_file(&format!("{}.unannotated.gtf", a.out), &rows.iter().map(|r| r.1.as_str()).collect::<String>())?;
    say(format!("{} places ({} expressed outside known genes, {} by a graph walk alone) -> {}.unannotated.tsv", rows.len(), rows.iter().filter(|r| r.2).count(), places.iter().filter(|p| p.by_graph).count(), a.out));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(tx: usize, f: &str, cg: &str, q: &[u8], j: &[i64]) -> Rec {
        record(tx, &f.split(' ').collect::<Vec<_>>(), cg, q, j).unwrap()
    }

    #[test]
    fn a_record_tells_spliced_from_intronless_on_both_strands() {
        let q = [b'A'; 100];
        let s = rec(0, "0 100 0 100 + c 9999 1000 1600", "40=500N60=", &q, &[40]);
        assert_eq!((s.spliced, s.clean, s.blocks.clone(), structure(&s, 1)), (1, 0, vec![(1000, 1040), (1540, 1600)], "spliced"));
        // minus strand: the genome meets the last 60 query bases first
        let m = rec(0, "0 100 0 100 - c 9999 1000 1600", "60=500N40=", &q, &[40]);
        assert_eq!((m.spliced, m.clean, m.runs[0].q, m.runs[1].q), (1, 0, 99, 39));
        let r = rec(0, "0 100 0 100 + c 9999 1000 1099", "50=1X20=1D29=", &q, &[40]);
        assert_eq!((r.spliced, r.clean, r.m, r.x, r.gaps, structure(&r, 1)), (0, 1, 99, 1, 1, "intronless"));
        assert_eq!(structure(&rec(0, "0 100 45 100 + c 9999 1000 1055", "55=", &q, &[40]), 1), "fragment");
        // a mismatch at a masked base of the model is not counted
        let mut low = q;
        low[50] = b'a';
        assert_eq!(rec(0, "0 100 0 100 + c 9999 1000 1100", "50=1X49=", &low, &[]).x, 0);
    }

    #[test]
    fn records_join_by_bases_not_by_spans() {
        let r = |s: i64, blocks: Vec<Iv>| Rec { contig: "c".into(), plus: true, blocks, m: s, ..Default::default() };
        // the second lies in the intron of the first; the third shares bases with the first's second exon
        let g = groups(&[r(1, vec![(0, 100), (900, 1000)]), r(2, vec![(300, 400)]), r(3, vec![(950, 1100)])]);
        assert_eq!(g, [vec![0, 2], vec![1]]);
    }

    /// A = N0 a N2 c N4, B = N0 b N2 d N4; the place reads N0 a N2 d N4: neither member spells it, one walk does.
    #[test]
    fn a_walk_changes_member_at_a_shared_node() {
        let path = |mid: Node, end: Node| -> Vec<(Node, i32)> {
            [(0, 20), (mid, 1), (4, 20), (end, 1), (8, 20)].iter().flat_map(|&(n, l)| (0..l).map(move |i| (n, i))).collect()
        };
        let (a, b, q) = (path(1, 5), path(2, 6), [b'A'; 62]);
        let ra = rec(0, "0 62 0 62 + c 999 100 162", "41=1X20=", &q, &[]);
        let rb = rec(1, "1 62 0 62 + c 999 100 162", "20=1X41=", &q, &[]);
        let w = best_walk(&[(&ra, &a, &q), (&rb, &b, &q)]);
        assert_eq!((w.m, w.x, w.gaps, w.blocks.clone(), w.members), (62, 0, 0, vec![(100, 162)], 2));
        // one member alone keeps its mismatch
        assert_eq!((best_walk(&[(&ra, &a, &q)]).m, best_walk(&[(&ra, &a, &q)]).x), (61, 1));
        // two halves of a place, one from each member: the walk is longer than either
        let ha = rec(0, "0 62 0 41 + c 999 100 141", "41=", &q, &[]);
        let hb = rec(1, "1 62 21 62 + c 999 121 162", "41=", &q, &[]);
        let w = best_walk(&[(&ha, &a, &q), (&hb, &b, &q)]);
        assert_eq!((w.m, w.x, w.aligned, w.cover()), (62, 0, 62, 1.0));
        // minus strand: the same walk read backwards
        let (ma, mb) = (rec(0, "0 62 0 62 - c 999 100 162", "20=1X41=", &q, &[]), rec(1, "1 62 0 62 - c 999 100 162", "41=1X20=", &q, &[]));
        assert_eq!(best_walk(&[(&ma, &a, &q), (&mb, &b, &q)]).m, 62);
    }

    #[test]
    fn models_come_from_gtf_and_gff3() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str, t: &str| {
            let f = d.path().join(n);
            std::fs::write(&f, t).unwrap();
            f.to_str().unwrap().to_string()
        };
        let g = read_models(&p("a.gtf", "c\tx\ttranscript\t1\t90\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\"; reads \"7\";\nc\tx\texon\t61\t90\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\nc\tx\texon\t1\t30\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\n")).unwrap();
        let t = &g.tx["t"];
        assert_eq!((t.gene.as_str(), t.plus, t.exons.clone(), t.reads), ("g", false, vec![(0, 30), (60, 90)], 7.0));
        let g = read_models(&p("a.gff3", "c\tx\tgene\t1\t90\t.\t+\t.\tID=g;Name=ABC\nc\tx\tmRNA\t1\t90\t.\t+\t.\tID=t;Parent=g\nc\tx\texon\t1\t30\t.\t+\t.\tID=e;Parent=t\nc\tx\tpseudogene\t200\t300\t.\t+\t.\tID=p;Name=P1\nc\tx\texon\t400\t500\t.\t+\t.\tParent=u\n")).unwrap();
        assert_eq!((g.tx["t"].gene.as_str(), g.tx["u"].gene.as_str(), g.name["g"].as_str(), g.bare.len(), g.bare[0].2), ("g", "u", "ABC", 1, (199, 300)));
    }
}

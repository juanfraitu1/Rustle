//! `rustle hap-phase report`, the stage `haplotypes`: the read pass (collect.rs), then per gene the isoform use and junction use
//! by haplotype (stats.rs), and with a genome the phased VCF, the callable regions and a transcript per haplotype. The products
//! get their final names together, PREFIX.hap.genes.tsv last; the last line on stdout is the stage's summary.
//! `--indels` (rows 2407 / 2412): linked insertions and deletions merged into the VCF, in genes whose own block is PASS, and
//! carried by the sequences; the substitution rows are untouched.
use super::collect::{collect, Rules, Tables, COV, INDELS, READS, SITES, VARS};
use super::stats::{chi2_p, fisher_p};
use crate::usage::stats::bh;
use super::{contigs_of, Iv, Q_MAX};
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use rustle::{create, py_g};
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::io::Write as _;

const MIN_JUNCTION_READS: u64 = 3;
const DPSI_MIN: f64 = 0.3;
const MIN_HAP_READS: u64 = 2;

#[derive(clap::Args)]
pub struct Args {
    pub gtf: String,
    pub bam: String,
    pub prefix: String,
    pub threads: usize,
    /// family tables (comma-separated): genes on their `chr:from-to` spans are left out
    #[arg(long, default_value = "")]
    pub fam: String,
    /// also PREFIX.hap.sites.tsv and PREFIX.hap.usage.tsv, what `compare` reads
    #[arg(long)]
    pub extra: bool,
    /// genome: also the phased products (VCF, callable BED, transcripts by haplotype)
    #[arg(long, default_value = "")]
    pub fasta: String,
    /// BED of regions with one copy in this individual (chrX / chrY of a male outside the pseudoautosomal regions): PASS and lone
    /// sites there get FILTER onecopy (register 2574)
    #[arg(long, default_value = "")]
    pub one_copy: String,
    /// a `third` block is PASS when it is clean: no PASS site of the gene inside its span, pure sites, balanced, not all A>G (register 2577)
    #[arg(long)]
    pub keep_clean_third: bool,
    #[command(flatten)]
    pub rules: Rules,
}

/// ({gene: [(transcript, strand, sorted exons)]} of transcripts with an intron, {gene: strand})
type Tx = (String, String, Vec<Iv>);
fn transcripts(gtf: &str) -> Result<(HashMap<String, Vec<Tx>>, HashMap<String, String>)> {
    // = re.search(k + ' "([^"]*)"', s).group(1): the first occurrence
    fn attr<'a>(s: &'a str, k: &str) -> Result<&'a str> {
        rustle::gtf_attr(s, k).with_context(|| format!("no {k} in {s:?}"))
    }
    let mut ex: HashMap<String, Vec<Iv>> = HashMap::new();
    let mut meta: IndexMap<String, (String, String)> = IndexMap::new();
    for l in std::io::BufRead::lines(super::lines(gtf)?) {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let t = attr(f[8], "transcript_id")?;
            ex.entry(t.to_string()).or_default().push((rustle::int(f[3])? - 1, rustle::int(f[4])?));
            let m = (attr(f[8], "gene_id")?.to_string(), f[6].to_string());
            *meta.entry(t.to_string()).or_default() = m;
        }
    }
    let mut out: HashMap<String, Vec<Tx>> = HashMap::new();
    let mut gs = HashMap::new();
    for (t, (g, strand)) in &meta {
        let mut e = ex.remove(t).unwrap_or_default();
        if e.len() > 1 {
            e.sort();
            out.entry(g.clone()).or_default().push((t.clone(), strand.clone(), e));
        }
        gs.insert(g.clone(), strand.clone());
    }
    Ok((out, gs))
}

struct GeneRow {
    g: String,
    c: String,
    n: usize,
    h0: usize,
    h1: usize,
    ns: i64,
    p: Option<f64>,
}

struct Junction {
    g: String,
    c: String,
    j: Iv,
    u: [u64; 2],
    s: [u64; 2],
    p: f64,
    dpsi: f64,
}

struct Htx {
    g: String,
    c: String,
    t: String,
    strand: String,
    ex: Vec<Iv>,
    cnt: [u64; 3], // haplotype 0, 1, none
}

#[derive(Default)]
struct Stats {
    rd: String,
    genes: Vec<GeneRow>,
    jun: Vec<Junction>,
    htx: Vec<Htx>,
    us: String,
    nr: usize,
    na: usize,
}

/// one read of a gene: haplotype (0 | 1 | 2 = none), start, end, its chain (index into the contig's chains)
type Row = (usize, i64, i64, usize);

/// per intron on >= min reads: (intron, used by any, spanning, used [0, 1], spanning [0, 1])
fn intron_use(rows: &[Row], chains: &[Vec<Iv>], min: u64) -> Vec<(Iv, u64, u64, [u64; 2], [u64; 2])> {
    let mut car: HashMap<Iv, (u64, [u64; 3])> = HashMap::new();
    for &(h, _, _, ch) in rows {
        for j in &chains[ch] {
            let e = car.entry(*j).or_default();
            e.0 += 1;
            e.1[h] += 1;
        }
    }
    let mut keep: Vec<(Iv, (u64, [u64; 3]))> = car.into_iter().filter(|(_, (n, _))| *n >= min).collect();
    keep.sort_by_key(|k| k.0);
    keep.into_iter()
        .map(|(j, (n, u))| {
            let mut s = [0u64; 3];
            for &(h, st, en, _) in rows {
                if st <= j.0 && en >= j.1 {
                    s[h] += 1;
                }
            }
            (j, n, s[0] + s[1] + s[2], [u[0], u[1]], [s[0], s[1]])
        })
        .collect()
}

/// one contig's reads (a gene's rows are together)
fn contig_stats(text: &str, c: &str, tx: &HashMap<String, Vec<Tx>>, extra: bool) -> Result<Stats> {
    let (mut chains, mut by_text): (Vec<Vec<Iv>>, HashMap<&str, usize>) = (Vec::new(), HashMap::new());
    let mut per: IndexMap<&str, (Vec<&str>, Vec<Row>, i64)> = IndexMap::new(); // gene -> (read names, rows, phased sites of its first row)
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let ch = match by_text.get(f[5]) {
            Some(k) => *k,
            None => {
                let v = if f[5] == "." {
                    Vec::new()
                } else {
                    f[5].split(';').map(|x| x.split_once('-').map(|(a, b)| Ok((rustle::int(a)?, rustle::int(b)?))).context("intron")?).collect::<Result<_>>()?
                };
                chains.push(v);
                by_text.insert(f[5], chains.len() - 1);
                chains.len() - 1
            }
        };
        let h = match f[2] {
            "." => 2,
            "0" => 0,
            "1" => 1,
            x => bail!("haplotype {x:?} on {c}"),
        };
        let ns = rustle::int(f[6])?;
        let e = per.entry(f[0]).or_insert_with(|| (Vec::new(), Vec::new(), ns));
        e.0.push(f[1]);
        e.1.push((h, rustle::int(f[3])?, rustle::int(f[4])?, ch));
    }
    let mut out = Stats::default();
    for (g, (names, rows, ns)) in &per {
        let mut hc = [0usize; 3];
        for r in rows {
            hc[r.0] += 1;
        }
        out.nr += rows.len();
        out.na += hc[0] + hc[1];
        for (q, r) in names.iter().zip(rows) {
            if r.0 < 2 {
                writeln!(out.rd, "{g}\t{q}\t{}", r.0)?;
            }
        }
        let two = hc[0] >= 5 && hc[1] >= 5;
        let mut p = None;
        if two {
            // chains with >= 5 reads of the two haplotypes (columns in order of first sight; scipy's are a set's)
            let mut tab: IndexMap<usize, [u64; 2]> = IndexMap::new();
            for h in 0..2 {
                for r in rows.iter().filter(|r| r.0 == h) {
                    tab.entry(r.3).or_default()[h] += 1;
                }
            }
            let m: [Vec<u64>; 2] = std::array::from_fn(|h| tab.values().filter(|v| v[0] + v[1] >= 5).map(|v| v[h]).collect());
            if m[0].len() >= 2 && m.iter().all(|r| r.iter().sum::<u64>() >= 5) {
                p = Some(chi2_p(&m));
            }
            for (j, _, _, u, s) in intron_use(rows, &chains, MIN_JUNCTION_READS) {
                if s[0] == 0 || s[1] == 0 || (u[0] == s[0] && u[1] == s[1]) {
                    continue;
                }
                let p = fisher_p(u[0], s[0] - u[0], u[1], s[1] - u[1]);
                out.jun.push(Junction { g: g.to_string(), c: c.to_string(), j, u, s, p, dpsi: u[1] as f64 / s[1] as f64 - u[0] as f64 / s[0] as f64 });
            }
            if let Some(ts) = tx.get(*g) {
                let mut by: HashMap<(&[Iv], usize), u64> = HashMap::new();
                for r in rows {
                    *by.entry((&chains[r.3], r.0)).or_default() += 1;
                }
                for (t, strand, ex) in ts {
                    let chain: Vec<Iv> = rustle::introns_of(&ex).collect();
                    let cnt = std::array::from_fn(|h| by.get(&(chain.as_slice(), h)).copied().unwrap_or(0));
                    out.htx.push(Htx { g: g.to_string(), c: c.to_string(), t: t.clone(), strand: strand.clone(), ex: ex.clone(), cnt });
                }
            }
        }
        out.genes.push(GeneRow { g: g.to_string(), c: c.to_string(), n: rows.len(), h0: hc[0], h1: hc[1], ns: *ns, p });
        if extra {
            for (j, n, s, u, sh) in intron_use(rows, &chains, 3) {
                writeln!(out.us, "{g}\t{c}\t{}\t{}\t{n}\t{s}\t{}\t{}\t{}\t{}", j.0 + 1, j.1, u[0], sh[0], u[1], sh[1])?;
            }
        }
    }
    Ok(out)
}

fn editing(subs: &[String], strand: &str) -> bool {
    [("AG", "+"), ("TC", "-")].iter().any(|(e, s)| (strand == *s || strand == ".") && subs.iter().all(|x| x == e))
}

fn dense(pos: &[i64], cov: &[Iv]) -> bool {
    let (lo, hi) = (*pos.iter().min().unwrap(), pos.iter().max().unwrap() + 1);
    pos.len() >= 5 && (1000 * pos.len()) as f64 >= 10.0 * cov.iter().map(|(a, b)| 0.max(hi.min(*b) - lo.max(*a))).sum::<i64>() as f64
}

/// `--one-copy` BED rows by contig; an empty path = none.
fn bed_spans(path: &str) -> Result<HashMap<String, Vec<Iv>>> {
    let mut m: HashMap<String, Vec<Iv>> = HashMap::new();
    if !path.is_empty() {
        for l in std::fs::read_to_string(path).with_context(|| format!("read {path}"))?.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.split('\t').collect();
            anyhow::ensure!(f.len() >= 3, "{path}: not a BED row: {l:?}");
            m.entry(f[0].to_string()).or_default().push((rustle::int(f[1])?, rustle::int(f[2])?));
        }
    }
    Ok(m)
}

/// One copy in this individual: a block or a lone site there that no other rule names is no pair of alleles (register 2574).
fn one_copy(f: &'static str, pos: &[i64], one: &[Iv]) -> &'static str {
    if f.is_empty() && pos.iter().any(|p| one.iter().any(|(a, b)| a <= p && p < b)) { "onecopy" } else { f }
}

/// Register 2577: no PASS site of the gene inside the block's span, not all one editing type, every site pure (no read of a group
/// with the other group's base), the changed base on 0.3-0.7 of the block's reads. `c` = per site: group 0 reference, changed; group 1.
fn clean_third(pos: &[i64], subs: &[String], c: &[Vec<i64>], pass: &[i64]) -> bool {
    let (lo, hi) = (*pos.iter().min().unwrap(), *pos.iter().max().unwrap());
    let (alt, all): (i64, i64) = (c.iter().map(|x| x[1] + x[3]).sum(), c.iter().map(|x| x.iter().sum::<i64>()).sum());
    !pass.iter().any(|p| lo <= *p && *p <= hi)
        && !(["AG", "TC"].iter().any(|e| subs.iter().all(|s| s == e)))
        && c.iter().all(|x| x[0].min(x[1]) == 0 && x[2].min(x[3]) == 0)
        && 10 * alt >= 3 * all
        && 10 * alt <= 7 * all
}

/// c = reads with the reference | changed base on haplotype 0, on 1 (of the block), on neither. A site that links to no other is not phased
#[allow(clippy::too_many_arguments)]
fn vcf_row(chrom: &str, p: i64, r: &str, alt: &str, side: i64, nsites: i64, ps: i64, gene: &str, c: &[i64], flt: &str, hap: bool) -> String {
    let (gt, ps) = if nsites > 1 { (if side == 0 { "1|0" } else { "0|1" }, ps.to_string()) } else { ("0/1", ".".to_string()) };
    let flt = if !flt.is_empty() { flt } else if nsites < 2 { "lone" } else { "PASS" };
    format!(
        "{chrom}\t{}\t.\t{r}\t{alt}\t.\t{flt}\tGENE={gene};BS={nsites}{}\tGT:PS:AD:HC\t{gt}:{ps}:{},{}:{},{},{},{}\n",
        p + 1,
        if hap { ";HAP" } else { "" },
        c[0] + c[2] + c[4],
        c[1] + c[3] + c[5],
        c[0],
        c[1],
        c[2],
        c[3]
    )
}

type Sites = HashMap<String, Vec<(i64, String, i64)>>; // gene -> (position, changed base, its haplotype)

/// one contig of the VCF
#[derive(Default)]
struct Vcf {
    text: String,
    sites: Sites,                    // of the genes' own haplotypes, where those are PASS
    nv: HashMap<&'static str, u64>,  // rows by FILTER
    seen: HashSet<i64>,              // positions written
    own: Vec<(String, (i64, i64))>,  // per PASS row of a gene's own block: gene, (phase set, linked sites)
}

fn vcf_contig(t: &Tables, c: &str, fa: &rustle::genome::IndexedFasta, fasta: &str, gs: &HashMap<String, String>, one: &[Iv], keep_third: bool) -> Result<Vcf> {
    let mut rows: Vec<(Vec<&str>, i64, String)> = Vec::new(); // fields, position, reference base
    for l in t[VARS].lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let p = rustle::int(f[2])?;
        let r = fa.fetch(c, p, p + 1).with_context(|| format!("{fasta} has no contig {c}"))?;
        rows.push((f, p, String::from_utf8_lossy(&r).to_uppercase()));
    }
    let mut blk: IndexMap<(&str, &str), Vec<usize>> = IndexMap::new();
    for (k, r) in rows.iter().enumerate() {
        blk.entry((r.0[0], r.0[12])).or_default().push(k);
    }
    let sp: IndexMap<(&str, &str), Iv> = blk.iter().filter(|(_, v)| v.len() > 1).map(|(k, v)| (*k, (v.iter().map(|x| rows[*x].1).min().unwrap(), v.iter().map(|x| rows[*x].1).max().unwrap()))).collect();
    let mut cov: HashMap<String, Vec<Iv>> = HashMap::new();
    for l in t[COV].lines() {
        let f: Vec<&str> = l.split_whitespace().collect();
        cov.entry(f[3].to_string()).or_default().push((rustle::int(f[1])?, rustle::int(f[2])?));
    }
    let none = Vec::new();
    let mut flt: HashMap<(&str, &str), &'static str> = HashMap::new();
    for (k, v) in &blk {
        let subs: Vec<String> = v.iter().map(|x| format!("{}{}", rows[*x].2, rows[*x].0[3])).collect();
        let pos: Vec<i64> = v.iter().map(|x| rows[*x].1).collect();
        let f = if editing(&subs, gs.get(k.0).map_or(".", |s| s.as_str())) {
            "editing"
        } else if dense(&pos, cov.get(k.0).unwrap_or(&none)) {
            "dense"
        } else if let Some(&(a, b)) = sp.get(k) {
            let kb = rustle::int(k.1)?;
            let mut third = false;
            for (j, (x, y)) in &sp {
                third |= j.0 == k.0 && rustle::int(j.1)? < kb && *x <= b && a <= *y;
            }
            if third { "third" } else { "" }
        } else {
            ""
        };
        flt.insert(*k, f);
    }
    // register 2577 (opt-in): a `third` block that is a second phase block of the gene, not a third group of reads
    let mut pass: HashMap<&str, Vec<i64>> = HashMap::new();
    for (k, v) in blk.iter().filter(|(k, v)| v.len() > 1 && flt[*k].is_empty()) {
        pass.entry(k.0).or_default().extend(v.iter().map(|x| rows[*x].1));
    }
    for (k, v) in &blk {
        let mut f = flt[k];
        if keep_third && f == "third" {
            let c: Vec<Vec<i64>> = v.iter().map(|x| rows[*x].0[6..10].iter().map(|n| rustle::int(n)).collect::<Result<_>>()).collect::<Result<_>>()?;
            let subs: Vec<String> = v.iter().map(|x| format!("{}{}", rows[*x].2, rows[*x].0[3])).collect();
            let pos: Vec<i64> = v.iter().map(|x| rows[*x].1).collect();
            if clean_third(&pos, &subs, &c, pass.get(k.0).map_or(&[][..], |p| p.as_slice())) {
                f = "";
            }
        }
        let pos: Vec<i64> = v.iter().map(|x| rows[*x].1).collect();
        flt.insert(*k, one_copy(f, &pos, one));
    }
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|x| rows[*x].1);
    let mut out = Vcf::default();
    for x in order {
        let (f, p, r) = &rows[x];
        let (g, n, k) = (f[0], rustle::int(f[5])?, (f[0], f[12]));
        let fl = flt[&k];
        if n > 1 && f[12] == "0" && fl.is_empty() {
            out.sites.entry(g.to_string()).or_default().push((*p, f[3].to_string(), rustle::int(f[4])?));
        }
        if !out.seen.insert(*p) {
            continue; // two genes at one position: the first is written
        }
        *out.nv.entry(if !fl.is_empty() { fl } else if n < 2 { "lone" } else { "PASS" }).or_default() += 1;
        let c6: Vec<i64> = f[6..12].iter().map(|v| rustle::int(v)).collect::<Result<_>>()?;
        let ps = blk[&k].iter().map(|y| rows[*y].1).min().unwrap() + 1;
        let hap = n > 1 && f[12] == "0";
        if hap && fl.is_empty() {
            out.own.push((g.to_string(), (ps, n)));
        }
        out.text.push_str(&vcf_row(c, *p, r, f[3], rustle::int(f[4])?, n, ps, g, &c6, fl, hap));
    }
    Ok(out)
}

/// position (first deleted base, or the base an insertion precedes), D | I, length, inserted bases, haplotype
type Indel = (i64, u8, i64, String, i64);

/// `anchor` = the reference from p - 1 on (the base before, then the deleted bases); car / cov = reads carrying / covering, by haplotype
fn indel_row(chrom: &str, (p, kind, _, ins, side): &Indel, anchor: &str, car: [i64; 2], cov: [i64; 2], (ps, bs): (i64, i64), gene: &str) -> String {
    let (r, alt) = if *kind == b'D' { (anchor, anchor[..1].to_string()) } else { (&anchor[..1], format!("{}{ins}", &anchor[..1])) };
    let (gt, k) = (if *side == 0 { "1|0" } else { "0|1" }, car[0] + car[1]);
    format!("{chrom}\t{p}\t.\t{r}\t{alt}\t.\tPASS\tGENE={gene};BS={bs};HAP;INDEL\tGT:PS:AD:HC\t{gt}:{ps}:{},{k}:{},{},{},{}\n", cov[0] + cov[1] - k, cov[0] - car[0], car[0], cov[1] - car[1], car[1])
}

/// One contig's linked indels in the genes of `own`, genes in the order of their covered spans: (gene, indel, VCF row).
fn indels_of(t: &Tables, c: &str, fa: &rustle::genome::IndexedFasta, own: &HashMap<String, (i64, i64)>) -> Result<Vec<(String, Indel, String)>> {
    let mut span: IndexMap<&str, Iv> = IndexMap::new();
    for l in t[COV].lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if own.contains_key(f[3]) {
            let s = span.entry(f[3]).or_insert((i64::MAX, 0));
            *s = (s.0.min(rustle::int(f[1])?), s.1.max(rustle::int(f[2])?));
        }
    }
    span.sort_by(|_, a, _, b| a.cmp(b));
    let mut per: HashMap<&str, Vec<(Indel, String)>> = HashMap::new();
    for l in t[INDELS].lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let Some(&block) = own.get(f[0]) else { continue };
        let v: Vec<i64> = [2, 4, 6, 7, 8, 9].iter().map(|k| rustle::int(f[*k])).collect::<Result<_>>()?;
        let x: Indel = (v[0], f[3].as_bytes()[0], v[1], if f[5] == "." { String::new() } else { f[5].to_string() }, i64::from(v[2] < v[3]));
        let anchor = fa.fetch(c, x.0 - 1, x.0 + if x.1 == b'D' { x.2 } else { 0 }).with_context(|| format!("the genome has no contig {c}"))?;
        let row = indel_row(c, &x, &String::from_utf8_lossy(&anchor).to_uppercase(), [v[2], v[3]], [v[4], v[5]], block, f[0]);
        per.entry(f[0]).or_default().push((x, row));
    }
    Ok(span.keys().flat_map(|g| per.remove(g).unwrap_or_default().into_iter().map(|(x, row)| (g.to_string(), x, row))).collect())
}

/// The exons' reference sequence with haplotype h's base at each phased site and its linked indels: a deletion is cut at the exon's
/// ends, an insertion needs a base of the exon on both sides.
fn hap_seq(seqs: &[Vec<u8>], ex: &[Iv], sites: &[&(i64, String, i64)], h: i64, strand: &str, indels: &[&Indel]) -> String {
    let mut ind: Vec<&Indel> = indels.iter().copied().filter(|x| x.4 == h).collect();
    ind.sort_by(|a, b| b.cmp(a)); // from the right: the positions before stay valid
    let mut q: Vec<u8> = Vec::new();
    for (s, &(a, b)) in seqs.iter().zip(ex) {
        let mut e: Vec<u32> = s.iter().map(|x| u32::from(x.to_ascii_uppercase())).collect();
        for (p, base, side) in sites {
            if a <= *p && *p < b && *side == h {
                e[(p - a) as usize] = u32::from(base.as_bytes()[0]); // a changed base is one letter
            }
        }
        for (k, (p, kind, n, _, _)) in ind.iter().enumerate() {
            let at = |x: i64| ((x - a) as usize).min(e.len()); // deletions that overlap leave fewer bases than positions
            if *kind == b'I' && a < *p && *p < b {
                let i = at(*p);
                e.insert(i, 256 + k as u32); // the inserted bases as one element, so that a deletion over it counts it once
            } else if *kind == b'D' && a.max(*p) < b.min(p + n) {
                let (i, j) = (at(a.max(*p)), at(b.min(p + n)));
                e.drain(i..j);
            }
        }
        for x in e {
            if x < 256 { q.push(x as u8) } else { q.extend(ind[x as usize - 256].3.bytes()) }
        }
    }
    if strand == "-" {
        q.reverse();
        for x in &mut q {
            *x = match *x {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                o => o,
            };
        }
    }
    String::from_utf8_lossy(&q).into_owned()
}

const VCF_HEAD: &str = concat!(
    "##FILTER=<ID=lone,Description=\"A site that links to no other site: nothing confirms it; not phased\">\n",
    "##FILTER=<ID=editing,Description=\"Every site of the block is A>G on the transcript strand: edited against unedited reads, not two haplotypes\">\n",
    "##FILTER=<ID=dense,Description=\"A block of 5 or more sites at 10 or more per kb of covered sequence: a second sequence at the place (another copy, reads of another sample), not an allele\">\n",
    "##FILTER=<ID=onecopy,Description=\"The place has one copy in this individual (--one-copy BED): two groups of reads there are not two alleles\">\n",
    "##FILTER=<ID=third,Description=\"The block lies inside the span of an earlier block of the gene: a third group of reads at one place (another copy, or editing)\">\n",
    "##INFO=<ID=HAP,Number=0,Type=Flag,Description=\"The block is the gene's two haplotypes of PREFIX.hap.reads.tsv.gz (same numbers)\">\n",
    "##INFO=<ID=GENE,Number=1,Type=String,Description=\"Gene of the assembly\">\n##INFO=<ID=BS,Number=1,Type=Integer,Description=\"Linked sites in the block (phase set)\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype; left allele = haplotype 0 of the block\">\n",
    "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set: position of the first site of the block\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reads with the reference base, with the changed base\">\n",
    "##FORMAT=<ID=HC,Number=4,Type=Integer,Description=\"Reads of haplotype 0 of the block with the reference base, with the changed base; the same for haplotype 1\">\n",
);

const INDEL_HEAD: &str = "##INFO=<ID=INDEL,Number=0,Type=Flag,Description=\"Insertion or deletion linked to the gene's haplotypes: 0.9 of its reads on one, 0.9 of the covering reads without it on the other (HAP_INDELS=1)\">\n";

/// The products that need the genome; returns the log's tail
fn phased(a: &Args, chroms: &[String], tables: &[Tables], htx: &[Htx], gs: &HashMap<String, String>, pool: &rayon::ThreadPool) -> Result<String> {
    let (prefix, fasta, indels) = (&a.prefix, &a.fasta, a.rules.indels);
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let len: HashMap<String, u64> = contigs_of(&a.bam)?.into_iter().collect();
    let mut w = create(&format!("{prefix}.hap.vcf.tmp"))?;
    write!(w, "##fileformat=VCFv4.2\n##source=rustle haplotypes (hap_phase.py)\n##reference={fasta}\n")?;
    for c in chroms {
        writeln!(w, "##contig=<ID={c},length={}>", len[c])?;
    }
    let base = prefix.rsplit('/').next().unwrap_or(prefix);
    write!(w, "{VCF_HEAD}{}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{base}\n", if indels { INDEL_HEAD } else { "" })?;
    let one = bed_spans(&a.one_copy)?;
    let parts: Vec<Vcf> = pool.install(|| chroms.par_iter().zip(tables).map(|(c, t)| vcf_contig(t, c, &fa, fasta, gs, one.get(c).map_or(&[][..], |v| v.as_slice()), a.keep_clean_third)).collect::<Result<_>>())?;
    let mut own: HashMap<String, (i64, i64)> = HashMap::new(); // the first PASS row of each gene's own block
    if indels {
        for (g, b) in parts.iter().flat_map(|p| &p.own) {
            own.entry(g.clone()).or_insert(*b);
        }
    }
    let (mut sites, mut nv, mut seen, mut ni): (Sites, HashMap<&str, u64>, usize, usize) = Default::default();
    let mut ind: HashMap<String, Vec<Indel>> = HashMap::new();
    for ((c, t), p) in chroms.iter().zip(tables).zip(parts) {
        if indels {
            let pos = |l: &str| rustle::int(l.split('\t').nth(1).context("VCF row")?);
            let mut body: Vec<(i64, bool, String)> = p.text.split_inclusive('\n').map(|l| Ok((pos(l)?, false, l.to_string()))).collect::<Result<_>>()?;
            let mut rows: HashSet<(i64, String)> = HashSet::new();
            for (g, x, row) in indels_of(t, c, &fa, &own)? {
                if rows.insert((x.0, row.split('\t').skip(3).take(2).collect::<Vec<_>>().join("\t"))) {
                    body.push((x.0, true, row)); // two genes at one place: the first is written
                    ni += 1;
                }
                ind.entry(g).or_default().push(x);
            }
            body.sort();
            for (_, _, l) in body {
                w.write_all(l.as_bytes())?;
            }
        } else {
            w.write_all(p.text.as_bytes())?;
        }
        sites.extend(p.sites);
        for (k, v) in p.nv {
            *nv.entry(k).or_default() += v;
        }
        seen += p.seen.len();
    }
    w.flush()?;
    let mut w = create(&format!("{prefix}.hap.callable.bed.tmp"))?;
    for t in tables {
        let mut ls: Vec<(i64, &str)> = t[COV].split_inclusive('\n').map(|l| Ok((rustle::int(l.split('\t').nth(1).context("cov")?)?, l))).collect::<Result<_>>()?;
        ls.sort_by_key(|x| x.0);
        for (_, l) in ls {
            w.write_all(l.as_bytes())?;
        }
    }
    w.flush()?;
    let mut nt = 0;
    let (mut tab, mut gt, mut fo) = (create(&format!("{prefix}.hap.transcripts.tsv.tmp"))?, create(&format!("{prefix}.hap.gtf.tmp"))?, create(&format!("{prefix}.hap.fa.tmp"))?);
    tab.write_all(b"gene\ttranscript\tchrom\tstrand\thaplotype0_reads\thaplotype1_reads\tunassigned_reads\tlinked_sites_in_gene\tlinked_sites_in_exons\n")?;
    let (none, no_indel) = (Vec::new(), Vec::new());
    for x in htx {
        let (g, c, t, strand, ex, cnt) = (&x.g, &x.c, &x.t, &x.strand, &x.ex, &x.cnt);
        let sg = sites.get(g).unwrap_or(&none);
        let inx: Vec<&(i64, String, i64)> = sg.iter().filter(|s| ex.iter().any(|(a, b)| *a <= s.0 && s.0 < *b)).collect();
        let idx: Vec<&Indel> = ind.get(g).unwrap_or(&no_indel).iter().filter(|x| ex.iter().any(|&(a, b)| if x.1 == b'I' { a < x.0 && x.0 < b } else { a < x.0 + x.2 && x.0 < b })).collect();
        writeln!(tab, "{g}\t{t}\t{c}\t{strand}\t{}\t{}\t{}\t{}\t{}", cnt[0], cnt[1], cnt[2], sg.len(), inx.len())?;
        if sg.is_empty() {
            continue;
        }
        let seqs: Vec<Vec<u8>> = ex.iter().map(|(a, b)| fa.fetch(c, *a, *b).with_context(|| format!("{fasta} has no contig {c}"))).collect::<Result<_>>()?;
        for h in 0..2usize {
            if cnt[h] < MIN_HAP_READS {
                continue;
            }
            nt += 1;
            let k = idx.iter().filter(|x| x.4 == h as i64).count();
            let (gi, fi) = if indels { (format!(" linked_indels \"{k}\";"), format!(" linked_indels={k}")) } else { Default::default() };
            let at = format!("gene_id \"{g}\"; transcript_id \"{t}.h{h}\"; source_transcript \"{t}\"; haplotype \"{h}\"; haplotype_reads \"{}\"; other_haplotype_reads \"{}\"; linked_sites \"{}\";{gi}", cnt[h], cnt[1 - h], inx.len());
            writeln!(gt, "{c}\trustle_hap\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at}", ex[0].0 + 1, ex[ex.len() - 1].1)?;
            for (a, b) in ex {
                writeln!(gt, "{c}\trustle_hap\texon\t{}\t{b}\t.\t{strand}\t.\t{at}", a + 1)?;
            }
            writeln!(fo, ">{t}.h{h} gene={g} haplotype={h} reads={} linked_sites={}{fi}\n{}", cnt[h], inx.len(), hap_seq(&seqs, ex, &inx, h as i64, strand, &idx))?;
        }
    }
    for f in [&mut tab, &mut gt, &mut fo] {
        f.flush()?;
    }
    let n = |k: &str| nv.get(k).copied().unwrap_or(0);
    let ds = n("dense") as f64 / 1.max(n("dense") + n("PASS")) as f64; // 0.03-0.06 in five clean libraries, 0.32 in one with reads of another species (row 2332)
    let warn = if ds >= 0.15 && n("dense") + n("PASS") >= 200 {
        format!("; WARNING: dense blocks hold {ds:.2} of the block sites (0.03-0.06 in clean libraries): reads of another sample or species in this library? PASS is not reliable here; see HAP_MAX_SUBS")
    } else {
        String::new()
    };
    Ok(format!(
        "{warn}; phased products: {seen} sites in {prefix}.hap.vcf ({}{}), {nt} transcripts by haplotype in {prefix}.hap.gtf",
        ["PASS", "dense", "third", "editing", "lone", "onecopy"].iter().filter(|k| **k != "onecopy" || n(k) > 0).map(|k| format!("{k} {}", n(k))).collect::<Vec<_>>().join(", "),
        if indels { format!("; {ni} linked indels") } else { String::new() }
    ))
}

/// The first 200 primary or supplementary records with a CIGAR have no M: the sites are the X operations
fn check_eqx(bam: &str) -> Result<()> {
    let mut reader = rustle::bam::open_bam(bam, 1).with_context(|| format!("open {bam}"))?;
    reader.read_header()?;
    let (mut rec, mut n) = (noodles_bam::Record::default(), 0);
    while n < 200 && reader.read_record(&mut rec)? > 0 {
        if rec.cigar().is_empty() || rec.flags().is_secondary() {
            continue;
        }
        for op in rec.cigar().iter() {
            if op?.kind() == Kind::Match {
                eprintln!("hap-phase: {bam} has M in its CIGARs; map with --eqx (= / X)");
                std::process::exit(1);
            }
        }
        n += 1;
    }
    Ok(())
}

pub fn report(a: &Args) -> Result<()> {
    let prefix = &a.prefix;
    check_eqx(&a.bam)?;
    // the BAM header's (= FASTA's) contig order
    let mut named = HashSet::new();
    for l in std::io::BufRead::split(super::lines(&a.gtf)?, b'\n') {
        let l = l?;
        if l.first() != Some(&b'#') {
            named.insert(String::from_utf8_lossy(l.split(|x| *x == b'\t').next().unwrap_or(&[])).into_owned());
        }
    }
    let chroms: Vec<String> = contigs_of(&a.bam)?.into_iter().map(|(c, _)| c).filter(|c| named.contains(c)).collect();
    let pool = rustle::pool(a.threads)?;
    let mut tables = collect(&a.gtf, &a.bam, &chroms, &a.fam, &a.rules, &pool)?;
    let (tx, gs) = if a.fasta.is_empty() { Default::default() } else { transcripts(&a.gtf)? };
    let parts: Vec<Stats> = pool.install(|| chroms.par_iter().zip(&mut tables).map(|(c, t)| contig_stats(&std::mem::take(&mut t[READS]), c, &tx, a.extra)).collect::<Result<_>>())?;
    {
        let path = format!("{prefix}.hap.reads.tsv.gz.tmp");
        let mut w = std::io::BufWriter::new(flate2::write::GzEncoder::new(std::fs::File::create(&path).with_context(|| format!("create {path}"))?, flate2::Compression::default()));
        w.write_all(b"gene\tread\thaplotype\n")?;
        for p in &parts {
            w.write_all(p.rd.as_bytes())?;
        }
        w.into_inner().map_err(|e| e.into_error())?.finish()?;
    }
    if a.extra {
        let mut w = create(&format!("{prefix}.hap.usage.tsv.tmp"))?;
        w.write_all(b"gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\n")?;
        for p in &parts {
            w.write_all(p.us.as_bytes())?;
        }
        w.flush()?;
        let mut w = create(&format!("{prefix}.hap.sites.tsv.tmp"))?;
        w.write_all(b"gene\tchrom\tposition\tchanged_base\thaplotype_of_changed_base\n")?;
        for t in &tables {
            w.write_all(t[SITES].as_bytes())?;
        }
        w.flush()?;
    }
    let (mut genes, mut jun, mut htx, mut nr, mut na) = (Vec::new(), Vec::new(), Vec::new(), 0, 0);
    for p in parts {
        genes.extend(p.genes);
        jun.extend(p.jun);
        htx.extend(p.htx);
        nr += p.nr;
        na += p.na;
    }
    let more = if a.fasta.is_empty() { String::new() } else { phased(a, &chroms, &tables, &htx, &gs, &pool)? };
    let nt = genes.iter().filter(|x| x.p.is_some()).count();
    let (mut ni, mut nj) = (0, 0);
    let mut w = create(&format!("{prefix}.hap.genes.tsv.tmp"))?;
    w.write_all(b"gene\tchrom\treads\thaplotype0_reads\thaplotype1_reads\tphased_sites\tisoform_use_p\tisoform_use_call\n")?;
    for x in &genes {
        let call = x.p.is_some_and(|p| p < 0.05 / nt as f64);
        ni += usize::from(call);
        let (p, cl) = x.p.map_or(("NA".to_string(), "NA".to_string()), |p| (py_g(p, 3), u8::from(call).to_string()));
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{p}\t{cl}", x.g, x.c, x.n, x.h0, x.h1, x.ns)?;
    }
    w.flush()?;
    let qs = bh(&jun.iter().map(|t| t.p).collect::<Vec<_>>());
    let mut w = create(&format!("{prefix}.hap.junctions.tsv.tmp"))?;
    w.write_all(b"gene\tchrom\tintron_start\tintron_end\tused0\tspanning0\tused1\tspanning1\tp\tq\tdifference\tcall\n")?;
    for (t, q) in jun.iter().zip(&qs) {
        let call = *q < Q_MAX && t.dpsi.abs() >= DPSI_MIN;
        nj += usize::from(call);
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}", t.g, t.c, t.j.0 + 1, t.j.1, t.u[0], t.s[0], t.u[1], t.s[1], py_g(t.p, 3), py_g(*q, 3), t.dpsi, u8::from(call))?;
    }
    w.flush()?;
    drop(w);
    // every product under its final name only now, hap.genes.tsv last
    for x in ["usage.tsv", "sites.tsv", "vcf", "callable.bed", "transcripts.tsv", "gtf", "fa", "reads.tsv.gz", "junctions.tsv", "genes.tsv"] {
        let t = format!("{prefix}.hap.{x}.tmp");
        if std::path::Path::new(&t).exists() {
            std::fs::rename(&t, format!("{prefix}.hap.{x}")).with_context(|| format!("rename {t}"))?;
        }
    }
    println!(
        "{} genes with >= 20 reads, two haplotypes in {}, {na} of {nr} reads assigned; isoform use differs in {ni} of {nt} genes; {nj} allele-specific junctions of {} tested{more}",
        genes.len(),
        genes.iter().filter(|x| x.h0 >= 5 && x.h1 >= 5).count(),
        jun.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn editing_and_dense_blocks() {
        assert!(editing(&["AG".into(), "AG".into()], "+") && editing(&["TC".into()], "-") && !editing(&["AG".into()], "-") && !editing(&["AG".into(), "TC".into()], "."));
        assert!(dense(&[100, 110, 120, 130, 140], &[(0, 1000)]) && !dense(&[100, 300, 500, 700, 900], &[(0, 1000)]) && dense(&[100, 300, 500, 700, 900], &[(0, 150), (850, 1000)]));
    }

    #[test]
    fn rows_and_sequences() {
        let s = [(11, "T".to_string(), 0), (21, "G".to_string(), 1), (50, "A".to_string(), 0)];
        let r: Vec<&(i64, String, i64)> = s.iter().collect();
        let seqs = [b"acgt".to_vec(), b"ttaa".to_vec()];
        assert_eq!(hap_seq(&seqs, &[(10, 14), (20, 24)], &r, 0, "+", &[]), "ATGTTTAA");
        assert_eq!(hap_seq(&seqs, &[(10, 14), (20, 24)], &r[..2], 1, "-", &[]), "TTCAACGT");
        assert_eq!(vcf_row("c", 9, "A", "G", 1, 3, 4, "g1", &[5, 0, 1, 6, 2, 2], "", false), "c\t10\t.\tA\tG\t.\tPASS\tGENE=g1;BS=3\tGT:PS:AD:HC\t0|1:4:8,8:5,0,1,6\n");
        let c = |v: &[[i64; 4]]| v.iter().map(|x| x.to_vec()).collect::<Vec<_>>();
        let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        assert!(clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[0, 6, 6, 0], [0, 5, 7, 0]]), &[5, 25]));
        assert!(!clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[0, 6, 6, 0], [0, 5, 7, 0]]), &[15]), "a PASS site inside");
        assert!(!clean_third(&[10, 20], &s(&["AG", "AG"]), &c(&[[0, 6, 6, 0], [0, 5, 7, 0]]), &[]), "all editing type");
        assert!(!clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[1, 6, 6, 0], [0, 5, 7, 0]]), &[]), "impure");
        assert!(!clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[0, 2, 9, 0], [0, 2, 9, 0]]), &[]), "share under 0.3");
        assert_eq!([one_copy("", &[5, 30], &[(30, 40)]), one_copy("", &[5, 40], &[(30, 40)]), one_copy("editing", &[30], &[(30, 40)]), one_copy("", &[30], &[])], ["onecopy", "", "editing", ""]);
        assert!(vcf_row("c", 9, "A", "G", 0, 1, 10, "g1", &[0; 6], "", false).contains("\tlone\t") && vcf_row("c", 9, "A", "G", 0, 1, 10, "g1", &[0; 6], "", false).contains("0/1:.:"));
    }

    #[test]
    fn indel_rows_and_sequences() {
        let x = |p, kind, n, ins: &str, h| -> Indel { (p, kind, n, ins.to_string(), h) };
        assert_eq!(indel_row("c", &x(10, b'D', 2, "", 1), "ACG", [0, 6], [7, 6], (4, 3), "g1"), "c\t10\t.\tACG\tA\t.\tPASS\tGENE=g1;BS=3;HAP;INDEL\tGT:PS:AD:HC\t0|1:4:7,6:7,0,0,6\n");
        assert_eq!(indel_row("c", &x(10, b'I', 2, "TT", 0), "A", [6, 0], [6, 7], (4, 3), "g1"), "c\t10\t.\tA\tATT\t.\tPASS\tGENE=g1;BS=3;HAP;INDEL\tGT:PS:AD:HC\t1|0:4:7,6:0,6,7,0\n");
        let (seqs, ex) = ([b"acgtacgt".to_vec(), b"ttaa".to_vec()], [(10, 18), (20, 24)]);
        let all = [x(12, b'D', 2, "", 0), x(16, b'I', 2, "GG", 0), x(17, b'D', 5, "", 0), x(22, b'I', 1, "C", 1), x(20, b'I', 1, "C", 0)];
        let all: Vec<&Indel> = all.iter().collect();
        assert_eq!(hap_seq(&seqs, &ex, &[&(11, "T".to_string(), 0)], 0, "+", &all), "ATACGGGAA"); // the deletion at 17 runs into the second exon
        assert_eq!(hap_seq(&seqs, &ex, &[], 1, "+", &all), "ACGTACGTTTCAA");
        // a deletion over an insertion takes the inserted bases and one reference base less
        assert_eq!(hap_seq(&seqs[..1], &ex[..1], &[], 0, "+", &[&x(13, b'I', 2, "GG", 0), &x(12, b'D', 2, "", 0)]), "ACTACGT");
    }
}

//! `bam_tables hap-collect`: the read-collecting half of tools/hap_phase.py (`collect`, one call per contig
//! there), register 2380. Per gene of the assembly: its primary reads, two haplotypes from linked substitutions (`phase`),
//! and the four tables the script's report reads (DIR/I.tsv, .sites, .vars, .cov; I = the contig's line in CONTIGS).
//! `--indels` (register 2412): a fifth table, DIR/I.tsv.indels, the insertions and deletions linked to a gene's haplotypes.
//! Same bytes as the script; genes are read in pieces of about 2 Mb across all contigs, not one process per contig.
use super::{int, lines, records_before, Iv};
use anyhow::{Context, Result};
use indexmap::IndexMap;
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::io::BufRead as _;

const MIN_ALT: u32 = 5;
const MIN_DEPTH: i64 = 12;
const CAP: f64 = 2000.0;
const MAPQ: u8 = 20;

pub struct Rules {
    pub link: i64,
    pub link_share: f64,
    pub max_subs: f64,
    pub indels: bool,
    /// reads that must carry the changed base (5), and the lower edge of its share of the covering reads (0.2; the upper edge mirrors it)
    pub min_alt: u32,
    pub share_lo: f64,
    /// records of a gene above which its reads are sampled down (2000)
    pub cap: f64,
}

#[derive(Clone, Default)]
struct Read {
    subs: Vec<(i64, u8)>, // substitutions by position (ascending)
    bl: Vec<Iv>,          // aligned blocks, 0-based half-open
    intr: Vec<Iv>,
    seg: Vec<Iv>,                      // --indels: aligned stretches between introns (a deletion does not end one)
    ind: Vec<(u8, i64, i64, Vec<u8>)>, // --indels: D | I, first deleted base or the base an insertion precedes, length, inserted bases
    start: i64,
    end: i64,
}

/// RFC 1321
pub(super) fn md5(msg: &[u8]) -> [u8; 16] {
    const S: [u32; 16] = [7, 12, 17, 22, 5, 9, 14, 20, 4, 11, 16, 23, 6, 10, 15, 21];
    static K: std::sync::LazyLock<[u32; 64]> = std::sync::LazyLock::new(|| std::array::from_fn(|i| ((i as f64 + 1.0).sin().abs() * 4294967296.0) as u32));
    let k = &*K;
    let mut h: [u32; 4] = [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476];
    let mut m = msg.to_vec();
    m.push(0x80);
    while m.len() % 64 != 56 {
        m.push(0);
    }
    m.extend_from_slice(&((msg.len() as u64) * 8).to_le_bytes());
    for chunk in m.chunks(64) {
        let w: [u32; 16] = std::array::from_fn(|i| u32::from_le_bytes([chunk[4 * i], chunk[4 * i + 1], chunk[4 * i + 2], chunk[4 * i + 3]]));
        let [mut a, mut b, mut c, mut d] = h;
        for i in 0..64 {
            let (f, g) = match i / 16 {
                0 => ((b & c) | (!b & d), i),
                1 => ((d & b) | (!d & c), (5 * i + 1) % 16),
                2 => (b ^ c ^ d, (3 * i + 5) % 16),
                _ => (c ^ (b | !d), (7 * i) % 16),
            };
            let x = a.wrapping_add(f).wrapping_add(k[i]).wrapping_add(w[g]);
            (a, d, c) = (d, c, b);
            b = b.wrapping_add(x.rotate_left(S[(i / 16) * 4 + i % 4]));
        }
        h = [h[0].wrapping_add(a), h[1].wrapping_add(b), h[2].wrapping_add(c), h[3].wrapping_add(d)];
    }
    std::array::from_fn(|i| h[i / 4].to_le_bytes()[i % 4])
}

/// Deep genes are sampled by the first 32 bits of the read name's MD5 (its first eight hex digits).
fn md5_first(msg: &[u8]) -> u32 {
    u32::from_be_bytes(*md5(msg).first_chunk().unwrap())
}

/// Not kept when a gene has `n` records and more than CAP of them.
fn sampled_out(name: &[u8], n: u64, cap: f64) -> bool {
    n as f64 > cap && md5_first(name) as f64 / 4294967296.0 >= cap / n as f64
}

struct Phase {
    hap: Vec<Option<u8>>,          // per read
    ph: BTreeMap<i64, i64>,        // the gene's block: site -> +1 (changed base on haplotype 0) | -1
    cand: HashMap<i64, u8>,
    al: Vec<Vec<(i64, i64)>>,      // per read: (site position, +1 changed | -1 reference)
    more: Vec<BTreeMap<i64, i64>>, // further blocks
}

fn side(b: &BTreeMap<i64, i64>, d: &[(i64, i64)]) -> Option<u8> {
    let s: i64 = d.iter().filter_map(|(p, a)| b.get(p).map(|v| v * a)).sum();
    (s != 0).then_some(if s > 0 { 0 } else { 1 })
}

fn phase(reads: &[&Read], rules: &Rules) -> Phase {
    let mut cnt: IndexMap<(i64, u8), u32> = IndexMap::new();
    for r in reads {
        for s in &r.subs {
            *cnt.entry(*s).or_default() += 1;
        }
    }
    let mut cand: HashMap<i64, u8> = HashMap::new();
    for (&(p, b), &n) in &cnt {
        if n >= rules.min_alt && n > cand.get(&p).map_or(0, |c| cnt[&(p, *c)]) {
            cand.insert(p, b);
        }
    }
    let mut pos: Vec<i64> = cand.keys().copied().collect();
    pos.sort_unstable();
    let mut depth = vec![0i64; pos.len()];
    let mut al: Vec<Vec<(usize, i64)>> = Vec::with_capacity(reads.len());
    for r in reads {
        let mut d = Vec::new();
        if let (Some(f), Some(l)) = (r.bl.first(), r.bl.last()) {
            let (lo, hi) = (pos.partition_point(|p| *p < f.0), pos.partition_point(|p| *p < l.1));
            for i in lo..hi.max(lo) {
                let p = pos[i];
                let k = r.bl.partition_point(|b| b.0 <= p);
                if k == 0 || p >= r.bl[k - 1].1 {
                    continue;
                }
                depth[i] += 1;
                match r.subs.binary_search_by_key(&p, |s| s.0) {
                    Err(_) => d.push((i, -1)),
                    Ok(x) if r.subs[x].1 == cand[&p] => d.push((i, 1)),
                    Ok(_) => {}
                }
            }
        }
        al.push(d);
    }
    let site: Vec<bool> = (0..pos.len())
        .map(|i| {
            let f = cnt[&(pos[i], cand[&pos[i]])] as f64 / depth[i] as f64;
            depth[i] >= MIN_DEPTH && (rules.share_lo..=1.0 - rules.share_lo).contains(&f)
        })
        .collect();
    let to_pos = |d: &Vec<(usize, i64)>| d.iter().map(|(i, a)| (pos[*i], *a)).collect::<Vec<_>>();
    if !site.iter().any(|s| *s) {
        return Phase { hap: vec![None; reads.len()], ph: BTreeMap::new(), cand, al: Vec::new(), more: Vec::new() };
    }
    let mut w: Vec<HashMap<usize, (i64, i64)>> = vec![HashMap::new(); pos.len()]; // (sum of products, reads covering both)
    for d in &al {
        let k: Vec<(usize, i64)> = d.iter().filter(|(i, _)| site[*i]).copied().collect();
        for &(i, a) in &k {
            for &(j, b) in &k {
                if i != j {
                    let e = w[i].entry(j).or_default();
                    e.0 += a * b;
                    e.1 += 1;
                }
            }
        }
    }
    // one block: the deepest site of `left`, then the sites of `left` that link to the block
    let grow = |left: &[bool]| -> HashMap<usize, i64> {
        let mut last = (0..pos.len()).filter(|i| left[*i]).max_by_key(|i| (depth[*i], std::cmp::Reverse(*i))).unwrap();
        let mut ph = HashMap::from([(last, 1i64)]);
        let mut score: HashMap<usize, (i64, i64)> = HashMap::new();
        loop {
            for (&j, &(v, n)) in &w[last] {
                if !ph.contains_key(&j) && left[j] {
                    let e = score.entry(j).or_default();
                    e.0 += ph[&last] * v;
                    e.1 += n;
                }
            }
            let best = score
                .iter()
                .filter(|(j, (v, t))| !ph.contains_key(*j) && v.abs() >= rules.link && v.abs() as f64 >= rules.link_share * *t as f64)
                .max_by_key(|(j, (v, _))| (v.abs(), std::cmp::Reverse(**j)));
            let Some((&j, &(v, _))) = best else { return ph };
            last = j;
            ph.insert(j, if v > 0 { 1 } else { -1 });
        }
    };
    let mut left = site.clone();
    let mut blocks: Vec<BTreeMap<i64, i64>> = Vec::new();
    while left.iter().any(|s| *s) {
        let b = grow(&left);
        for i in b.keys() {
            left[*i] = false;
        }
        blocks.push(b.into_iter().map(|(i, v)| (pos[i], v)).collect());
    }
    let ph = blocks.remove(0);
    let al: Vec<Vec<(i64, i64)>> = al.iter().map(to_pos).collect();
    Phase { hap: al.iter().map(|d| side(&ph, d)).collect(), ph, cand, al, more: blocks }
}

/// Intervals covered by at least `k` of the blocks.
fn deep(blocks: impl Iterator<Item = Iv>, k: i64) -> Vec<Iv> {
    let mut ev: Vec<(i64, i64)> = blocks.flat_map(|(a, b)| [(a, 1), (b, -1)]).collect();
    ev.sort_unstable_by_key(|e| (e.0, -e.1));
    let (mut out, mut d, mut lo) = (Vec::new(), 0, 0);
    for (x, s) in ev {
        if d < k && k <= d + s {
            lo = x;
        } else if d + s < k && k <= d && x > lo {
            out.push((lo, x));
        }
        d += s;
    }
    out
}

/// `chr:from-to` words of the family tables (several files joined by commas), by contig.
fn family_spans(path: &str) -> Result<HashMap<String, Vec<Iv>>> {
    let mut fam: HashMap<String, Vec<Iv>> = HashMap::new();
    for f in path.split(',').filter(|f| !f.is_empty()) {
        for l in lines(f)?.lines() {
            for x in l?.split_whitespace() {
                let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
                if let Some((c, (a, b))) = x.rsplit_once(':').and_then(|(c, r)| Some((c, r.split_once('-')?))) {
                    if !c.is_empty() && digits(a) && digits(b) {
                        fam.entry(c.to_string()).or_default().push((int(a)?, int(b)?));
                    }
                }
            }
        }
    }
    Ok(fam)
}

type Gene = (i64, i64, String);

/// tools/hap_phase.py `indel_linked`: 0.9 of an indel's carriers on one haplotype, 0.9 of the covering non-carriers on the other.
fn indel_linked(car: [i64; 2], cov: [i64; 2]) -> bool {
    let h = usize::from(car[0] < car[1]);
    let rest = cov[0] + cov[1] - car[0] - car[1];
    car[h] as f64 >= 0.9 * (car[0] + car[1]) as f64 && rest > 0 && (cov[1 - h] - car[1 - h]) as f64 >= 0.9 * rest as f64
}

/// Rows of DIR/I.tsv.indels for one gene (the script's `indel_contig`, same order): an indel on >= MIN_ALT assigned reads
/// and 0.2-0.8 of >= MIN_DEPTH assigned reads covering it, linked to the haplotypes. `lo..hi` = the gene's covered span.
fn linked_indels(out: &mut String, g: &str, contig: &str, lo: i64, hi: i64, reads: &[&Read], hap: &[Option<u8>]) -> Result<()> {
    let rows: Vec<(usize, &Read)> = reads.iter().zip(hap).filter_map(|(r, h)| h.map(|h| (usize::from(h), *r))).collect();
    let mut cnt: IndexMap<(u8, i64, i64), u32> = IndexMap::new();
    for (_, r) in &rows {
        for e in &r.ind {
            *cnt.entry((e.0, e.1, e.2)).or_default() += 1;
        }
    }
    let mut ev: Vec<((u8, i64, i64), u32)> = cnt.into_iter().collect();
    ev.sort_by_key(|e| e.0 .1); // stable: the script's order among indels at one position
    for ((kind, p, n), k) in ev {
        if k < MIN_ALT || p < lo || p >= hi {
            continue;
        }
        let end = if kind == b'D' { p + n } else { p + 1 };
        let (mut car, mut cov) = ([0i64; 2], [0i64; 2]);
        let mut seqs: IndexMap<&[u8], u32> = IndexMap::new();
        for (h, r) in &rows {
            let has = r.ind.iter().find(|e| (e.0, e.1, e.2) == (kind, p, n));
            if r.seg.iter().any(|s| s.0 <= p && end <= s.1) {
                cov[*h] += 1;
                car[*h] += i64::from(has.is_some());
            }
            if let Some(e) = has {
                *seqs.entry(e.3.as_slice()).or_default() += 1;
            }
        }
        let (sc, sv) = ((car[0] + car[1]) as f64, cov[0] + cov[1]);
        if sv < MIN_DEPTH || 0.2 * sv as f64 > sc || sc > 0.8 * sv as f64 || !indel_linked(car, cov) {
            continue;
        }
        let top = seqs.values().copied().max().unwrap_or(0);
        let ins = seqs.iter().find(|(_, c)| **c == top).map_or("", |(s, _)| std::str::from_utf8(s).unwrap_or(""));
        writeln!(out, "{g}\t{contig}\t{p}\t{}\t{n}\t{}\t{}\t{}\t{}\t{}", kind as char, if ins.is_empty() { "." } else { ins }, car[0], car[1], cov[0], cov[1])?;
    }
    Ok(())
}

/// Genes of every contig (transcript spans by gene_id, 0-based half-open), sorted, without those on a family span.
fn load_genes(gtf: &str, fam: &HashMap<String, Vec<Iv>>) -> Result<HashMap<String, Vec<Gene>>> {
    let mut span: HashMap<String, HashMap<String, Iv>> = HashMap::new();
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "transcript" {
            let g = f[8].split_once("gene_id \"").and_then(|(_, r)| r.split_once('"')).with_context(|| format!("no gene_id in {l}"))?.0;
            let s = span.entry(f[0].to_string()).or_default().entry(g.to_string()).or_insert((i64::MAX, 0));
            *s = (s.0.min(int(f[3])? - 1), s.1.max(int(f[4])?));
        }
    }
    Ok(span
        .into_iter()
        .map(|(c, m)| {
            let none = Vec::new();
            let fs = fam.get(&c).unwrap_or(&none);
            let mut g: Vec<Gene> = m.into_iter().filter(|(_, (a, b))| !fs.iter().any(|(x, y)| x <= b && a < y)).map(|(g, (a, b))| (a, b, g)).collect();
            g.sort();
            (c, g)
        })
        .collect())
}

/// The genes `from..to` of a contig: one pass over their records, then the four tables' text.
fn unit(bam: &str, contig: &str, genes: &[Gene], from: usize, to: usize, rules: &Rules) -> Result<[String; 5]> {
    let mine = &genes[from..to];
    let (lo, hi) = (mine[0].0, mine.iter().map(|g| g.1).max().unwrap());
    let maxb: Vec<i64> = mine.iter().scan(0, |m, g| { *m = (*m).max(g.1); Some(*m) }).collect();
    let mut st: Vec<(u64, IndexMap<Vec<u8>, Read>)> = vec![Default::default(); mine.len()];
    records_before(bam, contig, lo as u64, 0, hi as u64, |rec, start| {
        let fl = rec.flags();
        let (mut p, mut q, mut a, mut ops) = (start, 0usize, start, 0);
        let mut read = Read { start, ..Default::default() };
        let mut xs: Vec<(i64, usize, usize)> = Vec::new(); // X runs: reference position, read position, length
        let mut ins: Vec<(usize, usize, usize)> = Vec::new(); // insertions: index in read.ind, read position, length
        let mut sa = start;
        for op in rec.cigar().iter() {
            let op = op?;
            let n = op.len() as i64;
            ops += 1;
            match op.kind() {
                Kind::Match | Kind::SequenceMatch => { p += n; q += op.len() }
                Kind::SequenceMismatch => { xs.push((p, q, op.len())); p += n; q += op.len() }
                Kind::Insertion => {
                    if rules.indels {
                        ins.push((read.ind.len(), q, op.len()));
                        read.ind.push((b'I', p, n, Vec::new()));
                    }
                    q += op.len()
                }
                Kind::SoftClip => q += op.len(),
                Kind::Deletion | Kind::Skip => {
                    if rules.indels && op.kind() == Kind::Deletion {
                        read.ind.push((b'D', p, n, Vec::new()));
                    } else if rules.indels {
                        read.seg.push((sa, p));
                        sa = p + n;
                    }
                    if p > a {
                        read.bl.push((a, p));
                    }
                    if op.kind() == Kind::Skip {
                        read.intr.push((p, p + n));
                    }
                    p += n;
                    a = p;
                }
                _ => {}
            }
        }
        if p > a {
            read.bl.push((a, p));
        }
        read.end = p;
        if rules.indels {
            read.seg.push((sa, p));
        }
        // htslib's overlap test: a record without reference bases ends one after its start
        let reach = if fl.is_unmapped() || p == start { start + 1 } else { p };
        if reach <= lo {
            return Ok(());
        }
        let good = !(fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() || ops == 0) && rec.mapping_quality().map_or(255, u8::from) >= MAPQ;
        let name: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
        let mut parsed = false;
        for j in (0..mine.partition_point(|g| g.0 < reach)).rev() {
            if maxb[j] <= start {
                break;
            }
            if mine[j].1 <= start {
                continue;
            }
            st[j].0 += 1;
            let i = from + j;
            // a read that overlaps another gene (of the 50 before and the 49 after in the contig's order) is not read
            if !good || (i.saturating_sub(50)..(i + 50).min(genes.len())).any(|h| h != i && genes[h].0 < read.end && start < genes[h].1) || sampled_out(name, st[j].0, rules.cap) {
                continue;
            }
            if !parsed {
                let sq = rec.sequence();
                for &(rp, qp, n) in &xs {
                    for k in 0..n {
                        read.subs.push((rp + k as i64, sq.get(qp + k).with_context(|| format!("{} has no base for an X of its CIGAR", String::from_utf8_lossy(name)))?));
                    }
                }
                for &(i, qp, n) in &ins {
                    read.ind[i].3 = (0..n).map(|k| sq.get(qp + k).map(|b| b.to_ascii_uppercase())).collect::<Option<_>>().with_context(|| format!("{} has no base for an I of its CIGAR", String::from_utf8_lossy(name)))?;
                }
                parsed = true;
            }
            if rules.max_subs > 0.0 && read.subs.len() as f64 > rules.max_subs * read.bl.iter().map(|b| b.1 - b.0).sum::<i64>() as f64 {
                continue;
            }
            st[j].1.insert(name.to_vec(), read.clone());
        }
        Ok(())
    })?;
    // the genes of a piece side by side: one deep group of genes would hold its piece's thread for the whole phasing
    let per_gene = |((_, _, g), (n, mut reads)): (&Gene, (u64, IndexMap<Vec<u8>, Read>))| -> Result<[String; 5]> {
        let mut out: [String; 5] = Default::default(); // reads, sites, vars, cov, indels
        reads.retain(|name, _| !sampled_out(name, n, rules.cap));
        if reads.len() < 20 {
            return Ok(out);
        }
        let rs: Vec<&Read> = reads.values().collect();
        let ph = phase(&rs, rules);
        for (p, v) in &ph.ph {
            writeln!(out[1], "{g}\t{contig}\t{}\t{}\t{}", p + 1, ph.cand[p] as char, if *v > 0 { 0 } else { 1 })?;
        }
        for (k, b) in std::iter::once(&ph.ph).chain(&ph.more).enumerate() {
            let mut cn: HashMap<i64, [u64; 6]> = HashMap::new(); // haplotype 0, 1, none x reference, changed
            for d in &ph.al {
                let h = side(b, d).map_or(2, usize::from);
                for (p, a) in d.iter().filter(|(p, _)| b.contains_key(p)) {
                    cn.entry(*p).or_default()[2 * h + usize::from(*a > 0)] += 1;
                }
            }
            for (p, v) in b {
                let c = cn.get(p).copied().unwrap_or_default().map(|x| x.to_string()).join("\t");
                writeln!(out[2], "{g}\t{contig}\t{p}\t{}\t{}\t{}\t{c}\t{k}", ph.cand[p] as char, if *v > 0 { 0 } else { 1 }, b.len())?;
            }
        }
        let cov = deep(rs.iter().flat_map(|r| r.bl.iter().copied()), MIN_DEPTH);
        for (x, y) in &cov {
            writeln!(out[3], "{contig}\t{x}\t{y}\t{g}")?;
        }
        if let (true, Some(a), Some(b)) = (rules.indels, cov.iter().map(|c| c.0).min(), cov.iter().map(|c| c.1).max()) {
            linked_indels(&mut out[4], g, contig, a.max(1), b, &rs, &ph.hap)?;
        }
        for ((name, r), h) in reads.iter().zip(&ph.hap) {
            let intr = if r.intr.is_empty() { ".".to_string() } else { r.intr.iter().map(|(x, y)| format!("{x}-{y}")).collect::<Vec<_>>().join(";") };
            writeln!(out[0], "{g}\t{}\t{}\t{}\t{}\t{intr}\t{}", String::from_utf8_lossy(name), h.map_or(".".to_string(), |h| h.to_string()), r.start, r.end, ph.ph.len())?;
        }
        Ok(out)
    };
    let parts: Vec<[String; 5]> = mine.par_iter().zip(st.into_par_iter()).map(per_gene).collect::<Result<_>>()?;
    Ok(std::array::from_fn(|k| parts.iter().map(|p| p[k].as_str()).collect()))
}

/// CONTIGS: one contig per line; line I's tables are DIR/I.tsv, DIR/I.tsv.sites, .vars and .cov.
pub fn hap_collect(gtf: &str, bam: &str, contigs: &str, dir: &str, fam: &str, rules: &Rules, threads: usize) -> Result<()> {
    let genes = load_genes(gtf, &family_spans(fam)?)?;
    let contigs: Vec<String> = lines(contigs)?.lines().collect::<std::io::Result<_>>()?;
    let none = Vec::new();
    // pieces: whole groups of overlapping genes, joined up to 2 Mb, so no record is read twice
    let mut jobs: Vec<(usize, usize, usize)> = Vec::new();
    for (ci, c) in contigs.iter().enumerate() {
        let g = genes.get(c).unwrap_or(&none);
        let (mut from, mut reach) = (0, i64::MIN);
        for i in 0..g.len() {
            if i > from && g[i].0 >= reach && reach - g[from].0 >= 2_000_000 {
                jobs.push((ci, from, i));
                from = i;
            }
            reach = reach.max(g[i].1);
        }
        if !g.is_empty() {
            jobs.push((ci, from, g.len()));
        }
    }
    let pool = rustle::pool(threads)?;
    let parts: Vec<[String; 5]> = pool.install(|| jobs.par_iter().map(|&(ci, a, b)| unit(bam, &contigs[ci], &genes[&contigs[ci]], a, b, rules)).collect::<Result<_>>())?;
    for ci in 0..contigs.len() {
        for (k, ext) in ["", ".sites", ".vars", ".cov", ".indels"].iter().enumerate().take(if rules.indels { 5 } else { 4 }) {
            let text: String = jobs.iter().zip(&parts).filter(|(j, _)| j.0 == ci).map(|(_, p)| p[k].as_str()).collect();
            let path = format!("{dir}/{ci}.tsv{ext}");
            std::fs::write(&path, text).with_context(|| format!("write {path}"))?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn md5_is_md5() {
        assert_eq!(md5_first(b""), 0xd41d8cd9);
        assert_eq!(md5_first(b"The quick brown fox jumps over the lazy dog"), 0x9e107d9d);
        assert_eq!(md5_first(&[b'a'; 80]), 0xb15af9cd); // hashlib.md5(b'a' * 80).hexdigest()[:8], two blocks
        assert!(!sampled_out(b"x", 2000, CAP) && (0..100).any(|i| sampled_out(format!("r{i}").as_bytes(), 4000, CAP)) && !(0..100).any(|i| sampled_out(format!("r{i}").as_bytes(), 4000, 4000.0)));
    }

    /// hap_phase.py --selftest: two haplotypes (A carries 100 and 300, B carries 200), reads cover two of three sites
    #[test]
    fn two_haplotypes() {
        let rules = Rules { link: 3, link_share: 0.8, max_subs: 0.0, indels: false, min_alt: 5, share_lo: 0.2, cap: CAP };
        let mut reads = Vec::new();
        for i in 0..60i64 {
            let lo = if (i / 2) % 2 == 0 { 50 } else { 150 };
            let own: &[i64] = if i % 2 == 0 { &[100, 300] } else { &[200] };
            let mut subs: Vec<(i64, u8)> = own.iter().filter(|p| lo <= **p && **p < lo + 200).map(|p| (*p, b'T')).collect();
            if i == 7 {
                subs.push((160, b'G'));
                subs.sort();
            }
            reads.push(Read { subs, bl: vec![(lo, lo + 200)], ..Default::default() });
        }
        let ph = phase(&reads.iter().collect::<Vec<_>>(), &rules);
        assert!(ph.more.is_empty() && ph.ph.keys().copied().collect::<Vec<_>>() == [100, 200, 300] && ph.ph[&100] == ph.ph[&300] && ph.ph[&100] == -ph.ph[&200]);
        assert!(ph.hap.iter().all(|h| h.is_some()) && (0..60).all(|i| ph.hap[i] == ph.hap[i % 2]) && ph.hap[0] != ph.hap[1]);
        let flat: Vec<Read> = (0..30).map(|_| Read { bl: vec![(0, 100)], ..Default::default() }).collect();
        let none = phase(&flat.iter().collect::<Vec<_>>(), &rules);
        assert!(none.ph.is_empty() && none.hap.iter().all(|h| h.is_none()));
    }

    /// tools/hap_phase.py --selftest (indel_linked), and one gene: a deletion on every read of haplotype 0, an insertion on both
    #[test]
    fn linked_indel_rows() {
        assert!(indel_linked([9, 0], [10, 10]) && !indel_linked([5, 4], [10, 10]) && !indel_linked([9, 0], [18, 1]));
        let read = |h: usize| Read { seg: vec![(0, 100)], ind: if h == 0 { vec![(b'D', 40, 2, Vec::new()), (b'I', 60, 1, b"T".to_vec())] } else if h == 2 { vec![(b'I', 60, 1, b"T".to_vec())] } else { Vec::new() }, ..Default::default() };
        let reads: Vec<Read> = (0..20).map(|i| read(if i < 8 { 0 } else if i < 12 { 2 } else { 1 })).collect();
        let hap: Vec<Option<u8>> = (0..20).map(|i| Some(u8::from(i >= 8))).collect();
        let mut out = String::new();
        linked_indels(&mut out, "g", "c", 1, 100, &reads.iter().collect::<Vec<_>>(), &hap).unwrap();
        assert_eq!(out, "g\tc\t40\tD\t2\t.\t8\t0\t8\t12\n"); // the insertion is on both haplotypes: not linked
    }

    #[test]
    fn deep_intervals() {
        assert_eq!(deep([(0, 10), (5, 15), (5, 8), (10, 20)].into_iter(), 2), [(5, 15)]);
        assert!(deep([(0, 10), (10, 20)].into_iter(), 2).is_empty());
        assert_eq!(deep([(0, 5), (0, 5), (7, 9), (7, 9)].into_iter(), 2), [(0, 5), (7, 9)]);
    }
}

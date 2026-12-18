//! `annot_utils sd-context`: tools/sd_context.py in Rust (user 2026-12-18, "port the Python to Rust"), same bytes: the SD
//! context label of each gene family (rows 2461 / 2480 / 2489). The script stays the readable reference and documents the
//! rules; this file follows it function by function (same names). Python orders that matter: the first locus on an overlap
//! tie, pairs in md5 order of "a|b", the first label on a count tie (Counter.most_common), the label count in the log line.
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use rustle::genome::IndexedFasta;
use std::collections::HashMap;
use std::io::Write;
use std::sync::Mutex;

const F: i64 = 50000; // flank cut
const NEAR: i64 = 5000; // flank zone that decides long
const DIAG_TOL: i64 = 1000;
const GAP: i64 = 10000;
const PAIRS: usize = 60;
const SAT_W: i64 = 12000;
const SAT_K: usize = 15;
const SAT_OCC: u32 = 3;
const SAT_T: f64 = 0.23;
const LONG_W: i64 = 100000;
const KINDS: [&str; 4] = ["sd_borne", "own_diagonal", "tandem_array", "no_unique_match"];

fn label(c: &str) -> &'static str {
    match c {
        "long" => "sd_borne",
        "gene" | "exon" | "partial" => "own_diagonal",
        "satellite" => "tandem_array",
        _ => "no_unique_match", // none, skip_te
    }
}

#[derive(Clone, Debug)]
struct Locus {
    name: String,
    chrom: String,
    s: i64,
    e: i64,
    exons: Vec<(i64, i64)>,
}

/// one aligned block in window coordinates: (a1, a2, b1, b2, rev, idy), ordered as the Python tuple
#[derive(Clone, Copy, Debug, PartialEq)]
struct Al(i64, i64, i64, i64, bool, f64);

fn al_cmp(x: &Al, y: &Al) -> std::cmp::Ordering {
    (x.0, x.1, x.2, x.3, x.4).cmp(&(y.0, y.1, y.2, y.3, y.4)).then(x.5.total_cmp(&y.5))
}

fn cover(n: usize, ivs: &[(i64, i64)]) -> Vec<bool> {
    let mut m = vec![false; n];
    for &(s, e) in ivs {
        let (s, e) = ((s.max(0) as usize).min(n), (e.max(0) as usize).min(n));
        if e > s {
            m[s..e].iter_mut().for_each(|x| *x = true);
        }
    }
    m
}

fn count(n: usize, f: impl Fn(usize) -> bool) -> usize {
    (0..n).filter(|&i| f(i)).count()
}

fn frac(cov: &[bool], ok: &[bool], s: i64, e: i64) -> Option<f64> {
    let n = ok.len();
    let (s, e) = ((s.max(0) as usize).min(n), (e.max(0) as usize).min(n));
    let (s, e) = (s, e.max(s));
    let d = count(e - s, |i| ok[s + i]);
    (d >= 200).then(|| count(e - s, |i| cov[s + i] && ok[s + i]) as f64 / d as f64)
}

/// sa: window of A (repeats N, upper case); lb: length of B's window; ga, gb: the loci in their windows; exons of A; al sorted
fn measure(sa: &[u8], lb: i64, ga: (i64, i64), gb: (i64, i64), exons: &[(i64, i64)], al: &[Al]) -> &'static str {
    let ov = |x1: i64, x2: i64, g: (i64, i64)| x1 < g.1 && x2 > g.0;
    let in_gene: Vec<bool> = al.iter().map(|x| ov(x.0, x.1, ga) && ov(x.2, x.3, gb)).collect();
    if !in_gene.contains(&true) {
        return "none";
    }
    let sum = |r: bool| al.iter().zip(&in_gene).filter(|(x, &g)| g && x.4 == r).map(|(x, _)| x.1 - x.0).sum::<i64>();
    let rev = sum(true) > sum(false);
    let flip = |x: &Al| if rev { Al(x.0, x.1, lb - x.3, lb - x.2, x.4, x.5) } else { *x };
    // al keeps its order (sorted before the flip); `x not in gene` = the block was not a gene block (the flip is one to one)
    let alf: Vec<(Al, bool)> = al.iter().zip(&in_gene).filter(|(x, _)| x.4 == rev).map(|(x, &g)| (flip(x), g)).collect();
    let mut gene: Vec<Al> = alf.iter().filter(|x| x.1).map(|x| x.0).collect();
    gene.sort_by(al_cmp);
    let mut chain = gene.clone();
    for side in [-1, 1] {
        let mut cur = if side < 0 {
            gene[0]
        } else {
            let mut m = gene[0];
            for x in &gene[1..] {
                if x.1 > m.1 {
                    m = *x;
                }
            }
            m
        };
        let mut rest: Vec<Al> = alf.iter().filter(|x| !x.1).map(|x| x.0).collect();
        if side < 0 {
            rest.sort_by_key(|x| -x.1);
        } else {
            rest.sort_by_key(|x| x.0);
        }
        for x in rest {
            let gap = if side < 0 { cur.0 - x.1 } else { x.0 - cur.1 };
            let beyond = if side < 0 { x.0 < cur.0 } else { x.1 > cur.1 };
            if beyond && gap <= GAP && ((x.2 - x.0) - (cur.2 - cur.0)).abs() <= DIAG_TOL {
                chain.push(x);
                cur = x;
            }
        }
    }
    let n = sa.len();
    let ok: Vec<bool> = sa.iter().map(|&c| c != b'N').collect();
    let ca = cover(n, &chain.iter().map(|x| (x.0, x.1)).collect::<Vec<_>>());
    let ex = cover(n, exons);
    let ing = cover(n, &[ga]);
    let de = count(n, |i| ex[i] && ok[i]);
    let di = count(n, |i| ing[i] && !ex[i] && ok[i]);
    let e = if de >= 50 { count(n, |i| ca[i] && ex[i] && ok[i]) as f64 / de as f64 } else { 0.0 };
    let i = (di >= 200).then(|| count(n, |k| ca[k] && ing[k] && !ex[k] && ok[k]) as f64 / di as f64);
    if frac(&ca, &ok, ga.0 - NEAR, ga.0).unwrap_or(0.0).max(frac(&ca, &ok, ga.1, ga.1 + NEAR).unwrap_or(0.0)) >= 0.5 {
        return "long";
    }
    if i.is_some_and(|i| i >= 0.5) || (i.is_none() && e >= 0.5) {
        return "gene";
    }
    if e >= 0.3 && i.unwrap_or(0.0) < 0.2 {
        return "exon";
    }
    "partial"
}

/// aligned blocks of one SD row in genome coordinates (re.findall(r'(\d+)([MIDX=])') semantics: anything else is skipped)
fn cigar_blocks(s1: i64, s2: i64, e2: i64, rev: bool, cigar: &str) -> Vec<(i64, i64, i64, i64)> {
    const BRIDGE: i64 = 50;
    let (mut out, mut a, mut b, mut cur): (Vec<[i64; 4]>, i64, i64, Option<[i64; 4]>) = (Vec::new(), s1, 0, None);
    let c = cigar.as_bytes();
    let mut i = 0;
    while i < c.len() {
        if !c[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let j = i + c[i..].iter().take_while(|x| x.is_ascii_digit()).count();
        if j >= c.len() || !b"MIDX=".contains(&c[j]) {
            i += 1;
            continue;
        }
        let n: i64 = cigar[i..j].parse().unwrap_or(0);
        match c[j] {
            b'M' | b'=' | b'X' => {
                match &mut cur {
                    None => cur = Some([a, a + n, b, b + n]),
                    Some(x) => (x[1], x[3]) = (a + n, b + n),
                }
                a += n;
                b += n;
            }
            op => {
                if n >= BRIDGE {
                    if let Some(x) = cur.take() {
                        out.push(x);
                    }
                }
                if op == b'D' {
                    a += n
                } else {
                    b += n
                }
            }
        }
        i = j + 1;
    }
    out.extend(cur);
    out.into_iter().map(|x| if rev { (x[0], x[1], e2 - x[3], e2 - x[2]) } else { (x[0], x[1], s2 + x[2], s2 + x[3]) }).collect()
}

fn clip(blk: (i64, i64, i64, i64), rev: bool, wa: (i64, i64), wb: (i64, i64)) -> Option<(i64, i64, i64, i64)> {
    let (mut a1, mut a2, mut b1, mut b2) = blk;
    for _ in 0..2 {
        let d = wa.0 - a1;
        if d > 0 {
            a1 += d;
            if rev { b2 -= d } else { b1 += d }
        }
        let d = a2 - wa.1;
        if d > 0 {
            a2 -= d;
            if rev { b1 += d } else { b2 -= d }
        }
        let d = wb.0 - b1;
        if d > 0 {
            b1 += d;
            if rev { a2 -= d } else { a1 += d }
        }
        let d = b2 - wb.1;
        if d > 0 {
            b2 -= d;
            if rev { a1 += d } else { a2 -= d }
        }
    }
    (a2 > a1 && b2 > b1).then_some((a1, a2, b1, b2))
}

/// re.match(r'(\d+[MID=X])+$', s)
fn is_cigar(s: &str) -> bool {
    let c = s.as_bytes();
    let mut i = 0;
    while i < c.len() {
        let j = i + c[i..].iter().take_while(|x| x.is_ascii_digit()).count();
        if j == i || j >= c.len() || !b"MID=X".contains(&c[j]) {
            return false;
        }
        i = j + 1;
    }
    !c.is_empty()
}

type Rows = HashMap<(String, String), (Vec<[i64; 4]>, Vec<(bool, String, f64)>)>;

fn load_rows(path: &str) -> Result<Rows> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    let (mut rows, mut cig): (Rows, Option<(usize, usize)>) = (HashMap::new(), None);
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.strip_suffix('\n').unwrap_or(l).split('\t').collect();
        if f[0].is_empty() || f[0].starts_with('#') || f.len() < 33 {
            continue;
        }
        let (c, idc) = match cig {
            Some(x) => x,
            None => {
                // as tools/sdcore.py: CIGAR col 33 (CHM13, gorilla) or 34 (HG002 build, own run_sedef.sh); fracMatch col 21 or 22
                let Some(c) = [32, 33].into_iter().find(|&i| i < f.len() && is_cigar(f[i])) else {
                    bail!("sd_context: {path} has no CIGAR column (33 or 34); use a native SEDEF final.bed")
                };
                *cig.insert((c, if c == 32 { 20 } else { 21 }))
            }
        };
        let get = |i: usize| f.get(i).copied().with_context(|| format!("{path}: a row with fewer than {} fields", i + 1));
        let int = |i: usize| -> Result<i64> { get(i)?.trim().parse().with_context(|| format!("{path}: field {} is not a number", i + 1)) };
        let e = rows.entry((f[0].to_string(), f[3].to_string())).or_default();
        e.0.push([int(1)?, int(2)?, int(4)?, int(5)?]);
        let idy: f64 = get(idc)?.trim().parse().with_context(|| format!("{path}: field {} is not a number", idc + 1))?;
        e.1.push((f[8] != f[9], get(c)?.to_string(), 100.0 * idy));
    }
    Ok(rows)
}

fn bed_alns(rows: &Rows, a: &Locus, wa: (i64, i64), b: &Locus, wb: (i64, i64)) -> Vec<Al> {
    let mut al = Vec::new();
    for sw in [false, true] {
        let (x, wx, y, wy) = if sw { (b, wb, a, wa) } else { (a, wa, b, wb) };
        let Some((c, ex)) = rows.get(&(x.chrom.clone(), y.chrom.clone())) else { continue };
        for (r, (rev, cg, idy)) in c.iter().zip(ex) {
            if !(r[0] < wx.1 && r[1] > wx.0 && r[2] < wy.1 && r[3] > wy.0) {
                continue;
            }
            for blk in cigar_blocks(r[0], r[2], r[3], *rev, cg) {
                let blk = if sw { (blk.2, blk.3, blk.0, blk.1) } else { blk };
                if let Some(x) = clip(blk, *rev, wa, wb) {
                    al.push(Al(x.0 - wa.0, x.1 - wa.0, x.2 - wb.0, x.3 - wb.0, *rev, *idy));
                }
            }
        }
    }
    al.sort_by(al_cmp);
    al.dedup(); // a set in the script
    al
}

/// share of 15-mer positions (no N) whose 15-mer occurs >= 3 times in seq
fn kmer_share(seq: &[u8]) -> f64 {
    let c: Vec<u8> = seq.iter().map(|x| match x.to_ascii_uppercase() { b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, _ => 4 }).collect();
    if c.len() < SAT_K + 1 {
        return 0.0;
    }
    let mut h = Vec::with_capacity(c.len());
    let (mut v, mut last_n) = (0u32, None::<usize>);
    for (i, &x) in c.iter().enumerate() {
        if x == 4 {
            last_n = Some(i);
        }
        v = ((v << 2) | (x & 3) as u32) & ((1 << (2 * SAT_K)) - 1);
        if i + 1 >= SAT_K && last_n.is_none_or(|n| n + SAT_K <= i) {
            h.push(v);
        }
    }
    if h.is_empty() {
        return 0.0;
    }
    let mut cnt: FxHashMap<u32, u32> = FxHashMap::default();
    h.iter().for_each(|k| *cnt.entry(*k).or_default() += 1);
    h.iter().filter(|k| cnt[k] >= SAT_OCC).count() as f64 / h.len() as f64
}

struct Run {
    rows: Rows,
    te: HashMap<String, Vec<(i64, i64)>>,
    fasta: String,
    sat: Mutex<HashMap<(String, i64, i64, i64), bool>>,
}

fn merged(path: &str) -> Result<HashMap<String, Vec<(i64, i64)>>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    let mut te: IndexMap<String, Vec<(i64, i64)>> = IndexMap::new();
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.splitn(4, '\t').collect();
        if f.len() >= 3 && !f[0].starts_with('#') {
            let int = |s: &str| -> Result<i64> { s.trim().parse().with_context(|| format!("{path}: '{}' is not a number", s.trim())) };
            te.entry(f[0].to_string()).or_default().push((int(f[1])?, int(f[2])?));
        }
    }
    Ok(te
        .into_iter()
        .map(|(c, mut v)| {
            v.sort();
            let mut m = vec![v[0]];
            for (s, e) in v.into_iter().skip(1) {
                let last = m.last_mut().unwrap();
                if s <= last.1 {
                    last.1 = last.1.max(e);
                } else {
                    m.push((s, e));
                }
            }
            (c, m)
        })
        .collect())
}

impl Run {
    fn len(fa: &IndexedFasta, c: &str) -> Result<i64> {
        fa.contig_length(c).map(|x| x as i64).with_context(|| format!("contig {c} is not in the FASTA"))
    }

    fn window(&self, fa: &IndexedFasta, g: &Locus, lo: i64, hi: i64) -> Result<Vec<u8>> {
        let mut s = fa.fetch(&g.chrom, lo, hi).with_context(|| format!("contig {} is not in the FASTA", g.chrom))?;
        s.make_ascii_uppercase();
        if let Some(t) = self.te.get(&g.chrom) {
            let (i, j) = (t.partition_point(|x| x.1 < lo), t.partition_point(|x| x.0 < hi));
            for &(ts, te) in &t[i..j.max(i)] {
                let (a, b) = ((ts - lo).max(0) as usize, ((te - lo).max(0) as usize).min(s.len()));
                if b > a {
                    s[a..b].iter_mut().for_each(|x| *x = b'N');
                }
            }
        }
        Ok(s)
    }

    fn windows(fa: &IndexedFasta, a: &Locus, b: &Locus) -> Result<Option<((i64, i64), (i64, i64))>> {
        let mut wa = ((a.s - F).max(0), Self::len(fa, &a.chrom)?.min(a.e + F));
        let mut wb = ((b.s - F).max(0), Self::len(fa, &b.chrom)?.min(b.e + F));
        if a.chrom == b.chrom && wa.0 < wb.1 && wb.0 < wa.1 {
            if a.s < b.e && b.s < a.e {
                return Ok(None);
            }
            let a_first = a.s < b.s;
            let (lo, hi) = if a_first { (a, b) } else { (b, a) };
            let mid = (lo.e + hi.s).div_euclid(2);
            if a_first {
                (wa.1, wb.0) = (mid, mid);
            } else {
                (wb.1, wa.0) = (mid, mid);
            }
        }
        Ok(Some((wa, wb)))
    }

    fn in_array(&self, fa: &IndexedFasta, g: &Locus, w: i64) -> Result<bool> {
        let k = (g.chrom.clone(), g.s, g.e, w);
        if let Some(&v) = self.sat.lock().unwrap().get(&k) {
            return Ok(v);
        }
        let l = Self::len(fa, &g.chrom)?;
        let m = (g.s + g.e).div_euclid(2);
        let a = (m - w.div_euclid(2)).min(l - w).max(0);
        let v = kmer_share(&fa.fetch(&g.chrom, a, a + w).unwrap_or_default()) >= SAT_T;
        self.sat.lock().unwrap().insert(k, v);
        Ok(v)
    }

    fn pair_class(&self, fa: &IndexedFasta, a: &Locus, b: &Locus) -> Result<&'static str> {
        let (a, b) = if b.exons.len() > a.exons.len() { (b, a) } else { (a, b) };
        let w = Self::windows(fa, a, b)?;
        let Some((wa, wb)) = w.filter(|_| (a.e - a.s).max(b.e - b.s) <= 500000) else { return Ok("skip") };
        let (sa, sb) = (self.window(fa, a, wa.0, wa.1)?, self.window(fa, b, wb.0, wb.1)?);
        let ex: Vec<(i64, i64)> = a.exons.iter().map(|&(s, e)| (s - wa.0, e - wa.0)).collect();
        let cv = cover(sa.len(), &ex);
        if count(sa.len(), |i| cv[i] && sa[i] != b'N') < 200 {
            return Ok("skip_te");
        }
        let al = bed_alns(&self.rows, a, wa, b, wb);
        let c = measure(&sa, sb.len() as i64, (a.s - wa.0, a.e - wa.0), (b.s - wb.0, b.e - wb.0), &ex, &al);
        if c != "none" {
            return Ok(c);
        }
        if self.in_array(fa, a, SAT_W)? && self.in_array(fa, b, SAT_W)? {
            return Ok("satellite");
        }
        Ok(if self.in_array(fa, a, LONG_W)? && self.in_array(fa, b, LONG_W)? { "satellite" } else { c })
    }
}

/// (label, counts by label in first-seen order); Counter.most_common keeps the first label on a tie
fn family_label(classes: &[&str]) -> (&'static str, IndexMap<&'static str, usize>) {
    let mut c: IndexMap<&'static str, usize> = IndexMap::new();
    let mut n = 0;
    for x in classes.iter().filter(|x| **x != "skip") {
        *c.entry(label(x)).or_default() += 1;
        n += 1;
    }
    let Some((top, k)) = c.iter().fold(None::<(&str, usize)>, |m, (l, &k)| if m.is_none_or(|m| k > m.1) { Some((l, k)) } else { m }) else {
        return ("NA", c);
    };
    let top = KINDS.into_iter().find(|x| *x == top).unwrap();
    (if k as f64 / n as f64 >= 0.5 { top } else { "mixed" }, c)
}

fn after<'a>(s: &'a str, key: &str, what: &str) -> Result<&'a str> {
    let (_, r) = s.split_once(key).with_context(|| format!("{what}: no {key} in '{s}'"))?;
    Ok(r.split(';').next().unwrap_or(""))
}

/// families -> loci (as Roar fam_bed.py: a cluster row joins the locus it overlaps most)
fn members(pre: &str) -> Result<IndexMap<String, Vec<Locus>>> {
    let gff = format!("{pre}.fam.loci.gff3");
    let text = std::fs::read_to_string(&gff).with_context(|| format!("read {gff}"))?;
    let (mut info, mut exons, mut loci): (IndexMap<String, Locus>, HashMap<String, Vec<(i64, i64)>>, HashMap<String, Vec<(i64, i64, String)>>) = Default::default();
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.strip_suffix('\n').unwrap_or(l).split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let int = |s: &str| -> Result<i64> { s.trim().parse().with_context(|| format!("{gff}: '{s}' is not a number")) };
        if f[2] == "gene" {
            let g = after(f[8], "Name=", &gff)?.to_string();
            let (s, e) = (int(f[3])?, int(f[4])?);
            info.insert(g.clone(), Locus { name: g.clone(), chrom: f[0].to_string(), s: s - 1, e, exons: vec![] });
            loci.entry(f[0].to_string()).or_default().push((s, e, g));
        } else if f[2] == "exon" {
            exons.entry(after(f[8], "gene=", &gff)?.to_string()).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
    }
    for (g, d) in info.iter_mut() {
        let mut v = exons.get(g).cloned().unwrap_or_default();
        v.sort();
        d.exons = v;
    }
    let cl = format!("{pre}.fam.clusters.tsv");
    let text = std::fs::read_to_string(&cl).with_context(|| format!("read {cl}"))?;
    let mut fam: IndexMap<String, std::collections::BTreeSet<String>> = IndexMap::new();
    for l in text.split_inclusive('\n').skip(1) {
        let f: Vec<&str> = l.strip_suffix('\n').unwrap_or(l).split('\t').collect();
        let get = |i: usize| f.get(i).copied().with_context(|| format!("{cl}: a row with fewer than 8 fields"));
        let int = |s: &str| -> Result<i64> { s.trim().parse().with_context(|| format!("{cl}: '{s}' is not a number")) };
        let (c, s, e) = (get(5)?, int(get(6)?)?, int(get(7)?)?);
        let ov = |x: &(i64, i64, String)| e.min(x.1) - s.max(x.0 - 1);
        let mut best: Option<&(i64, i64, String)> = None;
        for x in loci.get(c).map_or(&[][..], |v| v) {
            if best.is_none_or(|b| ov(x) > ov(b)) {
                best = Some(x);
            }
        }
        if let Some(b) = best.filter(|b| ov(b) > 0) {
            fam.entry(get(0)?.to_string()).or_default().insert(b.2.clone());
        }
    }
    Ok(fam.into_iter().map(|(k, v)| (k, v.iter().map(|g| info[g].clone()).collect())).collect())
}

/// RFC 1321 digest (the script orders pairs by md5 hexdigest = by digest bytes)
fn md5(msg: &[u8]) -> [u8; 16] {
    const S: [u32; 16] = [7, 12, 17, 22, 5, 9, 14, 20, 4, 11, 16, 23, 6, 10, 15, 21];
    let k: [u32; 64] = std::array::from_fn(|i| ((i as f64 + 1.0).sin().abs() * 4294967296.0) as u32);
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
    let mut out = [0u8; 16];
    for (i, w) in h.iter().enumerate() {
        out[4 * i..4 * i + 4].copy_from_slice(&w.to_le_bytes());
    }
    out
}

pub fn run(pre: &str, fasta: &str, sedef: &str, reps: Option<&str>, report: Option<&str>, threads: usize) -> Result<()> {
    let fams = members(pre)?;
    let mut jobs: Vec<(&Locus, &Locus, usize)> = Vec::new();
    for (fi, m) in fams.values().enumerate() {
        let mut ps: Vec<(&Locus, &Locus)> = (0..m.len()).flat_map(|i| (i + 1..m.len()).map(move |j| (i, j))).map(|(i, j)| (&m[i], &m[j])).collect();
        ps.sort_by_cached_key(|(a, b)| md5(format!("{}|{}", a.name, b.name).as_bytes()));
        jobs.extend(ps.into_iter().take(PAIRS).map(|(a, b)| (a, b, fi)));
    }
    let st = Run { rows: load_rows(sedef)?, te: reps.map(merged).transpose()?.unwrap_or_default(), fasta: fasta.to_string(), sat: Mutex::new(HashMap::new()) };
    IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let cls: Vec<&str> = pool.install(|| {
        jobs.par_iter()
            .map_init(|| IndexedFasta::open(&st.fasta), |fa, (a, b, _)| st.pair_class(fa.as_ref().map_err(|e| anyhow::anyhow!("open {}: {e}", st.fasta))?, a, b))
            .collect::<Result<_>>()
    })?;
    let mut by: Vec<Vec<&str>> = vec![Vec::new(); fams.len()];
    for ((_, _, fi), c) in jobs.iter().zip(&cls) {
        by[*fi].push(c);
    }
    let out = format!("{pre}.fam.sd_context.tsv");
    let mut order: Vec<usize> = (0..fams.len()).collect();
    order.sort_by(|&x, &y| (std::cmp::Reverse(fams[x].len()), fams.get_index(x).unwrap().0).cmp(&(std::cmp::Reverse(fams[y].len()), fams.get_index(y).unwrap().0)));
    let mut lab: IndexMap<String, &str> = IndexMap::new();
    let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{out}.tmp")).with_context(|| format!("write {out}.tmp"))?);
    writeln!(w, "family_id\tmembers\tpairs\tjudged\t{}\tsd_context", KINDS.join("\t"))?;
    for i in order {
        let (k, m) = fams.get_index(i).unwrap();
        let (l, c) = family_label(&by[i]);
        let j: usize = c.values().sum();
        let cols: Vec<String> = KINDS.iter().map(|x| if j > 0 { format!("{:.2}", *c.get(x).unwrap_or(&0) as f64 / j as f64) } else { "NA".into() }).collect();
        writeln!(w, "{k}\t{}\t{}\t{j}\t{}\t{l}", m.len(), by[i].len(), cols.join("\t"))?;
        lab.insert(k.clone(), l);
    }
    w.into_inner().map_err(|e| e.into_error())?.sync_all().ok();
    std::fs::rename(format!("{out}.tmp"), &out)?;
    if let Some(r) = report {
        add_column(r, &lab)?;
    }
    let mut n: IndexMap<&str, usize> = IndexMap::new();
    lab.values().for_each(|l| *n.entry(l).or_default() += 1);
    let d: Vec<String> = n.iter().map(|(k, v)| format!("'{k}': {v}")).collect();
    println!("sd_context: {} families, {} pairs -> {out}; families by label: {{{}}}", fams.len(), jobs.len(), d.join(", "));
    Ok(())
}

fn add_column(report: &str, lab: &IndexMap<String, &str>) -> Result<()> {
    let text = std::fs::read_to_string(report).with_context(|| format!("read {report}"))?;
    let mut rows: Vec<Vec<&str>> = text.split('\n').map(|r| r.split('\t').collect()).collect();
    if rows[0][0] != "family_id" {
        bail!("{report}: no family_id header");
    }
    if let Some(j) = rows[0].iter().position(|x| *x == "sd_context") {
        // a rerun replaces its own column
        rows.iter_mut().filter(|r| r.len() > j).for_each(|r| {
            r.remove(j);
        });
    }
    let mut new = vec![format!("{}\tsd_context", rows[0].join("\t"))];
    for r in &rows[1..] {
        new.push(if r.len() == 1 && r[0].is_empty() { String::new() } else { format!("{}\t{}", r.join("\t"), lab.get(r[0]).copied().unwrap_or("NA")) });
    }
    std::fs::write(format!("{report}.tmp"), new.join("\n"))?;
    Ok(std::fs::rename(format!("{report}.tmp"), report)?)
}

/// --from-table: the labels of an existing PREFIX.fam.sd_context.tsv into the report
pub fn from_table(pre: &str, report: &str) -> Result<()> {
    let p = format!("{pre}.fam.sd_context.tsv");
    let text = std::fs::read_to_string(&p).with_context(|| format!("read {p}"))?;
    let rows: Vec<Vec<&str>> = text.split_inclusive('\n').map(|l| l.strip_suffix('\n').unwrap_or(l).split('\t').collect()).collect();
    if rows.is_empty() || rows[0][0] != "family_id" || *rows[0].last().unwrap() != "sd_context" {
        bail!("{p}: unexpected header");
    }
    let lab: IndexMap<String, &str> = rows[1..].iter().map(|r| (r[0].to_string(), *r.last().unwrap())).collect();
    add_column(report, &lab)?;
    println!("sd_context: {} families, labels of {p} -> column sd_context of {report}", rows.len() - 1);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pieces_equal_the_script() {
        // the cases of `sd_context.py --selftest`
        assert_eq!(cigar_blocks(1000, 5000, 5310, false, "100M300D100M10I100M"), vec![(1000, 1100, 5000, 5100), (1400, 1600, 5100, 5310)]);
        assert_eq!(cigar_blocks(1000, 5000, 5310, true, "100M300D100M10I100M"), vec![(1000, 1100, 5210, 5310), (1400, 1600, 5000, 5210)]);
        assert_eq!(clip((1000, 1100, 5000, 5100), false, (1050, 2000), (0, 5080)), Some((1050, 1080, 5050, 5080)));
        assert_eq!(clip((1000, 1100, 5000, 5100), false, (2000, 3000), (0, 9000)), None);
        assert!(is_cigar("300M") && is_cigar("10M2I3D4=5X") && !is_cigar("") && !is_cigar("10M5S") && !is_cigar("M"));
        let l = |c: &[&str]| family_label(c).0;
        assert_eq!(l(&["long", "long", "none", "skip"]), "sd_borne");
        assert_eq!(l(&["long", "gene", "none", "satellite"]), "mixed");
        assert_eq!(l(&["skip_te", "none", "long"]), "no_unique_match");
        assert_eq!(l(&["skip"]), "NA");
        assert_eq!(l(&["satellite", "satellite", "long"]), "tandem_array");
        assert_eq!(l(&["long", "gene"]), "sd_borne"); // a tie: the first label seen
        assert_eq!(md5(b"").iter().map(|b| format!("{b:02x}")).collect::<String>(), "d41d8cd98f00b204e9800998ecf8427e");
        // a 171 bp unit 70 times is a tandem array, 12 kb of random sequence is not
        let mut x = 7u64;
        let mut rnd = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 33) as usize % 4]
        };
        let u: Vec<u8> = (0..171).map(|_| rnd()).collect();
        let arr: Vec<u8> = (0..70).flat_map(|_| u.clone()).collect();
        let r: Vec<u8> = (0..SAT_W).map(|_| rnd()).collect();
        assert!(kmer_share(&arr) >= SAT_T && kmer_share(&r) < 0.02);
        assert_eq!(kmer_share(b"NNNNNNNNNNNNNNNNNN"), 0.0);
    }

    #[test]
    fn measure_classes() {
        let a = vec![b'A'; 60000];
        let ga = (20000, 30000);
        let exons = [(20000, 20600), (24000, 24500), (29300, 30000)];
        let x = Locus { name: "x".into(), chrom: "x".into(), s: 0, e: 0, exons: vec![] };
        let y = Locus { chrom: "y".into(), ..x.clone() };
        let mut rows: Rows = HashMap::new();
        rows.insert(("x".into(), "y".into()), (vec![[12000, 38000, 5000, 31000]], vec![(false, "26000M".into(), 97.0)]));
        let al = bed_alns(&rows, &x, (0, 60000), &y, (0, 36000));
        assert_eq!(measure(&a, 36000, ga, (13000, 23000), &exons, &al), "long");
        let mut sw: Rows = HashMap::new();
        sw.insert(("y".into(), "x".into()), (vec![[5000, 31000, 12000, 38000]], vec![(false, "26000M".into(), 97.0)]));
        assert_eq!(bed_alns(&sw, &x, (0, 60000), &y, (0, 36000)), al);
        let mut g: Rows = HashMap::new();
        g.insert(("x".into(), "y".into()), (vec![[20000, 30000, 20000, 30000]], vec![(false, "10000M".into(), 97.0)]));
        assert_eq!(measure(&a, 50000, ga, (20000, 30000), &exons, &bed_alns(&g, &x, (0, 60000), &y, (0, 50000))), "gene");
        let al: Vec<Al> = exons.iter().zip([0, 600, 1100]).map(|(&(s, e), o)| Al(s, e, 20000 + o, 20000 + o + e - s, false, 97.0)).collect();
        assert_eq!(measure(&a, 41800, ga, (20000, 21800), &exons, &al), "exon");
        assert_eq!(measure(&a, 40000, ga, (10000, 20000), &exons, &[]), "none");
    }
}

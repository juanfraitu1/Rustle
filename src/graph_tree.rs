//! Rust version of tools/graph_tree.py, byte for byte the script's outputs (the script stays the readable
//! reference and keeps --selftest):
//!   graph_tree FAMGRAPHS_DIR [FAMGRAPHS_DIR...] --out OUT [--method best|median|mean]
//!       [--bootstrap B | --jackknife B [--keep F]] [--seed N]
//! -> OUT.matrix.tsv, OUT.tree.nwk, OUT.families.tsv, OUT.bootstraps.tsv / OUT.jackknife.tsv
//! Same distances (1 - best/median/mean path share, mean over families), the same neighbor-joining, the same
//! locus bootstrap / delete-fraction jackknife. The resampling reproduces CPython's random module exactly
//! (MT19937 with init_by_array, genrand_res53, getrandbits, _randbelow, choices, sample - Python 3.12), so
//! the seeded replicate stream - and therefore every output byte - matches the script. Named-graph caveat,
//! same family as graph_compare.rs's: species and family names sort the way Python's str sort does (code
//! points); names with quotes/backslashes would need an escape audit. 2026-12-21.

use anyhow::{Context, Result};
use clap::Parser;
use indexmap::IndexMap;
use std::collections::{HashMap, HashSet};

#[derive(Parser)]
#[command(name = "graph_tree", about = "Genome-wide NJ tree from per-family cross-genome graphs (Rust version of tools/graph_tree.py)")]
struct Cli {
    /// famgraphs roots, each holding famgraphs.paths.tsv and FAMILY/g2g.tsv
    dirs: Vec<String>,
    #[arg(long)]
    out: String,
    #[arg(long, default_value = "best")]
    method: String,
    #[arg(long, default_value_t = 0)]
    bootstrap: u64,
    #[arg(long, default_value_t = 0)]
    jackknife: u64,
    #[arg(long, default_value_t = 0.5)]
    keep: f64,
    #[arg(long, default_value_t = 1)]
    seed: i64,
}

// ---------- the CPython random module (Lib/random.py + Modules/_randommodule.c), reproduced ----------

pub(crate) struct Mt {
    s: [u32; 624],
    i: usize,
}

impl Mt {
    pub fn seed_int(a: i64) -> Mt {
        let mut key: Vec<u32> = vec![];
        let mut n: u128 = (a as i128).unsigned_abs();
        while n > 0 {
            key.push((n & 0xffff_ffff) as u32);
            n >>= 32;
        }
        let mut mt = Mt { s: [0; 624], i: 624 };
        if key.is_empty() {
            mt.init_genrand(19650218);
        } else {
            mt.init_by_array(&key);
        }
        mt
    }

    fn init_genrand(&mut self, seed: u32) {
        self.s[0] = seed;
        for j in 1..624 {
            self.s[j] = 1812433253u32
                .wrapping_mul(self.s[j - 1] ^ (self.s[j - 1] >> 30))
                .wrapping_add(j as u32);
        }
        self.i = 624;
    }

    fn init_by_array(&mut self, key: &[u32]) {
        self.init_genrand(19650218);
        let (mut i, mut j) = (1usize, 0usize);
        let mut k = 624usize.max(key.len());
        while k > 0 {
            self.s[i] = (self.s[i] ^ ((self.s[i - 1] ^ (self.s[i - 1] >> 30)).wrapping_mul(1664525)))
                .wrapping_add(key[j])
                .wrapping_add(j as u32);
            i += 1;
            j += 1;
            if i >= 624 {
                self.s[0] = self.s[623];
                i = 1;
            }
            if j >= key.len() {
                j = 0;
            }
            k -= 1;
        }
        let mut k = 623;
        while k > 0 {
            self.s[i] = (self.s[i] ^ ((self.s[i - 1] ^ (self.s[i - 1] >> 30)).wrapping_mul(1566083941)))
                .wrapping_sub(i as u32);
            i += 1;
            if i >= 624 {
                self.s[0] = self.s[623];
                i = 1;
            }
            k -= 1;
        }
        self.s[0] = 0x8000_0000;
    }

    fn gen(&mut self) -> u32 {
        if self.i >= 624 {
            for j in 0..624 {
                let y = (self.s[j] & 0x8000_0000) | (self.s[(j + 1) % 624] & 0x7fff_ffff);
                self.s[j] = self.s[(j + 397) % 624] ^ (y >> 1) ^ if y & 1 == 1 { 0x9908_b0df } else { 0 };
            }
            self.i = 0;
        }
        let mut y = self.s[self.i];
        self.i += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }

    pub fn res53(&mut self) -> f64 {
        let a = (self.gen() >> 5) as f64 * 67108864.0;
        let b = (self.gen() >> 6) as f64;
        (a + b) / 9007199254740992.0
    }

    fn getrandbits(&mut self, k: u32) -> u64 {
        if k == 0 {
            return 0; // CPython never calls it so (bit_length of n > 0); guarded for safety
        }
        if k <= 32 {
            return (self.gen() >> (32 - k)) as u64;
        }
        let words = (k - 1) / 32 + 1;
        let mut r: u128 = 0;
        for i in 0..words {
            let mut w = self.gen() as u128;
            let k = k - 32 * i;
            if k < 32 {
                w >>= 32 - k;
            }
            r |= w << (32 * i);
        }
        r as u64
    }

    pub fn randbelow(&mut self, n: u64) -> u64 {
        let k = 64 - n.leading_zeros();
        loop {
            let r = self.getrandbits(k);
            if r < n {
                return r;
            }
        }
    }

    fn choices(&mut self, n: usize, k: usize) -> Vec<usize> {
        let n = n as f64;
        (0..k).map(|_| (self.res53() * n).floor() as usize).collect()
    }

    pub fn sample(&mut self, n: usize, k: usize) -> Vec<usize> {
        let mut result = vec![0usize; k];
        let setsize = if k > 5 {
            21 + 4u64.pow((((k * 3) as f64).log(4.0)).ceil() as u32)
        } else {
            21
        };
        if (n as u64) <= setsize {
            let mut pool: Vec<usize> = (0..n).collect();
            for i in 0..k {
                let j = self.randbelow((n - i) as u64) as usize;
                result[i] = pool[j];
                pool[j] = pool[n - i - 1];
            }
        } else {
            let mut selected: HashSet<u64> = HashSet::new();
            for i in 0..k {
                let mut j = self.randbelow(n as u64);
                while !selected.insert(j) {
                    j = self.randbelow(n as u64);
                }
                result[i] = j as usize;
            }
        }
        result
    }
}

/// Python round() on a positive half-integral: round-half-even.
fn py_round(x: f64) -> i64 {
    let f = x.floor();
    let d = x - f;
    let fi = f as i64;
    if d < 0.5 {
        fi
    } else if d > 0.5 {
        fi + 1
    } else if fi % 2 == 0 {
        fi
    } else {
        fi + 1
    }
}

/// CPython 3.12's builtin sum() over floats from the default int start 0: the first item enters via
/// 0 + x (exact), the rest through Neumaier compensated summation (bltinmodule.c builtin_sum_impl);
/// the compensation lands in one final plain add. Python 3.12 changed this from a plain left fold -
/// the R sums in nj depend on the last ulp, so this must be exact.
pub(crate) fn py_sum(xs: &[f64]) -> f64 {
    let Some((&first, rest)) = xs.split_first() else { return 0.0 };
    let mut f = 0.0 + first; // PyNumber_Add(int 0, x): exactly x
    let mut c = 0.0;
    for &x in rest {
        let t = f + x;
        if f.abs() >= x.abs() {
            c += (f - t) + x;
        } else {
            c += (x - t) + f;
        }
        f = t;
    }
    if c != 0.0 && c.is_finite() {
        f += c;
    }
    f
}

// ---------- floats printed the way Python prints them ----------

/// f'{x:.p}' (fixed decimals, correctly rounded; NaN prints as Python's 'nan')
fn py_fixed(x: f64, p: usize) -> String {
    if x.is_nan() {
        "nan".into()
    } else {
        format!("{:.*}", p, x)
    }
}

/// f'{x:g}' / f'{x:.pg}': p significant digits, trailing zeros stripped, scientific outside [-4, p)
fn py_g(x: f64, p: usize) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    let sci = format!("{:.*e}", p - 1, x); // e.g. "2.285714286e-4"
    let (mant, exp) = sci.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    if exp < -4 || exp >= p as i32 {
        let mut m = mant.trim_end_matches('0').trim_end_matches('.').to_string();
        if m == "-0" {
            m = "0".into(); // Python prints '-1e-05', never '-0e..'
        }
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", m, sign, exp.abs())
    } else {
        let fixed = format!("{:.*}", (p as i32 - 1 - exp).max(0) as usize, x);
        fixed.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

// ---------- trees ----------

#[derive(Default)]
pub(crate) struct Node {
    pub ch: Vec<usize>,
    pub up: Option<usize>, // kept by ren_trees only
    pub name: String,
    pub tip: bool,
    pub len: Option<f64>,
    pub sup: Option<f64>,
}

type Pair = (String, String);

fn ord(a: &str, b: &str) -> Pair {
    if a < b { (a.into(), b.into()) } else { (b.into(), a.into()) }
}

/// children before parent, left to right (shared with src/annot_utils/ren_trees.rs)
pub(crate) fn postorder(nodes: &[Node], root: usize) -> Vec<usize> {
    let mut out = vec![];
    fn rec(nodes: &[Node], i: usize, out: &mut Vec<usize>) {
        for &c in &nodes[i].ch {
            rec(nodes, c, out);
        }
        out.push(i);
    }
    rec(nodes, root, &mut out);
    out
}

fn tip_names(nodes: &[Node], root: usize) -> Vec<String> {
    postorder(nodes, root)
        .into_iter()
        .filter(|&i| nodes[i].tip)
        .map(|i| nodes[i].name.clone())
        .collect()
}

/// canonical bipartition key: the sorted smaller side (ties: lexicographic), as in the script
fn split_key(below: &HashSet<&str>, full: &HashSet<&str>) -> Vec<String> {
    let mut sb: Vec<String> = below.iter().map(|s| s.to_string()).collect();
    sb.sort();
    let other: HashSet<&str> = full.difference(below).copied().collect();
    let mut so: Vec<String> = other.iter().map(|s| s.to_string()).collect();
    so.sort();
    if sb.len() > so.len() || (sb.len() == so.len() && sb > so) {
        so
    } else {
        sb
    }
}

/// the nontrivial internal bipartitions of a tree, in postorder (first-seen) order, deduplicated
fn internal_splits(nodes: &[Node], root: usize) -> Vec<Vec<String>> {
    let tips = tip_names(nodes, root);
    let full: HashSet<&str> = tips.iter().map(|s| s.as_str()).collect();
    let mut seen: HashSet<Vec<String>> = HashSet::new();
    let mut out = vec![];
    for i in postorder(nodes, root) {
        if nodes[i].tip || i == root {
            continue;
        }
        let mut below: HashSet<&str> = HashSet::new();
        for t in postorder(nodes, i) {
            if nodes[t].tip {
                below.insert(nodes[t].name.as_str());
            }
        }
        if below.len() > 1 && below.len() < full.len() - 1 {
            let k = split_key(&below, &full);
            if seen.insert(k.clone()) {
                out.push(k);
            }
        }
    }
    out
}

/// neighbor-joining, the script's nj() expression for expression: D is queried for every pair (a<b); ties
/// take the sorted-first pair; returns None under 3 species
fn nj(names: &[String], d: &HashMap<Pair, f64>) -> Option<(Vec<Node>, usize)> {
    let mut names: Vec<String> = names.to_vec();
    names.sort();
    if names.len() < 3 {
        return None;
    }
    let mut nodes: Vec<Node> = vec![];
    let mut id: HashMap<String, usize> = HashMap::new();
    for a in &names {
        nodes.push(Node { name: a.clone(), tip: true, ..Default::default() });
        id.insert(a.clone(), nodes.len() - 1);
    }
    let mut d = d.clone();
    let dist = |d: &HashMap<Pair, f64>, a: &str, b: &str| -> f64 {
        *d.get(&ord(a, b)).unwrap_or_else(|| panic!("graph_tree: no distance {a} {b}"))
    };
    let mut active: Vec<String> = names.clone();
    let mut z = 0usize;
    while active.len() > 2 {
        let n = active.len();
        let mut r: HashMap<&str, f64> = HashMap::new();
        for a in &active {
            let ds: Vec<f64> = active.iter().filter(|&b| b != a).map(|b| dist(&d, a, b)).collect();
            r.insert(a.as_str(), py_sum(&ds));
        }
        let (mut bq, mut ba, mut bb) = (f64::INFINITY, String::new(), String::new());
        for i in 0..n {
            for j in i + 1..n {
                let q = (n as f64 - 2.0) * dist(&d, &active[i], &active[j])
                    - r[active[i].as_str()]
                    - r[active[j].as_str()];
                if q < bq {
                    bq = q;
                    ba = active[i].clone();
                    bb = active[j].clone();
                }
            }
        }
        let (a, b) = (ba, bb);
        let delta = 0.5 * dist(&d, &a, &b) + (r[a.as_str()] - r[b.as_str()]) / (2.0 * (n as f64 - 2.0));
        let m = format!("*{z}");
        z += 1;
        let ia = id[&a];
        let ib = id[&b];
        nodes[ia].len = Some(0.0f64.max(delta));
        nodes[ib].len = Some(0.0f64.max(dist(&d, &a, &b) - delta));
        let u = nodes.len();
        nodes.push(Node { ch: vec![ia, ib], ..Default::default() });
        id.insert(m.clone(), u);
        for c in &active {
            if c == &a || c == &b {
                continue;
            }
            let v = (dist(&d, &a, c) + dist(&d, &b, c) - dist(&d, &a, &b)) / 2.0;
            d.insert(ord(&m, c), v);
        }
        active = active.iter().filter(|x| *x != &a && *x != &b).cloned().collect();
        active.push(m);
    }
    let (a, b) = (active[0].clone(), active[1].clone());
    let root = nodes.len();
    nodes.push(Node::default());
    let rl = dist(&d, &a, &b) / 2.0;
    let (ia, ib) = (id[&a], id[&b]);
    nodes[ia].len = Some(rl);
    nodes[ib].len = Some(rl);
    nodes[root].ch = vec![ia, ib];
    Some((nodes, root))
}

/// Newick text: (children) with f'{sup:g}' labels, ':len' with f'{len:.10g}' (none on the root)
pub(crate) fn write_nwk(nodes: &[Node], root: usize) -> String {
    fn body(nodes: &[Node], i: usize, root: usize) -> String {
        let n = &nodes[i];
        let len = if i == root || n.len.is_none() {
            String::new()
        } else {
            format!(":{}", py_g(n.len.unwrap(), 10))
        };
        if n.tip {
            return format!("{}{}", n.name, len); // a tip's len too
        }
        let inner = n
            .ch
            .iter()
            .map(|&c| body(nodes, c, root))
            .collect::<Vec<_>>()
            .join(",");
        let sup = n.sup.map(|s| py_g(s, 6)).unwrap_or_default();
        format!("({inner}){sup}{len}")
    }
    format!("{};", body(nodes, root, root))
}

/// ren-trees compare's RF machinery for the graph_tree use (names match by identity): reduce both trees to
/// their common tip names, count each tree's nontrivial bipartitions (the same canonical key both sides)
fn rf(a: &[Node], aroot: usize, b: &[Node], broot: usize) -> (usize, usize, usize, usize) {
    let ta: HashSet<String> = tip_names(a, aroot).into_iter().collect();
    let tb: HashSet<String> = tip_names(b, broot).into_iter().collect();
    let common: HashSet<String> = ta.intersection(&tb).cloned().collect();
    let splitset = |nodes: &[Node], root: usize| -> HashSet<Vec<String>> {
        let full: HashSet<&str> = common.iter().map(|s| s.as_str()).collect();
        let mut out = HashSet::new();
        for i in postorder(nodes, root) {
            if nodes[i].tip || i == root {
                continue;
            }
            let mut below: HashSet<&str> = HashSet::new();
            for t in postorder(nodes, i) {
                if nodes[t].tip && common.contains(&nodes[t].name) {
                    below.insert(nodes[t].name.as_str());
                }
            }
            if below.len() > 1 && below.len() < full.len() - 1 {
                out.insert(split_key(&below, &full));
            }
        }
        out
    };
    let sa = splitset(a, aroot);
    let sb = splitset(b, broot);
    let inter = sa.intersection(&sb).count();
    (common.len(), sa.len(), sb.len(), inter)
}

// ---------- pipeline ----------

fn read_tsv(path: &str) -> Result<Vec<IndexMap<String, String>>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {path}"))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().context("empty tsv")?.split('\t').collect();
    let mut out = vec![];
    for l in lines {
        if l.trim().is_empty() {
            continue;
        }
        out.push(
            header
                .iter()
                .map(|&h| h.to_string())
                .zip(l.split('\t').map(|s| s.to_string()))
                .collect(),
        );
    }
    Ok(out)
}

/// the script's family_distances: {(speciesA, speciesB): 1 - aggregate share}, in g2g-read pair order
fn family_distances(
    fam: &str,
    g2g_path: &str,
    p: &HashMap<String, (String, String)>,
    method: &str,
) -> Result<IndexMap<Pair, f64>> {
    let mut shares: IndexMap<Pair, Vec<f64>> = IndexMap::new();
    for r in read_tsv(g2g_path)? {
        let (a, b) = match (r.get("copy"), r.get("other")) {
            (Some(a), Some(b)) => (a.clone(), b.clone()),
            _ => continue,
        };
        let (spa, fa) = match p.get(&a) {
            Some(v) => v.clone(),
            None => continue,
        };
        let (spb, fb) = match p.get(&b) {
            Some(v) => v.clone(),
            None => continue,
        };
        if fa != fam || fb != fam || spa == spb {
            continue;
        }
        shares.entry(ord(&spa, &spb)).or_default().push(
            r["shared_bases"].parse::<f64>().with_context(|| format!("shared_bases in {g2g_path}"))?,
        );
    }
    let mut out = IndexMap::new();
    for (k, v) in shares {
        let s = match method {
            "best" => v.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            "median" => {
                let mut s = v.clone();
                s.sort_by(|a, b| a.partial_cmp(b).unwrap());
                s[v.len() / 2]
            }
            _ => py_sum(&v) / v.len() as f64,
        };
        out.insert(k, 1.0 - s);
    }
    Ok(out)
}

pub fn main(argv: Vec<String>) -> Result<()> {
    let cli = Cli::parse_from(argv);
    if cli.bootstrap > 0 && cli.jackknife > 0 {
        anyhow::bail!("graph_tree: --bootstrap and --jackknife are alternatives; give only one");
    }
    let (reps, scheme) = if cli.bootstrap > 0 {
        (cli.bootstrap, "bootstraps")
    } else if cli.jackknife > 0 {
        (cli.jackknife, "jackknife")
    } else {
        (0, "")
    };
    if cli.method != "best" && cli.method != "median" && cli.method != "mean" {
        anyhow::bail!("graph_tree: --method must be best|median|mean");
    }
    if !(cli.keep > 0.0 && cli.keep < 1.0) {
        anyhow::bail!("graph_tree: --keep must be in (0, 1)");
    }

    // read_paths: path -> (species, family); family -> (root, family dir), first row wins
    let mut p: HashMap<String, (String, String)> = HashMap::new();
    let mut fams: IndexMap<String, (String, String)> = IndexMap::new();
    for d in &cli.dirs {
        for r in read_tsv(&format!("{d}/famgraphs.paths.tsv"))? {
            p.insert(r["path"].clone(), (r["species"].clone(), r["family"].clone()));
            fams.entry(r["family"].clone())
                .or_insert_with(|| (d.clone(), r["dir"].clone()));
        }
    }
    let mut species: Vec<String> = p.values().map(|v| v.0.clone()).collect::<HashSet<_>>().into_iter().collect();
    species.sort();

    // per-family distances, then the averaged matrix (the script's sums/cnt insertion order)
    let mut sums: IndexMap<Pair, f64> = IndexMap::new();
    let mut cnt: IndexMap<Pair, u64> = IndexMap::new();
    let mut fam_d: IndexMap<String, IndexMap<Pair, f64>> = IndexMap::new();
    let mut fam_loc: HashMap<String, (String, String)> = HashMap::new();
    let mut fams_sorted: Vec<String> = fams.keys().cloned().collect();
    fams_sorted.sort();
    for fam in &fams_sorted {
        let (root, dirn) = fams[fam].clone();
        let fd = family_distances(fam, &format!("{root}/{dirn}/g2g.tsv"), &p, &cli.method)?;
        if fd.len() < 3 {
            continue;
        }
        for (k, v) in &fd {
            *sums.entry(k.clone()).or_insert(0.0) += v;
            *cnt.entry(k.clone()).or_insert(0) += 1;
        }
        fam_d.insert(fam.clone(), fd);
        fam_loc.insert(fam.clone(), (root, dirn));
    }
    if species.len() < 3 {
        anyhow::bail!("graph_tree: {} species in the paths table; a tree needs 3", species.len());
    }
    let d_full: HashMap<Pair, f64> = sums.iter().map(|(k, &s)| (k.clone(), s / cnt[k] as f64)).collect();
    let (mut cons, cons_root) = nj(&species, &d_full).expect("graph_tree: nj over the species failed");

    // resampling: families with replacement (bootstrap) or a random --keep fraction (jackknife)
    let mut counts: IndexMap<Vec<String>, u64> = IndexMap::new();
    if reps > 0 {
        let fams_l: Vec<String> = fam_d.keys().cloned().collect();
        let mut rng = Mt::seed_int(cli.seed);
        for _ in 0..reps {
            let draw: Vec<String> = if scheme == "bootstraps" {
                rng.choices(fams_l.len(), fams_l.len()).into_iter().map(|i| fams_l[i].clone()).collect()
            } else {
                let k = py_round(fams_l.len() as f64 * cli.keep).max(2) as usize;
                rng.sample(fams_l.len(), k).into_iter().map(|i| fams_l[i].clone()).collect()
            };
            let mut bsums: IndexMap<Pair, f64> = IndexMap::new();
            let mut bcnt: IndexMap<Pair, u64> = IndexMap::new();
            for fam in &draw {
                for (k, v) in &fam_d[fam] {
                    *bsums.entry(k.clone()).or_insert(0.0) += v;
                    *bcnt.entry(k.clone()).or_insert(0) += 1;
                }
            }
            let mut dr: HashMap<Pair, f64> = bsums.iter().map(|(k, &s)| (k.clone(), s / bcnt[k] as f64)).collect();
            for (k, v) in &d_full {
                dr.entry(k.clone()).or_insert(*v); // a pair never drawn falls back to the full-data mean
            }
            let (rnodes, rroot) = nj(&species, &dr).expect("graph_tree: nj over a replicate failed");
            for k in internal_splits(&rnodes, rroot) {
                *counts.entry(k).or_insert(0) += 1;
            }
        }
        // annotate the consensus tree's internal branches with the replicate percentage
        let full: HashSet<&str> = species.iter().map(|s| s.as_str()).collect();
        for i in postorder(&cons, cons_root) {
            if cons[i].tip || i == cons_root {
                continue;
            }
            let mut below: HashSet<&str> = HashSet::new();
            for t in postorder(&cons, i) {
                if cons[t].tip {
                    below.insert(cons[t].name.as_str());
                }
            }
            if below.len() > 1 && below.len() < full.len() - 1 {
                let k = split_key(&below, &full);
                let c = counts.get(&k).copied().unwrap_or(0);
                cons[i].sup = Some(100.0 * c as f64 / reps as f64);
            }
        }
    }

    let out = &cli.out;
    if let Some(parent) = std::path::Path::new(out).parent().filter(|x| !x.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent)?;
    }
    // matrix.tsv
    let mut w = String::new();
    w.push_str(&format!("species\t{}\tfamilies\n", species.join("\t")));
    for a in &species {
        let na = cnt.keys().filter(|k| k.0 == *a || k.1 == *a).count();
        let cells: Vec<String> = species
            .iter()
            .map(|b| {
                if a == b {
                    "0".into()
                } else {
                    py_fixed(*d_full.get(&ord(a, b)).unwrap_or(&f64::NAN), 6)
                }
            })
            .collect();
        w.push_str(&format!("{}\t{}\t{}\n", a, cells.join("\t"), na));
    }
    std::fs::write(format!("{out}.matrix.tsv"), w)?;
    // tree.nwk
    std::fs::write(format!("{out}.tree.nwk"), format!("{}\n", write_nwk(&cons, cons_root)))?;

    // families.tsv: per-family RF against the consensus
    let mut rows = String::from(
        "family\tdir\tspecies\tpairs\tmean_distance\ttips\tsplits_tree\tsplits_family\tsplits_shared\trf_vs_consensus\n",
    );
    let mut rfs: Vec<u64> = vec![];
    for fam in fam_d.keys() {
        let fd = &fam_d[fam];
        let mut sp: Vec<String> = fd
            .keys()
            .flat_map(|(a, b)| [a.clone(), b.clone()])
            .collect::<HashSet<_>>()
            .into_iter()
            .collect();
        sp.sort();
        let (froot_nodes, froot) = nj(&sp, &fd.iter().map(|(k, &v)| (k.clone(), v)).collect())
            .expect("graph_tree: nj over a family failed");
        let (ntips, sa, sb, inter) = rf(&cons, cons_root, &froot_nodes, froot);
        let rf_v = (sa + sb - 2 * inter) as u64;
        rfs.push(rf_v);
        let mean_vals: Vec<f64> = fd.values().copied().collect();
        let mean = py_sum(&mean_vals) / mean_vals.len() as f64;
        rows.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            fam,
            fam_loc[fam].1,
            sp.len(),
            fd.len(),
            py_fixed(mean, 6),
            ntips,
            sa,
            sb,
            inter,
            rf_v
        ));
    }
    std::fs::write(format!("{out}.families.tsv"), rows)?;

    if reps > 0 {
        let mut counts: Vec<(Vec<String>, u64)> = counts.into_iter().collect();
        counts.sort_by(|a, b| b.1.cmp(&a.1)); // Counter.most_common: stable on first-seen order
        let mut w = String::from("split\treplicates\tpercent\n");
        for (k, c) in counts {
            let rest: Vec<String> = species.iter().filter(|s| !k.contains(s)).cloned().collect();
            w.push_str(&format!(
                "{}|{}\t{}\t{}\n",
                k.join("+"),
                rest.join("+"),
                c,
                py_fixed(100.0 * c as f64 / reps as f64, 1)
            ));
        }
        std::fs::write(format!("{out}.{scheme}.tsv"), w)?;
    }

    let used = fam_d.len();
    let mean_rf = rfs.iter().map(|&r| r as f64).sum::<f64>() / rfs.len() as f64;
    let max_rf = *rfs.iter().max().unwrap();
    let mut msg = format!(
        "graph_tree: {} species, {} families with a topology (of {}); \
         mean RF of a family tree vs the consensus {:.1} (max {}); \
         -> {out}.tree.nwk, {out}.matrix.tsv, {out}.families.tsv",
        species.len(),
        used,
        fams.len(),
        mean_rf,
        max_rf
    );
    if reps > 0 {
        msg.push_str(&format!(", {out}.{scheme}.tsv ({reps} replicates, seed {})", cli.seed));
    }
    println!("{msg}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt_reproduces_cpython() {
        // the well-known first draws of random.Random(1)
        let mut r = Mt::seed_int(1);
        assert_eq!(r.res53(), 0.13436424411240122);
        assert_eq!(r.res53(), 0.8474337369372327);
        assert_eq!(r.res53(), 0.763774618976614);
        // randbelow / getrandbits / choices / sample streams (CPython 3.12.16, verified against)
        let mut r = Mt::seed_int(1);
        assert_eq!((0..4).map(|_| r.randbelow(3)).collect::<Vec<_>>(), vec![0, 2, 0, 1]);
        let mut r = Mt::seed_int(1);
        assert_eq!((0..4).map(|_| r.randbelow(17)).collect::<Vec<_>>(), vec![4, 2, 8, 3]);
        let mut r = Mt::seed_int(1);
        assert_eq!(r.getrandbits(64), 10499958131665514997);
        let mut r = Mt::seed_int(1);
        assert_eq!(r.choices(5, 4), vec![0, 4, 3, 1]);
        let mut r = Mt::seed_int(1);
        assert_eq!(r.sample(10, 3), vec![2, 1, 4]);
        let mut r = Mt::seed_int(42);
        assert_eq!(r.sample(100, 4), vec![81, 14, 3, 94]);
        // the panel shapes: 21-family jackknife draw and bootstrap draw
        let mut r = Mt::seed_int(7);
        assert_eq!(r.sample(21, 10), vec![10, 4, 12, 1, 2, 3, 5, 9, 0, 8]);
        let mut r = Mt::seed_int(7);
        assert_eq!(r.choices(21, 21)[..8], [6, 3, 13, 1, 11, 7, 1, 10]);
    }

    #[test]
    fn py_sum_matches_cpython() {
        // vectors generated with CPython 3.12.16's sum() (Neumaier; a plain left fold gives a
        // different last ulp on the first vector already)
        let v = [-3.523344703336753e-05, -2.10353007153653e-07, -85.51274266649145];
        assert_eq!(py_sum(&v), -85.51277811029149);
        let v = [-811.7399161206349, -88.40021504505864, -5.706036383286766e-06, -1.3270863267522827e-06];
        assert_eq!(py_sum(&v), -900.1401381988163);
        let v = [
            -51.867399974594996, -150.96162171497207, -0.0007523960777007088, 261.2518314634742,
            895.4178849140113, 1.7108284528077355e-07, 9.525102111858401e-07,
        ];
        assert_eq!(py_sum(&v), 953.8399434154338);
        // the R(SRC) case that exposed the 3.12 change
        let v = [0.0018380952380952313, 0.0018095238095238164, 0.0015380952380952167];
        assert_eq!(py_sum(&v), 0.005185714285714264);
    }

    #[test]
    fn nj_cherry_and_write() {
        // the graph_tree selftest's F1 fixture: A and B are the cherry, C the outgroup. Distances arrive
        // as 1 - share like the pipeline computes them (1 - 0.99, not the literal 0.01: the tie-breaks
        // between the three Q values live in the last ulp, so the input bits must be the pipeline's)
        let fd: HashMap<Pair, f64> = [
            (("A", "B"), 1.0 - 0.99),
            (("A", "C"), 1.0 - 0.98),
            (("B", "C"), 1.0 - 0.97),
        ]
        .into_iter()
        .map(|(k, v)| ((k.0.into(), k.1.into()), v))
        .collect();
        let (nodes, root) = nj(&["A".into(), "B".into(), "C".into()], &fd).unwrap();
        let cherry: HashSet<String> = nodes[root]
            .ch
            .iter()
            .filter(|&&c| !nodes[c].ch.is_empty())
            .flat_map(|&c| tip_names(&nodes, c))
            .collect();
        assert_eq!(cherry, ["A".to_string(), "B".to_string()].into_iter().collect());
        assert!(write_nwk(&nodes, root).starts_with('('));
    }

    #[test]
    fn formats_match_python() {
        assert_eq!(py_fixed(0.000505, 6), "0.000505");
        assert_eq!(py_fixed(f64::NAN, 6), "nan");
        assert_eq!(py_g(71.0, 6), "71");
        assert_eq!(py_g(66.5, 6), "66.5");
        assert_eq!(py_g(0.00022857142857142858, 10), "0.0002285714286");
        assert_eq!(py_g(1e-5, 10), "1e-05");
        assert_eq!(py_g(100.0, 6), "100");
    }

    #[test]
    fn round_half_even() {
        assert_eq!(py_round(1.5), 2);
        assert_eq!(py_round(2.5), 2);
        assert_eq!(py_round(10.5), 10);
        assert_eq!(py_round(11.5), 12);
    }

}

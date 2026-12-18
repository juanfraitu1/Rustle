//! Rust version of the comparing half of tools/graph_compare.py, tables byte for byte the script's
//! (the script stays the readable reference and keeps `stage`, which builds the graphs):
//!   graph_compare g2g DIR [--node-pairs | --near-ends | --by-column]                          -> DIR/g2g.tsv
//!   graph_compare g2s DIR [--truth T.gtf] [--direct] [--node-pairs | --near-ends | --by-column] -> DIR/g2s.tsv, DIR/g2s.gtf
//!   graph_compare junctions DIR OUT.tsv [--near-ends]                                          -> gene_graph.py's junctions.tsv, by position
//! DIR holds spliced.gfa, tx.info.tsv, loci.fa, tx.gtf (and loci.paf for --by-column), as gene_graph.build writes them.
//! What a junction is and when it is carried to another copy is documented at the top of the script.
//! shortcut: the junctions table sorts and prints node names the way Python's repr does for plain names (vg's numbers);
//! a node name with a quote or a backslash would sort differently. Upgrade if graphs ever carry such names.

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use indexmap::IndexMap;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(clap::Args, Clone, Copy)]
struct Mode {
    /// The node rule of register 2249: a junction is an edge of the spliced graph.
    #[arg(long)]
    node_pairs: bool,
    /// Register 2263: an intron end is held by its end base and the next base into the exon.
    #[arg(long)]
    near_ends: bool,
    /// Register 2272: an intron end is also the position it is aligned to in DIR/loci.paf.
    #[arg(long)]
    by_column: bool,
}

#[derive(Parser)]
#[command(name = "graph_compare", about = "Compare the splice graphs of a family's copies (Rust version of tools/graph_compare.py g2g / g2s / junctions)")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Per ordered pair of spliced copies: junctions and chains carried from one to the other.
    G2g {
        dir: String,
        #[command(flatten)]
        mode: Mode,
    },
    /// Per copy: junctions and chains carried from its nearest spliced copy and from the majority.
    G2s {
        dir: String,
        #[arg(long)]
        truth: Option<String>,
        /// Also the junctions of `minimap2 -x splice` of the nearest copy's transcripts on the copy's locus.
        #[arg(long)]
        direct: bool,
        #[command(flatten)]
        mode: Mode,
    },
    /// used / site / absent per copy for every junction, by position.
    Junctions {
        dir: String,
        out: String,
        #[arg(long)]
        near_ends: bool,
    },
}

type Iv = (i64, i64);
/// An intron end or a graph place. kind: 0 donor end, 1 acceptor end, 2 / 3 the next base into the exon ('dn' / 'an'),
/// BASE a bare graph base, STEP a whole oriented node (node rule).
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
struct End {
    kind: u8,
    node: u32,
    off: i64,
    sign: u8,
}
const BASE: u8 = 4;
const STEP: u8 = 5;
type Junction = (End, End);
type Step = (u32, u8);

struct Graph {
    dir: String,
    by_position: bool,
    near: bool,
    names: Vec<String>,                              // node names
    len: Vec<i64>,                                   // node lengths
    seq: IndexMap<String, String>,                   // loci.fa
    copies: Vec<String>,
    pos: HashMap<String, HashMap<Step, Iv>>,         // node rule: steps on nodes a copy passes once -> span on the copy
    bp: HashMap<String, HashMap<u32, i64>>,
    steps: HashMap<String, Vec<Step>>,
    starts: HashMap<String, Vec<i64>>,
    occ: HashMap<String, HashMap<u32, Vec<(i64, u8)>>>,
    cls: HashMap<End, (Vec<End>, Vec<End>)>,         // end -> (its end bases, its next bases)
    chains: HashMap<String, HashSet<Vec<Junction>>>,
    own: HashMap<String, HashSet<Iv>>,
    junc: HashMap<String, HashSet<Junction>>,
    spliced: Vec<String>,
}

fn read(p: &str) -> Result<String> {
    std::fs::read_to_string(p).with_context(|| format!("read {p}"))
}

fn int(s: &str) -> Result<i64> {
    s.trim().parse().with_context(|| format!("not a whole number: {s:?}"))
}

fn fasta(p: &str) -> Result<IndexMap<String, String>> {
    let mut s: IndexMap<String, String> = IndexMap::new();
    let mut cur = None;
    for l in read(p)?.lines() {
        if let Some(h) = l.strip_prefix('>') {
            let n = h.split_whitespace().next().with_context(|| format!("{p}: a record without a name"))?;
            s.insert(n.to_string(), String::new()); // a repeated name starts again, at its first place
            cur = s.get_index_of(n);
        } else {
            s[cur.with_context(|| format!("{p}: sequence before the first record"))?].push_str(l.trim());
        }
    }
    Ok(s)
}

/// seqname -> {transcript: sorted exons (start0, end)}, both in file order.
fn gtf_tx(p: &str) -> Result<IndexMap<String, IndexMap<String, Vec<Iv>>>> {
    let mut t: IndexMap<String, IndexMap<String, Vec<Iv>>> = IndexMap::new();
    for l in read(p)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let id = f[8].split("transcript_id \"").skip(1).find_map(|r| r.split('"').next().filter(|x| !x.is_empty())).with_context(|| format!("{p}: an exon without transcript_id: {l}"))?;
            t.entry(f[0].to_string()).or_default().entry(id.to_string()).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
    }
    t.values_mut().flat_map(|d| d.values_mut()).for_each(|e| e.sort_unstable());
    Ok(t)
}

/// {transcript: exons} -> (introns, chains)
fn introns(t: Option<&IndexMap<String, Vec<Iv>>>) -> (HashSet<Iv>, HashSet<Vec<Iv>>) {
    let ch: HashSet<Vec<Iv>> = t.into_iter().flat_map(|d| d.values()).map(|e| e.windows(2).map(|w| (w[0].1, w[1].0)).collect::<Vec<_>>()).filter(|c| !c.is_empty()).collect();
    (ch.iter().flatten().copied().collect(), ch)
}

/// The union-find of the script (`up`): elements in the order first seen.
#[derive(Default)]
struct Up {
    id: IndexMap<End, usize>,
    up: Vec<usize>,
}
impl Up {
    fn find(&mut self, x: End) -> End {
        let n = self.id.len();
        let mut i = *self.id.entry(x).or_insert(n);
        if i == self.up.len() {
            self.up.push(i);
        }
        while self.up[i] != i {
            self.up[i] = self.up[self.up[i]];
            i = self.up[i];
        }
        *self.id.get_index(i).unwrap().0
    }
    /// Python's `up[find(a)] = find(b)`: the right side is evaluated first.
    fn join(&mut self, a: End, b: End) {
        let rb = self.find(b);
        let ra = self.find(a);
        let (ia, ib) = (self.id[&ra], self.id[&rb]);
        self.up[ia] = ib;
    }
}

/// The (number, operation) pairs of a PAF line's cg:Z: tag.
fn cigar(c: &[&str], line: &str) -> Result<Vec<(i64, u8)>> {
    let cg = c.iter().skip(12).find_map(|x| x.strip_prefix("cg:Z:")).with_context(|| format!("no cg:Z: tag: {line}"))?;
    let (mut out, mut n) = (Vec::new(), String::new());
    for ch in cg.chars() {
        if ch.is_ascii_digit() {
            n.push(ch);
        } else {
            if !n.is_empty() && "MIDNX=".contains(ch) {
                out.push((int(&n)?, ch as u8));
            }
            n.clear();
        }
    }
    Ok(out)
}

impl Graph {
    fn new(dir: &str, by_position: bool, near: bool, column: bool) -> Result<Graph> {
        let by_position = by_position || near || column;
        let p = |x: &str| format!("{dir}/{x}");
        let (mut names, mut len, mut ids): (Vec<String>, Vec<i64>, HashMap<String, u32>) = (Vec::new(), Vec::new(), HashMap::new());
        let mut raw_paths: IndexMap<String, String> = IndexMap::new();
        for l in read(&p("spliced.gfa"))?.lines() {
            let c: Vec<&str> = l.split('\t').collect();
            if c[0] == "S" {
                match ids.get(c[1]) {
                    Some(&i) => len[i as usize] = c[2].chars().count() as i64,
                    None => {
                        ids.insert(c[1].to_string(), names.len() as u32);
                        names.push(c[1].to_string());
                        len.push(c[2].chars().count() as i64);
                    }
                }
            } else if c[0] == "P" {
                raw_paths.insert(c[1].to_string(), c[2].to_string());
            }
        }
        let mut paths: IndexMap<String, Vec<Step>> = IndexMap::new();
        for (n, s) in &raw_paths {
            let mut v = Vec::new();
            for x in s.split(',') {
                let cut = x.char_indices().last().with_context(|| format!("path {n}: an empty step"))?.0;
                let node = *ids.get(&x[..cut]).with_context(|| format!("path {n}: node {} has no S line", &x[..cut]))?;
                v.push((node, x.as_bytes()[cut]));
            }
            paths.insert(n.clone(), v);
        }
        let seq = fasta(&p("loci.fa"))?;
        let copies: Vec<String> = seq.keys().filter(|t| paths.contains_key(*t)).cloned().collect();
        let mut owner: HashMap<&str, &str> = HashMap::new();
        let info = read(&p("tx.info.tsv"))?;
        for l in info.lines().skip(1) {
            let r: Vec<&str> = l.split('\t').collect();
            if r.len() < 4 {
                bail!("{}: fewer than four columns: {l}", p("tx.info.tsv"));
            }
            owner.insert(r[0], r[3]);
        }
        let l = |n: u32| len[n as usize];
        let (mut pos, mut bp, mut edges) = (HashMap::new(), HashMap::new(), HashMap::new());
        for t in &copies {
            let st = &paths[t];
            let mut n: HashMap<u32, usize> = HashMap::new();
            st.iter().for_each(|s| *n.entry(s.0).or_default() += 1);
            let (mut o, mut m) = (0, HashMap::new());
            for s in st {
                if n[&s.0] == 1 {
                    m.insert(*s, (o, o + l(s.0)));
                }
                o += l(s.0);
            }
            pos.insert(t.clone(), m);
            edges.insert(t.as_str(), st.windows(2).map(|w| (w[0], w[1])).collect::<HashSet<(Step, Step)>>());
            bp.insert(t.clone(), st.iter().map(|s| (s.0, l(s.0))).collect::<HashMap<u32, i64>>());
        }
        let mut chains: HashMap<String, HashSet<Vec<Junction>>> = copies.iter().map(|t| (t.clone(), HashSet::new())).collect();
        let step_end = |s: Step| End { kind: STEP, node: s.0, off: 0, sign: s.1 };
        for (name, st) in &paths {
            // '#' = a vgstore path (HAP1#tag ...), not a transcript
            if seq.contains_key(name) || name.contains('#') {
                continue;
            }
            let o = *owner.get(name.as_str()).with_context(|| format!("path {name} is not in tx.info.tsv"))?;
            let e = edges.get(o).with_context(|| format!("path {name}: its copy {o} has no path"))?;
            let ch: Vec<Junction> = st.windows(2).filter(|w| !e.contains(&(w[0], w[1]))).map(|w| (step_end(w[0]), step_end(w[1]))).collect();
            if !ch.is_empty() {
                chains.get_mut(o).unwrap().insert(ch);
            }
        }
        let mut g = Graph {
            dir: dir.to_string(), by_position, near, names, len, seq, copies, pos, bp, chains,
            steps: HashMap::new(), starts: HashMap::new(), occ: HashMap::new(), cls: HashMap::new(), own: HashMap::new(), junc: HashMap::new(), spliced: Vec::new(),
        };
        if by_position {
            for t in &g.copies {
                let (mut o, mut st, mut oc): (i64, Vec<i64>, HashMap<u32, Vec<(i64, u8)>>) = (0, Vec::new(), HashMap::new());
                for s in &paths[t] {
                    st.push(o);
                    oc.entry(s.0).or_default().push((o, s.1));
                    o += g.len[s.0 as usize];
                }
                g.steps.insert(t.clone(), paths[t].clone());
                g.starts.insert(t.clone(), st);
                g.occ.insert(t.clone(), oc);
            }
            let tx = gtf_tx(&p("tx.gtf"))?;
            let mut up = Up::default();
            // per copy, per transcript: (donor end, acceptor end, intron)
            let mut raw: Vec<Vec<Vec<(End, End, Iv)>>> = Vec::new();
            for t in &g.copies {
                let n = g.seq[t].chars().count() as i64;
                let end = |up: &mut Up, p: i64, k: u8, step: i64| -> Result<End> {
                    let b = End { kind: k, ..g.base(t, p)? };
                    if near && 0 <= p + step && p + step < n {
                        up.join(End { kind: k + 2, ..g.base(t, p + step)? }, b);
                    }
                    Ok(b)
                };
                let mut per_tx = Vec::new();
                for ex in tx.get(t).into_iter().flat_map(|d| d.values()) {
                    let mut ins = Vec::new();
                    for w in ex.windows(2).filter(|w| w[1].0 > w[0].1) {
                        let d = end(&mut up, w[0].1 - 1, 0, -1)?;
                        ins.push((d, end(&mut up, w[1].0, 1, 1)?, (w[0].1, w[1].0)));
                    }
                    per_tx.push(ins);
                }
                raw.push(per_tx);
            }
            if column {
                // an end and the position it is aligned to are one end
                let mut ends: HashMap<&str, [Vec<i64>; 2]> = HashMap::new();
                for (t, r) in g.copies.iter().zip(&raw) {
                    let mut e = [Vec::new(), Vec::new()];
                    for (_, _, i) in r.iter().flatten() {
                        e[0].push(i.0 - 1);
                        e[1].push(i.1);
                    }
                    e.iter_mut().for_each(|v| {
                        v.sort_unstable();
                        v.dedup();
                    });
                    ends.insert(t.as_str(), e);
                }
                for line in read(&p("loci.paf"))?.lines() {
                    let c: Vec<&str> = line.split('\t').collect();
                    let (q, t) = (c[0], c[5]);
                    if c[4] == "-" || q == t || !ends.contains_key(q) || !ends.contains_key(t) {
                        continue;
                    }
                    let (mut qi, mut ti) = (int(c[2])?, int(c[7])?);
                    for (n, op) in cigar(&c, line)? {
                        if b"M=X".contains(&op) {
                            for k in 0..2u8 {
                                let within = |v: &'_ [i64], a: i64| v[v.partition_point(|x| *x < a)..v.partition_point(|x| *x < a + n)].to_vec();
                                for x in within(&ends[q][k as usize], qi) {
                                    up.join(End { kind: k, ..g.base(t, ti + x - qi)? }, End { kind: k, ..g.base(q, x)? });
                                }
                                for x in within(&ends[t][k as usize], ti) {
                                    up.join(End { kind: k, ..g.base(q, qi + x - ti)? }, End { kind: k, ..g.base(t, x)? });
                                }
                            }
                        }
                        if b"M=XI".contains(&op) {
                            qi += n;
                        }
                        if b"M=XDN".contains(&op) {
                            ti += n;
                        }
                    }
                }
            }
            let near = near || column;
            let mut key = |x: End, y: End| if near { (up.find(x), up.find(y)) } else { (End { kind: BASE, ..x }, End { kind: BASE, ..y }) };
            let keyed: Vec<Vec<Vec<(Junction, Iv)>>> = raw.iter().map(|r| r.iter().map(|ins| ins.iter().map(|&(x, y, i)| (key(x, y), i)).collect()).collect()).collect();
            for i in 0..up.id.len() {
                let x = *up.id.get_index(i).unwrap().0;
                let e = g.cls.entry(up.find(x)).or_default();
                (if x.kind < 2 { &mut e.0 } else { &mut e.1 }).push(End { kind: BASE, ..x });
            }
            g.chains = g.copies.iter().map(|t| (t.clone(), HashSet::new())).collect();
            for (t, r) in g.copies.iter().zip(&keyed) {
                g.own.insert(t.clone(), r.iter().flatten().map(|x| x.1).collect());
                for ins in r.iter().filter(|ins| !ins.is_empty()) {
                    g.chains.get_mut(t).unwrap().insert(ins.iter().map(|x| x.0).collect());
                }
            }
            g.near = near;
        }
        g.junc = g.copies.iter().map(|t| (t.clone(), g.chains[t].iter().flatten().copied().collect())).collect();
        g.spliced = g.copies.iter().filter(|t| !g.junc[*t].is_empty()).cloned().collect();
        Ok(g)
    }

    /// Position on copy t -> graph base (node, offset on the node's forward strand, direction).
    fn base(&self, t: &str, p: i64) -> Result<End> {
        let st = &self.starts[t];
        let i = st.partition_point(|x| *x <= p);
        if i == 0 {
            bail!("copy {t}: position {p} is before its path");
        }
        let (s, o) = (self.steps[t][i - 1], p - st[i - 1]);
        Ok(End { kind: BASE, node: s.0, off: if s.1 == b'+' { o } else { self.len[s.0 as usize] - 1 - o }, sign: s.1 })
    }

    /// Graph base -> positions on copy t, in path order.
    fn place(&self, t: &str, b: End) -> Vec<i64> {
        let shift = if b.sign == b'+' { b.off } else { self.len[b.node as usize] - 1 - b.off };
        self.occ[t].get(&b.node).into_iter().flatten().filter(|x| x.1 == b.sign).map(|x| x.0 + shift).collect()
    }

    /// An end -> its positions on copy t (shift: from the next base back to the end base).
    fn place_end(&self, t: &str, k: End, shift: i64) -> Vec<i64> {
        let Some((b, n)) = self.cls.get(&k) else { return Vec::new() };
        let sorted = |v: &[End], s: i64| {
            let mut x: Vec<i64> = v.iter().flat_map(|g| self.place(t, *g)).map(|x| x + s).collect();
            x.sort_unstable();
            x.dedup();
            x
        };
        let at = sorted(b, 0); // the end bases first: beside an insertion the next base points one off
        if at.is_empty() { sorted(n, shift) } else { at }
    }

    /// Junction -> its introns (start0, end) on copy t.
    fn carry_all(&self, e: &Junction, t: &str) -> Vec<Iv> {
        if !self.by_position {
            return self.carry(e, t).into_iter().collect();
        }
        let (d, a) = if self.near { (self.place_end(t, e.0, 1), self.place_end(t, e.1, -1)) } else { (self.place(t, e.0), self.place(t, e.1)) };
        if d.is_empty() || d.len() != a.len() || d.iter().zip(&a).any(|(x, y)| x + 1 >= *y) || a.iter().zip(&d[1..]).any(|(y, x)| y >= x) {
            return Vec::new();
        }
        d.iter().zip(&a).map(|(x, y)| (x + 1, *y)).collect()
    }

    fn own_introns(&self, t: &str) -> HashSet<Iv> {
        if self.by_position { self.own[t].clone() } else { self.junc[t].iter().filter_map(|e| self.carry(e, t)).collect() }
    }

    /// Junction -> its one intron on copy t.
    fn carry(&self, e: &Junction, t: &str) -> Option<Iv> {
        if self.by_position {
            let r = self.carry_all(e, t);
            return if r.len() == 1 { Some(r[0]) } else { None };
        }
        let (a, b) = (self.pos[t].get(&(e.0.node, e.0.sign))?, self.pos[t].get(&(e.1.node, e.1.sign))?);
        if a.1 < b.0 { Some((a.1, b.0)) } else { None }
    }

    fn carry_chain(&self, c: &[Junction], t: &str) -> Option<Vec<Iv>> {
        c.iter().map(|e| self.carry(e, t)).collect()
    }

    /// Shared node bases / shorter locus.
    fn share(&self, a: &str, b: &str) -> f64 {
        let (x, y) = (&self.bp[a], &self.bp[b]);
        x.iter().filter(|(n, _)| y.contains_key(n)).map(|(_, v)| v).sum::<i64>() as f64 / x.values().sum::<i64>().min(y.values().sum()) as f64
    }

    fn nearest(&self, t: &str) -> Option<&str> {
        self.spliced.iter().filter(|o| *o != t).map(|o| (self.share(t, o), o.as_str())).max_by(|a, b| a.partial_cmp(b).unwrap()).map(|x| x.1)
    }

    fn canonical(&self, t: &str, i: Iv) -> bool {
        let s = self.seq[t].as_bytes();
        let at = |a: i64, b: i64| if a < 0 { &s[0..0] } else { &s[(a as usize).min(s.len())..(b as usize).min(s.len())] };
        matches!(at(i.0, i.0 + 2), b"GT" | b"GC") && at(i.1 - 2, i.1) == b"AG"
    }

    /// Python's str() of an end, as the junctions table prints and sorts it.
    fn show(&self, e: End) -> String {
        let b = format!("('{}', {}, '{}')", self.names[e.node as usize], e.off, e.sign as char);
        match e.kind {
            BASE => b,
            STEP => format!("{}{}", self.names[e.node as usize], e.sign as char),
            k => format!("('{}', {b})", ["d", "a", "dn", "an"][k as usize]),
        }
    }
}

fn write(p: &str, head: &str, rows: &[Vec<String>]) -> Result<()> {
    let tmp = format!("{p}.tmp");
    let mut s = format!("{head}\n");
    rows.iter().for_each(|r| {
        s += &r.join("\t");
        s.push('\n')
    });
    std::fs::write(&tmp, s).with_context(|| format!("write {tmp}"))?;
    Ok(std::fs::rename(&tmp, p)?)
}

const G2G: &str = "copy\tother\tshared_bases\tjunctions\tcarried\tother_uses\tchains\tchains_carried\tother_has_chain";
const G2S: &str = "copy\tspliced\tnearest\tshared_bases\tnearest_junctions\tnear_carried\tnear_canonical\tnear_chains\tmaj_carried\tdirect_junctions\t\
own_junctions\tnear_own\tmaj_own\tdirect_own\ttruth_junctions\tnear_truth\tmaj_truth\tdirect_truth\ttruth_chains\tnear_chains_truth";

fn g2g(g: &Graph) -> Vec<Vec<String>> {
    let mut rows = Vec::new();
    for a in &g.spliced {
        for b in g.spliced.iter().filter(|b| *b != a) {
            let jc: Vec<&Junction> = g.junc[a].iter().filter(|e| !g.carry_all(e, b).is_empty()).collect();
            let cc: Vec<&Vec<Junction>> = g.chains[a].iter().filter(|c| g.carry_chain(c, b).is_some()).collect();
            let n = [g.junc[a].len(), jc.len(), jc.iter().filter(|e| g.junc[b].contains(**e)).count(), g.chains[a].len(), cc.len(), cc.iter().filter(|c| g.chains[b].contains(**c)).count()];
            rows.push([a.clone(), b.clone(), format!("{:.4}", g.share(a, b))].into_iter().chain(n.iter().map(|x| x.to_string())).collect());
        }
    }
    rows
}

/// Introns of src's transcripts spliced-aligned to t's locus.
fn direct(g: &Graph, src: &str, t: &str, txg: &IndexMap<String, IndexMap<String, Vec<Iv>>>) -> Result<HashSet<Iv>> {
    let (q, r) = (format!("{}/.direct.{}.fa", g.dir, std::process::id()), format!("{}/.direct.{}.ref.fa", g.dir, std::process::id()));
    let s = &g.seq[src];
    let cut = |a: i64, b: i64| s.get((a.max(0) as usize).min(s.len())..(b.max(0) as usize).min(s.len())).unwrap_or("");
    let fa: String = txg.get(src).into_iter().flatten().map(|(n, ex)| format!(">{n}\n{}\n", ex.iter().map(|&(a, b)| cut(a, b)).collect::<String>())).collect();
    std::fs::write(&q, fa)?;
    std::fs::write(&r, format!(">{t}\n{}\n", g.seq[t]))?;
    let o = std::process::Command::new("minimap2").args(["-c", "-x", "splice", "--secondary=no", &r, &q]).output();
    let _ = (std::fs::remove_file(&q), std::fs::remove_file(&r));
    let o = o.context("run minimap2")?;
    if !o.status.success() {
        let e = String::from_utf8_lossy(&o.stderr);
        bail!("minimap2 failed: {}", &e[e.len().saturating_sub(300)..]);
    }
    let mut out = HashSet::new();
    for l in String::from_utf8_lossy(&o.stdout).lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f[4] != "+" {
            continue;
        }
        let mut p = int(f[7])?;
        for (n, op) in cigar(&f, l)? {
            if op == b'N' {
                out.insert((p, p + n));
            }
            if b"MDN=X".contains(&op) {
                p += n;
            }
        }
    }
    Ok(out)
}

type Model = (String, String, String, bool, Vec<Iv>);
/// -> rows, carried models, own junctions on repeated nodes (node rule only)
fn g2s(g: &Graph, truth: Option<&IndexMap<String, IndexMap<String, Vec<Iv>>>>, use_direct: bool) -> Result<(Vec<Vec<String>>, Vec<Model>, i64)> {
    let txg = if use_direct { gtf_tx(&format!("{}/tx.gtf", g.dir))? } else { IndexMap::new() };
    let (mut rows, mut models) = (Vec::new(), Vec::new());
    let mut repeat = 0;
    for t in &g.copies {
        let Some(src) = g.nearest(t) else { continue };
        let own = g.own_introns(t);
        if !g.by_position {
            repeat += g.junc[t].len() as i64 - own.len() as i64;
        }
        let tr = truth.map(|x| introns(x.get(t)));
        let near: HashSet<Iv> = g.junc[src].iter().flat_map(|e| g.carry_all(e, t)).collect();
        let nch: HashSet<Vec<Iv>> = g.chains[src].iter().filter_map(|c| g.carry_chain(c, t)).collect();
        let mut users: HashMap<&Junction, usize> = HashMap::new();
        for o in g.spliced.iter().filter(|o| *o != t) {
            g.junc[o].iter().filter(|e| !g.carry_all(e, t).is_empty()).for_each(|e| *users.entry(e).or_default() += 1);
        }
        let mut maj: HashSet<Iv> = HashSet::new();
        for (e, n) in &users {
            let have = g.spliced.iter().filter(|o| *o != t && (g.junc[*o].contains(*e) || !g.carry_all(e, o).is_empty())).count();
            if 2 * n >= have {
                maj.extend(g.carry_all(e, t));
            }
        }
        let dj = if use_direct { Some(direct(g, src, t, &txg)?) } else { None };
        let n = |x: usize| x.to_string();
        let hit = |s: Option<&HashSet<Iv>>, r: Option<&HashSet<Iv>>| match (s, r) {
            (Some(s), Some(r)) => n(s.intersection(r).count()),
            _ => String::new(),
        };
        let (tj, tc) = (tr.as_ref().map(|x| &x.0), tr.as_ref().map(|x| &x.1));
        rows.push(vec![
            t.clone(), n(!g.junc[t].is_empty() as usize), src.to_string(), format!("{:.4}", g.share(t, src)), n(g.junc[src].len()), n(near.len()),
            n(near.iter().filter(|i| g.canonical(t, **i)).count()), n(nch.len()), n(maj.len()), dj.as_ref().map_or(String::new(), |d| n(d.len())), n(own.len()),
            hit(Some(&near), Some(&own)), hit(Some(&maj), Some(&own)), hit(dj.as_ref(), Some(&own)),
            tj.map_or(String::new(), |x| n(x.len())), hit(Some(&near), tj), hit(Some(&maj), tj), hit(dj.as_ref(), tj),
            tc.map_or(String::new(), |x| n(x.len())), tc.map_or(String::new(), |x| n(nch.intersection(x).count())),
        ]);
        let mut sorted: Vec<&Vec<Iv>> = nch.iter().collect();
        sorted.sort_unstable();
        let end = g.seq[t].chars().count() as i64;
        for (k, c) in sorted.iter().enumerate() {
            let mut ex = vec![((c[0].0 - 50).max(0), c[0].0)];
            ex.extend(c.windows(2).map(|w| (w[0].1, w[1].0)));
            ex.push((c[c.len() - 1].1, end.min(c[c.len() - 1].1 + 50)));
            models.push((t.clone(), format!("{t}|carried.{}", k + 1), src.to_string(), c.iter().all(|i| g.canonical(t, *i)), ex));
        }
    }
    Ok((rows, models, repeat))
}

/// junctions.tsv of gene_graph.py with junctions by position: used / site / absent per copy.
fn junction_table(dir: &str, out: &str, near: bool) -> Result<usize> {
    let g = Graph::new(dir, true, near, false)?;
    let all: HashSet<Junction> = g.copies.iter().flat_map(|t| g.junc[t].iter().copied()).collect();
    let mut keys: Vec<(String, Junction)> = all.into_iter().map(|k| (format!("({}, {})", g.show(k.0), g.show(k.1)), k)).collect();
    keys.sort_unstable();
    let mut rows = Vec::new();
    for (_, k) in &keys {
        let st: Vec<&str> = g.copies.iter().map(|t| if g.junc[t].contains(k) { "used" } else if !g.carry_all(k, t).is_empty() { "site" } else { "absent" }).collect();
        let mut r = vec![g.show(k.0), g.show(k.1), st.iter().filter(|x| **x == "used").count().to_string()];
        r.extend(st.iter().map(|x| x.to_string()));
        rows.push(r);
    }
    write(out, &format!("from\tto\tspecies_using\t{}", g.copies.join("\t")), &rows)?;
    Ok(rows.len())
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::G2g { dir, mode } => {
            let g = Graph::new(&dir, !mode.node_pairs, mode.near_ends, mode.by_column)?;
            write(&format!("{dir}/g2g.tsv"), G2G, &g2g(&g))?;
            println!("{dir}: {} copies, {} spliced", g.copies.len(), g.spliced.len());
        }
        Cmd::G2s { dir, truth, direct, mode } => {
            let g = Graph::new(&dir, !mode.node_pairs, mode.near_ends, mode.by_column)?;
            let truth = truth.map(|t| gtf_tx(&t)).transpose()?;
            let (rows, models, repeat) = g2s(&g, truth.as_ref(), direct)?;
            write(&format!("{dir}/g2s.tsv"), G2S, &rows)?;
            let mut s = String::new();
            for (t, n, src, can, ex) in &models {
                for (a, b) in ex {
                    s += &format!("{t}\tgraph_compare\texon\t{}\t{b}\t.\t+\t.\ttranscript_id \"{n}\"; carried_from \"{src}\"; canonical \"{}\";\n", a + 1, *can as u8);
                }
            }
            let tmp = format!("{dir}/g2s.gtf.tmp");
            std::fs::File::create(&tmp)?.write_all(s.as_bytes())?;
            std::fs::rename(&tmp, format!("{dir}/g2s.gtf"))?;
            println!("{dir}: {} copies, {} carried chains, {} own junctions on repeated nodes", rows.len(), models.len(), repeat);
        }
        Cmd::Junctions { dir, out, near_ends } => println!("{dir}: {} junctions -> {out}", junction_table(&dir, &out, near_ends)?),
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    /// The first cases of `graph_compare.py --selftest`: copy A = nodes 1 2 3 4 5 (exon 1, intron 2-3-4, exon 5),
    /// B = 1 6 3 4 5 (one differing node), C = 1 5 (intron deleted), then D = two tandem units of A.
    #[test]
    fn junctions_are_carried_as_in_the_script() {
        let d = tempfile::tempdir().unwrap();
        let dir = d.path().to_str().unwrap();
        let nodes = [("1", "ACGTACGTAC"), ("2", "GTAAG"), ("3", "CCCC"), ("4", "TTTAG"), ("5", "GGGGGGGGGG"), ("6", "GCAAG")];
        let lay = |paths: &[(&str, &str)], loci: &str, gtf: &str| {
            let seq = |p: &str| p.split(',').map(|x| nodes.iter().find(|n| n.0 == &x[..x.len() - 1]).unwrap().1).collect::<String>();
            let gfa = format!("H\tVN:Z:1.0\n{}{}", nodes.iter().map(|(k, v)| format!("S\t{k}\t{v}\n")).collect::<String>(), paths.iter().map(|(k, v)| format!("P\t{k}\t{v}\t*\n")).collect::<String>());
            fs::write(format!("{dir}/spliced.gfa"), gfa).unwrap();
            fs::write(format!("{dir}/loci.fa"), loci.chars().map(|c| format!(">{c}\n{}\n", seq(paths.iter().find(|p| p.0.len() == 1 && p.0.starts_with(c)).unwrap().1))).collect::<String>()).unwrap();
            fs::write(format!("{dir}/tx.info.tsv"), "Name\tLength\tTranscripts\tHaplotypes\nA|t_R1\t20\tA|t\tA\n").unwrap();
            fs::write(format!("{dir}/tx.gtf"), gtf).unwrap();
        };
        let ex = |c: &str, t: &str, v: &[(i64, i64)]| v.iter().map(|(a, b)| format!("{c}\tpan\texon\t{a}\t{b}\t.\t+\t.\ttranscript_id \"{t}\";\n")).collect::<String>();
        let mut paths = vec![("A", "1+,2+,3+,4+,5+"), ("B", "1+,6+,3+,4+,5+"), ("C", "1+,5+"), ("A|t_R1", "1+,5+")];
        let gtf = ex("A", "A|t", &[(1, 10), (25, 34)]);
        lay(&paths, "ABC", &gtf);
        let g = Graph::new(dir, false, false, false).unwrap();
        let e = *g.junc["A"].iter().next().unwrap();
        assert!(g.spliced == ["A"] && g.junc["A"].len() == 1 && g.show(e.0) == "1+" && g.show(e.1) == "5+");
        assert!(g.carry(&e, "A") == Some((10, 24)) && g.carry(&e, "B") == Some((10, 24)) && g.carry(&e, "C").is_none()); // C: the edge is C's own path, no intron left
        assert!(g.canonical("A", (10, 24)) && g.canonical("B", (10, 24)) && g.nearest("B") == Some("A") && g.nearest("A").is_none());
        let truth: IndexMap<String, IndexMap<String, Vec<Iv>>> = IndexMap::from([("B".to_string(), IndexMap::from([("x".to_string(), vec![(0, 10), (24, 34)])])), ("C".to_string(), IndexMap::from([("y".to_string(), vec![(0, 20)])]))]);
        let (rows, models, _) = g2s(&g, Some(&truth), false).unwrap();
        let r: HashMap<&str, &Vec<String>> = rows.iter().map(|x| (x[0].as_str(), x)).collect();
        assert!(r["B"][5] == "1" && r["B"][6] == "1" && r["B"][14] == "1" && r["B"][15] == "1" && r["B"][19] == "1", "{:?}", r["B"]);
        assert!(r["C"][5] == "0" && r["C"][14] == "0" && models[0].4 == [(0, 10), (24, 34)], "{:?}", r["C"]);
        assert!(g2g(&g).is_empty());
        // by position: the junction of A lands in both units of D; node pairs carry it to neither
        paths.push(("D", "1+,2+,3+,4+,5+,1+,2+,3+,4+,5+"));
        let gtf = gtf + &ex("D", "D|u", &[(1, 10), (25, 44), (59, 68)]);
        lay(&paths, "ABCD", &gtf);
        assert!(Graph::new(dir, false, false, false).unwrap().carry(&e, "D").is_none());
        let h = Graph::new(dir, true, false, false).unwrap();
        let k = *h.junc["A"].iter().next().unwrap();
        assert!(h.junc["A"] == h.junc["D"] && h.junc["A"].len() == 1 && h.show(k.0) == "('1', 9, '+')" && h.show(k.1) == "('5', 0, '+')");
        assert!(h.own["D"] == HashSet::from([(10, 24), (44, 58)]) && h.spliced == ["A", "D"]);
        assert!(h.carry_all(&k, "D") == [(10, 24), (44, 58)] && h.carry(&k, "D").is_none() && h.carry(&k, "B") == Some((10, 24)) && h.carry_all(&k, "C").is_empty());
        let (rows, _, _) = g2s(&h, Some(&truth), false).unwrap();
        let r: HashMap<&str, &Vec<String>> = rows.iter().map(|x| (x[0].as_str(), x)).collect();
        assert!(r["B"][5] == "1" && r["B"][15] == "1" && r["D"][10] == "2" && r["D"][11] == "2", "{r:?}");
        // near ends: every copy's junction is one class and is carried to both units of D
        let n = Graph::new(dir, true, true, false).unwrap();
        let k = *n.junc["A"].iter().next().unwrap();
        assert!(n.junc["A"] == n.junc["D"] && n.carry_all(&k, "D") == [(10, 24), (44, 58)] && n.carry_all(&k, "B") == [(10, 24)] && n.carry_all(&k, "C").is_empty());
        assert_eq!(junction_table(dir, &format!("{dir}/j.tsv"), false).unwrap(), 1);
        assert_eq!(fs::read_to_string(format!("{dir}/j.tsv")).unwrap(), "from\tto\tspecies_using\tA\tB\tC\tD\n('1', 9, '+')\t('5', 0, '+')\t2\tused\tsite\tabsent\tused\n");
    }
}

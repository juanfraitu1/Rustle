//! `rustle ren-trees STEP`: gene-family trees as in Ren 2026 (pangenome SD genes): build, root, prune, cut into paralog
//! groups, date, compare. The tree part of the paper's Methods ("Phylogenetic trees construction and paralog grouping",
//! "Duplication time and ancestor identification") and of its workflow (tree.smk, tree_plot.R). What comes from where:
//!   copies   Methods: the reference genes of a family searched in every assembly of a panel (minimap2 -x asm20 -c
//!            --secondary=yes -p 0.3 -N 10000 --eqx -r 500 -K 500M). Kept: hits with identity >= 0.90 over >= 0.90 of the
//!            gene ("partial gene duplications were removed"), the best gene per place. Their workflow filters with
//!            rustybam and a script; this is the same rule written directly, whole gene bodies (they use introns).
//!   build    workflow: mafft --adjustdirection --auto --reorder | trimal -gappyout -keepheader | iqtree2 -m MFP -B 1000
//!   root     tree_plot.R: outgroup = first species present of MFA SSY PAB PPY GGO PTR PPA; keep human tips, drop the outgroup.
//!            Bootstrap values move with their branch here (ape's root() leaves them on the node).
//!   prune    Methods: "tips with abnormally long branch length ... were removed". The paper gives NO cut-off; ours is
//!            terminal branch > K x the 90th percentile of the human terminal branches (K = 10) and > 15.3 per 10 kbp,
//!            printed so it can be checked by eye.
//!   cut ref  tree_plot.R split_clades: from the MRCA of the reference (CHM13) tips, split while a node is the MRCA of
//!            two or more reference tips -> one clade per reference gene. This is what their clade tables are.
//!   cut var  Methods (and Guitart 2024): largest clades whose intra-group variation is <= 1.5 x allelic variation in SDs
//!            (15.3 SNVs per 10 kbp); bootstrap > 90 and >= 100 members (Guitart: 10) are REPORTED as flags, because the
//!            paper resolves those cases by hand ("reevaluated and reassigned"). Variation = mean pairwise SNVs per 10 kbp
//!            in the alignment the tree was built from.
//!   date     Methods: duplication time = MRCA of the human duplicated loci. The paper names no estimator; this one is a
//!            strict clock: time = calibration x height(node) / height(split from the outgroup), height = median distance
//!            to the human tips below (2.5 - 97.5 percentiles given). Needs the unrooted tree with the outgroup in it.
//!   compare  two trees on their shared tips: Robinson-Foulds distance (unrooted splits), optionally well-supported only.
//!   clades   two clade tables: pair precision / recall of "same clade" (the measure of register row 2450).
//!   mono     a clade table against a tree: is each clade one branch of the tree, and how many foreign tips sit inside.
//!   units    a clade table as reporting units (row 2556): the reference genes of each group (one = single, several =
//!            paragroup in Ren's sense, none = non-reference), its copies per haplotype of the panel, Ren's copy number
//!            score (share of haplotypes with exactly one copy) and, with --counts merged_counts.tsv --gtf copies.gtf of a
//!            Rustle run on the reference, the reads of the loci on its genes.
//! Tips are matched between files by sample + contig + reciprocal overlap >= 0.5 (coordinates differ between releases).
//! Not handled: quoted Newick labels. Register row 2554. Until 2026-12-24 tools/ren_trees.py, same output bytes.

use crate::bam_tables::placed_label::faidx;
use crate::graph::tree::{postorder, write_nwk, Node};
use crate::usage::stats::{median, quantile};
use anyhow::{bail, ensure, Context, Result};
use clap::{Subcommand, ValueEnum};
use indexmap::IndexMap;
use rustle::{cigar_ops, gtf_attr, int, open_text, py_g, read_text, seq_utils::revcomp_keep_case as rc};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{BufRead, Write as _};
use std::process::{Command, Stdio};

const OUTGROUPS: [&str; 7] = ["MFA", "SSY", "PAB", "PPY", "GGO", "PTR", "PPA"]; // tree_plot.R, most distant first
const ALLELIC: f64 = 15.3e-4; // Methods: 15.3 SNVs per 10 kbp in SDs
const MM2: [&str; 14] = ["-x", "asm20", "-c", "--secondary=yes", "-p", "0.3", "-N", "10000", "--eqx", "-r", "500", "-K", "500M", "-t"]; // Methods

#[derive(Clone, Copy, PartialEq, ValueEnum)]
pub enum Mode {
    Ref,
    Var,
}

#[derive(Subcommand)]
pub enum Step {
    /// search the family's reference genes in every assembly and cut the copies out (OUT.copies.fa, OUT.copies.tsv)
    Copies {
        /// sample <tab> assembly FASTA, one per line
        #[arg(long)]
        manifest: String,
        #[arg(long = "ref")]
        reference: String,
        /// chr:start-end[,chr:start-end] of the reference genes (1-based)
        #[arg(long)]
        regions: String,
        #[arg(long)]
        out: String,
        #[arg(long, default_value = "12")]
        threads: String,
        #[arg(long, default_value_t = 0.90)]
        min_identity: f64,
        #[arg(long, default_value_t = 0.90)]
        min_cover: f64,
        /// annotation of the reference (GTF / GFF3 exon lines): keep only each copy's introns
        #[arg(long)]
        introns: Option<String>,
        /// keep one minimap2 index per assembly here and reuse it for every family
        #[arg(long)]
        index_dir: Option<String>,
    },
    /// MAFFT, trimAl and IQ-TREE 2 on the copies (OUT.msa.fa, OUT.trimal.fa, OUT.trimal.fa.treefile)
    Build {
        #[arg(long)]
        fasta: String,
        #[arg(long)]
        out: String,
        #[arg(long, default_value = "12")]
        threads: String,
    },
    /// root on the outgroup, human tips only (stdout: Newick)
    Root {
        tree: String,
        #[arg(long)]
        keep_outgroup: bool,
    },
    /// remove human tips with a very long branch (stdout: Newick; stderr: the tips)
    Prune {
        tree: String,
        #[arg(long, default_value_t = 10.0)]
        k: f64,
    },
    /// cut into groups (stdout: clade table)
    Cut {
        tree: String,
        #[arg(long)]
        mode: Mode,
        /// the alignment the tree was built from (--mode var)
        #[arg(long)]
        msa: Option<String>,
        #[arg(long, default_value = "CHM13")]
        ref_prefix: String,
        #[arg(long, default_value_t = 15.3)]
        snv: f64,
        #[arg(long, default_value_t = 1.5)]
        times: f64,
        #[arg(long, default_value_t = 100)]
        min_n: usize,
        #[arg(long, default_value_t = 90.0)]
        min_support: f64,
    },
    /// strict-clock times of the human copies, of each group and of each pair of groups
    Date {
        tree: String,
        /// SPECIES=TIME, e.g. MFA=25
        #[arg(long)]
        calib: String,
        #[arg(long)]
        clades: Option<String>,
    },
    /// Robinson-Foulds distance of two trees on their shared tips
    Compare {
        a: String,
        b: String,
        #[arg(long)]
        min_support: Option<f64>,
    },
    /// pair precision / recall of two clade tables
    Clades { ours: String, theirs: String },
    /// is each clade of a table one branch of the tree
    Mono { tree: String, clades: String },
    /// a clade table as reporting units
    Units {
        clades: String,
        /// BED of the reference genes
        #[arg(long)]
        genes: String,
        #[arg(long, default_value = "CHM13")]
        ref_prefix: String,
        #[arg(long)]
        counts: Option<String>,
        #[arg(long)]
        gtf: Option<String>,
        #[arg(long)]
        matrix: Option<String>,
    },
}

// ---------- trees ----------

struct Tree {
    n: Vec<Node>,
    root: usize,
}

fn human(name: &str) -> bool {
    ["NA", "HG", "GRCh38", "CHM13"].iter().any(|p| name.starts_with(p)) // tree_plot.R
}

fn parse(text: &str) -> Result<Tree> {
    fn child(n: &mut Vec<Node>, up: usize) -> usize {
        n.push(Node { up: Some(up), ..Default::default() });
        let c = n.len() - 1;
        n[up].ch.push(c);
        c
    }
    let (mut n, mut cur) = (vec![Node::default()], 0);
    let mut rest = text.trim().trim_end_matches(';');
    while let Some(c) = rest.chars().next() {
        let up = || n[cur].up.context("the Newick text closes more brackets than it opens");
        match c {
            '(' => cur = child(&mut n, cur),
            ',' => {
                let up = up()?;
                cur = child(&mut n, up);
            }
            ')' => cur = up()?,
            _ => {
                let k = rest.find(['(', ')', ',']).unwrap_or(rest.len());
                let (name, len) = rest[..k].trim().split_once(':').unwrap_or((rest[..k].trim(), ""));
                let num = |s: &str| s.trim().parse::<f64>().with_context(|| format!("not a number in the tree: {s:?}"));
                n[cur].len = if len.is_empty() { None } else { Some(num(len)?) };
                if n[cur].ch.is_empty() {
                    n[cur].name = name.to_string();
                } else {
                    let d = name.find(|c: char| !c.is_ascii_digit() && c != '.').unwrap_or(name.len());
                    n[cur].sup = if d > 0 { Some(num(&name[..d])?) } else { None };
                }
                rest = &rest[k..];
                continue;
            }
        }
        rest = &rest[1..];
    }
    n.iter_mut().for_each(|x| x.tip = x.ch.is_empty());
    Ok(Tree { n, root: 0 })
}

fn load(path: &str) -> Result<Tree> {
    parse(&read_text(path)?).with_context(|| path.to_string())
}

impl Tree {
    fn tips(&self, i: usize) -> Vec<usize> {
        postorder(&self.n, i).into_iter().filter(|&x| self.n[x].tip).collect()
    }
    fn names(&self) -> Vec<String> {
        self.tips(self.root).into_iter().map(|t| self.n[t].name.clone()).collect()
    }
    fn write(&self) -> String {
        write_nwk(&self.n, self.root)
    }
    fn detach(&mut self, i: usize) -> Result<()> {
        let up = self.n[i].up.context("the tree is a single tip")?;
        self.n[up].ch.retain(|&c| c != i);
        Ok(())
    }
    /// drop emptied inner nodes, merge nodes left with one child
    fn tidy(&mut self) -> Result<()> {
        for i in postorder(&self.n, self.root) {
            if self.n[i].tip || i == self.root {
                continue;
            }
            match self.n[i].ch[..] {
                [] => self.detach(i)?,
                [c] => {
                    let (len, sup, up) = (self.n[i].len, self.n[i].sup, self.n[i].up.context("a node without parent")?);
                    let x = &mut self.n[c];
                    x.len = Some(x.len.unwrap_or(0.0) + len.unwrap_or(0.0));
                    if x.sup.is_none() && !x.tip {
                        x.sup = sup;
                    }
                    x.up = Some(up);
                    self.n[up].ch.iter_mut().filter(|y| **y == i).for_each(|y| *y = c);
                }
                _ => {}
            }
        }
        while let (false, [c]) = (self.n[self.root].tip, &self.n[self.root].ch[..]) {
            self.root = *c;
            let r = &mut self.n[self.root];
            (r.up, r.len, r.sup) = (None, None, None);
        }
        Ok(())
    }
    fn drop(&mut self, gone: impl Fn(&str) -> bool) -> Result<()> {
        for t in self.tips(self.root) {
            if gone(&self.n[t].name) {
                self.detach(t)?;
            }
        }
        self.tidy()
    }
    /// new root = the node the tip x hangs on; length and support stay with their branch
    fn reroot(&mut self, x: usize) -> Result<()> {
        let (mut path, mut at) = (Vec::new(), self.n[x].up);
        while let Some(i) = at {
            path.push(i);
            at = self.n[i].up;
        }
        ensure!(!path.is_empty(), "the tree is a single tip");
        let edge: Vec<_> = path.iter().map(|&i| (self.n[i].len, self.n[i].sup)).collect();
        for w in path.windows(2) {
            self.n[w[1]].ch.retain(|&c| c != w[0]);
            self.n[w[0]].ch.push(w[1]);
        }
        for i in 1..path.len() {
            let y = &mut self.n[path[i]];
            (y.up, y.len, y.sup) = (Some(path[i - 1]), edge[i - 1].0, edge[i - 1].1);
        }
        let r = &mut self.n[path[0]];
        (r.up, r.len, r.sup) = (None, None, None);
        self.root = path[0];
        self.tidy()
    }
    fn root_on_outgroup(&mut self, keep: bool) -> Result<()> {
        let names = self.names();
        let Some(og) = OUTGROUPS.iter().find_map(|sp| names.iter().find(|t| t.contains(sp) && !human(t))) else {
            bail!("no outgroup tip (looked for {})", OUTGROUPS.join(" "));
        };
        self.drop(|nm| !human(nm) && nm != og)?;
        let at = self.tips(self.root).into_iter().find(|&t| self.n[t].name == *og).context("the outgroup tip is gone")?;
        self.reroot(at)?;
        if !keep {
            self.drop(|nm| nm == og)?;
        }
        Ok(())
    }
    /// per node the bit set of the tips below it, and the tip order
    fn masks(&self, order: &IndexMap<String, usize>) -> Vec<Bits> {
        let mut m: Vec<Bits> = vec![Bits::default(); self.n.len()];
        for i in postorder(&self.n, self.root) {
            let mut b = Bits::new(order.len());
            if self.n[i].tip {
                b.set(order[&self.n[i].name]);
            }
            self.n[i].ch.iter().for_each(|&c| b.join(&m[c]));
            m[i] = b;
        }
        m
    }
    fn order(&self) -> IndexMap<String, usize> {
        self.names().into_iter().enumerate().map(|(i, n)| (n, i)).collect()
    }
}

#[derive(Clone, Default, PartialEq, Eq, Hash)]
struct Bits(Vec<u64>);

impl Bits {
    fn new(n: usize) -> Bits {
        Bits(vec![0; n.div_ceil(64)])
    }
    fn set(&mut self, i: usize) {
        self.0[i / 64] |= 1 << (i % 64);
    }
    fn join(&mut self, o: &Bits) {
        self.0.iter_mut().zip(&o.0).for_each(|(a, b)| *a |= b);
    }
    fn holds(&self, o: &Bits) -> bool {
        self.0.iter().zip(&o.0).all(|(a, b)| a & b == *b)
    }
    fn count(&self) -> usize {
        self.0.iter().map(|x| x.count_ones() as usize).sum()
    }
}

/// (cut, the human tips on a longer branch); never a tip within allelic variation
fn long_tips(t: &Tree, k: f64) -> (f64, Vec<usize>) {
    let hum: Vec<(usize, f64)> = t.tips(t.root).into_iter().filter(|&i| human(&t.n[i].name)).filter_map(|i| t.n[i].len.map(|l| (i, l))).collect();
    if hum.is_empty() {
        return (ALLELIC, Vec::new());
    }
    let mut l: Vec<f64> = hum.iter().map(|x| x.1).collect();
    l.sort_by(f64::total_cmp);
    let cut = (k * quantile(&l, 0.9)).max(ALLELIC);
    (cut, hum.into_iter().filter(|x| x.1 > cut).map(|x| x.0).collect())
}

/// tree_plot.R split_clades, as written: a tip hanging directly on a split node gets no clade
fn cut_ref(t: &Tree, is_ref: impl Fn(&str) -> bool) -> Vec<usize> {
    let mut nref = vec![0usize; t.n.len()];
    for i in postorder(&t.n, t.root) {
        nref[i] = if t.n[i].tip { is_ref(&t.n[i].name) as usize } else { t.n[i].ch.iter().map(|&c| nref[c]).sum() };
    }
    let mut top = t.root;
    while let Some(&c) = t.n[top].ch.iter().find(|&&c| nref[c] == nref[t.root]) {
        top = c;
    }
    let (mut out, mut stack) = (Vec::new(), vec![top]);
    while let Some(i) = stack.pop() {
        let x = &t.n[i];
        if x.tip || nref[i] <= 1 || x.ch.iter().any(|&c| nref[c] == nref[i]) {
            out.push(i);
        } else {
            stack.extend(x.ch.iter().rev().filter(|&&c| !t.n[c].tip));
        }
    }
    out
}

/// aligned sequences as 0-3 for ACGT and 4 for the rest
fn read_msa(path: &str) -> Result<HashMap<String, Vec<u8>>> {
    let (mut out, mut name): (HashMap<String, Vec<u8>>, String) = Default::default();
    for l in read_text(path)?.lines() {
        if let Some(h) = l.strip_prefix('>') {
            name = h.split_whitespace().next().with_context(|| format!("{path}: a sequence without name"))?.replace(':', "_");
            out.insert(name.clone(), Vec::new());
        } else {
            let s = out.get_mut(&name).with_context(|| format!("{path}: does not start with a > line"))?;
            s.extend(l.trim().bytes().map(|c| b"ACGT".iter().position(|b| *b == c.to_ascii_uppercase()).unwrap_or(4) as u8));
        }
    }
    Ok(out)
}

/// mean pairwise SNVs per 10 kbp over the columns where both sequences have a base
fn variation(rows: &[&Vec<u8>]) -> Result<f64> {
    let mut cnt = vec![[0i64; 5]; rows[0].len()];
    for r in rows {
        ensure!(r.len() == cnt.len(), "the sequences of the alignment differ in length");
        cnt.iter_mut().zip(r.iter()).for_each(|(c, b)| c[*b as usize] += 1);
    }
    let (mut diff, mut comp) = (0i64, 0i64);
    for c in &cnt {
        let n: i64 = c[..4].iter().sum();
        comp += n * (n - 1) / 2;
        diff += (n * n - c[..4].iter().map(|x| x * x).sum::<i64>()) / 2;
    }
    Ok(if comp > 0 { diff as f64 / comp as f64 * 1e4 } else { 0.0 })
}

fn cut_var(t: &Tree, msa: &HashMap<String, Vec<u8>>, thr: f64) -> Result<Vec<(usize, f64)>> {
    let (mut out, mut stack) = (Vec::new(), vec![t.root]);
    while let Some(i) = stack.pop() {
        let v = if t.n[i].tip {
            0.0
        } else {
            let rows = t.tips(i).into_iter().map(|x| msa.get(key(&t.n[x].name)).with_context(|| format!("{} is not in the alignment", t.n[x].name)));
            variation(&rows.collect::<Result<Vec<_>>>()?)?
        };
        if v <= thr {
            out.push((i, v));
        } else {
            stack.extend(t.n[i].ch.iter().rev());
        }
    }
    Ok(out)
}

// ---------- tip names ----------

/// SAMPLE_hN_CONTIG_START-END at the start of a tip name, followed by `_` or the end:
/// ^(.+?_h\d)_(.+?)_(\d+)-(\d+)(?=_|$) -> (matched text, sample, contig, start, end)
fn tip(name: &str) -> Option<(&str, &str, &str, i64, i64)> {
    let b = name.as_bytes();
    let run = |i: usize| i + b[i..].iter().take_while(|c| c.is_ascii_digit()).count();
    for i in 1..b.len() {
        if !(b[i..].starts_with(b"_h") && b.get(i + 2).is_some_and(u8::is_ascii_digit) && b.get(i + 3) == Some(&b'_')) {
            continue;
        }
        for j in i + 5..b.len() {
            if b[j] != b'_' {
                continue;
            }
            let e = run(j + 1);
            if e == j + 1 || b.get(e) != Some(&b'-') {
                continue;
            }
            let f = run(e + 1);
            if f > e + 1 && b.get(f).is_none_or(|c| *c == b'_') {
                return Some((&name[..f], &name[..i + 3], &name[i + 4..j], name[j + 1..e].parse().ok()?, name[e + 1..f].parse().ok()?));
            }
        }
    }
    None
}

fn key(name: &str) -> &str {
    tip(name).map_or(name, |t| t.0)
}

/// tip name -> (sample, contig, start, end)
fn coords(name: &str) -> Option<(&str, &str, i64, i64)> {
    let (_, sample, c, s, e) = tip(name)?;
    let c = if ["NC_", "NW_", "NT_"].iter().any(|p| c.starts_with(p)) { c } else { c.rsplit('_').next().unwrap() };
    Some((sample, c, s, e))
}

/// names of a -> names of b: same name, else same sample + contig with reciprocal overlap >= 0.5, one to one
fn match_tips<'a>(a: impl Iterator<Item = &'a String>, b: impl Iterator<Item = &'a String>) -> IndexMap<&'a str, &'a str> {
    let (a, b): (Vec<&str>, Vec<&str>) = (a.map(|x| x.as_str()).collect(), b.map(|x| x.as_str()).collect());
    let kb: HashMap<&str, &str> = b.iter().map(|x| (key(x), *x)).collect();
    let mut pairs: IndexMap<&str, &str> = a.iter().filter_map(|x| Some((*x, *kb.get(key(x))?))).collect();
    let mut used: HashSet<&str> = pairs.values().copied().collect();
    let mut by: HashMap<(&str, &str), Vec<(&str, i64, i64)>> = HashMap::new();
    for y in b.iter().filter(|y| !used.contains(*y)) {
        if let Some((s, c, lo, hi)) = coords(y) {
            by.entry((s, c)).or_default().push((*y, lo, hi));
        }
    }
    let mut cand = Vec::new();
    for x in a.iter().filter(|x| !pairs.contains_key(*x)) {
        let Some((s, c, lo, hi)) = coords(x) else { continue };
        for &(y, l2, h2) in by.get(&(s, c)).into_iter().flatten() {
            let ov = hi.min(h2) - lo.max(l2);
            if ov > 0 && 2 * ov >= hi - lo && 2 * ov >= h2 - l2 {
                cand.push((ov, *x, y));
            }
        }
    }
    cand.sort_unstable_by(|x, y| y.cmp(x));
    used.clear();
    for (_, x, y) in cand {
        if !pairs.contains_key(x) && !used.contains(y) {
            pairs.insert(x, y);
            used.insert(y);
        }
    }
    pairs
}

/// (shared tips, splits of a, splits of b, shared splits)
fn compare(mut a: Tree, mut b: Tree, min_support: Option<f64>) -> Result<(usize, usize, usize, usize)> {
    let (na, nb) = (a.names(), b.names());
    let pairs = match_tips(na.iter(), nb.iter());
    let back: HashMap<&str, &str> = pairs.iter().map(|(k, v)| (*v, *k)).collect();
    a.drop(|nm| !pairs.contains_key(nm))?;
    b.drop(|nm| !back.contains_key(nm))?;
    for t in b.tips(b.root) {
        b.n[t].name = back[b.n[t].name.as_str()].to_string();
    }
    let order = a.order();
    let mut full = Bits::new(order.len());
    (0..order.len()).for_each(|i| full.set(i));
    let splits = |t: &Tree| -> HashSet<Bits> {
        let m = t.masks(&order);
        let weak = |i: usize| matches!((min_support, t.n[i].sup), (Some(m), Some(s)) if s < m);
        postorder(&t.n, t.root)
            .into_iter()
            .filter(|&i| !t.n[i].tip && i != t.root && !weak(i))
            .map(|i| if m[i].0[0] & 1 == 1 { m[i].clone() } else { Bits(m[i].0.iter().zip(&full.0).map(|(x, f)| x ^ f).collect()) })
            .filter(|s| (2..order.len().saturating_sub(1)).contains(&s.count()))
            .collect()
    };
    let (sa, sb) = (splits(&a), splits(&b));
    Ok((pairs.len(), sa.len(), sb.len(), sa.intersection(&sb).count()))
}

// ---------- clade tables ----------

type Clades = IndexMap<String, String>; // tip -> clade

/// clade table: clade <tab> tip ...
fn read_clades(path: &str) -> Result<Clades> {
    let mut out = Clades::new();
    for l in read_text(path)?.lines().filter(|l| !l.starts_with('#')) {
        let mut f = l.split('\t');
        if let (Some(c), Some(t)) = (f.next(), f.next()) {
            out.insert(t.to_string(), c.to_string());
        }
    }
    Ok(out)
}

/// (matched tips, pairs TP, FP, FN)
fn clade_pairs(ours: &Clades, theirs: &Clades) -> (usize, u64, u64, u64) {
    let m = match_tips(ours.keys(), theirs.keys());
    let c: Vec<(&str, &str)> = m.iter().map(|(x, y)| (ours[*x].as_str(), theirs[*y].as_str())).collect();
    let mut n = [0u64; 4];
    for (i, x) in c.iter().enumerate() {
        for y in &c[i + 1..] {
            n[(x.0 == y.0) as usize * 2 + (x.1 == y.1) as usize] += 1;
        }
    }
    (m.len(), n[3], n[2], n[1])
}

/// clade -> the tips of the tree it names, in the order the clades are first seen
fn clade_bits(clades: &Clades, order: &IndexMap<String, usize>) -> IndexMap<String, Bits> {
    let pairs = match_tips(clades.keys(), order.keys());
    let mut out: IndexMap<String, Bits> = IndexMap::new();
    for (t, c) in clades {
        if let Some(y) = pairs.get(t.as_str()) {
            out.entry(c.clone()).or_insert_with(|| Bits::new(order.len())).set(order[*y]);
        }
    }
    out
}

/// per clade: its tips in the tree, the foreign tips under the smallest branch that holds them all
fn mono(t: &Tree, clades: &Clades) -> Vec<(String, usize, usize)> {
    let order = t.order();
    let m = t.masks(&order);
    let mut want = clade_bits(clades, &order);
    want.sort_keys();
    let nodes = postorder(&t.n, t.root);
    want.into_iter()
        .map(|(c, w)| {
            let best = nodes.iter().filter(|&&i| m[i].holds(&w)).map(|&i| m[i].count()).min().unwrap_or(0);
            (c, w.count(), best - w.count())
        })
        .collect()
}

type Gene = (String, i64, i64, String); // contig, start, end, name

fn read_bed(path: &str) -> Result<Vec<Gene>> {
    let mut out = Vec::new();
    for l in read_text(path)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() >= 4 && !f[1].is_empty() && f[1].bytes().all(|b| b.is_ascii_digit()) {
            out.push((f[0].to_string(), int(f[1])?, int(f[2])?, f[3].to_string()));
        }
    }
    Ok(out)
}

/// Rustle GTF -> gene_id -> (contig, start, end)
fn gtf_loci(path: &str) -> Result<HashMap<String, (String, i64, i64)>> {
    let mut span: HashMap<String, (String, i64, i64)> = HashMap::new();
    for l in read_text(path)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "transcript" {
            let g = gtf_attr(f[8], "gene_id").with_context(|| format!("{path}: a transcript without gene_id: {l}"))?;
            let (s, e) = (int(f[3])?, int(f[4])?);
            let x = span.entry(g.to_string()).or_insert_with(|| (String::new(), s, e));
            *x = (f[0].to_string(), x.1.min(s), x.2.max(e));
        }
    }
    Ok(span)
}

/// The unit table (its lines without the header) and the matrix unit x haplotype. A gene belongs to the unit whose reference
/// tip covers >= 0.5 of it; a locus to the genes it shares >= 0.5 of the shorter of the two with.
fn units(clades: &Clades, genes: &[Gene], ref_prefix: &str, counts: Option<(&str, HashMap<String, (String, i64, i64)>)>) -> Result<(String, String)> {
    let mut per: BTreeMap<&str, HashMap<&str, i64>> = BTreeMap::new();
    let mut place: Vec<(&str, i64, i64, &str)> = Vec::new();
    for (t, cl) in clades.iter().filter(|(t, _)| human(t)) {
        let Some((sample, c, s, e)) = coords(t) else { continue };
        *per.entry(cl).or_default().entry(sample).or_default() += 1;
        if sample.starts_with(ref_prefix) {
            place.push((c, s, e, cl));
        }
    }
    let panel: BTreeSet<&str> = per.values().flat_map(|c| c.keys().copied()).collect();
    let mut gene_unit: IndexMap<&str, &str> = IndexMap::new();
    for (ch, a, b, name) in genes {
        let best = place.iter().filter(|p| p.0 == ch).map(|&(_, s, e, cl)| (b.min(&e) - a.max(&s), cl)).max();
        if let Some((_, cl)) = best.filter(|x| 2 * x.0 >= b - a) {
            gene_unit.insert(name, cl);
        }
    }
    let mut of: HashMap<&str, Vec<&str>> = HashMap::new();
    gene_unit.iter().for_each(|(g, u)| of.entry(u).or_default().push(g));
    let mut reads: HashMap<&str, [i64; 2]> = HashMap::new(); // inside the unit, of features that span units
    if let Some((path, loci)) = counts {
        for l in read_text(path)?.lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() > 4, "{path}: fewer than five columns: {l}");
            let mut hit: BTreeSet<&str> = BTreeSet::new();
            for (c, a, b) in f[4].split(',').filter_map(|x| loci.get(x)) {
                let on = genes.iter().filter(|(ch, s, e, _)| ch == c && 2 * (b.min(e) - a.max(s)) >= (b - a).min(e - s));
                hit.extend(on.filter_map(|g| gene_unit.get(g.3.as_str())));
            }
            for u in &hit {
                reads.entry(u).or_default()[(hit.len() > 1) as usize] += int(f[2])?;
            }
        }
    }
    let mut order: Vec<&str> = per.keys().copied().collect();
    order.sort_by_key(|c| -per[c].values().sum::<i64>());
    let mut rows = String::new();
    let mut matrix = format!("unit\t{}\n", panel.iter().copied().collect::<Vec<_>>().join("\t"));
    for cl in order {
        let n: Vec<i64> = panel.iter().map(|h| per[cl].get(h).copied().unwrap_or(0)).collect();
        let mut g = of.remove(cl).unwrap_or_default();
        g.sort_unstable();
        let kind = ["non-reference", "single", "paragroup"][g.len().min(2)];
        let (sum, len, one) = (n.iter().sum::<i64>(), n.len(), n.iter().filter(|x| **x == 1).count());
        let [inside, across] = reads.get(cl).copied().unwrap_or_default();
        writeln!(
            rows,
            "{cl}\t{kind}\t{}\t{sum}\t{}\t{len}\t{}\t{}\t{:.3}\t{:.3}\t{inside}\t{across}",
            if g.is_empty() { ".".to_string() } else { g.join(",") },
            n.iter().filter(|x| **x > 0).count(),
            n.iter().min().unwrap(),
            n.iter().max().unwrap(),
            sum as f64 / len as f64,
            one as f64 / len as f64
        )?;
        writeln!(matrix, "{cl}\t{}", n.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("\t"))?;
    }
    Ok((rows, matrix))
}

// ---------- the copies of a family in a panel of assemblies ----------

#[derive(Clone, PartialEq, PartialOrd, Debug)]
struct Copy {
    contig: String,
    start: i64,
    end: i64,
    strand: String,
    query: String,
    identity: f64,
    qs: i64,
    qe: i64,
    cigar: String,
}

/// PAF (query = reference gene, target = an assembly; --eqx cigar): the hits with identity >= min_id over >= min_cover of the
/// gene, best first, none overlapping a better one by half; in order of place.
fn pick_copies(paf: &str, min_id: f64, min_cover: f64) -> Result<Vec<Copy>> {
    let mut hits: Vec<(i64, Copy)> = Vec::new();
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() >= 12, "a PAF line of {} columns: {l}", f.len());
        let cg = f[12..].iter().find_map(|x| x.strip_prefix("cg:Z:")).unwrap_or("");
        let of = |op: u8| cigar_ops(cg, b"=X").iter().filter(|x| x.1 == op).map(|x| x.0).sum::<i64>();
        let (eq, x) = (of(b'='), of(b'X'));
        let identity = eq as f64 / (eq + x) as f64;
        if eq > 0 && identity >= min_id && (int(f[3])? - int(f[2])?) as f64 >= min_cover * int(f[1])? as f64 {
            let s = |i: usize| f[i].to_string();
            hits.push((eq, Copy { contig: s(5), start: int(f[7])?, end: int(f[8])?, strand: s(4), query: s(0), identity, qs: int(f[2])?, qe: int(f[3])?, cigar: cg.to_string() }));
        }
    }
    hits.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let mut out: Vec<Copy> = Vec::new();
    for (_, h) in hits {
        if out.iter().all(|o| h.contig != o.contig || 2 * (h.end.min(o.end) - h.start.max(o.start)) < (h.end - h.start).min(o.end - o.start)) {
            out.push(h);
        }
    }
    out.sort_by(|a, b| a.partial_cmp(b).unwrap());
    Ok(out)
}

type Iv = (i64, i64);

/// region -> the offsets in it no exon of any transcript covers (GTF / GFF3, may be .gz)
fn read_introns(annot: &str, regions: &[&str]) -> Result<HashMap<String, Vec<Iv>>> {
    let mut reg = Vec::new();
    for r in regions {
        let (c, a, b) = r.rsplit_once(':').and_then(|(c, x)| x.split_once('-').map(|(a, b)| (c, a, b))).with_context(|| format!("not chr:start-end: {r}"))?;
        reg.push((*r, c, int(a)?, int(b)?, Vec::<Iv>::new()));
    }
    for l in open_text(annot)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.splitn(6, '\t').collect();
        if f.len() > 4 && f[2] == "exon" {
            for (_, _, a, b, ex) in reg.iter_mut().filter(|r| r.1 == f[0]) {
                let (s, e) = (int(f[3])?, int(f[4])?);
                if s <= *b && e >= *a {
                    ex.push((s.max(*a) - *a, e.min(*b) - *a + 1));
                }
            }
        }
    }
    Ok(reg
        .into_iter()
        .map(|(r, _, a, b, mut ex)| {
            ex.sort_unstable();
            ex.push((b - a + 1, b - a + 1));
            let (mut out, mut at) = (Vec::new(), 0);
            for (x, y) in ex {
                if x > at {
                    out.push((at, x));
                }
                at = at.max(y);
            }
            (r.to_string(), out)
        })
        .collect())
}

/// query intervals -> target intervals through an --eqx CIGAR (None where nothing of the interval is aligned)
fn carry(spans: &[Iv], plus: bool, qs: i64, qe: i64, ts: i64, cigar: &str) -> Vec<Option<Iv>> {
    let mut got: Vec<Option<Iv>> = vec![None; spans.len()];
    for (q, t, n) in rustle::cigar_blocks(cigar, qs, qe, ts, plus) {
        for (&(a, b), g) in spans.iter().zip(&mut got) {
            let (lo, hi) = (a.max(q), b.min(q + n));
            if lo < hi {
                let (x, y) = if plus { (t + lo - q, t + hi - q) } else { (t + q + n - hi, t + q + n - lo) };
                *g = Some(g.map_or((x, y), |g| (x.min(g.0), y.max(g.1))));
            }
        }
    }
    got
}

/// a program's stdout; its stderr is shown when it fails
fn run_tool(tool: &str, args: &[&str]) -> Result<String> {
    let o = Command::new(tool).args(args).output().with_context(|| format!("run {tool}"))?;
    ensure!(o.status.success(), "{tool} {} failed ({}):\n{}", args.join(" "), o.status, String::from_utf8_lossy(&o.stderr));
    Ok(String::from_utf8(o.stdout)?)
}

fn need_tools(tools: &[&str], note: &str) -> Result<()> {
    let path = std::env::var_os("PATH").unwrap_or_default();
    for t in tools {
        ensure!(std::env::split_paths(&path).any(|d| d.join(t).is_file()), "{t} not on PATH{note}");
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn copies(manifest: &str, reference: &str, regions: &[&str], out: &str, threads: &str, min_id: f64, min_cover: f64, introns: Option<&str>, index_dir: Option<&str>) -> Result<()> {
    // every line is looked at before the first search
    let text = read_text(manifest)?;
    let mut panel: Vec<Vec<&str>> = Vec::new();
    for l in text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() >= 2 && std::path::Path::new(f[1]).exists(), "{manifest}: not `sample<TAB>FASTA` of a file that exists: {l}");
        panel.push(f);
    }
    let intr = introns.map(|a| read_introns(a, regions)).transpose()?;
    let queries = format!("{out}.queries.fa");
    let at: Vec<String> = regions.iter().map(|r| r.to_string()).collect();
    let text: String = at.iter().zip(rustle::bam_file::fasta_regions(reference, &at)?).map(|(r, s)| format!(">{r}\n{}\n", String::from_utf8_lossy(&s))).collect();
    std::fs::write(&queries, text).with_context(|| format!("write {queries}"))?;
    let (mut fa, mut tsv) = (rustle::create(&format!("{out}.copies.fa"))?, rustle::create(&format!("{out}.copies.tsv"))?);
    writeln!(tsv, "sample\tcontig\tstart\tend\tstrand\tbest_query\tidentity")?;
    for f in panel {
        let mut target = f[1].to_string();
        if let Some(d) = index_dir {
            target = format!("{}/{}.asm20.mmi", d.trim_end_matches('/'), f[0]);
            if !std::path::Path::new(&target).exists() {
                std::fs::create_dir_all(d)?; // written beside, then renamed: other runs may share it
                let tmp = format!("{target}.{}", std::process::id());
                run_tool("minimap2", &["-x", "asm20", "-t", threads, "-d", &tmp, f[1]])?;
                std::fs::rename(&tmp, &target)?;
            }
        }
        let (mut found, mut cuts) = (Vec::new(), Vec::new());
        for h in pick_copies(&run_tool("minimap2", &[&MM2[..], &[threads, &target, &queries]].concat())?, min_id, min_cover)? {
            let plus = h.strand == "+";
            let mut at = vec![(h.start, h.end)];
            if let Some(i) = &intr {
                let spans = i.get(&h.query).with_context(|| format!("{} is not one of the regions", h.query))?;
                at = carry(spans, plus, h.qs, h.qe, h.start, &h.cigar).into_iter().flatten().collect();
                at.sort_unstable();
                if !plus {
                    at.reverse();
                }
                if at.is_empty() {
                    continue;
                }
            }
            cuts.extend(at.iter().map(|(a, b)| format!("{}:{}-{b}", h.contig, a + 1)));
            found.push((h, at.len()));
        }
        let mut seqs = faidx(f[1], &cuts, &format!("{out}.regions"))?.into_iter();
        for (h, n) in found {
            let turn = |s: Vec<u8>| if h.strand == "+" { s } else { rc(&s) };
            let seq = String::from_utf8(seqs.by_ref().take(n).flat_map(turn).collect())?;
            writeln!(fa, ">{}_{}_{}-{}\n{seq}", f[0], h.contig, h.start, h.end)?;
            writeln!(tsv, "{}\t{}\t{}\t{}\t{}\t{}\t{:.5}", f[0], h.contig, h.start, h.end, h.strand, h.query, h.identity)?;
        }
    }
    fa.flush()?;
    Ok(tsv.flush()?)
}

fn build(fasta: &str, out: &str, threads: &str) -> Result<()> {
    need_tools(&["mafft", "trimal", "iqtree2"], " (row 2450's pixi environment has all three)")?;
    let o = Command::new("mafft").args(["--adjustdirection", "--thread", threads, "--auto", "--reorder", fasta]).stderr(Stdio::inherit()).output().context("run mafft")?;
    ensure!(o.status.success(), "mafft failed ({})", o.status);
    // mafft renames the sequences it reverses; keep the tip names
    let msa: String = String::from_utf8(o.stdout)?.split_inclusive('\n').flat_map(|l| l.strip_prefix(">_R_").map_or(["", l], |x| [">", x])).collect();
    let (m, t) = (format!("{out}.msa.fa"), format!("{out}.trimal.fa"));
    std::fs::write(&m, msa).with_context(|| format!("write {m}"))?;
    for (tool, args) in [
        ("trimal", vec!["-in", &m, "-out", &t, "-gappyout", "-keepheader"]),
        ("iqtree2", vec!["-T", "AUTO", "-s", &t, "-m", "MFP", "-B", "1000", "--threads-max", threads]),
    ] {
        let s = Command::new(tool).args(args).status().with_context(|| format!("run {tool}"))?;
        ensure!(s.success(), "{tool} failed ({s})");
    }
    println!("{t}.treefile");
    Ok(())
}

// ---------- times ----------

/// (label, human tips, median, 2.5 %, 97.5 %) in the unit of mya; the tree is re-rooted on the outgroup species sp
fn date(t: &mut Tree, sp: &str, mya: f64, clades: Option<&Clades>) -> Result<Vec<(String, usize, [f64; 3])>> {
    let og = t.tips(t.root).into_iter().find(|&i| t.n[i].name.split('_').next() == Some(sp)).with_context(|| format!("no {sp} tip in the tree"))?;
    t.reroot(og)?;
    let order = t.order();
    let m = t.masks(&order);
    let mut h: Vec<Vec<f64>> = vec![Vec::new(); t.n.len()]; // node -> distances to the human tips below it
    for i in postorder(&t.n, t.root) {
        h[i] = if t.n[i].tip { vec![0.0; human(&t.n[i].name) as usize] } else { t.n[i].ch.iter().flat_map(|&c| h[c].iter().map(move |d| (d, c))).map(|(d, c)| d + t.n[c].len.unwrap_or(0.0)).collect() };
    }
    ensure!(!h[t.root].is_empty(), "no human tip in the tree");
    let base = median(&h[t.root]); // the root is the split from the outgroup
    let mut all = Bits::new(order.len());
    order.iter().filter(|(n, _)| human(n)).for_each(|(_, i)| all.set(*i));
    let mut groups: IndexMap<String, Bits> = IndexMap::from([("all human copies".to_string(), all)]);
    if let Some(c) = clades {
        let per = clade_bits(c, &order);
        let mut names: Vec<&String> = per.keys().collect();
        names.sort_unstable();
        groups.extend(per.iter().map(|(k, v)| (k.clone(), v.clone())));
        for (i, x) in names.iter().enumerate() {
            for y in &names[i + 1..] {
                let mut b = per[*x].clone();
                b.join(&per[*y]);
                groups.insert(format!("{x} | {y}"), b);
            }
        }
    }
    let mut rows = Vec::new();
    for (lab, w) in groups {
        let mut i = t.root; // the MRCA
        while let Some(&c) = t.n[i].ch.iter().find(|&&c| m[c].holds(&w)) {
            i = c;
        }
        let mut d = h[i].clone();
        ensure!(!d.is_empty(), "group {lab} has no human tip");
        d.sort_by(f64::total_cmp);
        rows.push((lab, w.count(), [0.5, 0.025, 0.975].map(|q| mya * quantile(&d, q) / base)));
    }
    Ok(rows)
}

pub fn run(step: Step) -> Result<()> {
    let mut o = String::new();
    match step {
        Step::Build { fasta, out, threads } => build(&fasta, &out, &threads)?,
        Step::Copies { manifest, reference, regions, out, threads, min_identity, min_cover, introns, index_dir } => {
            need_tools(&["minimap2"], "")?;
            copies(&manifest, &reference, &regions.split(',').collect::<Vec<_>>(), &out, &threads, min_identity, min_cover, introns.as_deref(), index_dir.as_deref())?;
            writeln!(o, "{out}.copies.fa")?;
        }
        Step::Root { tree, keep_outgroup } => {
            let mut t = load(&tree)?;
            t.root_on_outgroup(keep_outgroup)?;
            writeln!(o, "{}", t.write())?;
        }
        Step::Prune { tree, k } => {
            let mut t = load(&tree)?;
            let (cut, gone) = long_tips(&t, k);
            for &i in &gone {
                eprintln!("removed\t{}\t{}\tcut {}", t.n[i].name, py_g(t.n[i].len.unwrap(), 6), py_g(cut, 6));
            }
            let names: HashSet<String> = gone.iter().map(|&i| t.n[i].name.clone()).collect();
            t.drop(|nm| names.contains(nm))?;
            writeln!(o, "{}", t.write())?;
        }
        Step::Cut { tree, mode, msa, ref_prefix, snv, times, min_n, min_support } => {
            let t = load(&tree)?;
            let groups: Vec<(usize, Option<f64>)> = match mode {
                Mode::Ref => cut_ref(&t, |nm| nm.starts_with(&ref_prefix)).into_iter().map(|i| (i, None)).collect(),
                Mode::Var => {
                    let msa = msa.context("cut --mode var needs --msa (the alignment the tree was built from)")?;
                    cut_var(&t, &read_msa(&msa)?, snv * times)?.into_iter().map(|(i, v)| (i, Some(v))).collect()
                }
            };
            o += "#clade\ttip\tcontig\tstart\tend\tmembers\tsupport\tsnv_per_10kbp\tflags\n";
            for (k, (i, v)) in groups.into_iter().enumerate() {
                let (ts, sup) = (t.tips(i), t.n[i].sup);
                let mut flags = Vec::new();
                if sup.is_some_and(|s| s <= min_support) {
                    flags.push(format!("support<={}", py_g(min_support, 6)));
                }
                if mode == Mode::Var && ts.len() < min_n {
                    flags.push(format!("members<{min_n}"));
                }
                let tail = format!("{}\t{}\t{}\t{}", ts.len(), sup.map_or(String::new(), |s| py_g(s, 6)), v.map_or(String::new(), |v| format!("{v:.2}")), flags.join(","));
                for x in ts {
                    let nm = &t.n[x].name;
                    let at = coords(nm).map_or("\t\t".to_string(), |(_, c, s, e)| format!("{c}\t{s}\t{e}"));
                    writeln!(o, "clade{}\t{nm}\t{at}\t{tail}", k + 1)?;
                }
            }
        }
        Step::Date { tree, calib, clades } => {
            let (sp, mya) = calib.split_once('=').context("--calib is SPECIES=TIME")?;
            let clades = clades.map(|c| read_clades(&c)).transpose()?;
            o += "#group\thuman_tips\ttime\tlow\thigh\n";
            for (lab, n, [med, lo, hi]) in date(&mut load(&tree)?, sp, mya.trim().parse().context("--calib is SPECIES=TIME")?, clades.as_ref())? {
                writeln!(o, "{lab}\t{n}\t{med:.3}\t{lo:.3}\t{hi:.3}")?;
            }
        }
        Step::Compare { a, b, min_support } => {
            let (n, sa, sb, sh) = compare(load(&a)?, load(&b)?, min_support)?;
            let rf = sa + sb - 2 * sh;
            writeln!(o, "shared tips {n}\tsplits A {sa}\tsplits B {sb}\tshared {sh}\tRobinson-Foulds {rf}\tnormalised {:.4}", rf as f64 / (sa + sb).max(1) as f64)?;
        }
        Step::Clades { ours, theirs } => {
            let (n, tp, fp, fnn) = clade_pairs(&read_clades(&ours)?, &read_clades(&theirs)?);
            let r = |d: u64| tp as f64 / d.max(1) as f64;
            writeln!(o, "matched tips {n}\tpairs TP {tp} FP {fp} FN {fnn}\tprecision {:.4}\trecall {:.4}", r(tp + fp), r(tp + fnn))?;
        }
        Step::Mono { tree, clades } => {
            o += "#clade\ttips_in_tree\tforeign_tips_inside\n";
            for (c, n, extra) in mono(&load(&tree)?, &read_clades(&clades)?) {
                writeln!(o, "{c}\t{n}\t{extra}")?;
            }
        }
        Step::Units { clades, genes, ref_prefix, counts, gtf, matrix } => {
            let loci = gtf.map(|g| gtf_loci(&g)).transpose()?;
            let (rows, m) = units(&read_clades(&clades)?, &read_bed(&genes)?, &ref_prefix, counts.as_deref().zip(loci))?;
            o += "#unit\tkind\tgenes\tcopies\thaplotypes_with_copy\thaplotypes\tmin\tmax\tmean\tshare_one_copy\treads\treads_across_units\n";
            o += &rows;
            if let Some(p) = matrix {
                std::fs::write(&p, m).with_context(|| format!("write {p}"))?;
            }
        }
    }
    print!("{o}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const NW: &str = "(MFA_h1_c_1-9:0.2,((CHM13_h1_chr1_100-200:0.01,HG1_h1_x_100-200:0.01)95:0.05,((CHM13_h1_chr1_500-600:0.01,HG1_h1_x_500-600:0.012)80:0.02,HG2_h1_y_500-600:0.9)99:0.03)100:0.1,PTR_h1_c_1-9:0.15);";

    fn rooted(s: &str) -> Tree {
        let mut t = parse(s).unwrap();
        t.root_on_outgroup(false).unwrap();
        t
    }
    fn table(rows: &[(&str, &str)]) -> Clades {
        rows.iter().map(|(t, c)| (t.to_string(), c.to_string())).collect()
    }

    #[test]
    fn a_panel_with_a_missing_assembly_stops_the_run() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        std::fs::write(p("a.fa"), ">c\nACGT\n").unwrap();
        std::fs::write(p("panel"), format!("A\t{}\n\nB\t{}\n", p("a.fa"), p("typo.fa"))).unwrap();
        let e = copies(&p("panel"), &p("a.fa"), &["c:1-4"], &p("out"), "1", 0.9, 0.9, None, None).unwrap_err();
        assert!(e.to_string().contains("typo.fa"), "{e}");
    }

    #[test]
    fn root_cut_prune_and_variation() {
        let t = rooted(NW);
        let mut sp: Vec<String> = t.names().iter().map(|n| n.split('_').next().unwrap().to_string()).collect();
        sp.sort();
        assert_eq!(sp, ["CHM13", "CHM13", "HG1", "HG1", "HG2"]);
        assert_eq!(parse(&t.write()).unwrap().write(), t.write());
        let mut sup: Vec<f64> = t.n[t.root].ch.iter().map(|&c| t.n[c].sup.unwrap()).collect();
        sup.sort_by(f64::total_cmp);
        assert_eq!(sup, [95.0, 99.0]); // support stayed with its branch
        let mut sizes: Vec<usize> = cut_ref(&t, |n| n.starts_with("CHM13")).iter().map(|&c| t.tips(c).len()).collect();
        sizes.sort();
        assert_eq!(sizes, [2, 3]);
        assert_eq!(long_tips(&t, 1.0).1.iter().map(|&i| t.n[i].name.as_str()).collect::<Vec<_>>(), ["HG2_h1_y_500-600"]);
        let mut msa: HashMap<String, Vec<u8>> = t.names().iter().map(|n| (key(n).to_string(), vec![0; 100])).collect();
        msa.insert("HG2_h1_y_500-600".into(), vec![1; 100]);
        assert_eq!(variation(&[&msa["HG1_h1_x_100-200"], &msa["HG2_h1_y_500-600"]]).unwrap(), 1e4);
        assert_eq!(variation(&[&vec![4, 4], &vec![0, 4]]).unwrap(), 0.0); // no column with two bases
        let mut sizes: Vec<usize> = cut_var(&t, &msa, 22.95).unwrap().iter().map(|x| t.tips(x.0).len()).collect();
        sizes.sort();
        assert_eq!(sizes, [1, 2, 2]);
        assert!(parse("(a,b))").is_err() && parse("(a:x,b)").is_err());
    }

    #[test]
    fn trees_and_clade_tables_compared() {
        // same tree, coordinates shifted in one copy: tips still pair up and the trees agree
        assert_eq!(compare(rooted(NW), rooted(&NW.replace("HG1_h1_x_500-600", "HG1_h1_x_510-600")), None).unwrap(), (5, 2, 2, 2));
        let swapped = NW.replace("HG1_h1_x_100-200", "@").replace("HG2_h1_y_500-600", "HG1_h1_x_100-200").replace('@', "HG2_h1_y_500-600");
        assert!(compare(rooted(NW), rooted(&swapped), None).unwrap().3 < 2);
        assert_eq!(compare(rooted(NW), rooted(NW), Some(90.0)).unwrap().1, 1); // the split with support 80 is left out
        let t = rooted(NW);
        let ours: Clades = cut_ref(&t, |n| n.starts_with("CHM13")).iter().enumerate().flat_map(|(i, &c)| t.tips(c).into_iter().map(move |x| (x, i))).map(|(x, i)| (t.n[x].name.clone(), format!("c{i}"))).collect();
        assert_eq!(clade_pairs(&ours, &ours), (5, 4, 0, 0));
        assert!(mono(&t, &ours).iter().all(|r| r.2 == 0));
        assert_eq!(mono(&t, &table(&[("CHM13_h1_chr1_100-200", "a"), ("HG2_h1_y_500-600", "a")]))[0].2, 3);
        let mut c = ours.clone();
        c.insert("HG3_h1_z_1-9".into(), "c9".into());
        let g = |c: &str, s, e, n: &str| (c.to_string(), s, e, n.to_string());
        let (rows, matrix) = units(&c, &[g("chr1", 100, 200, "A"), g("chr1", 500, 600, "B"), g("chr2", 1, 9, "C")], "CHM13", None).unwrap();
        let mut kinds: Vec<Vec<&str>> = rows.lines().map(|l| l.split('\t').collect::<Vec<_>>()).map(|f| vec![f[1], f[2], f[3], f[9]]).collect();
        kinds.sort();
        assert_eq!(kinds, [["non-reference", ".", "1", "0.250"], ["single", "A", "2", "0.500"], ["single", "B", "3", "0.750"]]);
        assert!(matrix.starts_with("unit\tCHM13_h1\tHG1_h1\tHG2_h1\tHG3_h1\n") && matrix.ends_with("c9\t0\t0\t0\t1\n"));
    }

    #[test]
    fn tip_names() {
        assert_eq!(tip("NA1_h2_h1_a_5-9_x"), Some(("NA1_h2_h1_a_5-9", "NA1_h2", "h1_a", 5, 9)));
        assert_eq!(coords("HG1_h1_HG1#1#c_ctg7_10-20"), Some(("HG1_h1", "ctg7", 10, 20)));
        assert_eq!(coords("GGO_h1_NC_073.2_10-20"), Some(("GGO_h1", "NC_073.2", 10, 20)));
        assert_eq!(tip("HG1_h1_c_10-20x"), None);
        assert_eq!(key("no_coordinates"), "no_coordinates");
    }

    #[test]
    fn copies_picked_and_introns_carried() {
        let paf = "g\t100\t0\t100\t+\tc\t999\t10\t110\t97\t100\t60\tcg:Z:97=3X\ng\t100\t0\t100\t-\tc\t999\t20\t120\t91\t100\t0\tcg:Z:91=9X\n\
                   g\t100\t0\t50\t+\tc\t999\t500\t550\t50\t50\t0\tcg:Z:50=\ng\t100\t0\t100\t+\tc\t999\t700\t800\t80\t100\t0\tcg:Z:80=20X\n";
        let got = pick_copies(paf, 0.9, 0.9).unwrap(); // overlapping worse hit, half copy, low identity: out
        assert_eq!(got.iter().map(|h| (h.start, h.strand.as_str())).collect::<Vec<_>>(), [(10, "+")]);
        assert_eq!(carry(&[(2, 6), (8, 10), (50, 60)], true, 0, 12, 100, "4=2D3=1I4="), [Some((102, 108)), Some((109, 111)), None]);
        assert_eq!(carry(&[(0, 4)], false, 0, 12, 100, "4=2D8="), [Some((110, 114))]); // minus strand: the query runs backwards
    }

    #[test]
    fn times_scale_to_the_outgroup() {
        let d = date(&mut parse(NW).unwrap(), "MFA", 25.0, None).unwrap();
        assert!(d[0].0 == "all human copies" && d[0].1 == 5 && 0.0 < d[0].2[0] && d[0].2[0] < 25.0);
        assert!(date(&mut parse(NW).unwrap(), "GGO", 25.0, None).is_err());
    }
}

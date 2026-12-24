//! `rustle graph`: the variation graphs of gene families, from building to reading.
//!   stage      one graph per family of a `families` run (minimap2 -> seqwish -> `vg rna`) and its tables (stages `graphcmp`, `graph`)
//!   g2g | g2s | junctions   the tables of one graph folder: what one copy's junctions are on the others
//!   aggregate  every stage's result written on the family graphs
//!   tree       a neighbour-joining tree from the graphs of `xlift famgraphs`
//!   panel      a panel of haplotype assemblies as one graph per family, and its alleles
//! Here: what these share (outside tools, GFA, substitution sites).
use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use flate2::read::MultiGzDecoder;
use indexmap::{IndexMap, IndexSet};
use rustc_hash::FxBuildHasher;
pub use rustle::seq_utils::{complement, revcomp_keep_case as revcomp};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Lines, Read, Write};
use std::rc::Rc;
use std::process::{Command, Stdio};

mod aggregate;
pub mod build;
pub mod compare;
mod panel;
mod stage;
pub mod tree;

#[derive(Parser)]
#[command(name = "rustle graph", about = "Family variation graphs: build, compare, aggregate, trees, haplotype panels")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// One graph per family of PREFIX.fam.copies.tsv with the transcripts as paths, and its tables (minimap2, seqwish, vg on PATH)
    Stage(stage::Args),
    /// Per ordered pair of spliced copies of a graph folder: junctions and chains carried from one to the other
    G2g(compare::G2gArgs),
    /// Per copy of a graph folder: junctions and chains carried from its nearest spliced copy and from the majority
    G2s(compare::G2sArgs),
    /// used / site / absent per copy of a graph folder for every junction, by position
    Junctions(compare::JunctionsArgs),
    /// Every stage's result of a run joined on its family graphs: paths, reads, family.gfa, sites, aggregate.tsv
    Aggregate { prefix: String, graph_dir: String },
    /// Genome-wide neighbour-joining tree from per-family cross-genome graphs
    Tree(tree::Args),
    /// A panel of haplotype assemblies as one graph per gene family
    Panel {
        #[command(subcommand)]
        cmd: panel::Cmd,
    },
}

pub fn main(argv: Vec<String>) -> Result<()> {
    match Cli::parse_from(argv).cmd {
        Cmd::Stage(a) => stage::run(a),
        Cmd::G2g(a) => compare::run_g2g(a),
        Cmd::G2s(a) => compare::run_g2s(a),
        Cmd::Junctions(a) => compare::run_junctions(a),
        Cmd::Aggregate { prefix, graph_dir } => aggregate::aggregate(&prefix, &graph_dir),
        Cmd::Tree(a) => tree::run(a),
        Cmd::Panel { cmd } => panel::run(cmd),
    }
}

// ---------- outside tools and families side by side ----------

/// Stops unless every tool is on PATH.
pub fn need(tools: &[&str]) -> Result<()> {
    let path = std::env::var_os("PATH").unwrap_or_default();
    let miss: Vec<&str> = tools.iter().copied().filter(|t| !std::env::split_paths(&path).any(|d| d.join(t).is_file())).collect();
    if !miss.is_empty() {
        bail!("needs on PATH: {} (pixi environment `graph`)", miss.join(", "));
    }
    Ok(())
}

/// One call of a tool: standard output to file `out`, else returned; `inp` on standard input. RUSTLE_GRAPH_TIMEOUT=S (unset or 0
/// = none): a call longer than S seconds is stopped, an error like any failure (stage `graph` keeps such a family linear).
pub fn sh(cmd: &[&str], out: Option<&str>, inp: Option<&str>) -> Result<String> {
    let limit = rustle::env_opt::<f64>("RUSTLE_GRAPH_TIMEOUT").filter(|s| *s > 0.0);
    let deadline = limit.map(|s| std::time::Instant::now() + std::time::Duration::from_secs_f64(s));
    let mut child = Command::new(cmd[0])
        .args(&cmd[1..])
        .stdin(if inp.is_some() { Stdio::piped() } else { Stdio::null() })
        .stdout(match out {
            Some(p) => std::fs::File::create(p).with_context(|| format!("create {p}"))?.into(),
            None => Stdio::piped(),
        })
        .stderr(Stdio::piped())
        .spawn()
        .with_context(|| format!("run {}", cmd[0]))?;
    let (stdin, stdout, stderr) = (child.stdin.take(), child.stdout.take(), child.stderr.take());
    std::thread::scope(|s| {
        if let (Some(mut w), Some(t)) = (stdin, inp) {
            s.spawn(move || w.write_all(t.as_bytes())); // a tool that stops early closes the pipe: its exit status says why
        }
        // the two pipes close when the tool ends (or is stopped): `closed` is the clock of the time limit
        let (tx, closed) = std::sync::mpsc::channel();
        let tx2 = tx.clone();
        let text = s.spawn(move || {
            let mut b = Vec::new();
            let r = stdout.map_or(Ok(0), |mut o| o.read_to_end(&mut b));
            let _ = tx.send(());
            r.map(|_| b)
        });
        let err = s.spawn(move || {
            let mut b = Vec::new();
            let _ = stderr.map(|mut e| e.read_to_end(&mut b));
            let _ = tx2.send(());
            String::from_utf8_lossy(&b).into_owned()
        });
        for _ in 0..2 {
            let late = match deadline {
                Some(d) => closed.recv_timeout(d.saturating_duration_since(std::time::Instant::now())).is_err(),
                None => closed.recv().is_err(),
            };
            if late {
                let _ = (child.kill(), child.wait());
                bail!("{} timed out after {} s", cmd[0], std::env::var("RUSTLE_GRAPH_TIMEOUT").unwrap_or_default());
            }
        }
        let status = child.wait()?;
        let err = err.join().expect("reader of standard error");
        if !status.success() {
            bail!("{} failed: {}", cmd[0], tail(&err, 400));
        }
        Ok(String::from_utf8(text.join().expect("reader of standard output")?)?)
    })
}

/// The last `n` characters.
fn tail(s: &str, n: usize) -> &str {
    s.char_indices().rev().nth(n - 1).map_or(s, |(i, _)| &s[i..])
}

fn cpus() -> usize {
    std::thread::available_parallelism().map_or(1, |n| n.get())
}

/// Families side by side: RUSTLE_GRAPH_JOBS (unset = a quarter of the CPUs).
fn jobs() -> usize {
    rustle::env_opt::<usize>("RUSTLE_GRAPH_JOBS").filter(|n| *n > 0).unwrap_or(cpus() / 4).max(1)
}

/// `f` on every item, `jobs` at a time, started in the order given; the results, or the first error, in that order.
pub fn each<T: Sync, R: Send>(items: &[T], jobs: usize, f: impl Fn(&T) -> Result<R> + Sync) -> Result<Vec<R>> {
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
    let (next, got) = (AtomicUsize::new(0), std::sync::Mutex::new(Vec::with_capacity(items.len())));
    std::thread::scope(|s| {
        for _ in 0..jobs.clamp(1, items.len().max(1)) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Relaxed);
                let Some(x) = items.get(i) else { break };
                let r = f(x);
                if r.is_err() {
                    next.store(items.len(), Relaxed);
                }
                got.lock().unwrap().push((i, r));
            });
        }
    });
    let mut got = got.into_inner().unwrap();
    got.sort_by_key(|x| x.0);
    got.into_iter().map(|x| x.1).collect()
}

// ---------- tables ----------

/// A line of a table, its columns by the names of the header line.
pub struct Row {
    head: Rc<Vec<String>>,
    line: String,
}

/// The rows, read one by one: the read tables of a large sample hold tens of millions.
pub struct Rows {
    head: Rc<Vec<String>>,
    lines: Lines<Box<dyn BufRead>>,
}

fn next_line(lines: &mut Lines<Box<dyn BufRead>>) -> Option<std::io::Result<String>> {
    lines.find(|l| !l.as_ref().is_ok_and(|l| l.is_empty() || l.starts_with('#')))
}

impl Iterator for Rows {
    type Item = Result<Row>;
    fn next(&mut self) -> Option<Result<Row>> {
        let line = next_line(&mut self.lines)?;
        Some(line.map(|line| Row { head: self.head.clone(), line }).map_err(Into::into))
    }
}

/// None: no such file.
pub fn read_table(path: &str) -> Result<Option<Rows>> {
    if !std::path::Path::new(path).exists() {
        return Ok(None);
    }
    let raw = std::fs::File::open(path).with_context(|| format!("open {path}"))?;
    let raw: Box<dyn BufRead> = if path.ends_with(".gz") { Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(raw)))) } else { Box::new(BufReader::new(raw)) };
    let mut lines = raw.lines();
    let head = next_line(&mut lines).transpose().with_context(|| format!("read {path}"))?.unwrap_or_default();
    Ok(Some(Rows { head: Rc::new(head.split('\t').map(String::from).collect()), lines }))
}

/// The column `k`; empty when the table or the line lacks it.
pub fn get<'a>(r: &'a Row, k: &str) -> &'a str {
    r.head.iter().rposition(|h| h == k).and_then(|i| r.line.split('\t').nth(i)).unwrap_or("")
}

// ---------- GFA ----------

/// An oriented node of a walk.
pub type Step<'a> = (&'a str, char);
type Map<K, V> = IndexMap<K, V, FxBuildHasher>;

/// The nodes and the P lines of a GFA text, both in file order.
pub struct Gfa<'a> {
    pub seq: Map<&'a str, &'a str>,
    pub paths: IndexMap<&'a str, Vec<Step<'a>>>,
}

pub fn gfa(text: &str) -> Result<Gfa<'_>> {
    let mut g = Gfa { seq: Map::default(), paths: IndexMap::new() };
    for l in text.lines() {
        let mut f = l.split('\t');
        let kind = f.next();
        if kind != Some("S") && kind != Some("P") {
            continue;
        }
        let (Some(name), Some(x)) = (f.next(), f.next()) else { bail!("a GFA line with fewer than three columns: {}", tail(l, 80)) };
        if kind == Some("S") {
            g.seq.insert(name, x);
        } else {
            g.paths.insert(name, x.split(',').filter_map(step).collect());
        }
    }
    if let Some((n, _)) = g.paths.values().flatten().find(|x| !g.seq.contains_key(x.0)) {
        bail!("a GFA path names node {n}, which has no S line");
    }
    Ok(g)
}

/// `12+` -> (12, '+')
fn step(x: &str) -> Option<Step<'_>> {
    let (i, o) = x.char_indices().last()?;
    Some((&x[..i], o))
}

fn flip(x: Step) -> Step {
    (x.0, if x.1 == '+' { '-' } else { '+' })
}

impl<'a> Gfa<'a> {
    /// The bases an oriented node adds to a walk.
    pub fn base(&self, x: Step) -> Vec<u8> {
        let s = self.seq[x.0].as_bytes();
        if x.1 == '+' { s.to_vec() } else { revcomp(s) }
    }
    pub fn spell(&self, w: &[Step]) -> Vec<u8> {
        w.iter().flat_map(|x| self.base(*x)).collect()
    }
    /// The node of every base of a walk.
    pub fn node_at(&self, w: &[Step<'a>]) -> Vec<&'a str> {
        w.iter().flat_map(|x| std::iter::repeat_n(x.0, self.seq[x.0].len())).collect()
    }
}

// ---------- substitution sites ----------

/// (a, x, b) of a walk, each turned to one orientation of its flank pair so that both strands give the same site
fn triples<'a>(walk: &'a [Step<'a>]) -> impl Iterator<Item = (Step<'a>, Step<'a>, Step<'a>)> + 'a {
    walk.windows(3).map(|w| {
        let r = (flip(w[2]), flip(w[1]), flip(w[0]));
        if (w[0], w[2]) <= (r.0, r.2) { (w[0], w[1], w[2]) } else { r }
    })
}

type Bubble<'a> = IndexMap<&'a str, IndexSet<Step<'a>>>; // path -> its allele nodes

/// Substitution bubbles {(left flank, right flank): alleles per path}: single nodes of one length between the same two flanks.
/// None on a node that one path visits twice: there the graph has folded a repeat and a bubble mixes its units.
pub fn site_colors<'a>(seq: &Map<&'a str, &'a str>, paths: impl Iterator<Item = (&'a str, &'a [Step<'a>])>) -> IndexMap<(Step<'a>, Step<'a>), Bubble<'a>> {
    let mut col: IndexMap<(Step, Step), Bubble> = IndexMap::new();
    let mut twice: HashSet<&str> = HashSet::new();
    for (n, w) in paths {
        let mut seen = HashSet::new();
        twice.extend(w.iter().map(|x| x.0).filter(|x| !seen.insert(*x)));
        for (a, x, b) in triples(w) {
            col.entry((a, b)).or_default().entry(n).or_default().insert(x);
        }
    }
    col.retain(|(a, b), pb| {
        let mut alleles = pb.values().flatten().map(|x| x.0);
        let n = seq[alleles.clone().next().unwrap()].len();
        alleles.clone().all(|x| seq[x].len() == n) && !twice.contains(a.0) && !twice.contains(b.0) && !alleles.any(|x| twice.contains(x))
    });
    col
}

#[derive(Clone, Copy, PartialEq)]
pub enum SiteKind {
    Psv,
    Allele,
    Mixed,
}

impl SiteKind {
    pub fn name(self) -> &'static str {
        ["PSV", "ALLELE", "MIXED"][self as usize]
    }
}

pub enum Place<'a> {
    /// The flanks of a bubble.
    Flanks(Step<'a>, Step<'a>),
    /// A copy, the base's offset on it and the node there.
    Base(&'a str, usize, &'a str),
}

pub struct Site<'a> {
    pub kind: SiteKind,
    pub at: Place<'a>,
    pub alleles: usize,
}

/// The sites of a family graph whose copies (`refs`) carry haplotype paths HAP1#COPY / HAP2#COPY, also written to `out`.
/// PSV: a bubble where copies take different alleles. ALLELE: a base where a copy's haplotype path is on another node than
/// the copy (same coordinates by construction, so read base by base: folded repeats and bubbles beside a PSV are kept).
/// MIXED: an ALLELE base whose node is a PSV allele, or whose haplotype node another copy carries.
pub fn sites<'a>(g: &'a Gfa<'a>, refs: &HashSet<&str>, out: &str) -> Result<Vec<Site<'a>>> {
    let copies = || g.paths.iter().filter(|(k, _)| refs.contains(*k)).map(|(k, w)| (*k, w.as_slice()));
    let mut rows = Vec::new();
    let mut psv_nodes: HashSet<&str> = HashSet::new();
    for ((a, b), pb) in site_colors(&g.seq, copies()) {
        let al: HashSet<Step> = pb.values().filter(|c| c.len() == 1).map(|c| c[0]).collect();
        if al.len() > 1 {
            psv_nodes.extend(al.iter().map(|x| x.0));
            rows.push(Site { kind: SiteKind::Psv, at: Place::Flanks(a, b), alleles: al.len() });
        }
    }
    let mut on: HashMap<&str, HashSet<&str>> = HashMap::new();
    for (path, w) in copies() {
        for x in w {
            on.entry(x.0).or_default().insert(path);
        }
    }
    let mut seen: HashSet<(&str, usize)> = HashSet::new(); // the two haplotypes differing at one base are one site
    for (path, w) in copies() {
        for h in ["HAP1", "HAP2"] {
            let Some(hp) = g.paths.get(format!("{h}#{path}").as_str()) else { continue };
            let (o, rs, ho, hs) = (g.node_at(w), g.spell(w), g.node_at(hp), g.spell(hp));
            for i in 0..o.len().min(ho.len()) {
                // a node of several bases differs only at its changed base
                if o[i] == ho[i] || rs[i] == hs[i] || !seen.insert((path, i)) {
                    continue;
                }
                let mixed = psv_nodes.contains(o[i]) || on.get(ho[i]).is_some_and(|s| s.iter().any(|q| *q != path));
                rows.push(Site { kind: if mixed { SiteKind::Mixed } else { SiteKind::Allele }, at: Place::Base(path, i, o[i]), alleles: 1 });
            }
        }
    }
    let mut s = String::new();
    for r in &rows {
        s += &match r.at {
            Place::Flanks(a, b) => format!("{}{}\t{}{}\t{}\t{}\t.\n", a.0, a.1, b.0, b.1, r.kind.name(), r.alleles),
            Place::Base(copy, i, node) => format!("{node}+\t{i}+\t{}\t{}\t{copy}\n", r.kind.name(), r.alleles),
        };
    }
    std::fs::write(out, s).with_context(|| format!("write {out}"))?;
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_table_is_read_by_its_column_names() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("t.tsv").display().to_string();
        std::fs::write(&p, "#note\nread\tlocus\n\nq1\tL1\nq2\n").unwrap();
        let rows: Vec<Row> = read_table(&p).unwrap().unwrap().map(|r| r.unwrap()).collect();
        assert_eq!(rows.iter().map(|r| (get(r, "read"), get(r, "locus"), get(r, "x"))).collect::<Vec<_>>(), [("q1", "L1", ""), ("q2", "", "")]);
        assert!(read_table("/no/such.tsv").unwrap().is_none());
    }

    #[test]
    fn a_tool_call_returns_its_output_its_error_or_a_timeout() {
        assert_eq!(sh(&["cat"], None, Some("a\nb\n")).unwrap(), "a\nb\n");
        let big = "x".repeat(1 << 20); // more than a pipe holds, both ways
        assert_eq!(sh(&["cat"], None, Some(&big)).unwrap(), big);
        assert_eq!(sh(&["sh", "-c", "echo no >&2; exit 3"], None, None).unwrap_err().to_string(), "sh failed: no\n");
        assert!(sh(&["no_such_tool_xyz"], None, None).is_err());
        assert_eq!((tail("abcdé", 2), tail("ab", 5)), ("dé", "ab"));
    }

    #[test]
    fn each_keeps_the_order_and_returns_the_first_error() {
        assert_eq!(each(&[3, 1, 2], 2, |x| Ok(x * 10)).unwrap(), [30, 10, 20]);
        assert!(each(&[] as &[i32], 4, |x| Ok(*x)).unwrap().is_empty());
        assert_eq!(each(&[1, 2, 3], 1, |x| if *x > 1 { bail!("at {x}") } else { Ok(*x) }).unwrap_err().to_string(), "at 2");
    }

    /// c1 G / c2 C / c3 without the base; a second site T / G; c4 walks the graph backwards.
    #[test]
    fn bubbles_are_substitutions_read_on_either_strand() {
        let text = |three: &str, more: &str| format!("S\t1\tAC\nS\t2\tG\nS\t3\t{three}\nS\t4\tTA\nS\t5\tT\nS\t6\tG\nS\t7\tCC\nP\tc1\t1+,2+,4+,5+,7+\t*\nP\tc2\t1+,3+,4+,6+,7+\t*\nP\tc3\t1+,4+,5+,7+\t*\nP\tc4\t7-,6-,4-,3-,1-\t*\n{more}");
        let sites_of = |t: &str| -> Vec<(String, String)> {
            let g = gfa(t).unwrap();
            let c = site_colors(&g.seq, g.paths.iter().map(|(k, w)| (*k, w.as_slice())));
            let mut v: Vec<_> = c.iter().map(|((a, b), pb)| (format!("{}{}..{}{}", a.0, a.1, b.0, b.1), pb.iter().map(|(p, x)| format!("{p}={}{}", x[0].0, x[0].1)).collect::<Vec<_>>().join(" "))).collect();
            v.sort();
            v
        };
        let s = sites_of(&text("C", ""));
        assert_eq!(s.iter().map(|x| x.0.as_str()).filter(|x| ["1+..4+", "4+..7+"].contains(x)).count(), 2, "{s:?}");
        assert_eq!(s.iter().find(|x| x.0 == "1+..4+").unwrap().1, "c1=2+ c2=3+ c4=3+"); // the deletion is no allele; the reverse walk is read
        assert_eq!(s.iter().find(|x| x.0 == "4+..7+").unwrap().1, "c1=5+ c2=6+ c3=5+ c4=6+");
        assert!(!sites_of(&text("CC", "")).iter().any(|x| x.0 == "1+..4+")); // unequal alleles
        // c5 walks the second bubble twice: node 4 flanks both sites, neither is read
        assert!(!sites_of(&text("C", "P\tc5\t4+,5+,7+,4+,6+,7+\t*\n")).iter().any(|x| ["1+..4+", "4+..7+"].contains(&x.0.as_str())));
        assert!(gfa("P\ta\t9+\t*\n").is_err());
    }

    /// Two copies one base apart (PSV); a's first haplotype differs elsewhere (ALLELE), b's takes a's base (MIXED).
    #[test]
    fn haplotype_bases_are_alleles_or_mixed() {
        let t = "S\t1\tACGT\nS\t2\tA\nS\t3\tC\nS\t4\tGG\nS\t5\tT\nS\t6\tG\nS\t7\tCC\nP\ta\t1+,2+,4+,5+,7+\t*\nP\tb\t1+,3+,4+,5+,7+\t*\nP\tHAP1#a\t1+,2+,4+,6+,7+\t*\nP\tHAP2#a\t1+,2+,4+,6+,7+\t*\nP\tHAP1#b\t1+,2+,4+,5+,7+\t*\n";
        let d = tempfile::tempdir().unwrap();
        let out = format!("{}/s.tsv", d.path().display());
        let g = gfa(t).unwrap();
        assert_eq!(sites(&g, &HashSet::from(["a", "b"]), &out).unwrap().len(), 3);
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "1+\t4+\tPSV\t2\t.\n5+\t7+\tALLELE\t1\ta\n3+\t4+\tMIXED\t1\tb\n");
    }
}

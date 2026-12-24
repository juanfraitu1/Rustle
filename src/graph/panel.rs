//! `graph panel build | sites`: a panel of haplotype assemblies as ONE variation graph per gene family (registers 2583, 2585, 2593).
//! Input: the copies of one family cut from each haplotype (e.g. the `get_sequence` FASTAs of Ren 2026's workflow, or stage
//! `trees` copies) and the reference's own copies, named `ANYTHING_CONTIG:START-END`. Identical sequences are kept once, every
//! distinct sequence is aligned to the reference copies only (minimap2 asm20, primary chains; the reference copies pairwise), and
//! seqwish joins the aligned bases. `build` writes
//!   OUT.fa          distinct sequences (reference copies under their own names, the others P1, P2, ...)
//!   OUT.panel.tsv   name, n_sequences, reference copy of the best alignment, its contig / start / end, the input names, strand
//!   OUT.gfa         the graph, one path per distinct sequence
//!   OUT.stats.tsv   input v graph sizes and the exactness check (every path spells its sequence)
//! `sites` reads the graph back as the panel's alleles per reference copy, in genome coordinates (1-based, forward strand),
//! counting only sequences whose best alignment is that copy:
//!   OUT.sites.vcf   substitutions: AC = panel sequences with the base, AN = AC of every base there + those on the copy's own base
//!   OUT.cover.bed   per stretch of a reference copy, the panel sequences on the copy's own node (0 = none crosses it)
//! Sequences are aligned to the reference copies only, and seqwish joins identical aligned bases only, so `build` also ties equal
//! differences to each other (the same substituted base or inserted sequence at the same reference position, read from the =/X
//! CIGARs): one allele is one node whichever haplotypes carry it.
//! shortcut: an insertion that differs between haplotypes by even one base stays one node per sequence (column
//! bases_off_reference is its upper bound); align those segments to each other if that share matters.
use super::compare::cigar;
use super::{complement, flip, need, revcomp, sh, step, Step};
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rustc_hash::{FxHashMap, FxHashSet};
use rustle::{int, open_text, put_file};
use std::io::{BufRead, Write};

#[derive(clap::Subcommand)]
pub enum Cmd {
    /// OUT.gfa, OUT.fa, OUT.panel.tsv, OUT.stats.tsv from the family's copies per haplotype (minimap2, seqwish on PATH)
    Build {
        out: String,
        /// The reference's own copies, named ANYTHING_CONTIG:START-END
        #[arg(long = "ref")]
        reference: String,
        #[arg(required = true)]
        haplotypes: Vec<String>,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// OUT.sites.vcf and OUT.cover.bed from OUT.gfa and OUT.panel.tsv
    Sites { out: String },
}

pub fn run(cmd: Cmd) -> Result<()> {
    match cmd {
        Cmd::Build { out, reference, haplotypes, threads } => build(&out, &reference, &haplotypes, threads),
        Cmd::Sites { out } => sites(&out),
    }
}

/// `f` on every record of a FASTA: its first word and its sequence in capitals.
fn each_record(p: &str, mut f: impl FnMut(&str, String) -> Result<()>) -> Result<()> {
    let (mut n, mut s) = (String::new(), String::new());
    for l in open_text(p)?.lines() {
        let l = l?;
        if let Some(h) = l.strip_prefix('>') {
            if !n.is_empty() {
                f(&n, std::mem::take(&mut s))?;
            }
            s.clear();
            n = h.split_whitespace().next().with_context(|| format!("{p}: a record without a name"))?.into();
        } else {
            s += l.trim();
            s.make_ascii_uppercase();
        }
    }
    if !n.is_empty() { f(&n, s)? }
    Ok(())
}

/// ANYTHING_CONTIG:START-END -> (contig, start, end)
fn span(n: &str) -> Option<(&str, &str, &str)> {
    let (c, r) = n.rsplit_once(':')?;
    let (a, b) = r.split_once('-')?;
    let digits = |x: &str| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit());
    let c = &c[c.rfind(['_', ':']).map_or(0, |i| i + 1)..];
    (!c.is_empty() && digits(a) && digits(b)).then_some((c, a, b))
}

// ---------- one allele, one node ----------

type Pos = (u32, i64); // reference copy (index in name order), position on it

/// Aligned positions of all reference copies under one key: (copy, position) -> (that of the copy it is aligned to, opposite strand)
#[derive(Default)]
struct Columns(FxHashMap<Pos, (Pos, bool)>);

impl Columns {
    fn read(paf: &str, id: &FxHashMap<&str, u32>) -> Result<Columns> {
        let mut m = Columns::default();
        for l in paf.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            let (Some(q), Some(t)) = (id.get(f[0]), id.get(f[5])) else { continue };
            let (mut q0, mut tp, minus) = (if f[4] == "+" { int(f[2])? } else { int(f[3])? - 1 }, int(f[7])?, f[4] == "-");
            let dir = if minus { -1 } else { 1 };
            for (n, op) in cigar(&f)? {
                if b"=XM".contains(&op) {
                    for i in 0..n {
                        m.0.entry((*q, q0 + dir * i)).or_insert(((*t, tp + i), minus));
                    }
                }
                q0 += if b"=XMI".contains(&op) { dir * n } else { 0 };
                tp += if b"=XMDN".contains(&op) { n } else { 0 };
            }
        }
        Ok(m)
    }
    /// Two copies can map to each other: the smallest key of the chain is the name.
    fn canon(&self, k: Pos) -> (Pos, bool) {
        let (mut seen, mut at, mut fl) = (vec![(k, false)], k, false);
        while let Some((next, f)) = self.0.get(&at) {
            (at, fl) = (*next, fl ^ f);
            if seen.iter().any(|x| x.0 == at) {
                break;
            }
            seen.push((at, fl));
        }
        *seen.iter().min_by_key(|x| x.0).unwrap()
    }
}

/// PAF records (exact matches) joining each carrier of a difference from the reference to its first carrier, for the alignments
/// `paf` of the sequences `q` (name -> sequence). A substituted base is keyed by its aligned position across all reference copies,
/// and every reference base is a first carrier: a base that equals another copy's reference base joins that copy's node, and the
/// same allele in two copies is one node.
fn ties(paf: &str, q: &IndexMap<String, String>, refs: &[(&str, &str)], col: &Columns, out: &mut impl Write) -> Result<()> {
    type Carrier<'a> = (&'a str, usize, i64, bool); // name, length, position, opposite strand
    let id: FxHashMap<&str, u32> = refs.iter().enumerate().map(|(i, r)| (r.0, i as u32)).collect();
    let mut base: FxHashMap<(Pos, u8), Carrier> = FxHashMap::default();
    let mut insert: FxHashMap<(Pos, Vec<u8>), Carrier> = FxHashMap::default();
    for (i, (n, s)) in refs.iter().enumerate() {
        for (p, b) in s.bytes().enumerate() {
            let (k, fl) = col.canon((i as u32, p as i64));
            base.entry((k, if fl { complement(b) } else { b })).or_insert((n, s.len(), p as i64, fl));
        }
    }
    let mut join = |first: Carrier, me: Carrier, m: i64| -> Result<()> {
        if first.0 != me.0 {
            let st = if me.3 == first.3 { '+' } else { '-' };
            writeln!(out, "{}\t{}\t{}\t{}\t{st}\t{}\t{}\t{}\t{}\t{m}\t{m}\t60\tcg:Z:{m}=", me.0, me.1, me.2, me.2 + m, first.0, first.1, first.2, first.2 + m)?;
        }
        Ok(())
    };
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (name, s) = q.get_key_value(f[0]).with_context(|| format!("{} is not a sequence of the panel", f[0]))?;
        let (qs, qe, minus, t, mut tp, mut o) = (int(f[2])?, int(f[3])?, f[4] == "-", id[f[5]], int(f[7])?, 0);
        for (n, op) in cigar(&f)? {
            if op == b'X' || op == b'I' {
                let a = if minus { qe - o - n } else { qs + o }; // forward start of the segment on the query
                let seg = &s.as_bytes()[a as usize..(a + n) as usize];
                let seg = if minus { revcomp(seg) } else { seg.to_vec() };
                if op == b'I' {
                    let me = (name.as_str(), s.len(), a, minus);
                    let first = *insert.entry(((t, tp), seg)).or_insert(me);
                    join(first, me, n)?;
                } else {
                    for (i, b) in (0..n).zip(seg) {
                        let (k, fl) = col.canon((t, tp + i));
                        let me = (name.as_str(), s.len(), if minus { a + n - 1 - i } else { a + i }, minus ^ fl);
                        let first = *base.entry((k, if fl { complement(b) } else { b })).or_insert(me);
                        join(first, me, 1)?;
                    }
                }
            }
            o += if op != b'D' { n } else { 0 };
            tp += if op != b'I' { n } else { 0 };
        }
    }
    Ok(())
}

/// The reference copies pairwise. Primary chains of asm20; then spliced alignments, for a copy without introns (retrocopy) against
/// its parent gene: asm20 joins only the long exons, a spliced alignment joins the short ones too. One is kept when it skips an
/// intron (N >= 20), the query has no long insertion and aligns whole (a partial or reversed hit between two full genes folds a
/// copy onto itself: false sites), on the strand asm20 found; N is written as D for seqwish.
fn reference_paf(refs: &[(&str, &str)], target: &str, threads: &str) -> Result<String> {
    let map = |preset: &str, t: usize, q: String| {
        std::fs::write(target, format!(">{}\n{}\n", refs[t].0, refs[t].1))?;
        sh(&["minimap2", "-c", "-x", preset, "--secondary=no", "-t", threads, target, "-"], None, Some(&q))
    };
    let fasta = |keep: &dyn Fn(usize) -> bool| (0..refs.len()).filter(|i| keep(*i)).map(|i| format!(">{}\n{}\n", refs[i].0, refs[i].1)).collect::<String>();
    let mut paf = String::new();
    for i in 0..refs.len().saturating_sub(1) {
        paf += &map("asm20", i, fasta(&|j| j > i))?;
    }
    let mut strand: FxHashMap<(String, String), String> = FxHashMap::default(); // of the first (longest) alignment of each pair, both ways round
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        for (a, b) in [(f[0], f[5]), (f[5], f[0])] {
            strand.entry((a.into(), b.into())).or_insert(f[4].into());
        }
    }
    for i in 0..if refs.len() > 1 { refs.len() } else { 0 } {
        for l in map("splice", i, fasta(&|j| j != i))?.lines() {
            let mut f: Vec<&str> = l.split('\t').collect();
            let ops = cigar(&f)?;
            let long = |o: u8| ops.iter().any(|x| x.1 == o && x.0 >= 20);
            let whole = (int(f[3])? - int(f[2])?) as f64 >= 0.9 * int(f[1])? as f64;
            if long(b'N') && !long(b'I') && whole && strand.get(&(f[0].into(), f[5].into())).is_none_or(|s| s == f[4]) {
                let cg = format!("cg:Z:{}", ops.iter().map(|(n, o)| format!("{n}{}", if *o == b'N' { 'D' } else { *o as char })).collect::<String>());
                let k = f.iter().position(|x| x.starts_with("cg:Z:")).unwrap();
                f[k] = &cg;
                paf += &f.join("\t");
                paf.push('\n');
            }
        }
    }
    let _ = std::fs::remove_file(target);
    Ok(paf)
}

fn build(out: &str, reference: &str, haps: &[String], threads: usize) -> Result<()> {
    need(&["minimap2", "seqwish"]).context("graph panel build")?;
    let threads = threads.to_string();
    let p = |x: &str| format!("{out}{x}");
    let mut r: IndexMap<String, String> = IndexMap::new();
    each_record(reference, |n, s| { r.insert(n.into(), s); Ok(()) })?;
    if r.is_empty() {
        bail!("{reference}: no reference copies");
    }
    // every distinct sequence once, in the order first seen
    let mut seen: FxHashMap<[u8; 16], String> = r.iter().map(|(n, s)| (rustle::md5(s.as_bytes()), n.clone())).collect();
    let (mut q, mut names): (IndexMap<String, String>, FxHashMap<String, Vec<String>>) = Default::default();
    let (mut n_in, mut b_in, mut b_dist) = (0, 0, 0);
    for h in haps {
        each_record(h, |n, s| {
            if s.is_empty() {
                return Ok(());
            }
            n_in += 1;
            b_in += s.len();
            let next = seen.len() as i64 - r.len() as i64 + 1;
            let name = seen.entry(rustle::md5(s.as_bytes())).or_insert_with(|| {
                b_dist += s.len();
                let k = format!("P{next}");
                q.insert(k.clone(), s);
                k
            });
            names.entry(name.clone()).or_default().push(n.into());
            Ok(())
        })?;
    }
    r.sort_keys();
    let refs: Vec<(&str, &str)> = r.iter().map(|(n, s)| (n.as_str(), s.as_str())).collect();
    let id: FxHashMap<&str, u32> = refs.iter().enumerate().map(|(i, x)| (x.0, i as u32)).collect();
    let mut paf = reference_paf(&refs, &p(".t.fa"), &threads)?;
    let fasta = |m: &IndexMap<String, String>, path: &str| -> Result<()> {
        let mut w = rustle::create(path)?;
        m.iter().try_for_each(|(n, s)| write!(w, ">{n}\n{s}\n"))?;
        Ok(w.flush()?)
    };
    fasta(&r, &p(".ref.fa"))?;
    fasta(&q, &p(".q.fa"))?;
    let mut qpaf = sh(&["minimap2", "-c", "--eqx", "-x", "asm20", "--secondary=no", "-t", &threads, &p(".ref.fa"), &p(".q.fa")], None, None)?;
    let mut best: FxHashMap<String, (i64, u32, bool)> = FxHashMap::default(); // sequence -> matches, reference copy, opposite strand
    for l in qpaf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let m = int(f[9])?;
        if best.get(f[0]).is_none_or(|b| m > b.0) {
            best.insert(f[0].into(), (m, id[f[5]], f[4] == "-"));
        }
    }
    // every sequence is stored on the strand of its reference copy
    let turned = |n: &str| best.get(n).is_some_and(|b| b.2);
    if best.values().any(|b| b.2) {
        for (n, s) in q.iter_mut().filter(|(n, _)| turned(n)) {
            *s = String::from_utf8(revcomp(s.as_bytes())).with_context(|| format!("sequence {n}"))?;
        }
        fasta(&q, &p(".q.fa"))?;
        let mut t = String::with_capacity(qpaf.len());
        for l in qpaf.lines() {
            let mut f: Vec<&str> = l.split('\t').collect();
            let (a, b);
            if turned(f[0]) {
                let n = int(f[1])?;
                (a, b) = ((n - int(f[3])?).to_string(), (n - int(f[2])?).to_string());
                (f[2], f[3], f[4]) = (&a, &b, if f[4] == "-" { "+" } else { "-" });
            }
            t += &f.join("\t");
            t.push('\n');
        }
        qpaf = t;
    }
    let col = Columns::read(&paf, &id)?;
    paf += &qpaf;
    let mut w = rustle::create(&p(".paf"))?;
    w.write_all(paf.as_bytes())?;
    drop(paf);
    ties(&qpaf, &q, &refs, &col, &mut w)?;
    w.flush()?;
    drop((w, col, qpaf));
    let mut w = rustle::create(&p(".fa"))?;
    for x in [".ref.fa", ".q.fa"] {
        std::io::copy(&mut std::fs::File::open(p(x))?, &mut w)?;
        std::fs::remove_file(p(x))?;
    }
    w.flush()?;
    let tmp = p(".seqwish_tmp");
    std::fs::create_dir_all(&tmp)?;
    // one transitive-closure batch for the whole input: with seqwish's default (1 Mb) joins are lost between batches and one allele ends on several nodes
    let rb: usize = r.values().map(|s| s.len()).sum();
    let batch = std::env::var("PANEL_GRAPH_BATCH").ok().filter(|b| !b.is_empty()).unwrap_or((b_dist + rb + 1).to_string());
    sh(&["seqwish", "-t", &threads, "-B", &batch, "-b", &tmp, "-s", &p(".fa"), "-p", &p(".paf"), "-g", &p(".gfa")], Some(&p(".seqwish.log")), None)?;
    std::fs::remove_dir(&tmp).with_context(|| format!("remove {tmp}"))?;

    // rows: the reference copies by name, the aligned sequences, the others, each by number
    let mut order: Vec<&String> = q.keys().collect();
    order.sort_by_key(|n| (!best.contains_key(*n), n[1..].parse::<i64>().unwrap_or(0)));
    let mut t = String::from("name\tn_sequences\tref_copy\tcontig\tstart\tend\tsequences\tstrand\n"); // strand -: stored as the reverse complement of the input
    for n in r.keys().chain(order) {
        let own = r.contains_key(n);
        let copy = if own { n.as_str() } else { best.get(n).map_or(".", |b| refs[b.1 as usize].0) };
        let (c, a, b) = span(copy).unwrap_or((".", ".", "."));
        let inputs = names.get(n).map_or(&[][..], |v| v);
        let list = if inputs.is_empty() { ".".to_string() } else { inputs.join(",") };
        t += &format!("{n}\t{}\t{copy}\t{c}\t{a}\t{b}\t{list}\t{}\n", inputs.len() + own as usize, if turned(n) { '-' } else { '+' });
    }
    std::fs::write(p(".panel.tsv"), t)?;

    // the graph against its input: every path spells its sequence
    let (mut len, mut on_ref, mut exact): (FxHashMap<String, Vec<u8>>, FxHashSet<String>, usize) = Default::default();
    for l in open_text(&p(".gfa"))?.lines() {
        let l = l?;
        let f: Vec<&str> = l.splitn(4, '\t').collect();
        if f[0] == "S" {
            len.insert(f[1].into(), f[2].trim().into());
        } else if f[0] == "P" {
            let Some(want) = r.get(f[1]).or_else(|| q.get(f[1])) else { continue };
            let (mut rest, mut same) = (want.as_bytes(), true);
            for (n, o) in f[2].split(',').filter_map(step) {
                let s = len.get(n).with_context(|| format!("{out}.gfa: node {n} has no S line before its path"))?;
                let hit = if o == '+' { rest.starts_with(s) } else { rest.starts_with(&revcomp(s)) };
                same &= hit;
                rest = if hit { &rest[s.len()..] } else { rest };
                if r.contains_key(f[1]) && !on_ref.contains(n) {
                    on_ref.insert(n.into());
                }
            }
            exact += (same && rest.is_empty()) as usize;
        }
    }
    let g: usize = len.values().map(|s| s.len()).sum();
    let off: usize = len.iter().filter(|(n, _)| !on_ref.contains(*n)).map(|x| x.1.len()).sum();
    let distinct = r.len() + q.len();
    let family = std::path::Path::new(out).file_name().map_or(String::new(), |x| x.to_string_lossy().into());
    let n = |x: usize| x.to_string();
    let row = [
        ("family", family), ("ref_copies", n(r.len())), ("ref_bases", n(rb)), ("sequences", n(n_in + r.len())), ("bases", n(b_in + rb)), ("distinct", n(distinct)),
        ("distinct_bases", n(b_dist + rb)), ("unaligned", n(q.len() - best.len())), ("nodes", n(len.len())), ("graph_bases", n(g)), ("bases_off_reference", n(off)),
        ("graph_over_input", format!("{:.4}", g as f64 / (b_in + rb) as f64)), ("graph_over_ref", format!("{:.3}", g as f64 / rb as f64)), ("paths_exact", n(exact)), ("paths", n(distinct)),
    ];
    let join = |f: &dyn Fn(&(&str, String)) -> String, sep: &str| row.iter().map(f).collect::<Vec<_>>().join(sep);
    std::fs::write(p(".stats.tsv"), join(&|x| x.0.into(), "\t") + "\n" + &join(&|x| x.1.clone(), "\t") + "\n")?;
    println!("{}", join(&|x| format!("{}={}", x.0, x.1), " "));
    Ok(())
}

/// Longest stretch between two anchors read base by base.
const MAXSEG: usize = 20;

/// A reference copy's walk through the graph.
struct Copy<'a> {
    contig: &'a str,
    start: i64,
    seq: Vec<u8>,
    /// Per step: its first base on the copy.
    off: Vec<usize>,
    /// Anchors: the steps on nodes the walk passes once (a repeat inside the copy folds onto itself and names no single position).
    anchor: FxHashMap<Step<'a>, usize>,
    walk: Vec<Step<'a>>,
    // what the panel sequences of this copy do
    on_node: FxHashMap<&'a str, i64>, // sequences passing a node
    on_step: Vec<i64>,                // sequences passing an anchor
    read: Vec<i64>,                   // sequences read base by base at a position
    alt: FxHashMap<(usize, u8), i64>, // (position, base that differs) -> sequences
}

/// seqwish joins identical aligned bases only: a substitution is a one-base node between the same two flanking steps as the
/// reference copy's own one-base node, whichever sequence carries it; walks in reverse are read on the other strand. A sequence
/// is read between two consecutive anchors it shares with its copy: same length there = base by base, so a substitution next to
/// another one is read too (register 2593: a reader of flank pairs gave sites no alignment has and missed these).
fn sites(out: &str) -> Result<()> {
    let table = rustle::read_text(&format!("{out}.panel.tsv"))?;
    let mut of: FxHashMap<&str, (&str, i64)> = FxHashMap::default(); // sequence -> its reference copy, input sequences
    let mut at: FxHashMap<&str, (&str, i64)> = FxHashMap::default(); // reference copy -> contig, start
    for l in table.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] == "name" || f.len() < 5 || f[4].is_empty() || !f[4].bytes().all(|b| b.is_ascii_digit()) {
            continue;
        }
        of.insert(f[0], (f[2], int(f[1])?));
        if f[0] == f[2] {
            at.insert(f[0], (f[3], int(f[4])?));
        }
    }
    let gfa = format!("{out}.gfa");
    let (mut seq, mut own): (FxHashMap<String, String>, Vec<(String, String)>) = Default::default();
    for l in open_text(&gfa)?.lines() {
        let l = l?;
        let mut f = l.split('\t');
        match (f.next(), f.next(), f.next()) {
            (Some("S"), Some(n), Some(s)) => drop(seq.insert(n.into(), s.trim().into())),
            (Some("P"), Some(n), Some(w)) if at.contains_key(n) => own.push((n.into(), w.into())),
            _ => {}
        }
    }
    own.sort();
    let node = |n: &str| seq.get(n).map(|s| s.as_bytes()).with_context(|| format!("{gfa}: node {n} has no S line"));
    let base = |x: Step| -> Result<Vec<u8>> { let s = node(x.0)?; Ok(if x.1 == '+' { s.to_vec() } else { revcomp(s) }) };
    let mut copies: IndexMap<&str, Copy> = IndexMap::new();
    for (n, w) in &own {
        let walk: Vec<Step> = w.split(',').filter_map(step).collect();
        let (mut s, mut off, mut times) = (Vec::new(), Vec::new(), FxHashMap::default());
        for x in &walk {
            off.push(s.len());
            s.extend(base(*x)?);
            *times.entry(x.0).or_insert(0) += 1;
        }
        let anchor = walk.iter().enumerate().filter(|(_, x)| times[x.0] == 1).map(|(j, x)| (*x, j)).collect();
        let (contig, start) = at[n.as_str()];
        copies.insert(n, Copy { contig, start, on_step: vec![0; walk.len()], read: vec![0; s.len()], seq: s, off, anchor, walk, on_node: Default::default(), alt: Default::default() });
    }
    for l in open_text(&gfa)?.lines() {
        let l = l?;
        let mut f = l.split('\t');
        let (Some("P"), Some(n), Some(w)) = (f.next(), f.next(), f.next()) else { continue };
        let Some((c, k)) = of.get(n).and_then(|(r, k)| Some((copies.get_mut(r)?, *k))) else { continue };
        let mut w: Vec<Step> = w.split(',').filter_map(step).collect();
        for x in w.iter().map(|x| x.0).collect::<FxHashSet<_>>() {
            let (x, _) = seq.get_key_value(x).with_context(|| format!("{gfa}: node {x} has no S line"))?;
            *c.on_node.entry(x).or_insert(0) += k;
        }
        let rev: Vec<Step> = w.iter().rev().map(|x| flip(*x)).collect();
        let shared = |w: &[Step]| w.iter().filter(|x| c.anchor.contains_key(*x)).count();
        if shared(&rev) > shared(&w) {
            w = rev;
        }
        let (mut steps, mut bases, mut alts): (FxHashSet<usize>, FxHashSet<usize>, FxHashSet<(usize, u8)>) = Default::default();
        let mut prev: Option<(usize, usize)> = None; // (step of the sequence, step of the copy)
        for (i, x) in w.iter().enumerate() {
            let Some(&j) = c.anchor.get(x) else { continue };
            steps.insert(j);
            if let Some((pi, pj)) = prev.filter(|p| j > p.1) {
                let (a, b) = (c.off[pj + 1], c.off[j]);
                if a < b && b - a <= MAXSEG {
                    let mut h = Vec::new();
                    for y in &w[pi + 1..i] {
                        h.extend(base(*y)?);
                    }
                    if h.len() == b - a {
                        bases.extend(a..b);
                        alts.extend((a..b).zip(h).filter(|(p, x)| c.seq[*p] != *x));
                    }
                }
            }
            prev = Some((i, j));
        }
        steps.iter().for_each(|j| c.on_step[*j] += k);
        bases.iter().for_each(|p| c.read[*p] += k);
        alts.into_iter().for_each(|x| *c.alt.entry(x).or_insert(0) += k);
    }
    let (mut rows, mut bed) = (Vec::new(), Vec::new());
    for (n, c) in &copies {
        // a run of nodes the walk passes more than once that is longer than MAXSEG (a tandem repeat inside the copy) is not read:
        // its cover is written 0, so nothing downstream takes "no panel sequence carries this base" from it (register 2593)
        let folded = |j: usize| !c.anchor.contains_key(&c.walk[j]);
        let end = |j: usize| c.off.get(j + 1).copied().unwrap_or(c.seq.len());
        let mut j = 0;
        while j < c.walk.len() {
            let last = if folded(j) { (j..c.walk.len()).take_while(|k| folded(*k)).last().unwrap() } else { j };
            let dead = folded(j) && end(last) - c.off[j] > MAXSEG;
            for j in j..=last {
                let cover = if dead { 0 } else { c.on_node.get(c.walk[j].0).copied().unwrap_or(0) };
                bed.push((c.contig, c.start - 1 + c.off[j] as i64, c.start - 1 + end(j) as i64, cover, *n));
                for p in c.off[j]..end(j) {
                    let an = c.on_step[j] + c.read[p];
                    for q in *b"ACGT" {
                        if let Some(ac) = c.alt.get(&(p, q)).filter(|_| q != c.seq[p]) {
                            rows.push((c.contig, c.start + p as i64, q, c.seq[p], *ac, an, *n));
                        }
                    }
                }
            }
            j = last + 1;
        }
    }
    rows.sort_by_key(|x| (x.0, x.1, x.2));
    bed.sort_unstable();
    let contigs: std::collections::BTreeSet<&str> = rows.iter().map(|x| x.0).collect();
    let mut s = String::from("##fileformat=VCFv4.2\n##INFO=<ID=AC,Number=1,Type=Integer,Description=\"panel sequences of this copy with the base\">\n##INFO=<ID=AN,Number=1,Type=Integer,Description=\"panel sequences of this copy with any single base here\">\n##INFO=<ID=COPY,Number=1,Type=String,Description=\"reference copy\">\n");
    contigs.iter().for_each(|c| s += &format!("##contig=<ID={c}>\n"));
    s += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    for (c, p, alt, own, ac, an, n) in &rows {
        s += &format!("{c}\t{p}\t.\t{}\t{}\t.\t.\tAC={ac};AN={an};COPY={n}\n", *own as char, *alt as char);
    }
    put_file(&format!("{out}.sites.vcf"), &s)?;
    put_file(&format!("{out}.cover.bed"), &bed.iter().map(|(c, a, b, n, r)| format!("{c}\t{a}\t{b}\t{n}\t{r}\n")).collect::<String>())?;
    println!("{}: {} panel substitutions on {} reference copies -> {out}.sites.vcf", out.rsplit('/').next().unwrap_or(out), rows.len(), copies.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(n: usize, mut r: u64) -> String {
        (0..n).map(|_| { r = r.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ['A', 'C', 'G', 'T'][(r >> 40) as usize % 4] }).collect()
    }
    fn change(s: &str, i: usize) -> String {
        let x = if &s[i..i + 1] == "C" { "G" } else { "C" };
        format!("{}{x}{}", &s[..i], &s[i + 1..])
    }
    fn table(p: &str) -> Vec<Vec<String>> {
        rustle::read_text(p).unwrap().lines().map(|l| l.split('\t').map(String::from).collect()).collect()
    }

    #[test]
    fn a_reference_name_ends_with_its_place() {
        assert_eq!(span("REF_chr1:101-3100"), Some(("chr1", "101", "3100")));
        assert_eq!(span("a_b:c:1-2"), Some(("c", "1", "2")));
        assert!(span("chr1:1-").is_none() && span("x").is_none() && span("a_:1-2").is_none());
    }

    #[test]
    fn aligned_positions_share_the_smallest_name() {
        let id = FxHashMap::from_iter([("a", 0), ("b", 1), ("c", 2)]);
        let paf = "b\t10\t0\t10\t+\ta\t10\t0\t10\t9\t10\t60\tcg:Z:4=1X5=\nc\t10\t0\t10\t-\tb\t10\t0\t10\t10\t10\t60\tcg:Z:10=\nz\t10\t0\t10\t-\tb\t10\t0\t10\t10\t10\t60\tcg:Z:10=\n";
        let c = Columns::read(paf, &id).unwrap();
        assert_eq!((c.canon((1, 3)), c.canon((2, 0)), c.canon((0, 5)), c.canon((2, 9))), (((0, 3), false), ((0, 9), true), ((0, 5), false), ((0, 0), true)));
        let two = Columns(FxHashMap::from_iter([((1, 3), ((2, 3), true)), ((2, 3), ((1, 3), true))])); // each maps to the other
        assert_eq!((two.canon((2, 3)), two.canon((1, 3))), (((1, 3), true), ((1, 3), false)));
    }

    /// H1 and H2 share a difference, H3 has it and one more: one node for each allele, whichever haplotypes carry it.
    #[test]
    fn one_allele_is_one_node_and_is_counted() {
        if need(&["minimap2", "seqwish"]).is_err() {
            return;
        }
        let d = tempfile::tempdir().unwrap();
        let p = |x: &str| format!("{}/{x}", d.path().display());
        let put = |f: &str, v: &[(&str, &str)]| { std::fs::write(p(f), v.iter().map(|(n, s)| format!(">{n}\n{s}\n")).collect::<String>()).unwrap(); p(f) };
        let a = random(3000, 1);
        let b = change(&a, 1500);
        let c = change(&b, 2000);
        let r = put("r.fa", &[("REF_chr1:101-3100", &a)]);
        let haps = [put("h1.fa", &[("H1_c:1-3000", &b), ("H1_c:5001-8000", &a)]), put("h2.fa", &[("H2_c:1-3000", &b)]), put("h3.fa", &[("H3_c:1-3000", &c)])];
        build(&p("x"), &r, &haps, 2).unwrap();
        let st: IndexMap<String, String> = { let t = table(&p("x.stats.tsv")); t[0].iter().cloned().zip(t[1].iter().cloned()).collect() };
        assert_eq!(["sequences", "distinct", "paths_exact", "graph_bases", "bases_off_reference"].map(|k| st[k].as_str()), ["5", "3", "3", "3002", "2"]);
        let t = table(&p("x.panel.tsv"));
        assert_eq!(t[1][..6], ["REF_chr1:101-3100", "2", "REF_chr1:101-3100", "chr1", "101", "3100"]);
        assert_eq!([&t[2][0], &t[2][1], &t[2][2], &t[2][6]], ["P1", "2", "REF_chr1:101-3100", "H1_c:1-3000,H2_c:1-3000"]);
        sites(&p("x")).unwrap();
        let v: Vec<String> = rustle::read_text(&p("x.sites.vcf")).unwrap().lines().filter(|l| !l.starts_with('#')).map(String::from).collect();
        let row = |i: usize, s: &str, ac: i32| format!("chr1\t{}\t.\t{}\t{}\t.\t.\tAC={ac};AN=5;COPY=REF_chr1:101-3100", 101 + i, &a[i..i + 1], &s[i..i + 1]);
        assert_eq!(v, [row(1500, &b, 3), row(2000, &c, 1)]);
        assert_eq!(table(&p("x.cover.bed")).iter().map(|x| x[3].as_str()).collect::<Vec<_>>(), ["5", "2", "5", "4", "5"]);
    }

    /// A gene, its copy without the intron, and a haplotype of that copy given on the other strand.
    #[test]
    fn a_retrocopy_shares_its_parents_exons() {
        if need(&["minimap2", "seqwish"]).is_err() {
            return;
        }
        let d = tempfile::tempdir().unwrap();
        let p = |x: &str| format!("{}/{x}", d.path().display());
        let a = random(3000, 1);
        let (e1, e2) = (&a[..80], &a[600..2100]);
        let (g, c) = (format!("{e1}GT{}AG{e2}", &a[100..500]), format!("{e1}{e2}"));
        let h = String::from_utf8(revcomp(change(&c, 780).as_bytes())).unwrap();
        std::fs::write(p("r.fa"), format!(">G_chr1:1-{}\n{g}\n>R_chr2:1-{}\n{c}\n", g.len(), c.len())).unwrap();
        std::fs::write(p("h.fa"), format!(">H4_c:1-{}\n{h}\n", h.len())).unwrap();
        build(&p("y"), &p("r.fa"), &[p("h.fa")], 2).unwrap();
        let s = table(&p("y.stats.tsv"));
        let get = |k: &str| s[1][s[0].iter().position(|x| x == k).unwrap()].clone();
        assert_eq!((get("paths_exact"), get("graph_bases")), ("3".into(), (g.len() + 1).to_string())); // the 80-base exon is shared, not stored twice
        let t = table(&p("y.panel.tsv"));
        assert!(t[3][2].starts_with("R_") && t[3][7] == "-", "{t:?}");
        assert!(!rustle::read_text(&p("y.gfa")).unwrap().lines().any(|l| l.starts_with("P\t") && l.split('\t').nth(2).unwrap().contains('-')));
    }
}

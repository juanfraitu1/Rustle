//! `placed-label`: is a sequence the genome lacks (stage `placed`, PLACED_i) an allele or an extra copy? (row 2590, opt-in
//! RUSTLE_PLACED_PANEL; tools/placed_label.py until 2026-12-24.) PANEL.txt: one assembled haplotype per line (FASTA, may be
//! bgzip; other people than the sample). Needs minimap2 and samtools.
//! The spliced form of each sequence (exon blocks of its best cluster read, linked substitutions written in) is searched in every
//! haplotype (`minimap2 -x splice:hq`; a hit carries it at >= 0.8 of the linked sites covered, >= 0.9 of those matched). The best
//! hit's place is carried to the genome through 200 kb flanks: `same` = the sequence's own locus (or a piece missing inside it),
//! `other` = another locus of the genome, `new` = a place where the genome has nothing.
//! label: allele = >= 0.8 of the votes same + other; extra copy = >= 0.8 new; under 2 votes or neither = undecided.
//! Measured (FAMILIES.md, "Allele or extra copy, looked up by exons only"): labels right 58 / 59, removed copies called 17 / 18,
//! 0.62 of the sequences labelled; a rare extra copy that few haplotypes carry is called allele or undecided.
use super::family_expression::{call_row, locus_id};
use super::placed::{fetch, name, Tsv};
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

type Iv = (i64, i64);
const FLANK: i64 = 200_000;

// ---- shared with annot_expression.rs ----

/// A working folder beside the product, removed on every way out.
pub(super) struct Work(pub String);

impl Work {
    pub fn beside(out: &str) -> Result<Work> {
        let d = format!("{out}.tmp.{}", std::process::id());
        std::fs::create_dir_all(&d).with_context(|| format!("create {d}"))?;
        Ok(Work(d))
    }
}

impl Drop for Work {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn stdout_of(mut c: Command) -> Result<String> {
    let what = c.get_program().to_string_lossy().into_owned();
    let o = c.stdin(Stdio::null()).output().with_context(|| format!("run {what}"))?;
    let err = String::from_utf8_lossy(&o.stderr);
    ensure!(o.status.success(), "{what} failed: {}", err.lines().rev().take(3).collect::<Vec<_>>().into_iter().rev().collect::<Vec<_>>().join(" | "));
    String::from_utf8(o.stdout).with_context(|| format!("{what}: output that is not text"))
}

/// minimap2 (RUSTLE_MINIMAP2), its output.
pub(super) fn minimap2(args: &[&str], threads: usize, files: &[&str]) -> Result<String> {
    let mut c = Command::new(std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".into()));
    c.args(args).args(["-t", &threads.to_string()]).args(files);
    stdout_of(c)
}

/// Sequences of a FASTA, plain or bgzip, as they are written there (`samtools faidx`, which makes a missing index). A region is a
/// contig, or `span`.
pub(super) fn faidx(fa: &str, regions: &[String], work: &str) -> Result<Vec<Vec<u8>>> {
    if regions.is_empty() {
        return Ok(vec![]);
    }
    std::fs::write(work, regions.join("\n") + "\n").with_context(|| format!("write {work}"))?;
    let mut c = Command::new("samtools");
    c.args(["faidx", fa, "-r", work]);
    let text = stdout_of(c)?;
    let _ = std::fs::remove_file(work);
    let mut out: Vec<Vec<u8>> = Vec::with_capacity(regions.len());
    for l in text.lines() {
        if l.starts_with('>') {
            out.push(Vec::new());
        } else if let Some(s) = out.last_mut() {
            s.extend_from_slice(l.as_bytes());
        }
    }
    ensure!(out.len() == regions.len(), "samtools faidx {fa}: {} sequences for {} regions", out.len(), regions.len());
    Ok(out)
}

pub(super) fn span(contig: &str, a: i64, b: i64) -> String {
    format!("{contig}:{}-{b}", a + 1)
}

/// The haplotype FASTAs of a panel file, one per line.
pub(super) fn panel(path: &str, who: &str) -> Result<Vec<String>> {
    let h: Vec<String> = rustle::read_text(path)?.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(|l| l.trim().to_string()).collect();
    if let Some(miss) = h.iter().find(|h| !Path::new(h).exists()) {
        anyhow::bail!("{who}: {path}: no file {miss}");
    }
    Ok(h)
}

/// The tag of a PAF line.
pub(super) fn paf_tag<'a>(f: &[&'a str], key: &str) -> Result<&'a str> {
    f[12..].iter().find_map(|x| x.strip_prefix(key)).with_context(|| format!("a PAF line of {} without {key}", f[0]))
}

/// The operations of a cs string: (`:` `*` `+` `-` `~`, bases).
pub(super) fn cs_ops(cs: &str) -> impl Iterator<Item = (u8, i64)> + '_ {
    let b = cs.as_bytes();
    let mut i = 0;
    std::iter::from_fn(move || {
        let (op, from) = (*b.get(i)?, i + 1);
        i = from + b[from..].iter().take_while(|c| c.is_ascii_alphanumeric()).count();
        let n = match op {
            b':' => cs[from..i].parse().ok()?,
            b'*' => 1,
            b'~' => cs[from + 2..i - 2].parse().ok()?,
            _ => (i - from) as i64,
        };
        Some((op, n))
    })
}

/// A place in a haplotype and the window (200 kb flanks) cut around it.
pub(super) struct Hit {
    pub id: String,
    pub hap: usize,
    pub seq: String,
    pub rank: usize,
    /// the place inside its window
    core: Iv,
    window: String,
}

impl Hit {
    pub fn new(hap: usize, seq: &str, rank: usize, contig: &str, (a, b): Iv, contig_len: i64) -> Hit {
        let lo = (a - FLANK).max(0);
        Hit { id: format!("h{hap}~{seq}~{rank}"), hap, seq: seq.into(), rank, core: (a - lo, b - lo), window: span(contig, lo, contig_len.min(b + FLANK)) }
    }
}

/// The windows of one haplotype's hits -> FASTA `out`.
pub(super) fn write_windows(fa: &str, hits: &[Hit], out: &str) -> Result<()> {
    let seqs = faidx(fa, &hits.iter().map(|h| h.window.clone()).collect::<Vec<_>>(), &format!("{out}.regions"))?;
    let mut w = rustle::create(out)?;
    for (h, s) in hits.iter().zip(seqs) {
        writeln!(w, ">{}", h.id)?;
        w.write_all(&s)?;
        writeln!(w)?;
    }
    Ok(w.flush()?)
}

/// Where a hit's place lies in the genome.
#[derive(Debug, PartialEq, Clone)]
pub(super) enum Place {
    None,
    Ref(String, i64, i64),
    /// a place the genome lacks, and where it would start
    Gap(String, Option<i64>),
}

/// Each hit's place in the genome, through the alignment of its window that spans it with 5 kb on both sides.
pub(super) fn places(hits: &[Hit], genome: &str, windows: &[String], work: &Work, threads: usize) -> Result<Vec<Place>> {
    // one file: minimap2 lets its threads wait at the end of every query file
    let all = format!("{}/all.fa", work.0);
    let mut w = rustle::create(&all)?;
    for f in windows {
        std::io::copy(&mut std::fs::File::open(f)?, &mut w)?;
        std::fs::remove_file(f)?;
    }
    w.flush()?;
    drop(w);
    lift(hits, &minimap2(&["-x", "asm5", "-r2k,200k", "-c", "--secondary=no", "-I", "8G"], threads, &[genome, &all])?)
}

fn lift(hits: &[Hit], paf: &str) -> Result<Vec<Place>> {
    let int = rustle::int;
    let mut by: HashMap<&str, Vec<Vec<&str>>> = HashMap::new();
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        by.entry(f[0]).or_default().push(f);
    }
    hits.iter()
        .map(|h| {
            let (a, z) = h.core;
            let mut best: Option<(i64, &Vec<&str>)> = None;
            for f in by.get(h.id.as_str()).into_iter().flatten() {
                let m = int(f[9])?;
                if int(f[2])? <= (a - 5000).max(0) && int(f[3])? >= int(f[1])?.min(z + 5000) && best.is_none_or(|b| m > b.0) {
                    best = Some((m, f));
                }
            }
            let Some((_, f)) = best else { return Ok(Place::None) };
            let up = f[4] == "+";
            let (mut q, mut t, mid) = (int(f[if up { 2 } else { 3 }])?, int(f[7])?, (a + z) / 2);
            let (mut n, mut gap, mut lo, mut hi) = (0, None, i64::MAX, i64::MIN);
            for (k, o) in rustle::cigar_ops(paf_tag(f, "cg:Z:")?, b"MIDNX=") {
                let on_query = matches!(o, b'M' | b'I' | b'=' | b'X');
                let (s, e) = if !on_query { (q, q) } else if up { (q, q + k) } else { (q - k, q) };
                if s <= mid && mid < e {
                    gap = Some(t + if o == b'I' { 0 } else if up { mid - s } else { e - mid });
                }
                let (x, y) = (s.max(a), e.min(z));
                if on_query && o != b'I' && y > x {
                    n += y - x;
                    let (t0, t1) = if up { (t + x - s, t + y - s) } else { (t + e - y, t + e - x) };
                    (lo, hi) = (lo.min(t0), hi.max(t1));
                }
                q = if !on_query { q } else if up { e } else { s };
                t += if o == b'I' { 0 } else { k };
            }
            Ok(if n as f64 >= 0.5 * (z - a) as f64 { Place::Ref(f[5].into(), lo, hi) } else { Place::Gap(f[5].into(), gap) })
        })
        .collect()
}

// ---- the labels ----

/// A sequence in its spliced form.
struct Seq {
    /// `x|PLACED_3`: minimap2 breaks ties by the query's name, so it stays the one of the judged runs
    id: String,
    locus: String,
    contig: String,
    start: i64,
    end: i64,
    /// the linked substitutions' positions in the spliced form
    sites: Vec<i64>,
}

/// exon blocks and their sequences, {position: base} -> the sequence with the bases written in, where they are in it
fn splice(blocks: &[Iv], exons: &[Vec<u8>], subs: &BTreeMap<i64, u8>) -> (Vec<u8>, Vec<i64>) {
    let (mut s, mut at): (Vec<u8>, Vec<i64>) = Default::default();
    for (&(a, b), x) in blocks.iter().zip(exons) {
        let from = s.len() as i64;
        s.extend(x.to_ascii_uppercase());
        for (&p, &v) in subs.range(a..b) {
            s[(from + p - a) as usize] = v;
            at.push(from + p - a);
        }
    }
    (s, at)
}

/// The spliced form of every called sequence -> FASTA `fa`; the number of sequences, those with a spliced form.
fn query(calls: &str, contigs: &str, bam: &str, genome: &str, fa: &str) -> Result<(usize, Vec<Seq>)> {
    let c = Tsv::read(calls)?;
    let (reads, sites, rep) = (c.col("read_names")?, c.col("sites")?, c.opt("rep_sites"));
    let t = Tsv::read(contigs)?;
    let found: Vec<Option<(Seq, Vec<Iv>, BTreeMap<i64, u8>)>> = t
        .rows
        .par_iter()
        .map(|x| {
            let r = c.rows.get(call_row(&x[0])?).with_context(|| format!("{calls}: no row for {}", x[0]))?;
            let subs: BTreeMap<i64, u8> = r[rep.filter(|i| !r[*i].is_empty()).unwrap_or(sites)]
                .split(',')
                .filter_map(|s| match s.split_once('S') {
                    Some((p, "A" | "C" | "G" | "T")) => Some((p.parse::<i64>().ok()? - 1, s.as_bytes()[s.len() - 1])),
                    _ => None,
                })
                .collect();
            let (Some(first), Some(last)) = (subs.keys().next(), subs.keys().next_back()) else { return Ok(None) };
            let want: HashSet<&str> = r[reads].split(',').collect();
            let contig = locus_id(&x[2], |_| true).with_context(|| format!("{contigs}: not a locus id: {}", x[2]))?.0;
            // the read with the most sites in its blocks, then the most bases; a gap under 50 does not end a block
            let (mut best, mut seen): (Option<(usize, i64, String, Vec<Iv>)>, _) = (None, 0);
            fetch(bam, contig, *first, last + 1, |rec, a| {
                if seen == want.len() || a.secondary() || a.skip() {
                    return Ok(());
                }
                let q = name(rec);
                if !want.contains(q.as_str()) {
                    return Ok(());
                }
                seen += 1;
                let mut bl: Vec<Iv> = Vec::new();
                for (a, b) in a.blocks() {
                    match bl.last_mut() {
                        Some(l) if a - l.1 < 50 => l.1 = b,
                        _ => bl.push((a, b)),
                    }
                }
                let v = (subs.keys().filter(|p| bl.iter().any(|(a, b)| a <= *p && *p < b)).count(), bl.iter().map(|(a, b)| b - a).sum::<i64>(), q, bl);
                if best.as_ref().is_none_or(|b| (v.0, v.1, &v.2) > (b.0, b.1, &b.2)) {
                    best = Some(v);
                }
                Ok(())
            })?;
            Ok(best.filter(|b| b.0 > 0).map(|(_, _, _, bl)| {
                (Seq { id: format!("x|{}", x[0]), locus: x[2].clone(), contig: contig.into(), start: bl[0].0, end: bl[bl.len() - 1].1, sites: vec![] }, bl, subs)
            }))
        })
        .collect::<Result<_>>()?;
    let mut found: Vec<_> = found.into_iter().flatten().collect();
    let regions: Vec<String> = found.iter().flat_map(|(s, bl, _)| bl.iter().map(|&(a, b)| span(&s.contig, a, b))).collect();
    let exons = faidx(genome, &regions, &format!("{fa}.regions"))?;
    let (mut w, mut k) = (rustle::create(fa)?, 0);
    for (s, bl, subs) in &mut found {
        let (q, at) = splice(bl, &exons[k..k + bl.len()], subs);
        k += bl.len();
        s.sites = at;
        writeln!(w, ">{}\n{}", s.id, String::from_utf8(q)?)?;
    }
    w.flush()?;
    Ok((t.rows.len(), found.into_iter().map(|x| x.0).collect()))
}

/// The ten best places of each sequence in one haplotype that carry it.
fn hits(seqs: &[Seq], paf: &str, hap: usize) -> Result<Vec<Hit>> {
    let int = rustle::int;
    let of: HashMap<&str, &Seq> = seqs.iter().map(|s| (s.id.as_str(), s)).collect();
    let mut by: IndexMap<&str, Vec<(usize, f64, &str, i64, i64, i64)>> = IndexMap::new();
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let sites = &of.get(f[0]).with_context(|| format!("minimap2 named a query {}", f[0]))?.sites;
        let up = f[4] == "+";
        // the query runs backwards from its end on the minus strand; `q` = the next base
        let (mut q, mut t) = (if up { int(f[2])? } else { int(f[3])? - 1 }, int(f[7])?);
        let (mut covered, mut ok, mut a, mut z) = (0usize, 0usize, i64::MAX, i64::MIN);
        for (o, n) in cs_ops(paf_tag(&f, "cs:Z:")?) {
            let dq = if matches!(o, b':' | b'*' | b'+') { n } else { 0 };
            if matches!(o, b':' | b'*') {
                let (x, y) = if up { (q, q + n) } else { (q - n + 1, q + 1) };
                for p in sites.iter().filter(|p| x <= **p && **p < y) {
                    let at = t + (p - q).abs();
                    (covered, ok, a, z) = (covered + 1, ok + (o == b':') as usize, a.min(at), z.max(at + 1));
                }
            }
            q += if up { dq } else { -dq };
            t += if o == b'+' { 0 } else { n };
        }
        if (covered as f64) < 0.8 * sites.len() as f64 || (ok as f64) < 0.9 * covered as f64 {
            continue;
        }
        let pad = (2000 - (z - a)).max(0) / 2 + 1;
        let len = int(f[6])?;
        by.entry(f[0]).or_default().push((ok, int(f[9])? as f64 / int(f[10])? as f64, f[5], (a - pad).max(0), len.min(z + pad), len));
    }
    let mut out = Vec::new();
    for (n, mut v) in by {
        v.sort_by(|x, y| y.partial_cmp(x).unwrap());
        out.extend(v.iter().take(10).enumerate().map(|(k, v)| Hit::new(hap, n, k, v.2, (v.3, v.4), v.5)));
    }
    Ok(out)
}

/// A place of sequence `s` -> same (own locus, or a piece missing inside it) / other / new / none: its column.
fn class(p: &Place, s: &Seq) -> usize {
    let same = match p {
        Place::None => return 3,
        Place::Gap(c, g) => {
            let g = g.unwrap_or(-1);
            return if *c == s.contig && s.start <= g && g <= s.end { 0 } else { 2 };
        }
        Place::Ref(c, a, z) => *c == s.contig && (z.min(&s.end) - a.max(&s.start)) as f64 >= 0.5 * (z - a).min(s.end - s.start) as f64,
    };
    if same { 0 } else { 1 }
}

fn verdict([same, other, new, _]: [usize; 4]) -> &'static str {
    let v = (same + other + new) as f64;
    match () {
        _ if v < 2.0 => "undecided",
        _ if (same + other) as f64 >= 0.8 * v => "allele",
        _ if new as f64 >= 0.8 * v => "extra copy",
        _ => "undecided",
    }
}

pub(super) fn placed_label(prefix: &str, genome: &str, bam: &str, panel_file: &str, threads: usize) -> Result<()> {
    let (calls, contigs) = (format!("{prefix}.placed.calls.tsv"), format!("{prefix}.placed.d/contigs.tsv"));
    for f in [&calls, &contigs, genome, bam, panel_file] {
        ensure!(Path::new(f).exists(), "placed_label: missing {f}{}", if f.contains("placed") { " (run stage placed first)" } else { "" });
    }
    let haps = panel(panel_file, "placed_label")?;
    ensure!(haps.len() >= 2, "placed_label: {panel_file}: needs at least 2 haplotypes");
    let d = Work::beside(&format!("{prefix}.placed.labels"))?;
    let q = format!("{}/q.fa", d.0);
    let (n, seqs) = rustle::pool(threads)?.install(|| query(&calls, &contigs, bam, genome, &q))?;
    println!("{n} sequences, {} with a spliced form", seqs.len());
    ensure!(!seqs.is_empty(), "placed_label: no sequence has a linked substitution; nothing to label");
    let per = threads.clamp(1, 14);
    let win = |i: usize| format!("{}/h{i}.win.fa", d.0);
    let found: Vec<Vec<Hit>> = rustle::pool(threads / per)?.install(|| {
        (0..haps.len())
            .into_par_iter()
            .with_max_len(1) // each waits on minimap2: one at a time to a free worker
            .map(|i| {
                let h = hits(&seqs, &minimap2(&["-x", "splice:hq", "-N", "50", "-p", "0.3", "-c", "--cs", "-I", "8G"], per, &[&haps[i], &q])?, i)?;
                write_windows(&haps[i], &h, &win(i))?;
                Ok(h)
            })
            .collect::<Result<_>>()
    })?;
    let all: Vec<Hit> = found.into_iter().flatten().collect();
    let at = places(&all, genome, &(0..haps.len()).map(win).collect::<Vec<_>>(), &d, threads)?;
    let of: HashMap<&str, &Seq> = seqs.iter().map(|s| (s.id.as_str(), s)).collect();
    let mut votes: HashMap<&str, [usize; 4]> = HashMap::new();
    for (h, p) in all.iter().zip(&at).filter(|x| x.0.rank == 0) {
        votes.entry(&h.seq).or_default()[class(p, of[h.seq.as_str()])] += 1;
    }
    let mut text = String::from("sequence\tlocus\tspan\tsites\tsame\tother\tnew\tno_place\tlabel\n");
    let mut count: HashMap<&str, usize> = HashMap::new();
    for s in &seqs {
        let v = votes.get(s.id.as_str()).copied().unwrap_or_default();
        *count.entry(verdict(v)).or_default() += 1;
        text += &format!("{}\t{}\t{}:{}-{}\t{}\t{}\t{}\t{}\t{}\t{}\n", &s.id[2..], s.locus, s.contig, s.start, s.end, s.sites.len(), v[0], v[1], v[2], v[3], verdict(v));
    }
    let out = format!("{prefix}.placed.labels.tsv");
    rustle::put_file(&out, &text)?;
    let k = |x: &str| count.get(x).copied().unwrap_or(0);
    println!("placed_label: {} sequences in {} haplotypes: allele {}, extra copy {}, undecided {} -> {out}", seqs.len(), haps.len(), k("allele"), k("extra copy"), k("undecided"));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// New = the copy has introns of its own (what row 2589 missed); own = the allele; gone = not there.
    #[test]
    fn a_copy_with_other_introns_is_new_and_the_allele_is_the_same_locus() {
        if [("minimap2", "--version"), ("samtools", "--version")].iter().any(|(c, a)| Command::new(c).arg(a).output().is_err()) {
            assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set and minimap2 / samtools are not on PATH");
            eprintln!("SKIPPED placed_label: needs minimap2 and samtools");
            return;
        }
        let mut x = 3u64;
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 33) as usize & 3] }).collect()
        };
        let ex: Vec<Vec<u8>> = (0..6).map(|_| rnd(300)).collect();
        let mut introns = |n| -> Vec<Vec<u8>> { (0..5).map(|_| [b"GT".to_vec(), rnd(n), b"AG".to_vec()].concat()).chain([vec![]]).collect() };
        let (i1, i2) = (introns(1500), introns(1700));
        let gene = |e: &[Vec<u8>], i: &[Vec<u8>]| e.iter().zip(i).flat_map(|(e, i)| [e.clone(), i.clone()].concat()).collect::<Vec<u8>>();
        let (left, mid, right) = (rnd(230_000), rnd(40_000), rnd(240_000));
        let a = gene(&ex, &i1);
        let reference = [&left[..], &a, &mid, &right].concat();
        let other = |c: u8| b"CGTA"[b"ACGT".iter().position(|x| *x == c).unwrap()];
        let (mut subs, mut blocks, mut mex, mut o) = (BTreeMap::new(), vec![], vec![], 230_000);
        for (e, i) in ex.iter().zip(&i1) {
            let mut m = e.clone();
            for j in [50, 170] {
                m[j] = other(m[j]);
                subs.insert(o + j as i64, m[j]);
            }
            blocks.push((o, o + 300));
            mex.push(m);
            o += (300 + i.len()) as i64;
        }
        let exons: Vec<Vec<u8>> = blocks.iter().map(|&(a, b)| reference[a as usize..b as usize].to_ascii_lowercase()).collect();
        let (q, sites) = splice(&blocks, &exons, &subs);
        assert!(q == mex.concat() && sites.len() == 12);
        let extra = [&left[..], &a, &mid[..20_000], &gene(&mex, &i2), &mid[20_000..], &right].concat();
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).display().to_string();
        std::fs::write(p("r.fa"), [b">c\n", &reference[..], b"\n"].concat()).unwrap();
        std::fs::write(p("q.fa"), [b">x|P\n", &q[..], b"\n"].concat()).unwrap();
        let seqs = [Seq { id: "x|P".into(), locus: "L".into(), contig: "c".into(), start: 230_000, end: 230_000 + a.len() as i64, sites }];
        for (n, s, want) in [
            ("own", [&left[..], &gene(&mex, &i1), &mid, &right].concat(), &[0][..]),
            ("rev", super::super::rc(&extra), &[2]),
            ("new", extra, &[2]),
            ("gone", reference.clone(), &[]),
        ] {
            let (h, w) = (p(&format!("{n}.fa")), p(&format!("{n}.win.fa")));
            std::fs::write(&h, [b">x\n", &s[..], b"\n"].concat()).unwrap();
            let v = hits(&seqs, &minimap2(&["-x", "splice:hq", "-c", "--cs", "-N50", "-p0.3"], 2, &[&h, &p("q.fa")]).unwrap(), 0).unwrap();
            write_windows(&h, &v, &w).unwrap();
            let got: Vec<usize> = if v.is_empty() { vec![] } else { places(&v, &p("r.fa"), &[w], &Work::beside(&h).unwrap(), 2).unwrap().iter().map(|x| class(x, &seqs[0])).collect() };
            assert_eq!(got, want, "{n}");
        }
    }

    #[test]
    fn places_votes_and_cs() {
        let s = Seq { id: "x|P".into(), locus: "L".into(), contig: "c".into(), start: 100, end: 900, sites: vec![1, 2] };
        let gap = |p| Place::Gap("c".into(), Some(p));
        assert_eq!((class(&gap(500), &s), class(&gap(950), &s), class(&Place::Gap("c".into(), None), &s), class(&Place::None, &s)), (0, 2, 2, 3));
        assert_eq!((class(&Place::Ref("c".into(), 100, 900), &s), class(&Place::Ref("c".into(), 700, 1500), &s), class(&Place::Ref("d".into(), 100, 900), &s)), (0, 1, 1));
        assert_eq!([[0, 0, 5, 9], [4, 0, 1, 0], [1, 0, 0, 4], [1, 1, 2, 0]].map(verdict), ["extra copy", "allele", "undecided", "undecided"]);
        assert_eq!(cs_ops(":5*ag+ttt-cc~gt1200ag:3").collect::<Vec<_>>(), [(b':', 5), (b'*', 1), (b'+', 3), (b'-', 2), (b'~', 1200), (b':', 3)]);
        // a window on the minus strand, a deletion and an insertion inside the core
        let h = [Hit { id: "w".into(), hap: 0, seq: "s".into(), rank: 0, core: (6000, 6100), window: String::new() }];
        let paf = |cg: &str| format!("w\t12000\t0\t12000\t-\tc\t99999\t1000\t13000\t12000\t12000\t60\tcg:Z:{cg}\n");
        assert_eq!(lift(&h, &paf("12000M")).unwrap(), [Place::Ref("c".into(), 6900, 7000)]);
        assert_eq!(lift(&h, &paf("5900M100I6000M")).unwrap(), [Place::Gap("c".into(), Some(6900))]);
        assert_eq!(lift(&h, "").unwrap(), [Place::None]);
    }
}

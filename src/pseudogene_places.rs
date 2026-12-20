//! `annot_utils pseudogene-places`: tools/pseudogene_places.py in Rust (row 2551), same bytes: processed-pseudogene places
//! of the assembled genes (registers 2418 / 2419) and, with --bam, the read places (rows 2423 / 2430). The script stays the
//! readable reference and documents the rules; the functions here carry its names.
//! The --bam pass differs in route, not in result: the script writes every record to buckets and sorts them by read; here
//! pass 1 keeps the primaries with >= 2 introns (the only reads that can give evidence), pass 2 tests each secondary
//! against its read's primary, and the evidence is sorted in memory in the order of `sort -t TAB -k1,1 -k2,2n` under
//! LC_ALL=C (chrom bytes, start, then the whole line: the first parent on a count tie depends on it).
use anyhow::{anyhow, bail, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustc_hash::{FxBuildHasher, FxHashMap, FxHashSet};
use rustle::genome::IndexedFasta;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::hash::BuildHasher;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::process::{Command, Stdio};

/// re.findall(r'(\d+)([SET])', s): a digit run counts only when an operation of the set follows it directly
fn ops(s: &str, set: &[u8]) -> Vec<(i64, u8)> {
    let (c, mut out, mut i) = (s.as_bytes(), Vec::new(), 0);
    while i < c.len() {
        if !c[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let j = i + c[i..].iter().take_while(|x| x.is_ascii_digit()).count();
        if j < c.len() && set.contains(&c[j]) {
            out.push((s[i..j].parse().unwrap_or(i64::MAX), c[j]));
            i = j + 1;
        } else {
            i = j;
        }
    }
    out
}

/// Junctions crossed cleanly, gap-compressed identity, matched bases. Query coordinates on the query's own strand.
fn clean_junctions(qs: i64, qe: i64, plus: bool, cg: &str, juncs: &[i64]) -> (usize, f64, i64) {
    let (mut q, mut big, mut m, mut x, mut ev) = (if plus { qs } else { qe }, Vec::new(), 0i64, 0i64, 0i64);
    for (n, op) in ops(cg, b"=XID") {
        match op {
            b'=' => m += n,
            b'X' => x += n,
            _ => ev += 1,
        }
        if op == b'D' {
            if n >= 10 {
                big.push((q, q));
            }
        } else {
            let (a, b) = if plus { (q, q + n) } else { (q - n, q) };
            q = if plus { b } else { a };
            if op == b'I' && n >= 10 {
                big.push((a, b));
            }
        }
    }
    let ok = juncs.iter().filter(|&&j| qs <= j - 10 && qe >= j + 10 && !big.iter().any(|&(a, b)| a <= j + 10 && b >= j - 10)).count();
    (ok, m as f64 / 1.max(m + x + ev) as f64, m)
}

struct Tx {
    locus: String,
    chrom: String,
    strand: String,
    reads: f64,
    exons: Vec<(i64, i64)>,
}

/// re.search(KEY + r'([^"]+)"', s): the first occurrence of the key that a non-empty quoted value follows
fn attr<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let mut from = 0;
    while let Some(i) = s[from..].find(key) {
        let v = from + i + key.len();
        match s[v..].find('"') {
            Some(n) if n > 0 => return Some(&s[v..v + n]),
            Some(_) => from += i + 1,
            None => return None,
        }
    }
    None
}

fn num(s: &str, what: &str) -> Result<i64> {
    s.trim().parse().map_err(|_| anyhow!("not a whole number ({what}): {s:?}"))
}

type Loci = IndexMap<String, (String, i64, i64)>;

/// transcript -> locus, chrom, strand, reads, exons; locus -> (chrom, start, end). Both in the order of first appearance.
fn run_gtf(gtf: &str) -> Result<(IndexMap<String, Tx>, Loci)> {
    let (mut t_of, mut l_of): (IndexMap<String, Tx>, Loci) = (IndexMap::new(), IndexMap::new());
    for line in BufReader::new(std::fs::File::open(gtf).with_context(|| format!("open {gtf}"))?).lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || (f[2] != "transcript" && f[2] != "exon") {
            continue;
        }
        let g = attr(f[8], "gene_id \"").with_context(|| format!("no gene_id: {line}"))?;
        let t = attr(f[8], "transcript_id \"").with_context(|| format!("no transcript_id: {line}"))?;
        let e = t_of.entry(t.to_string()).or_insert_with(|| Tx { locus: g.to_string(), chrom: f[0].to_string(), strand: f[6].to_string(), reads: 0.0, exons: Vec::new() });
        if f[2] == "transcript" {
            e.reads = match attr(f[8], " reads \"") {
                Some(r) => r.trim().parse().map_err(|_| anyhow!("reads is not a number: {line}"))?,
                None => 0.0,
            };
        } else {
            let (s, en) = (num(f[3], "start")? - 1, num(f[4], "end")?);
            e.exons.push((s, en));
            let l = l_of.entry(g.to_string()).or_insert_with(|| (f[0].to_string(), 1 << 60, 0));
            *l = (std::mem::take(&mut l.0), l.1.min(s), l.2.max(en));
        }
    }
    Ok((t_of, l_of))
}

#[derive(Clone, Debug, PartialEq)]
struct Place {
    chrom: String,
    s: i64,
    e: i64,
    sd: String,
    locus: String,
    t: String,
    ok: usize,
    ident: f64,
    m: i64,
}

struct Cluster {
    chrom: String,
    s: i64,
    e: i64,
    best: Place,
    src: BTreeSet<String>,
}

/// Overlapping places merged (sorted as the Python tuples); best = most matched bases, the first on a tie.
fn clusters(mut places: Vec<Place>) -> Vec<Cluster> {
    places.sort_by(|a, b| {
        (&a.chrom, a.s, a.e, &a.sd, &a.locus, &a.t, a.ok).cmp(&(&b.chrom, b.s, b.e, &b.sd, &b.locus, &b.t, b.ok)).then(a.ident.total_cmp(&b.ident)).then(a.m.cmp(&b.m))
    });
    let mut out: Vec<Cluster> = Vec::new();
    for p in places {
        match out.last_mut() {
            Some(k) if k.chrom == p.chrom && p.s < k.e => {
                k.e = k.e.max(p.e);
                k.src.insert(p.locus.clone());
                if p.m > k.best.m {
                    k.best = p;
                }
            }
            _ => out.push(Cluster { chrom: p.chrom.clone(), s: p.s, e: p.e, src: BTreeSet::from([p.locus.clone()]), best: p }),
        }
    }
    out
}

/// (ref end, read start, read end, intron read positions, gaps) in the read's own orientation; gaps = indels >= 10.
#[allow(clippy::type_complexity)]
fn read_record(pos: i64, cigar: &str, rev: bool) -> Result<(i64, i64, i64, Vec<i64>, Vec<(i64, i64)>)> {
    let o = ops(cigar, b"MIDNSHP=X");
    let (first, last) = (*o.first().with_context(|| format!("no CIGAR: {cigar:?}"))?, o[o.len() - 1]);
    let lead = if b"SH".contains(&first.1) { first.0 } else { 0 };
    let trail = if o.len() > 1 && b"SH".contains(&last.1) { last.0 } else { 0 };
    let (mut q, mut r, mut intr, mut gaps) = (lead, pos, Vec::new(), Vec::new());
    for (n, op) in o {
        match op {
            b'M' | b'=' | b'X' => {
                q += n;
                r += n;
            }
            b'I' => {
                if n >= 10 {
                    gaps.push((q, q + n));
                }
                q += n;
            }
            b'D' => {
                if n >= 10 {
                    gaps.push((q, q));
                }
                r += n;
            }
            b'N' => {
                intr.push(q);
                r += n;
            }
            _ => {}
        }
    }
    let (len, mut qs, mut qe) = (q + trail, lead, q);
    if rev {
        (qs, qe) = (len - qe, len - qs);
        intr.iter_mut().for_each(|x| *x = len - *x);
        gaps.iter_mut().for_each(|g| *g = (len - g.1, len - g.0));
    }
    Ok((r, qs, qe, intr, gaps))
}

fn runs_through(qs: i64, qe: i64, intr: &[i64], gaps: &[(i64, i64)], j: i64) -> bool {
    qs <= j - 10 && qe >= j + 10 && !intr.iter().any(|x| (x - j).abs() <= 10) && !gaps.iter().any(|&(a, b)| a <= j + 10 && b >= j - 10)
}

/// Sorted (start, end, payload) and the longest interval: `hits` starts at the first interval that can reach the window.
struct IntervalList {
    v: Vec<(i64, i64, String)>,
    mx: i64,
}

impl IntervalList {
    fn new(mut v: Vec<(i64, i64, String)>) -> Self {
        v.sort();
        let mx = v.iter().map(|x| x.1 - x.0).max().unwrap_or(0);
        Self { v, mx }
    }
    fn hits(&self, s: i64, e: i64) -> impl Iterator<Item = &(i64, i64, String)> + '_ {
        let i = self.v.partition_point(|x| x.0 < s - self.mx);
        self.v[i..].iter().take_while(move |x| x.0 < e).filter(move |x| x.1 > s)
    }
}

/// (chrom, strand) -> loci from exon lines
fn loci_by_strand(gtf: &str) -> Result<HashMap<(String, String), IntervalList>> {
    let mut d: HashMap<(String, String), IndexMap<String, (i64, i64)>> = HashMap::new();
    for line in BufReader::new(std::fs::File::open(gtf)?).lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let g = attr(f[8], "gene_id \"").with_context(|| format!("no gene_id: {line}"))?;
            let k = d.entry((f[0].to_string(), f[6].to_string())).or_default().entry(g.to_string()).or_insert((1 << 60, 0));
            *k = (k.0.min(num(f[3], "start")? - 1), k.1.max(num(f[4], "end")?));
        }
    }
    Ok(d.into_iter().map(|(k, v)| (k, IntervalList::new(v.into_iter().map(|(g, (s, e))| (s, e, g)).collect()))).collect())
}

/// the locus with the largest overlap, the greater name on a tie; '.' when none
fn locus_at<'a>(ls: &'a HashMap<(String, String), IntervalList>, key: &(String, String), s: i64, e: i64) -> &'a str {
    let mut best = (0, ".");
    if let Some(il) = ls.get(key) {
        for (x, y, g) in il.hits(s, e) {
            best = best.max((e.min(*y) - s.max(*x), g.as_str()));
        }
    }
    best.1
}

struct Prim {
    chrom: u32,
    rev: bool,
    s: i64,
    e: i64,
    ms: i64,
    pint: Vec<i64>,
}

/// One primary / one secondary of a read -> is the secondary of retrocopy shape (`retro_evidence` of the script, per record).
#[allow(clippy::too_many_arguments)]
fn retro_shape(p: &Prim, chrom: u32, s: i64, e: i64, qs: i64, qe: i64, intr: &[i64], gaps: &[(i64, i64)]) -> bool {
    !(chrom == p.chrom && s < p.e && e > p.s) && p.pint.iter().filter(|&&j| runs_through(qs, qe, intr, gaps, j)).count() >= 2
}

/// `samtools view FLAGS BAM CONTIG`, each line as its first six fields and the text after the eleventh tab (the tags)
fn view(bam: &str, contig: &str, flags: &[&str], mut f: impl FnMut(&[&str; 6], &str) -> Result<()>) -> Result<()> {
    let mut p = Command::new("samtools").arg("view").args(flags).args([bam, contig]).stdout(Stdio::piped()).spawn().context("samtools view")?;
    let mut rd = BufReader::with_capacity(1 << 20, p.stdout.take().unwrap());
    let mut buf = Vec::new();
    let res = (|| -> Result<()> {
        loop {
            buf.clear();
            if rd.read_until(b'\n', &mut buf)? == 0 {
                return Ok(());
            }
            let line = String::from_utf8_lossy(&buf);
            let mut it = line.splitn(12, '\t');
            let mut six = [""; 6];
            for x in six.iter_mut() {
                *x = it.next().with_context(|| format!("short SAM line on {contig}"))?;
            }
            f(&six, it.nth(5).unwrap_or(""))?;
        }
    })();
    drop(rd);
    let st = p.wait()?;
    res?;
    if !st.success() {
        bail!("samtools view failed on {contig}");
    }
    Ok(())
}

/// re.search(r'\tms:i:(-?\d+)', tags): a tag that opens the text has no tab before it and is not seen, as in the script
fn ms_tag(tags: &str) -> i64 {
    let mut from = 0;
    while let Some(i) = tags[from..].find("\tms:i:") {
        let v = &tags[from + i + 6..];
        let n = v.bytes().skip(v.starts_with('-') as usize).take_while(u8::is_ascii_digit).count();
        if n > 0 {
            return v[..n + v.starts_with('-') as usize].parse().unwrap_or(0);
        }
        from += i + 1;
    }
    0
}

struct Kept {
    chrom: String,
    s: i64,
    e: i64,
    src: String,
    reads: usize,
    records: usize,
    max_ratio: f64,
}

/// evidence (chrom, start, end, line "chrom TAB start TAB end TAB source TAB read TAB ratio") -> the places kept
fn merge_evidence(mut ev: Vec<(String, i64, i64, String)>, min_reads: usize, max_ratio: f64) -> Vec<Kept> {
    ev.par_sort_unstable_by(|a, b| (a.0.as_bytes(), a.1, a.3.as_bytes()).cmp(&(b.0.as_bytes(), b.1, b.3.as_bytes())));
    let (mut kept, mut i) = (Vec::new(), 0);
    while i < ev.len() {
        let (mut e, mut j) = (ev[i].2, i + 1);
        while j < ev.len() && ev[j].0 == ev[i].0 && ev[j].1 < e {
            e = e.max(ev[j].2);
            j += 1;
        }
        let (mut reads, mut src, mut mr): (HashSet<&str>, IndexMap<&str, usize>, f64) = (HashSet::new(), IndexMap::new(), 0.0);
        for x in &ev[i..j] {
            let f: Vec<&str> = x.3.split('\t').collect();
            reads.insert(f[4]);
            *src.entry(f[3]).or_default() += 1;
            let r: f64 = f[5].parse().unwrap();
            if r > mr {
                mr = r;
            }
        }
        if reads.len() >= min_reads && mr < max_ratio {
            let mut top = ("", 0); // Counter.most_common(1): the first seen on a count tie
            for (&g, &n) in &src {
                if n > top.1 {
                    top = (g, n);
                }
            }
            kept.push(Kept { chrom: ev[i].0.clone(), s: ev[i].1, e, src: top.0.to_string(), reads: reads.len(), records: j - i, max_ratio: mr });
        }
        i = j;
    }
    kept
}

/// The --bam pass -> the read places kept (>= 10 reads, every secondary under 0.7 of its primary's ms).
fn read_places(gtf: &str, bam: &str) -> Result<Vec<Kept>> {
    let o = Command::new("samtools").args(["idxstats", bam]).output().context("samtools idxstats")?;
    if !o.status.success() {
        bail!("samtools idxstats failed on {bam}");
    }
    let contigs: Vec<String> =
        String::from_utf8_lossy(&o.stdout).lines().map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f.len() > 2 && f[2] != "0").map(|f| f[0].to_string()).collect();
    let ls = loci_by_strand(gtf)?;
    let h = FxBuildHasher;
    // pass 1: primaries. Those with >= 2 introns are kept whole, of the others only a hash of the name (to find a read with two primaries)
    let per: Vec<(Vec<(String, Prim)>, Vec<u64>)> = contigs
        .par_iter()
        .enumerate()
        .map(|(k, c)| {
            let (mut multi, mut few) = (Vec::new(), Vec::new());
            view(bam, c, &["-F", "0x904"], |f, tags| {
                let (fl, s) = (num(f[1], "flag")?, num(f[3], "pos")? - 1);
                let (e, _, _, intr, _) = read_record(s, f[5], fl & 16 != 0)?;
                if intr.len() >= 2 {
                    multi.push((f[0].to_string(), Prim { chrom: k as u32, rev: fl & 16 != 0, s, e, ms: ms_tag(tags), pint: intr }));
                } else {
                    few.push(h.hash_one(f[0]));
                }
                Ok(())
            })?;
            Ok((multi, few))
        })
        .collect::<Result<_>>()?;
    let few: FxHashSet<u64> = per.iter().flat_map(|x| x.1.iter().copied()).collect();
    let (mut prim, mut twice): (FxHashMap<String, Prim>, FxHashSet<String>) = (FxHashMap::default(), FxHashSet::default());
    let mut maybe: FxHashSet<String> = FxHashSet::default();
    for (name, p) in per.into_iter().flat_map(|x| x.0) {
        if few.contains(&h.hash_one(name.as_str())) {
            maybe.insert(name.clone());
        }
        if prim.insert(name.clone(), p).is_some() {
            twice.insert(name);
        }
    }
    drop(few);
    if !maybe.is_empty() {
        // a hash met among the other primaries: read the names once more, exactly (a read with two primaries gives no evidence)
        let again: Vec<Vec<String>> = contigs
            .par_iter()
            .map(|c| {
                let mut v = Vec::new();
                view(bam, c, &["-F", "0x904"], |f, _| {
                    if maybe.contains(f[0]) && read_record(0, f[5], false)?.3.len() < 2 {
                        v.push(f[0].to_string());
                    }
                    Ok(())
                })?;
                Ok(v)
            })
            .collect::<Result<_>>()?;
        twice.extend(again.into_iter().flatten());
    }
    for name in &twice {
        prim.remove(name);
    }
    // pass 2: every secondary against its read's primary
    let ev: Vec<Vec<(String, i64, i64, String)>> = contigs
        .par_iter()
        .enumerate()
        .map(|(k, c)| {
            let mut out = Vec::new();
            view(bam, c, &["-f", "0x100", "-F", "0x804"], |f, tags| {
                let Some(p) = prim.get(f[0]) else { return Ok(()) };
                let (fl, s) = (num(f[1], "flag")?, num(f[3], "pos")? - 1);
                let (e, qs, qe, intr, gaps) = read_record(s, f[5], fl & 16 != 0)?;
                if retro_shape(p, k as u32, s, e, qs, qe, &intr, &gaps) {
                    let src = locus_at(&ls, &(contigs[p.chrom as usize].clone(), if p.rev { "-" } else { "+" }.to_string()), p.s, p.e);
                    out.push((c.clone(), s, e, format!("{c}\t{s}\t{e}\t{src}\t{}\t{:.4}", f[0], ms_tag(tags) as f64 / 1.max(p.ms) as f64)));
                }
                Ok(())
            })?;
            Ok(out)
        })
        .collect::<Result<_>>()?;
    Ok(merge_evidence(ev.into_iter().flatten().collect(), 10, 0.7))
}

pub fn run(gtf: &str, fasta: &str, prefix: &str, threads: usize, top: usize, bam: Option<&str>) -> Result<()> {
    rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?.install(|| run_in_pool(gtf, fasta, prefix, threads, top, bam))
}

fn run_in_pool(gtf: &str, fasta: &str, prefix: &str, threads: usize, top: usize, bam: Option<&str>) -> Result<()> {
    let (mut t_of, l_of) = run_gtf(gtf)?;
    let out = format!("{prefix}.pseudogene_places");
    let mut by: IndexMap<String, Vec<(f64, &str)>> = IndexMap::new();
    t_of.values_mut().for_each(|x| x.exons.sort());
    for (t, x) in &t_of {
        if x.exons.len() > 1 {
            by.entry(x.locus.clone()).or_default().push((-x.reads, t.as_str()));
        }
    }
    let paf = format!("{out}.paf.gz");
    let mtime = |p: &str| std::fs::metadata(p).and_then(|m| m.modified());
    if !std::path::Path::new(&paf).exists() || mtime(&paf)? < mtime(gtf)? {
        let fa = IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
        let (q, tmp) = (format!("{out}.q.fa.tmp.{}", std::process::id()), format!("{paf}.tmp.{}", std::process::id()));
        let res = (|| -> Result<()> {
            let mut w = BufWriter::new(std::fs::File::create(&q).with_context(|| format!("create {q}"))?);
            for ts in by.values_mut() {
                ts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal).then(a.1.cmp(b.1)));
                for &(_, t) in ts.iter().take(top) {
                    let x = &t_of[t];
                    let (mut j, mut js, mut seq) = (0, Vec::new(), Vec::new());
                    for (i, &(s, e)) in x.exons.iter().enumerate() {
                        if i + 1 < x.exons.len() {
                            j += e - s;
                            js.push(j.to_string());
                        }
                        seq.extend(fa.fetch(&x.chrom, s, e).with_context(|| format!("{fasta} has no contig {}", x.chrom))?);
                    }
                    seq.make_ascii_uppercase();
                    writeln!(w, ">{t}|{}", js.join(","))?;
                    w.write_all(&seq)?;
                    w.write_all(b"\n")?;
                }
            }
            w.flush()?;
            drop(w);
            let cmd = format!("set -o pipefail; minimap2 -x asm20 -c --eqx -N 500 -p 0.2 -I 100G -t {threads} '{fasta}' '{q}' 2> '{out}.minimap2.log' | gzip -1 > '{tmp}'");
            if !Command::new("/bin/bash").args(["-c", &cmd]).status()?.success() {
                bail!("minimap2 failed (see {out}.minimap2.log)");
            }
            Ok(())
        })();
        let _ = std::fs::remove_file(&q);
        res?;
        std::fs::rename(&tmp, &paf)?;
    }
    let mut places = Vec::new();
    for line in BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(&paf)?)).lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        let Some(cg) = f.iter().skip(12).find_map(|x| x.strip_prefix("cg:Z:")) else { continue };
        let (t, js) = match f[0].split('|').collect::<Vec<_>>()[..] {
            [t, js] => (t, js),
            _ => bail!("query name is not TRANSCRIPT|JUNCTIONS: {}", f[0]),
        };
        let juncs = js.split(',').map(|x| num(x, "junction")).collect::<Result<Vec<_>>>()?;
        let (ok, ident, m) = clean_junctions(num(f[2], "query start")?, num(f[3], "query end")?, f[4] == "+", cg, &juncs);
        if ok >= 2 && ident >= 0.80 {
            let x = t_of.get(t).with_context(|| format!("{paf} names {t}, which {gtf} does not have"))?;
            // the query is in genome orientation
            let sd = match (f[4], x.strand.as_str()) {
                ("+", s) => s,
                (_, "+") => "-",
                (_, "-") => "+",
                _ => ".",
            };
            places.push(Place { chrom: f[5].to_string(), s: num(f[7], "start")?, e: num(f[8], "end")?, sd: sd.to_string(), locus: x.locus.clone(), t: t.to_string(), ok, ident, m });
        }
    }
    let n_places = places.len();
    let mut loci: HashMap<&str, Vec<(i64, i64, String)>> = HashMap::new();
    for (g, (c, s, e)) in &l_of {
        loci.entry(c).or_default().push((*s, *e, g.clone()));
    }
    let loci: HashMap<&str, IntervalList> = loci.into_iter().map(|(c, v)| (c, IntervalList::new(v))).collect();
    let here = |c: &str, s: i64, e: i64| -> Vec<&str> { loci.get(c).map(|il| il.hits(s, e).map(|x| x.2.as_str()).collect()).unwrap_or_default() };
    let dot = |v: Vec<&str>| if v.is_empty() { ".".to_string() } else { v.join(",") };
    let (mut n_expr, mut n_silent, mut layer): (usize, usize, HashMap<String, Vec<(i64, i64, String)>>) = (0, 0, HashMap::new());
    let create = |p: String| -> Result<_> { Ok(BufWriter::new(std::fs::File::create(&p).with_context(|| format!("create {p}"))?)) };
    let (mut w, mut gw) = (create(format!("{out}.tsv.tmp"))?, create(format!("{out}.gtf.tmp"))?);
    writeln!(w, "chrom\tstart\tend\tstrand\tparent_locus\tparent_transcript\tjunctions\tidentity\tmatched_bases\tstatus\tloci_here\tall_parent_loci")?;
    for k in clusters(places) {
        let (c, s, e, b) = (&k.chrom, k.s, k.e, &k.best);
        let h = here(c, s, e);
        let silent = h.is_empty();
        *(if silent { &mut n_silent } else { &mut n_expr }) += 1;
        layer.entry(c.clone()).or_default().push((s, e, String::new()));
        let status = if silent { "silent" } else { "expressed" };
        let all: Vec<&str> = k.src.iter().map(String::as_str).collect();
        writeln!(w, "{c}\t{s}\t{e}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{status}\t{}\t{}", b.sd, b.locus, b.t, b.ok, b.ident, b.m, dot(h), all.join(","))?;
        if silent {
            let at = format!(
                "gene_id \"PP_{c}_{s}\"; transcript_id \"PP_{c}_{s}.1\"; reads \"0\"; cov \"0.000000\"; TPM \"0.000000\"; expression_status \"not_expressed\"; \
                 evidence \"pseudogene_place\"; place_kind \"unspliced\"; source_locus \"{}\"; source_transcript \"{}\"; source_identity \"{:.4}\"; junctions \"{}\";",
                b.locus, b.t, b.ident, b.ok
            );
            write!(gw, "{c}\trustle_pseudogene_place\ttranscript\t{}\t{e}\t.\t{}\t.\t{at}\n{c}\trustle_pseudogene_place\texon\t{}\t{e}\t.\t{}\t.\t{at} exon_number \"1\";\n", s + 1, b.sd, s + 1, b.sd)?;
        }
    }
    let mut said = String::new(); // both log lines at the very end: a failed run leaves none, and the script's own run adds its own
    if let Some(bam) = bam {
        let layer: HashMap<String, IntervalList> = layer.into_iter().map(|(c, v)| (c, IntervalList::new(v))).collect();
        let (mut total, mut not_in, mut silent_new) = (0, 0, 0);
        let mut rw = create(format!("{out}.reads.tsv.tmp"))?;
        writeln!(rw, "chrom\tstart\tend\tparent_locus\treads\trecords\tmax_score_ratio\tstatus\tin_layer")?;
        for k in read_places(gtf, bam)? {
            let (c, s, e) = (&k.chrom, k.s, k.e);
            let silent = here(c, s, e).is_empty();
            let inl = layer.get(c).is_some_and(|il| il.hits(s, e).next().is_some());
            total += 1;
            not_in += !inl as usize;
            let status = if silent { "silent" } else { "expressed" };
            writeln!(rw, "{c}\t{s}\t{e}\t{}\t{}\t{}\t{:.4}\t{status}\t{}", k.src, k.reads, k.records, k.max_ratio, if inl { "yes" } else { "no" })?;
            if silent && !inl {
                silent_new += 1;
                let at = format!(
                    "gene_id \"PR_{c}_{s}\"; transcript_id \"PR_{c}_{s}.1\"; reads \"0\"; cov \"0.000000\"; TPM \"0.000000\"; expression_status \"not_expressed\"; \
                     evidence \"pseudogene_reads\"; place_kind \"unspliced\"; source_locus \"{}\"; secondary_reads \"{}\"; max_score_ratio \"{:.4}\";",
                    k.src, k.reads, k.max_ratio
                );
                write!(gw, "{c}\trustle_pseudogene_reads\ttranscript\t{}\t{e}\t.\t.\t.\t{at}\n{c}\trustle_pseudogene_reads\texon\t{}\t{e}\t.\t.\t.\t{at} exon_number \"1\";\n", s + 1, s + 1)?;
            }
        }
        rw.flush()?;
        drop(rw);
        std::fs::rename(format!("{out}.reads.tsv.tmp"), format!("{out}.reads.tsv"))?;
        said = format!("pseudogene_places: read places {total}, of them not in the transcript layer {not_in} ({silent_new} silent, added to the GTF) -> {out}.reads.tsv\n");
    }
    w.flush()?;
    gw.flush()?;
    drop((w, gw));
    std::fs::rename(format!("{out}.tsv.tmp"), format!("{out}.tsv"))?;
    std::fs::rename(format!("{out}.gtf.tmp"), format!("{out}.gtf"))?;
    print!("{said}pseudogene_places: {n_places} places in {} clusters ({n_expr} expressed, {n_silent} silent) -> {out}.tsv, {out}.gtf\n", n_expr + n_silent);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// tools/pseudogene_places.py selftest()
    #[test]
    fn selftest() {
        assert_eq!(read_record(100, "5S50=1000N45=", false).unwrap(), (1195, 5, 100, vec![55], vec![]));
        let r = read_record(100, "5S50=1000N45=", true).unwrap();
        assert_eq!((r.1, r.2, r.3, r.4), (0, 95, vec![45], vec![]));
        // primary c:1000-9000, read 0-300, introns at 100 and 200; the secondary on d:50-350 over the whole read
        let prim = |pint: &[i64]| Prim { chrom: 0, rev: false, s: 1000, e: 9000, ms: 290, pint: pint.to_vec() };
        let p = prim(&[100, 200]);
        assert!(retro_shape(&p, 1, 50, 350, 0, 300, &[], &[]));
        assert!(!retro_shape(&p, 1, 50, 350, 0, 300, &[], &[(95, 110)])); // a gap over a junction
        assert!(!retro_shape(&p, 0, 2000, 2300, 0, 300, &[], &[])); // inside the primary's span
        assert!(!retro_shape(&prim(&[100]), 1, 50, 350, 0, 300, &[], &[]));
        assert_eq!(format!("{:.4}", 100f64 / 290f64), "0.3448");
        let il = IntervalList::new(vec![(10, 20, "a".into()), (30, 90, "b".into())]);
        assert_eq!(il.hits(15, 31).map(|x| x.2.as_str()).collect::<Vec<_>>(), ["a", "b"]);
        let cj = |qs, qe, plus, cg, j: &[i64]| clean_junctions(qs, qe, plus, cg, j);
        assert_eq!(cj(0, 300, true, "300=", &[100, 200]), (2, 1.0, 300));
        assert_eq!(cj(0, 300, true, "100=5000D200=", &[100, 200]).0, 1); // an intron at the first junction
        assert_eq!(cj(0, 300, true, "95=20I185=", &[100, 200]).0, 1); // insertion over the junction
        assert_eq!(cj(0, 300, false, "95=5000D205=", &[100, 205]).0, 1); // reverse strand: the deletion sits at query 205
        assert_eq!(cj(0, 205, true, "205=", &[100, 200]).0, 1); // second junction not 10 bases inside
        let pl = |s, e, sd: &str, g: &str, ok, ident, m| Place { chrom: "c".into(), s, e, sd: sd.into(), locus: g.into(), t: g.to_lowercase(), ok, ident, m };
        let k = clusters(vec![pl(0, 10, "+", "A", 2, 0.9, 5), pl(5, 30, "-", "B", 3, 0.95, 20), pl(30, 40, "+", "A", 2, 0.9, 9)]);
        let got: Vec<_> = k.iter().map(|x| (x.s, x.e, x.best.locus.as_str(), x.src.iter().map(String::as_str).collect::<Vec<_>>())).collect();
        assert_eq!(got, [(0, 30, "B", vec!["A", "B"]), (30, 40, "A", vec!["A"])]);
    }

    /// what the script leaves to `sort` and Counter: the order of the evidence, the first parent on a tie, the two cuts
    #[test]
    fn evidence_order_and_cuts() {
        let ev = |c: &str, s: i64, e: i64, src: &str, read: usize, r: &str| (c.to_string(), s, e, format!("{c}\t{s}\t{e}\t{src}\tr{read}\t{r}"));
        let mut v: Vec<_> = (0..10).map(|i| ev("c", 100 + i, 400, if i % 2 == 0 { "B" } else { "A" }, i as usize, "0.5000")).collect();
        v.extend((0..10).map(|i| ev("c", 1000, 1300, "A", i, "0.7000"))); // one secondary at the cap: dropped
        v.extend((0..9).map(|i| ev("d", 5, 300, "A", i, "0.1000"))); // nine reads: dropped
        v.reverse();
        let k = merge_evidence(v, 10, 0.7);
        assert_eq!(k.len(), 1);
        assert_eq!((k[0].s, k[0].e, k[0].src.as_str(), k[0].reads, k[0].records, k[0].max_ratio), (100, 400, "B", 10, 10, 0.5));
        assert_eq!(ms_tag("NM:i:3\tms:i:-12\tAS:i:5"), -12);
        assert_eq!(ms_tag("ms:i:7\tNM:i:3"), 0);
        assert_eq!(attr("gene_id \"\"; gene_id \"g\"; reads \"3\";", "gene_id \""), Some("g"));
        assert_eq!(ops("12M5=3", b"=XID"), [(5, b'=')]);
    }
}

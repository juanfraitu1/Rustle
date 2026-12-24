//! `rustle panel-psv` (register 2604): is a read's primary on the copy whose KNOWN ALLELES fit it best?
//!
//!   panel-psv table GENES.tsv GENOME.fa OUT.panel_psv.tsv ALLELES.fa [...]   GENES.tsv and ALLELES.fa as `annot_expression.py genes / alleles` write them
//!   panel-psv label TABLE.tsv IN.bam OUT.tsv [--bam OUT.bam] [--threads N]   IN.bam sorted + indexed, minimap2 --eqx, with ms tags and secondaries
//!
//! One reference carries one person's version of every copy; another person's read of copy A can look more like the reference's
//! copy B. The table holds, per gene, the alleles seen AT THAT GENE'S POSITION in a panel of haplotypes (never assigned by
//! similarity), as substitutions and missing stretches against the reference exons. Per read: candidates = the primary and every
//! place with ms >= primary - 50 on another gene of the table. Primary v candidate, on the read bases both records align:
//! log-likelihood of a copy = log of the mean over its alleles (the reference is one) of exp(-L x mismatches), L = ln((1-e)/(e/3)),
//! e = 0.005.
//!   moved      a candidate beats the primary by >= ln 99: the best one is the read's place
//!   supported  the primary beats every candidate by >= ln 99
//!   uncertain  neither (exact ties without a panel difference stay here)
//! A gene that fewer than a quarter of the panel's haplotypes carry an allele of is not judged (its own versions are not known: on
//! the development reads two thirds of the wrong moves left such genes): no move off it or onto it.
//! OUT.tsv: one row per read whose primary and at least one other place lie on genes of the table: read, verdict, gene / place / ms
//! of the primary, gene / place / ms of the best candidate, log ratio (candidate over primary). `supported` is among the table's
//! genes only.
//! --bam: a copy of IN.bam, sorted and indexed, in which a moved read has its primary at the new place: flags, mapping quality, SEQ
//! and QUAL change sides, and its ms becomes the old primary's + 1 (else the old place, still the best ms, would seed again); the ms
//! minimap2 gave is kept in the tag om. A record with hard clips (no -Y) has no full SEQ to carry and is not moved.
//! Register 2604: four people outside the panel, reads not tied: 412 wrong primaries fixed, 15 right ones broken, of 1,967 wrong;
//! real HG002 reads 149 fixed / 3 broken, 136 of them at CCZ1B. It repairs a part; exact ties without a panel difference stay ties.
//! Substitutions and missing stretches only; bases a person has and the reference lacks are not evidence.
use super::{rc, Iv};
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use noodles_sam::alignment::io::Write as _;
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record::{Flags, MappingQuality};
use noodles_sam::alignment::record_buf::data::field::Value;
use rayon::prelude::*;
use rustle::int;
use std::collections::HashMap;
use std::io::{BufRead, Read, Write};

const E: f64 = 0.005;
const NEAR: i64 = 50;
const SHARE: f64 = 0.25;
static CUT: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| 99f64.ln());
static L: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| ((1.0 - E) / (E / 3.0)).ln());

/// A..T = 0..3, 9 = no base
fn code(b: u8) -> u8 {
    b"ACGT".iter().position(|x| *x == b).map_or(9, |i| i as u8)
}

/// `a-b,c-d` -> [(a, b), (c, d)]
fn spans(s: &str) -> Result<Vec<Iv>> {
    s.split(',').filter(|x| !x.is_empty()).map(|x| x.split_once('-').with_context(|| format!("not a span: {x}")).and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect()
}

/// PAF line with cs -> (substitutions [(target position, base)], missing stretches) on the target of length n, its forward strand
fn diffs(f: &[&str], n: i64) -> Result<(Vec<(i64, char)>, Vec<Iv>)> {
    let cs = f[12..].iter().find_map(|x| x.strip_prefix("cs:Z:")).context("PAF line without a cs tag")?.as_bytes();
    let (mut t, mut sub, mut gap, mut i) = (int(f[7])?, Vec::new(), Vec::new(), 0);
    if t != 0 {
        gap.push((0, t));
    }
    while i < cs.len() {
        let j = i + 1 + cs[i + 1..].iter().take_while(|c| c.is_ascii_alphanumeric()).count();
        let k = (j - i - 1) as i64;
        match cs[i] {
            b':' => t += int(std::str::from_utf8(&cs[i + 1..j])?)?,
            b'*' => {
                sub.push((t, cs[i + 2].to_ascii_uppercase() as char));
                t += 1;
            }
            b'-' => {
                gap.push((t, t + k));
                t += k;
            }
            _ => {}
        }
        i = j;
    }
    if t < n {
        gap.push((t, n));
    }
    Ok((sub, gap))
}

pub fn table(genes: &str, genome: &str, out: &str, alleles: &[String]) -> Result<()> {
    let fa = rustle::genome::IndexedFasta::open(genome).with_context(|| format!("read {genome} and its .fai"))?;
    let text = rustle::read_text(genes)?;
    let rows: Vec<Vec<&str>> = text.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    let mut refs: IndexMap<&str, Vec<u8>> = IndexMap::new();
    for r in &rows {
        ensure!(r.len() > 5, "{genes}: a row with {} columns", r.len());
        let mut s = Vec::new();
        for (a, b) in spans(r[5])? {
            s.extend(fa.fetch(r[3], a, b).with_context(|| format!("{genome} has no contig {}", r[3]))?.to_ascii_uppercase());
        }
        refs.insert(r[0], s);
    }
    let strand: HashMap<&str, &str> = rows.iter().map(|r| (r[0], r[4])).collect();
    // gene -> allele, on the genome's forward strand like the reference -> haplotypes with it
    let mut seen: IndexMap<&str, IndexMap<Vec<u8>, i64>> = IndexMap::new();
    for p in alleles {
        let mut add = |n: &str, s: &[u8]| {
            if let Some((g, _)) = refs.get_key_value(n.rsplit_once('|').map_or(n, |x| x.0)) {
                *seen.entry(*g).or_default().entry(if strand[g] == "-" { rc(s) } else { s.to_vec() }).or_default() += 1;
            }
        };
        let (mut n, mut s) = (String::new(), Vec::new());
        for l in rustle::open_text(p)?.lines() {
            let l = l?;
            if let Some(h) = l.strip_prefix('>') {
                add(&n, &s);
                (n, s) = (h.split_whitespace().next().unwrap_or("").to_string(), Vec::new());
            } else {
                s.extend(l.trim().bytes());
            }
        }
        add(&n, &s);
    }
    let dir = format!("{out}.d.{}", std::process::id());
    std::fs::create_dir(&dir).with_context(|| format!("create {dir}"))?;
    let mut names: Vec<(&str, i64)> = Vec::new();
    let paf = (|| -> Result<String> {
        let (mut r, mut q) = (rustle::create(&format!("{dir}/r.fa"))?, rustle::create(&format!("{dir}/q.fa"))?);
        let put = |w: &mut dyn Write, n: &str, s: &[u8]| -> Result<()> { Ok(w.write_all(&[b">", n.as_bytes(), b"\n", s, b"\n"].concat())?) };
        for (g, s) in &refs {
            put(&mut r, g, s)?;
        }
        for (g, m) in &seen {
            for (s, n) in m.iter().filter(|x| *x.0 != refs[g]) {
                put(&mut q, &names.len().to_string(), s)?;
                names.push((g, *n));
            }
        }
        (r.flush()?, q.flush()?);
        // every allele against every gene; only the record on its OWN gene is read
        let mm2 = std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".into());
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).to_string();
        let o = std::process::Command::new(&mm2).args(["-cx", "asm10", "--cs", "-N", "200", "-p", "0.1", "-t", &threads]).args([format!("{dir}/r.fa"), format!("{dir}/q.fa")]).output().with_context(|| format!("run {mm2}"))?;
        ensure!(o.status.success(), "{mm2} failed: {}", String::from_utf8_lossy(&o.stderr));
        Ok(String::from_utf8(o.stdout)?)
    })();
    let _ = std::fs::remove_dir_all(&dir);
    let paf = paf?;
    let mut best: IndexMap<usize, (i64, Vec<&str>)> = IndexMap::new();
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let i: usize = f[0].parse()?;
        if f[5] == names[i].0 && f[4] == "+" && (int(f[8])? - int(f[7])?) as f64 >= 0.8 * int(f[6])? as f64 && int(f[9])? > best.get(&i).map_or(0, |b| b.0) {
            best.insert(i, (int(f[9])?, f));
        }
    }
    let mut got: HashMap<&str, IndexMap<(String, String), i64>> = HashMap::new(); // two alleles may differ only in inserted bases: one row
    for (i, (_, f)) in &best {
        let (sub, gap) = diffs(f, int(f[6])?)?;
        let key = (sub.iter().map(|(a, b)| format!("{a}{b}")).collect::<Vec<_>>().join(","), gap.iter().map(|(a, b)| format!("{a}-{b}")).collect::<Vec<_>>().join(","));
        *got.entry(names[*i].0).or_default().entry(key).or_default() += names[*i].1;
    }
    let mut t = String::from("gene\tname\tchrom\tstrand\texons\tn\tsubstitutions\tmissing\n");
    for r in &rows {
        let head = [r[0], r[2], r[3], r[4], r[5]].join("\t");
        t += &format!("{head}\t{}\t\t\n", 1 + seen.get(r[0]).and_then(|m| m.get(&refs[r[0]])).unwrap_or(&0));
        for ((s, k), n) in got.get(r[0]).into_iter().flatten() {
            t += &format!("{head}\t{n}\t{s}\t{k}\n");
        }
    }
    rustle::put_file(out, &t)?;
    println!(
        "panel_psv: {} genes, {} distinct alleles of {}, {} not aligned to their own gene",
        rows.len(),
        seen.values().map(|m| m.len()).sum::<usize>(),
        seen.values().flat_map(|m| m.values()).sum::<i64>(),
        names.len() - best.len()
    );
    Ok(())
}

struct Gene {
    name: String,
    ex: Vec<Iv>,
    off: Vec<i64>, // exon starts in the spliced gene, then its length
    n: Vec<i64>,
    w: Vec<f64>,                // log share of each allele
    subs: Vec<(usize, i64, u8)>, // allele, position, base
    gaps: Vec<(usize, i64, i64)>,
    thin: bool,
}

struct Table {
    g: Vec<Gene>,
    ix: HashMap<String, Vec<usize>>,
}

impl Table {
    fn parse(text: &str) -> Result<Table> {
        let (mut t, mut at) = (Table { g: Vec::new(), ix: HashMap::new() }, HashMap::new());
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            let [g, name, c, _, ex, n, sub, gap] = f[..] else { bail!("a row of the table with {} columns, not 8", f.len()) };
            let i = *at.entry(g).or_insert(t.g.len());
            if i == t.g.len() {
                let ex = spans(ex)?;
                ensure!(!ex.is_empty(), "gene {g} has no exon");
                let mut off = vec![0];
                ex.iter().for_each(|(a, b)| off.push(off[off.len() - 1] + b - a));
                t.g.push(Gene { name: name.into(), ex, off, n: vec![], w: vec![], subs: vec![], gaps: vec![], thin: false });
                t.ix.entry(c.to_string()).or_default().push(i);
            }
            let d = &mut t.g[i];
            let k = d.n.len();
            d.n.push(int(n)?);
            for x in sub.split(',').filter(|x| !x.is_empty()) {
                let (p, b) = x.split_at(x.len() - 1);
                d.subs.push((k, int(p)?, "ACGTN".find(b).with_context(|| format!("substitution {x} of gene {g}"))? as u8));
            }
            d.gaps.extend(spans(gap)?.into_iter().map(|(a, b)| (k, a, b)));
        }
        let full = t.g.iter().map(|d| d.n.iter().sum::<i64>()).max().unwrap_or(0) as f64;
        for d in &mut t.g {
            let sum = d.n.iter().sum::<i64>() as f64;
            d.thin = sum < SHARE * full;
            d.w = d.n.iter().map(|n| (*n as f64 / sum).ln()).collect();
        }
        Ok(t)
    }
    /// the gene that holds most of the record's aligned bases (>= half), or None
    fn gene(&self, c: &str, bl: &[Iv]) -> Option<usize> {
        let (mut best, tot) = ((0, None), bl.iter().map(|(a, b)| b - a).sum::<i64>());
        for &g in self.ix.get(c).into_iter().flatten() {
            let ex = &self.g[g].ex;
            if ex[0].0 < bl[bl.len() - 1].1 && bl[0].0 < ex[ex.len() - 1].1 {
                let o = bl.iter().flat_map(|x| ex.iter().map(move |u| (x.1.min(u.1) - x.0.max(u.0)).max(0))).sum();
                if o > best.0 {
                    best = (o, Some(g));
                }
            }
        }
        if 2 * best.0 >= tot { best.1 } else { None }
    }
}

type Cigar = Vec<(Kind, i64)>;

/// one alignment of a read
#[derive(Clone, Debug, PartialEq)]
struct Aln<'a> {
    primary: bool,
    ms: Option<i64>,
    chrom: &'a str,
    start: i64,
    rev: bool,
    cig: Cigar,
    blocks: Vec<Iv>,
}

fn blocks(cig: &[(Kind, i64)], mut p: i64) -> Vec<Iv> {
    let mut o = Vec::new();
    for &(op, n) in cig {
        if matches!(op, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch) {
            o.push((p, p + n));
        }
        if !matches!(op, Kind::Insertion | Kind::SoftClip | Kind::HardClip | Kind::Pad) {
            p += n;
        }
    }
    o
}

/// one record seen from gene d: per read base (as sequenced) its position in the gene's exons (-1 = no base of them), the read's
/// base and the reference's (the read's where `=`, 8 = unknown where X), both on the genome's forward strand
fn view(r: &Aln, d: &Gene, s: &[u8]) -> (Vec<i64>, Vec<u8>, Vec<u8>) {
    let n = s.len();
    let (mut col, mut base) = (vec![-1; n], s.to_vec());
    if r.rev {
        base = s.iter().rev().map(|x| if *x < 4 { 3 - x } else { *x }).collect(); // the genome's direction, turned back below
    }
    let mut refb = base.clone();
    let (mut q, mut p) = (0usize, r.start);
    for &(op, k) in &r.cig {
        match op {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for (&(a, b), o) in d.ex.iter().zip(&d.off) {
                    for x in p.max(a)..(p + k).min(b) {
                        col[q + (x - p) as usize] = x - a + o;
                    }
                }
                if op == Kind::SequenceMismatch {
                    refb[q..q + k as usize].fill(8);
                }
                (q, p) = (q + k as usize, p + k);
            }
            Kind::Insertion | Kind::SoftClip | Kind::HardClip => q += k as usize,
            Kind::Deletion | Kind::Skip => p += k,
            Kind::Pad => {}
        }
    }
    if r.rev {
        (col.reverse(), base.reverse(), refb.reverse());
    }
    (col, base, refb)
}

/// at the read bases `on` (both records align a base of their gene there): the log-likelihood of gene d
fn loglik(d: &Gene, (col, base, refb): &(Vec<i64>, Vec<u8>, Vec<u8>), on: &[usize]) -> f64 {
    let wrong = |j: usize| (base[j] != refb[j]) as i64;
    let mut m = vec![on.iter().map(|j| wrong(*j)).sum::<i64>(); d.n.len()];
    let mut at = vec![usize::MAX; d.off[d.off.len() - 1] as usize];
    on.iter().for_each(|j| at[col[*j] as usize] = *j);
    for &(i, p, b) in &d.subs {
        let j = at[p as usize];
        if j != usize::MAX {
            m[i] += (base[j] != b) as i64 - wrong(j);
        }
    }
    for &(i, a, b) in &d.gaps {
        let len = at.len();
        let mut j = at[(a as usize).min(len)..(b as usize).min(len)].iter().filter(|j| **j != usize::MAX).peekable();
        if j.peek().is_some() {
            m[i] += 1 - j.map(|j| wrong(*j)).sum::<i64>();
        }
    }
    let v: Vec<f64> = d.w.iter().zip(&m).map(|(w, m)| w - *L * *m as f64).collect();
    let x = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    x + rustle::psum(&v.iter().map(|v| (v - x).exp()).collect::<Vec<_>>()).ln()
}

/// recs = one read's alignments, seq = as sequenced -> (verdict, index of the best candidate, log ratio); None: nothing to judge
fn place(t: &Table, recs: &[Aln], seq: &[u8]) -> Option<(&'static str, Option<usize>, f64)> {
    let pi = recs.iter().position(|r| r.primary)?;
    let p = &recs[pi];
    let (p_ms, g) = (p.ms?, t.gene(p.chrom, &p.blocks).filter(|g| !t.g[*g].thin)?);
    let s: Vec<u8> = seq.iter().map(|b| code(*b)).collect();
    let a = view(p, &t.g[g], &s);
    let (mut best, mut worst, mut seen) = ((None, f64::NEG_INFINITY), f64::NEG_INFINITY, vec![g]);
    let mut order: Vec<usize> = (0..recs.len()).filter(|i| *i != pi && recs[*i].ms.is_some_and(|m| m >= p_ms - NEAR)).collect();
    order.sort_by_key(|i| std::cmp::Reverse(recs[*i].ms));
    for i in order {
        let r = &recs[i];
        let Some(h) = t.gene(r.chrom, &r.blocks).filter(|h| !t.g[*h].thin) else {
            if r.ms >= p.ms {
                worst = f64::INFINITY; // an equal place without alleles: the primary cannot be called supported
            }
            continue;
        };
        if seen.contains(&h) {
            continue;
        }
        seen.push(h);
        let b = view(r, &t.g[h], &s);
        let on: Vec<usize> = (0..s.len()).filter(|j| a.0[*j] >= 0 && b.0[*j] >= 0).collect();
        if on.is_empty() {
            continue;
        }
        let x = loglik(&t.g[h], &b, &on) - loglik(&t.g[g], &a, &on);
        if x > best.1 {
            best = (Some(i), x);
        }
    }
    let verdict = if best.1 >= *CUT { "moved" } else if best.1.max(worst) <= -*CUT { "supported" } else { "uncertain" };
    Some((verdict, best.0, best.1))
}

/// what the primary's record holds of the read, as sequenced
struct Seq {
    seq: Vec<u8>,
    qual: Option<Vec<u8>>,
}

fn aln<'a>(r: &noodles_bam::Record, chrom: &'a str, start: i64) -> Result<Aln<'a>> {
    let cig: Cigar = r.cigar().iter().map(|o| o.map(|o| (o.kind(), o.len() as i64))).collect::<std::io::Result<_>>()?;
    let ms = rustle::bam::record_ms(r).map(i64::from);
    Ok(Aln { primary: !r.flags().is_secondary(), ms, chrom, start, rev: r.flags().is_reverse_complemented(), blocks: blocks(&cig, start), cig })
}

/// what `f` takes of the not supplementary records that reach into the regions, one list per region
fn each_region<'a, T: Send>(bam: &str, reg: &[(&'a str, i64, i64)], f: impl Fn(&noodles_bam::Record, &'a str, i64) -> Result<Option<T>> + Sync) -> Result<Vec<Vec<T>>> {
    reg.par_iter()
        .map(|&(c, a, z)| {
            let mut o = Vec::new();
            super::fetch(bam, c, a, z, |r, start| {
                if !r.flags().is_supplementary() {
                    o.extend(f(r, c, start)?);
                }
                Ok(())
            })?;
            Ok(o)
        })
        .collect()
}

pub fn label(tab: &str, bam: &str, out: &str, obam: Option<&str>, threads: usize) -> Result<()> {
    let t = Table::parse(&rustle::read_text(tab)?).with_context(|| format!("read {tab}"))?;
    ensure!(std::path::Path::new(&format!("{bam}.bai")).is_file(), "panel_psv: {bam} has no index");
    let contigs = super::contigs_of(bam)?;
    let mut reg: Vec<(&str, i64, i64)> = Vec::new();
    for (c, _) in &contigs {
        let v = t.ix.get(c).into_iter().flatten().map(|g| (t.g[*g].ex[0].0, t.g[*g].ex[t.g[*g].ex.len() - 1].1)).collect();
        reg.extend(rustle::merge_ivs(v).into_iter().map(|(a, z)| (c.as_str(), a, z)));
    }
    ensure!(!reg.is_empty(), "panel_psv: no contig of {tab} is in {bam}: the table belongs to another genome");
    let pool = rustle::pool(threads)?;
    // a record may begin before the stretch it reaches: records are read per stretch and kept once by place and CIGAR
    let mut recs: HashMap<Vec<u8>, Vec<Aln>> = HashMap::new(); // the secondaries; the primary is put first below
    let part = pool.install(|| each_region(bam, &reg, |r, c, st| Ok(if r.flags().is_secondary() { Some((r.name().map_or(vec![], |n| n.to_vec()), aln(r, c, st)?)) } else { None })))?;
    for (q, r) in part.into_iter().flatten() {
        let v = recs.entry(q).or_default();
        if !v.contains(&r) {
            v.push(r);
        }
    }
    let part = pool.install(|| {
        each_region(bam, &reg, |r, c, st| {
            let Some(q) = r.name().filter(|q| !r.flags().is_secondary() && recs.contains_key(&q[..])) else { return Ok(None) };
            let (mut seq, qual) = (r.sequence().iter().collect::<Vec<u8>>(), r.quality_scores());
            let mut qual = Some(qual.as_ref().to_vec()).filter(|x| x.first().is_some_and(|b| *b != 255));
            if r.flags().is_reverse_complemented() {
                seq = rc(&seq);
                if let Some(x) = &mut qual {
                    x.reverse();
                }
            }
            Ok(Some((q.to_vec(), (aln(r, c, st)?, Seq { seq, qual }))))
        })
    })?;
    let prim: HashMap<Vec<u8>, (Aln, Seq)> = part.into_iter().flatten().collect();
    let mut names: Vec<&Vec<u8>> = prim.keys().collect();
    names.sort_unstable();
    let judged: Vec<Option<(Vec<Aln>, &'static str, usize, f64)>> = pool.install(|| {
        names
            .par_iter()
            .map(|q| {
                let (p, s) = &prim[*q];
                let mut sec: Vec<&Aln> = recs[*q].iter().filter(|r| r.ms.is_some()).collect();
                sec.sort_by(|a, b| (b.ms, a.chrom, a.start).cmp(&(a.ms, b.chrom, b.start)));
                let r: Vec<Aln> = std::iter::once(p).chain(sec).cloned().collect();
                if s.seq.is_empty() {
                    return None;
                }
                let (v, o, x) = place(&t, &r, &s.seq)?;
                Some((r, v, o?, x))
            })
            .collect()
    });
    let (mut n, mut moves) = (HashMap::<&str, usize>::new(), HashMap::<&[u8], (Aln, Aln)>::new());
    let mut text = String::from("read\tverdict\tgene\tplace\tms\tother_gene\tother_place\tother_ms\tlog_ratio\n");
    for (q, x) in names.iter().zip(judged) {
        let Some((r, mut verdict, o, x)) = x else { continue };
        let (p, o) = (&r[0], &r[o]);
        if verdict == "moved" && o.cig.iter().any(|c| c.0 == Kind::HardClip) {
            verdict = "uncertain";
            *n.entry("hard-clipped, not moved").or_default() += 1;
        }
        *n.entry(verdict).or_default() += 1;
        let show = |r: &Aln| format!("{}\t{}:{}\t{}", t.gene(r.chrom, &r.blocks).map_or("", |g| &t.g[g].name), r.chrom, r.start + 1, r.ms.unwrap_or(0));
        text += &format!("{}\t{verdict}\t{}\t{}\t{x:.1}\n", String::from_utf8_lossy(q), show(p), show(o));
        if verdict == "moved" {
            moves.insert(q, (p.clone(), o.clone()));
        }
    }
    rustle::put_file(out, &text)?;
    let counts = ["moved", "supported", "uncertain", "hard-clipped, not moved"].map(|k| format!("{} {k}", n.get(k).unwrap_or(&0)));
    println!("panel_psv: {} -> {out}", counts.join(", "));
    let Some(obam) = obam else { return Ok(()) };
    let tmp = format!("{obam}.tmp");
    let done = rewrite(bam, &tmp, &contigs, &moves, &prim, threads)?;
    if done != moves.len() {
        let _ = std::fs::remove_file(&tmp);
        bail!("panel_psv: {} reads to move but {done} records rewritten", moves.len());
    }
    std::fs::rename(&tmp, obam)?;
    let st = std::process::Command::new("samtools").args(["index", "-@", &threads.to_string(), obam]).status().context("samtools index (is samtools on PATH?)")?;
    ensure!(st.success(), "samtools index {obam} failed");
    println!("panel_psv: {done} primaries moved -> {obam}");
    Ok(())
}

/// a copy of the BAM with the moved reads' primaries at their new places; every other record's bytes are copied as they are
fn rewrite(bam: &str, out: &str, contigs: &[(String, u64)], moves: &HashMap<&[u8], (Aln, Aln)>, prim: &HashMap<Vec<u8>, (Aln, Seq)>, threads: usize) -> Result<usize> {
    let workers = std::num::NonZeroUsize::new((threads / 2).max(1)).unwrap();
    let header = rustle::bam::open_bam(bam, 1)?.read_header()?;
    let file = std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(bam)?);
    let mut r = std::io::BufReader::with_capacity(1 << 20, noodles_bgzf::MultithreadedReader::with_worker_count(workers, file));
    let mut w = noodles_bgzf::MultithreadedWriter::with_worker_count(workers, std::fs::File::create(out).with_context(|| format!("write {out}"))?);
    let mut buf = Vec::new();
    // `n` bytes copied; the last four of them as a number
    let mut copy = |r: &mut dyn Read, w: &mut dyn Write, n: usize| -> Result<usize> {
        buf.resize(n, 0);
        r.read_exact(&mut buf)?;
        w.write_all(&buf)?;
        Ok(if n >= 4 { u32::from_le_bytes(buf[n - 4..].try_into()?) as usize } else { 0 })
    };
    let text = copy(&mut r, &mut w, 8)?; // magic, length of the header text
    copy(&mut r, &mut w, text)?;
    for _ in 0..copy(&mut r, &mut w, 4)? {
        let n = copy(&mut r, &mut w, 4)?;
        copy(&mut r, &mut w, n + 4)?; // name, length
    }
    let (mut done, mut b) = (0, Vec::new());
    loop {
        if r.fill_buf()?.is_empty() {
            break;
        }
        // one record with its four bytes of length; then: 4 contig, 8 position, 12 length of the name, 13 mapping quality, 18 flag, 36 name
        b.resize(4, 0);
        r.read_exact(&mut b)?;
        let n = u32::from_le_bytes(b[..4].try_into()?) as usize;
        ensure!(n >= 32, "{bam}: a record of {n} bytes");
        b.resize(4 + n, 0);
        r.read_exact(&mut b[4..])?;
        let flag = Flags::from(u16::from_le_bytes([b[18], b[19]]));
        let m = moves.get(&b[36..(35 + b[12] as usize).max(36)]).filter(|_| !flag.is_supplementary() && !flag.is_unmapped());
        let Some((p, o)) = m else {
            w.write_all(&b)?;
            continue;
        };
        if !flag.is_secondary() {
            b[18..20].copy_from_slice(&u16::from(flag | Flags::SECONDARY).to_le_bytes());
            b[13] = 0;
            w.write_all(&b)?;
            continue;
        }
        let mut rec = noodles_bam::Record::default();
        noodles_bam::io::Reader::from(&b[..]).read_record(&mut rec)?;
        let c = rec.reference_sequence_id().transpose()?.context("a mapped record without a contig")?;
        let start = usize::from(rec.alignment_start().transpose()?.context("a mapped record without a position")?) as i64 - 1;
        let k = aln(&rec, &contigs[c].0, start)?;
        if (k.chrom, k.start, k.rev, &k.cig) != (o.chrom, o.start, o.rev, &o.cig) {
            w.write_all(&b)?;
            continue;
        }
        let Seq { seq, qual } = &prim[&b[36..35 + b[12] as usize]].1;
        let (mut seq, mut qual) = (seq.clone(), qual.clone().unwrap_or_default());
        if k.rev {
            seq = rc(&seq);
            qual.reverse();
        }
        let mut e = noodles_sam::alignment::RecordBuf::try_from_alignment_record(&header, &rec)?;
        e.flags_mut().remove(Flags::SECONDARY);
        *e.mapping_quality_mut() = MappingQuality::new(1);
        *e.sequence_mut() = seq.into();
        *e.quality_scores_mut() = qual.into();
        let (om, ms) = (Tag::new(b'o', b'm'), Tag::new(b'm', b's'));
        let new = [(om, Value::Int32(k.ms.unwrap_or(0) as i32)), (ms, Value::Int32((p.ms.unwrap_or(0) + 1).max(o.ms.unwrap_or(0)) as i32))];
        let data = e.data().iter().filter(|x| x.0 != ms && x.0 != om).map(|(t, v)| (t, v.clone())).chain(new).collect();
        *e.data_mut() = data;
        let mut one = noodles_bam::io::Writer::from(Vec::new());
        one.write_alignment_record(&header, &e)?;
        w.write_all(&one.into_inner())?;
        done += 1;
    }
    w.finish()?;
    Ok(done)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a cigar of = / X / N operations
    fn cig(s: &str) -> Cigar {
        rustle::cigar_ops(s, b"=XN").into_iter().map(|(n, o)| (match o { b'=' => Kind::SequenceMatch, b'X' => Kind::SequenceMismatch, _ => Kind::Skip }, n)).collect()
    }

    /// copies A and B differ at exon positions 10 and 30; the reference's A lacks the base at 10 that the panel's A allele has (= B's
    /// reference base); the read is the panel allele of A
    #[test]
    fn a_known_allele_moves_the_primary() {
        let a: String = "ACGGTCATTGCAGTACCTGAGGATCTTACGCATCGGTTAACCGTAGCTAAGTCCATGCAG".into();
        let next = |i: usize| ["C", "G", "T", "A"]["ACGT".find(&a[i..i + 1]).unwrap()];
        let read = format!("{}{}{}", &a[..10], next(10), &a[11..]);
        let head = "gene\tname\tchrom\tstrand\texons\tn\tsubstitutions\tmissing\nA\tA\tc\t+\t0-20,100-140\t1\t\t\nB\tB\tc\t+\t1000-1060\t9\t\t\n";
        let (t0, t1) = (Table::parse(head).unwrap(), Table::parse(&format!("{head}A\tA\tc\t+\t0-20,100-140\t9\t10{}\t\n", next(10))).unwrap());
        let aln = |primary, start, rev, c: &str| Aln { primary, ms: Some(55), chrom: "c", start, rev, blocks: blocks(&cig(c), start), cig: cig(c) };
        let two = |rev, first| [aln(first, 1000, rev, "30=1X29="), aln(!first, 0, rev, "10=1X9=80N40=")];
        assert_eq!(place(&t0, &two(false, true), read.as_bytes()).unwrap().0, "uncertain");
        let v = place(&t1, &two(false, true), read.as_bytes()).unwrap();
        assert_eq!((v.0, v.1), ("moved", Some(1)));
        assert_eq!(place(&t1, &two(false, false), read.as_bytes()).unwrap().0, "supported");
        assert_eq!(place(&t1, &two(true, true), &rc(read.as_bytes())).unwrap().0, "moved"); // the same read sequenced on the other strand
        let off = Aln { primary: true, ms: Some(9), chrom: "x", start: 0, rev: false, blocks: vec![(0, 60)], cig: cig("60=") };
        assert_eq!(place(&t1, &[off], read.as_bytes()), None);
    }

    #[test]
    fn a_cs_tag_gives_substitutions_and_missing_stretches() {
        let paf: Vec<&str> = "q 60 0 60 + t 70 5 65 58 60 60 cs:Z::10*ag:5-ac:42".split(' ').collect();
        assert_eq!(diffs(&paf, 70).unwrap(), (vec![(15, 'G')], vec![(0, 5), (21, 23), (65, 70)]));
    }
}

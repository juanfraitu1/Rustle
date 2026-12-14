//! The short-exon repair of stage `assemble` and of stage `shortexons` (register 1753 / 1754 / 1757): reads that skip an
//! exon of <= 15 bp are rewritten through that exon. The port of tools/short_exons.py with its bench modules skip_fix.py
//! (`try_fix`, `fix_all`) and skip_search.py (`sites`, `search`, `scan`); same records, same tables, same stdout line.
//!   utilities short-exons BAM FASTA OUT_BAM OUT_PREFIX [THREADS] [MIN_READS=2]
//! Two annotation-free rules give the units (donor, exon, acceptor): `junction` = another primary read of the locus spells
//! the exon, `search` = the read's extra bases at the junction match one splice-flanked site of the intron, on at least
//! MIN_READS reads. OUT_BAM = every placed record of BAM in its order, those reads' CIGARs rewritten (NM / MD / cs
//! removed from them); OUT_PREFIX.units.tsv and OUT_PREFIX.reads.tsv say what was changed.
use super::seed_pool::{per_piece_edit, scan_span, windows};
use anyhow::{Context, Result};
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::Write as _;

const W: i64 = 25; // junction window on each side
const MARGIN: i64 = 2; // edits the sequence with the exon must fit better by
const MAXEX: i64 = 15;
const EMAX: f64 = 0.01;
const MININ: usize = 50; // intron left on each side of a searched exon

type Op = (u8, i64); // BAM operation code, length
type Iv = (i64, i64);
type Unit = (i64, i64, i64, i64); // donor, exon start, exon end, acceptor
type Cands = HashMap<Iv, Vec<Iv>>; // intron -> its short exons, in unit order
type Fetch<'a> = &'a dyn Fn(i64, i64) -> Vec<u8>; // upper-case bases of [s, e) on the contig

fn introns(start: i64, cig: &[Op]) -> (Vec<Iv>, i64) {
    let (mut pos, mut out) = (start, Vec::new());
    for &(o, n) in cig {
        if o == 3 {
            out.push((pos, pos + n));
        }
        if matches!(o, 0 | 2 | 3 | 7 | 8) {
            pos += n;
        }
    }
    (out, pos)
}

/// one entry per base; an intron stays one (3, n) entry
fn expand(cig: &[Op]) -> Vec<Op> {
    cig.iter().flat_map(|&(o, n)| std::iter::repeat_n((o, if o == 3 { n } else { 1 }), if o == 3 { 1 } else { n.max(0) as usize })).collect()
}

fn compress(ops: &[Op]) -> Vec<Op> {
    let mut out: Vec<Op> = Vec::new();
    for &e in ops {
        match out.last_mut() {
            Some(l) if e.0 != 3 && l.0 == e.0 => l.1 += 1,
            _ => out.push(e),
        }
    }
    out
}

/// (i_lo, q_lo, i_hi, q_hi): entries [i_lo, i_hi) cover reference lo..hi; an insertion just before lo stays outside, one
/// just before hi inside
fn cut(ops: &[Op], start: i64, lo: i64, hi: i64) -> Option<(usize, usize, usize, usize)> {
    let (mut r, mut q, mut a) = (start, 0usize, None);
    for (i, &(o, n)) in ops.iter().enumerate() {
        if a.is_none() && r == lo && matches!(o, 0 | 2 | 7 | 8) {
            a = Some((i, q));
        }
        if let Some((i0, q0)) = a.filter(|_| r == hi && o != 1) {
            return Some((i0, q0, i, q));
        }
        if o == 3 {
            r += n;
        } else {
            r += matches!(o, 0 | 2 | 7 | 8) as i64;
            q += matches!(o, 0 | 1 | 4 | 7 | 8) as usize;
        }
    }
    a.map(|(i0, q0)| (i0, q0, ops.len(), q))
}

/// the junction window of intron `k`: clamped to the read's own flanking exons
fn window(ivs: &[Iv], k: usize, start: i64, end: i64) -> Iv {
    let (d, a) = ivs[k];
    ((if k > 0 { ivs[k - 1].1 } else { start }).max(d - W), (if k + 1 < ivs.len() { ivs[k + 1].0 } else { end }).min(a + W))
}

fn part(seq: &[u8], lo: usize, hi: usize) -> &[u8] {
    let hi = hi.min(seq.len());
    &seq[lo.min(hi)..hi]
}

/// the matrix of global edit alignment of q to t, row by row (width t.len() + 1)
fn matrix(q: &[u8], t: &[u8]) -> Vec<i64> {
    let m = t.len() + 1;
    let mut d: Vec<i64> = (0..m as i64).collect();
    d.resize((q.len() + 1) * m, 0);
    for i in 1..=q.len() {
        d[i * m] = i as i64;
        for j in 1..m {
            d[i * m + j] = (d[(i - 1) * m + j] + 1).min(d[i * m + j - 1] + 1).min(d[(i - 1) * m + j - 1] + (q[i - 1] != t[j - 1]) as i64);
        }
    }
    d
}

fn edit(q: &[u8], t: &[u8]) -> i64 {
    *matrix(q, t).last().unwrap()
}

/// (distance, per-base operations 0 = M, 1 = I, 2 = D); on ties a match before an insertion before a deletion, from the end
fn align(q: &[u8], t: &[u8]) -> (i64, Vec<u8>) {
    let (d, m) = (matrix(q, t), t.len() + 1);
    let (mut ops, mut i, mut j) = (Vec::new(), q.len(), t.len());
    while i > 0 || j > 0 {
        if i > 0 && j > 0 && d[i * m + j] == d[(i - 1) * m + j - 1] + (q[i - 1] != t[j - 1]) as i64 {
            ops.push(0);
            i -= 1;
            j -= 1;
        } else if i > 0 && d[i * m + j] == d[(i - 1) * m + j] + 1 {
            ops.push(1);
            i -= 1;
        } else {
            ops.push(2);
            j -= 1;
        }
    }
    ops.reverse();
    (d[d.len() - 1], ops)
}

/// the read's first candidate intron whose bases spell a short exon: (new cigar, unit)
fn try_fix(cig: &[Op], start: i64, seq: &[u8], cands: &Cands, fetch: Fetch) -> Option<(Vec<Op>, Unit)> {
    let (ivs, end) = introns(start, cig);
    let mut ops: Option<Vec<Op>> = None;
    for (k, &(d, a)) in ivs.iter().enumerate() {
        let Some(exons) = cands.get(&(d, a)) else { continue };
        let ops = ops.get_or_insert_with(|| expand(cig));
        let (lo, hi) = window(&ivs, k, start, end);
        let Some((i0, q0, i1, q1)) = cut(ops, start, lo, hi) else { continue };
        let (seg, up, dn) = (part(seq, q0, q1), fetch(lo, d), fetch(a, hi));
        let skip = [&up[..], &dn[..]].concat();
        if seg == skip {
            continue; // spells the skip exactly: cannot fit the exon better
        }
        let (db, mut best) = (edit(seg, &skip), None::<(i64, Vec<u8>, i64, i64)>);
        for &(x, y) in exons {
            let (da, al) = align(seg, &[&up[..], &fetch(x, y)[..], &dn[..]].concat());
            if da + MARGIN <= db && best.as_ref().is_none_or(|b| da < b.0) {
                best = Some((da, al, x, y));
            }
        }
        let Some((_, al, x, y)) = best else { continue };
        let (mut mid, mut j) = (Vec::new(), 0i64);
        for e in al {
            mid.push((e, 1));
            if e != 1 {
                j += 1;
                if j == up.len() as i64 {
                    mid.push((3, x - d));
                } else if j == up.len() as i64 + y - x {
                    mid.push((3, a - y));
                }
            }
        }
        return Some((compress(&[&ops[..i0], &mid[..], &ops[i1..]].concat()), (d, x, y, a)));
    }
    None
}

/// every fixable intron of the read: (new cigar, units); the rewrite keeps the read's start, end and length
fn fix_all(cig: &[Op], start: i64, seq: &[u8], cands: &Cands, fetch: Fetch) -> (Vec<Op>, Vec<Unit>) {
    let (mut cig, mut done) = (cig.to_vec(), Vec::new());
    for _ in 0..10 {
        let Some((new, unit)) = try_fix(&cig, start, seq, cands, fetch) else { break };
        let read: i64 = new.iter().filter(|o| matches!(o.0, 0 | 1 | 4 | 7 | 8)).map(|o| o.1).sum();
        assert!(introns(start, &new).1 == introns(start, &cig).1 && read == seq.len() as i64, "short-exons: a rewrite moved the read's end or length");
        cig = new;
        done.push(unit);
    }
    (cig, done)
}

fn find(s: &[u8], pat: &[u8], from: usize) -> Option<usize> {
    (from..(s.len() + 1).saturating_sub(pat.len())).find(|&p| &s[p..p + pat.len()] == pat)
}

/// offsets of the `len` bp windows of the intron with the splice signals around them, >= MININ bp from each end
fn sites(intr: &[u8], len: usize, pre: &[u8], post: &[u8]) -> Vec<usize> {
    let (mut out, mut p) = (Vec::new(), find(intr, pre, MININ - 2));
    while let Some(at) = p.filter(|&at| at + 2 + len + MININ <= intr.len()) {
        if intr[at + 2 + len..].starts_with(post) {
            out.push(at + 2);
        }
        p = find(intr, pre, at + 1);
    }
    out
}

#[derive(Debug, PartialEq)]
enum Hit {
    At(usize),
    Weak, // the intron has too many sites for this length
    No,
}

/// the one site that explains the read's extra bases
fn search(seg: &[u8], up: &[u8], dn: &[u8], intr: &[u8], len: usize, pos: &[usize]) -> Hit {
    if pos.len() as f64 * 4f64.powi(-(len as i32)) > EMAX {
        return Hit::Weak;
    }
    let lim = (edit(seg, &[up, dn].concat()) - len as i64).min(1);
    let mut hits = pos.iter().filter(|&&q| {
        let ex = part(intr, q, q + len);
        find(seg, ex, 0).is_some() && edit(seg, &[up, ex, dn].concat()) <= lim
    });
    match (hits.next(), hits.next()) {
        (Some(&q), None) => Hit::At(q),
        _ => Hit::No,
    }
}

fn code(k: Kind) -> u8 {
    match k {
        Kind::Match => 0,
        Kind::Insertion => 1,
        Kind::Deletion => 2,
        Kind::Skip => 3,
        Kind::SoftClip => 4,
        Kind::HardClip => 5,
        Kind::Pad => 6,
        Kind::SequenceMatch => 7,
        Kind::SequenceMismatch => 8,
    }
}
const KINDS: [Kind; 9] = [Kind::Match, Kind::Insertion, Kind::Deletion, Kind::Skip, Kind::SoftClip, Kind::HardClip, Kind::Pad, Kind::SequenceMatch, Kind::SequenceMismatch];

fn text(cig: &[Op]) -> String {
    cig.iter().map(|&(o, n)| format!("{n}{}", b"MIDNSHP=X"[o as usize] as char)).collect()
}

/// (0-based start, cigar) of a primary alignment with an intron
fn primary_spliced(r: &noodles_bam::Record) -> Result<Option<(i64, Vec<Op>)>> {
    let f = r.flags();
    let Some(start) = r.alignment_start().transpose()?.filter(|_| !(f.is_secondary() || f.is_supplementary() || f.is_unmapped())) else { return Ok(None) };
    let cig: Vec<Op> = r.cigar().iter().map(|o| o.map(|o| (code(o.kind()), o.len() as i64))).collect::<std::io::Result<_>>()?;
    Ok(cig.iter().any(|o| o.0 == 3).then_some((usize::from(start) as i64 - 1, cig)))
}

type Counts = (HashMap<Iv, u32>, HashMap<Unit, u32>, HashMap<Unit, u32>); // reads per intron, per spelled exon, placed by the search

/// skip_search.py `scan` on the records of one window of a contig
fn scan(bam: &str, contig: &str, win: Iv, fetch: Fetch) -> Result<Counts> {
    let (mut n, mut pair, mut found): Counts = Default::default();
    let mut site: HashMap<(i64, i64, usize), Vec<usize>> = HashMap::new();
    scan_span(bam, contig, win, |r| {
        let Some((start, cig)) = primary_spliced(r)? else { return Ok(()) };
        let (ivs, end) = introns(start, &cig);
        ivs.iter().for_each(|iv| *n.entry(*iv).or_default() += 1);
        for w in ivs.windows(2) {
            if 0 < w[1].0 - w[0].1 && w[1].0 - w[0].1 <= MAXEX {
                *pair.entry((w[0].0, w[0].1, w[1].0, w[1].1)).or_default() += 1;
            }
        }
        let (mut seq, mut ops): (Option<Vec<u8>>, Option<Vec<Op>>) = (None, None);
        for (k, ci) in cig.iter().enumerate().filter(|x| x.1 .0 == 3).map(|x| x.0).enumerate() {
            if !cig[ci.saturating_sub(3)..(ci + 4).min(cig.len())].iter().any(|&(o, m)| o == 1 && m >= 2) {
                continue; // no inserted bases near
            }
            let seq = seq.get_or_insert_with(|| r.sequence().iter().collect());
            let ((d, a), (lo, hi)) = (ivs[k], window(&ivs, k, start, end));
            let Some((_, q0, _, q1)) = cut(ops.get_or_insert_with(|| expand(&cig)), start, lo, hi) else { continue };
            let (seg, up, dn) = (part(seq, q0, q1), fetch(lo, d), fetch(a, hi));
            let len = seg.len() as i64 - (up.len() + dn.len()) as i64;
            if !(3..=MAXEX).contains(&len) || a - d < 2 * MININ as i64 + len {
                continue;
            }
            // intron ends -> the bases before / after an exon inside it
            let (pre, post): (&[u8], &[u8]) = match (&fetch(d, d + 2)[..], &fetch(a - 2, a)[..]) {
                (b"GT", b"AG") => (b"AG", b"GT"),
                (b"CT", b"AC") => (b"AC", b"CT"),
                _ => continue,
            };
            let (intr, len) = (fetch(d, a), len as usize);
            if site.len() > 50_000 {
                site.clear(); // a cache only
            }
            let pos = site.entry((d, a, len)).or_insert_with(|| sites(&intr, len, pre, post));
            if let Hit::At(q) = search(seg, &up, &dn, &intr, len, pos) {
                *found.entry((d, d + q as i64, d + (q + len) as i64, a)).or_default() += 1;
            }
        }
        Ok(())
    })?;
    Ok((n, pair, found))
}

type Row = (String, i64, i64, i64, i64, &'static str, u32, u32, u32); // contig, unit, rule, reads with the exon / with the skip / placed

/// counts of one contig -> its units with their rule, sorted
fn pick(contig: &str, (n, pair, found): &Counts, floor: u32) -> Vec<Row> {
    let mut rows: Vec<Row> = found
        .keys()
        .chain(pair.keys().filter(|k| !found.contains_key(k)))
        .map(|k| (k, pair.get(k).copied().unwrap_or(0), n.get(&(k.0, k.3)).copied().unwrap_or(0), found.get(k).copied().unwrap_or(0)))
        .filter(|&(_, p, s, f)| f >= floor || (p > 0 && s > 0))
        .map(|(k, p, s, f)| (contig.to_string(), k.0, k.1, k.2, k.3, if f >= floor { "search" } else { "junction" }, p, s, f))
        .collect();
    rows.sort();
    rows
}

fn write(path: &str, header: &str, lines: impl Iterator<Item = String>) -> Result<()> {
    let tmp = format!("{path}.tmp");
    let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("write {tmp}"))?);
    writeln!(w, "{header}")?;
    for l in lines {
        writeln!(w, "{l}")?;
    }
    w.flush()?;
    Ok(std::fs::rename(&tmp, path)?)
}

pub fn run(bam: &str, fasta: &str, out: &str, pre: &str, threads: usize, floor: u32) -> Result<()> {
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let upper = |c: &str, s: i64, e: i64| -> Result<Vec<u8>> {
        let mut v = fa.fetch(c, s, e).with_context(|| format!("{fasta}: no contig {c}"))?;
        v.make_ascii_uppercase();
        Ok(v)
    };
    let header = rustle::bam::open_bam(bam, 1).with_context(|| format!("open {bam}"))?.read_header()?;
    let lens: HashMap<String, usize> = header.reference_sequences().iter().map(|(k, v)| (String::from_utf8_lossy(k).to_string(), usize::from(v.length()))).collect();
    let units = std::sync::Mutex::new(Vec::new());
    // the units of a contig come from all of its reads: found first (its windows in parallel), then the contig is rewritten
    let prep = |c: &str, _: usize| -> Result<Cands> {
        let seq = std::sync::OnceLock::new(); // the contig, read when its first read needs it
        let fetch = |s: i64, e: i64| {
            let all: &Vec<u8> = seq.get_or_init(|| upper(c, 0, i64::MAX).unwrap_or_else(|e| panic!("{e:#}")));
            part(all, s.max(0) as usize, e.max(0) as usize).to_vec()
        };
        let parts: Vec<Counts> = windows(lens[c]).par_iter().map(|&w| scan(bam, c, w, &fetch)).collect::<Result<_>>()?;
        let mut all = Counts::default();
        for (n, pair, found) in parts {
            n.into_iter().for_each(|(k, v)| *all.0.entry(k).or_default() += v);
            pair.into_iter().for_each(|(k, v)| *all.1.entry(k).or_default() += v);
            found.into_iter().for_each(|(k, v)| *all.2.entry(k).or_default() += v);
        }
        let rows = pick(c, &all, floor);
        let mut cands = Cands::new();
        rows.iter().for_each(|r| cands.entry((r.1, r.4)).or_default().push((r.2, r.3)));
        units.lock().unwrap().extend(rows);
        Ok(cands)
    };
    let logs = per_piece_edit(bam, out, threads, "RUSTLE_SHORTEXONS_KEEP", prep, |cands, c, _, win, put| {
        let fetch = |s: i64, e: i64| upper(c, s, e).unwrap_or_else(|e| panic!("{e:#}"));
        let mut log = Vec::new();
        scan_span(bam, c, win, |r| {
            let Some((start, cig)) = primary_spliced(r)?.filter(|(start, cig)| introns(*start, cig).0.iter().any(|iv| cands.contains_key(iv))) else { return put(r, None) };
            let seq: Vec<u8> = r.sequence().iter().collect();
            let (new, done) = fix_all(&cig, start, &seq, cands, &fetch); // an empty sequence fits nothing: the script skips such a read
            if done.is_empty() {
                return put(r, None);
            }
            let exons: Vec<String> = done.iter().map(|u| format!("{}-{}", u.1, u.2)).collect();
            log.push(format!("{}\t{c}\t{start}\t{}\t{}\t{}", String::from_utf8_lossy(r.name().context("a read without a name")?), text(&cig), text(&new), exons.join(";")));
            put(
                r,
                Some(&|b| {
                    *b.cigar_mut() = new.iter().map(|&(o, n)| noodles_sam::alignment::record::cigar::Op::new(KINDS[o as usize], n as usize)).collect::<Vec<_>>().into();
                    // stale after the rewrite (the assembler reads AS only); filtered, not removed one by one: the other tags keep their order
                    *b.data_mut() = b.data().iter().filter(|(t, _)| !matches!(t.as_ref(), b"NM" | b"MD" | b"cs")).map(|(t, v)| (t, v.clone())).collect();
                }),
            )
        })?;
        Ok(log)
    })?;
    let mut units = units.into_inner().unwrap();
    units.sort();
    write(
        &format!("{pre}.units.tsv"),
        "contig\tdonor\texon_start\texon_end\tacceptor\trule\treads_with_exon\treads_with_skip\treads_placed_by_search",
        units.iter().map(|u| format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", u.0, u.1, u.2, u.3, u.4, u.5, u.6, u.7, u.8)),
    )?;
    let n = logs.iter().map(Vec::len).sum::<usize>();
    write(&format!("{pre}.reads.tsv"), "read\tcontig\tstart\told_cigar\tnew_cigar\texons", logs.into_iter().flatten())?;
    let s = units.iter().filter(|u| u.5 == "search").count();
    println!("{} short-exon units ({s} by intron search, {} by another read's junctions), {n} reads rewritten", units.len(), units.len() - s);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a fixed pseudo-random genome (the scripts' selftests draw theirs from Python's generator)
    fn genome(n: usize) -> Vec<u8> {
        let mut x = 12345u64;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }
    fn cat(parts: &[&[u8]]) -> Vec<u8> {
        parts.concat()
    }

    /// skip_fix.py --selftest
    #[test]
    fn reads_are_rewritten_through_the_exon_they_spell() {
        let g = genome(900);
        let fetch = |s: i64, e: i64| g[s as usize..e as usize].to_vec();
        let c: Vec<Op> = vec![(4, 2), (0, 5), (3, 90), (1, 1), (0, 3)];
        assert_eq!(compress(&expand(&c)), c);
        assert_eq!(align(b"ACGT", b"ACGT"), (0, vec![0, 0, 0, 0]));
        assert_eq!((align(b"ACT", b"ACGT").0, align(b"", b"AC")), (1, (2, vec![2, 2])));
        assert_eq!((edit(b"ACGT", b"AGT"), edit(b"", b"AC")), (1, 2));
        let cands: Cands = [((140, 500), vec![(300, 306)]), ((540, 800), vec![(650, 659)])].into();
        let seq = cat(&[&g[100..140], &g[300..306], &g[500..540]]);
        let fixed: Vec<Op> = vec![(0, 40), (3, 160), (0, 6), (3, 194), (0, 40)];
        // the exon as an insertion
        assert_eq!(fix_all(&[(0, 40), (1, 6), (3, 360), (0, 40)], 100, &seq, &cands, &fetch), (fixed.clone(), vec![(140, 300, 306, 500)]));
        // clips kept
        let clipped = cat(&[b"TTT", &seq, b"GG"]);
        assert_eq!(fix_all(&[(4, 3), (0, 40), (3, 360), (1, 6), (0, 40), (4, 2)], 100, &clipped, &cands, &fetch).0, cat_ops(&[(4, 3)], &fixed, &[(4, 2)]));
        // a real skip
        assert!(fix_all(&[(0, 40), (3, 360), (0, 40)], 100, &cat(&[&g[100..140], &g[500..540]]), &cands, &fetch).1.is_empty());
        // six other bases at the junction
        let other: Vec<u8> = g[300..306].iter().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
        assert!(fix_all(&[(0, 40), (1, 6), (3, 360), (0, 40)], 100, &cat(&[&g[100..140], &other, &g[500..540]]), &cands, &fetch).1.is_empty());
        // two in one read
        let two = cat(&[&g[100..140], &g[300..306], &g[500..540], &g[650..659], &g[800..830]]);
        let (cig, done) = fix_all(&[(0, 40), (1, 6), (3, 360), (0, 40), (3, 260), (1, 9), (0, 30)], 100, &two, &cands, &fetch);
        assert_eq!((done.len(), introns(100, &cig).0), (2, vec![(140, 300), (306, 500), (540, 650), (659, 800)]));
        // the window clamped by the next intron
        let short = cat(&[&g[130..140], &g[300..306], &g[500..540], &g[800..830]]);
        let (cig, _) = fix_all(&[(0, 10), (1, 6), (3, 360), (0, 40), (3, 260), (0, 30)], 130, &short, &cands, &fetch);
        assert_eq!(introns(130, &cig).0, vec![(140, 300), (306, 500), (540, 800)]);
        assert_eq!(text(&cig), "10M160N6M194N40M260N30M");
    }
    fn cat_ops(a: &[Op], b: &[Op], c: &[Op]) -> Vec<Op> {
        [a, b, c].concat()
    }

    /// skip_search.py --selftest
    #[test]
    fn the_search_takes_the_single_splice_flanked_site() {
        // no AG in the body: the planted exon is the only site
        let body: Vec<u8> = String::from_utf8(genome(400)).unwrap().replace("AG", "AC").into_bytes();
        let ex = b"TTGACCATGCA";
        let intr = cat(&[b"GT", &body[..150], b"AG", ex, b"GT", &body[150..], b"AG"]);
        let q = 2 + 150 + 2;
        let pos = sites(&intr, 11, b"AG", b"GT");
        assert!(pos.contains(&q));
        // too near the ends
        assert!(sites(&cat(&[b"GT", &[b'C'; 30], b"AG", ex, b"GT", &[b'C'; 30], b"AG"]), 11, b"AG", b"GT").is_empty());
        let (up, dn) = (b"ACGTTGCAACGGATCCAAGT", b"CCATGATTGACAGGATACCA");
        assert_eq!(search(&cat(&[up, ex, dn]), up, dn, &intr, 11, &pos), Hit::At(q));
        // other bases at the junction
        let rev: Vec<u8> = ex.iter().rev().copied().collect();
        assert_eq!(search(&cat(&[up, &rev, dn]), up, dn, &intr, 11, &pos), Hit::No);
        // two sites fit: no call
        assert_eq!(search(&cat(&[up, ex, dn]), up, dn, &intr, 11, &cat_pos(&pos, q)), Hit::No);
        // 700 sites x 4^-3: chance
        assert_eq!(search(&cat(&[up, b"TTG", dn]), up, dn, &intr, 3, &(0..700).collect::<Vec<_>>()), Hit::Weak);
    }
    fn cat_pos(pos: &[usize], q: usize) -> Vec<usize> {
        pos.iter().copied().chain([q]).collect()
    }

    /// short_exons.py --selftest: a unit is `search` from the floor of placed reads, else `junction` when reads spell the exon
    #[test]
    fn units_get_their_rule() {
        let counts = |floor| {
            let mut c = Counts::default();
            for (k, p, s, f) in [((1, 2, 3, 4), 0, 9, 2), ((1, 5, 6, 9), 3, 7, 0), ((1, 7, 8, 9), 0, 7, 1), ((2, 3, 4, 5), 4, 6, 5)] {
                c.0.insert((k.0, k.3), s);
                if p > 0 {
                    c.1.insert(k, p);
                }
                if f > 0 {
                    c.2.insert(k, f);
                }
            }
            pick("c", &c, floor)
        };
        assert_eq!(counts(2).iter().map(|u| u.5).collect::<Vec<_>>(), ["search", "junction", "search"]); // one read: under the floor
        assert_eq!(counts(1).len(), 4);
        assert_eq!(counts(2)[1], ("c".to_string(), 1, 5, 6, 9, "junction", 3, 7, 0));
    }

    #[test]
    fn the_window_is_cut_from_the_read() {
        // 2S 5M 90N 1I 3M from 100: the insertion before reference 195 stays outside a window that starts there
        let ops = expand(&[(4, 2), (0, 5), (3, 90), (1, 1), (0, 3)]);
        assert_eq!(cut(&ops, 100, 100, 198), Some((2, 2, ops.len(), 11)));
        assert_eq!(cut(&ops, 100, 195, 198), Some((9, 8, ops.len(), 11)));
        assert_eq!(cut(&ops, 100, 103, 105), Some((5, 5, 7, 7)));
        assert_eq!(cut(&ops, 100, 150, 198), None);
    }
}

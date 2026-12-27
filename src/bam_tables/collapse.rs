//! `rustle collapse firstpass | gtf`: the two calls of the driver's stage `collapse` (a collapse of read chains after FLAIR's),
//! in Rust (register 2570), same bytes. The script stays the readable reference (and keeps its scoring modes `place`,
//! `assign` and the chain-level table, which no stage runs). The end choice weighs sites with Python's sum(), which since
//! 3.12 is a compensated sum: `py_sum` repeats it step for step, a plain sum can break a tie the other way.
use super::placed::fetch;
use anyhow::{anyhow, bail, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use rustle::{cigar_ops, create};
use std::io::{BufRead, Write};

type Iv = (i64, i64);
const TOL_WIN: i64 = 100; // the script's WIN
const MIN: i64 = 3;

/// CPython 3.12's sum() over whole numbers (`Err`) and floats (`Ok`): whole numbers add exactly until the first float,
/// which is added plainly; later floats go through Neumaier's compensation, later whole numbers are added plainly
fn py_sum(items: impl Iterator<Item = Result<f64, i64>>) -> f64 {
    let (mut i, mut f, mut c) = (0i64, None::<f64>, 0.0f64);
    for x in items {
        match (f, x) {
            (None, Err(n)) => i += n,
            (None, Ok(v)) => f = Some(i as f64 + v),
            (Some(s), Err(n)) => f = Some(s + n as f64),
            (Some(s), Ok(v)) => {
                let t = s + v;
                c += if s.abs() >= v.abs() { (s - t) + v } else { (v - t) + s };
                f = Some(t);
            }
        }
    }
    match f {
        Some(s) if c != 0.0 && c.is_finite() => s + c,
        Some(s) => s,
        None => i as f64,
    }
}

/// collections.Counter(values): counts in the order of first appearance
fn counter(v: impl Iterator<Item = i64>) -> Vec<Iv> {
    let mut c: IndexMap<i64, i64> = IndexMap::new();
    for x in v {
        *c.entry(x).or_default() += 1;
    }
    c.into_iter().collect()
}

/// FLAIR's find_tsss: up to 2 end sites of one chain. sites [(position, reads)]; -> [(position, reads exactly there)]
fn best_sites(sites: &[Iv], total: i64, tss: bool) -> Vec<Iv> {
    let (mut sites, mut found) = (sites.to_vec(), Vec::new());
    let mut remaining: i64 = sites.iter().map(|x| x.1).sum();
    let avg = remaining as f64 / sites.len() as f64;
    while !sites.is_empty() && remaining as f64 / total as f64 > 0.25 && found.len() < 2 {
        let mut order: Vec<Iv> = sites.clone();
        order.sort();
        if !tss {
            order.reverse(); // ties to the longer end
        }
        let mut best = None::<(f64, i64, i64)>;
        for &(s, n) in &order {
            let w = py_sum(sites.iter().filter(|t| (s - t.0).abs() < TOL_WIN).map(|&(t, m)| if s == t { Err(m) } else { Ok((TOL_WIN - (s - t).abs()) as f64 / TOL_WIN as f64 * m as f64) }));
            if best.is_none_or(|b| w > b.0) {
                best = Some((w, s, n));
            }
        }
        let best = best.unwrap();
        sites.retain(|t| (t.0 - best.1).abs() > TOL_WIN);
        let used = remaining - sites.iter().map(|x| x.1).sum::<i64>();
        remaining -= used;
        if !found.is_empty() && ((used as f64 / total as f64) < 0.25 || best.2 < 4 || (used as f64) < avg) {
            break;
        }
        found.push((best.1, best.2));
    }
    found
}

/// the exons of a chain between two ends
fn exons(a: i64, b: i64, ch: &[Iv]) -> impl Iterator<Item = Iv> + '_ {
    std::iter::once(a).chain(ch.iter().map(|i| i.1)).zip(ch.iter().map(|i| i.0).chain(std::iter::once(b)))
}

/// each intron -> the chains (by index) that hold it
fn by_intron<'a>(chains: impl Iterator<Item = &'a [Iv]>) -> FxHashMap<Iv, Vec<usize>> {
    let mut by: FxHashMap<Iv, Vec<usize>> = FxHashMap::default();
    for (k, ch) in chains.enumerate() {
        for i in ch {
            let v = by.entry(*i).or_default();
            if v.last() != Some(&k) {
                v.push(k);
            }
        }
    }
    by
}

/// every place of the run s inside the longer chain c
fn places<'a>(c: &'a [Iv], s: &'a [Iv]) -> impl Iterator<Item = usize> + 'a {
    (0..c.len() - s.len() + 1).filter(move |&k| c[k..k + s.len()] == *s)
}

type Read = (i64, i64, Vec<Iv>);
type Kept = (Vec<Iv>, i64, i64);

/// FLAIR's first pass (r1640 E4/E5): [(chain, start, end)] kept after collapse_isoforms_precise's end choice and the default
/// subset filter; with mono (unspliced reads) also its single-exon isoforms, chain ()
fn first_pass(reads: &[Read], mono: &[Iv]) -> Vec<Kept> {
    let mut g: IndexMap<&[Iv], Vec<Iv>> = IndexMap::new();
    for (a, b, ch) in reads {
        g.entry(ch).or_default().push((*a, *b));
    }
    let mut iso: IndexMap<&[Iv], Vec<(i64, i64, i64)>> = IndexMap::new(); // chain -> [(start, end, support)]
    for (ch, se) in &g {
        for (a, na) in best_sites(&counter(se.iter().map(|x| x.0)), se.len() as i64, true) {
            for (b, nb) in best_sites(&counter(se.iter().filter(|x| (x.0 - a).abs() <= TOL_WIN).map(|x| x.1)), se.len() as i64, false) {
                iso.entry(ch).or_default().push((a, b, na.max(nb)));
            }
        }
    }
    let by = by_intron(iso.keys().copied());
    let mut keep: Vec<Kept> = Vec::new();
    for (s, ends) in &iso {
        let big: Vec<(usize, usize)> = by[&s[0]].iter().filter(|&&c| iso.get_index(c).unwrap().0.len() > s.len()).flat_map(|&c| places(iso.get_index(c).unwrap().0, s).map(move |k| (c, k))).collect();
        for &(a, b, n) in ends {
            let mut sup = None::<i64>; // the largest support of a longer isoform this one sits inside
            for &(ci, k) in &big {
                let (c, cends) = iso.get_index(ci).unwrap();
                for &(ca, cb, cn) in cends {
                    let lo = if k > 0 { c[k - 1].1 } else { ca };
                    let hi = if k + s.len() < c.len() { c[k + s.len()].0 } else { cb };
                    if a > lo - TOL_WIN || b < hi + TOL_WIN {
                        sup = sup.max(Some(cn));
                    }
                }
            }
            if sup.is_none_or(|m| s.len() >= 3 && n > 3 && n as f64 > 1.2 * m as f64) {
                keep.push((s.to_vec(), a, b));
            }
        }
    }
    if mono.is_empty() {
        return keep;
    }
    let mut mono = mono.to_vec();
    mono.sort();
    let mut groups: Vec<(f64, f64, i64, Vec<Iv>)> = Vec::new(); // mean start, mean end, reads: unspliced reads joined while they start inside the group
    for (a, b) in mono {
        match groups.last_mut() {
            Some(g) if a as f64 <= g.1 && b as f64 <= g.1 + TOL_WIN as f64 => {
                g.2 += 1;
                g.0 += (a as f64 - g.0) / g.2 as f64;
                g.1 += (b as f64 - g.1) / g.2 as f64;
                g.3.push((a, b));
            }
            _ => groups.push((a as f64, b as f64, 1, vec![(a, b)])),
        }
    }
    let mut se = Vec::new();
    for (_, _, n, rs) in &groups {
        let Some(&t) = best_sites(&counter(rs.iter().map(|x| x.0)), *n, true).first() else { continue };
        if let Some(&e) = best_sites(&counter(rs.iter().filter(|x| (x.0 - t.0).abs() <= TOL_WIN).map(|x| x.1)), *n, false).first() {
            if e.0 > t.0 {
                se.push((t.0, e.0, t.1.max(e.1)));
            }
        }
    }
    let (mut bins, mut sbin): (FxHashMap<i64, FxHashSet<Iv>>, FxHashMap<i64, Vec<(i64, i64, i64)>>) = Default::default();
    for (ch, ends) in &iso {
        for &(a, b, _) in ends {
            for (x, y) in exons(a, b, ch) {
                for k in (x - TOL_WIN).div_euclid(1000)..=(y + TOL_WIN).div_euclid(1000) {
                    bins.entry(k).or_default().insert((x, y));
                }
            }
        }
    }
    for &(a, b, n) in &se {
        for k in (a - TOL_WIN).div_euclid(1000)..=(b + TOL_WIN).div_euclid(1000) {
            sbin.entry(k).or_default().push((a, b, n));
        }
    }
    for &(a, b, n) in &se {
        let k = a.div_euclid(1000);
        if bins.get(&k).is_some_and(|v| v.iter().any(|&(x, y)| x - TOL_WIN <= a && b <= y + TOL_WIN)) {
            continue;
        }
        let mut big = sbin.get(&k).into_iter().flatten().filter(|&&(x, y, _)| y - x > b - a && x - TOL_WIN <= a && b <= y + TOL_WIN).map(|x| x.2).peekable();
        if big.peek().is_none() || (n > 3 && big.all(|m| (m as f64 * 1.2) < n as f64)) {
            keep.push((Vec::new(), a, b));
        }
    }
    keep
}

/// The chain-level arm as `firstpass` uses it with RUSTLE_COLLAPSE_ENDS unset: the chains that are no subset of a better supported
/// longer one, each with the median of its reads' starts and ends
fn collapse(reads: &[Read]) -> Vec<Kept> {
    let mut g: IndexMap<&[Iv], (Vec<i64>, Vec<i64>)> = IndexMap::new();
    for (a, b, ch) in reads {
        let e = g.entry(ch).or_default();
        e.0.push(*a);
        e.1.push(*b);
    }
    let med = |v: &[i64]| {
        let mut v = v.to_vec();
        v.sort();
        let n = v.len();
        if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2 } // int(statistics.median(v)), positions are >= 0
    };
    let info: Vec<(&[Iv], i64, i64, i64)> = g.iter().map(|(ch, (s, e))| (*ch, s.len() as i64, med(s), med(e))).collect();
    let by = by_intron(info.iter().map(|x| x.0));
    let mut out = Vec::new();
    for &(s, n, a, b) in &info {
        let mut sup = None::<i64>;
        for &ci in &by[&s[0]] {
            let (c, cn, ca, cb) = info[ci];
            if c.len() <= s.len() {
                continue;
            }
            if let Some(k) = places(c, s).next() {
                let lo = if k > 0 { c[k - 1].1 } else { ca };
                let hi = if k + s.len() < c.len() { c[k + s.len()].0 } else { cb };
                if a > lo - TOL_WIN || b < hi + TOL_WIN {
                    sup = sup.max(Some(cn));
                }
            }
        }
        if !sup.is_some_and(|m| s.len() < 3 || !(n > 3 && n as f64 > 1.2 * m as f64)) {
            out.push((s.to_vec(), a, b));
        }
    }
    out
}

/// collapse firstpass BAM GENOME PREFIX [THREADS] -> PREFIX.fa, PREFIX.tsv (id, contig, chain, start, end, strand);
/// RUSTLE_COLLAPSE_ENDS: 1 = E4, 2 = E5 (+ single-exon candidates), unset or 0 = the chain-level arm's kept chains
pub fn firstpass(bam: &str, fasta: &str, pre: &str, threads: usize) -> Result<()> {
    let fp: i64 = match std::env::var("RUSTLE_COLLAPSE_ENDS") {
        Ok(v) => v.trim().parse().with_context(|| format!("RUSTLE_COLLAPSE_ENDS={v} is not a whole number"))?,
        Err(_) => 0,
    };
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let contigs = super::contigs_of(bam)?;
    // per contig in the header's order: candidate ids and order fixed, so reruns agree
    let kept: Vec<Vec<Kept>> = rustle::pool(threads)?.install(|| {
        contigs.par_iter().map(|(c, n)| -> Result<Vec<Kept>> {
            let (mut reads, mut mono): (Vec<Read>, Vec<Iv>) = Default::default();
            fetch(bam, c, 0, *n as i64, |_, x| {
                if x.flag & 0x904 == 0 {
                    if x.spliced() {
                        reads.push((x.start, x.end, x.chain()));
                    } else {
                        mono.push((x.start, x.end));
                    }
                }
                Ok(())
            })?;
            Ok(if fp == 0 { collapse(&reads) } else { first_pass(&reads, if fp == 2 { &mono } else { &[] }) })
        }).collect::<Result<Vec<_>>>()
    })?;
    let (mut w, mut t, mut i) = (create(&format!("{pre}.fa"))?, create(&format!("{pre}.tsv"))?, 0usize);
    for ((contig, _), out) in contigs.iter().zip(&kept) {
        let get = |a: i64, b: i64| fa.fetch(contig, a, b).ok_or_else(|| anyhow!("{fasta} has no contig {contig}"));
        for (ch, a, b) in out {
            i += 1;
            w.write_all(format!(">{i}\n").as_bytes())?;
            for (x, y) in exons(*a, *b, ch) {
                w.write_all(&get(x, y)?)?;
            }
            w.write_all(b"\n")?;
            let mut m = FxHashSet::default();
            for &(x, y) in ch {
                let mut d = get(x, x + 2)?;
                d.extend(get(y - 2, y)?);
                match &d.to_ascii_uppercase()[..] {
                    b"GTAG" => m.insert('+'),
                    b"CTAC" => m.insert('-'),
                    _ => false,
                };
            }
            let st = if m.len() == 1 { *m.iter().next().unwrap() } else { '.' };
            writeln!(t, "{i}\t{contig}\t{}\t{a}\t{b}\t{st}", ch.iter().map(|(x, y)| format!("{x}-{y}")).collect::<Vec<_>>().join(","))?;
        }
    }
    w.flush()?;
    t.flush()?;
    Ok(())
}

/// re.search(r'\tAS:i:(-?\d+)', line)
fn as_of(l: &str) -> Option<i64> {
    let mut from = 0;
    while let Some(p) = l[from..].find("\tAS:i:") {
        let v = &l[from + p + 6..];
        let n = v.strip_prefix('-').unwrap_or(v).bytes().take_while(u8::is_ascii_digit).count();
        if n > 0 {
            return v[..n + (v.len() - v.trim_start_matches('-').len()).min(1)].parse().ok();
        }
        from += p + 1;
    }
    None
}

/// FLAIR's read assignment (count_sam_transcripts.getbesttranscript, no --stringent): per read, drop alignments with an
/// indel > 25 bp, then best AS, least clipping, shortest transcript, name. -> (reads per transcript, reads, assigned)
fn assign(sam: impl BufRead) -> Result<(FxHashMap<String, i64>, usize, usize)> {
    let (mut tl, mut cnt): (FxHashMap<String, i64>, FxHashMap<String, i64>) = Default::default();
    let (mut cur, mut best, mut reads, mut assigned) = (None::<String>, None::<(i64, i64, i64, String)>, 0, 0);
    for l in sam.lines() {
        let l = l?;
        if l.starts_with('@') {
            if l.starts_with("@SQ") {
                let get = |k: &str| l.trim_end().split('\t').skip(1).filter_map(|x| x.strip_prefix(k)).last().ok_or_else(|| anyhow!("no {k} in {l}"));
                tl.insert(get("SN:")?.to_string(), get("LN:")?.parse()?);
            }
            continue;
        }
        if l.is_empty() {
            bail!("an empty line in the SAM input");
        }
        let f: Vec<&str> = l.splitn(13, '\t').collect();
        if f.len() < 6 {
            bail!("a short SAM line: {l}");
        }
        let flag: u32 = f[1].parse().with_context(|| format!("flag of {l}"))?;
        if cur.as_deref() != Some(f[0]) {
            reads += 1;
            if let Some(b) = best.take() {
                *cnt.entry(b.3).or_default() += 1;
                assigned += 1;
            }
            cur = Some(f[0].to_string());
        }
        if flag & 0x804 != 0 || f[2] == "*" {
            continue;
        }
        let ops = cigar_ops(f[5], b"MIDNSHP=X");
        if ops.iter().any(|&(n, o)| b"IDN".contains(&o) && n > 25) {
            continue;
        }
        let k = (-as_of(&l).with_context(|| format!("no AS on {l}"))?, ops.iter().filter(|o| b"SH".contains(&o.1)).map(|o| o.0).sum(), *tl.get(f[2]).with_context(|| format!("no @SQ line for {}", f[2]))?, f[2].to_string());
        if best.as_ref().is_none_or(|b| k < *b) {
            best = Some(k);
        }
    }
    if let Some(b) = best {
        *cnt.entry(b.3).or_default() += 1;
        assigned += 1;
    }
    Ok((cnt, reads, assigned))
}

type Ids = IndexMap<String, (String, String, i64, i64, Vec<Iv>)>;

/// ids {id: (contig, strand, start, end, chain)}, cnt {id: assigned reads} -> GTF of the isoforms with >= MIN reads
fn gtf_text(ids: &Ids, cnt: &FxHashMap<String, i64>, w: &mut impl Write) -> Result<()> {
    for (i, (c, st, a, b, ch)) in ids {
        let n = cnt.get(i).copied().unwrap_or(0);
        if n < MIN {
            continue;
        }
        let at = format!("gene_id \"FL.{i}\"; transcript_id \"FL.{i}\"; reads \"{n}\";");
        writeln!(w, "{c}\tcollapse\ttranscript\t{}\t{b}\t.\t{st}\t.\t{at}", a + 1)?;
        for (x, y) in exons(*a, *b, ch) {
            writeln!(w, "{c}\tcollapse\texon\t{}\t{y}\t.\t{st}\t.\t{at}", x + 1)?;
        }
    }
    Ok(())
}

/// minimap2 -a ... | rustle collapse gtf PREFIX.tsv OUT.gtf (driver stage collapse, register 1640 E5)
pub fn gtf(tsv: &str, out: &str) -> Result<()> {
    let mut ids: Ids = IndexMap::new();
    for l in rustle::read_text(tsv)?.split('\n').filter(|l| !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 6 {
            bail!("{tsv}: a line without six fields: {l}");
        }
        let mut ch = Vec::new();
        for x in f[2].split(',').filter(|_| !f[2].is_empty()) {
            let (a, b) = x.split_once('-').with_context(|| format!("{tsv}: intron {x:?}"))?;
            ch.push((rustle::int(a)?, rustle::int(b)?));
        }
        ids.insert(f[0].to_string(), (f[1].to_string(), f[5].to_string(), rustle::int(f[3])?, rustle::int(f[4])?, ch));
    }
    let (cnt, reads, assigned) = assign(std::io::stdin().lock())?;
    let mut w = create(out)?;
    gtf_text(&ids, &cnt, &mut w)?;
    w.flush()?;
    println!("reads {reads}; assigned {assigned}; candidates {}; isoforms {}", ids.len(), cnt.values().filter(|n| **n >= MIN).count());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the cases of the script's selftest that the two ported calls reach
    #[test]
    fn the_scripts_selftest_holds() {
        let a: Vec<Iv> = vec![(100, 200), (300, 400), (500, 600), (700, 800)];
        let s: Vec<Iv> = vec![(300, 400), (500, 600)];
        let l: Vec<Iv> = vec![(300, 400), (500, 600), (700, 800)];
        let rd = |v: &[(i64, i64, &Vec<Iv>, usize)]| v.iter().flat_map(|&(x, y, c, n)| std::iter::repeat_n((x, y, c.clone()), n)).collect::<Vec<Read>>();
        let chains = |mut v: Vec<Kept>| { v.sort(); v.into_iter().map(|x| x.0).collect::<Vec<_>>() };
        assert_eq!(best_sites(&[(100, 5), (120, 1), (900, 4)], 10, true), [(100, 5), (900, 4)]);
        assert_eq!(best_sites(&[(100, 5), (900, 3)], 8, true), [(100, 5)]); // a second site needs 4 reads on it
        let fp = first_pass(&rd(&[(0, 900, &a, 5), (250, 900, &l, 5), (250, 650, &s, 9)]), &[]);
        assert_eq!(chains(fp), [a.clone()]); // L: 5 is not > 1.2 x 5; S: < 4 exons
        assert_eq!(chains(first_pass(&rd(&[(0, 900, &a, 1), (250, 900, &l, 5)]), &[])), [a.clone(), l.clone()]);
        let mut fp = first_pass(&rd(&[(0, 900, &a, 1)]), &[(520, 590), (5000, 5600), (5000, 5600), (5010, 5300)]);
        fp.sort();
        assert_eq!(fp, [(vec![], 5000, 5600), (a.clone(), 0, 900)]); // inside an exon: dropped; the other group: one isoform
        // collapse: S (3 exons) is a subset and dropped; L (4 exons, 5 reads > 3 and > 1.2 x 1) is kept; 5 is not > 1.2 x 5
        assert_eq!(chains(collapse(&rd(&[(0, 900, &a, 1), (250, 650, &s, 2), (250, 900, &l, 5)]))), [a.clone(), l.clone()]);
        assert_eq!(chains(collapse(&rd(&[(0, 900, &a, 5), (250, 900, &l, 5)]))), [a.clone()]);

        let mut sam = String::from("@SQ\tSN:1\tLN:900\n@SQ\tSN:2\tLN:500\n");
        for (q, fl, t, cg, sc) in [("r1", 0, "1", "100M", 90), ("r1", 256, "2", "100M", 90), ("r2", 0, "1", "50M30D50M", 99), ("r2", 256, "2", "100M", 80), ("r3", 4, "*", "*", 0), ("r4", 0, "1", "100M", 70), ("r4", 256, "2", "90M10S", 70)] {
            sam += &format!("{q}\t{fl}\t{t}\t1\t0\t{cg}\t*\t0\t0\t*\t*\tAS:i:{sc}\n");
        }
        // r1 tie -> shorter transcript; r2 long deletion dropped on 1; r4 tie -> less clipping
        let (c, n, got) = assign(sam.as_bytes()).unwrap();
        assert_eq!((c["2"], c["1"], n, got), (2, 1, 4, 3));
        assert_eq!((as_of("x\tAS:i:-12\tNM:i:3"), as_of("x\tAS:i:x\tAS:i:7"), as_of("x\tNM:i:3")), (Some(-12), Some(7), None));
        let ids: Ids = [("7", ("c", "+", 0, 900, a.clone())), ("8", ("c", ".", 5000, 5600, vec![])), ("9", ("c", "-", 0, 900, l.clone()))].into_iter().map(|(i, (c, s, x, y, ch))| (i.to_string(), (c.to_string(), s.to_string(), x, y, ch))).collect();
        let cnt: FxHashMap<String, i64> = [("7", 3), ("8", 4), ("9", 2)].into_iter().map(|(k, v)| (k.to_string(), v)).collect();
        let mut buf = Vec::new();
        gtf_text(&ids, &cnt, &mut buf).unwrap();
        let g: Vec<String> = String::from_utf8(buf).unwrap().lines().map(str::to_string).collect();
        let f = |i: usize| g[i].split('\t').map(str::to_string).collect::<Vec<_>>();
        assert!(g.len() == 8 && f(0)[..8] == ["c", "collapse", "transcript", "1", "900", ".", "+", "."] && f(1)[3..5] == ["1", "100"] && f(5)[3..5] == ["801", "900"] && f(6)[2..5] == ["transcript", "5001", "5600"] && f(7)[2] == "exon", "{g:?}"); // 3-read floor drops 9
    }

    /// values of the project Python's sum() (3.12.15) on mixed whole numbers and floats
    #[test]
    fn py_sum_is_pythons_compensated_sum() {
        let w = |s: i64, sites: &[Iv]| py_sum(sites.iter().map(|&(t, m)| if s == t { Err(m) } else { Ok((100 - (s - t).abs()) as f64 / 100.0 * m as f64) }));
        assert_eq!(py_sum([Ok(0.37 * 5.0), Ok(0.11 * 3.0), Ok(0.93 * 7.0), Ok(1e-9), Ok(0.63)].into_iter()), 9.320000001);
        assert_ne!(0.37 * 5.0 + 0.11 * 3.0 + 0.93 * 7.0 + 1e-9 + 0.63, 9.320000001); // the plain sum differs
        assert_eq!(w(100, &[(100, 5), (120, 1), (130, 2)]), 7.199999999999999);
        let s = [(100, 5), (137, 3), (111, 7), (163, 2), (101, 9)];
        assert_eq!((w(100, &s), w(137, &s), w(111, &s)), (22.77, 18.57, 22.73));
        assert_eq!(py_sum([Err(3), Err(4)].into_iter()), 7.0);
    }
}

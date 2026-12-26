//! tools/member_discovery.py in Rust, same bytes (register 2570; driver stage `members`): the places every expressed
//! locus's reads also align to. A read's source = the locus of its primary record; a hit = a secondary record off the
//! source past the thresholds; hits whose aligned blocks overlap on one strand form a place.
use super::eq_classes::load_meta;
use super::{contigs_of, each_record, lines, load_loci, locus_of, parse, windows, Iv, Loci, OUTSIDE};
use anyhow::{Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::BufRead as _;

pub struct Args<'a> {
    pub gtf: &'a str,
    pub bam: &'a str,
    pub out: &'a str,
    pub min_reads: usize,
    pub min_bases: i64,
    pub min_ratio: f64,
    pub merge: i64,
    pub as_table: Option<&'a str>,
    pub exclude: Option<&'a str>,
    pub repeats: Option<&'a str>,
    pub max_repeat: f64,
    pub neighbour_bp: i64,
    pub threads: usize,
}

/// a secondary record off its read's source locus; blocks 0-based half-open, joined when closer than 20
struct Hit {
    strand: &'static str,
    start: i64,
    read: Vec<u8>,
    src: u32,
    bases: i64,
    ratio: f64,
    locus: u32,
    blocks: Vec<Iv>,
}

/// a place x source row of the table, with the blocks of the place's best hit
struct Row {
    start: i64,
    end: i64,
    strand: &'static str,
    src: u32,
    reads: usize,
    best: f64,
    median: f64,
    max_bases: i64,
    locus: u32,
    fp: Vec<Iv>,
    blocks: Vec<Iv>,
}

/// the hits of one contig -> places [(strand, hit indices)]: two hits are in one place when an aligned BLOCK of one
/// overlaps (or lies within `merge` of) a block of the other; spans are not used, an intron joins nothing
fn places(hits: &[Hit], merge: i64) -> Vec<(&'static str, Vec<usize>)> {
    use rustle::uf_find as find;
    let mut by: IndexMap<&str, Vec<(i64, i64, usize)>> = IndexMap::new();
    for (i, h) in hits.iter().enumerate() {
        by.entry(h.strand).or_default().extend(h.blocks.iter().map(|b| (b.0, b.1, i)));
    }
    let mut parent: Vec<usize> = (0..hits.len()).collect();
    for v in by.values_mut() {
        v.sort_unstable();
        let (mut ce, mut ci) = (v[0].1, v[0].2);
        for &(a, b, i) in &v[1..] {
            if a < ce + merge + (merge != 0) as i64 {
                let (x, y) = (find(&mut parent, i), find(&mut parent, ci));
                parent[x] = y;
                ce = ce.max(b);
            } else {
                (ce, ci) = (b, i);
            }
        }
    }
    let mut comp: IndexMap<usize, Vec<usize>> = IndexMap::new();
    for i in 0..hits.len() {
        comp.entry(find(&mut parent, i)).or_default().push(i);
    }
    let mut out: Vec<(&'static str, Vec<usize>)> = comp.into_values().map(|v| (hits[v[0]].strand, v)).collect();
    out.sort_by_key(|(s, v)| (*s, v.iter().map(|i| hits[*i].start).min().unwrap())); // stable: equal places by their first hit
    out
}

fn footprint(hits: &[Hit], idx: &[usize]) -> Vec<Iv> {
    let mut b: Vec<Iv> = idx.iter().flat_map(|i| hits[*i].blocks.iter().copied()).collect();
    b.sort_unstable();
    let mut o: Vec<Iv> = Vec::new();
    for (x, y) in b {
        match o.last_mut() {
            Some(l) if x <= l.1 => l.1 = l.1.max(y),
            _ => o.push((x, y)),
        }
    }
    o
}

/// the place x source rows of one contig's hits (every hit has passed the thresholds)
fn candidates(hits: &[Hit], names: &[String], min_reads: usize, merge: i64) -> Vec<Row> {
    let mut rows = Vec::new();
    for (strand, idx) in places(hits, merge) {
        let mut by: BTreeMap<&str, (u32, IndexMap<&[u8], f64>, i64)> = BTreeMap::new(); // source -> its reads' best ratio, most bases
        let mut loc: IndexMap<u32, usize> = IndexMap::new();
        for h in idx.iter().map(|i| &hits[*i]) {
            let e = by.entry(names[h.src as usize].as_str()).or_insert_with(|| (h.src, IndexMap::new(), 0));
            let r = e.1.entry(h.read.as_slice()).or_insert(0.0);
            if h.ratio > *r {
                *r = h.ratio;
            }
            e.2 = e.2.max(h.bases);
            if h.locus != OUTSIDE {
                *loc.entry(h.locus).or_default() += 1;
            }
        }
        // the assembled locus most of its hits lie on (the first of equals)
        let locus = loc.iter().fold((OUTSIDE, 0), |m, (g, n)| if *n > m.1 { (*g, *n) } else { m }).0;
        let fp = footprint(hits, &idx);
        let key = |i: usize| (hits[i].ratio * hits[i].bases as f64, -hits[i].start);
        let bi = idx.iter().copied().fold(idx[0], |m, i| if key(i) > key(m) { i } else { m });
        for (src, rd, mb) in by.into_values().filter(|x| x.1.len() >= min_reads) {
            let mut v: Vec<f64> = rd.values().copied().collect();
            v.sort_by(|a, b| a.total_cmp(b));
            let median = if v.len() % 2 == 1 { v[v.len() / 2] } else { (v[v.len() / 2 - 1] + v[v.len() / 2]) / 2.0 };
            rows.push(Row { start: fp[0].0, end: fp[fp.len() - 1].1, strand, src, reads: v.len(), best: v[v.len() - 1], median, max_bases: mb, locus, fp: fp.clone(), blocks: hits[bi].blocks.clone() });
        }
    }
    rows
}

/// -> {chrom: (starts, ends)} of the BED's intervals, merged and sorted
fn read_bed(path: &str) -> Result<HashMap<String, (Vec<i64>, Vec<i64>)>> {
    let mut iv: HashMap<String, Vec<Iv>> = HashMap::new();
    for l in lines(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() >= 3 && !f[1].is_empty() && f[1].bytes().all(|b| b.is_ascii_digit()) {
            iv.entry(f[0].to_string()).or_default().push((rustle::int(f[1])?, rustle::int(f[2])?));
        }
    }
    Ok(iv
        .into_iter()
        .map(|(c, mut v)| {
            v.sort_unstable();
            let mut m: Vec<Iv> = Vec::new();
            for (x, y) in v {
                match m.last_mut() {
                    Some(l) if x <= l.1 => l.1 = l.1.max(y),
                    _ => m.push((x, y)),
                }
            }
            (c, (m.iter().map(|x| x.0).collect(), m.iter().map(|x| x.1).collect()))
        })
        .collect())
}

/// share of the bases of `blocks` inside (starts, ends) of read_bed
fn inside(blocks: &[Iv], bed: Option<&(Vec<i64>, Vec<i64>)>) -> f64 {
    let Some((st, en)) = bed else { return 0.0 };
    let mut n = 0;
    for &(a, b) in blocks {
        let mut k = st.partition_point(|x| *x <= a).saturating_sub(1);
        while k < st.len() && st[k] < b {
            n += (b.min(en[k]) - a.max(st[k])).max(0);
            k += 1;
        }
    }
    n as f64 / blocks.iter().map(|b| b.1 - b.0).sum::<i64>().max(1) as f64
}

/// a place (chrom, start, end) lies on the contig of its source locus (chrom, start, end) within bp of it
fn neighbour(chrom: &str, start: i64, end: i64, src: Option<(&str, i64, i64)>, bp: i64) -> bool {
    bp != 0 && src.is_some_and(|s| s.0 == chrom && (start - s.2).max(s.1 - end) <= bp)
}

/// the score of a record, when it has one
fn score(rec: &noodles_bam::Record) -> Result<Option<i64>> {
    Ok(rec.data().get(b"AS").transpose()?.and_then(|v| v.as_int()))
}

pub fn member_discovery(a: &Args) -> Result<()> {
    let loci: Loci = load_loci(a.gtf)?;
    let meta = load_meta(a.gtf)?;
    let by_junctions = std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0");
    let excl = a.exclude.map(read_bed).transpose()?.unwrap_or_default();
    // --exclude BED: records that start inside an interval are not read
    let skip = |c: &str, start: i64| excl.get(c).is_some_and(|(st, en)| { let i = st.partition_point(|x| *x <= start); i > 0 && start < en[i - 1] });
    // the score table gives each read's best AS; its header records the BAM's size (the scores of another BAM give wrong
    // ratios without any error)
    let mut table: Option<HashMap<Vec<u8>, i64>> = None;
    if let Some(t) = a.as_table {
        let (mut best, size) = (HashMap::new(), std::fs::metadata(a.bam).with_context(|| format!("stat {}", a.bam))?.len());
        for l in lines(t)?.lines() {
            let l = l?;
            if l.starts_with('#') {
                if let Some(n) = l.split("\tbam_bytes=").nth(1).map(|x| x.chars().take_while(|c| c.is_ascii_digit()).collect::<String>()).filter(|n| !n.is_empty()) {
                    if n.parse::<u64>().ok() != Some(size) {
                        eprintln!("member_discovery: {t} was made from a BAM of {n} bytes; {} has {size}", a.bam);
                        std::process::exit(1);
                    }
                }
            } else {
                // the script splits the raw line: a score that ends the line carries the line end and counts as 0
                let mut f = l.splitn(3, '\t');
                let (q, s, more) = (f.next().unwrap(), f.next().with_context(|| format!("{t}: a line with one field"))?, f.next().is_some());
                let digits = s.trim_start_matches('-');
                best.insert(q.as_bytes().to_vec(), if more && !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()) { rustle::int(s)? } else { 0 });
            }
        }
        table = Some(best);
    }
    let contigs = contigs_of(a.bam)?;
    let wins = windows(a.bam, &contigs, 20_000_000);
    let pool = rustle::pool(a.threads)?;
    // pass 1: the locus of every primary record (the read's source) and, without a score table, each read's best AS
    type First = (Vec<(Vec<u8>, u32)>, HashMap<Vec<u8>, i64>);
    let need = table.is_none();
    let first = |&(c, lo, hi): &(&str, u64, u64)| -> Result<First> {
        let (mut src, mut best): First = Default::default();
        each_record(a.bam, c, lo, hi, |rec, start| {
            let fl = rec.flags();
            if fl.is_unmapped() || fl.is_supplementary() || (!need && fl.is_secondary()) || skip(c, start) {
                return Ok(());
            }
            let Some(s) = score(rec)? else { return Ok(()) };
            let q: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
            if need && s > best.get(q).copied().unwrap_or(0) {
                best.insert(q.to_vec(), s);
            }
            if !fl.is_secondary() {
                let g = parse(rec)?.map_or(OUTSIDE, |r| locus_of(&loci, c, &r, by_junctions));
                if g != OUTSIDE {
                    src.push((q.to_vec(), g));
                }
            }
            Ok(())
        })?;
        Ok((src, best))
    };
    let parts: Vec<First> = pool.install(|| wins.par_iter().map(first).collect::<Result<_>>())?;
    let mut src: HashMap<Vec<u8>, u32> = HashMap::new();
    let mut best = table.unwrap_or_default();
    for (s, b) in parts {
        src.extend(s);
        for (q, v) in b {
            let e = best.entry(q).or_insert(0);
            *e = v.max(*e);
        }
    }
    // pass 2: the secondary records of reads with a source, off that source, that pass the thresholds
    let second = |&(c, lo, hi): &(&str, u64, u64)| -> Result<Vec<Hit>> {
        let mut hits = Vec::new();
        each_record(a.bam, c, lo, hi, |rec, start| {
            let fl = rec.flags();
            if !fl.is_secondary() || fl.is_unmapped() || fl.is_supplementary() || skip(c, start) {
                return Ok(());
            }
            let q: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
            let (Some(&source), Some(s)) = (src.get(q), score(rec)?) else { return Ok(()) };
            let b = best.get(q).copied().unwrap_or(0);
            if b <= 0 {
                return Ok(());
            }
            let ratio = s as f64 / b as f64;
            if ratio < a.min_ratio {
                return Ok(());
            }
            let Some(r) = parse(rec)? else { return Ok(()) };
            let g = locus_of(&loci, c, &r, by_junctions);
            let bases: i64 = r.blocks.iter().map(|b| b.1 - b.0 + 1).sum();
            if g == source || bases < a.min_bases {
                return Ok(());
            }
            let mut m: Vec<Iv> = Vec::new();
            for &(x, y) in &r.blocks {
                match m.last_mut() {
                    Some(l) if x - 1 - l.1 < 20 => l.1 = y,
                    _ => m.push((x - 1, y)),
                }
            }
            hits.push(Hit { strand: r.strand, start, read: q.to_vec(), src: source, bases, ratio, locus: g, blocks: m });
            Ok(())
        })?;
        Ok(hits)
    };
    let parts: Vec<Vec<Hit>> = pool.install(|| wins.par_iter().map(second).collect::<Result<_>>())?;
    let nh: usize = parts.iter().map(Vec::len).sum();
    // the places of a contig are built from all its hits
    let mut per: IndexMap<&str, Vec<Hit>> = contigs.iter().map(|c| (c.0.as_str(), Vec::new())).collect();
    for (w, h) in wins.iter().zip(parts) {
        per[w.0].extend(h);
    }
    let per: Vec<(&str, Vec<Hit>)> = per.into_iter().collect();
    let mut rows: Vec<(&str, Row, f64)> = pool.install(|| per.par_iter().map(|(c, h)| candidates(h, &loci.names, a.min_reads, a.merge).into_iter().map(|r| (*c, r, 0.0)).collect::<Vec<_>>()).collect::<Vec<_>>()).into_iter().flatten().collect();
    let mut nrep = 0;
    if let Some(p) = a.repeats {
        let rp = read_bed(p)?;
        rows.iter_mut().for_each(|x| x.2 = inside(&x.1.fp, rp.get(x.0)));
        nrep = rows.len();
        rows.retain(|(c, r, share)| *share < a.max_repeat || neighbour(c, r.start, r.end, meta.get(&loci.names[r.src as usize]).map(|m| (m.chrom.as_str(), m.start, m.end)), a.neighbour_bp));
        nrep -= rows.len();
    }
    let mut tsv = format!("place\tchrom\tstart\tend\tstrand\tsource\treads\tbest_ratio\tmedian_ratio\tmax_bases\tlocus\tfootprint_bp\tfootprint{}\n", if a.repeats.is_some() { "\trepeat_share" } else { "" });
    for (c, r, share) in &rows {
        write!(tsv, "M_{c}_{}_{}\t{c}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{}\t{}\t{}", r.start, r.strand, r.start, r.end, r.strand, loci.names[r.src as usize], r.reads, r.best, r.median, r.max_bases, if r.locus == OUTSIDE { "." } else { loci.name(r.locus) }, r.fp.iter().map(|b| b.1 - b.0).sum::<i64>(), r.fp.iter().take(400).map(|b| format!("{}-{}", b.0, b.1)).collect::<Vec<_>>().join(","))?;
        if a.repeats.is_some() {
            write!(tsv, "\t{share:.3}")?;
        }
        tsv.push('\n');
    }
    std::fs::write(format!("{}.members.tsv", a.out), tsv).with_context(|| format!("write {}.members.tsv", a.out))?;
    // one model per place that is no assembled locus: the blocks of its best hit, with every source of the place
    let mut sources: HashMap<(&str, i64, &str), BTreeSet<&str>> = HashMap::new();
    rows.iter().for_each(|(c, r, _)| { sources.entry((c, r.start, r.strand)).or_default().insert(&loci.names[r.src as usize]); });
    let (mut done, mut on_one, mut gtf) = (HashSet::new(), HashSet::new(), String::new());
    for (c, r, _) in &rows {
        let k = (*c, r.start, r.strand);
        if r.locus != OUTSIDE {
            on_one.insert(k);
        } else if done.insert(k) {
            let at = format!("gene_id \"M_{c}_{}_{}\"; transcript_id \"M_{c}_{0}_{1}.1\"; copies_status \"member_candidate\"; sources \"{}\"; reads \"{}\"; best_ratio \"{:.3}\";", r.start, r.strand, sources[&k].iter().copied().collect::<Vec<_>>().join(","), r.reads, r.best);
            writeln!(gtf, "{c}\tmember_discovery\ttranscript\t{}\t{}\t.\t{}\t.\t{at}", r.blocks[0].0 + 1, r.blocks[r.blocks.len() - 1].1, r.strand)?;
            for b in &r.blocks {
                writeln!(gtf, "{c}\tmember_discovery\texon\t{}\t{}\t.\t{}\t.\t{at}", b.0 + 1, b.1, r.strand)?;
            }
        }
    }
    std::fs::write(format!("{}.members.gtf", a.out), gtf).with_context(|| format!("write {}.members.gtf", a.out))?;
    if let Some(p) = a.repeats {
        // shortcut: {:?} is Python's repr for the values this switch takes (0.5, 2.0); below 1e-5 the two differ, in a log line
        println!("member_discovery: {nrep} rows left out, repeat share >= {:?} and not within {} bp of their source ({p})", a.max_repeat, a.neighbour_bp);
    }
    println!("member_discovery: {} reads with a source locus, {nh} secondary hits off it past the thresholds, {} place x source rows ({} places on no assembled locus, {} on one) -> {}.members.tsv, .members.gtf", src.len(), rows.len(), done.len(), on_one.len(), a.out);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn places_candidates_and_the_repeat_filter_follow_the_script() {
        // the cases of tools/member_discovery.py --selftest
        let dir = std::env::temp_dir().join(format!("member_discovery_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bed = dir.join("r.bed");
        std::fs::write(&bed, "c\t100\t200\nc\t150\t300\nc\t900\t950\n").unwrap();
        let b = read_bed(bed.to_str().unwrap()).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(b["c"], (vec![100, 900], vec![300, 950]));
        assert_eq!((inside(&[(0, 200), (250, 350)], b.get("c")), inside(&[(0, 10)], None)), (0.5, 0.0));
        let m = Some(("c", 100, 4000));
        assert!(neighbour("c", 5000, 6000, m, 1000) && !neighbour("c", 5001, 6000, m, 1000) && !neighbour("d", 5000, 6000, m, 1000));
        assert!(neighbour("c", 10, 90, m, 1000) && !neighbour("c", 5000, 6000, None, 1000) && !neighbour("c", 5000, 6000, m, 0));
        let names: Vec<String> = ["A", "B", "L9"].iter().map(|s| s.to_string()).collect();
        let h = |strand, start, read: &str, src, bases, ratio, locus, blocks: &[Iv]| Hit { strand, start, read: read.as_bytes().to_vec(), src, bases, ratio, locus, blocks: blocks.to_vec() };
        let hits = || vec![
            h("+", 100, "r1", 0, 300, 0.9, OUTSIDE, &[(100, 400)]), h("+", 150, "r2", 0, 350, 0.6, OUTSIDE, &[(150, 300), (8800, 9000)]),
            h("+", 5000, "r3", 0, 300, 0.9, OUTSIDE, &[(5000, 5300)]), // inside r2's intron: NOT joined to it
            h("-", 120, "r4", 0, 260, 0.9, OUTSIDE, &[(120, 380)]), h("+", 8900, "r5", 1, 200, 0.4, 2, &[(8900, 9100)]),
            h("+", 8950, "r6", 1, 80, 0.9, 2, &[(8950, 9200)]), h("+", 9050, "r7", 1, 250, 0.5, 2, &[(9050, 9300)]),
        ];
        let mut p: Vec<Vec<usize>> = places(&hits(), 0).into_iter().map(|x| x.1).collect();
        p.sort();
        assert_eq!(p, vec![vec![0, 1, 4, 5, 6], vec![2], vec![3]]);
        // the script drops r6 (80 bases) before the places are built
        let pass = |min_ratio: f64| hits().into_iter().filter(|x| x.bases >= 100 && x.ratio >= min_ratio).collect::<Vec<_>>();
        let short = |r: &Row| (r.start, r.end, r.strand, r.src, r.reads, r.best, r.median, r.max_bases, r.locus);
        let r = candidates(&pass(0.0), &names, 2, 0);
        assert_eq!(r.iter().map(short).collect::<Vec<_>>(), vec![(100, 9300, "+", 0, 2, 0.9, 0.75, 350, 2), (100, 9300, "+", 1, 2, 0.5, 0.45, 250, 2)]);
        assert_eq!(r[0].fp, vec![(100, 400), (8800, 9300)]);
        assert_eq!(footprint(&hits(), &[2]), vec![(5000, 5300)]);
        let r = candidates(&pass(0.5), &names, 2, 0);
        assert_eq!(r.iter().map(short).collect::<Vec<_>>(), vec![(100, 9000, "+", 0, 2, 0.9, 0.75, 350, OUTSIDE)]);
        assert!(candidates(&pass(0.0), &names, 3, 0).is_empty());
        let no_r2: Vec<Hit> = pass(0.0).into_iter().filter(|x| x.read != b"r2").collect();
        let mut r: Vec<(i64, i64, u32)> = candidates(&no_r2, &names, 1, 0).iter().map(|x| (x.start, x.end, x.src)).collect();
        r.sort();
        assert_eq!(r, vec![(100, 400, 0), (120, 380, 0), (5000, 5300, 0), (8900, 9300, 1)]);
    }
}

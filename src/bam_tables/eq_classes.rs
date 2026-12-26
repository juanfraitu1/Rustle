//! `rustle eq-classes` = tools/eq_classes.py on minimap2's ms: reads tied between loci, per-locus count ranges and
//! tie groups in two bands; with --famwise also the two tables of the family-transcript layer.
//! `rustle famwise` = tools/famwise.py: that layer, from the tables alone.
//! Same bytes as the scripts, which stay as the libraries other scripts import; what the tables mean is written there.
//! Not here: `--score AS` (no driver stage asks for it; the script still does it).
use super::{contigs_of, each_record, em_weighted, int, lines, load_loci, locus_of, parse, windows, Iv, Loci, OUTSIDE};
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::{put_file as put, quoted};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead as _, Read as _};

const FW_WINDOW: f64 = 20.0; // the reads table keeps records this close to the molecule's best

/// The wide band: scores within `window` of the best, or >= `ratio` x the best.
#[derive(Clone, Copy)]
pub struct Band {
    pub window: f64,
    pub ratio: Option<f64>,
}

impl Band {
    /// lowest score the band admits, given the read's best
    pub fn floor(&self, best: i64) -> f64 {
        self.ratio.map_or(best as f64 - self.window, |r| r * best as f64)
    }
    /// the band in the words of the scripts' summary lines
    pub fn words(&self) -> String {
        self.ratio.map_or(format!(" (within {} of best)", self.window), |r| format!(" (>= {r:?} x best)"))
    }
}

/// read -> (best ms, second, the primary's; None = the BAM holds only secondaries of the molecule)
pub type Ties = HashMap<Vec<u8>, (i64, i64, Option<i64>)>;

/// eq_classes.load_ties: the reads a second record can tie (second >= floor(best)) or whose primary is not their best record.
pub fn load_ties(tab: &str, band: Band) -> Result<Ties> {
    let mut out = HashMap::new();
    for l in lines(tab)?.lines() {
        let l = l?;
        if l.starts_with('#') || l.is_empty() {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 8, "eq_classes: {tab} has no ms columns ({} fields); rebuild it with as_table", f.len());
        let (b, s, p) = (int(f[6])?, int(f[7])?, if f[8] == "NA" { None } else { Some(int(f[8])?) });
        if b > 0 && (s as f64 >= band.floor(b) || p.map_or(true, |p| p < b)) {
            out.insert(f[0].as_bytes().to_vec(), (b, s, p));
        }
    }
    Ok(out)
}

pub struct Meta {
    pub(super) chrom: String,
    pub(super) start: i64,
    pub(super) end: i64,
    pub(super) strand: String,
    name: String,
}

/// Per locus (gene_id with exon lines): contig and strand of its last exon line, span, the commonest ref_gene_name of its
/// transcript lines (the first of equals) or `.`.
pub(super) fn load_meta(gtf: &str) -> Result<HashMap<String, Meta>> {
    let mut meta: HashMap<String, Meta> = HashMap::new();
    let mut names: HashMap<String, IndexMap<String, u64>> = HashMap::new();
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || (f[2] != "exon" && f[2] != "transcript") {
            continue;
        }
        let g = quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: a line without gene_id: {l}"))?;
        if f[2] == "transcript" {
            if let Some(n) = quoted(f[8], "ref_gene_name \"") {
                *names.entry(g.to_string()).or_default().entry(n.to_string()).or_default() += 1;
            }
        } else {
            let (s, e) = (int(f[3])?, int(f[4])?);
            let m = meta.entry(g.to_string()).or_insert_with(|| Meta { chrom: String::new(), start: s, end: e, strand: String::new(), name: ".".to_string() });
            (m.start, m.end) = (m.start.min(s), m.end.max(e));
            (m.chrom, m.strand) = (f[0].to_string(), f[6].to_string());
        }
    }
    for (g, c) in names {
        if let Some(m) = meta.get_mut(&g) {
            let mut most = 0;
            for (n, k) in c {
                if k > most {
                    (most, m.name) = (k, n);
                }
            }
        }
    }
    Ok(meta)
}

type Nodes = HashMap<String, HashMap<Vec<Iv>, String>>;

/// famwise.load_nodes: per locus, intron chain -> node (the smallest id of its multi-exon transcripts with that chain);
/// node -> those transcripts, sorted.
fn load_nodes(gtf: &str) -> Result<(Nodes, HashMap<String, Vec<String>>)> {
    let mut ex: HashMap<(String, String), Vec<Iv>> = HashMap::new();
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let id = |k: &str| quoted(f[8], k).map(str::to_string).with_context(|| format!("{gtf}: an exon line without {k}: {l}"));
            ex.entry((id("gene_id \"")?, id("transcript_id \"")?)).or_default().push((int(f[3])?, int(f[4])?));
        }
    }
    let mut by: HashMap<(String, Vec<Iv>), Vec<String>> = HashMap::new();
    for ((g, t), mut e) in ex {
        if e.len() > 1 {
            e.sort_unstable();
            by.entry((g, rustle::introns_of(&e).collect())).or_default().push(t);
        }
    }
    let (mut nodes, mut tx) = (Nodes::new(), HashMap::new());
    for ((g, c), mut ts) in by {
        ts.sort_unstable();
        nodes.entry(g).or_default().insert(c, ts[0].clone());
        tx.insert(ts[0].clone(), ts);
    }
    Ok((nodes, tx))
}

/// famwise.member_of: where a record sits in its locus; `chain` = its introns as (exon end, next exon start).
fn member_of<'a>(g: u32, chain: &[Iv], nodes: &'a [HashMap<Vec<Iv>, String>]) -> &'a str {
    if g == OUTSIDE {
        "."
    } else if chain.is_empty() {
        "U"
    } else {
        nodes[g as usize].get(chain).map_or("other", String::as_str)
    }
}

type Fam<'a> = (&'a str, i64, Option<i64>, Option<i64>, bool); // member, gap to the best, ms, AS, primary
struct Hit<'a> {
    name: Vec<u8>,
    g: u32,
    exact: bool,
    wide: bool,
    fam: Option<Fam<'a>>,
}
/// reads without a tie per locus, the records of the tied reads in file order, the untied per (locus, member)
type Part<'a> = (HashMap<u32, u64>, Vec<Hit<'a>>, HashMap<(u32, &'a str), u64>);

struct Scan<'a> {
    bam: &'a str,
    loci: &'a Loci,
    ties: &'a Ties,
    floor: Band, // records under it are not read
    wide: Band,
    nodes: Option<&'a [HashMap<Vec<Iv>, String>]>,
    by_junctions: bool,
}

fn scan<'a>(s: &Scan<'a>, (contig, lo, hi): (&str, u64, u64)) -> Result<Part<'a>> {
    let (mut placed, mut hits, mut members): Part = Default::default();
    each_record(s.bam, contig, lo, hi, |rec, _| {
        let name: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
        let best = s.ties.get(name).map(|t| t.0);
        if best.is_none() && rec.flags().is_secondary() {
            return Ok(()); // dropped before their CIGAR is read
        }
        let Some(r) = parse(rec)? else { return Ok(()) };
        let ms = || r.ms.with_context(|| format!("a record of {} has no ms tag", String::from_utf8_lossy(name)));
        match best {
            None if r.secondary => return Ok(()),
            Some(b) if r.secondary && (ms()? as f64) < s.floor.floor(b) => return Ok(()),
            _ => {}
        }
        let g = locus_of(s.loci, contig, &r, s.by_junctions);
        let m = s.nodes.map(|n| member_of(g, &r.junctions, n));
        let Some(b) = best else {
            *placed.entry(g).or_default() += 1;
            if let Some(m) = m {
                *members.entry((g, m)).or_default() += 1;
            }
            return Ok(());
        };
        let prim = !r.secondary;
        let (mut wide, mut fam) = (true, None);
        if let Some(m) = m {
            let a = match rec.data().get(b"AS") {
                Some(v) => Some(v?.as_int().context("the AS tag is not a whole number")?),
                None => None,
            };
            wide = prim || ms()? as f64 >= s.wide.floor(b);
            fam = Some((m, b - ms()?, r.ms, a, prim));
        }
        hits.push(Hit { name: name.to_vec(), g, exact: prim || ms()? == b, wide, fam });
        Ok(())
    })?;
    Ok((placed, hits, members))
}

use rustle::uf_find as find;

/// Loci whose exon bases lie mostly (>= half) inside the BED's elements (gtf_exclude_bed.load_bed / covered).
fn repeat_loci(loci: &Loci, bed: &str) -> Result<HashSet<String>> {
    let mut raw: HashMap<String, Vec<Iv>> = HashMap::new();
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    for l in lines(bed)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() >= 3 && digits(f[1]) && digits(f[2].trim()) {
            raw.entry(f[0].to_string()).or_default().push((int(f[1])? + 1, int(f[2])?));
        }
    }
    for v in raw.values_mut() {
        v.sort_unstable();
        let mut m: Vec<Iv> = Vec::new(); // nested elements must not count a base twice
        for &(s, e) in v.iter() {
            match m.last_mut() {
                Some(l) if s <= l.1 + 1 => l.1 = l.1.max(e),
                _ => m.push((s, e)),
            }
        }
        *v = m;
    }
    let (mut cov, mut size) = (vec![0i64; loci.names.len()], vec![0i64; loci.names.len()]);
    for (c, ivs) in loci.gex.iter().flat_map(|(c, m)| m.values().map(move |v| (c, &v.0))) {
        for &(s, e, g) in ivs {
            size[g as usize] += e - s + 1;
            let Some(m) = raw.get(c) else { continue };
            let mut i = m.partition_point(|x| x.0 <= s).saturating_sub(1);
            while i < m.len() && m[i].0 <= e {
                cov[g as usize] += (e.min(m[i].1) - s.max(m[i].0) + 1).max(0);
                i += 1;
            }
        }
    }
    Ok((0..cov.len()).filter(|g| cov[*g] > 0 && cov[*g] as f64 >= 0.5 * size[*g] as f64).map(|g| loci.names[g].clone()).collect())
}

/// eq_classes.summarise. placed {locus: reads}, classes = (loci sorted by name, reads) in the order first seen (the EM adds
/// in that order). -> the rows of the loci with a read: locus, chrom, start, end, strand, name, label, placed, max, em,
/// group, group_loci, group_chroms, group_placed; the class lines `reads size loci group`.
pub(super) fn summarise(placed: &HashMap<String, i64>, classes: &[(Vec<&str>, u64)], meta: &HashMap<String, Meta>, repeat: &HashSet<String>) -> Result<(Vec<Vec<String>>, Vec<String>)> {
    // tie groups: loci joined by a class of two or more reads; `outside` and repeats link nothing
    let mut id: HashMap<&str, usize> = HashMap::new();
    let mut parent: Vec<usize> = Vec::new();
    for (c, n) in classes {
        let m: Vec<&str> = c.iter().copied().filter(|l| *l != "outside" && !repeat.contains(*l)).collect();
        if *n >= 2 && m.len() > 1 {
            let ix: Vec<usize> = m
                .iter()
                .map(|l| {
                    *id.entry(*l).or_insert_with(|| {
                        parent.push(parent.len());
                        parent.len() - 1
                    })
                })
                .collect();
            for &l in &ix[1..] {
                let (a, b) = (find(&mut parent, l), find(&mut parent, ix[0]));
                parent[a] = b;
            }
        }
    }
    let mut comp: HashMap<usize, Vec<&str>> = HashMap::new();
    for (l, i) in &id {
        comp.entry(find(&mut parent, *i)).or_default().push(*l);
    }
    let mut comps: Vec<Vec<&str>> = comp.into_values().collect();
    comps.iter_mut().for_each(|c| c.sort_unstable());
    comps.sort_by(|a, b| (b.len(), a[0]).cmp(&(a.len(), b[0]))); // largest first, then by the smallest name
    let mut gid: HashMap<&str, usize> = HashMap::new();
    let mut groups: Vec<(usize, usize, i64)> = Vec::new(); // loci, contigs, placed reads
    for (i, c) in comps.iter().enumerate() {
        let (mut pl, mut chroms) = (0, BTreeSet::new());
        for l in c {
            gid.insert(*l, i);
            pl += placed.get(*l).copied().unwrap_or(0);
            chroms.insert(meta.get(*l).with_context(|| format!("locus {l} is not in the GTF"))?.chrom.as_str());
        }
        groups.push((c.len(), chroms.len(), pl));
    }
    let weighted: Vec<(Vec<(&str, f64)>, f64)> = classes.iter().map(|(c, n)| (c.iter().map(|l| (*l, 1.0)).collect(), *n as f64)).collect();
    let (theta, _, _) = em_weighted(&weighted, placed, rustle::env_parse("RUSTLE_EM_ROUNDS", 5000usize), 1e-6);
    let mut extra: HashMap<&str, i64> = HashMap::new();
    for (c, n) in classes {
        c.iter().for_each(|l| *extra.entry(*l).or_default() += *n as i64);
    }
    let total = (placed.values().sum::<i64>() + classes.iter().map(|c| c.1 as i64).sum::<i64>()) as f64;
    let kept = theta.values().sum::<f64>() + placed.iter().filter(|(l, _)| !theta.contains_key(*l)).map(|(_, n)| *n as f64).sum::<f64>();
    ensure!((kept - total).abs() < 1e-3 * total.max(1.0), "EM lost reads: {kept} of {total}");
    let mut order: Vec<(&String, &Meta)> = meta.iter().collect();
    order.sort_unstable_by_key(|(l, m)| (&m.chrom, m.start, *l));
    let mut rows = Vec::new();
    for (l, m) in order {
        let lo = placed.get(l).copied().unwrap_or(0);
        let hi = lo + extra.get(l.as_str()).copied().unwrap_or(0);
        if hi == 0 {
            continue;
        }
        let e = theta.get(l).copied().unwrap_or(lo as f64);
        ensure!(lo as f64 - 1e-6 <= e && e <= hi as f64 + 1e-6, "the EM count of {l} is outside its range: {lo} {e} {hi}");
        let label = if repeat.contains(l) { "repeat" } else if hi == lo { "placed" } else if lo == 0 { "tied_only" } else { "mixed" };
        let g = gid.get(l.as_str());
        let (gs, gc, gp) = g.map_or((0, 0, 0), |i| groups[*i]);
        let mut r = vec![l.clone(), m.chrom.clone(), m.start.to_string(), m.end.to_string(), m.strand.clone(), m.name.clone(), label.to_string()];
        r.extend([lo.to_string(), hi.to_string(), format!("{e:.1}"), g.map_or(".".to_string(), |i| format!("G{}", i + 1)), gs.to_string(), gc.to_string(), gp.to_string()]);
        rows.push(r);
    }
    let mut cs: Vec<&(Vec<&str>, u64)> = classes.iter().collect();
    cs.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let cls = cs.iter().map(|(c, n)| format!("{n}\t{}\t{}\t{}", c.len(), c.join(","), c.iter().find_map(|l| gid.get(l)).map_or(".".to_string(), |i| format!("G{}", i + 1)))).collect();
    Ok((rows, cls))
}

#[allow(clippy::too_many_arguments)]
pub fn eq_classes(gtf: &str, bam: &str, tab: &str, out: &str, band: Band, threads: usize, exclude: Option<&str>, contigs: Option<&str>, fw: Option<&str>) -> Result<()> {
    let (loci, meta) = (load_loci(gtf)?, load_meta(gtf)?);
    // with --famwise, records down to 20 under the best are written; the bands below still stop at the window
    let floor = if fw.is_some() { Band { window: band.window.max(FW_WINDOW), ratio: None } } else { band };
    let ties = load_ties(tab, floor)?;
    let nodes: Option<Vec<HashMap<Vec<Iv>, String>>> = match fw {
        Some(_) => {
            let mut n = load_nodes(gtf)?.0;
            Some(loci.names.iter().map(|g| n.remove(g).unwrap_or_default()).collect())
        }
        None => None,
    };
    let mut all = contigs_of(bam)?;
    if let Some(c) = contigs {
        all = c.split(',').map(|w| all.iter().find(|x| x.0 == w).cloned().with_context(|| format!("{bam} has no contig {w}"))).collect::<Result<_>>()?;
    }
    let s = Scan { bam, loci: &loci, ties: &ties, floor, wide: band, nodes: nodes.as_deref(), by_junctions: std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0") };
    let pool = rustle::pool(threads)?;
    let parts: Vec<Part> = pool.install(|| windows(bam, &all, 20_000_000).par_iter().map(|w| scan(&s, *w)).collect::<Result<_>>())?;
    let mut base: HashMap<u32, u64> = HashMap::new();
    let mut members: BTreeMap<(&str, &str), u64> = BTreeMap::new();
    let mut sets: [IndexMap<&[u8], Vec<u32>>; 2] = Default::default(); // exact, wide: the loci of each tied read
    type Row<'a> = (&'a str, &'a str, i64, Option<i64>, Option<i64>, bool); // locus, member, gap, ms, AS, primary
    let mut recs: BTreeMap<&[u8], Vec<Row>> = BTreeMap::new();
    for (pl, hits, mem) in &parts {
        pl.iter().for_each(|(g, n)| *base.entry(*g).or_default() += n);
        mem.iter().for_each(|((g, m), n)| *members.entry((loci.name(*g), *m)).or_default() += n);
        for h in hits {
            for (k, on) in [h.exact, h.wide].into_iter().enumerate() {
                let v = if on { sets[k].entry(h.name.as_slice()).or_default() } else { continue };
                if !v.contains(&h.g) {
                    v.push(h.g);
                }
            }
            if let Some((m, gap, ms, a, prim)) = h.fam {
                recs.entry(h.name.as_slice()).or_default().push((loci.name(h.g), m, gap, ms, a, prim));
            }
        }
    }
    base.remove(&OUTSIDE);
    let repeat = match exclude {
        Some(b) => repeat_loci(&loci, b)?,
        None => HashSet::new(),
    };
    let mut rows: [HashMap<String, Vec<String>>; 2] = Default::default();
    let mut cls_text = String::from("band\treads\tsize\tloci\tgroup\n");
    for (k, name) in ["exact", "wide"].into_iter().enumerate() {
        let mut placed: HashMap<String, i64> = base.iter().map(|(g, n)| (loci.name(*g).to_string(), *n as i64)).collect();
        let mut classes: IndexMap<Vec<u32>, u64> = IndexMap::new();
        for s in sets[k].values() {
            if s.len() > 1 {
                let mut c = s.clone();
                c.sort_unstable();
                *classes.entry(c).or_default() += 1;
            } else if s[0] != OUTSIDE {
                *placed.entry(loci.name(s[0]).to_string()).or_default() += 1; // its rival record lies on the same locus
            }
        }
        let classes: Vec<(Vec<&str>, u64)> = classes
            .iter()
            .map(|(c, n)| {
                let mut v: Vec<&str> = c.iter().map(|g| loci.name(*g)).collect();
                v.sort_unstable();
                (v, *n)
            })
            .collect();
        let (lrows, cls) = summarise(&placed, &classes, &meta, &repeat)?;
        cls.iter().for_each(|c| cls_text += &format!("{name}\t{c}\n"));
        let mut lab: BTreeMap<&str, usize> = BTreeMap::new();
        lrows.iter().for_each(|r| *lab.entry(r[6].as_str()).or_default() += 1);
        let groups: HashSet<&str> = lrows.iter().map(|r| r[10].as_str()).filter(|g| *g != ".").collect();
        let mut big: Option<(u64, &str)> = None; // the first of the largest
        for r in &lrows {
            let n: u64 = r[11].parse()?;
            if big.map_or(true, |b| n > b.0) {
                big = Some((n, r[12].as_str()));
            }
        }
        println!(
            "ms {name}{}: {} reads placed, {} in {} classes; loci {}; {} tie groups{}",
            if k == 0 { String::new() } else { band.words() },
            placed.values().sum::<i64>(),
            classes.iter().map(|c| c.1).sum::<u64>(),
            classes.len(),
            lab.iter().map(|(l, n)| format!("{l} {n}")).collect::<Vec<_>>().join(", "),
            groups.len(),
            big.filter(|b| b.0 > 0).map_or(String::new(), |(n, c)| format!(", largest {n} loci on {c} contig(s)"))
        );
        rows[k] = lrows.into_iter().map(|r| (r[0].clone(), r)).collect();
    }
    let cols = "label\tplaced\tmax\tem\tgroup\tgroup_loci\tgroup_chroms\tgroup_placed";
    let mut text = format!("locus\tchrom\tstart\tend\tstrand\tref_name\t{cols}\t{}\n", cols.split('\t').map(|c| format!("{c}_w")).collect::<Vec<_>>().join("\t"));
    let mut order: Vec<&String> = rows[0].keys().chain(rows[1].keys().filter(|l| !rows[0].contains_key(*l))).collect();
    order.sort_unstable_by_key(|l| (&meta[*l].chrom, meta[*l].start, *l));
    for l in order {
        let (e, w) = (rows[0].get(l), rows[1].get(l));
        // a locus only weaker-than-best records reach has no exact row
        let half = |r: Option<&Vec<String>>| r.map_or("none\t0\t0\t0.0\t.\t0\t0\t0".to_string(), |r| r[6..].join("\t"));
        text += &format!("{}\t{}\t{}\n", e.or(w).unwrap()[..6].join("\t"), half(e), half(w));
    }
    put(&format!("{out}.loci.tsv"), &text)?;
    put(&format!("{out}.classes.tsv"), &cls_text)?;
    let Some(fw) = fw else { return Ok(()) };
    let mut text = String::from("read\tlocus\tmember\tgap\tms\tAS\tprimary\n");
    for (q, rs) in &recs {
        let (b, s2, pr) = ties[*q];
        let mut rs = rs.clone();
        // records the scan never met (--contigs panel, or not in the BAM) get an `unseen` row: without it the molecule would
        // read as placed. The primary (a band member whatever its score), the best record, the second-best when within reach.
        // shortcut: the table holds no third score, so a panel of 3-copy ties should scan all three contigs
        let unseen = |score: i64, prim: bool| ("unseen", ".", b - score, Some(score), None, prim);
        if let (Some(p), false) = (pr, rs.iter().any(|r| r.5)) {
            rs.push(unseen(p, true));
        }
        if !rs.iter().any(|r| r.2 == 0) {
            rs.push(unseen(b, false));
        }
        if s2 as f64 >= floor.floor(b) && rs.iter().filter(|r| b - r.2 >= s2).count() < 2 {
            rs.push(unseen(s2, false));
        }
        // the script's last sort key is the text of the tuple (ms, AS, primary)
        let py = |x: Option<i64>| x.map_or("'NA'".to_string(), |v| v.to_string());
        rs.sort_by_cached_key(|r| (r.2, r.0, r.1, format!("({}, {}, {})", py(r.3), py(r.4), r.5 as u8)));
        let na = |x: Option<i64>| x.map_or("NA".to_string(), |v| v.to_string());
        for r in rs {
            text += &format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\n", String::from_utf8_lossy(q), r.0, r.1, r.2, na(r.3), na(r.4), r.5 as u8);
        }
    }
    put(&format!("{fw}.reads.tsv"), &text)?;
    put(&format!("{fw}.placed.tsv"), &members.iter().fold("locus\tmember\tn\n".to_string(), |t, ((l, m), n)| t + &format!("{l}\t{m}\t{n}\n")))
}

type M = (String, String); // locus, member: a transcript node, or the locus's remainder (U, other, `.`)

fn is_node(m: &M) -> bool {
    !matches!(m.1.as_str(), "U" | "other" | ".")
}

/// famwise.bands: per read the members of its records in the band, exact then wide. The primary record is in both bands
/// whatever its score; a read with no record in a band is absent from it.
fn bands(records: &IndexMap<String, Vec<(M, f64, bool)>>, window: f64) -> [Vec<Vec<M>>; 2] {
    let mut out: [Vec<Vec<M>>; 2] = Default::default();
    for rs in records.values() {
        for (k, o) in out.iter_mut().enumerate() {
            let mut s: Vec<M> = rs.iter().filter(|(_, g, p)| *p || if k == 0 { *g == 0.0 } else { *g <= window }).map(|r| r.0.clone()).collect();
            s.sort_unstable();
            s.dedup();
            if !s.is_empty() {
                o.push(s);
            }
        }
    }
    out
}

#[derive(Default)]
struct Layer {
    lo: HashMap<M, i64>,            // molecules placed only there
    hi: HashMap<M, i64>,            // lo + every tied molecule that reaches it
    classes: IndexMap<Vec<M>, i64>, // tied molecules per member set
    class_ft: Vec<(Vec<M>, bool)>,  // per class: the family transcripts it touches, inside one?
    ft: HashMap<M, M>,              // node -> key of its family transcript (its smallest node)
    inside: HashMap<M, i64>,
    open: HashMap<M, i64>,
    collision: HashSet<M>, // family transcripts holding two nodes of one locus
}

/// famwise.layer: one band. sets = the members of each tied read, base = untied molecules per member. Two nodes are joined by
/// >= min_link tied molecules that are also >= min_share of the molecules reaching the node with fewer (row 2632).
fn layer(sets: &[Vec<M>], base: &IndexMap<M, i64>, repeat: &HashSet<String>, min_link: i64, min_share: f64) -> Layer {
    let mut lo: HashMap<M, i64> = base.iter().map(|(k, v)| (k.clone(), *v)).collect();
    let mut classes: IndexMap<Vec<M>, i64> = IndexMap::new();
    for s in sets {
        if s.len() == 1 {
            *lo.entry(s[0].clone()).or_default() += 1;
        } else {
            *classes.entry(s.clone()).or_default() += 1;
        }
    }
    let linkable = |m: &M| is_node(m) && m.0 != "outside" && m.0 != "unseen" && !repeat.contains(&m.0);
    let mut ix: IndexMap<&M, usize> = IndexMap::new();
    for m in lo.keys().chain(classes.keys().flatten()).filter(|m| is_node(m)) {
        let n = ix.len();
        ix.entry(m).or_insert(n);
    }
    let mut parent: Vec<usize> = (0..ix.len()).collect();
    let mut pair: HashMap<(usize, usize), i64> = HashMap::new();
    for (c, n) in &classes {
        let ms: Vec<usize> = c.iter().filter(|m| linkable(m)).map(|m| ix[m]).collect();
        for (i, a) in ms.iter().enumerate() {
            for b in &ms[i + 1..] {
                *pair.entry((*a, *b)).or_default() += n;
            }
        }
    }
    let mut hi = lo.clone();
    classes.iter().for_each(|(c, n)| c.iter().for_each(|m| *hi.entry(m.clone()).or_default() += n));
    let reach: Vec<i64> = ix.keys().map(|m| hi.get(*m).copied().unwrap_or(0)).collect();
    for ((a, b), n) in pair {
        if n >= min_link && n as f64 >= min_share * reach[a].min(reach[b]) as f64 {
            let (x, y) = (find(&mut parent, a), find(&mut parent, b));
            parent[x] = y;
        }
    }
    let mut comp: HashMap<usize, Vec<&M>> = HashMap::new();
    for (m, i) in &ix {
        comp.entry(find(&mut parent, *i)).or_default().push(m);
    }
    let mut l = Layer { hi, ..Default::default() };
    for ms in comp.values() {
        let key = *ms.iter().min().unwrap();
        ms.iter().for_each(|m| drop(l.ft.insert((*m).clone(), key.clone())));
        if ms.iter().map(|m| &m.0).collect::<HashSet<_>>().len() < ms.len() {
            l.collision.insert(key.clone());
        }
    }
    for (c, n) in &classes {
        let keys: BTreeSet<&M> = c.iter().filter_map(|m| l.ft.get(m)).collect();
        let keys: Vec<M> = keys.into_iter().cloned().collect();
        let ins = keys.len() == 1 && c.iter().all(linkable);
        if ins {
            *l.inside.entry(keys[0].clone()).or_default() += n;
        } else {
            keys.iter().for_each(|k| *l.open.entry(k.clone()).or_default() += n);
        }
        l.class_ft.push((keys, ins));
    }
    (l.lo, l.classes) = (lo, classes);
    l
}

/// famwise.locus_counts: placed, max per locus as eq-classes counts them. `unseen` members are dropped first (the scan
/// never saw them); `outside` gets no entry.
fn locus_counts(sets: &[Vec<M>], base: &IndexMap<M, i64>) -> [HashMap<String, i64>; 2] {
    let mut out: [HashMap<String, i64>; 2] = Default::default();
    for ((l, _), n) in base.iter().filter(|(m, _)| m.0 != "outside") {
        out.iter_mut().for_each(|o| *o.entry(l.clone()).or_default() += n);
    }
    for s in sets {
        let loci: BTreeSet<&str> = s.iter().map(|m| m.0.as_str()).filter(|l| *l != "unseen").collect();
        for l in loci.iter().filter(|l| **l != "outside") {
            if loci.len() == 1 {
                *out[0].entry(l.to_string()).or_default() += 1;
            }
            *out[1].entry(l.to_string()).or_default() += 1;
        }
    }
    out
}

const STATUSES: [&str; 5] = ["certified", "best_only", "tied_only", "near_only", "no_band_record"];

/// famwise.statuses, first match: a molecule fits nowhere else within the window; scores best only here; best-scoring
/// records, all tied elsewhere; only records below their molecule's best; none.
fn status(exact: &Layer, wide: &Layer, n: &M) -> &'static str {
    let has = |m: &HashMap<M, i64>| m.get(n).copied().unwrap_or(0) != 0;
    STATUSES[[has(&wide.lo), has(&exact.lo), has(&exact.hi), has(&wide.hi), true].iter().position(|x| *x).unwrap()]
}

/// famwise.min_copies: fewest loci that contain `required` and meet every set of `class_loci` -> (n, exact?). A lower
/// bound on the copies expressed. Past `cap` tries: required + a greedy packing of disjoint unmet sets.
fn min_copies(required: &BTreeSet<&str>, class_loci: &[BTreeSet<&str>], cap: usize) -> (usize, bool) {
    let mut all: Vec<&BTreeSet<&str>> = class_loci.iter().filter(|s| s.is_disjoint(required)).collect();
    all.sort_by(|a, b| (a.len(), *a).cmp(&(b.len(), *b)));
    all.dedup();
    let unmet: Vec<&BTreeSet<&str>> = all.iter().filter(|s| !all.iter().any(|t| t.len() < s.len() && t.is_subset(s))).copied().collect();
    if unmet.is_empty() {
        return (required.len(), true);
    }
    let cand: Vec<&str> = unmet.iter().flat_map(|s| s.iter().copied()).collect::<BTreeSet<_>>().into_iter().collect();
    let mut tries = 0;
    for k in 1..=cand.len() {
        let mut idx: Vec<usize> = (0..k).collect();
        loop {
            tries += 1;
            if tries > cap {
                let mut picked: Vec<&BTreeSet<&str>> = Vec::new();
                for s in &unmet {
                    if picked.iter().all(|t| s.is_disjoint(t)) {
                        picked.push(s);
                    }
                }
                return (required.len() + picked.len(), false);
            }
            if unmet.iter().all(|s| idx.iter().any(|i| s.contains(cand[*i]))) {
                return (required.len() + k, true);
            }
            // the next combination, in the order of itertools.combinations
            let Some(i) = (0..k).rev().find(|i| idx[*i] != i + cand.len() - k) else { break };
            idx[i] += 1;
            for j in i + 1..k {
                idx[j] = idx[j - 1] + 1;
            }
        }
    }
    unreachable!("every candidate together meets every set")
}

pub fn famwise(gtf: &str, prefix: &str, eq_loci: Option<&str>, window: f64, min_link: i64, min_share: f64) -> Result<()> {
    ensure!((0.0..=1.0).contains(&min_share), "--min-share {min_share} must be in [0, 1]");
    let (nodes, tx) = load_nodes(gtf)?;
    let mut gtf_text = String::new();
    lines(gtf)?.read_to_string(&mut gtf_text)?;
    let mut loc: HashMap<&str, (&str, i64, i64, &str)> = HashMap::new(); // transcript -> contig, span, strand
    for l in gtf_text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let (t, s, e) = (quoted(f[8], "transcript_id \"").with_context(|| format!("{gtf}: an exon line without transcript_id: {l}"))?, int(f[3])?, int(f[4])?);
            let c = loc.entry(t).or_insert((f[0], s, e, f[6]));
            (c.1, c.2) = (c.1.min(s), c.2.max(e));
        }
    }
    let mut all_nodes: Vec<M> = nodes.iter().flat_map(|(g, d)| d.values().map(move |n| (g.clone(), n.clone()))).collect();
    all_nodes.sort_by(|a, b| (loc[a.1.as_str()].0, loc[a.1.as_str()].1, a).cmp(&(loc[b.1.as_str()].0, loc[b.1.as_str()].1, b)));
    let table = |path: String| -> Result<Vec<Vec<String>>> { lines(&path)?.lines().skip(1).map(|l| Ok(l?.split('\t').map(str::to_string).collect())).collect() };
    let mut records: IndexMap<String, Vec<(M, f64, bool)>> = IndexMap::new();
    for f in table(format!("{prefix}.reads.tsv"))? {
        ensure!(f.len() > 6, "{prefix}.reads.tsv: a line of {} columns", f.len());
        records.entry(f[0].clone()).or_default().push(((f[1].clone(), f[2].clone()), f[3].parse().with_context(|| format!("not a number: {}", f[3]))?, f[6] == "1"));
    }
    let mut base: IndexMap<M, i64> = IndexMap::new();
    for f in table(format!("{prefix}.placed.tsv"))? {
        ensure!(f.len() > 2, "{prefix}.placed.tsv: a line of {} columns", f.len());
        *base.entry((f[0].clone(), f[1].clone())).or_default() += int(&f[2])?;
    }
    let known: HashSet<&M> = all_nodes.iter().collect();
    if let Some(bad) = base.keys().chain(records.values().flatten().map(|r| &r.0)).find(|m| is_node(m) && !known.contains(m)) {
        bail!("famwise: {prefix}.reads.tsv / .placed.tsv name transcript {} of locus {}, which {gtf} does not hold: were they made with another GTF?", bad.1, bad.0);
    }
    // the eq table: per locus is it a repeat, and placed, max, placed_w, max_w
    let mut eq: BTreeMap<String, (bool, [i64; 4])> = BTreeMap::new();
    if let Some(p) = eq_loci {
        let mut ls = lines(p)?.lines();
        let head = ls.next().with_context(|| format!("{p} is empty"))??;
        let col = |n: &str| head.split('\t').position(|c| c == n).with_context(|| format!("{p} has no column {n}"));
        let (name, lab, num) = (col("locus")?, [col("label")?, col("label_w")?], [col("placed")?, col("max")?, col("placed_w")?, col("max_w")?]);
        for l in ls {
            let l = l?;
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() == head.split('\t').count(), "{p}: a line of {} columns", f.len());
            eq.insert(f[name].to_string(), (lab.iter().any(|i| f[*i] == "repeat"), [int(f[num[0]])?, int(f[num[1]])?, int(f[num[2]])?, int(f[num[3]])?]));
        }
    }
    let sets = bands(&records, window);
    let repeat: HashSet<String> = eq.iter().filter(|(_, v)| v.0).map(|(l, _)| l.clone()).collect();
    let layers = [layer(&sets[0], &base, &repeat, min_link, min_share), layer(&sets[1], &base, &repeat, min_link, min_share)];
    let band_names = ["exact", "wide"];
    if eq_loci.is_some() {
        // P1: every molecule counted once, exactly as eq-classes counts it per locus
        for k in 0..2 {
            let [pl, mx] = locus_counts(&sets[k], &base);
            let get = |m: &HashMap<String, i64>, l: &str| m.get(l).copied().unwrap_or(0);
            for l in eq.keys().chain(mx.keys()).collect::<BTreeSet<_>>() {
                let want = eq.get(l).map_or((0, 0), |v| (v.1[2 * k], v.1[2 * k + 1]));
                if want != (get(&pl, l), get(&mx, l)) {
                    bail!("famwise: P1 fails at locus {l} ({}): eq placed/max {}/{}, famwise {}/{} (is {} of the same run and --window?)", band_names[k], want.0, want.1, get(&pl, l), get(&mx, l), eq_loci.unwrap());
                }
            }
        }
    }
    let st: HashMap<&M, &str> = all_nodes.iter().map(|n| (n, status(&layers[0], &layers[1], n))).collect();
    let mut ftx = String::from("band\tnode\tlocus\tchrom\tstart\tend\tstrand\ttranscripts\tft\tlo\thi\tstatus\n");
    let mut fcl = String::from("band\treads\tsize\tmembers\tft\tkind\n");
    let mut ffa = format!("band\tft\tnodes\tloci\tcopies\tmolecules\tplaced\tinside\topen\t{}\tmin_copies\tmin_copies_exact\tcollision\trep\n", STATUSES.join("\t"));
    let mut attr: HashMap<&str, String> = HashMap::new();
    let get = |m: &HashMap<M, i64>, k: &M| m.get(k).copied().unwrap_or(0);
    for (b, l) in band_names.into_iter().zip(&layers) {
        let mut comp: IndexMap<&M, Vec<&M>> = IndexMap::new();
        for n in &all_nodes {
            comp.entry(l.ft.get(n).unwrap_or(n)).or_default().push(n); // a transcript no band record reaches is a family transcript of its own
        }
        let mol: HashMap<&M, i64> = comp.iter().map(|(k, ns)| (*k, ns.iter().map(|n| get(&l.lo, n)).sum::<i64>() + get(&l.inside, k))).collect();
        let mut order: Vec<&M> = comp.keys().copied().collect();
        order.sort_by_key(|k| (-mol[k], *k));
        let name: HashMap<&M, String> = order.iter().enumerate().map(|(i, k)| (*k, format!("FT{}", i + 1))).collect();
        let mut inside_loci: HashMap<&M, Vec<BTreeSet<&str>>> = HashMap::new();
        let mut cs: Vec<(&Vec<M>, &i64, &(Vec<M>, bool))> = l.classes.iter().zip(&l.class_ft).map(|((c, n), f)| (c, n, f)).collect();
        cs.sort_by(|a, b| b.1.cmp(a.1).then_with(|| a.0.cmp(b.0)));
        for (c, n, (keys, ins)) in &cs {
            if *ins {
                inside_loci.entry(&keys[0]).or_default().push(c.iter().map(|m| m.0.as_str()).collect());
            }
            let fts = keys.iter().map(|k| name[k].as_str()).collect::<Vec<_>>().join(",");
            fcl += &format!("{b}\t{n}\t{}\t{}\t{}\t{}\n", c.len(), c.iter().map(|m| format!("{}|{}", m.0, m.1)).collect::<Vec<_>>().join(","), if fts.is_empty() { "." } else { &fts }, if *ins { "inside" } else { "open" });
        }
        for k in &order {
            let ns = &comp[k];
            let loci: BTreeSet<&str> = ns.iter().map(|n| n.0.as_str()).collect();
            let sure: BTreeSet<&str> = ns.iter().filter(|n| STATUSES[..2].contains(&st[**n])).map(|n| n.0.as_str()).collect();
            let (mc, exact) = min_copies(&sure, inside_loci.get(k).map(Vec::as_slice).unwrap_or(&[]), 200_000);
            let rep = *ns.iter().min_by_key(|n| (-get(&l.lo, n), loc[n.1.as_str()].1, &n.1)).unwrap();
            let (ins, yes) = (get(&l.inside, k), |x: bool| if x { "yes" } else { "no" });
            ffa += &format!("{b}\t{}\t{}\t{}\t{}\t{}\t{}\t{ins}\t{}", name[k], ns.len(), loci.len(), loci.iter().copied().collect::<Vec<_>>().join(","), mol[k], mol[k] - ins, get(&l.open, k));
            STATUSES.iter().for_each(|x| ffa += &format!("\t{}", ns.iter().filter(|n| st[**n] == *x).count()));
            ffa += &format!("\t{mc}\t{}\t{}\t{}\n", yes(exact), yes(l.collision.contains(*k)), rep.1);
            for n in ns {
                let (c, s, e, strand) = loc[n.1.as_str()];
                let (lo, hi, ts) = (get(&l.lo, n), get(&l.hi, n), &tx[&n.1]);
                ftx += &format!("{b}\t{}\t{}\t{c}\t{s}\t{e}\t{strand}\t{}\t{}\t{lo}\t{hi}\t{}\n", n.1, n.0, ts.join(","), name[k], st[*n]);
                if b == "wide" {
                    for t in ts {
                        attr.insert(t.as_str(), format!(" fw_tx \"{}\"; fw_status \"{}\"; fw_lo \"{lo}\"; fw_hi \"{hi}\"; fw_copies \"{}\"; fw_rep \"{}\";", name[k], st[*n], loci.len(), yes(*n == rep)));
                    }
                }
            }
        }
        let multi: Vec<&Vec<&M>> = comp.values().filter(|ns| ns.len() > 1).collect();
        let tied = |x: bool| cs.iter().filter(|c| c.2 .1 == x).map(|c| *c.1).sum::<i64>();
        println!(
            "{b}{}: {} family transcripts join {} transcripts of {} loci; {} tied molecules inside one family transcript, {} open; {} with two transcripts of one locus",
            if b == "exact" { String::new() } else { Band { window, ratio: None }.words() },
            multi.len(),
            multi.iter().map(|ns| ns.len()).sum::<usize>(),
            multi.iter().flat_map(|ns| ns.iter().map(|n| &n.0)).collect::<HashSet<_>>().len(),
            tied(true),
            tied(false),
            l.collision.len()
        );
    }
    println!("transcripts by status: {}", STATUSES.iter().map(|x| format!("{x} {}", st.values().filter(|v| *v == x).count())).collect::<Vec<_>>().join(", "));
    for (ext, text) in [("tx", &ftx), ("classes", &fcl), ("families", &ffa)] {
        put(&format!("{prefix}.{ext}.tsv"), text)?;
    }
    let mut out = String::with_capacity(gtf_text.len() + 128 * attr.len());
    for l in gtf_text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        match (f.len() > 8 && f[2] == "transcript").then(|| quoted(f[8], "transcript_id \"")).flatten().and_then(|t| attr.get(t)) {
            Some(a) => out += &format!("{}{a}\n", l.trim_end_matches('\n')),
            None => out += l,
        }
    }
    put(&format!("{prefix}.gtf"), &out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn meta() -> HashMap<String, Meta> {
        "ABCDE".chars().enumerate().map(|(i, l)| (l.to_string(), Meta { chrom: "c1".into(), start: i as i64 * 100, end: i as i64 * 100 + 50, strand: "+".into(), name: ".".into() })).collect()
    }
    fn counts(v: &[(&str, i64)]) -> HashMap<String, i64> {
        v.iter().map(|(l, n)| (l.to_string(), *n)).collect()
    }

    /// Ranges hold the EM estimate, no read is lost, groups need two shared reads, repeats link nothing
    #[test]
    fn ranges_groups_and_repeats() {
        let classes = [(vec!["A", "B"], 100), (vec!["C", "D"], 8), (vec!["D", "E"], 1), (vec!["C", "outside"], 4)];
        let (loci, cls) = summarise(&counts(&[("A", 90), ("B", 10), ("E", 5)]), &classes, &meta(), &HashSet::new()).unwrap();
        let by: HashMap<&str, &Vec<String>> = loci.iter().map(|r| (r[0].as_str(), r)).collect();
        assert_eq!(by["A"][6..9], ["mixed", "90", "190"]);
        assert_eq!((by["C"][6].as_str(), &by["E"][7..9]), ("tied_only", &["5".to_string(), "6".to_string()][..]));
        let em = |l: &str| by[l][9].parse::<f64>().unwrap();
        assert!((em("A") - 180.0).abs() < 0.5 && (em("B") - 20.0).abs() < 0.5); // EM follows the placed reads 9:1
        assert!(by["A"][10] == by["B"][10] && by["A"][10] == "G1" && by["C"][10] == by["D"][10] && by["C"][10] == "G2");
        assert_eq!((by["E"][10].as_str(), by["C"][13].as_str()), (".", "0")); // one shared read links nothing; C/D has no placed read
        assert_eq!(cls, ["100\t2\tA,B\tG1", "8\t2\tC,D\tG2", "4\t2\tC,outside\tG2", "1\t2\tD,E\tG2"]);
        let (loci, _) = summarise(&counts(&[("A", 3)]), &[(vec!["A", "B"], 10)], &meta(), &HashSet::from(["B".to_string()])).unwrap();
        assert_eq!((loci[0][10].as_str(), loci[1][6].as_str()), (".", "repeat"));
    }

    #[test]
    fn ties_are_read_on_ms() {
        let dir = std::env::temp_dir().join(format!("rustle_eq_ties_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let t = dir.join("t.tsv").display().to_string();
        let row = |n: &str, m: i64, m2: i64, pm: &str| format!("{n}\t100\t100\t2\tc1\t100\t{m}\t{m2}\t{pm}\n");
        std::fs::write(&t, format!("#as_table\n{}{}{}{}{}", row("as_only", 300, 100, "300"), row("ms_only", 300, 300, "300"), row("swap", 300, 100, "100"), row("near", 2000, 1985, "2000"), row("sec", 50, -1, "NA"))).unwrap();
        let keys = |b: Band| {
            let mut k: Vec<String> = load_ties(&t, b).unwrap().into_keys().map(|k| String::from_utf8(k).unwrap()).collect();
            k.sort();
            k
        };
        assert_eq!(keys(Band { window: 10.0, ratio: None }), ["ms_only", "sec", "swap"]);
        assert_eq!(keys(Band { window: 20.0, ratio: None }), ["ms_only", "near", "sec", "swap"]); // 15 below the best
        assert_eq!(keys(Band { window: 10.0, ratio: Some(0.98) }), ["ms_only", "near", "sec", "swap"]);
        assert_eq!(load_ties(&t, Band { window: 10.0, ratio: None }).unwrap()[&b"swap"[..]], (300, 100, Some(100)));
        std::fs::write(&t, "r\t100\t100\t2\tc1\t100\n").unwrap();
        assert!(load_ties(&t, Band { window: 10.0, ratio: None }).is_err());
        assert_eq!((Band { window: 10.0, ratio: None }.words(), Band { window: 2.5, ratio: Some(1.0) }.words()), (" (within 10 of best)".to_string(), " (>= 1.0 x best)".to_string()));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    const GTF: &str = "c1\tx\texon\t1\t100\t.\t+\t.\tgene_id \"A\"; transcript_id \"A.2\";\nc1\tx\texon\t151\t250\t.\t+\t.\tgene_id \"A\"; transcript_id \"A.2\";\n\
        c1\tx\texon\t1\t100\t.\t+\t.\tgene_id \"A\"; transcript_id \"A.1\";\nc1\tx\texon\t151\t300\t.\t+\t.\tgene_id \"A\"; transcript_id \"A.1\";\n\
        c1\tx\texon\t500\t700\t.\t.\t.\tgene_id \"S\"; transcript_id \"S.1\";\n";

    fn m(l: &str, n: &str) -> M {
        (l.to_string(), n.to_string())
    }
    type Recs<'a> = &'a [(&'a str, &'a [(&'a str, &'a str, f64, bool)])];
    fn layers(recs: Recs, base: &[(M, i64)], repeat: &[&str], min_link: i64) -> (Layer, Layer, [Vec<Vec<M>>; 2], IndexMap<M, i64>) {
        let records = recs.iter().map(|(q, rs)| (q.to_string(), rs.iter().map(|r| (m(r.0, r.1), r.2, r.3)).collect())).collect();
        let (s, b, rep) = (bands(&records, 10.0), base.iter().cloned().collect(), repeat.iter().map(|r| r.to_string()).collect());
        (layer(&s[0], &b, &rep, min_link, 0.0), layer(&s[1], &b, &rep, min_link, 0.0), s, b)
    }

    /// tools/test_famwise.py, the cases on hand-made records
    #[test]
    fn family_transcripts_follow_the_script() {
        let (a1, a2, b1) = (m("A", "a1"), m("A", "a2"), m("B", "b1"));
        let two: Recs = &[("r1", &[("A", "a1", 0.0, true), ("B", "b1", 0.0, false)]), ("r2", &[("A", "a1", 0.0, false), ("B", "b1", 0.0, true)])];
        let (e, w, ..) = layers(two, &[], &[], 1);
        assert!(e.ft[&a1] == e.ft[&b1] && e.inside[&e.ft[&a1]] == 2 && e.open.is_empty() && e.lo.get(&a1).is_none() && e.hi[&a1] == 2 && e.hi[&b1] == 2);
        assert_eq!((status(&e, &w, &a1), status(&e, &w, &b1)), ("tied_only", "tied_only"));
        // one emitted chain, one not: open, nobody lost or doubled
        let (e, ..) = layers(&[("r1", &[("A", "a1", 0.0, true), ("B", "other", 0.0, false)])], &[], &[], 1);
        assert!(e.open[&e.ft[&a1]] == 1 && e.inside.is_empty() && e.hi[&a1] == 1 && e.lo.values().sum::<i64>() + e.classes.values().sum::<i64>() == 1);
        // two records at one locus
        let (e, _, s, b) = layers(&[("r1", &[("A", "a1", 0.0, true), ("A", "a2", 0.0, false), ("B", "b1", 0.0, false)]), ("r2", &[("A", "a1", 0.0, true), ("A", "a2", 0.0, false)])], &[], &[], 1);
        assert!(e.ft[&a1] == e.ft[&a2] && e.ft[&a1] == e.ft[&b1] && e.collision.contains(&e.ft[&a1]));
        let [pl, mx] = locus_counts(&s[0], &b);
        assert_eq!((pl["A"], mx["A"], pl.get("B"), mx["B"]), (1, 2, None, 1)); // r2: placed on the locus, on no node
        // statuses; a primary below the best record ties the two
        let recs: Recs = &[("r1", &[("A", "a1", 0.0, true), ("B", "b1", 5.0, false)]), ("r2", &[("C", "c1", 3.0, true), ("D", "d1", 0.0, false)])];
        let (e, w, s, _) = layers(recs, &[(m("E", "e1"), 1)], &[], 1);
        let st = |l: &str, n: &str| status(&e, &w, &m(l, n));
        assert_eq!([st("A", "a1"), st("B", "b1"), st("C", "c1"), st("D", "d1"), st("E", "e1"), st("F", "f1")], ["best_only", "near_only", "tied_only", "tied_only", "certified", "no_band_record"]);
        assert_eq!(s[0][1], [m("C", "c1"), m("D", "d1")]);
        // min_link, repeats, unseen
        let one: Recs = &[("r1", &[("A", "a1", 0.0, true), ("B", "b1", 0.0, false)])];
        assert!(!layers(one, &[], &[], 1).0.inside.is_empty() && layers(one, &[], &[], 2).0.inside.is_empty() && !layers(one, &[], &[], 2).0.open.is_empty() && layers(one, &[], &["B"], 1).0.inside.is_empty());
        let (e, _, s, b) = layers(&[("r1", &[("A", "a1", 0.0, true), ("unseen", ".", 0.0, false)])], &[], &[], 1);
        assert!(e.lo.get(&a1).is_none() && e.open[&e.ft[&a1]] == 1 && locus_counts(&s[0], &b)[0]["A"] == 1);
        fn set(s: &str) -> BTreeSet<&str> {
            s.split(',').filter(|x| !x.is_empty()).collect()
        }
        assert_eq!(min_copies(&set(""), &[set("A,B"), set("B,C")], 200_000), (1, true));
        assert_eq!(min_copies(&set("A"), &[set("B,C")], 200_000), (2, true));
        assert_eq!(min_copies(&set(""), &[set("A,B"), set("C,D"), set("B,C")], 0), (2, false));
        assert_eq!(min_copies(&set(""), &[set("A,B"), set("C,D"), set("E,F")], 200_000), (3, true));
    }

    /// Row 2632: one shared read does not join two transcripts with 9 and 4 reads of their own; half of the smaller one's reads does
    #[test]
    fn a_join_needs_half_of_the_smaller_ones_reads() {
        let tie = |n: String| (n, vec![(m("A", "a1"), 0.0, true), (m("B", "b1"), 0.0, false)]);
        let base: IndexMap<M, i64> = [(m("A", "a1"), 9), (m("B", "b1"), 4)].into_iter().collect();
        let joined = |k: i64, share: f64| {
            let l = layer(&bands(&(0..k).map(|i| tie(format!("r{i}"))).collect(), 10.0)[0], &base, &HashSet::new(), 1, share);
            assert_eq!((l.hi[&m("A", "a1")], l.hi[&m("B", "b1")]), (9 + k, 4 + k)); // the counts do not depend on the join
            l.ft[&m("A", "a1")] == l.ft[&m("B", "b1")]
        };
        assert!(joined(1, 0.0) && !joined(1, 0.5) && !joined(3, 0.5) && joined(4, 0.5)); // 1 / 5, 3 / 7, 4 / 8 of B's reads
    }

    /// Nodes of a GTF, and the layer end to end on hand-made tables (attributes, P1, another GTF's tables)
    #[test]
    fn famwise_tables_follow_the_script() {
        let dir = std::env::temp_dir().join(format!("rustle_famwise_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = |n: &str| dir.join(n).display().to_string();
        let tx = |g: &str, t: &str, a: i64, b: i64, s: &str| format!("c1\tx\ttranscript\t{a}\t{b}\t.\t{s}\t.\tgene_id \"{g}\"; transcript_id \"{t}\";\n");
        let gtf = tx("A", "A.2", 1, 250, "+") + &tx("A", "A.1", 1, 300, "+") + &tx("S", "S.1", 500, 700, ".") + GTF; // A.1 and A.2 share a chain
        std::fs::write(p("g.gtf"), &gtf).unwrap();
        let (nodes, txs) = load_nodes(&p("g.gtf")).unwrap();
        assert_eq!((nodes.len(), nodes["A"][&vec![(100, 151)]].as_str(), &txs["A.1"]), (1, "A.1", &vec!["A.1".to_string(), "A.2".to_string()])); // S is single-exon
        let per = [nodes["A"].clone()];
        assert_eq!([member_of(0, &[(100, 151)], &per), member_of(0, &[(100, 160)], &per), member_of(0, &[], &per), member_of(OUTSIDE, &[], &per)], ["A.1", "other", "U", "."]);
        let hand = |reads: &str, placed: &str, eq: Option<&str>| {
            std::fs::write(p("fw.reads.tsv"), format!("read\tlocus\tmember\tgap\tms\tAS\tprimary\n{reads}")).unwrap();
            std::fs::write(p("fw.placed.tsv"), format!("locus\tmember\tn\n{placed}")).unwrap();
            famwise(&p("g.gtf"), &p("fw"), eq, 10.0, 1, 0.5)
        };
        hand("", "A\tA.1\t3\n", None).unwrap();
        let out = std::fs::read_to_string(p("fw.gtf")).unwrap();
        let add = " fw_tx \"FT1\"; fw_status \"certified\"; fw_lo \"3\"; fw_hi \"3\"; fw_copies \"1\"; fw_rep \"yes\";\n";
        assert_eq!(out, tx("A", "A.2", 1, 250, "+").replace('\n', add) + &tx("A", "A.1", 1, 300, "+").replace('\n', add) + &tx("S", "S.1", 500, 700, ".") + GTF);
        let head = "band\tnode\tlocus\tchrom\tstart\tend\tstrand\ttranscripts\tft\tlo\thi\tstatus\n";
        assert_eq!(std::fs::read_to_string(p("fw.tx.tsv")).unwrap(), format!("{head}exact\tA.1\tA\tc1\t1\t300\t+\tA.1,A.2\tFT1\t3\t3\tcertified\nwide\tA.1\tA\tc1\t1\t300\t+\tA.1,A.2\tFT1\t3\t3\tcertified\n"));
        assert!(std::fs::read_to_string(p("fw.families.tsv")).unwrap().ends_with("wide\tFT1\t1\t1\tA\t3\t3\t0\t0\t1\t0\t0\t0\t0\t1\tyes\tno\tA.1\n"));
        // a tied molecule between A.1 and the remainder of S: one open class; P1 against a matching and a wrong eq table
        let eq = |n: i64| {
            std::fs::write(p("eq.tsv"), format!("locus\tlabel\tplaced\tmax\tlabel_w\tplaced_w\tmax_w\nA\tmixed\t3\t{n}\tmixed\t3\t{n}\nS\ttied_only\t0\t1\ttied_only\t0\t1\n")).unwrap();
            p("eq.tsv")
        };
        hand("r1\tA\tA.1\t0\t200\t200\t1\nr1\tS\tU\t0\t200\t200\t0\n", "A\tA.1\t3\n", Some(&eq(4))).unwrap();
        assert_eq!(std::fs::read_to_string(p("fw.classes.tsv")).unwrap(), "band\treads\tsize\tmembers\tft\tkind\nexact\t1\t2\tA|A.1,S|U\tFT1\topen\nwide\t1\t2\tA|A.1,S|U\tFT1\topen\n");
        let e = hand("r1\tA\tA.1\t0\t200\t200\t1\nr1\tS\tU\t0\t200\t200\t0\n", "A\tA.1\t3\n", Some(&eq(5))).unwrap_err().to_string();
        assert!(e.contains("P1 fails at locus A (exact): eq placed/max 3/5, famwise 3/4"), "{e}");
        assert!(hand("", "A\tZ.9\t1\n", None).unwrap_err().to_string().contains("Z.9"));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

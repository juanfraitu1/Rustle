//! `bam_tables placed-sequences` and `bam_tables second-individual confirm`: tools/placed_sequences.py (with the parts of
//! tools/place_reassign.py and tools/linked_divergence.py it calls) and tools/second_individual.py `confirm` in Rust
//! (register 2570), same bytes. The scripts stay the readable reference and document the rules; the functions here carry
//! their names. Sets whose order Python leaves to hashing are only counted, sorted or reduced by a median there, so a
//! sorted set stands in for them here.
//! shortcut: tables are split on tabs (Python's csv also reads quoted fields); upgrade if a read or locus name ever holds a quote.
use anyhow::{anyhow, bail, ensure, Context, Result};
use indexmap::IndexMap;
use noodles_sam::alignment::record::cigar::op::Kind;
use rustc_hash::{FxHashMap, FxHashSet};
use rustle::{create, py_g, read_text, uf_find, uf_union};
use std::collections::BTreeSet;
use std::io::Write;

type Iv = (i64, i64);

// ---- shared with project_models.rs and flair_like.rs ----

/// One BAM record as pysam shows it: flag, 0-based start, end (start when nothing is aligned), CIGAR.
pub(super) struct Al {
    pub flag: u16,
    pub start: i64,
    pub end: i64,
    pub ops: Vec<(Kind, i64)>,
}

impl Al {
    pub fn skip(&self) -> bool { self.flag & 0x804 != 0 } // unmapped or supplementary
    pub fn secondary(&self) -> bool { self.flag & 0x100 != 0 }
    pub fn spliced(&self) -> bool { self.ops.iter().any(|o| o.0 == Kind::Skip) }
    /// eq_classes.read_chain: the introns, 0-based half-open
    pub fn chain(&self) -> Vec<Iv> {
        let (mut p, mut out) = (self.start, Vec::new());
        for &(k, n) in &self.ops {
            if k == Kind::Skip {
                out.push((p, p + n));
            }
            if matches!(k, Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
                p += n;
            }
        }
        out
    }
    /// pysam's get_blocks: one block per M / = / X
    pub fn blocks(&self) -> Vec<Iv> {
        let (mut p, mut out) = (self.start, Vec::new());
        for &(k, n) in &self.ops {
            match k {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    out.push((p, p + n));
                    p += n;
                }
                Kind::Deletion | Kind::Skip => p += n,
                _ => {}
            }
        }
        out
    }
}

pub(super) fn al(r: &noodles_bam::Record) -> Result<Al> {
    let start = match r.alignment_start() {
        Some(s) => usize::from(s?) as i64 - 1,
        None => -1,
    };
    let (mut ops, mut end) = (Vec::new(), start);
    for op in r.cigar().iter() {
        let op = op?;
        let n = op.len() as i64;
        if matches!(op.kind(), Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
            end += n;
        }
        ops.push((op.kind(), n));
    }
    Ok(Al { flag: r.flags().bits(), start, end, ops })
}

pub(super) fn name(r: &noodles_bam::Record) -> String {
    String::from_utf8_lossy(r.name().map(|n| n.as_ref()).unwrap_or(b"")).into_owned()
}

/// r.get_tag(TAG) of a whole-number tag; `None` when the record has none
pub(super) fn tag(r: &noodles_bam::Record, t: &[u8; 2]) -> Result<Option<i64>> {
    match r.data().get(t) {
        Some(v) => Ok(Some(v?.as_int().with_context(|| format!("the {} tag is not a whole number", String::from_utf8_lossy(t)))?)),
        None => Ok(None),
    }
}

fn need(r: &noodles_bam::Record, t: &[u8; 2]) -> Result<i64> {
    tag(r, t)?.ok_or_else(|| anyhow!("read {} has no {} tag", name(r), String::from_utf8_lossy(t)))
}

/// B.fetch(contig, lo, hi): the records that overlap [lo, hi), in file order
pub(super) fn fetch(bam: &str, contig: &str, lo: i64, hi: i64, mut f: impl FnMut(&noodles_bam::Record, &Al) -> Result<()>) -> Result<()> {
    rustle::bam::records_before(bam, contig, lo.max(0) as u64, 0, hi.max(0) as u64, |r, _| {
        let a = al(r)?;
        if a.end.max(a.start + 1) > lo {
            f(r, &a)?;
        }
        Ok(())
    })
}

/// every record of a BAM in file order, with the contig names of its header
pub(super) fn scan(bam: &str, mut f: impl FnMut(&[String], Option<usize>, &noodles_bam::Record) -> Result<()>) -> Result<()> {
    let mut rd = rustle::bam::open_bam(bam, rustle::bam::bgzf_workers()).with_context(|| format!("open {bam}"))?;
    let names: Vec<String> = rd.read_header()?.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).into_owned()).collect();
    let mut rec = noodles_bam::Record::default();
    while rd.read_record(&mut rec)? > 0 {
        f(&names, rec.reference_sequence_id().transpose()?, &rec)?;
    }
    Ok(())
}

/// A tab-separated table with a header line (csv.DictReader: empty lines are skipped).
pub(super) struct Tsv {
    pub head: Vec<String>,
    pub rows: Vec<Vec<String>>,
}

impl Tsv {
    pub fn read(path: &str) -> Result<Tsv> {
        let text = if path.ends_with(".gz") {
            let mut t = String::new();
            std::io::Read::read_to_string(&mut rustle::open_text(path)?, &mut t).with_context(|| format!("read {path}"))?;
            t
        } else {
            read_text(path)?
        };
        let mut l = text.split('\n').filter(|l| !l.is_empty()).map(|l| l.split('\t').map(str::to_string).collect::<Vec<_>>());
        let head = l.next().unwrap_or_default();
        let rows: Vec<Vec<String>> = l.collect();
        if let Some(r) = rows.iter().find(|r| r.len() < head.len()) {
            bail!("{path}: a row has {} fields, the header {}", r.len(), head.len());
        }
        Ok(Tsv { head, rows })
    }
    pub fn opt(&self, k: &str) -> Option<usize> { self.head.iter().position(|h| h == k) }
    pub fn col(&self, k: &str) -> Result<usize> { self.opt(k).ok_or_else(|| anyhow!("no column {k}")) }
}

// ---- linked_divergence.py ----

/// dump fields -> (linked sites, linked substitutions, span in bases of the covered sites)
fn features(alleles: &str, covered: &str) -> Result<(usize, usize, i64)> {
    let cut = |t: &str| t.find(|c: char| !c.is_ascii_digit()).ok_or_else(|| anyhow!("site {t:?} names no kind"));
    let al: Vec<&str> = if alleles == "reference" { Vec::new() } else { alleles.split(',').collect() };
    let mut sub = 0;
    for t in &al {
        sub += (t.as_bytes()[cut(t)?] == b'S') as usize;
    }
    let mut cv = Vec::new();
    if covered != "." {
        for t in covered.split(',') {
            cv.push(t[..cut(t)?].parse::<i64>().with_context(|| format!("site {t:?} has no position"))?);
        }
    }
    Ok((al.len(), sub, if cv.is_empty() { 1 } else { cv.iter().max().unwrap() - cv.iter().min().unwrap() + 1 }))
}

type Set<'a> = BTreeSet<&'a str>;

/// seqs [(linked sites, reads)] of one locus -> the same after joining sequences that share >= half of the smaller one's
/// linked sites, in the order of each cluster's first sequence
fn merge<'a>(seqs: &[(Set<'a>, Set<'a>)]) -> Vec<(Set<'a>, Set<'a>)> {
    let mut p: Vec<usize> = (0..seqs.len()).collect();
    for i in 0..seqs.len() {
        for j in 0..i {
            let (a, b) = (&seqs[i].0, &seqs[j].0);
            if !a.is_empty() && !b.is_empty() && 2 * a.intersection(b).count() >= a.len().min(b.len()) {
                uf_union(&mut p, i, j);
            }
        }
    }
    let mut out: IndexMap<usize, (Set, Set)> = IndexMap::new();
    for (i, (s, r)) in seqs.iter().enumerate() {
        let e = out.entry(uf_find(&mut p, i)).or_default();
        e.0.extend(s);
        e.1.extend(r);
    }
    out.into_values().collect()
}

fn set(s: &str) -> Set<'_> { s.split(',').collect() }
fn sites(s: &str) -> Set<'_> { s.split(',').filter(|t| *t != "reference").collect() }
fn join(s: &Set) -> String { s.iter().copied().collect::<Vec<_>>().join(",") }

// ---- placed_sequences.py calls ----

const COLS: [&str; 10] = ["group", "kind", "primaries", "locus", "reads", "subkb", "sites", "read_names", "plain_names", "rep_sites"];

fn call_clusters(det: &Tsv, dump: &Tsv, min_subkb: f64, min_reads: i64, min_prim: i64) -> Result<Vec<[String; 10]>> {
    let (dg, dl, dp) = (det.col("group")?, det.col("loci")?, det.col("primary_names")?);
    let (mut prim, mut of) = (FxHashMap::default(), FxHashMap::default());
    for r in &det.rows {
        let n = if r[dp].is_empty() { 0 } else { r[dp].split(',').count() as i64 };
        for l in r[dl].split(',') {
            of.insert(l, r[dg].as_str());
            prim.insert(l, n);
        }
    }
    let (ul, ua, uc, ur, us) = (dump.col("locus")?, dump.col("alleles")?, dump.col("sites_covered")?, dump.col("read_names")?, dump.opt("span"));
    let mut per: std::collections::BTreeMap<&str, Vec<(Set, Set, f64)>> = Default::default();
    for r in &dump.rows {
        let (_, sub, mut span) = features(&r[ua], &r[uc])?;
        if let Some(s) = us.filter(|&s| !r[s].is_empty()) {
            span = rustle::int(&r[s])?; // row 2251: a dump in graph coordinates carries its own span
        }
        per.entry(&r[ul]).or_default().push((sites(&r[ua]), set(&r[ur]), (1000 * sub) as f64 / span as f64));
    }
    let mut out = Vec::new();
    for (l, v) in &per {
        let np = prim.get(l).copied().unwrap_or(0);
        if np < min_prim {
            continue;
        }
        let plain: Set = v.iter().filter(|x| x.0.is_empty()).flat_map(|x| x.1.iter().copied()).collect();
        let pairs: Vec<(Set, Set)> = v.iter().map(|x| (x.0.clone(), x.1.clone())).collect();
        for (st, s) in merge(&pairs) {
            let mut big = None::<&(Set, Set, f64)>; // max(): the first of the largest
            for x in v.iter().filter(|x| x.1.is_subset(&s) && x.0.is_subset(&st)) {
                if big.is_none_or(|b| x.1.len() > b.1.len()) {
                    big = Some(x);
                }
            }
            let big = big.context("a cluster without a sequence")?;
            if s.len() as i64 >= min_reads && big.2 >= min_subkb {
                let g = of.get(l).with_context(|| format!("locus {l} is in no group of the detector table"))?;
                out.push([g.to_string(), ".".into(), np.to_string(), l.to_string(), s.len().to_string(), format!("{:.2}", big.2), join(&st), join(&s), join(&plain), join(&big.0)]);
            }
        }
    }
    Ok(out)
}

pub fn calls(det: &str, dump: &str, out: &str, min_subkb: f64, min_reads: i64, min_prim: i64) -> Result<()> {
    let c = call_clusters(&Tsv::read(det)?, &Tsv::read(dump)?, min_subkb, min_reads, min_prim)?;
    let mut text = COLS.join("\t") + "\n";
    for r in &c {
        text += &(r.join("\t") + "\n");
    }
    rustle::put_file(out, &text)?;
    println!("placed_sequences: {} clusters called at {} loci -> {out}", c.len(), c.iter().map(|r| &r[3]).collect::<FxHashSet<_>>().len());
    Ok(())
}

// ---- place_reassign.py ----

/// {read: length} -> the read of median length (lower middle, ties by name)
fn median_read<'a>(lens: &[(&'a str, usize)]) -> &'a str {
    let mut v: Vec<(usize, &str)> = lens.iter().map(|&(q, n)| (n, q)).collect();
    v.sort();
    v[(v.len() - 1) / 2].1
}

/// seq = reference from 0-based `start`; sites = dump tokens (1-based position, S + base | I + inserted bases before the
/// position | D + length) -> the sequence with them written in, right to left; a token outside seq, or one that overlaps
/// a token already applied further right, is left out
fn edited(seq: &[u8], start: i64, sites: &[&str]) -> Result<Vec<u8>> {
    let mut ev = Vec::new();
    for t in sites {
        let d = t.bytes().take_while(u8::is_ascii_digit).count();
        let b = t.as_bytes();
        if d > 0 && d + 1 < b.len() && b"SID".contains(&b[d]) && t[d + 1..].chars().all(|c| c.is_alphanumeric() || c == '_') {
            ev.push((t[..d].parse::<i64>()? - 1 - start, b[d], &t[d + 1..]));
        }
    }
    ev.sort();
    let (mut out, mut lim) = (seq.to_vec(), seq.len() as i64 + 1);
    for &(p, k, v) in ev.iter().rev() {
        let n = match k {
            b'D' => v.parse::<i64>().with_context(|| format!("deletion length {v:?}"))?,
            b'S' => 1,
            _ => 0,
        };
        if p < 0 || p + n > out.len() as i64 || p + n > lim {
            continue;
        }
        let (a, b) = (p as usize, (p + n) as usize);
        out.splice(a..b, if k == b'D' { &b""[..] } else { v.as_bytes() }.iter().copied());
        lim = p;
    }
    Ok(out)
}

/// the stretch of genome a contig is cut from: the cluster's linked sites (1-based) and the span of its reads' alignments
/// (5th percentile of the starts to 95th of the ends), + pad
fn window(starts: &[i64], ends: &[i64], sites: &[i64], pad: i64) -> Iv {
    let (mut s, mut e) = (starts.to_vec(), ends.to_vec());
    s.sort();
    e.sort();
    let (mut lo, mut hi) = (sites.iter().min().unwrap() - 1, *sites.iter().max().unwrap());
    if !s.is_empty() {
        lo = lo.min(s[(0.05 * (s.len() - 1) as f64) as usize]);
        hi = hi.max(e[e.len() - 1 - (0.05 * (e.len() - 1) as f64) as usize]);
    }
    ((lo - pad).max(0), hi + pad)
}

type Spans = IndexMap<String, (String, i64, i64)>;

/// read_class.loci_of for the wanted loci: {locus: (chrom, start0, end)} from the exon lines, in the file's order
fn loci_spans(gtf: &str, want: &FxHashSet<&str>) -> Result<Spans> {
    let mut l: Spans = IndexMap::new();
    for line in read_text(gtf)?.split('\n') {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || (f[2] != "exon" && f[2] != "transcript") {
            continue;
        }
        let g = rustle::quoted(f[8], "gene_id \"").with_context(|| format!("no gene_id: {line}"))?;
        if f[2] != "exon" {
            continue;
        }
        let (s, e) = (rustle::int(f[3])? - 1, rustle::int(f[4])?);
        let x = l.entry(g.to_string()).or_insert_with(|| (f[0].to_string(), s, e));
        *x = (f[0].to_string(), x.1.min(s), x.2.max(e));
    }
    l.retain(|g, _| want.contains(g.as_str()));
    Ok(l)
}

struct Prim {
    start: i64,
    end: i64,
    len: usize,
    seq: Vec<u8>, // the read as sequenced, kept only when asked
}

/// primaries of BAM by called locus (>= half of the aligned bases inside the locus span), in the file's order
fn locus_reads(bam: &str, sp: &Spans, seq: bool) -> Result<FxHashMap<String, IndexMap<String, Prim>>> {
    let known: FxHashSet<String> = super::contigs_of(bam)?.into_iter().map(|c| c.0).collect();
    let mut out = FxHashMap::default();
    for (g, (c, a, b)) in sp {
        ensure!(known.contains(c), "{bam} has no contig {c} (locus {g})");
        let mut m = IndexMap::new();
        fetch(bam, c, *a, *b, |r, x| {
            if x.flag & 0x900 != 0 {
                return Ok(());
            }
            let bl = x.blocks();
            let (tot, ov): (i64, i64) = (bl.iter().map(|k| k.1 - k.0).sum(), bl.iter().map(|k| (k.1.min(*b) - k.0.max(*a)).max(0)).sum());
            if ov > 0 && 2 * ov >= tot {
                let s = r.sequence();
                let mut q: Vec<u8> = if seq { s.iter().collect() } else { Vec::new() };
                if x.flag & 16 != 0 {
                    q.reverse(); // pysam's get_forward_sequence: A, C, G, T complemented, anything else kept
                    q.iter_mut().for_each(|c| *c = match *c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', o => o });
                }
                m.insert(name(r), Prim { start: x.start, end: x.end, len: s.len(), seq: q });
            }
            Ok(())
        })?;
        out.insert(g.clone(), m);
    }
    Ok(out)
}

struct Calls {
    t: Tsv,
    group: usize,
    locus: usize,
    sites: usize,
    names: usize,
}

fn read_calls(path: &str) -> Result<(Calls, FxHashSet<String>)> {
    let t = Tsv::read(path)?;
    let c = Calls { group: t.col("group")?, locus: t.col("locus")?, sites: t.col("sites")?, names: t.col("read_names")?, t };
    let want = c.t.rows.iter().map(|r| r[c.locus].clone()).collect();
    Ok((c, want))
}

/// placed_sequences.py reps = place_reassign.py reps with no moved reads: OUT.fa, OUT.tsv, OUT.names, OUT.bed
pub fn reps(calls: &str, gtf: &str, bam: &str, out: &str, genome: Option<&str>) -> Result<()> {
    let (c, want) = read_calls(calls)?;
    let sp = loci_spans(gtf, &want.iter().map(String::as_str).collect())?;
    ensure!(c.t.rows.iter().all(|r| sp.contains_key(&r[c.locus])), "a called locus is not in the GTF");
    let lr = locus_reads(bam, &sp, genome.is_none())?;
    let fa = genome.map(|g| rustle::genome::IndexedFasta::open(g).with_context(|| format!("open {g}"))).transpose()?;
    let (mut w, mut t) = (create(&format!("{out}.fa"))?, create(&format!("{out}.tsv"))?);
    let rep = c.t.opt("rep_sites");
    writeln!(t, "contig\tgroup\tlocus\tread\tlength")?;
    for (i, r) in c.t.rows.iter().enumerate() {
        let (l, here) = (&r[c.locus], &lr[&r[c.locus]]);
        let rec: Vec<(&str, &Prim)> = r[c.names].split(',').collect::<indexmap::IndexSet<_>>().into_iter().filter_map(|q| here.get(q).map(|x| (q, x))).collect();
        if rec.is_empty() {
            continue;
        }
        if let Some(fa) = &fa {
            // around the cluster's own sites: a group's reads can be read at a place far from the locus that names it
            let toks: Vec<&str> = rep.map(|k| r[k].as_str()).filter(|s| !s.is_empty()).unwrap_or(&r[c.sites]).split(',').filter(|t| !t.is_empty()).collect();
            let mut ps = Vec::new();
            for t in &toks {
                ps.push(t[..t.bytes().take_while(u8::is_ascii_digit).count()].parse::<i64>().with_context(|| format!("site {t:?} has no position"))?);
            }
            if ps.is_empty() {
                continue;
            }
            let ch = &sp[l].0;
            let (lo, hi) = window(&rec.iter().map(|x| x.1.start).collect::<Vec<_>>(), &rec.iter().map(|x| x.1.end).collect::<Vec<_>>(), &ps, 500);
            let hi = hi.min(fa.contig_length(ch).with_context(|| format!("the genome has no contig {ch}"))? as i64);
            let x = edited(&fa.fetch(ch, lo, hi).unwrap_or_default().to_ascii_uppercase(), lo, &toks)?;
            w.write_all(format!(">PLACED_{i}\n").as_bytes())?;
            w.write_all(&x)?;
            w.write_all(b"\n")?;
            writeln!(t, "PLACED_{i}\t{}\t{l}\t.\t{}", r[c.group], x.len())?;
            continue;
        }
        let q = median_read(&rec.iter().map(|x| (x.0, x.1.len)).collect::<Vec<_>>());
        let x = rec.iter().find(|x| x.0 == q).unwrap().1;
        w.write_all(format!(">PLACED_{i}\n").as_bytes())?;
        w.write_all(&x.seq)?;
        w.write_all(b"\n")?;
        writeln!(t, "PLACED_{i}\t{}\t{l}\t{q}\t{}", r[c.group], x.len)?;
    }
    w.flush()?;
    t.flush()?;
    let names: BTreeSet<&str> = lr.values().flat_map(|m| m.keys().map(String::as_str)).collect();
    std::fs::write(format!("{out}.names"), names.into_iter().collect::<Vec<_>>().join("\n") + "\n")?;
    let mut bed: Vec<(&String, &(String, i64, i64))> = sp.iter().collect();
    bed.sort_by(|a, b| a.1.cmp(b.1)); // stable: the called loci, their reads can be fetched by region
    std::fs::write(format!("{out}.bed"), bed.iter().map(|(g, (c, lo, hi))| format!("{c}\t{lo}\t{hi}\t{g}\n")).collect::<String>())?;
    Ok(())
}

/// d [(reference, best ms)] of one read, k a contig, sib = the contigs of k's locus (k included): the read's ms on k minus
/// its best ms on anything that is no contig of that locus; None when the read has no alignment on k or fits a sibling better
fn lead_on(d: &[(usize, i64)], k: Option<usize>, sib: &[usize]) -> Option<i64> {
    let on = d.iter().find(|x| Some(x.0) == k)?.1;
    if d.iter().any(|x| sib.contains(&x.0) && x.1 > on) {
        return None;
    }
    Some(on - d.iter().filter(|x| !sib.contains(&x.0)).map(|x| x.1).max().unwrap_or(-1))
}

// ---- placed_sequences.py table ----

struct Sum {
    cluster: usize,
    on: usize,
    gt10: usize,
    other: usize,
    took: usize,
    pull: String,
    call: &'static str,
}

/// reads of the cluster / other reads of its locus, each given as its {reference: ms} when the new BAM holds the read
fn summarise(cluster: &[Option<&[(usize, i64)]>], others: &[Option<&[(usize, i64)]>], k: Option<usize>, sib: &[usize], max_pull: f64, min_other: i64) -> Sum {
    let lead = |v: &[Option<&[(usize, i64)]>]| -> Vec<i64> { v.iter().flatten().map(|d| lead_on(d, k, sib).unwrap_or(0)).collect() };
    let (s, o) = (lead(cluster), lead(others));
    let took = o.iter().filter(|x| **x > 0).count();
    let pull = if o.is_empty() { 0.0 } else { took as f64 / o.len() as f64 };
    Sum {
        cluster: s.len(),
        on: s.iter().filter(|x| **x > 0).count(),
        gt10: s.iter().filter(|x| **x > 10).count(),
        other: o.len(),
        took,
        pull: format!("{pull:.4}"),
        call: if (o.len() as i64) < min_other { "alone" } else if pull < max_pull { "apart" } else { "pulls_locus" },
    }
}

/// Rule C (register 2471): >= 2 of clip >= 0.00127, junction novelty >= 1, equidistance >= 0.562
const RULE_C: [f64; 3] = [0.00127, 1.0, 0.562];

#[derive(Clone)]
struct Feat {
    clip: f64,
    chain: Vec<Iv>,
    nm: i64,
}

type Hall = (Option<Feat>, Option<i64>); // at the locus; NM at the best place elsewhere

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
}

/// the cluster's / the locus's other reads -> [clip excess, junction novelty, equidistance]
fn cluster_feats(c: &[&Hall], r: &[&Hall]) -> [Option<f64>; 3] {
    let c: Vec<(&Feat, Option<i64>)> = c.iter().filter_map(|x| x.0.as_ref().map(|f| (f, x.1))).collect();
    let r: Vec<&Feat> = r.iter().filter_map(|x| x.0.as_ref()).collect();
    if c.is_empty() {
        return [None; 3];
    }
    let clip = median(c.iter().map(|x| x.0.clip).collect()) - if r.is_empty() { 0.0 } else { median(r.iter().map(|x| x.clip).collect()) };
    let mut jn = None;
    if r.len() >= 10 {
        let mut used: FxHashMap<Iv, usize> = FxHashMap::default();
        for x in &r {
            for j in x.chain.iter().collect::<FxHashSet<_>>() {
                *used.entry(*j).or_default() += 1;
            }
        }
        let rare = 0.02 * r.len() as f64;
        jn = Some(c.iter().filter(|x| x.0.chain.iter().any(|j| (used.get(j).copied().unwrap_or(0) as f64) < rare)).count() as f64 / c.len() as f64);
    }
    let equi = median(c.iter().map(|x| x.1.map_or(0.0, |o| x.0.nm as f64 / o.max(1) as f64)).collect());
    [Some(clip), jn, Some(equi)]
}

fn rule_c(o: &[Option<f64>; 3]) -> (usize, &'static str) {
    let k = o.iter().zip(RULE_C).filter(|(v, c)| v.is_some_and(|v| v >= *c)).count();
    (k, if k >= 2 { "yes" } else { "no" })
}

#[allow(clippy::too_many_arguments)]
pub fn table(calls: &str, gtf: &str, bam: &str, reps: &str, new: &str, out: &str, orig: Option<&str>, max_pull: f64, min_other: i64) -> Result<()> {
    let (c, want) = read_calls(calls)?;
    let sp = loci_spans(gtf, &want.iter().map(String::as_str).collect())?;
    let lr = locus_reads(bam, &sp, false)?;
    let reads_of = |l: &str| lr.get(l).ok_or_else(|| anyhow!("called locus {l} is not in the GTF"));
    let rt = Tsv::read(reps)?;
    let (rc, rl, rr, rn) = (rt.col("contig")?, rt.col("locus")?, rt.col("read")?, rt.col("length")?);
    let reps: FxHashMap<&str, &Vec<String>> = rt.rows.iter().map(|r| (r[rc].as_str(), r)).collect();
    // read_places: {read: {reference: best ms of the read there}}, {read: reference of its primary}
    let (mut ms, mut prim, mut refs): (FxHashMap<String, Vec<(usize, i64)>>, FxHashMap<String, usize>, Vec<String>) = Default::default();
    scan(new, |names, tid, r| {
        let fl = r.flags().bits();
        if fl & 0x804 != 0 {
            return Ok(());
        }
        if refs.is_empty() {
            refs = names.to_vec();
        }
        let (q, t, m) = (name(r), tid.context("a mapped record without a contig")?, need(r, b"ms")?);
        let d = ms.entry(q.clone()).or_default();
        match d.iter_mut().find(|x| x.0 == t) {
            Some(x) => x.1 = x.1.max(m),
            None => d.push((t, m.max(-1))),
        }
        if fl & 0x100 == 0 {
            prim.insert(q, t);
        }
        Ok(())
    })?;
    let tid = |k: &str| refs.iter().position(|n| n == k);
    let mut sibs: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
    for r in &rt.rows {
        sibs.entry(&r[rl]).or_default().extend(tid(&r[rc]));
    }
    let none = Vec::new();
    // hallmarks: the reads as they sit in the run's own BAM, the extra contigs left out
    let mut locus_of: FxHashMap<&str, &str> = FxHashMap::default();
    for r in &c.t.rows {
        for q in reads_of(&r[c.locus])?.keys() {
            locus_of.insert(q, &r[c.locus]);
        }
    }
    for r in &c.t.rows {
        for q in r[c.names].split(',') {
            locus_of.insert(q, &r[c.locus]);
        }
    }
    let mut h: FxHashMap<String, (Option<((i64, bool), Feat)>, Option<(i64, i64)>)> = FxHashMap::default();
    scan(orig.unwrap_or(new), |names, tid, r| {
        let q = name(r);
        let Some(g) = locus_of.get(q.as_str()) else { return Ok(()) };
        let x = al(r)?;
        let Some(t) = tid.filter(|_| !x.skip()) else { return Ok(()) };
        if reps.contains_key(names[t].as_str()) {
            return Ok(());
        }
        let (ch, a, b) = sp.get(*g).ok_or_else(|| anyhow!("called locus {g} is not in the GTF"))?;
        let key = (need(r, b"ms")?, !x.secondary());
        let e = h.entry(q).or_default();
        if names[t] == *ch && x.start < *b && *a < x.end {
            if e.0.as_ref().is_none_or(|at| key > at.0) {
                let n = |k: &[Kind]| x.ops.iter().filter(|o| k.contains(&o.0)).map(|o| o.1).sum::<i64>();
                let cl = n(&[Kind::SoftClip, Kind::HardClip]);
                let ql = n(&[Kind::Match, Kind::Insertion, Kind::SoftClip, Kind::HardClip, Kind::SequenceMatch, Kind::SequenceMismatch]);
                e.0 = Some((key, Feat { clip: cl as f64 / ql.max(1) as f64, chain: x.chain(), nm: need(r, b"NM")? }));
            }
        } else if e.1.is_none_or(|o| key.0 > o.0) {
            e.1 = Some((key.0, need(r, b"NM")?));
        }
        Ok(())
    })?;
    let h: FxHashMap<String, Hall> = h.into_iter().map(|(q, (at, oth))| (q, (at.map(|x| x.1), oth.map(|x| x.1)))).collect();
    let f4 = |v: Option<f64>| v.map_or(".".to_string(), |v| py_g(v, 4));
    let mut w = create(&format!("{out}.placed.tsv.tmp"))?;
    writeln!(w, "contig\tgroup\tlocus\trepresentative\tlength\tlinked_sites\tsubkb\tcluster_reads\ton_contig\tlead_gt10\tlocus_other_reads\tother_on_contig\tpull\tcall\tequidistance\tclip_excess\tjunction_novelty\thallmarks\trule_c")?;
    let subkb = c.t.col("subkb")?;
    for (i, r) in c.t.rows.iter().enumerate() {
        let k = format!("PLACED_{i}");
        let Some(rep) = reps.get(k.as_str()) else { continue };
        let (l, names) = (r[c.locus].as_str(), set(&r[c.names]));
        let places = |q: &str| ms.get(q).map(Vec::as_slice);
        let cluster: Vec<_> = names.iter().filter(|q| **q != rep[rr]).map(|q| places(q)).collect();
        let rest: Vec<&str> = reads_of(l)?.keys().map(String::as_str).filter(|q| !names.contains(q)).collect();
        let s = summarise(&cluster, &rest.iter().map(|q| places(q)).collect::<Vec<_>>(), tid(&k), sibs.get(l).unwrap_or(&none), max_pull, min_other);
        let o = cluster_feats(&names.iter().filter_map(|q| h.get(*q)).collect::<Vec<_>>(), &rest.iter().filter_map(|q| h.get(*q)).collect::<Vec<_>>());
        let (n, yes) = rule_c(&o);
        let linked = if r[c.sites].is_empty() { 0 } else { r[c.sites].matches(',').count() + 1 };
        writeln!(w, "{k}\t{}\t{l}\t{}\t{}\t{linked}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{n}\t{yes}", r[c.group], rep[rr], rep[rn], r[subkb], s.cluster, s.on, s.gt10, s.other, s.took, s.pull, s.call, f4(o[2]), f4(o[0]), f4(o[1]))?;
    }
    w.flush()?;
    let mut z = flate2::write::GzEncoder::new(create(&format!("{out}.placed.reads.tsv.gz.tmp"))?, flate2::Compression::default());
    z.write_all(b"read\tcontig\tms_lead\n")?;
    let mut on: Vec<(&String, &usize)> = prim.iter().collect();
    on.sort_by(|a, b| (a.0, &refs[*a.1]).cmp(&(b.0, &refs[*b.1])));
    for (q, t) in on {
        if let Some(rep) = reps.get(refs[*t].as_str()) {
            let lead = lead_on(&ms[q], Some(*t), sibs.get(rep[rl].as_str()).unwrap_or(&none));
            writeln!(z, "{q}\t{}\t{}", refs[*t], lead.map_or("None".to_string(), |v| v.to_string()))?;
        }
    }
    z.finish()?.flush()?;
    // the reads table first, the contig table last: a stopped run leaves no new placed.tsv beside a truncated reads table
    std::fs::rename(format!("{out}.placed.reads.tsv.gz.tmp"), format!("{out}.placed.reads.tsv.gz"))?;
    std::fs::rename(format!("{out}.placed.tsv.tmp"), format!("{out}.placed.tsv"))?;
    println!("placed_sequences: {} contigs -> {out}.placed.tsv", reps.len());
    Ok(())
}

// ---- second_individual.py confirm ----

/// clusters [(linked sites, reads)] of the second individual at the locus, total = its reads there: one of >= m reads
/// shares >= f of the called cluster's linked sites (at least one) and >= o other reads are at the locus
fn confirmed(sites: &Set, clusters: &[(Set, Set)], total: usize, m: i64, f: f64, o: i64) -> bool {
    clusters.iter().any(|(st, s)| s.len() as i64 >= m && st.intersection(sites).count() as f64 >= (f * sites.len() as f64).max(1.0) && (total - s.len()) as i64 >= o)
}

pub fn confirm(calls: &str, dump: &str, out: &str, bar: &str) -> Result<()> {
    let b: Vec<&str> = bar.split(',').collect();
    ensure!(b.len() >= 3, "--bar takes SHARE,READS,OTHER");
    let (f, m, o): (f64, i64, i64) = (b[0].trim().parse()?, b[1].trim().parse()?, b[2].trim().parse()?);
    let d = Tsv::read(dump)?;
    let (dl, da, dr) = (d.col("locus")?, d.col("alleles")?, d.col("read_names")?);
    let mut per: IndexMap<&str, Vec<(Set, Set)>> = IndexMap::new();
    for r in &d.rows {
        per.entry(&r[dl]).or_default().push((sites(&r[da]), set(&r[dr])));
    }
    let cl: FxHashMap<&str, (Vec<(Set, Set)>, usize)> = per.iter().map(|(l, v)| (*l, (merge(v), v.iter().flat_map(|x| x.1.iter()).collect::<FxHashSet<_>>().len()))).collect();
    let c = Tsv::read(calls)?;
    let (cl_locus, cl_sites) = (c.col("locus")?, c.col("sites")?);
    let mut n: IndexMap<&str, usize> = IndexMap::new();
    let mut text = c.head.join("\t") + "\tsecond_reads\tsecond_individual\n";
    let empty = (Vec::new(), 0);
    for r in &c.rows {
        let (k, tot) = cl.get(r[cl_locus].as_str()).unwrap_or(&empty);
        let st: Set = r[cl_sites].split(',').filter(|t| !t.is_empty()).collect();
        let lab = if *tot < 10 { "not_judged" } else if confirmed(&st, k, *tot, m, f, o) { "confirmed" } else { "not_confirmed" };
        *n.entry(lab).or_default() += 1;
        text += &format!("{}\t{tot}\t{lab}\n", r[..c.head.len()].join("\t"));
    }
    rustle::put_file(out, &text)?;
    println!("calls {} {{{}}}", n.values().sum::<usize>(), n.iter().map(|(k, v)| format!("'{k}': {v}")).collect::<Vec<_>>().join(", "));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tsv(head: &str, rows: &[String]) -> Tsv {
        Tsv { head: head.split('\t').map(str::to_string).collect(), rows: rows.iter().map(|r| r.split('\t').map(str::to_string).collect()).collect() }
    }
    fn names(p: &str, n: usize) -> String { (0..n).map(|i| format!("{p}{i}")).collect::<Vec<_>>().join(",") }

    /// the selftests of placed_sequences.py, place_reassign.py's asserts, linked_divergence.py and second_individual.py
    #[test]
    fn the_scripts_selftests_hold() {
        assert_eq!(features("1501ST,1583SG,1600D1", "1001ST,1501ST,2000SA").unwrap(), (3, 2, 1000));
        assert_eq!(features("reference", ".").unwrap(), (0, 0, 1));
        let s = |v: &[&'static str]| v.iter().copied().collect::<Set>();
        let m = merge(&[(s(&["1", "2", "3", "4"]), s(&["a"])), (s(&["1", "2"]), s(&["b"])), (s(&["9"]), s(&["c"])), (s(&[]), s(&["d"])), (s(&[]), s(&["e"]))]);
        assert_eq!(m.iter().map(|x| x.1.len()).collect::<Vec<_>>(), [2, 1, 1, 1]);

        let det = tsv("group\tloci\tprimary_names", &[format!("G\tL\t{}", names("p", 30))]);
        let dump = tsv("locus\talleles\tsites_covered\tread_names", &[
            format!("L\t100SA,200SC\t100SA,200SC,900ST\t{}", names("a", 15)),
            format!("L\t100SA,200SC,900ST\t100SA,200SC,900ST\t{}", names("b", 8)),
            format!("L\treference\t100SA,200SC,900ST\t{}", names("r", 40)),
        ]);
        let c = call_clusters(&det, &dump, 1.0, 20, 20).unwrap();
        assert!(c.len() == 1 && c[0][4] == "23" && c[0][8].matches('r').count() == 40 && c[0][5] == "2.50" && c[0][9] == "100SA,200SC", "{c:?}");
        assert!(call_clusters(&det, &dump, 1.0, 30, 20).unwrap().is_empty() && call_clusters(&det, &dump, 1.0, 20, 31).unwrap().is_empty());

        assert_eq!(median_read(&[("a", 5), ("b", 9), ("c", 7)]), "c");
        assert_eq!(median_read(&[("a", 5), ("b", 9)]), "a");
        assert_eq!(edited(b"ACGTACGT", 100, &["103SA", "105IGG", "107D2", "999ST"]).unwrap(), b"ACATGGAC");
        assert_eq!(edited(b"ACGT", 0, &["2D2", "3SA"]).unwrap(), b"ACAT"); // the overlapped deletion is left out
        let mut st = vec![100; 39];
        st.push(5);
        let mut en = vec![900; 39];
        en.push(5000);
        assert_eq!(window(&st, &en, &[400, 500], 10), (90, 910)); // one read in forty that runs on is left out
        assert_eq!(window(&[], &[], &[400, 500], 10), (389, 510));

        // references: 0 = K, 1 = chr1, 2 = K2
        assert_eq!(lead_on(&[(0, 9), (1, 5)], Some(0), &[0]), Some(4));
        assert_eq!(lead_on(&[(0, 9), (2, 9), (1, 9)], Some(0), &[0, 2]), Some(0));
        assert_eq!(lead_on(&[(0, 8), (2, 9)], Some(0), &[0, 2]), None);
        assert_eq!(lead_on(&[(1, 5)], Some(0), &[0]), None);
        let (a1, a2, a3, r1, r2) = (vec![(0, 100), (1, 80)], vec![(0, 100), (1, 95)], vec![(1, 90)], vec![(1, 50)], vec![(0, 50), (1, 40)]);
        let sm = summarise(&[Some(&a1), Some(&a2), Some(&a3)], &[Some(&r1), Some(&r2), None], Some(0), &[0], 0.01, 2);
        assert_eq!((sm.cluster, sm.on, sm.gt10, sm.other, sm.took, sm.call, sm.pull.as_str()), (3, 2, 1, 2, 1, "pulls_locus", "0.5000"));
        let tie = vec![(0, 9), (1, 9)];
        assert_eq!(summarise(&[Some(&tie)], &[], Some(0), &[0], 0.01, 20).on, 0); // a tie is not a move
        assert_eq!(summarise(&[Some(&a1)], &[Some(&r1), Some(&r2)], Some(0), &[0], 0.01, 20).call, "alone");
        assert_eq!(summarise(&[Some(&a1)], &[Some(&r1)], Some(0), &[0], 0.01, 1).call, "apart");

        let rest: Vec<Hall> = vec![(Some(Feat { clip: 0.0, chain: vec![(200, 300)], nm: 1 }), None); 20];
        let cl: Vec<Hall> = vec![(Some(Feat { clip: 0.3, chain: vec![(200, 300), (400, 500)], nm: 10 }), Some(20)); 5];
        fn r(v: &[Hall]) -> Vec<&Hall> { v.iter().collect() }
        let o = cluster_feats(&r(&cl), &r(&rest));
        assert!((o[0].unwrap() - 0.3).abs() < 1e-9 && o[1] == Some(1.0) && o[2] == Some(0.5) && rule_c(&o) == (2, "yes"), "{o:?}");
        let o = cluster_feats(&r(&rest[..5]), &r(&rest));
        assert!(o == [Some(0.0); 3] && rule_c(&o) == (0, "no"));
        assert!(cluster_feats(&r(&rest[..5]), &r(&rest[..3]))[1].is_none() && cluster_feats(&r(&[(None, Some(3))]), &r(&rest))[2].is_none());

        let k = [(s(&["1SA", "2SC", "3SG"]), s(&["a", "b", "c", "d", "e"])), (s(&[]), s(&["x", "y", "z"]))];
        assert!(confirmed(&s(&["1SA", "2SC"]), &k, 11, 5, 0.5, 5) && !confirmed(&s(&["1SA", "2SC"]), &k, 8, 5, 0.5, 5) && !confirmed(&s(&["7SA", "8SC", "1SA"]), &k, 11, 5, 0.5, 5));
        assert!(!confirmed(&s(&["1SA"]), &[(s(&["1SA"]), s(&["a", "b", "c", "d"]))], 20, 5, 0.5, 5));
    }

    #[test]
    fn confirm_labels_the_calls_of_the_scripts_selftest() {
        let d = std::env::temp_dir().join(format!("placed_confirm_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        std::fs::write(p("c"), "group\tlocus\tsites\nG\tL\t1SA,2SC\nG\tM\t5SA\nG\tK\t1SA,2SC\n").unwrap();
        std::fs::write(p("d"), "locus\talleles\tread_names\nL\t1SA,2SC\ta,b,c,d,e\nL\treference\tf,g,h,i,j\nM\t5SA\ta,b\nK\t9SA\ta,b,c,d,e,f\nK\treference\tg,h,i,j\n").unwrap();
        confirm(&p("c"), &p("d"), &p("o"), "0.5,5,0").unwrap();
        assert_eq!(std::fs::read_to_string(p("o")).unwrap(), "group\tlocus\tsites\tsecond_reads\tsecond_individual\nG\tL\t1SA,2SC\t10\tconfirmed\nG\tM\t5SA\t2\tnot_judged\nG\tK\t1SA,2SC\t10\tnot_confirmed\n");
        std::fs::remove_dir_all(&d).unwrap();
    }
}

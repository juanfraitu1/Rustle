//! `rustle psi-bunches`: PSI of introns within bunches, with the range placement ties allow (driver stage `psi`; `rustle usage` reads
//! its --introns table). `rustle psi-family`: those rows keyed by the exon columns of a family, so one junction is read across
//! the copies.
//!
//! Bunch = the introns that share a donor, or that share an acceptor, on one strand (MntJULiP's unit, Yang 2022; an intron can
//! sit in one bunch of each kind). PSI of an intron = its reads over the reads of its bunch. Introns are read from the
//! alignments (CIGAR N), not from the GTF, so reads the assembler's filters dropped count too; the strand is the read's.
//! A read's records = its primary plus the secondaries whose score (minimap2's ms) ties the primary's band, the bands of
//! eq-classes: exact = score equal to the read's best, wide (suffix _w) = within --window of it, or >= --ratio x best. Per band:
//!     placed      reads whose every record in the band carries the intron (a read with one record: that record)
//!     max         reads with any record in the band carrying it
//!     psi_placed  placed / the bunch's placed (NA when the bunch has none)
//!     psi_lo      placed / (placed + the other introns' max)      the lowest PSI the tied reads allow
//!     psi_hi      max / (max + the other introns' placed)         the highest
//! A wide [psi_lo, psi_hi] means the PSI is not measurable from these alignments. `placed` is where reads align best, NOT
//! origin: reads of a copy the reference lacks sit on their nearest copy, inside `placed`. Intron retention is not seen (no read
//! spans a retained intron). Kept: introns with max_w >= --min-reads in bunches of >= 2 kept introns. locus / in_gtf: the GTF
//! gene_id holding the intron (else the commonest among the bunch's introns, else `.`), and whether a transcript has the intron.
//! With --contigs, tied records on other contigs are not seen: a read whose primary is there is skipped, one whose primary is here
//! counts as if its other records did not exist.
use super::eq_classes::{Band, Ties};
use super::{contigs_of, each_record, int, lines, parse, windows, Iv};
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::{put_file as put, quoted};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::BufRead as _;

/// An intron: contig (its rank among the sorted names, so keys sort as the script's tuples), strand, first and last base (1-based).
type Key = (u32, u8, i64, i64);
/// A record of a tied read: read, is its score the best (or the record the primary), its introns.
type Tied = (Vec<u8>, bool, Vec<Key>);

/// The introns of the GTF's transcripts -> gene_id (a later transcript's gene replaces an earlier one's).
fn gtf_introns(gtf: &str, id: &HashMap<&str, u32>) -> Result<HashMap<Key, String>> {
    let mut ex: IndexMap<(String, String), (Vec<Iv>, String, String)> = IndexMap::new(); // an id can recur on another contig
    for l in lines(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let attr = |k: &str| quoted(f[8], k).with_context(|| format!("{gtf}: an exon line without {k}: {l}"));
            let e = ex.entry((f[0].to_string(), attr("transcript_id \"")?.to_string())).or_default();
            e.0.push((int(f[3])?, int(f[4])?));
            (e.1, e.2) = (f[6].to_string(), attr("gene_id \"")?.to_string());
        }
    }
    let mut out = HashMap::new();
    for ((c, _), (mut e, st, g)) in ex {
        e.sort_unstable();
        // a read's strand is + or -, and it lies on a contig of the BAM: other introns can match none
        if let (Some(c), true) = (id.get(c.as_str()), st == "+" || st == "-") {
            for w in e.windows(2) {
                out.insert((*c, st.as_bytes()[0], w[0].1 + 1, w[1].0 - 1), g.clone());
            }
        }
    }
    Ok(out)
}

fn scan(bam: &str, (contig, lo, hi): (&str, u64, u64), c: u32, ties: &Ties, band: Band) -> Result<(HashMap<Key, u64>, Vec<Tied>)> {
    let (mut solo, mut tied) = (HashMap::new(), Vec::new());
    each_record(bam, contig, lo, hi, |rec, _| {
        let Some(r) = parse(rec)? else { return Ok(()) };
        let name: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
        let best = ties.get(name).map(|t| t.0);
        let ms = || r.ms.with_context(|| format!("a secondary record of {} has no ms tag", String::from_utf8_lossy(name)));
        match best {
            None if r.secondary => return Ok(()),
            Some(b) if r.secondary && (ms()? as f64) < band.floor(b) => return Ok(()),
            _ => {}
        }
        let keys = r.junctions.iter().map(|j| (c, r.strand.as_bytes()[0], j.0 + 1, j.1 - 1));
        match best {
            None => keys.for_each(|k| *solo.entry(k).or_default() += 1),
            Some(b) => tied.push((name.to_vec(), !r.secondary || ms()? == b, keys.collect())),
        }
        Ok(())
    })?;
    Ok((solo, tied))
}

/// Per intron placed, max, placed_w, max_w. `tied` = one entry per record in the wide band.
fn tally(solo: &HashMap<Key, u64>, tied: &[Tied]) -> HashMap<Key, [i64; 4]> {
    let mut cnt: HashMap<Key, [i64; 4]> = solo.iter().map(|(k, n)| (*k, [*n as i64; 4])).collect();
    let mut recs: HashMap<&[u8], Vec<(bool, &[Key])>> = HashMap::new();
    for (q, exact, keys) in tied {
        recs.entry(q.as_slice()).or_default().push((*exact, keys.as_slice()));
    }
    for rs in recs.values() {
        if !rs.iter().any(|r| r.0) {
            continue; // the primary is on a contig --contigs left out: its secondaries alone say nothing
        }
        for off in [0, 2] {
            let sets: Vec<&[Key]> = rs.iter().filter(|r| r.0 || off == 2).map(|r| r.1).collect();
            let any: BTreeSet<Key> = sets.iter().flat_map(|s| s.iter().copied()).collect();
            for k in any {
                let c = cnt.entry(k).or_default();
                c[off + 1] += 1;
                c[off] += sets.iter().all(|s| s.contains(&k)) as i64;
            }
        }
    }
    cnt
}

/// (psi_placed, psi_lo, psi_hi) of an intron with placed p / max m in a bunch whose sums are sp / sm; None = undefined.
fn psi(p: i64, m: i64, sp: i64, sm: i64) -> [Option<f64>; 3] {
    let div = |a: i64, b: i64| (b != 0).then(|| a as f64 / b as f64);
    [div(p, sp), div(p, p + (sm - m)), div(m, m + (sp - p))]
}

fn fmt(v: Option<f64>) -> String {
    v.map_or("NA".to_string(), |v| format!("{v:.4}"))
}

struct Row {
    bunch: String,
    donor: bool,
    key: Key,
    locus: String,
    in_gtf: bool,
    n: usize,
    c: [i64; 4],
    psi: [[Option<f64>; 3]; 2],
}

/// The introns with max_w >= min_reads, in the bunches (shared donor, shared acceptor) of two or more.
fn bunch_rows(cnt: &HashMap<Key, [i64; 4]>, known: &HashMap<Key, String>, names: &[String], min_reads: i64) -> Vec<Row> {
    let mut groups: BTreeMap<(u32, i64, u8, bool), Vec<Key>> = BTreeMap::new(); // contig, site, strand, donor (acceptor first)
    for (k, _) in cnt.iter().filter(|(_, c)| c[3] >= min_reads) {
        let (don, acc) = if k.1 == b'+' { (k.2, k.3) } else { (k.3, k.2) };
        groups.entry((k.0, don, k.1, true)).or_default().push(*k);
        groups.entry((k.0, acc, k.1, false)).or_default().push(*k);
    }
    let mut rows = Vec::new();
    for ((chrom, pos, st, donor), mut ks) in groups {
        if ks.len() < 2 {
            continue;
        }
        ks.sort_unstable();
        let mut loci: HashMap<&str, usize> = HashMap::new();
        ks.iter().filter_map(|k| known.get(k)).for_each(|g| *loci.entry(g.as_str()).or_default() += 1);
        let fallback = loci.iter().min_by_key(|(g, n)| (std::cmp::Reverse(**n), **g)).map_or(".", |x| *x.0); // the commonest gene of the bunch
        let sums: [i64; 4] = std::array::from_fn(|i| ks.iter().map(|k| cnt[k][i]).sum());
        for k in &ks {
            let c = cnt[k];
            rows.push(Row {
                bunch: format!("{}:{}:{}:{pos}", names[chrom as usize], st as char, if donor { 'D' } else { 'A' }),
                donor,
                key: *k,
                locus: known.get(k).map_or(fallback, String::as_str).to_string(),
                in_gtf: known.contains_key(k),
                n: ks.len(),
                c,
                psi: [psi(c[0], c[1], sums[0], sums[1]), psi(c[2], c[3], sums[2], sums[3])],
            });
        }
    }
    rows
}

/// Per band the bunches, and those where some intron's [psi_lo, psi_hi] is wider than 0.1.
fn summary(rows: &[Row]) -> Vec<String> {
    ["exact", "wide"]
        .iter()
        .enumerate()
        .map(|(o, name)| {
            let all: HashSet<&str> = rows.iter().map(|r| r.bunch.as_str()).collect();
            let loose: HashSet<&str> = rows.iter().filter(|r| !matches!((r.psi[o][1], r.psi[o][2]), (Some(lo), Some(hi)) if hi - lo <= 0.1)).map(|r| r.bunch.as_str()).collect();
            format!("{name}: {} bunches, {} with a PSI range wider than 0.1 ({:.4})", all.len(), loose.len(), loose.len() as f64 / all.len().max(1) as f64)
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
pub fn psi_bunches(gtf: &str, bam: &str, ties: &Ties, out: &str, band: Band, min_reads: i64, threads: usize, contigs: Option<&str>, introns: Option<&str>) -> Result<()> {
    let mut all = contigs_of(bam)?;
    if let Some(c) = contigs {
        all = c.split(',').map(|w| all.iter().find(|x| x.0 == w).cloned().with_context(|| format!("{bam} has no contig {w}"))).collect::<Result<_>>()?;
    }
    let mut names: Vec<String> = all.iter().map(|c| c.0.clone()).collect();
    names.sort_unstable();
    let id: HashMap<&str, u32> = names.iter().enumerate().map(|(i, n)| (n.as_str(), i as u32)).collect();
    let known = gtf_introns(gtf, &id)?;
    let pool = rustle::pool(threads)?;
    let parts: Vec<(HashMap<Key, u64>, Vec<Tied>)> = pool.install(|| windows(bam, &all, 20_000_000).par_iter().map(|w| scan(bam, *w, id[w.0], ties, band)).collect::<Result<_>>())?;
    let (mut solo, mut tied): (HashMap<Key, u64>, Vec<Tied>) = Default::default();
    for (s, t) in parts {
        s.into_iter().for_each(|(k, n)| *solo.entry(k).or_default() += n);
        tied.extend(t);
    }
    let cnt = tally(&solo, &tied);
    let rows = bunch_rows(&cnt, &known, &names, min_reads);
    let mut text = String::from("bunch\tanchor\tchrom\tstrand\tstart\tend\tlocus\tin_gtf\tn_introns\tplaced\tmax\tpsi_placed\tpsi_lo\tpsi_hi\tplaced_w\tmax_w\tpsi_placed_w\tpsi_lo_w\tpsi_hi_w\n");
    for r in &rows {
        let (k, anchor) = (r.key, if r.donor { "donor" } else { "acceptor" });
        text += &format!("{}\t{anchor}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.bunch, names[k.0 as usize], k.1 as char, k.2, k.3, r.locus, r.in_gtf as u8, r.n);
        for o in 0..2 {
            text += &format!("\t{}\t{}\t{}\t{}\t{}", r.c[2 * o], r.c[2 * o + 1], fmt(r.psi[o][0]), fmt(r.psi[o][1]), fmt(r.psi[o][2]));
        }
        text.push('\n');
    }
    put(out, &text)?;
    if let Some(p) = introns {
        // every intron some record in the wide band carries: what the table drops is here, for psi-family
        let mut ks: Vec<(&Key, &[i64; 4])> = cnt.iter().filter(|(_, c)| c[3] >= 1).collect();
        ks.sort_unstable_by_key(|(k, _)| (k.0, k.2, k.3, k.1));
        let mut text = String::from("chrom\tstrand\tstart\tend\tplaced\tmax\tplaced_w\tmax_w\n");
        for (k, c) in ks {
            text += &format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", names[k.0 as usize], k.1 as char, k.2, k.3, c[0], c[1], c[2], c[3]);
        }
        put(p, &text)?;
    }
    let kept: HashSet<Key> = rows.iter().map(|r| r.key).collect();
    println!(
        "{} introns in the reads, {} with >= {min_reads} reads, {} in bunches ({} in the GTF); tied reads {}",
        cnt.len(),
        cnt.values().filter(|c| c[3] >= min_reads).count(),
        kept.len(),
        kept.iter().filter(|k| known.contains_key(*k)).count(),
        tied.iter().map(|t| t.0.as_slice()).collect::<HashSet<_>>().len()
    );
    println!("{}", summary(&rows).join("\n"));
    Ok(())
}

// ---- psi-family ----
//
// PSI.tsv = psi-bunches' table; columns.tsv = exon-map's exon columns (exons of a family's members that match each
// other). An intron is keyed when both its flanking bases lie in column exons of one member on the intron's strand:
// key = (family, anchor, col_anchor, col_other), the column of the bunch's shared site and the column the intron leads to,
// so "from C5 to C6" at one copy is set beside "from C5 to C6" at another. Only the member's own exons (the representative
// transcript `families` chose) are in columns: junctions into other exons are not keyed. Rows = the psi rows that key, plus
//     bunch_placed_w  reads certain in this bunch (the sum of placed_w over all its introns, keyed or not)
//     n_copies        members with a row under this key
//     differs         1 when this copy's wide range [psi_lo_w, psi_hi_w] for the key lies wholly above or below another
//                     copy's, both bunches holding >= --min-bunch (default 20) certain reads: a difference the placement
//                     ties cannot explain, of any size (most ranges are points, so filter on the PSI columns for a size).
//                     A copy's range = that of its deepest bunch under the key, summed over that bunch's introns under the
//                     key (shifted sites inside one exon pair); rows of its other bunches carry 0. No test: counts are not
//                     replicated. n_copies and differs see only the rows the psi stage kept (an intron needs 3 reads).
// Added rows (with --introns and --paf), after the keyed ones, for a member that owns both columns of a key and has no row
// under it (the psi stage keeps an intron only with 3 reads and a second intron at one of its sites):
//   - its own introns between its exons of the two columns, read from the dump with their real counts (a junction alone at
//     its sites, or shifted a few bases against the other copies', is the copy's use of the key, as in the keyed rows): one
//     row each, those of its deepest anchor site, the copy's range = their sum;
//   - when it has none: the junction of the key's most-read copy carried over through the pair's alignment (the bases
//     between the images of the two flanking exonic bases; first record, by matching bases and agreeing with the two
//     strands, that maps both). No image: counted as not located. An image whose flanks are not in the copy's exons of the
//     two columns: counted as off its exons. Neither gets a row.
// A row is written only with >= --min-bunch certain reads on the introns leaving the row's anchor site. Counts and PSI
// come from the dump over ALL introns at that site; locus `.`, in_gtf 0, n_copies and differs 0.
//     silent          1 on a carried-over junction (no read carries it: range [0, 0]); 0 on every other row
//     n_eligible      copies under the key with >= --min-bunch certain reads, added rows included
//     range_lo, range_hi   the copy's wide range under the key (every row of the copy carries it)
//     gap             range_lo minus the lowest range_hi among the other eligible copies (> 0: this copy lies wholly above
//                     one of them); NA when the copy is not eligible or has no eligible partner.
// `placed` is where reads align best, not origin (top of this file).

const MIN_INTRON: i64 = 20; // a projected junction shorter than this is not a junction

/// An exon of a column: start, end (1-based closed), family, member, column, class.
type Col = (i64, i64, String, String, String, String);
type Cols = IndexMap<(String, String), Vec<Col>>;

/// The column exons per (contig, strand of the member), sorted; `.` = a member the GFF lacks.
fn load_columns(columns: &str, gff: &str) -> Result<Cols> {
    let mut strand: HashMap<String, String> = HashMap::new();
    for l in lines(gff)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "gene" {
            strand.insert(format!("{}:{}-{}", f[0], f[3], f[4]), f[6].to_string());
        }
    }
    let mut out = Cols::new();
    for l in lines(columns)?.lines().skip(1) {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 8, "{columns}: a line of {} columns", f.len());
        for x in f[8].split(',') {
            // MEMBER#I:START-END, MEMBER = CONTIG:FROM-TO
            let (mem, a, b) = x.rsplit_once('#').and_then(|(m, r)| r.split_once(':')?.1.split_once('-').map(|(a, b)| (m, a, b))).with_context(|| format!("{columns}: not an exon: {x}"))?;
            let key = (mem.rsplit_once(':').map_or(mem, |x| x.0).to_string(), strand.get(mem).cloned().unwrap_or(".".to_string()));
            out.entry(key).or_default().push((int(a)? + 1, int(b)?, f[0].to_string(), mem.to_string(), f[2].to_string(), f[3].to_string()));
        }
    }
    out.values_mut().for_each(|v| v.sort());
    Ok(out)
}

/// Aligned segments (src0, src1, dst at src0, direction): dst = dst_at_src0 + direction * (src - src0).
type Seg = (i64, i64, i64, i64);
/// "SRC\tDST" -> the records of the pair, most matching bases first: segments, 1-based start of SRC and of DST.
type Pairs = HashMap<String, Vec<(Vec<Seg>, i64, i64)>>;



/// The image of base `p`, when a segment holds it.
fn point(segs: &[Seg], p: i64) -> Option<i64> {
    let s = segs.get(segs.partition_point(|s| s.0 <= p).checked_sub(1)?)?;
    (p < s.1).then(|| s.2 + s.3 * (p - s.0))
}

/// The PAF records between two different members (member -> strand), both directions. A
/// record against the two members' strands is skipped.
fn load_pair_records(paf: &str, members: &HashMap<&str, &str>) -> Result<Pairs> {
    let mut out: HashMap<String, Vec<(i64, Vec<Seg>, i64, i64)>> = HashMap::new();
    let start = |k: &str| int(k.rsplit_once(':').map_or("", |x| x.1).split('-').next().unwrap_or(""));
    let stranded = |s: &str| s == "+" || s == "-";
    for l in lines(paf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        let Some(cg) = f.get(12..).and_then(|x| x.iter().find_map(|x| x.strip_prefix("cg:Z:"))).filter(|c| !c.is_empty()) else { continue };
        let (a, b, plus) = (f[0], f[5], f[4] == "+");
        let (Some(sa), Some(sb), false) = (members.get(a), members.get(b), a == b) else { continue };
        if stranded(sa) && stranded(sb) && plus != (sa == sb) {
            continue;
        }
        let bl = rustle::cigar_blocks(cg, int(f[2])?, int(f[3])?, int(f[7])?, plus);
        out.entry(format!("{a}\t{b}")).or_default().push((int(f[9])?, rustle::seg_map(&bl, plus, true), start(a)?, start(b)?));
        out.entry(format!("{b}\t{a}")).or_default().push((int(f[9])?, rustle::seg_map(&bl, plus, false), start(b)?, start(a)?));
    }
    Ok(out
        .into_iter()
        .map(|(k, mut v)| {
            v.sort_by_key(|r| -r.0);
            (k, v.into_iter().map(|r| (r.1, r.2, r.3)).collect())
        })
        .collect())
}

/// The junction on `dst` that matches intron [start, end] of `src`: the bases between the
/// images of the two exonic bases flanking it, through the first record that maps both. None: no such record, or too short.
fn project_intron(records: &Pairs, src: &str, dst: &str, start: i64, end: i64) -> Option<Iv> {
    for (segs, s0, d0) in records.get(&format!("{src}\t{dst}"))? {
        if let (Some(x), Some(y)) = (point(segs, start - 1 - s0), point(segs, end + 1 - s0)) {
            let (lo, hi) = ((x + d0).min(y + d0), (x + d0).max(y + d0));
            return (hi - lo - 1 >= MIN_INTRON).then_some((lo + 1, hi - 1));
        }
    }
    None
}

/// The introns of psi-bunches' --introns dump on one (contig, strand).
#[derive(Default)]
struct Dump {
    list: Vec<Iv>,                    // sorted
    cnt: HashMap<Iv, [i64; 4]>,       // placed, max, placed_w, max_w
    site: [HashMap<i64, [i64; 4]>; 2], // the sums over the introns sharing an acceptor [0] / a donor [1] position
}
type Introns = HashMap<(String, String), Dump>;

/// the position of an intron's donor or acceptor end
fn site_of(plus: bool, donor: bool, (s, e): Iv) -> i64 {
    if donor == plus { s } else { e }
}

fn load_introns(path: &str) -> Result<Introns> {
    let mut out = Introns::new();
    for l in lines(path)?.lines().skip(1) {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 7, "{path}: a line of {} columns", f.len());
        out.entry((f[0].to_string(), f[1].to_string())).or_default().cnt.insert((int(f[2])?, int(f[3])?), [int(f[4])?, int(f[5])?, int(f[6])?, int(f[7])?]);
    }
    for ((_, st), d) in out.iter_mut() {
        d.list = d.cnt.keys().copied().collect();
        d.list.sort_unstable();
        for (k, c) in &d.cnt {
            for donor in [false, true] {
                let s = d.site[donor as usize].entry(site_of(st == "+", donor, *k)).or_default();
                (0..4).for_each(|i| s[i] += c[i]);
            }
        }
    }
    Ok(out)
}

/// psi-bunches' table: column names and rows, as text.
struct Tab {
    col: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Tab {
    fn read(path: &str) -> Result<Tab> {
        let mut ls = lines(path)?.lines();
        let head = ls.next().with_context(|| format!("{path} is empty"))??;
        let col: HashMap<String, usize> = head.split('\t').enumerate().map(|(i, c)| (c.to_string(), i)).collect();
        let rows: Vec<Vec<String>> = ls.map(|l| Ok(l?.split('\t').map(str::to_string).collect())).collect::<Result<_>>()?;
        for c in "bunch anchor chrom strand start end locus in_gtf placed max psi_placed psi_lo psi_hi placed_w max_w psi_placed_w psi_lo_w psi_hi_w".split(' ') {
            ensure!(col.contains_key(c), "{path} has no column {c}");
        }
        ensure!(rows.iter().all(|r| r.len() == col.len()), "{path}: a line with another number of columns than the header");
        Ok(Tab { col, rows })
    }
    fn s(&self, r: usize, c: &str) -> &str {
        &self.rows[r][self.col[c]]
    }
    fn i(&self, r: usize, c: &str) -> Result<i64> {
        int(self.s(r, c))
    }
}

/// family, anchor (donor | acceptor), the column of the bunch's shared site, the column the intron leads to
type Key4<'a> = (&'a str, &'a str, &'a str, &'a str);
/// a copy under a key: its wide range (lo, hi), the certain reads and the name of its deepest bunch
type Members<'a> = IndexMap<Key4<'a>, IndexMap<&'a str, (f64, f64, i64, &'a str)>>;

struct Added<'a> {
    key: Key4<'a>,
    mem: &'a str,
    row: Vec<String>, // the first 26 columns
    silent: bool,
    range: (f64, f64, i64),
}

/// Rows for the members that own a key's two columns and have none under it; `top` = per (key,
/// member) its most-read psi row in its deepest bunch. stats = [not located, image off the copy's exons].
fn added_rows<'a>(members: &Members<'a>, top: &HashMap<(Key4<'a>, &'a str), usize>, cols: &'a Cols, tab: &Tab, introns: &Introns, records: &Pairs, min_bunch: i64, stats: &mut [usize; 2]) -> Result<Vec<Added<'a>>> {
    type Own<'a> = (&'a (String, String), HashMap<&'a str, &'a str>, HashMap<&'a str, Vec<Iv>>); // (contig, strand), class and exons per column
    let mut own: HashMap<&str, BTreeMap<&str, Own>> = HashMap::new();
    for (k, ivs) in cols {
        for (a, b, fam, mem, col, cls) in ivs {
            let o = own.entry(fam.as_str()).or_default().entry(mem.as_str()).or_insert_with(|| (k, HashMap::new(), HashMap::new()));
            o.1.insert(col.as_str(), cls.as_str());
            o.2.entry(col.as_str()).or_default().push((*a, *b));
        }
    }
    let inside = |exons: &[Iv], p: i64| exons.iter().any(|(a, b)| *a <= p && p <= *b);
    let (none, mut out) = (Dump::default(), Vec::new());
    for (key, mm) in members {
        let (fam, anchor, ca, co) = *key;
        let donor = anchor == "donor";
        let u = *mm.iter().max_by_key(|(m, v)| (v.2, **m)).unwrap().0; // the copy with the most reads gives the junction to carry over
        let r = top[&(*key, u)];
        for (&s, (cs, cl, ex)) in own.get(fam).into_iter().flatten() {
            let (Some(xa), Some(xo), false) = (ex.get(ca), ex.get(co), mm.contains_key(&s)) else { continue };
            let (chrom, strand) = (cs.0.as_str(), cs.1.as_str());
            let plus = strand == "+";
            let (left, right) = if donor == plus { (xa, xo) } else { (xo, xa) };
            let d = introns.get(*cs).unwrap_or(&none);
            // the copy's own introns between the two columns, whatever their read count
            let mine: BTreeSet<Iv> = left.iter().flat_map(|(a, b)| &d.list[d.list.partition_point(|k| k.0 < a + 1)..d.list.partition_point(|k| k.0 < b + 2)]).copied().filter(|k| inside(right, k.1 + 1)).collect();
            let at = |k: Iv| d.site[donor as usize].get(&site_of(plus, donor, k)).copied().unwrap_or_default();
            let (ks, silent): (Vec<Iv>, bool) = if !mine.is_empty() {
                let deep = mine.iter().map(|k| site_of(plus, donor, *k)).max_by_key(|p| (at_site(d, donor, *p), -p)).unwrap();
                (mine.iter().copied().filter(|k| site_of(plus, donor, *k) == deep).collect(), false)
            } else {
                let Some(j) = project_intron(records, u, s, tab.i(r, "start")?, tab.i(r, "end")?) else {
                    stats[0] += 1;
                    continue;
                };
                if !(inside(left, j.0 - 1) && inside(right, j.1 + 1)) {
                    stats[1] += 1; // the image does not join the copy's exons of the two columns
                    continue;
                }
                (vec![j], true)
            };
            let sums = at(ks[0]);
            if sums[2] < min_bunch {
                continue;
            }
            let (first, mut lo, mut hi) = (out.len(), 0.0, 0.0);
            for k in &ks {
                let c = d.cnt.get(k).copied().unwrap_or_default();
                let (e, w) = (psi(c[0], c[1], sums[0], sums[1]), psi(c[2], c[3], sums[2], sums[3]));
                lo += w[1].unwrap_or(0.0);
                hi += w[2].unwrap_or(1.0);
                let mut row: Vec<String> = [fam, s, ".", anchor, ca, co, cl[ca], cl[co], chrom, strand].iter().map(|x| x.to_string()).collect();
                row.extend([k.0.to_string(), k.1.to_string(), "0".to_string(), c[0].to_string(), c[1].to_string()]);
                row.extend(e.map(fmt));
                row.extend([c[2].to_string(), c[3].to_string()]);
                row.extend(w.map(fmt));
                row.extend([sums[2].to_string(), "0".to_string(), "0".to_string()]);
                out.push(Added { key: *key, mem: s, row, silent, range: (0.0, 0.0, sums[2]) });
            }
            out[first..].iter_mut().for_each(|a| a.range = (lo, hi.min(1.0), sums[2])); // the copy's range = the sum over its rows
        }
    }
    Ok(out)
}

/// certain reads (placed_w) at a site of the dump
fn at_site(d: &Dump, donor: bool, p: i64) -> i64 {
    d.site[donor as usize].get(&p).map_or(0, |s| s[2])
}

fn exons_at<'a>(ivs: &'a [Col], starts: &[i64], longest: i64, pos: i64) -> Vec<&'a Col> {
    ivs[starts.partition_point(|s| *s < pos - longest)..].iter().take_while(|c| c.0 <= pos).filter(|c| c.1 >= pos).collect()
}

/// The output rows (the keyed psi rows in input order, then the added rows, only with `extra` =
/// the introns dump and the pair records) and how many of them are keyed rows.
fn key_rows(tab: &Tab, cols: &Cols, min_bunch: i64, extra: Option<(&Introns, &Pairs)>, stats: &mut [usize; 2]) -> Result<(Vec<Vec<String>>, usize)> {
    let idx: HashMap<&(String, String), (Vec<i64>, i64)> = cols.iter().map(|(k, v)| (k, (v.iter().map(|c| c.0).collect(), v.iter().map(|c| c.1 - c.0).max().unwrap_or(0)))).collect();
    let num = |v: &str| if v == "NA" { Ok(None) } else { v.parse::<f64>().map(Some).with_context(|| format!("not a number: {v}")) };
    let mut bsum: HashMap<&str, i64> = HashMap::new();
    for r in 0..tab.rows.len() {
        *bsum.entry(tab.s(r, "bunch")).or_default() += tab.i(r, "placed_w")?;
    }
    let mut keyed: Vec<(Key4, &str, &str, &str, usize)> = Vec::new(); // key, member, class of the two columns, row
    let mut rng: BTreeMap<(Key4, &str, &str), [f64; 2]> = BTreeMap::new(); // (key, member, bunch) -> the sums of psi_lo_w, psi_hi_w
    for r in 0..tab.rows.len() {
        let k = (tab.s(r, "chrom").to_string(), tab.s(r, "strand").to_string());
        let Some(ivs) = cols.get(&k) else { continue };
        let (starts, longest) = &idx[&k];
        let (left, right) = (exons_at(ivs, starts, *longest, tab.i(r, "start")? - 1), exons_at(ivs, starts, *longest, tab.i(r, "end")? + 1));
        let (anchor, bunch) = (tab.s(r, "anchor"), tab.s(r, "bunch"));
        let (anc, oth) = if (k.1 == "+") == (anchor == "donor") { (left, right) } else { (right, left) };
        let (lo, hi) = (num(tab.s(r, "psi_lo_w"))?, num(tab.s(r, "psi_hi_w"))?);
        for a in &anc {
            for o in oth.iter().filter(|o| o.3 == a.3) {
                let key = (a.2.as_str(), anchor, a.4.as_str(), o.4.as_str());
                keyed.push((key, a.3.as_str(), a.5.as_str(), o.5.as_str(), r));
                let g = rng.entry((key, a.3.as_str(), bunch)).or_default();
                g[0] += lo.unwrap_or(0.0);
                g[1] += hi.unwrap_or(1.0);
            }
        }
    }
    let mut members = Members::new();
    for ((key, mem, b), [lo, hi]) in &rng {
        let mm = members.entry(*key).or_default();
        if mm.get(mem).map_or(true, |x| bsum[b] > x.2) {
            mm.insert(*mem, (*lo, hi.min(1.0), bsum[b], *b));
        }
    }
    let mut top: HashMap<(Key4, &str), usize> = HashMap::new();
    for (key, mem, _, _, r) in &keyed {
        let more = match top.get(&(*key, *mem)) {
            Some(t) => tab.i(*r, "placed_w")? > tab.i(*t, "placed_w")?,
            None => true,
        };
        if tab.s(*r, "bunch") == members[key][mem].3 && more {
            top.insert((*key, *mem), *r);
        }
    }
    let add = match extra {
        Some((introns, records)) => added_rows(&members, &top, cols, tab, introns, records, min_bunch, stats)?,
        None => Vec::new(),
    };
    let mut rng_of: HashMap<(Key4, &str), (f64, f64, i64)> = members.iter().flat_map(|(key, mm)| mm.iter().map(move |(mem, v)| ((*key, *mem), (v.0, v.1, v.2)))).collect();
    rng_of.extend(add.iter().map(|a| ((a.key, a.mem), a.range)));
    let mut elig: HashMap<Key4, Vec<(&str, f64)>> = HashMap::new(); // per key: the copies with enough certain reads, and their range_hi
    for ((key, mem), (_, hi, n)) in &rng_of {
        if *n >= min_bunch {
            elig.entry(*key).or_default().push((*mem, *hi));
        }
    }
    // silent, n_eligible, range_lo, range_hi, gap
    let tail = |key: Key4, mem: &str, silent: bool| -> [String; 5] {
        let ((lo, hi, _), e) = (rng_of[&(key, mem)], elig.get(&key).map(Vec::as_slice).unwrap_or(&[]));
        let others = e.iter().filter(|x| x.0 != mem).map(|x| x.1).fold(f64::INFINITY, f64::min);
        let gap = if e.len() > 1 && e.iter().any(|x| x.0 == mem) { format!("{:.4}", lo - others) } else { "NA".to_string() };
        [(silent as u8).to_string(), e.len().to_string(), format!("{lo:.4}"), format!("{hi:.4}"), gap]
    };
    let mut out = Vec::new();
    for (key, mem, ca, co, r) in &keyed {
        let (lo, hi, n, b) = members[key][mem];
        let d = b == tab.s(*r, "bunch") && n >= min_bunch && members[key].iter().any(|(m, x)| m != mem && x.2 >= min_bunch && (lo > x.1 || hi < x.0));
        let mut row: Vec<String> = [key.0, *mem, tab.s(*r, "locus"), key.1, key.2, key.3, *ca, *co].iter().map(|x| x.to_string()).collect();
        row.extend("chrom strand start end in_gtf placed max psi_placed psi_lo psi_hi placed_w max_w psi_placed_w psi_lo_w psi_hi_w".split(' ').map(|c| tab.s(*r, c).to_string()));
        row.extend([bsum[tab.s(*r, "bunch")].to_string(), members[key].len().to_string(), (d as u8).to_string()]);
        row.extend(tail(*key, *mem, false));
        out.push(row);
    }
    for a in &add {
        out.push(a.row.iter().cloned().chain(tail(a.key, a.mem, a.silent)).collect());
    }
    Ok((out, keyed.len()))
}

const HEADER: &str = "family member locus anchor col_anchor col_other class_anchor class_other chrom strand start end in_gtf placed max psi_placed psi_lo psi_hi \
                      placed_w max_w psi_placed_w psi_lo_w psi_hi_w bunch_placed_w n_copies differs silent n_eligible range_lo range_hi gap";

pub fn psi_family(psi: &str, columns: &str, gff: &str, out: &str, min_bunch: i64, introns: Option<&str>, paf: Option<&str>) -> Result<()> {
    let (tab, cols) = (Tab::read(psi)?, load_columns(columns, gff)?);
    let extra = match (introns, paf) {
        (Some(i), Some(p)) => Some((load_introns(i)?, load_pair_records(p, &cols.iter().flat_map(|(k, ivs)| ivs.iter().map(move |c| (c.3.as_str(), k.1.as_str()))).collect())?)),
        _ => None,
    };
    let mut stats = [0; 2];
    let (rows, keyed) = key_rows(&tab, &cols, min_bunch, extra.as_ref().map(|e| (&e.0, &e.1)), &mut stats)?;
    let mut text = HEADER.split(' ').collect::<Vec<_>>().join("\t") + "\n";
    rows.iter().for_each(|r| text += &(r.join("\t") + "\n"));
    put(out, &text)?;
    fn key(r: &Vec<String>) -> [&str; 4] {
        [&r[0], &r[3], &r[4], &r[5]]
    }
    let (old, add) = rows.split_at(keyed);
    let keys = |f: &dyn Fn(&Vec<String>) -> bool| old.iter().filter(|r| f(r)).map(key).collect::<HashSet<_>>().len();
    println!(
        "{keyed} of {} psi rows keyed in {} families; {} junction keys, {} seen in >= 2 copies, {} with copies whose ranges do not overlap (>= {min_bunch} certain reads each)",
        tab.rows.len(),
        old.iter().map(|r| &r[0]).collect::<HashSet<_>>().len(),
        keys(&|_| true),
        keys(&|r| r[24] != "1"),
        keys(&|r| r[25] == "1")
    );
    if extra.is_none() {
        println!("added rows: none (needs --introns and --paf)");
    } else {
        println!(
            "added rows {} (silent {}) for {} keys; {} candidate copies not located, {} with the image off their exons; eligible copies counted with added rows",
            add.len(),
            add.iter().filter(|r| r[26] == "1").count(),
            add.iter().map(key).collect::<HashSet<_>>().len(),
            stats[0],
            stats[1]
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const A: Key = (0, b'+', 101, 200);
    const B: Key = (0, b'+', 101, 300);
    const C: Key = (0, b'+', 251, 300);
    const X: Key = (1, b'+', 11, 90);

    #[test]
    fn bunches_follow_the_script() {
        let t = |q: &str, exact: bool, k: &[Key]| (q.as_bytes().to_vec(), exact, k.to_vec());
        let tied = [
            t("r1", true, &[A]), t("r1", true, &[X]),    // exact tie with another locus: tied in both bands
            t("r2", true, &[A]), t("r2", false, &[]),    // near tie with an unspliced record: placed in exact, tied in wide
            t("r3", true, &[A, C]), t("r3", true, &[B]), // two records of one locus, different introns
            t("r4", true, &[A]), t("r4", true, &[A]),    // both records carry it: placed, counted once
            t("r5", false, &[A]),                        // primary on a contig not scanned: skipped
        ];
        let c = tally(&HashMap::from([(A, 10), (B, 2)]), &tied);
        assert_eq!((c[&A], c[&B], c[&C], c[&X]), ([12, 14, 11, 14], [2, 3, 2, 3], [0, 1, 0, 1], [0, 1, 0, 1]));
        let names = ["c1".to_string(), "c2".to_string()];
        let cnt = HashMap::from([(A, [12, 14, 11, 14]), (B, [2, 3, 2, 3]), (C, [0, 1, 0, 1]), (X, [5; 4])]);
        let rows = bunch_rows(&cnt, &HashMap::from([(A, "G1".to_string())]), &names, 3);
        assert_eq!(rows.iter().map(|r| r.bunch.as_str()).collect::<Vec<_>>(), ["c1:+:D:101"; 2]); // A, B share the donor; C is below 3 reads, X is alone
        let (a, b) = (&rows[0], &rows[1]);
        assert_eq!((a.locus.as_str(), a.in_gtf, a.n, b.locus.as_str(), b.in_gtf, a.donor), ("G1", true, 2, "G1", false, true)); // B takes the bunch's locus
        let p = a.psi[0].map(Option::unwrap);
        assert!((p[0] - 12.0 / 14.0).abs() < 1e-9 && (p[1] - 12.0 / 15.0).abs() < 1e-9 && (p[2] - 14.0 / 16.0).abs() < 1e-9);
        let minus = bunch_rows(&HashMap::from([((0, b'-', 101, 200), [3; 4]), ((0, b'-', 101, 300), [3; 4])]), &HashMap::new(), &names, 3);
        assert_eq!((minus[0].bunch.as_str(), minus[0].donor, minus[0].locus.as_str()), ("c1:-:A:101", false, "."));
        assert_eq!((psi(0, 0, 0, 0), psi(0, 4, 3, 7)), ([None; 3], [Some(0.0), Some(0.0), Some(4.0 / 7.0)]));
        assert!(summary(&rows)[0].starts_with("exact: 1 bunches, 0 ") && summary(&bunch_rows(&HashMap::from([(A, [0, 4, 0, 4]), (B, [3; 4])]), &HashMap::new(), &names, 3))[0].starts_with("exact: 1 bunches, 1 with a PSI range wider than 0.1 (1.0000)"));
        assert_eq!((fmt(None), fmt(Some(2.0 / 3.0))), ("NA".to_string(), "0.6667".to_string()));
    }

    fn tmp(name: &str) -> (std::path::PathBuf, impl Fn(&str, &str) -> String) {
        let dir = std::env::temp_dir().join(format!("rustle_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let d = dir.clone();
        (dir, move |n: &str, text: &str| {
            let p = d.join(n).display().to_string();
            std::fs::write(&p, text).unwrap();
            p
        })
    }

    #[test]
    fn gtf_introns_keep_contigs_apart() {
        let (dir, file) = tmp("psi_gtf");
        let ex = |c: &str, s: i64, e: i64| format!("{c}\tx\texon\t{s}\t{e}\t.\t+\t.\tgene_id \"g\"; transcript_id \"t1\";\n");
        let g = file("g.gtf", &(ex("c1", 201, 300) + &ex("c1", 1, 100) + &ex("c2", 151, 180) + &ex("c2", 401, 500) + &ex("c9", 1, 5) + &ex("c9", 9, 20))); // one id on two contigs; c9 is not in the BAM
        let known = gtf_introns(&g, &HashMap::from([("c1", 0), ("c2", 1)])).unwrap();
        assert_eq!(known, HashMap::from([((0, b'+', 101, 200), "g".to_string()), ((1, b'+', 181, 400), "g".to_string())]));
        std::fs::remove_dir_all(dir).unwrap();
    }

    const FULL: &str = "c1:1-500\t500\t0\t500\t-\tc2:1-500\t500\t0\t500\t500\t500\t0\tcg:Z:500=\n"; // x on c1 = 501 - x on c2

    /// member A (+): exons 1-100 (C0), 201-300 (C1), 401-500 (C2); member B (-) on c2: 1-100 (C2), 201-300 (C1), 401-500 (C0)
    fn setup(file: &impl Fn(&str, &str) -> String) -> Cols {
        let gff = file("l.gff3", "c1\t.\tgene\t1\t500\t.\t+\t.\tID=a\nc2\t.\tgene\t1\t500\t.\t-\t.\tID=b\n");
        let mut c = "family\tmembers\tcolumn\tclass\tn_loci\tn_exons\tcollision\tlen_ratio\texons\n".to_string();
        for (i, (a, b, x, y)) in [(0, 100, 400, 500), (200, 300, 200, 300), (400, 500, 0, 100)].iter().enumerate() {
            c += &format!("F1\t2\tC{i}\tcore\t2\t2\t0\t1.00\tc1:1-500#{i}:{a}-{b},c2:1-500#{}:{x}-{y}\n", 2 - i);
        }
        load_columns(&file("c.tsv", &c), &gff).unwrap()
    }

    fn row(bunch: &str, chrom: &str, strand: &str, s: i64, e: i64, placed: i64, lo: f64, hi: f64) -> Vec<String> {
        format!("{bunch} donor {chrom} {strand} {s} {e} G 1 {placed} {placed} NA NA NA {placed} {placed} NA {lo} {hi}").split(' ').map(str::to_string).collect()
    }
    fn tab(rows: &[Vec<String>]) -> Tab {
        let col = "bunch anchor chrom strand start end locus in_gtf placed max psi_placed psi_lo psi_hi placed_w max_w psi_placed_w psi_lo_w psi_hi_w";
        Tab { col: col.split(' ').enumerate().map(|(i, c)| (c.to_string(), i)).collect(), rows: rows.to_vec() }
    }
    fn dump(v: &[(&str, &str, i64, i64, i64)], file: &impl Fn(&str, &str) -> String) -> Introns {
        load_introns(&file("i.tsv", &v.iter().fold("h\n".to_string(), |t, (c, st, s, e, n)| t + &format!("{c}\t{st}\t{s}\t{e}\t{n}\t{n}\t{n}\t{n}\n")))).unwrap()
    }
    fn pairs(text: &str, file: &impl Fn(&str, &str) -> String) -> Pairs {
        load_pair_records(&file("p.paf", text), &HashMap::from([("c1:1-500", "+"), ("c2:1-500", "-"), ("c3:1-490", ".")])).unwrap()
    }

    /// keys, differs, the new columns
    #[test]
    fn keys_and_differs_follow_the_script() {
        let (dir, file) = tmp("psi_keys");
        let cols = setup(&file);
        let k = |c: &str, s: &str| (c.to_string(), s.to_string());
        assert!((cols[&k("c2", "-")][0].0, cols[&k("c2", "-")][0].1) == (1, 100) && cols[&k("c1", "+")][1].4 == "C1");
        let mut rows = vec![
            row("a", "c1", "+", 101, 200, 18, 0.9, 0.95), row("a", "c1", "+", 101, 400, 2, 0.05, 0.1), // A: C0->C1 0.9, C0->C2 skip
            row("b", "c2", "-", 301, 400, 4, 0.1, 0.3), row("b", "c2", "-", 101, 400, 26, 0.7, 0.9),   // B (minus): C0->C1 0.1-0.3, C0->C2
            row("x", "c1", "+", 101, 150, 9, 0.5, 0.5),                                                // acceptor side in no exon
            row("y", "c1", "-", 101, 200, 9, 0.5, 0.5),                                                // antisense: no member on that strand
        ];
        let run = |rows: &[Vec<String>], min: i64| key_rows(&tab(rows), &cols, min, None, &mut [0; 2]).unwrap().0;
        let out = run(&rows, 20);
        assert!(out.len() == 4 && out.iter().all(|r| r.len() == 31) && HEADER.split(' ').count() == 31);
        let by = |out: &[Vec<String>], m: &str, c: &str| out.iter().find(|r| r[1] == m && r[5] == c).unwrap().clone();
        assert_eq!(by(&out, "c1:1-500", "C1")[..8], ["F1", "c1:1-500", "G", "donor", "C0", "C1", "core", "core"]);
        assert_eq!((by(&out, "c2:1-500", "C1")[4].as_str(), &by(&out, "c2:1-500", "C2")[10..12]), ("C0", &["101".to_string(), "400".to_string()][..]));
        assert!(out.iter().all(|r| r[24] == "2" && r[25] == "1" && (r[23] == "20" || r[23] == "30")));
        assert_eq!(by(&out, "c1:1-500", "C1")[26..], ["0", "2", "0.9000", "0.9500", "0.6000"]); // gap 0.9 - 0.3
        assert_eq!(by(&out, "c2:1-500", "C1")[30], "-0.8500"); // 0.1 - 0.95: below its partner
        assert!(run(&rows, 25).iter().all(|r| r[25] == "0")); // A's bunch holds 20 certain reads only
        let mut extra = rows.clone();
        extra.push(row("a2", "c1", "+", 91, 200, 5, 1.0, 1.0)); // a shallower bunch of A (shifted donor in C0): not summed
        let e = run(&extra, 20);
        assert_eq!((e.iter().map(|r| r[25].as_str()).collect::<Vec<_>>(), e[4][23].as_str()), (vec!["1", "1", "1", "1", "0"], "5"));
        rows[2] = row("b", "c2", "-", 301, 400, 4, 0.1, 0.92); // ranges now overlap for C0->C1
        let d = run(&rows, 20);
        assert_eq!((by(&d, "c1:1-500", "C1")[25].as_str(), by(&d, "c1:1-500", "C2")[25].as_str()), ("0", "1"));
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// junctions carried through the pair alignment
    #[test]
    fn projection_follows_the_script() {
        let (dir, file) = tmp("psi_proj");
        let r = pairs(&format!("{FULL}c1:1-500\t500\t0\t500\t+\tc3:1-490\t490\t0\t490\t490\t500\t0\tcg:Z:95=10I395=\n"), &file);
        assert_eq!(project_intron(&r, "c1:1-500", "c2:1-500", 101, 200), Some((301, 400))); // minus: base x maps to 501 - x
        assert_eq!(project_intron(&r, "c2:1-500", "c1:1-500", 301, 400), Some((101, 200))); // and back
        assert_eq!(project_intron(&r, "c1:1-500", "c3:1-490", 201, 300), Some((191, 290))); // past the 10-base insertion in c1
        assert_eq!(project_intron(&r, "c1:1-500", "c3:1-490", 101, 200), None); // exonic base 100 sits in the insertion
        assert_eq!(project_intron(&r, "c1:1-500", "c9:1-9", 101, 200), None); // no record for the pair
        // A is +, B is -: only the - record relates them
        let r = pairs(&(FULL.replace("\t-\t", "\t+\t") + FULL), &file);
        assert!(r["c1:1-500\tc2:1-500"].len() == 1 && project_intron(&r, "c1:1-500", "c2:1-500", 101, 200) == Some((301, 400)));
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// the added rows
    #[test]
    fn added_rows_follow_the_script() {
        let (dir, file) = tmp("psi_added");
        let cols = setup(&file);
        let rows = [row("a", "c1", "+", 101, 200, 18, 0.6, 0.6), row("a", "c1", "+", 101, 400, 12, 0.4, 0.4)]; // A skips C1 at 0.4
        let run = |rows: &[Vec<String>], i: &Introns, p: &Pairs| {
            let mut st = [0; 2];
            (key_rows(&tab(rows), &cols, 20, Some((i, p)), &mut st).unwrap().0, st)
        };
        // B: only C0->C1 from that donor, never the skip: the skip is carried over (silent), its own junction is its row
        let (out, _) = run(&rows, &dump(&[("c2", "-", 301, 400, 40)], &file), &pairs(FULL, &file));
        let skip = out[2..].iter().find(|r| r[5] == "C2").unwrap();
        assert_eq!((skip[1].as_str(), &skip[10..12], skip[26].as_str(), &skip[28..30]), ("c2:1-500", &["101".to_string(), "400".to_string()][..], "1", &["0.0000".to_string(), "0.0000".to_string()][..]));
        let incl = out[2..].iter().find(|r| r[5] == "C1").unwrap();
        assert_eq!((incl[26].as_str(), incl[28].as_str(), incl[29].as_str(), incl[18].as_str(), incl[2].as_str(), incl[24].as_str()), ("0", "1.0000", "1.0000", "40", ".", "0"));
        let a_skip = out[..2].iter().find(|r| r[5] == "C2").unwrap();
        assert_eq!((a_skip[27].as_str(), a_skip[30].as_str()), ("2", "0.4000")); // eligible with the added row; gap 0.4 - 0
        assert_eq!(run(&rows, &dump(&[("c2", "-", 301, 400, 5)], &file), &pairs(FULL, &file)).0.len(), 2); // 5 reads: not eligible
        // only exon C0 aligned: B's own C0->C1 junction needs no image; the skip has neither an own intron nor an image
        let part = pairs("c1:1-500\t500\t0\t90\t-\tc2:1-500\t500\t410\t500\t90\t90\t0\tcg:Z:90=\n", &file);
        let (out, st) = run(&rows, &dump(&[("c2", "-", 301, 400, 40)], &file), &part);
        assert_eq!((out.len(), st, out[2][5].as_str(), out[2][26].as_str(), out[0][27].as_str(), out[0][30].as_str()), (3, [1, 0], "C1", "0", "2", "-0.4000"));
        assert_eq!((out[1][5].as_str(), out[1][27].as_str(), out[1][30].as_str()), ("C2", "1", "NA"));
        // B has rows under both keys: nothing added
        let mut both = rows.to_vec();
        both.extend([row("b", "c2", "-", 301, 400, 30, 0.9, 0.9), row("b", "c2", "-", 101, 400, 3, 0.1, 0.1)]);
        assert_eq!(run(&both, &dump(&[], &file), &pairs(FULL, &file)).0.len(), 4);
        // B joins C0 to C1 through an acceptor 7 bases inside its C1 exon (294-400): its own intron is its row, not silent
        let one = [row("a", "c1", "+", 101, 200, 30, 1.0, 1.0)];
        let (out, _) = run(&one, &dump(&[("c2", "-", 294, 400, 35)], &file), &pairs(FULL, &file));
        assert_eq!((out.len(), out[1][1].as_str(), &out[1][10..12], out[1][18].as_str()), (2, "c2:1-500", &["294".to_string(), "400".to_string()][..], "35"));
        assert_eq!((out[1][26].as_str(), out[1][28].as_str(), out[1][29].as_str(), out[0][27].as_str(), out[0][30].as_str()), ("0", "1.0000", "1.0000", "2", "0.0000"));
        // this record puts A's 101-200 on c2's 251-350: 351 is in no exon of B
        let off = pairs("c1:1-500\t500\t0\t450\t-\tc2:1-500\t500\t0\t450\t450\t450\t0\tcg:Z:450=\n", &file);
        let (out, st) = run(&one, &dump(&[("c2", "-", 120, 350, 40)], &file), &off);
        assert_eq!((out.len(), st), (1, [0, 1]));
        std::fs::remove_dir_all(dir).unwrap();
    }
}

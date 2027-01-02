//! Five GTF + BAM passes of the assemble side of the driver, the ports of their scripts byte for byte (register 2570).
//! The scripts stay in tools/ as the readable reference.
//!   rustle trunc5 GTF BAM OUT_GTF [THREADS]                      tools/trunc5.py (register 1677; opt-in stage `trunc5`)
//!   rustle shiftdrop GTF BAM OUT_GTF [THREADS]                   tools/shiftdrop.py with bench/famcmp alt_events.load,
//!                                                                   shift_class.index / partners, shift_reads.count (stage `shiftdrop`)
//!   rustle alt-ends GTF BAM FASTA OUT_GTF [THREADS]              (opt-in stage `altends`)
//!   rustle long-intron-rival BAM FINAL.gtf OUT.gtf OUT.tsv [AS_WINDOW [THREADS]]
//!                                                                   tools/long_intron_rival.py (step word long-intron-rival, default on;
//!                                                                   reads the BAM itself, no samtools)
//!   rustle unspliced-relatives IN.gtf BAM AS_TABLE OUT.gtf [THREADS]
//!                                                                   tools/unspliced_relatives.py (RUSTLE_ON=unspliced-relatives)
//! A line without the transcript_id a script reads with `.group(1)` is an error here as it is a crash there.
use super::seed_pool::{scan_span, windows};
use anyhow::{bail, ensure, Context, Result};
use rustle::types::IndexMap;
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use rustle::{create, int, introns_of, pool, quoted, read_text};
use rustle::types::{HashMap, HashSet};
use std::collections::BTreeMap;
use std::io::{BufRead, Write};

type Iv = (i64, i64);
type Chain = Vec<Iv>;
const TID: &str = "transcript_id \"";

/// the scripts' `re.search(r'transcript_id "([^"]+)"', s).group(1)`
fn tid(s: &str) -> Result<&str> {
    quoted(s, TID).with_context(|| format!("no transcript_id: {s}"))
}

/// (contig, strand, transcript) -> exons of the exon lines (0-based half-open, as read), in file order
fn exons(text: &str, strand_ok: impl Fn(&str) -> bool) -> Result<IndexMap<(&str, &str, &str), Vec<Iv>>> {
    let mut ex: IndexMap<(&str, &str, &str), Vec<Iv>> = IndexMap::default();
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" && strand_ok(f[6]) {
            ex.entry((f[0], f[6], tid(f[8])?)).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
    }
    ex.values_mut().for_each(|e| e.sort_unstable());
    Ok(ex)
}

fn chain(e: &[Iv]) -> Chain {
    introns_of(e).collect()
}

/// `f(contig, window)` over the windows of record starts of every contig, in parallel; the results of a contig in window
/// order (= file order), the contigs in the order given
fn per_contig<'c, T: Send>(bam: &str, lens: &indexmap::IndexMap<String, usize>, contigs: &[&'c str], threads: usize, f: impl Fn(&'c str, Iv) -> Result<T> + Sync) -> Result<Vec<Vec<T>>> {
    let pieces: Vec<(usize, Iv)> = contigs.iter().enumerate().flat_map(|(i, c)| windows(bam, c, lens[*c]).into_iter().map(move |w| (i, w))).collect();
    let parts = pool(threads)?.install(|| pieces.par_iter().map(|(i, w)| f(contigs[*i], *w)).collect::<Result<Vec<T>>>())?;
    let mut out: Vec<Vec<T>> = contigs.iter().map(|_| Vec::new()).collect();
    pieces.iter().zip(parts).for_each(|((i, _), p)| out[*i].push(p));
    Ok(out)
}

/// start, introns and end of a placed record
fn span(r: &noodles_bam::Record) -> Result<Option<(i64, Chain, i64)>> {
    let Some(st) = r.alignment_start() else { return Ok(None) };
    let st = usize::from(st?) as i64 - 1;
    let (ch, end) = rustle::bam::cigar_introns(st, r)?;
    Ok(Some((st, ch, end)))
}

/// the spliced primary records of a window: f(start, chain, end)
fn spliced_primaries(bam: &str, contig: &str, w: Iv, mut f: impl FnMut(i64, Chain, i64)) -> Result<()> {
    scan_span(bam, contig, w, |r| {
        let fl = r.flags();
        if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() {
            return Ok(());
        }
        if let Some((st, ch, end)) = span(r)?.filter(|s| !s.1.is_empty()) {
            f(st, ch, end);
        }
        Ok(())
    })
}

/// the lines of `text` whose transcript (`key` of the line) is not in `gone` -> `out`
fn write_without<'a>(text: &'a str, out: &str, gone: impl Fn(&'a str) -> bool) -> Result<()> {
    let mut w = create(out)?;
    for l in text.split_inclusive('\n').filter(|l| !gone(l)) {
        w.write_all(l.as_bytes())?;
    }
    Ok(w.flush()?)
}

/// `text` without the lines of the transcripts (contig, id) in `gone`
fn without(text: &str, gone: &HashSet<(&str, &str)>) -> String {
    let named = |l: &&str| {
        let f: Vec<&str> = l.split('\t').collect();
        f.len() > 8 && quoted(f[8], TID).is_some_and(|t| gone.contains(&(f[0], t)))
    };
    text.split_inclusive('\n').filter(|l| !named(l)).collect()
}

/// One filter of `rustle gtf-filters`; each is a switch of the driver (RUSTLE_ and the name in capitals).
#[derive(Clone, Copy, Debug, PartialEq, clap::ValueEnum)]
pub enum Filter {
    /// drop the transcripts of one intron with a direct repeat of 10 bases or more at its two edges (register 2631)
    TemplateSwitch,
    /// drop the transcripts of one intron that every read with exactly this chain misaligns within 3 bases of (register 2678)
    Misaligned,
    /// drop the unspliced transcripts of 3 kb or more of which no read covers half (register 2686)
    Unspanned,
    /// drop the transcripts of fewer than 5 reads that lie wholly inside a longer one (register 2682)
    Contained,
    /// drop the transcripts that join two loci with under a tenth of the reads of each, and give each separate piece its gene_id (register 2683)
    SeparateLoci,
    /// drop the pieces of longer transcripts that priming inside the RNA made, in a library that shows such priming (register 2684)
    PrimedPieces,
    /// drop the spliced transcripts whose reads have 30 or more unaligned bases at an end (register 2688)
    UnalignedEnds,
}

/// OUT = GTF through `filters` in the order given; prints one line per filter. One that fails is skipped and says so.
pub fn run(gtf: &str, out: &str, filters: &[Filter], bam: Option<&str>, fasta: Option<&str>, threads: usize) -> Result<()> {
    use Filter::*;
    let mut text = read_text(gtf)?;
    let mut left = filters;
    while let Some(&f) = left.first() {
        let pair = left.starts_with(&[Misaligned, Unspanned]); // they judge different transcripts: one pass over the reads
        let bam = || bam.context("needs --bam");
        let fasta = || fasta.context("needs --fasta");
        let one = |x: (String, String)| (x.0, vec![x.1]);
        let done = (|| match f {
            TemplateSwitch => template_switch(&text, fasta()?, 10).map(one),
            Misaligned | Unspanned => unshown(&text, bam()?, threads, f == Misaligned, f == Unspanned || pair),
            Contained => contained(&text).map(one),
            SeparateLoci => pool(threads)?.install(|| separate_loci(&text)).map(one),
            PrimedPieces => primed_pieces(&text, fasta()?).map(one),
            UnalignedEnds => unaligned_ends(&text, bam()?, threads).map(one),
        })();
        let n = 1 + usize::from(pair);
        match done {
            // as the separate steps did: a filter that would leave nothing (a toy input) is not applied
            Ok((t, _)) if t.is_empty() && f != TemplateSwitch => println!("WARNING {:?} would leave no transcript and is skipped", &left[..n]),
            Ok((t, said)) => {
                text = t;
                said.iter().for_each(|l| println!("{l}"));
            }
            Err(e) => println!("WARNING {:?} failed and is skipped: {e:#}", &left[..n]),
        }
        left = &left[n..];
    }
    std::fs::write(out, text).with_context(|| format!("write {out}"))
}

// ---- tools/trunc5.py ----

/// cnt: read chain -> primary reads; cand: model chain -> strand. Chains with >= 1 full-chain read and at least as many
/// reads whose chain strictly contains the chain as a contiguous run and continues on its 5' side.
fn truncated<'a>(cnt: &HashMap<Chain, u64>, cand: &'a HashMap<Chain, &str>) -> HashSet<&'a Chain> {
    let mut first: HashMap<Iv, Vec<&Chain>> = HashMap::default();
    cand.keys().for_each(|c| first.entry(c[0]).or_default().push(c));
    let mut cont5: HashMap<&Chain, u64> = HashMap::default();
    for (r, n) in cnt {
        for (p, i) in r.iter().enumerate() {
            for &c in first.get(i).into_iter().flatten() {
                if c.len() < r.len() && r[p..].starts_with(c) && (if cand[c] == "+" { p > 0 } else { p + c.len() < r.len() }) {
                    *cont5.entry(c).or_default() += n;
                }
            }
        }
    }
    cand.keys().filter(|c| cnt.get(*c).is_some_and(|n| *n >= 1 && cont5.get(c).copied().unwrap_or(0) >= *n)).collect()
}

pub fn trunc5(gtf: &str, bam: &str, out: &str, threads: usize) -> Result<()> {
    let text = read_text(gtf)?;
    let ex = exons(&text, |_| true)?;
    let mut per: HashMap<&str, HashMap<Chain, &str>> = HashMap::default(); // contig -> chain -> strand of its last transcript
    let chains: Vec<(&(&str, &str, &str), Chain)> = ex.iter().filter(|(_, e)| e.len() > 1).map(|(k, e)| (k, chain(e))).collect();
    for (k, c) in &chains {
        per.entry(k.0).or_default().insert(c.clone(), k.1);
    }
    let lens = rustle::bam::contig_lengths(bam)?;
    let contigs: Vec<&str> = per.keys().copied().filter(|c| lens.contains_key(*c)).collect();
    let counts = per_contig(bam, &lens, &contigs, threads, |c, w| {
        let mut cnt: HashMap<Chain, u64> = HashMap::default();
        spliced_primaries(bam, c, w, |_, ch, _| *cnt.entry(ch).or_default() += 1)?;
        Ok(cnt)
    })?;
    let mut drop: HashMap<&str, HashSet<&Chain>> = HashMap::default();
    for (c, parts) in contigs.iter().zip(counts) {
        let mut cnt: HashMap<Chain, u64> = HashMap::default();
        parts.into_iter().flatten().for_each(|(ch, n)| *cnt.entry(ch).or_default() += n);
        drop.insert(c, truncated(&cnt, &per[c]));
    }
    let gone: HashSet<(&str, &str, &str)> = chains.iter().filter(|(k, c)| drop.get(k.0).is_some_and(|d| d.contains(c))).map(|(k, _)| **k).collect();
    write_without(&text, out, |l| {
        let f: Vec<&str> = l.split('\t').collect();
        f.len() > 8 && quoted(f[8], TID).is_some_and(|t| gone.contains(&(f[0], f[6], t)))
    })?;
    println!("dropped {} of {} multi-exon transcripts ({} chains) as 5' truncations", gone.len(), chains.len(), drop.values().map(|d| d.len()).sum::<usize>());
    Ok(())
}

// ---- tools/shiftdrop.py (bench/famcmp: alt_events.load, shift_class.index / partners, shift_reads.count) ----

/// alt_events.load's `re.search(r'\breads "?(\d+)', attributes)`
fn reads_attr(s: &str) -> Result<Option<u64>> {
    let mut from = 0;
    while let Some(p) = s[from..].find("reads ") {
        let (i, v) = (from + p, from + p + 6);
        let v = v + usize::from(s[v..].starts_with('"'));
        let n = s[v..].bytes().take_while(u8::is_ascii_digit).count();
        if n > 0 && !s[..i].chars().next_back().is_some_and(|c| c.is_alphanumeric() || c == '_') {
            return Ok(Some(s[v..v + n].parse().with_context(|| format!("reads of {s}"))?));
        }
        from = i + 1;
    }
    Ok(None)
}

/// `alt_events.load(gtf, 'reads')` and the reads of a chain as shiftdrop takes them: (contig, strand) -> multi-exon chain
/// -> most reads among its transcripts (a transcript line without `reads` counts 0)
fn chain_reads(text: &str) -> Result<IndexMap<(&str, &str), IndexMap<Chain, u64>>> {
    let mut ex: IndexMap<(&str, &str, &str), Vec<Iv>> = IndexMap::default();
    let mut at: HashMap<(&str, &str, &str), u64> = HashMap::default();
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        let Some(t) = f.get(8).and_then(|a| quoted(a, TID)) else { continue };
        let k = (f[0], f[6], t);
        if f[2] == "exon" {
            ex.entry(k).or_default().push((int(f[3])? - 1, int(f[4])?));
        } else if f[2] == "transcript" {
            at.insert(k, reads_attr(f[8])?.unwrap_or(0));
        }
    }
    let mut out: IndexMap<(&str, &str), IndexMap<Chain, u64>> = IndexMap::default();
    for (k, e) in ex.iter_mut().filter(|(_, e)| e.len() > 1) {
        e.sort_unstable();
        let n = out.entry((k.0, k.1)).or_default().entry(chain(e)).or_default();
        *n = (*n).max(at.get(k).copied().unwrap_or(0));
    }
    Ok(out)
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Shift {
    S1,
    S1t,
    S2,
}
type Slots = HashMap<(usize, Chain), Vec<Iv>>; // (place, the chain without the intron(s) there) -> the introns chains have there

/// shift_class.index: chains by what is left without one intron, and without two adjacent ones (first of the two kept here)
fn index<'a>(chains: impl Iterator<Item = &'a Chain>) -> (Slots, HashMap<(usize, Chain), Vec<(Iv, Iv)>>) {
    let (mut one, mut two): (Slots, HashMap<(usize, Chain), Vec<(Iv, Iv)>>) = Default::default();
    let without = |d: &Chain, i: usize, n: usize| -> Chain { d[..i].iter().chain(&d[i + n..]).copied().collect() };
    for d in chains {
        for i in 0..d.len() {
            one.entry((i, without(d, i, 1))).or_default().push(d[i]);
            if i + 1 < d.len() {
                two.entry((i, without(d, i, 2))).or_default().push((d[i], d[i + 1]));
            }
        }
    }
    // sets in the script; any order gives the same drops (see `shifted`), sorted here to have one
    one.values_mut().for_each(|v| {
        v.sort_unstable();
        v.dedup()
    });
    two.values_mut().for_each(|v| {
        v.sort_unstable();
        v.dedup()
    });
    (one, two)
}

/// shift_class.partners: (class, moved intron of c, the partner's intron there, partner chain) over chains in the index
fn partners(c: &Chain, one: &Slots, two: &HashMap<(usize, Chain), Vec<(Iv, Iv)>>) -> Vec<(Shift, Iv, Iv, Chain)> {
    let mut out = Vec::new();
    let with = |i: usize, n: usize, new: &[Iv]| -> Chain { c[..i].iter().chain(new).chain(&c[i + n..]).copied().collect() };
    for i in 0..c.len() {
        for x in one.get(&(i, with(i, 1, &[]))).into_iter().flatten() {
            if (x.0 == c[i].0) != (x.1 == c[i].1) {
                let donor_side = x.1 == c[i].1; // the intron start moved = end of the exon before it
                let term = (i == 0 && donor_side) || (i == c.len() - 1 && !donor_side);
                out.push((if term { Shift::S1t } else { Shift::S1 }, c[i], *x, with(i, 1, &[*x])));
            }
        }
        if i + 1 < c.len() {
            for (x, y) in two.get(&(i, with(i, 2, &[]))).into_iter().flatten() {
                let (a, b) = (c[i], c[i + 1]);
                if x.0 == a.0 && y.1 == b.1 && x.1 != a.1 && y.0 != b.0 && x.1 < b.0 && a.1 < y.0 {
                    out.push((Shift::S2, a, *x, with(i, 2, &[*x, *y])));
                }
            }
        }
    }
    out
}

/// shift_reads.introns: (start, end, an insertion or deletion within 10 bp of either end) of a record
fn introns_indel(start: i64, r: &noodles_bam::Record) -> Result<Vec<(i64, i64, bool)>> {
    let (mut pos, mut out, mut ind) = (start, Vec::new(), Vec::new());
    for op in r.cigar().iter() {
        let op = op?;
        let n = op.len() as i64;
        match op.kind() {
            Kind::Skip => out.push((pos, pos + n)),
            Kind::Insertion => ind.push(pos),
            Kind::Deletion => ind.extend([pos, pos + n]),
            _ => {}
        }
        if matches!(op.kind(), Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
            pos += n;
        }
    }
    Ok(out.into_iter().map(|(a, b)| (a, b, ind.iter().any(|x| (a - 10 <= *x && *x <= a) || (b <= *x && *x <= b + 10)))).collect())
}

/// shift_reads.count for the moved intron K: (primary reads carrying K, of those with an indel beside it), the first 300
/// in file order. `at` is the boundary the script fetches at (the one K does not share with the partner's intron J); a
/// read that carries K covers both of K's boundaries, so J changes neither number and its own counts are not taken.
fn count(bam: &str, contig: &str, k: Iv, j: Iv) -> Result<(u64, u64)> {
    let at = if k.0 != j.0 { k.0 } else { k.1 };
    let (mut n, mut d) = (0, 0);
    rustle::bam::records_before(bam, contig, (at - 1).max(0) as u64, 0, at as u64 + 1, |r, st| {
        if r.flags().bits() & 2308 == 0 && n < 300 {
            for (_, _, x) in introns_indel(st, r)?.into_iter().filter(|i| (i.0, i.1) == k) {
                if n < 300 {
                    n += 1;
                    d += u64::from(x);
                }
            }
        }
        Ok(())
    })?;
    Ok((n, d))
}

fn indel_cell(n_reads: u64, n_indel: u64) -> bool {
    n_reads > 0 && 2 * n_indel >= n_reads
}

/// the weaker shifted-site chains of one (contig, strand): a chain whose best partner (internal classes first, then the
/// most reads; the partner has more reads, or as many and sorts first) is S1. Two partners that tie are of one class, and
/// two S1 partners at one place move the same intron, so the order within a set of the script does not show.
fn shifted<'a>(d: &'a IndexMap<Chain, u64>) -> Vec<(&'a Chain, Iv, Iv)> {
    let (one, two) = index(d.keys());
    let mut out = Vec::new();
    for (c, n) in d {
        let ps = partners(c, &one, &two);
        let best = ps.iter().filter(|p| d[&p.3] > *n || (d[&p.3] == *n && p.3 < *c)).min_by_key(|p| (p.0 == Shift::S1t, std::cmp::Reverse(d[&p.3])));
        if let Some((Shift::S1, k, j, _)) = best {
            out.push((c, *k, *j));
        }
    }
    out
}

pub fn shiftdrop(gtf: &str, bam: &str, out: &str, threads: usize) -> Result<()> {
    let text = read_text(gtf)?;
    let d = chain_reads(&text)?;
    let keys: Vec<(&(&str, &str), &IndexMap<Chain, u64>)> = d.iter().collect();
    let lens = rustle::bam::contig_lengths(bam)?;
    let gone: Vec<HashSet<&Chain>> = pool(threads)?.install(|| {
        keys.par_iter()
            .map(|(key, d)| {
                let mut gone = HashSet::default();
                for (c, k, j) in shifted(d) {
                    ensure!(lens.contains_key(key.0), "contig {} of {gtf} is not in {bam}", key.0); // pysam's fetch raises
                    let (n, i) = count(bam, key.0, k, j)?;
                    if indel_cell(n, i) {
                        gone.insert(c);
                    }
                }
                Ok(gone)
            })
            .collect::<Result<_>>()
    })?;
    let g: HashMap<(&str, &str), &HashSet<&Chain>> = keys.iter().zip(&gone).map(|((k, _), g)| (**k, g)).collect();
    let bad: HashSet<&str> = exons(&text, |_| true)?.iter().filter(|(k, e)| g.get(&(k.0, k.1)).is_some_and(|g| g.contains(&chain(e)))).map(|(k, _)| k.2).collect();
    write_without(&text, out, |l| quoted(l, TID).is_some_and(|t| bad.contains(t)))?;
    println!(
        "{} of {} multi-exon chains dropped ({} transcripts): weaker shifted-site chains with an indel beside the moved intron in >= half of its reads",
        gone.iter().map(|g| g.len()).sum::<usize>(),
        d.values().map(|v| v.len()).sum::<usize>(),
        bad.len()
    );
    Ok(())
}

// ---- alternative 3' ends (stage `altends`; docs/STEP0_tool_match_2026-11-11.md §11) ----
// A multi-exon transcript line whose commonest full-chain primary read 3' end lies more than MIN_DIST bp from the emitted 3' end
// and has >= MIN_READS reads gets alt_tes (1-based), alt_tes_reads "n/total", alt_tes_polya_signal (AATAAA / ATTAAA 5-40 bp
// upstream) and alt_tes_a_rich (genome after it: >= 12 A in 20 bp or 6 in a row = internal-priming signature). No coordinate changes.

const MIN_DIST: i64 = 10;
const MIN_READS: usize = 2;

/// ends: 3' end of each full-chain read (0-based: exclusive end on +, start on -) -> (end, reads there, reads); the
/// commonest end, ties to the more extended
fn alt_end(ends: &[i64], plus: bool, emitted: i64) -> Option<(i64, usize, usize)> {
    let mut c: HashMap<i64, usize> = HashMap::default();
    ends.iter().for_each(|x| *c.entry(*x).or_default() += 1);
    let (m, n) = c.into_iter().max_by_key(|(x, n)| (*n, if plus { *x } else { -*x }))?;
    ((m - emitted).abs() > MIN_DIST && n >= MIN_READS).then_some((m, n, ends.len()))
}

/// (polyA signal upstream, A-rich downstream) in transcript sense; fetch(start, end) -> sequence of the contig
fn flags(fetch: impl Fn(i64, i64) -> Result<Vec<u8>>, plus: bool, pos: i64) -> Result<(bool, bool)> {
    let rc = |s: Vec<u8>| -> Vec<u8> {
        s.iter().rev().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => *x }).collect()
    };
    let up_case = |s: Vec<u8>| s.to_ascii_uppercase();
    let (up, down) = if plus {
        (up_case(fetch((pos - 40).max(0), (pos - 5).max(0))?), up_case(fetch(pos, pos + 20)?))
    } else {
        (rc(up_case(fetch(pos + 5, pos + 40)?)), rc(up_case(fetch((pos - 20).max(0), pos)?)))
    };
    let has = |s: &[u8], m: &[u8]| s.windows(m.len()).any(|w| w == m);
    Ok((has(&up, b"AATAAA") || has(&up, b"ATTAAA"), down.iter().filter(|b| **b == b'A').count() >= 12 || has(&down, b"AAAAAA")))
}

fn attrs(plus: bool, (pos, n, tot): (i64, usize, usize), sig: bool, arich: bool) -> String {
    format!(" alt_tes \"{}\"; alt_tes_reads \"{n}/{tot}\"; alt_tes_polya_signal \"{sig}\"; alt_tes_a_rich \"{arich}\";", if plus { pos } else { pos + 1 })
}

pub fn alt_ends(gtf: &str, bam: &str, fasta: &str, out: &str, threads: usize) -> Result<()> {
    let text = read_text(gtf)?;
    fn any_tid(a: &str) -> Result<&str> {
        rustle::gtf_attr(a, "transcript_id").with_context(|| format!("no transcript_id: {a}")) // "([^"]*)" here
    }
    // the script's `strand in '+-'`; exons keyed as there
    let mut ex: IndexMap<(&str, &str, &str), Vec<Iv>> = IndexMap::default();
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" && matches!(f[6], "" | "+" | "-" | "+-") {
            ex.entry((f[0], f[6], any_tid(f[8])?)).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
    }
    let mut model: IndexMap<&str, (&str, bool, Chain, i64)> = IndexMap::default(); // transcript -> contig, plus, chain, emitted 3' end
    let mut want: IndexMap<&str, HashSet<Chain>> = IndexMap::default();
    for ((c, s, t), e) in ex.iter_mut().filter(|(_, e)| e.len() > 1) {
        e.sort_unstable();
        model.insert(*t, (*c, *s == "+", chain(e), if *s == "+" { e[e.len() - 1].1 } else { e[0].0 }));
        want.entry(*c).or_default().insert(chain(e));
    }
    let lens = rustle::bam::contig_lengths(bam)?;
    let contigs: Vec<&str> = want.keys().copied().filter(|c| lens.contains_key(*c)).collect();
    let parts = per_contig(bam, &lens, &contigs, threads, |c, w| {
        let mut g: Vec<(Chain, Iv)> = Vec::new();
        spliced_primaries(bam, c, w, |st, ch, end| {
            if want[c].contains(&ch) {
                g.push((ch, (st, end)));
            }
        })?;
        Ok(g)
    })?;
    let mut reads: HashMap<(&str, Chain), Vec<Iv>> = HashMap::default();
    for (c, p) in contigs.iter().zip(parts) {
        p.into_iter().flatten().for_each(|(ch, se)| reads.entry((c, ch)).or_default().push(se));
    }
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
    let (mut n, mut sig, mut ar) = (0, 0, 0);
    let mut w = create(out)?;
    for l in text.split_inclusive('\n') {
        let body = l.trim_end_matches('\n');
        let f: Vec<&str> = body.split('\t').collect();
        let m = if f.len() > 8 && f[2] == "transcript" { model.get(any_tid(f[8])?) } else { None };
        let alt = m.and_then(|(c, plus, ch, em)| {
            let ends: Vec<i64> = reads.get(&(*c, ch.clone())).into_iter().flatten().map(|(a, b)| if *plus { *b } else { *a }).collect();
            alt_end(&ends, *plus, *em).map(|a| (*c, *plus, a))
        });
        match alt {
            Some((c, plus, a)) => {
                let (s, r) = flags(|x, y| fa.fetch(c, x, y).with_context(|| format!("sequence '{c}' not present in {fasta}")), plus, a.0)?;
                n += 1;
                sig += usize::from(s);
                ar += usize::from(r);
                writeln!(w, "{body}{}", attrs(plus, a, s, r))?;
            }
            None => w.write_all(l.as_bytes())?,
        }
    }
    w.flush()?;
    println!("{} multi-exon models; {n} with an alternative 3' end ({sig} with a polyA signal, {ar} A-rich downstream)", model.len());
    Ok(())
}

// ---- template switching (register 2631, step word template-switch) ----

/// Length of the direct repeat at the two edges of an intron, each side counted up to 15 bases. `don` / `acc`: the genome
/// from 15 bases before to 15 after the first base of the intron, and of the base after it.
fn edge_repeat(don: &[u8], acc: &[u8]) -> usize {
    let same = |i: usize| matches!((don.get(i), acc.get(i)), (Some(x), Some(y)) if x.eq_ignore_ascii_case(y));
    (15..30).take_while(|&i| same(i)).count() + (0..15).rev().take_while(|&i| same(i)).count()
}

/// IN.gtf without the transcripts of one intron whose edges carry a direct repeat of `min` bases or more: the sign of a
/// reverse transcriptase that jumped between the two copies, not of splicing.
fn template_switch(text: &str, fasta: &str, min: usize) -> Result<(String, String)> {
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
    let mut gone = HashSet::default();
    for ((c, _, t), e) in &exons(text, |_| true)? {
        if let [(a, b)] = chain(e)[..] {
            let at = |p: i64| fa.fetch(c, p - 15, p + 15).with_context(|| format!("contig {c} is not in {fasta}"));
            // an edge within 15 bases of the contig start has no full window: kept
            if a >= 15 && edge_repeat(&at(a)?, &at(b)?) >= min {
                gone.insert((*c, *t));
            }
        }
    }
    let said = format!("template_switch: {} transcripts of one intron with a direct repeat of >= {min} bases at its edges removed", gone.len());
    Ok((without(text, &gone), said))
}

/// The first `n` aligned bases on both sides of the intron `ops[k]` hold no mismatch, insertion or deletion (a CIGAR with M hides mismatches).
fn clean_edges(ops: &[(Kind, i64)], k: usize, n: i64) -> bool {
    let side = |it: &mut dyn Iterator<Item = &(Kind, i64)>| {
        let mut d = 0;
        for &(op, len) in it.take_while(|o| o.0 != Kind::Skip) {
            match op {
                Kind::Match | Kind::SequenceMatch => d += len,
                Kind::SequenceMismatch | Kind::Insertion | Kind::Deletion => return d >= n,
                _ => {}
            }
        }
        true
    };
    side(&mut ops[..k].iter().rev()) && side(&mut ops[k + 1..].iter())
}

/// Two filters on one pass over the primary reads; a transcript without any read to judge it by is kept.
/// `misaligned` (register 2678) drops a transcript of one intron when every read with exactly this chain has a mismatch, insertion or
/// deletion within the 3 bases on one side of the intron or the other.
/// `unspanned` (register 2686) drops an unspliced transcript of 3 kb or more when no unspliced read of the strand covers half of it: it
/// was put together from scattered shorter reads. Shorter ones stay: the reads of a short gene with copies often have their primary
/// alignment at another copy.
fn unshown(text: &str, bam: &str, threads: usize, misaligned: bool, unspanned: bool) -> Result<(String, Vec<String>)> {
    const EDGE: i64 = 3;
    const LONG: i64 = 3000;
    #[derive(Default)]
    struct Cand<'a> {
        one: HashMap<Iv, Vec<&'a str>>,    // intron -> the transcripts that have it alone
        mono: Vec<(Iv, bool, &'a str)>,    // span, minus strand, transcript, by start
        longest: i64,
    }
    let ex = exons(text, |_| true)?;
    let mut cand: HashMap<&str, Cand> = HashMap::default();
    for ((c, s, t), e) in &ex {
        match e[..] {
            [x] if unspanned && x.1 - x.0 >= LONG => cand.entry(c).or_default().mono.push((x, *s == "-", t)),
            [a, b] if misaligned => cand.entry(c).or_default().one.entry((a.1, b.0)).or_default().push(t),
            _ => {}
        }
    }
    for k in cand.values_mut() {
        k.mono.sort_unstable();
        k.longest = k.mono.iter().map(|m| m.0 .1 - m.0 .0).max().unwrap_or(0);
    }
    let lens = rustle::bam::contig_lengths(bam)?;
    let contigs: Vec<&str> = cand.keys().copied().filter(|c| lens.contains_key(*c)).collect();
    let parts = per_contig(bam, &lens, &contigs, threads, |c, w| {
        let k = &cand[c];
        let mut fits: HashMap<Iv, bool> = HashMap::default(); // intron of a read -> one read aligns well at it
        let mut most: HashMap<usize, i64> = HashMap::default(); // transcript of `mono` -> most bases of it in one read
        scan_span(bam, c, w, |r| {
            let fl = r.flags();
            if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() {
                return Ok(());
            }
            let Some((a, ch, b)) = span(r)? else { return Ok(()) };
            match ch[..] {
                [i] if k.one.contains_key(&i) && !fits.get(&i).copied().unwrap_or(false) => {
                    let ops = r.cigar().iter().map(|o| o.map(|o| (o.kind(), o.len() as i64))).collect::<std::io::Result<Vec<_>>>()?;
                    fits.insert(i, ops.iter().position(|o| o.0 == Kind::Skip).is_some_and(|k| clean_edges(&ops, k, EDGE)));
                }
                [] => {
                    let from = k.mono.partition_point(|m| m.0 .0 < a - k.longest);
                    for (i, (x, minus, _)) in k.mono.iter().enumerate().skip(from).take_while(|(_, m)| m.0 .0 < b) {
                        if x.1 > a && *minus == fl.is_reverse_complemented() {
                            let n = most.entry(i).or_default();
                            *n = (*n).max(b.min(x.1) - a.max(x.0));
                        }
                    }
                }
                _ => {}
            }
            Ok(())
        })?;
        Ok((fits, most))
    })?;
    let mut gone: HashSet<(&str, &str)> = HashSet::default();
    for (c, p) in contigs.iter().zip(&parts) {
        let mut fits: HashMap<Iv, bool> = HashMap::default();
        p.iter().flat_map(|x| &x.0).for_each(|(i, ok)| *fits.entry(*i).or_default() |= ok);
        gone.extend(fits.iter().filter(|x| !x.1).flat_map(|(i, _)| cand[c].one[i].iter().map(|t| (*c, *t))));
    }
    let n_one = gone.len();
    for (c, p) in contigs.iter().zip(&parts) {
        let mut most: HashMap<usize, i64> = HashMap::default();
        p.iter().flat_map(|x| &x.1).for_each(|(i, n)| {
            let m = most.entry(*i).or_default();
            *m = (*m).max(*n);
        });
        gone.extend(most.iter().map(|(i, n)| (cand[c].mono[*i], n)).filter(|((x, _, _), n)| 2 * *n < x.1 - x.0).map(|(m, _)| (*c, m.2)));
    }
    let mut said = Vec::new();
    if misaligned {
        said.push(format!("misaligned: {n_one} transcripts of one intron with an alignment error within {EDGE} bases of it in every read removed"));
    }
    if unspanned {
        said.push(format!("unspanned: {} unspliced transcripts of {LONG} bases or more of which no read covers half removed", gone.len() - n_one));
    }
    Ok((without(text, &gone), said))
}

/// OUT = GTF without the spliced transcripts whose reads do not align to their ends: at least three quarters of the primary reads with
/// exactly this chain have 30 or more soft-clipped bases at one end (register 2688). Such a molecule goes on somewhere the alignment
/// does not follow. A clip at the 3' end that starts as a poly-A tail does not count. A library where 0.2 or more of these reads have
/// such an end was not trimmed: OUT = GTF. A transcript without such a read is kept.
fn unaligned_ends(text: &str, bam: &str, threads: usize) -> Result<(String, String)> {
    const CLIP: usize = 30;
    const UNTRIMMED: f64 = 0.2;
    let ex = exons(text, |s| s == "+" || s == "-")?;
    let mut cand: HashMap<&str, HashMap<Chain, Vec<(&str, bool)>>> = HashMap::default(); // contig -> chain -> its transcripts, on the minus strand
    for ((c, s, t), e) in ex.iter().filter(|x| x.1.len() > 1) {
        cand.entry(*c).or_default().entry(chain(e)).or_default().push((*t, *s == "-"));
    }
    let lens = rustle::bam::contig_lengths(bam)?;
    let contigs: Vec<&str> = cand.keys().copied().filter(|c| lens.contains_key(*c)).collect();
    let parts = per_contig(bam, &lens, &contigs, threads, |c, w| {
        let mut seen: HashMap<Chain, [usize; 3]> = HashMap::default(); // reads, with an unaligned end read as plus, as minus
        scan_span(bam, c, w, |r| {
            let fl = r.flags();
            if fl.is_unmapped() || fl.is_secondary() || fl.is_supplementary() {
                return Ok(());
            }
            let Some((_, ch, _)) = span(r)?.filter(|s| cand[c].contains_key(&s.1)) else { return Ok(()) };
            let ops = r.cigar().iter().map(|o| o.map(|o| (o.kind(), o.len()))).collect::<std::io::Result<Vec<_>>>()?;
            let clip = |o: Option<&(Kind, usize)>| o.filter(|o| o.0 == Kind::SoftClip).map_or(0, |o| o.1);
            let (left, right) = (clip(ops.first()), clip(ops.last()));
            let (seq, n) = (r.sequence(), r.sequence().len());
            // the clip's bases next to the alignment, 20 at most: at least 0.7 of them the tail's base
            let tail = |b: u8, bases: std::ops::Range<usize>| 10 * bases.clone().filter(|i| seq.get(*i) == Some(b)).count() >= 7 * bases.len();
            let far = [
                left >= CLIP || right >= CLIP && !tail(b'A', n - right..n - right + 20),
                right >= CLIP || left >= CLIP && !tail(b'T', left - 20..left),
            ];
            let e = seen.entry(ch).or_default();
            e[0] += 1;
            e[1] += far[0] as usize;
            e[2] += far[1] as usize;
            Ok(())
        })?;
        Ok(seen)
    })?;
    let (mut gone, mut reads, mut ends): (HashSet<(&str, &str)>, usize, usize) = Default::default();
    for (c, p) in contigs.iter().zip(parts) {
        let mut seen: HashMap<Chain, [usize; 3]> = HashMap::default();
        for (ch, v) in p.into_iter().flatten() {
            seen.entry(ch).or_default().iter_mut().zip(v).for_each(|(a, b)| *a += b);
        }
        for (ch, v) in &seen {
            for (t, minus) in &cand[c][ch] {
                let far = v[1 + *minus as usize];
                reads += v[0];
                ends += far;
                if 4 * far >= 3 * v[0] {
                    gone.insert((*c, *t));
                }
            }
        }
    }
    let share = ends as f64 / reads.max(1) as f64;
    let trimmed = share < UNTRIMMED;
    if !trimmed {
        gone.clear();
    }
    Ok((without(text, &gone), format!("unaligned-ends: {} transcripts whose reads have {CLIP} or more unaligned bases at an end removed ({share:.3} of all their reads do{})", gone.len(), if trimmed { "" } else { ": not a trimmed library, nothing removed" })))
}

/// OUT = GTF without the thin transcripts that lie wholly inside a longer one: fewer than 5 reads, introns that are a contiguous run of
/// the longer one's on the same strand, and every end where introns are missing inside the longer one's exon (register 2682). The
/// reads come from broken molecules of the longer transcript. A transcript without a `reads` value is kept.
fn contained(text: &str) -> Result<(String, String)> {
    const READS: i64 = 5;
    let ex = exons(text, |_| true)?;
    let mut thin: HashSet<(&str, &str, &str)> = HashSet::default();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "transcript" && quoted(f[8], " reads \"").and_then(|n| n.parse::<i64>().ok()).is_some_and(|n| n < READS) {
            thin.insert((f[0], f[6], tid(f[8])?));
        }
    }
    let mut at: HashMap<(&str, &str, Iv), Vec<(&[Iv], usize)>> = HashMap::default(); // intron -> exons of its transcripts, its place there
    for ((c, s, _), e) in &ex {
        for (i, x) in introns_of(e).enumerate() {
            at.entry((c, s, x)).or_default().push((e, i));
        }
    }
    let gone: HashSet<(&str, &str)> = ex.iter().filter(|(k, e)| {
        let inside = |&(q, i): &(&[Iv], usize)| {
            let (n, j) = (e.len(), i + e.len()); // q[i..j] would be the exons of e
            q.len() > n && j <= q.len() && introns_of(e).eq(introns_of(&q[i..j])) && (i == 0 || e[0].0 >= q[i].0) && (j == q.len() || e[n - 1].1 <= q[j - 1].1)
        };
        thin.contains(*k) && introns_of(e).next().is_some_and(|x| at[&(k.0, k.1, x)].iter().any(inside))
    }).map(|(k, _)| (k.0, k.2)).collect();
    Ok((without(text, &gone), format!("contained: {} transcripts of fewer than {READS} reads that lie inside a longer one removed", gone.len())))
}

/// OUT = GTF without the pieces of a longer transcript that priming inside the RNA or broken molecules made, in a library where priming is
/// common (register 2684). A piece = its introns are a contiguous run of a longer transcript's on the same strand. The library counts as
/// primed when at least 50 pieces miss the 3' part and at least 0.15 of these have 12 or more A's in the 20 genome bases after their end;
/// otherwise OUT = GTF. Dropped, by reads against the longer transcript's:
/// - the 5' part alone is missing, the start lies inside the longer one's exon, under 3 times its reads;
/// - the 3' part is missing, 12 or more A's follow, no polyA signal before the end, under 3 times its reads;
/// - the 3' part is missing, every cut end lies inside the longer one's exons, 8 or more A's follow, under 10 times its reads.
///
/// The last two spare what the read-end rescue kept (`rescued "ends_..."`). A transcript without a `reads` value is kept.
fn primed_pieces(text: &str, fasta: &str) -> Result<(String, String)> {
    const PIECES: usize = 50;
    const SHARE: f64 = 0.15;
    #[derive(Default)]
    struct Piece {
        cut3: bool,    // some longer transcript goes on past the 3' end
        past3: i64,    // most reads of these
        inside3: i64,  // most reads of those that also cover both cut ends
        inside5: i64,  // most reads of those that share the 3' side and cover the start
        a: usize,      // A's in the 20 bases after the 3' end
        signal: bool,  // AATAAA or ATTAAA 10 to 35 bases before it
    }
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
    let ex = exons(text, |_| true)?;
    let mut info: HashMap<(&str, &str, &str), (i64, bool)> = HashMap::default(); // reads, kept by the read-end rescue
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "transcript" {
            if let Some(n) = quoted(f[8], " reads \"").and_then(|n| n.parse().ok()) {
                info.insert((f[0], f[6], tid(f[8])?), (n, quoted(f[8], " rescued \"").is_some_and(|r| r.starts_with("ends"))));
            }
        }
    }
    let mut at: HashMap<(&str, &str, Iv), Vec<(&[Iv], usize, i64)>> = HashMap::default(); // intron -> exons of its transcripts, its place there, their reads
    for (k, e) in &ex {
        for (i, x) in introns_of(e).enumerate() {
            at.entry((k.0, k.1, x)).or_default().push((e, i, info.get(k).map_or(0, |v| v.0)));
        }
    }
    let piece = |c: &str, s: &str, e: &[Iv]| -> Result<Option<Piece>> {
        let (n, minus) = (e.len(), s == "-");
        let (mut p, mut any) = (Piece::default(), false);
        let Some(first) = introns_of(e).next() else { return Ok(None) };
        for &(q, i, reads) in &at[&(c, s, first)] {
            let j = i + n; // q[i..j] would be the exons of e
            if q.len() <= n || j > q.len() || !introns_of(e).eq(introns_of(&q[i..j])) {
                continue;
            }
            any = true;
            let left = (i > 0, i == 0 || e[0].0 >= q[i].0); // introns missing on this side; the end covered there
            let right = (j < q.len(), j == q.len() || e[n - 1].1 <= q[j - 1].1);
            let (five, three) = if minus { (right, left) } else { (left, right) };
            if three.0 {
                p.cut3 = true;
                p.past3 = p.past3.max(reads);
                if three.1 && five.1 {
                    p.inside3 = p.inside3.max(reads);
                }
            } else if five.1 {
                p.inside5 = p.inside5.max(reads);
            }
        }
        if !any {
            return Ok(None);
        }
        let end = if minus { e[0].0 } else { e[n - 1].1 };
        let get = |a: i64, b: i64| fa.fetch(c, a, b).map(|s| s.to_ascii_uppercase()).with_context(|| format!("contig {c} is not in {fasta}"));
        let has = |s: &[u8], m: [&[u8]; 2]| s.windows(6).any(|w| m.contains(&w));
        (p.a, p.signal) = if minus {
            (get(end - 20, end)?.iter().filter(|b| **b == b'T').count(), has(&get(end + 4, end + 36)?, [b"TTTATT", b"TTTAAT"]))
        } else {
            (get(end, end + 20)?.iter().filter(|b| **b == b'A').count(), has(&get(end - 36, end - 4)?, [b"AATAAA", b"ATTAAA"]))
        };
        Ok(Some(p))
    };
    let mut pieces = Vec::new();
    for (k, e) in &ex {
        if let Some(p) = piece(k.0, k.1, e)? {
            pieces.push((k, p));
        }
    }
    let cut = pieces.iter().filter(|(_, p)| p.cut3).count();
    let share = pieces.iter().filter(|(_, p)| p.cut3 && p.a >= 12).count() as f64 / cut.max(1) as f64;
    let primed = cut >= PIECES && share >= SHARE;
    let gone: HashSet<(&str, &str)> = pieces.iter().filter(|(k, p)| {
        primed && info.get(*k).is_some_and(|&(n, rescued)| {
            n < 3 * p.inside5 || !rescued && (p.a >= 12 && !p.signal && n < 3 * p.past3 || p.a >= 8 && n < 10 * p.inside3)
        })
    }).map(|(k, _)| (k.0, k.2)).collect();
    Ok((without(text, &gone), format!("primed-pieces: {} pieces of a longer transcript removed ({share:.2} of {cut} pieces cut at the 3' side end before A's: the library {} primed)", gone.len(), if primed { "is" } else { "is not" })))
}

/// OUT = GTF with separate loci kept apart (register 2683). (1) A spliced transcript is dropped when, at one of its introns or where
/// another transcript starts inside one of its exons, the transcripts wholly on EACH side hold at least 10 times the reads of those that
/// cross; only spliced transcripts of the strand that share an exon base with it count. (2) A gene_id whose transcripts then fall into
/// pieces without a common exon base is split: the piece with the most-read transcript keeps the id, the others get `<id>.rg<k>`.
fn separate_loci(text: &str) -> Result<(String, String)> {
    const TIMES: i64 = 10;
    const SHORT: i64 = 30; // a shorter gap is a deletion, not an intron
    const BIN: i64 = 2000;
    let ex = exons(text, |_| true)?;
    let (mut reads, mut gene): (HashMap<(&str, &str, &str), i64>, HashMap<(&str, &str, &str), &str>) = Default::default();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "transcript" {
            let k = (f[0], f[6], tid(f[8])?);
            reads.insert(k, quoted(f[8], " reads \"").and_then(|n| n.parse().ok()).unwrap_or(1).max(1));
            if let Some(g) = quoted(f[8], "gene_id \"") {
                gene.insert(k, g);
            }
        }
    }
    let n_reads = |k| reads.get(k).copied().unwrap_or(1);
    let introns = |e: &[Iv]| introns_of(e).filter(|(a, b)| b - a >= SHORT).collect::<Chain>();
    let tx: Vec<_> = ex.iter().filter(|(_, e)| !introns(e).is_empty()).collect();
    let bins = |(a, b): Iv| a / BIN..=b / BIN;
    let mut at: HashMap<(&str, &str, i64), Vec<(Iv, usize)>> = HashMap::default();
    for (i, (k, e)) in tx.iter().enumerate() {
        e.iter().for_each(|&x| bins(x).for_each(|z| at.entry((k.0, k.1, z)).or_default().push((x, i))));
    }
    let weak = |(k, e): &(&(&str, &str, &str), &Vec<Iv>)| {
        let mut near: HashSet<usize> = HashSet::default();
        for &x in e.iter() {
            for (y, i) in bins(x).filter_map(|z| at.get(&(k.0, k.1, z))).flatten() {
                if y.0 < x.1 && x.0 < y.1 {
                    near.insert(*i);
                }
            }
        }
        // (position, reads up to and including it), over the starts and over the ends
        let sums = |end: bool| {
            let mut v: Vec<Iv> = near.iter().map(|&i| (if end { tx[i].1[tx[i].1.len() - 1].1 } else { tx[i].1[0].0 }, n_reads(tx[i].0))).collect();
            v.sort_unstable();
            let mut n = 0;
            v.iter_mut().for_each(|x| { n += x.1; x.1 = n });
            v
        };
        let (starts, ends) = (sums(false), sums(true));
        let below = |v: &[Iv], p: i64| v.partition_point(|x| x.0 < p).checked_sub(1).map_or(0, |i| v[i].1);
        let all = ends[ends.len() - 1].1;
        let inside = starts.iter().map(|s| (s.0, s.0)).filter(|p| e.iter().any(|x| x.0 < p.0 && p.0 < x.1));
        // nothing in `near` lies wholly inside an intron of e, so what ends by b also starts before a
        introns(e).into_iter().chain(inside).any(|(a, b)| {
            let (left, started) = (below(&ends, b + 1), below(&starts, a));
            (started - left) * TIMES <= left.min(all - started)
        })
    };
    let gone: HashSet<(&str, &str, &str)> = tx.par_iter().filter(|t| weak(t)).map(|t| *t.0).collect();

    let mut genes: IndexMap<(&str, &str), Vec<(&(&str, &str, &str), &Vec<Iv>)>> = IndexMap::default();
    for (k, e) in ex.iter().filter(|(k, _)| !gone.contains(*k)) {
        if let Some(g) = gene.get(k) {
            genes.entry((k.0, g)).or_default().push((k, e));
        }
    }
    let mut used: HashSet<String> = gene.values().map(|g| g.to_string()).collect();
    let mut renamed: HashMap<(&str, &str, &str), String> = HashMap::default();
    let mut split = 0;
    for ((_, g), ts) in &genes {
        let mut up: Vec<usize> = (0..ts.len()).collect();
        let mut iv: Vec<(&str, Iv, usize)> = ts.iter().enumerate().flat_map(|(i, (k, e))| e.iter().map(move |&x| (k.1, x, i))).collect();
        iv.sort_unstable();
        let mut last = iv[0];
        for &x in &iv[1..] {
            if x.0 == last.0 && x.1 .0 < last.1 .1 {
                rustle::uf_union(&mut up, x.2, last.2);
            }
            if x.0 != last.0 || x.1 .1 > last.1 .1 {
                last = x;
            }
        }
        let root: Vec<usize> = (0..ts.len()).map(|i| rustle::uf_find(&mut up, i)).collect();
        let span = |i: usize| ts[i].1[ts[i].1.len() - 1].1 - ts[i].1[0].0;
        let keep = root[(0..ts.len()).max_by_key(|&i| (n_reads(ts[i].0), span(i), std::cmp::Reverse(i))).unwrap()];
        let mut names: HashMap<usize, String> = HashMap::default();
        for i in (0..ts.len()).filter(|&i| root[i] != keep) {
            let n = names.entry(root[i]).or_insert_with(|| {
                let n = (2..).map(|k| format!("{g}.rg{k}")).find(|n| !used.contains(n)).unwrap();
                used.insert(n.clone());
                n
            });
            renamed.insert(*ts[i].0, n.clone());
        }
        split += usize::from(!names.is_empty());
    }
    let mut kept = String::with_capacity(text.len());
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        let k = if f.len() > 8 { quoted(f[8], TID).map(|t| (f[0], f[6], t)) } else { None };
        if k.is_some_and(|k| gone.contains(&k)) {
            continue;
        }
        match k.and_then(|k| Some((gene.get(&k)?, renamed.get(&k)?))) {
            Some((g, n)) => kept += &l.replacen(&format!("gene_id \"{g}\""), &format!("gene_id \"{n}\""), 1),
            None => kept += l,
        }
    }
    Ok((kept, format!("separate-loci: {} transcripts that join two loci with under a tenth of the reads of each removed, {split} gene ids split", gone.len())))
}

// ---- tools/long_intron_rival.py ----

const LONG: i64 = 200_000;

/// support: read names; recs: name -> [(is primary, AS, longest N)] in file order -> (reads with a rival, doubtful)
fn doubtful(support: &HashSet<Vec<u8>>, recs: &HashMap<Vec<u8>, Vec<(bool, i64, i64)>>, w: i64) -> (usize, bool) {
    let rival = |r: &&Vec<u8>| {
        let v = recs.get(*r).map_or(&[][..], |v| &v[..]);
        v.iter().find(|x| x.0).is_some_and(|p| v.iter().any(|x| !x.0 && x.1 >= p.1 - w && x.2 < LONG))
    };
    let n = support.iter().filter(rival).count();
    (n, !support.is_empty() && n * 2 >= support.len())
}

pub fn long_intron_rival(bam: &str, gtf: &str, out_gtf: &str, out_tsv: &str, w: i64, threads: usize) -> Result<()> {
    let text = read_text(gtf)?;
    let mut tx: IndexMap<&str, Vec<(&str, i64, i64)>> = IndexMap::default(); // by transcript id alone, 1-based exons
    for l in text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            tx.entry(tid(f[8])?).or_default().push((f[0], int(f[3])?, int(f[4])?));
        }
    }
    // (contig, donor = last base of the exon, acceptor = first base of the next) -> its transcripts
    let mut carriers: BTreeMap<(&str, i64, i64), HashSet<&str>> = BTreeMap::new();
    for (t, ex) in tx.iter_mut() {
        ex.sort_unstable();
        for x in ex.windows(2).filter(|x| x[1].1 - x[0].2 - 1 > LONG) {
            carriers.entry((x[0].0, x[0].2, x[1].1)).or_default().insert(t);
        }
    }
    let lens = if carriers.is_empty() { Default::default() } else { rustle::bam::contig_lengths(bam)? };
    if let Some(k) = carriers.keys().find(|k| !lens.contains_key(k.0)) {
        bail!("contig {} of {gtf} is not in {bam}", k.0); // samtools view fails on such a region, and the script with it
    }
    // the primary reads over each donor that carry a long intron of the list (the script: one samtools view of every donor)
    let mut donors: Vec<(&str, i64)> = carriers.keys().map(|k| (k.0, k.1)).collect();
    donors.dedup();
    let found = pool(threads)?.install(|| {
        donors
            .par_iter()
            .map(|(c, d)| {
                let mut hit: Vec<((&str, i64, i64), Vec<u8>)> = Vec::new();
                rustle::bam::records_before(bam, c, (*d - 1).max(0) as u64, 0, *d as u64, |r, st| {
                    if r.flags().bits() & 2308 == 0 {
                        for (a, b) in rustle::bam::cigar_introns(st, r)?.0 {
                            if let Some((k, _)) = carriers.get_key_value(&(*c, a, b + 1)) {
                                hit.push((*k, r.name().map(|n| n.to_vec()).unwrap_or_default()));
                            }
                        }
                    }
                    Ok(())
                })?;
                Ok(hit)
            })
            .collect::<Result<Vec<_>>>()
    })?;
    let mut support: HashMap<(&str, i64, i64), HashSet<Vec<u8>>> = HashMap::default();
    found.into_iter().flatten().for_each(|(k, q)| {
        support.entry(k).or_default().insert(q);
    });
    let names: HashSet<&Vec<u8>> = support.values().flatten().collect();
    // every placed record of those reads, in file order (the script: samtools view -F 4 -N)
    let mut recs: HashMap<Vec<u8>, Vec<(bool, i64, i64)>> = HashMap::default();
    if !names.is_empty() {
        let contigs: Vec<&str> = lens.keys().map(String::as_str).collect();
        let parts = per_contig(bam, &lens, &contigs, threads, |c, win| {
            let mut v = Vec::new();
            scan_span(bam, c, win, |r| {
                let fl = r.flags();
                let Some(q) = r.name().map(|n| n.to_vec()).filter(|q| !fl.is_unmapped() && names.contains(&q)) else { return Ok(()) };
                let Some((_, ch, _)) = span(r)? else { return Ok(()) };
                // no AS tag = 0, as the script counts it
                v.push((q, (!fl.is_secondary() && !fl.is_supplementary(), rustle::bam::record_as(r).unwrap_or(0) as i64, ch.iter().map(|i| i.1 - i.0).max().unwrap_or(0))));
                Ok(())
            })?;
            Ok(v)
        })?;
        parts.into_iter().flatten().flatten().for_each(|(q, x)| recs.entry(q).or_default().push(x));
    }
    let none = HashSet::default();
    let (mut drop, mut n_doubt): (HashSet<&str>, usize) = (HashSet::default(), 0);
    let mut o = create(out_tsv)?;
    writeln!(o, "chrom\tdonor\tacceptor\tlen\ttranscripts\tsupport\twith_rival\tdoubtful")?;
    for (k, ts) in &carriers {
        let sup = support.get(k).unwrap_or(&none);
        let (n, d) = doubtful(sup, &recs, w);
        if d {
            drop.extend(ts);
            n_doubt += 1;
        }
        writeln!(o, "{}\t{}\t{}\t{}\t{}\t{}\t{n}\t{}", k.0, k.1, k.2, k.2 - k.1 - 1, ts.len(), sup.len(), u8::from(d))?;
    }
    o.flush()?;
    write_without(&text, out_gtf, |l| quoted(l, TID).is_some_and(|t| drop.contains(t)))?;
    println!("long_intron_rival: {} introns > 200 kb, {n_doubt} doubtful, {} transcripts removed", carriers.len(), drop.len());
    Ok(())
}

// ---- tools/unspliced_relatives.py ----

const MIN_SIG: usize = 2;
type Index<'a> = HashMap<&'a str, (Vec<Iv>, i64)>; // contig -> sorted intervals, the longest

fn interval_index<'a>(iv: Vec<(&'a str, i64, i64)>) -> Index<'a> {
    let mut d: Index = HashMap::default();
    iv.into_iter().for_each(|(c, a, b)| d.entry(c).or_default().0.push((a, b)));
    for (v, mx) in d.values_mut() {
        v.sort_unstable();
        *mx = v.iter().map(|x| x.1 - x.0).max().unwrap_or(0);
    }
    d
}

/// the script's `hits(...)` is not empty: an interval that starts at or before `b` and ends after `a`
fn hit(ix: &Index, c: &str, a: i64, b: i64) -> bool {
    let Some((v, mx)) = ix.get(c) else { return false };
    v[..v.partition_point(|x| x.0 <= b)].iter().rev().take_while(|x| x.0 >= a - mx).any(|x| x.1 > a)
}

/// the commonest value, the first seen of equals (collections.Counter.most_common(1))
fn most_common<T: std::hash::Hash + Eq + Copy>(it: impl Iterator<Item = T>) -> Option<(T, usize)> {
    let mut c: IndexMap<T, usize> = IndexMap::default();
    it.for_each(|x| *c.entry(x).or_default() += 1);
    c.into_iter().fold(None, |best, x| if best.is_some_and(|b: (T, usize)| b.1 >= x.1) { best } else { Some(x) })
}

type Primary = (Vec<u8>, i64, i64, char); // read, start, end, transcript strand
/// primaries (with their contig) merged by overlap into places: (contig, start, end, its primaries)
fn places<'a>(mut prim: Vec<(&'a str, Primary)>) -> Vec<(&'a str, i64, i64, Vec<Primary>)> {
    prim.sort_by(|x, y| (x.0, x.1 .1, x.1 .2).cmp(&(y.0, y.1 .1, y.1 .2))); // stable, as sorted()
    let mut out: Vec<(&str, i64, i64, Vec<Primary>)> = Vec::new();
    for (c, p) in prim {
        match out.last_mut() {
            Some(l) if l.0 == c && p.1 < l.2 => {
                l.2 = l.2.max(p.2);
                l.3.push(p);
            }
            _ => out.push((c, p.1, p.2, vec![p])),
        }
    }
    out
}

/// names of the reads with an unspliced primary and a spliced best rival (the genome-wide score table)
fn candidates(table: &str) -> Result<HashSet<Vec<u8>>> {
    let mut lead = HashSet::default();
    let mut r = std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(table).with_context(|| format!("open {table}"))?);
    let mut l = String::new();
    while { l.clear(); r.read_line(&mut l)? > 0 } {
        if l.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect(); // the line end stays on the last field, as in the script
        ensure!(f.len() > 13, "{table}: a short row: {l}");
        if f[11] != "NA" && f[12] != "NA" && f[10] == "0" && f[13] == "1" {
            (int(f[8])?, int(f[12])?);
            lead.insert(f[0].as_bytes().to_vec());
        }
    }
    Ok(lead)
}

pub fn unspliced_relatives(gtf: &str, bam: &str, table: &str, out: &str, threads: usize) -> Result<()> {
    let text = read_text(gtf)?;
    let (mut mono, mut exon, mut introns): (Vec<(&str, i64, i64)>, Vec<(&str, i64, i64)>, HashMap<(&str, Iv), &str>) = Default::default();
    for t in super::one_read::models(&text)?.values() {
        if t.ex.len() == 1 {
            mono.push((t.chrom, t.ex[0].0, t.ex[0].1));
        } else {
            let g = quoted(t.lines[0], "gene_id \"").with_context(|| format!("no gene_id: {}", t.lines[0]))?;
            exon.extend(t.ex.iter().map(|e| (t.chrom, e.0, e.1)));
            introns_of(&t.ex).for_each(|i| {
                introns.entry((t.chrom, i)).or_insert(g);
            });
        }
    }
    let (am, ae) = (interval_index(mono), interval_index(exon));
    let lead = candidates(table)?;
    // per record of a candidate read: its primary, or the gene a spliced secondary follows (the first of its introns a model has)
    enum Rec<'a> {
        P(Primary),
        S(Vec<u8>, &'a str),
    }
    let lens = rustle::bam::contig_lengths(bam)?;
    let contigs: Vec<&str> = lens.keys().map(String::as_str).collect();
    let parts = per_contig(bam, &lens, &contigs, threads, |c, w| {
        let mut v = Vec::new();
        scan_span(bam, c, w, |r| {
            let fl = r.flags();
            let Some(q) = r.name().map(|n| n.to_vec()).filter(|q| !fl.is_unmapped() && !fl.is_supplementary() && lead.contains(q)) else { return Ok(()) };
            let Some((st, ch, end)) = span(r)? else { return Ok(()) };
            if !fl.is_secondary() {
                let rev = fl.is_reverse_complemented() != (rustle::bam::record_ts(r) == Some('-'));
                v.push(Rec::P((q, st, end, if rev { '-' } else { '+' })));
            } else if let Some(g) = ch.iter().find_map(|i| introns.get(&(c, *i))) {
                v.push(Rec::S(q, g));
            }
            Ok(())
        })?;
        Ok(v)
    })?;
    let (mut sig, mut prim): (HashMap<Vec<u8>, &str>, Vec<(&str, Primary)>) = Default::default();
    for (c, p) in contigs.iter().zip(parts) {
        for r in p.into_iter().flatten() {
            match r {
                Rec::P(p) => prim.push((*c, p)),
                Rec::S(q, g) => {
                    sig.insert(q, g); // the last record of a read gives its gene
                }
            }
        }
    }
    let pl = places(prim);
    let tmp = format!("{out}.tmp");
    let mut o = create(&tmp)?;
    o.write_all(text.as_bytes())?;
    let mut n = 0;
    for (c, a, b, rs) in &pl {
        let ns = rs.iter().filter(|r| sig.contains_key(&r.0)).count();
        if ns < MIN_SIG || hit(&ae, c, *a, *b) || hit(&am, c, *a, *b) {
            continue;
        }
        let s = most_common(rs.iter().map(|r| r.3)).context("a place without reads")?.0;
        let pos = |f: fn(&Primary) -> i64| rs.iter().map(f).collect::<Vec<i64>>();
        let (mut x, mut y) = if rs.len() >= 2 { (rustle::supported_end(&pos(|r| r.1), -1, 10), rustle::supported_end(&pos(|r| r.2), 1, 10)) } else { (*a, *b) };
        if y - x < 50 {
            (x, y) = (*a, *b);
        }
        let (par, k) = most_common(rs.iter().filter_map(|r| sig.get(&r.0).copied())).context("a place without signature reads")?;
        n += 1;
        let att = format!("gene_id \"UR_{c}_{}\"; transcript_id \"UR_{c}_{}\"; reads \"{}\"; signature_reads \"{ns}\"; unspliced_relative \"1\"; relative_of \"{par}\"; relative_reads \"{k}\";", x + 1, x + 1, rs.len());
        write!(o, "{c}\tRustle\ttranscript\t{}\t{y}\t.\t{s}\t.\t{att}\n{c}\tRustle\texon\t{}\t{y}\t.\t{s}\t.\t{att}\n", x + 1, x + 1)?;
    }
    o.flush()?;
    std::fs::rename(&tmp, out).with_context(|| format!("rename {tmp} to {out}"))?;
    println!(
        "{n} single-exon models for unspliced relatives (places with >= {MIN_SIG} signature reads and no model) of {} places; candidate reads {}, with the signature {}",
        pl.len(),
        lead.len(),
        sig.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contained_drops_thin_transcripts_that_lie_inside_a_longer_one() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        let tx = |t: &str, s: &str, reads: &str, ex: &[Iv]| {
            let at = format!("transcript_id \"{t}\";{reads} matched_reads \"1\";");
            format!("c\tx\ttranscript\t{}\t{}\t.\t{s}\t.\t{at}\n", ex[0].0, ex[ex.len() - 1].1) + &ex.iter().map(|(a, b)| format!("c\tx\texon\t{a}\t{b}\t.\t{s}\t.\t{at}\n")).collect::<String>()
        };
        let long = [(101, 200), (301, 400), (501, 600), (701, 800)];
        let gtf = [
            tx("long", "+", " reads \"9\";", &long),
            tx("GONE_starts_in_exon", "+", " reads \"4\";", &[(301, 400), (501, 600), (701, 900)]), // the shared last exon may run on
            tx("GONE_both_ends", "+", " reads \"2\";", &[(350, 400), (501, 550)]),
            tx("own_start", "+", " reads \"4\";", &[(300, 400), (501, 600), (701, 800)]), // one base of its own
            tx("own_end", "+", " reads \"4\";", &[(101, 200), (301, 401)]),
            tx("five_reads", "+", " reads \"5\";", &[(350, 400), (501, 600)]),
            tx("no_reads_given", "+", "", &[(350, 400), (501, 600)]),
            tx("other_strand", "-", " reads \"2\";", &[(350, 400), (501, 600)]),
            tx("skips", "+", " reads \"2\";", &[(350, 400), (701, 800)]),
            tx("one_exon", "+", " reads \"2\";", &[(350, 390)]),
        ]
        .concat();
        std::fs::write(p("i.gtf"), &gtf).unwrap();
        run(&p("i.gtf"), &p("o.gtf"), &[Filter::Contained], None, None, 2).unwrap();
        assert_eq!(rustle::read_text(&p("o.gtf")).unwrap(), gtf.split_inclusive('\n').filter(|l| !l.contains("GONE")).collect::<String>());
    }

    #[test]
    fn primed_pieces_go_in_a_primed_library_only() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        const STEP: i64 = 2000; // one place per case: a longer transcript of 10 reads and the case
        let long = [(100, 200), (300, 400), (500, 600), (900, 1000), (1100, 1200)];
        // 12 A's follow 550 and 750 (a signal stands before 750), 8 follow 580 and 650; on the minus strand 12 follow 350
        let mut place = vec![b'C'; STEP as usize];
        for (a, n, b) in [(550, 12, b'A'), (580, 8, b'A'), (650, 8, b'A'), (750, 12, b'A'), (330, 12, b'T')] {
            place[a..a + n].fill(b);
        }
        place[730..736].copy_from_slice(b"AATAAA");
        let len = 20 * STEP;
        std::fs::write(p("g.fa"), format!(">c\n{}\n", String::from_utf8(place.repeat(20)).unwrap())).unwrap();
        std::fs::write(p("g.fa.fai"), format!("c\t{len}\t3\t{len}\t{}\n", len + 1)).unwrap();
        let tx = |k: i64, t: &str, s: &str, more: &str, ex: &[Iv]| {
            let line = |kind: &str, a: i64, b: i64| format!("c\tx\t{kind}\t{}\t{}\t.\t{s}\t.\ttranscript_id \"{t}\";{more}\n", k * STEP + a + 1, k * STEP + b);
            line("transcript", ex[0].0, ex[ex.len() - 1].1) + &ex.iter().map(|&(a, b)| line("exon", a, b)).collect::<String>()
        };
        let cases: [(&str, &str, &str, &[Iv]); 14] = [
            ("GONE_start_inside", "+", " reads \"29\";", &[(520, 600), (900, 1000), (1100, 1250)]),
            ("start_inside_30_reads", "+", " reads \"30\";", &[(520, 600), (900, 1000), (1100, 1200)]),
            ("own_start", "+", " reads \"2\";", &[(499, 600), (900, 1000), (1100, 1200)]),
            ("GONE_ends_inside_8_As", "+", " reads \"99\";", &[(100, 200), (300, 400), (500, 580)]),
            ("ends_inside_100_reads", "+", " reads \"100\";", &[(100, 200), (300, 400), (500, 580)]),
            ("GONE_own_start_12_As", "+", " reads \"29\";", &[(290, 400), (500, 550)]),
            ("own_start_12_As_30_reads", "+", " reads \"30\";", &[(290, 400), (500, 550)]),
            ("rescued", "+", " reads \"2\"; rescued \"ends_ism\";", &[(300, 400), (500, 550)]),
            ("in_intron_8_As", "+", " reads \"2\";", &[(300, 400), (500, 650)]),
            ("in_intron_signal", "+", " reads \"2\";", &[(300, 400), (500, 750)]),
            ("no_reads_given", "+", "", &[(300, 400), (500, 550)]),
            ("one_exon", "+", " reads \"2\";", &[(100, 200)]),
            ("GONE_minus_end", "-", " reads \"9\";", &[(350, 400), (500, 600), (900, 1000), (1100, 1200)]),
            ("GONE_minus_start", "-", " reads \"9\";", &[(100, 200), (300, 400), (500, 560)]),
        ];
        let gtf: String = (0..).zip(&cases).map(|(k, (t, s, more, ex))| tx(k, &format!("long{k}"), s, " reads \"10\";", &long) + &tx(k, t, s, more, ex)).collect();
        let run = |gtf: &str| {
            std::fs::write(p("i.gtf"), gtf).unwrap();
            run(&p("i.gtf"), &p("o.gtf"), &[Filter::PrimedPieces], None, Some(&p("g.fa")), 2).unwrap();
            rustle::read_text(&p("o.gtf")).unwrap()
        };
        assert_eq!(run(&gtf), gtf); // under 50 pieces: not judged
        // 50 more pieces cut at the 3' end, too well supported to go: before A's, then not
        let fill = |end: i64| tx(15, "long15", "+", " reads \"1\";", &long) + &(0..50).map(|i| tx(15, &format!("f{i}"), "+", " reads \"500\";", &[(300, 400), (500, end)])).collect::<String>();
        let (primed, clean) = (gtf.clone() + &fill(550), gtf + &fill(530));
        assert_eq!(run(&primed), primed.split_inclusive('\n').filter(|l| !l.contains("GONE")).collect::<String>());
        assert_eq!(run(&clean), clean);
    }

    #[test]
    fn separate_loci_drops_weak_links_and_splits_the_gene() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        let tx = |g: &str, t: &str, s: &str, reads: i64, ex: &[Iv]| {
            let at = format!("gene_id \"{g}\"; transcript_id \"{t}\"; reads \"{reads}\";");
            format!("c\tx\ttranscript\t{}\t{}\t.\t{s}\t.\t{at}\n", ex[0].0, ex[ex.len() - 1].1) + &ex.iter().map(|(a, b)| format!("c\tx\texon\t{a}\t{b}\t.\t{s}\t.\t{at}\n")).collect::<String>()
        };
        let (a, b) = ([(101, 200), (301, 400)], [(1101, 1200), (1301, 1400)]);
        let over_intron = [(101, 200), (301, 400), (1101, 1200), (1301, 1400)];
        let through_exon = [(101, 200), (301, 1200), (1301, 1400)];
        let run = |gtf: &str| {
            std::fs::write(p("i.gtf"), gtf).unwrap();
            run(&p("i.gtf"), &p("o.gtf"), &[Filter::SeparateLoci], None, None, 2).unwrap();
            read_text(&p("o.gtf")).unwrap()
        };
        for link in [&over_intron[..], &through_exon[..]] {
            for s in ["+", "-"] {
                // 2 crossing reads against 20 and 30: under a tenth of each side; the smaller piece gets a name nobody has
                let other = tx("G.rg2", "other", s, 1, &[(9001, 9100)]);
                let got = run(&(tx("G", "a", s, 20, &a) + &tx("G", "link", s, 2, link) + &tx("G", "b", s, 30, &b) + &other));
                assert_eq!(got, tx("G.rg3", "a", s, 20, &a) + &tx("G", "b", s, 30, &b) + &other);
                // one read short on one side, or a second crossing transcript: enough evidence, nothing changes
                for extra in ["", "more"] {
                    let n = if extra.is_empty() { 19 } else { 20 };
                    let g = tx("G", "a", s, n, &a) + &tx("G", "link", s, 2, link) + &tx("G", "b", s, 30, &b) + &if extra.is_empty() { String::new() } else { tx("G", "more", s, 1, &over_intron) };
                    assert_eq!(run(&g), g);
                }
            }
        }
        // the link was lost earlier: the id is split; the other strand and unspliced models do not count as a side
        assert_eq!(run(&(tx("G", "a", "+", 5, &a) + &tx("G", "b", "+", 3, &b))), tx("G", "a", "+", 5, &a) + &tx("G.rg2", "b", "+", 3, &b));
        let g = tx("G", "link", "+", 2, &over_intron) + &tx("H", "a", "-", 90, &a) + &tx("I", "one", "+", 90, &[(1101, 1200)]) + &tx("G", "a2", "+", 90, &a);
        assert_eq!(run(&g), g);
    }

    #[test]
    fn misaligned_drops_one_intron_without_a_well_aligned_read() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        let tx = |t: &str, ex: &[Iv]| ex.iter().map(|(a, b)| format!("c\tx\texon\t{a}\t{b}\t.\t+\t.\ttranscript_id \"{t}\";\n")).collect::<String>();
        let gtf = tx("one_fits", &[(101, 200), (301, 400)]) + &tx("none_fits", &[(1101, 1200), (1301, 1400)]) + &tx("no_read", &[(1501, 1600), (1701, 1800)]) + &tx("two_introns", &[(2101, 2200), (2301, 2400), (2501, 2600)]);
        std::fs::write(p("i.gtf"), &gtf).unwrap();
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:5000\n");
        for (at, cg, q) in [
            (101, "97=1X2=100N100=", 200), (101, "96=1X3=100N100=", 200), // the second has its three clean bases
            (1101, "97=1X2=100N100=", 200), (1101, "100=100N1X99=", 200), (1101, "100=100N2=1I98=", 201), (1101, "98=1D1=100N100=", 199),
            (2101, "99=1X100N100=100N100=", 300),
        ] {
            sam += &format!("r\t0\tc\t{at}\t60\t{cg}\t*\t0\t0\t{}\t*\n", "A".repeat(q));
        }
        let bam = crate::bam_tables::toy_bam(&d.path().join("x.bam"), &sam);
        run(&p("i.gtf"), &p("o.gtf"), &[Filter::Misaligned], Some(&bam), None, 2).unwrap();
        assert_eq!(rustle::read_text(&p("o.gtf")).unwrap(), gtf.split_inclusive('\n').filter(|l| !l.contains("none_fits")).collect::<String>());
    }

    /// One pass for both read filters = one after the other; a filter that cannot run is skipped, the others still work.
    #[test]
    fn filters_share_a_pass_and_survive_a_failed_one() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        let tx = |t: &str, ex: &[Iv]| ex.iter().map(|(a, b)| format!("c\tx\texon\t{a}\t{b}\t.\t+\t.\ttranscript_id \"{t}\";\n")).collect::<String>();
        let keep = tx("fits", &[(101, 200), (301, 400)]) + &tx("covered", &[(10001, 13000)]);
        std::fs::write(p("i.gtf"), keep.clone() + &tx("GONE_misaligned", &[(1101, 1200), (1301, 1400)]) + &tx("GONE_pieces", &[(6001, 9000)])).unwrap();
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:30000\n");
        for (at, cg, q) in [(101, "100=100N100=", 200), (1101, "99=1X100N100=", 200), (6001, "1000=", 1000), (10001, "2000=", 2000)] {
            sam += &format!("r\t0\tc\t{at}\t60\t{cg}\t*\t0\t0\t{}\t*\n", "A".repeat(q));
        }
        let bam = crate::bam_tables::toy_bam(&d.path().join("x.bam"), &sam);
        use Filter::*;
        for f in [&[Misaligned, Unspanned][..], &[Unspanned, Misaligned], &[TemplateSwitch, Misaligned, Unspanned, Contained]] {
            run(&p("i.gtf"), &p("o.gtf"), f, Some(&bam), None, 2).unwrap(); // no --fasta: TemplateSwitch fails
            assert_eq!(read_text(&p("o.gtf")).unwrap(), keep, "{f:?}");
        }
        let all_bad = tx("misaligned", &[(1101, 1200), (1301, 1400)]);
        std::fs::write(p("i.gtf"), &all_bad).unwrap();
        run(&p("i.gtf"), &p("o.gtf"), &[Misaligned, Unspanned], Some(&bam), None, 2).unwrap();
        assert_eq!(read_text(&p("o.gtf")).unwrap(), all_bad); // a filter never leaves an empty assembly
    }

    #[test]
    fn unaligned_ends_go_in_a_trimmed_library_only() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        let (c, a, t) = ("C".repeat(30), "A".repeat(30), "T".repeat(30));
        let m = |left: &str, right: &str| (left.to_string(), right.to_string());
        // name, strand, unaligned bases of its reads (left, right)
        let cases = [
            ("GONE_start", "+", vec![m(&c, ""), m(&c, "")]),
            ("GONE_end", "+", vec![m("", &c)]),
            ("GONE_a_run_at_the_start_is_no_tail", "+", vec![m(&a, "")]),
            ("GONE_three_of_four", "-", vec![m(&c, ""), m("", &c), m(&c, ""), m("", "")]),
            ("two_of_three", "+", vec![m(&c, ""), m(&c, ""), m("", "")]),
            ("under_30", "+", vec![m(&c[1..], &c[1..])]),
            ("tail", "+", vec![m("", &a)]),
            ("tail_minus", "-", vec![m(&t, "")]),
            ("GONE_t_run_at_the_end", "+", vec![m("", &t)]),
            ("no_read", "+", vec![]),
        ];
        let run = |clean: usize| {
            let (mut gtf, mut sam) = (String::new(), String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:50000\n"));
            let clean = ("clean", "+", vec![m("", ""); clean]);
            for (k, (name, s, reads)) in cases.iter().chain([&clean]).enumerate() {
                let at = 1000 * k as i64 + 101;
                gtf += &[(at, at + 99), (at + 200, at + 299)].map(|(x, y)| format!("c\tx\texon\t{x}\t{y}\t.\t{s}\t.\ttranscript_id \"{name}\";\n")).concat();
                for (l, r) in reads {
                    let clip = |x: &str| if x.is_empty() { String::new() } else { format!("{}S", x.len()) };
                    sam += &format!("r\t0\tc\t{at}\t60\t{}100M100N100M{}\t*\t0\t0\t{l}{}{r}\t*\n", clip(l), clip(r), "G".repeat(200));
                }
            }
            std::fs::write(p("i.gtf"), &gtf).unwrap();
            let bam = crate::bam_tables::toy_bam(&d.path().join("x.bam"), &sam);
            run(&p("i.gtf"), &p("o.gtf"), &[Filter::UnalignedEnds], Some(&bam), None, 2).unwrap();
            (gtf, rustle::read_text(&p("o.gtf")).unwrap())
        };
        let (gtf, out) = run(50); // 10 of 65 reads
        assert_eq!(out, gtf.split_inclusive('\n').filter(|l| !l.contains("GONE")).collect::<String>());
        let (gtf, out) = run(20); // 10 of 35: not trimmed
        assert_eq!(out, gtf);
    }

    #[test]
    fn unspanned_drops_unspliced_transcripts_no_read_covers_half_of() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        let tx = |t: &str, s: &str, ex: &[Iv]| ex.iter().map(|(a, b)| format!("c\tx\texon\t{a}\t{b}\t.\t{s}\t.\ttranscript_id \"{t}\";\n")).collect::<String>();
        let gtf = tx("half", "+", &[(1001, 4000)]) + &tx("GONE_pieces", "+", &[(6001, 9000)]) + &tx("GONE_strand", "-", &[(1001, 4000)]) + &tx("short", "+", &[(6002, 9000)]) + &tx("no_read", "+", &[(20001, 24000)]) + &tx("spliced", "+", &[(6001, 7000), (8001, 11000)]);
        std::fs::write(p("i.gtf"), &gtf).unwrap();
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:30000\n");
        // half of one; one base on the other strand; 1,499 of 3,000 twice; a spliced read and a secondary one do not count
        for (flag, at, cg, q) in [(0, 501, "2000=", 2000), (16, 4000, "20=", 20), (0, 6001, "1499=", 1499), (0, 6001, "50=200N2750=", 2800), (256, 6001, "3000=", 3000), (0, 7502, "1499=", 1499)] {
            sam += &format!("r\t{flag}\tc\t{at}\t60\t{cg}\t*\t0\t0\t{}\t*\n", "A".repeat(q));
        }
        let bam = crate::bam_tables::toy_bam(&d.path().join("x.bam"), &sam);
        run(&p("i.gtf"), &p("o.gtf"), &[Filter::Unspanned], Some(&bam), None, 2).unwrap();
        assert_eq!(rustle::read_text(&p("o.gtf")).unwrap(), gtf.split_inclusive('\n').filter(|l| !l.contains("GONE")).collect::<String>());
    }

    #[test]
    fn template_switch_drops_one_intron_between_direct_repeats_only() {
        assert_eq!(edge_repeat(b"ACGTACGTACGTACGTTTTTTTTTTTTTTT", b"CCCCCCCCCAGTACGTTTCCCCCCCCCCCC"), 8); // 5 before + 3 after
        let d = std::env::temp_dir().join(format!("template_switch_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        // the ten bases ACGTTGCAAC stand before both edges of the intron 100-200
        let mut g: Vec<u8> = (0..400).map(|i| b"AC"[(i / 100) % 2]).collect();
        for e in [100, 200] {
            g[e - 10..e].copy_from_slice(b"ACGTTGCAAC");
        }
        g[89] = b'G';
        g[189] = b'T';
        (g[100], g[200]) = (b'G', b'T');
        std::fs::write(p("g.fa"), format!(">c\n{}\n", String::from_utf8(g).unwrap())).unwrap();
        std::fs::write(p("g.fa.fai"), "c\t400\t3\t400\t401\n").unwrap();
        let ex = |t: &str, e: &[(i64, i64)]| e.iter().map(|(a, b)| format!("c\tR\texon\t{}\t{b}\t.\t+\t.\ttranscript_id \"{t}\";\n", a + 1)).collect::<String>();
        let (one, two, mono) = (ex("one", &[(50, 100), (200, 250)]), ex("two", &[(50, 100), (200, 250), (300, 350)]), ex("mono", &[(50, 250)]));
        let all = [one.as_str(), &two, &mono].concat();
        assert_eq!(template_switch(&all, &p("g.fa"), 10).unwrap().0, [two.as_str(), &mono].concat());
        assert_eq!(template_switch(&all, &p("g.fa"), 11).unwrap().0, all);
    }

    #[test]
    fn trunc5_counts_reads_that_continue_on_the_five_prime_side() {
        let c: Chain = vec![(30, 40), (50, 60)];
        let longer: Chain = vec![(10, 20), (30, 40), (50, 60)]; // continues at lower coordinates: 5' on +
        let cnt: HashMap<Chain, u64> = [(c.clone(), 2), (longer.clone(), 2)].into_iter().collect();
        let plus: HashMap<Chain, &str> = [(c.clone(), "+"), (longer.clone(), "+")].into_iter().collect();
        assert_eq!(truncated(&cnt, &plus), HashSet::from_iter([&c]));
        assert!(truncated(&cnt, &[(c.clone(), "-")].into_iter().collect()).is_empty()); // 3' side on -
        assert!(truncated(&[(c.clone(), 3), (longer, 2)].into_iter().collect(), &plus).is_empty()); // fewer longer reads than full-chain reads
    }

    /// shift_class.py, shiftdrop.py --selftest; alt_events.load's reads
    #[test]
    fn shifted_site_partners_follow_the_scripts() {
        let a: Chain = vec![(10, 20), (30, 40), (50, 60)];
        let (one, two) = index([&a].into_iter());
        let p = |c: &[Iv]| partners(&c.to_vec(), &one, &two).iter().map(|p| (p.0, p.1)).collect::<Vec<_>>();
        assert_eq!(p(&[(10, 20), (32, 40), (50, 60)]), [(Shift::S1, (32, 40))]);
        assert_eq!((p(&[(12, 20), (30, 40), (50, 60)])[0].0, p(&[(10, 22), (30, 40), (50, 60)])[0].0, p(&[(10, 20), (30, 40), (50, 63)])[0].0), (Shift::S1t, Shift::S1, Shift::S1t));
        assert_eq!(p(&[(10, 22), (33, 40), (50, 60)]), [(Shift::S2, (10, 22))]);
        assert!(p(&a).is_empty() && p(&[(10, 20), (30, 60)]).is_empty());
        assert!(indel_cell(2, 1) && indel_cell(14, 14) && !indel_cell(0, 0) && !indel_cell(7, 3));
        // the weaker chain of a pair is the one named; equal reads: the one that sorts later
        let weak: Chain = vec![(10, 20), (32, 40), (50, 60)];
        let d: IndexMap<Chain, u64> = [(a.clone(), 5), (weak.clone(), 5)].into_iter().collect();
        assert_eq!(shifted(&d), [(&weak, (32, 40), (30, 40))]);
        assert_eq!((reads_attr("gene_id \"g\"; signature_reads \"3\"; reads \"7\";").unwrap(), reads_attr("reads 4;").unwrap(), reads_attr("oneread_reads \"9\";").unwrap()), (Some(7), Some(4), None));
        let gtf = "c\tR\ttranscript\t1\t60\t.\t+\t.\ttranscript_id \"t\"; reads \"3\";\nc\tR\texon\t41\t60\t.\t+\t.\ttranscript_id \"t\";\nc\tR\texon\t1\t20\t.\t+\t.\ttranscript_id \"t\";\nc\tR\texon\t1\t20\t.\t+\t.\ttranscript_id \"mono\";\n";
        assert_eq!(chain_reads(gtf).unwrap()[&("c", "+")], IndexMap::<Chain, u64>::from_iter([(vec![(20, 40)], 3)]));
    }

    /// alternative ends
    #[test]
    fn alt_ends_follow_the_script() {
        assert_eq!(alt_end(&[900, 900, 900, 1000], true, 1000), Some((900, 3, 4))); // commonest end upstream of the emitted one
        assert_eq!(alt_end(&[995, 995, 995, 1000], true, 1000), None); // within MIN_DIST
        assert_eq!(alt_end(&[900, 950, 1000], true, 1000), None); // no end with 2 reads away from the emitted one
        assert_eq!((alt_end(&[200, 200, 100, 100], false, 100), alt_end(&[200, 200, 200, 100, 100], false, 100), alt_end(&[], true, 5)), (None, Some((200, 3, 5)), None)); // - strand: tie to the more extended (smaller)
        let seq = [vec![b'c'; 60], b"AATAAA".to_vec(), vec![b'C'; 14], vec![b'A'; 20], vec![b'C'; 100]].concat();
        let cut = |s: &[u8], a: i64, b: i64| -> Result<Vec<u8>> { Ok(s[(a as usize).min(s.len())..(b as usize).min(s.len())].to_vec()) };
        assert_eq!((flags(|a, b| cut(&seq, a, b), true, 80).unwrap(), flags(|a, b| cut(&seq, a, b), true, 150).unwrap()), ((true, true), (false, false)));
        let rc: Vec<u8> = seq.to_ascii_uppercase().iter().rev().map(|b| match b { b'A' => b'T', b'T' => b'A', b'C' => b'G', _ => b'C' }).collect();
        assert_eq!(flags(|a, b| cut(&rc, a, b), false, seq.len() as i64 - 80).unwrap(), (true, true));
        assert_eq!(attrs(false, (200, 3, 5), true, false), " alt_tes \"201\"; alt_tes_reads \"3/5\"; alt_tes_polya_signal \"true\"; alt_tes_a_rich \"false\";");
    }

    /// the asserts at the top of long_intron_rival.py
    #[test]
    fn a_read_with_a_near_tied_record_without_the_long_intron_has_a_rival() {
        let n = |s: &str| s.as_bytes().to_vec();
        let recs: HashMap<Vec<u8>, Vec<(bool, i64, i64)>> = [(n("a"), vec![(true, 100, LONG), (false, 95, 0)]), (n("b"), vec![(true, 100, LONG), (false, 80, 0)]), (n("c"), vec![(true, 100, LONG), (false, 95, LONG + 5)])].into_iter().collect();
        assert_eq!(doubtful(&[n("a"), n("b")].into_iter().collect(), &recs, 10), (1, true));
        assert_eq!((doubtful(&[n("c")].into_iter().collect(), &recs, 10), doubtful(&[n("unseen")].into_iter().collect(), &recs, 10), doubtful(&HashSet::default(), &recs, 10)), ((0, false), (0, false), (0, false)));
    }

    /// unspliced_relatives.py --selftest
    #[test]
    fn unspliced_places_merge_by_overlap_and_a_model_there_is_a_hit() {
        let p = |q: &str, a: i64, b: i64, s: char| ("c", (q.as_bytes().to_vec(), a, b, s));
        let pl = places(vec![p("c", 5000, 5600, '-'), p("a", 100, 900, '+'), p("b", 150, 950, '+')]);
        assert_eq!(pl.iter().map(|x| (x.0, x.1, x.2, x.3.len())).collect::<Vec<_>>(), [("c", 100, 950, 2), ("c", 5000, 5600, 1)]);
        let (mono, exon) = (interval_index(vec![("c", 4000, 6000)]), interval_index(vec![("c", 0, 50)]));
        assert!(!hit(&mono, "c", 100, 950) && !hit(&exon, "c", 100, 950) && hit(&mono, "c", 5000, 5600) && hit(&interval_index(vec![("c", 0, 2000)]), "c", 100, 950));
        assert!(hit(&exon, "c", 20, 30) && hit(&mono, "c", 3000, 4000) && !hit(&mono, "c", 6000, 7000) && !hit(&mono, "d", 5000, 5600)); // a start at the place's end counts, an end at its start does not
        assert_eq!((most_common(['+', '-', '-', '+'].into_iter()), most_common(["g2", "g1", "g1"].into_iter())), (Some(('+', 2)), Some(("g1", 2))));
    }
}

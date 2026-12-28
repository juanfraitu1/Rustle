//! `rustle family-members FINAL.gtf RANKED.gtf BAM FASTA OUT.gtf [THREADS]` (row 2605; opt-in, RUSTLE_FAMILY_MEMBERS=1;
//! the default from 2026-12-22 to 2026-12-28): candidate members of gene families, places that have reads and a similar transcribed locus elsewhere but no transcript in the final GTF. Candidates: the
//! relative may be distant (median protein identity 0.43, row 2663), so membership is not claimed. OUT.gtf = the added models only, tagged
//! `rescued "family"`, with `family_like` = the transcript of another locus they resemble, and `primed "1"` where the 3' end looks internally primed. Needs mmseqs and minimap2 on PATH.
//! Candidates
//!   chains    the multi-exon chains of tiers 2 and 3 of PREFIX.ranked.gtf (seen in one read, or removed by a genome-wide rule);
//!   others    intron chains of >= MIN_READS primaries that hold a non-canonical intron: the assembler leaves such reads out as a whole;
//!   clusters  >= MIN_READS unspliced primaries with both ends within W bp, and those with the 3' end alone within W bp (cDNA is truncated at the
//!             5' end; one model starts where MIN_READS of them still reach, one where half of them do), and those that share no end but contain
//!             one reading frame (`anchored`). `reads` = the reads that reach the model's start. The read strand is taken as the transcript
//!             strand (Iso-Seq reads are oriented); where the splice sites of the spliced reads contradict that in more than 1 of 10, the contig
//!             gets no candidates built from reads (unoriented cDNA). A read of `others` with more splice sites of the other strand than of its
//!             own came in reversed: it counts for the other strand.
//! A candidate is kept when
//!   empty   no transcript of FINAL covers half of it on its strand (an unspliced one must also have half of its own length there: a pile that
//!           swallows a gene is not a model of it), and a chain does not hold half of a spliced one, nor share an intron with one that
//!           covers half of its reading frame (it would be another isoform of a gene that has its model);
//!   family  half of its longest reading frame (>= MIN_AA) aligns to that of ONE transcribed locus elsewhere, a FINAL gene or another candidate
//!           (mmseqs); a chain may instead align over half of its spliced sequence, in sense (minimap2), one seen in a single read only when an
//!           intron of the two falls at the same point of the alignment and it has two introns or more. The relative of a one-read chain is a
//!           FINAL gene, or both places have MIN_READS reads: two weak models do not support each other. Half of the frame / of the
//!           aligned bases must not be soft-masked: interspersed repeats join unrelated loci.
//!           An unspliced model is weaker evidence, so it must be a whole intronless member and not a piece of a spliced gene: the alignment also
//!           covers half of the relative's frame, the frame is >= FRAME of the model and no exon is shared with a spliced transcript of FINAL
//!           (STRONG of both frames when one is, outside the frame); or the alignment covers STRONG of both frames and the relative is a spliced
//!           FINAL gene (an intact intronless copy, whatever the length of its UTRs);
//! With --dna (row 2642) the relative is found by DNA alone: the spliced sequence aligns (minimap2 asm20) over half of the candidate and
//! >= MIN_DNA bp, for an unspliced one (>= MIN_READS reads, no exon shared with a spliced transcript) over half of the relative too.
//!   best    no better kept one of its kind overlaps half of the shorter (reads, capped at MIN_READS; then bases aligned to the relative).
//! Only candidates of >= --min-exons exons take part (3 since 2026-12-28, user, row 2663; 1 = all, the unspliced ones above included).
//! Every added model says how similar it is to its relative: family_dna_identity (minimap2, gaps counted once) over family_dna_aligned of its bases, and
//! family_protein_identity of the reading frames (mmseqs) when these found the relative; without a DNA alignment of the two, only the latter.
//! `all_reads_tied "1"` (row 2664): every read on its exons fits another place equally well or better (ms of all its alignments; which one is the primary is arbitrary between
//! equal copies and is not looked at). At least one of those copies is expressed, the reads do not say which. A label: nothing is dropped or left out of a count.
//! A chosen one is then dropped, unless --keep-fragments, when it is no transcript of its own next to a spliced one of FINAL on its strand (rows 2657, 2659):
//! one of its exons holds a whole intron of that one, or its introns are a consecutive part (or all) of that one's.
//! The genome-wide rules drop these models because one read, or an unspliced pile, is weak evidence by itself; a transcribed relative is the
//! second evidence.
use super::{each_record, int, windows, Iv};
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use rustle::genome::IndexedFasta;
use rustle::{gtf_attr, introns_of};
use std::cmp::Reverse;
use std::io::{BufRead, BufReader, Read, Write};
use std::process::{Command, Stdio};

const W: i64 = 50;
const MIN_READS: i64 = 3;
const HALF: f64 = 0.5;
const KEEP_MAX: i64 = 20_000; // longest unspliced model, as MONO_KEEP_MAX_BP in copy_assign
const NEAR: usize = 5; // candidates per place that are compared
const MIN_AA: usize = 80;
const FRAME: f64 = 0.25;
const STRONG: f64 = 0.8;
const MIN_DNA: i64 = 300;

/// A transcript; exons 0-based half-open, `contig` an index into the BAM's contigs.
#[derive(Clone, Debug, Default)]
struct Tx {
    contig: usize,
    strand: u8,
    exons: Vec<Iv>,
    reads: i64,
    score: f64,
    id: String,
    gene: Option<String>,
}

impl Tx {
    fn spliced(&self) -> bool {
        self.exons.len() > 1
    }
    fn len(&self) -> i64 {
        length(&self.exons)
    }
}

/// A GTF line that `load` reads: a transcript and its contig, or an exon and its transcript's id.
enum Row<'a> {
    Transcript(Option<usize>, Tx),
    Exon(&'a str, Iv),
}

fn row<'a>(l: &'a str, contigs: &FxHashMap<&str, usize>, low_tiers: bool) -> Result<Option<Row<'a>>> {
    let mut f = [""; 9];
    if l.split('\t').zip(&mut f).map(|(x, y)| *y = x).count() < 9 {
        return Ok(None);
    }
    let id = || gtf_attr(f[8], "transcript_id").unwrap_or("");
    let num = |key, or| gtf_attr(f[8], key).map_or(Ok(or), |x| x.trim().parse::<f64>().with_context(|| format!("{key} is not a number: {l}")));
    Ok(match f[2] {
        "exon" => Some(Row::Exon(id(), (int(f[3])? - 1, int(f[4])?))),
        "transcript" if !low_tiers || matches!(gtf_attr(f[8], "list_tier"), Some("2" | "3")) => {
            let strand = f[6].bytes().next().unwrap_or(b'.');
            let t = Tx { contig: 0, strand, exons: Vec::new(), reads: num("reads", 1.0)? as i64, score: num("oneread_score", 0.0)?, id: id().into(), gene: gtf_attr(f[8], "gene_id").map(Into::into) };
            Some(Row::Transcript(contigs.get(f[0]).copied(), t))
        }
        _ => None,
    })
}

/// The transcripts of a GTF by contig; `low_tiers`: only tiers 2 and 3 of a ranked list. A repeated id replaces the one before.
fn load(path: &str, contigs: &FxHashMap<&str, usize>, low_tiers: bool) -> Result<Vec<Vec<Tx>>> {
    let mut all: IndexMap<String, (Option<usize>, Tx), rustc_hash::FxBuildHasher> = IndexMap::default();
    let (mut file, mut block) = (rustle::open_text(path)?, Vec::new());
    loop {
        block.clear(); // whole lines, 64 MB at a time
        file.by_ref().take(1 << 26).read_to_end(&mut block)?;
        file.read_until(b'\n', &mut block)?;
        if block.is_empty() {
            break;
        }
        let rows: Vec<Row> = std::str::from_utf8(&block)?.par_lines().filter_map(|l| row(l, contigs, low_tiers).transpose()).collect::<Result<_>>().with_context(|| format!("read {path}"))?;
        let mut last = ("", None); // the lookup of the exon line before
        for r in rows {
            match r {
                Row::Transcript(contig, t) => {
                    all.insert(t.id.clone(), (contig, t));
                    last = ("", None);
                }
                Row::Exon(id, e) => {
                    if last.0 != id || id.is_empty() {
                        last = (id, all.get_index_of(id));
                    }
                    if let Some(k) = last.1 {
                        all[k].1.exons.push(e);
                    }
                }
            }
        }
    }
    let mut by = vec![Vec::new(); contigs.len()];
    for (contig, mut t) in all.into_values() {
        if let (Some(contig), false) = (contig, t.exons.is_empty()) {
            t.exons.sort_unstable();
            t.contig = contig;
            by[contig].push(t);
        }
    }
    Ok(by)
}

/// (start, end) of the reads of one contig and strand -> (start, end, n): the read end pair with most reads within W seeds, its reads leave, repeat
fn clusters(reads: &[Iv]) -> Vec<(i64, i64, i64)> {
    let mut sorted = reads.to_vec();
    sorted.par_sort_unstable();
    let mut keys: Vec<(Iv, i64)> = Vec::new();
    for r in sorted {
        match keys.last_mut() {
            Some(k) if k.0 == r => k.1 += 1,
            _ => keys.push((r, 1)),
        }
    }
    let keys = &keys;
    let members = |k: Iv| {
        let from = keys.partition_point(|x| x.0 .0 < k.0 - W);
        (from..keys.len()).take_while(move |&i| keys[i].0 .0 <= k.0 + W).filter(move |&i| (keys[i].0 .1 - k.1).abs() <= W)
    };
    let size: Vec<i64> = (0..keys.len()).into_par_iter().map(|i| members(keys[i].0).map(|j| keys[j].1).sum()).collect();
    let mut left: Vec<i64> = keys.iter().map(|k| k.1).collect();
    let mut order: Vec<usize> = (0..keys.len()).filter(|&i| size[i] >= MIN_READS).collect();
    order.sort_by_key(|&i| Reverse(size[i]));
    let mut out = Vec::new();
    for i in order {
        if left[i] == 0 {
            continue;
        }
        let m: Vec<usize> = members(keys[i].0).filter(|&j| left[j] > 0).collect();
        let n: i64 = m.iter().map(|&j| left[j]).sum();
        if n < MIN_READS {
            continue;
        }
        let median = |end: fn(Iv) -> i64| {
            let mut v: Vec<i64> = m.iter().flat_map(|&j| std::iter::repeat_n(end(keys[j].0), left[j] as usize)).collect();
            v.sort_unstable();
            v[(n as usize - 1) / 2]
        };
        out.push((median(|k| k.0), median(|k| k.1), n));
        m.iter().for_each(|&j| left[j] = 0);
    }
    out
}

/// clusters by the 3' end alone: the 5' end where MIN_READS reads still reach, and where half of them do
fn tails(reads: &[Iv], minus: bool) -> Vec<(i64, i64, i64)> {
    let mut v: Vec<Iv> = reads.iter().map(|&(s, e)| if minus { (-s, -e) } else { (e, s) }).collect();
    v.par_sort_unstable();
    let around = |x: i64| v.partition_point(|r| r.0 < x - W)..v.partition_point(|r| r.0 <= x + W);
    let mut order: Vec<(Reverse<usize>, i64)> = v.chunk_by(|a, b| a.0 == b.0).map(|c| (Reverse(around(c[0].0).len()), c[0].0)).collect();
    order.sort_unstable();
    let (mut free, mut out, min) = (vec![true; v.len()], Vec::new(), MIN_READS as usize);
    for (Reverse(size), x) in order {
        if size < min {
            break;
        }
        let m: Vec<usize> = around(x).filter(|&i| free[i]).collect();
        if m.len() < min {
            continue;
        }
        m.iter().for_each(|&i| free[i] = false);
        let half = (m.len() - 1) / 2;
        let three = v[m[half]].0;
        let mut five: Vec<i64> = m.iter().map(|&i| v[i].1).collect(); // genomic start, or - genomic end on the minus strand
        five.sort_unstable();
        for k in [min - 1, half].into_iter().take(1 + (half > min - 1) as usize) {
            out.push(if minus { (-three, -five[k], k as i64 + 1) } else { (five[k], three, k as i64 + 1) });
        }
    }
    out
}

/// Models for reads whose ends do not agree: where MIN_READS overlap, the longest frame (>= MIN_AA) that as many contain; median ends.
fn anchored(reads: &[Iv], minus: bool, sequence: impl Fn(i64, i64) -> Result<Vec<u8>> + Sync) -> Result<Vec<(i64, i64, i64)>> {
    let mut ends: Vec<Iv> = reads.iter().flat_map(|r| [(r.0, 1), (r.1, -1)]).collect();
    ends.par_sort_unstable();
    let mut v = reads.to_vec();
    v.par_sort_unstable();
    let (mut depth, mut from, mut deep) = (0, None, Vec::new());
    for (p, k) in ends {
        depth += k;
        if depth >= MIN_READS {
            from = from.or(Some(p));
        } else if let Some(a) = from.take() {
            if (3 * MIN_AA as i64..=KEEP_MAX).contains(&(p - a)) {
                deep.push((a, p));
            }
        }
    }
    let one = |(a, p): Iv| -> Result<Option<(i64, i64, i64)>> {
        let (aa, _, i) = frame(&sequence(a, p)?);
        if aa.len() < MIN_AA {
            return Ok(None);
        }
        let (i, n) = (i as i64, 3 * aa.len() as i64);
        let (x, y) = if minus { (p - i - n, p - i) } else { (a + i, a + i + n) };
        let m: Vec<Iv> = v[v.partition_point(|r| r.0 < x - KEEP_MAX)..v.partition_point(|r| r.0 <= x)].iter().copied().filter(|r| r.1 >= y).collect();
        if m.len() < MIN_READS as usize {
            return Ok(None);
        }
        let mut e: Vec<i64> = m.iter().map(|r| r.1).collect();
        e.sort_unstable();
        Ok(Some((m[(m.len() - 1) / 2].0, e[m.len() / 2], (m.len() as i64 + 1) / 2)))
    };
    Ok(deep.into_par_iter().map(one).collect::<Result<Vec<_>>>()?.into_iter().flatten().collect())
}

/// What the primaries of a contig, or of a window of it, give.
#[derive(Default)]
struct Reads {
    /// spliced reads whose splice sites contradict, and agree with, the read's strand
    against: u64,
    along: u64,
    /// (minus strand, intron chain) with a non-canonical intron -> the reads' ends, in the order of the file
    odd: IndexMap<(bool, Vec<Iv>), Vec<Iv>>,
    /// the ends of the unspliced reads, by strand
    unspliced: [Vec<Iv>; 2],
}

fn oriented(against: u64, along: u64) -> bool {
    against as f64 <= 0.1 * (against + along) as f64 || against + along < 20
}

/// The strand of a spliced read: that of most of its splice sites (`sides` = plus strand introns - minus strand ones), without a majority the read's.
fn minus_strand(read: bool, sides: i64) -> bool {
    if sides == 0 { read } else { sides < 0 }
}

fn fetch(fa: &IndexedFasta, contig: &str, s: i64, e: i64) -> Result<Vec<u8>> {
    fa.fetch(contig, s, e).with_context(|| format!("{contig}:{s}-{e} is not in the FASTA"))
}

fn scan(bam: &str, fa: &IndexedFasta, (contig, lo, hi): (&str, u64, u64)) -> Result<Reads> {
    let (mut r, mut strand) = (Reads::default(), FxHashMap::<Iv, i8>::default());
    each_record(bam, contig, lo, hi, |rec, start| {
        if rec.flags().bits() & 0x904 != 0 {
            return Ok(());
        }
        let (introns, end) = rustle::bam::cigar_introns(start, rec)?;
        let minus = rec.flags().is_reverse_complemented();
        if introns.is_empty() {
            if end - start <= KEEP_MAX {
                r.unspliced[minus as usize].push((start, end));
            }
            return Ok(());
        }
        let (mut first, mut canonical, mut sides) = (0, true, 0);
        for (k, &(s, e)) in introns.iter().enumerate() {
            let side = match strand.get(&(s, e)) {
                Some(x) => *x,
                None => {
                    let site = [fetch(fa, contig, s, s + 2)?, fetch(fa, contig, e - 2, e)?].concat().to_ascii_uppercase();
                    let x = match &site[..] {
                        b"GTAG" | b"GCAG" | b"ATAC" => 1,
                        b"CTAC" | b"CTGC" | b"GTAT" => -1, // a minus strand intron as the genome reads
                        _ => 0,
                    };
                    strand.insert((s, e), x);
                    x
                }
            };
            first = if k == 0 { side } else { first };
            canonical &= side != 0;
            sides += side as i64;
        }
        if !canonical {
            r.odd.entry((minus_strand(minus, sides), introns)).or_default().push((start, end));
        } else if (first < 0) == minus {
            r.along += 1;
        } else {
            r.against += 1;
        }
        Ok(())
    })?;
    Ok(r)
}

/// The end clusters of one contig, and its intron chains with a non-canonical intron.
fn from_reads(r: Reads, fa: &IndexedFasta, contig: usize, name: &str, min_exons: usize) -> Result<Vec<Tx>> {
    if !oriented(r.against, r.along) {
        return Ok(Vec::new());
    }
    let tx = |minus: bool, exons: Vec<Iv>, reads: i64, tail: String| {
        let id = format!("FM_{name}_{}{}{}{tail}", exons[0].0, if minus { "r" } else { "f" }, exons[exons.len() - 1].1);
        Tx { contig, strand: if minus { b'-' } else { b'+' }, exons, reads, score: 0.0, id, gene: None }
    };
    let mut out = Vec::new();
    for ((minus, introns), v) in r.odd {
        if v.len() < MIN_READS as usize {
            continue;
        }
        let median = |end: fn(&Iv) -> i64| {
            let mut x: Vec<i64> = v.iter().map(end).collect();
            x.sort_unstable();
            x[(x.len() - 1) / 2]
        };
        let starts = std::iter::once(median(|x| x.0)).chain(introns.iter().map(|i| i.1));
        let ends = introns.iter().map(|i| i.0).chain([median(|x| x.1)]);
        out.push(tx(minus, starts.zip(ends).collect(), v.len() as i64, format!("_{}", introns.len() + 1)));
    }
    for (minus, reads) in [false, true].into_iter().zip(&r.unspliced).filter(|_| min_exons < 2) {
        let sequence = |a, z| Ok(oriented_seq(fetch(fa, name, a, z)?, minus));
        let (a, (t, c)) = rayon::join(|| anchored(reads, minus, sequence), || rayon::join(|| tails(reads, minus), || clusters(reads)));
        let models: IndexMap<Iv, i64> = a?.into_iter().chain(t).chain(c).map(|(p, q, n)| ((p, q), n)).collect(); // the last count of a pair of ends
        out.extend(models.into_iter().filter(|((p, q), _)| q > p).map(|(x, n)| tx(minus, vec![x], n, String::new())));
    }
    Ok(out)
}

/// Transcripts by the 16 kb bins of their exons, on contig and strand.
#[derive(Default)]
struct Cover<'a>(FxHashMap<(usize, u8, i64), Vec<(i64, i64, &'a Tx)>>);

impl<'a> Cover<'a> {
    fn of(tx: impl IntoIterator<Item = &'a Tx>) -> Self {
        let mut c = Cover::default();
        tx.into_iter().for_each(|t| c.add(t));
        c
    }
    fn bins(exons: &[Iv]) -> Vec<i64> {
        let mut v: Vec<i64> = exons.iter().flat_map(|&(s, e)| s >> 14..=(e - 1) >> 14).collect();
        v.sort_unstable();
        v.dedup();
        v
    }
    fn add(&mut self, t: &'a Tx) {
        for b in Self::bins(&t.exons) {
            self.0.entry((t.contig, t.strand, b)).or_default().push((t.exons[0].0, t.exons[t.exons.len() - 1].1, t));
        }
    }
    /// Those whose span meets that of `exons` and that have an exon in a bin of theirs.
    fn near(&self, t: &Tx, exons: &[Iv]) -> Vec<&'a Tx> {
        let (Some(first), Some(last)) = (exons.first(), exons.last()) else { return Vec::new() };
        let mut v: Vec<&Tx> = Vec::new();
        for b in Self::bins(exons) {
            v.extend(self.0.get(&(t.contig, t.strand, b)).into_iter().flatten().filter(|x| x.0 < last.1 && x.1 > first.0).map(|x| x.2));
        }
        v.sort_unstable_by_key(|x| *x as *const Tx);
        v.dedup_by_key(|x| *x as *const Tx);
        v
    }
    /// Bases of `exons` covered by any single one.
    fn shared(&self, t: &Tx, exons: &[Iv]) -> i64 {
        self.near(t, exons).iter().map(|x| rustle::shared_bases(exons, &x.exons)).max().unwrap_or(0)
    }
    /// Does one of them model `t` already?
    fn models(&self, t: &Tx) -> bool {
        self.near(t, &t.exons).iter().any(|x| {
            let o = rustle::shared_bases(&t.exons, &x.exons) as f64;
            let holds = o >= HALF * x.len() as f64;
            o >= HALF * t.len() as f64 && (x.spliced() || holds) || t.spliced() && x.spliced() && holds
        })
    }
    /// The transcripts that share an intron with t.
    fn isoforms(&self, t: &Tx) -> Vec<&'a Tx> {
        let own: FxHashSet<Iv> = introns_of(&t.exons).collect();
        let mut v = if own.is_empty() { Vec::new() } else { self.near(t, &t.exons) };
        v.retain(|x| introns_of(&x.exons).any(|i| own.contains(&i)));
        v
    }
    /// Does an exon of t hold a whole intron of one of them, or are the introns of t a consecutive part of those of one?
    fn fragment(&self, t: &Tx) -> bool {
        let own: Vec<Iv> = introns_of(&t.exons).collect();
        self.near(t, &t.exons).iter().any(|x| {
            let theirs: Vec<Iv> = introns_of(&x.exons).collect();
            theirs.iter().any(|i| t.exons.iter().any(|e| e.0 < i.0 && i.1 < e.1)) || !own.is_empty() && theirs.windows(own.len()).any(|w| w == own)
        })
    }
}

fn length(exons: &[Iv]) -> i64 {
    exons.iter().map(|x| x.1 - x.0).sum()
}

fn oriented_seq(s: Vec<u8>, minus: bool) -> Vec<u8> {
    if minus { rustle::seq_utils::revcomp_keep_case(&s) } else { s }
}

/// The spliced sense sequence, soft-masking kept.
fn seq(fa: &IndexedFasta, contig: &str, t: &Tx) -> Result<Vec<u8>> {
    let mut s = Vec::with_capacity(t.len() as usize);
    for &(a, b) in &t.exons {
        s.extend(fetch(fa, contig, a, b)?);
    }
    Ok(oriented_seq(s, t.strand == b'-'))
}

/// T, C, A, G -> 0..3, anything else 4
const BASE: [u8; 256] = {
    let mut t = [4; 256];
    let mut k = 0;
    while k < 8 {
        t[b"TCAGtcag"[k] as usize] = k as u8 % 4;
        k += 1;
    }
    t
};

fn amino(codon: &[u8]) -> u8 {
    let [a, b, c] = [0, 1, 2].map(|k| BASE[codon[k] as usize] as usize);
    if a | b | c > 3 { b'X' } else { b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * a + 4 * b + c] }
}

/// Longest ATG..stop (or ..end) of a sense sequence: (protein, share of its bases that are not soft-masked, start).
fn frame(s: &[u8]) -> (Vec<u8>, f64, usize) {
    let (mut n, mut start) = (0, 0); // codons
    for f in 0..3.min(s.len()) {
        let mut m = None;
        for (k, aa) in s[f..].chunks_exact(3).map(amino).chain([b'*']).enumerate() {
            if aa == b'M' && m.is_none() {
                m = Some(k);
            } else if aa == b'*' {
                if let Some(m) = m.take().filter(|m| k - m > n) {
                    (n, start) = (k - m, f + 3 * m);
                }
            }
        }
    }
    let s = &s[start..start + 3 * n];
    (s.chunks_exact(3).map(amino).collect(), s.iter().filter(|c| c.is_ascii_uppercase()).count() as f64 / s.len().max(1) as f64, start)
}

/// The genomic blocks of bases a..b of a transcript's sense sequence.
fn part(t: &Tx, a: i64, b: i64) -> Vec<Iv> {
    let (a, b) = if t.strand == b'-' { (t.len() - b, t.len() - a) } else { (a, b) };
    let mut n = 0;
    let block = |&(s, e): &Iv| {
        let x = (s.max(s + a - n), e.min(s + b - n));
        n += e - s;
        x
    };
    t.exons.iter().map(block).filter(|x| x.0 < x.1).collect()
}

/// A transcript as the family test needs it.
struct Model {
    tx: Tx,
    seq: Vec<u8>,
    protein: Vec<u8>,
    /// share of the frame that is not soft-masked
    unmasked: f64,
    /// an unspliced one shares an exon with a spliced final transcript: 0 no, 1 outside its frame, 2 with half of its frame
    piece: usize,
    /// the reads of all chains of the place
    support: i64,
    /// a piece of a spliced final transcript, or one that keeps an intron of it (`Cover::fragment`)
    fragment: bool,
}

/// One contig: how many candidates, how many of them at empty places, the NEAR best of each place, the final genes (the most read isoform
/// of each, and the one with the longest frame).
fn prepare(name: &str, fa: &IndexedFasta, fin: &[Tx], mut cand: Vec<Tx>) -> Result<(usize, usize, Vec<Model>, Vec<Model>)> {
    let (have, spliced, total) = (Cover::of(fin), Cover::of(fin.iter().filter(|t| t.spliced())), cand.len());
    // another isoform of a gene that has its model
    let known = |t: &Tx| -> Result<bool> {
        let x = have.isoforms(t);
        if x.is_empty() {
            return Ok(false);
        }
        let (aa, _, i) = frame(&seq(fa, name, t)?);
        let f = part(t, i as i64, (i + 3 * aa.len()) as i64);
        Ok(aa.len() < MIN_AA || x.iter().any(|y| rustle::shared_bases(&f, &y.exons) as f64 >= HALF * 3.0 * aa.len() as f64))
    };
    let keep = cand.par_iter().map(|t| Ok(matches!(t.strand, b'+' | b'-') && !have.models(t) && !known(t)?)).collect::<Result<Vec<bool>>>()?;
    let mut keep = keep.into_iter();
    cand.retain(|_| keep.next().unwrap());
    let key = |t: &Tx| (-t.reads.min(MIN_READS), if t.spliced() { -t.len() } else { 0 }, -t.reads);
    cand.par_sort_by(|a, b| key(a).cmp(&key(b)).then_with(|| a.id.cmp(&b.id)));
    let (mut seen, mut near) = ([Cover::default(), Cover::default()], Vec::new());
    for t in &cand {
        let at = &mut seen[t.spliced() as usize];
        if at.near(t, &t.exons).iter().filter(|x| rustle::shared_bases(&t.exons, &x.exons) > 0).count() < NEAR {
            at.add(t);
            near.push(t);
        }
    }
    let chains = Cover::of(cand.iter().filter(|t| t.spliced()));
    let model = |t: &Tx| -> Result<(Model, usize)> {
        let seq = seq(fa, name, t)?;
        let (protein, unmasked, start) = frame(&seq);
        Ok((Model { tx: t.clone(), seq, protein, unmasked, piece: 0, support: t.reads, fragment: false }, start))
    };
    let candidate = |t: &&Tx| -> Result<Model> {
        let (mut m, i) = model(t)?;
        m.fragment = spliced.fragment(t);
        if t.spliced() {
            m.support = chains.near(t, &t.exons).iter().filter(|x| rustle::shared_bases(&t.exons, &x.exons) as f64 >= HALF * t.len().min(x.len()) as f64).map(|x| x.reads).sum();
        } else if spliced.shared(t, &t.exons) > 0 {
            let n = 3 * m.protein.len() as i64;
            m.piece = 1 + (spliced.shared(t, &part(t, i as i64, i as i64 + n)) as f64 >= HALF * n as f64) as usize;
        }
        Ok(m)
    };
    let near_models = near.par_iter().map(candidate).collect::<Result<Vec<_>>>()?;
    let mut all: Vec<Option<Model>> = fin.par_iter().map(|t| Ok(Some(model(t)?.0))).collect::<Result<_>>()?;
    let mut genes: IndexMap<&Option<String>, Iv> = IndexMap::new(); // the most read isoform, the longest frame
    let frame_len = |k: i64| all[k as usize].as_ref().unwrap().protein.len();
    for (k, t) in fin.iter().enumerate() {
        let (k, g) = (k as i64, genes.entry(&t.gene).or_insert((k as i64, k as i64)));
        g.0 = if t.reads > fin[g.0 as usize].reads { k } else { g.0 };
        g.1 = if frame_len(k) > frame_len(g.1) { k } else { g.1 };
    }
    let picked: Vec<usize> = genes.values().flat_map(|&(a, b)| [Some(a), (b != a).then_some(b)]).flatten().map(|k| k as usize).collect();
    Ok((total, cand.len(), near_models, picked.into_iter().map(|k| all[k].take().unwrap()).collect()))
}

/// The introns' places in the spliced sense sequence.
fn junctions(t: &Tx) -> Vec<i64> {
    let mut v: Vec<i64> = t.exons.iter().map(|x| x.1 - x.0).collect();
    if t.strand == b'-' {
        v.reverse();
    }
    v.pop();
    let mut n = 0;
    v.iter_mut().for_each(|x| { n += *x; *x = n });
    v
}

/// Does an intron of q fall within 3 bases of one of r where a PAF alignment pairs the two?
fn shares_intron(q: &Tx, r: &Tx, start: i64, rstart: i64, cigar: &str) -> bool {
    let (mut a, mut b, own, want) = (start, rstart, junctions(q), junctions(r));
    for (n, op) in rustle::cigar_ops(cigar, b"MIDX=") {
        match op {
            b'I' => a += n,
            b'D' => b += n,
            _ => {
                if own.iter().any(|&j| a <= j && j <= a + n && want.iter().any(|w| (b + j - a - w).abs() <= 3)) {
                    return true;
                }
                a += n;
                b += n;
            }
        }
    }
    false
}

fn fasta<'a>(path: &str, rows: impl Iterator<Item = (char, usize, &'a [u8])>) -> Result<bool> {
    let (mut w, mut any) = (rustle::create(path)?, false);
    for (kind, i, s) in rows {
        write!(w, ">{kind}{i}\n")?;
        w.write_all(s)?;
        w.write_all(b"\n")?;
        any = true;
    }
    w.flush()?;
    Ok(any)
}

fn rows(kind: char, v: &[Model], ok: fn(&Model) -> bool, s: fn(&Model) -> &[u8]) -> impl Iterator<Item = (char, usize, &[u8])> + Clone {
    v.iter().enumerate().filter(move |x| ok(x.1)).map(move |(i, m)| (kind, i, s(m)))
}

/// (passed as a whole intronless member, bases aligned to the relative, its name)
type Relative = (bool, i64, String);

/// How similar a model is to its relative: identity and aligned share of the DNA, identity of the reading frames.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Similar {
    dna: Option<(f64, f64)>,
    protein: Option<f64>,
}

impl Similar {
    fn text(&self) -> String {
        let dna = self.dna.map_or(String::new(), |(i, a)| format!(" family_dna_identity \"{i:.4}\"; family_dna_aligned \"{a:.2}\";"));
        dna + &self.protein.map_or(String::new(), |i| format!(" family_protein_identity \"{i:.3}\";"))
    }
}

/// c12 = a candidate, t12 = a final gene, in the files given to mmseqs and minimap2
type Name = (bool, usize);

/// The family test: per candidate its best relative (ties by name: mmseqs writes its hits in no fixed order), None = it has none.
struct Family<'a> {
    cand: &'a [Model],
    genes: &'a [Model],
    tmp: &'a str,
    threads: &'a str,
    dna: bool,
}

impl Family<'_> {
    fn name(&self, n: &str) -> Result<Name> {
        Ok((n.starts_with('t'), n[1..].parse()?))
    }
    fn locus(&self, (gene, k): Name) -> &Tx {
        if gene { &self.genes[k].tx } else { &self.cand[k].tx }
    }
    fn related(&self, i: usize, r: Name) -> bool {
        let (a, b) = (&self.cand[i], self.locus(r));
        !(a.tx.contig == b.contig && rustle::shared_bases(&a.tx.exons, &b.exons) > 0) // on either strand
            && (a.tx.reads > 1 || r.0 || a.support.min(self.cand[r.1].support) >= MIN_READS)
    }

    /// Reading frames against reading frames: the relatives, and the identity of the frames to them.
    fn by_protein(&self) -> Result<Vec<Option<(Relative, f64)>>> {
        let mut best: Vec<Option<(Relative, f64)>> = vec![None; self.cand.len()];
        let [q, d] = ["q.faa", "d.faa"].map(|x| format!("{}/{x}", self.tmp));
        let ok = |m: &Model| m.protein.len() >= MIN_AA && m.unmasked >= HALF;
        let framed = rows('c', self.cand, ok, |m| &m.protein);
        if !fasta(&q, framed.clone())? {
            return Ok(best);
        }
        fasta(&d, rows('t', self.genes, ok, |m| &m.protein).chain(framed))?;
        // mmseqs writes hundreds of small files: the node's own disk saves seconds; a full or noexec one falls back to the place of OUT
        let search = |place: &std::path::Path| -> Result<String> {
            let dir = place.join(format!("rustle_mmseqs.{}", std::process::id()));
            std::fs::create_dir(&dir).with_context(|| format!("create {}", dir.display()))?;
            let done = Command::new("mmseqs")
                .args(["easy-search", &q, &d]).args([dir.join("hits"), dir.join("tmp")])
                .args(["-e", "1e-5", "-s", "5.7", "-c", &HALF.to_string(), "--cov-mode", "2", "--max-seqs", "100", "--threads", self.threads])
                .args(["--format-output", "query,target,alnlen,qcov,tcov,fident", "-v", "1"])
                .stdout(Stdio::null())
                .status();
            let hits = std::fs::read_to_string(dir.join("hits"));
            let _ = std::fs::remove_dir_all(&dir);
            let done = done.context("run mmseqs")?;
            ensure!(done.success(), "mmseqs easy-search in {} failed: {done}", place.display());
            Ok(hits?)
        };
        let hits = search(&std::env::temp_dir()).or_else(|e| {
            eprintln!("family_members: {e:#}; again in {}", self.tmp);
            search(self.tmp.as_ref())
        })?;
        for l in hits.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() == 6, "mmseqs: not six fields: {l}");
            let ((_, i), r) = (self.name(f[0])?, self.name(f[1])?);
            if !self.related(i, r) {
                continue;
            }
            let (m, relative) = (&self.cand[i], self.locus(r));
            let both = f[3].parse::<f64>()?.min(f[4].parse()?);
            let whole = 3.0 * m.protein.len() as f64 >= FRAME * m.seq.len() as f64 && both >= [HALF, STRONG, 2.0][m.piece];
            if m.tx.spliced() || whole || both >= STRONG && m.piece < 2 && r.0 && relative.spliced() {
                let new = ((whole, 3 * int(f[2])?, relative.id.clone()), f[5].parse()?);
                if best[i].as_ref().is_none_or(|b| new.0 > b.0 || new.0 == b.0 && new.1 > b.1) {
                    best[i] = Some(new);
                }
            }
        }
        Ok(best)
    }

    /// Spliced sequences of chains against each other, in sense: the relatives, and the similarity of every pair that aligns.
    #[allow(clippy::type_complexity)]
    fn by_sequence(&self) -> Result<(Vec<Option<Relative>>, FxHashMap<(usize, &str), (f64, f64)>)> {
        let mut pairs: FxHashMap<(usize, &str), (f64, f64)> = FxHashMap::default();
        let mut best: Vec<Option<Relative>> = vec![None; self.cand.len()];
        let [q, d] = ["q.fa", "d.fa"].map(|x| format!("{}/{x}", self.tmp));
        let chain: fn(&Model) -> bool = |m| m.tx.exons.len() > if m.tx.reads > 1 { 1 } else { 2 };
        let any: fn(&Model) -> bool = |m| if m.tx.spliced() { m.tx.reads > 1 || m.tx.exons.len() > 2 } else { m.tx.reads >= MIN_READS && m.piece == 0 };
        if !fasta(&q, rows('c', self.cand, if self.dna { any } else { chain }, |m| &m.seq))? {
            return Ok((best, pairs));
        }
        fasta(&d, rows('t', self.genes, |_| true, |m| &m.seq).chain(rows('c', self.cand, |m| m.tx.spliced(), |m| &m.seq)))?;
        let mut map = Command::new("minimap2")
            .args(if self.dna { &["-x", "asm20"][..] } else { &["-x", "map-ont", "-k13"] })
            .args(["-c", "--for-only", "-N", "50", "-p", "0.1", "-t", self.threads, &d, &q])
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .context("run minimap2")?;
        // (candidate, relative) with the aligned part of the candidate, whether the alignment pairs two introns, and its divergence
        type Hit = ((usize, Name), Iv, bool, f64);
        let hit = |l: std::io::Result<String>| -> Result<Option<Hit>> {
            let l = l?;
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() > 12, "minimap2: not a PAF line: {l}");
            let ((_, i), r) = (self.name(f[0])?, self.name(f[5])?);
            if !self.related(i, r) {
                return Ok(None);
            }
            let (t, start) = (&self.cand[i].tx, int(f[2])?);
            let cigar = f[12..].iter().find_map(|x| x.strip_prefix("cg:Z:")).context("minimap2: a PAF line without cg:Z")?;
            let de: f64 = f[12..].iter().find_map(|x| x.strip_prefix("de:f:")).context("minimap2: a PAF line without de:f")?.parse()?;
            Ok(Some(((i, r), (start, int(f[3])?), t.reads > 1 || shares_intron(t, self.locus(r), start, int(f[7])?, cigar), de)))
        };
        let mut found: Vec<Hit> = BufReader::with_capacity(1 << 20, map.stdout.take().unwrap()).lines().par_bridge().filter_map(|l| hit(l).transpose()).collect::<Result<_>>()?;
        let done = map.wait()?;
        ensure!(done.success(), "minimap2 failed: {done}");
        found.par_sort_unstable_by(|a, b| (a.0, a.1, a.2).cmp(&(b.0, b.1, b.2)).then(a.3.total_cmp(&b.3)));
        for h in found.chunk_by(|a, b| a.0 == b.0) {
            let (i, r) = h[0].0;
            let (iv, s) = (rustle::merge_ivs(h.iter().map(|x| x.1).collect()), &self.cand[i].seq);
            let n = length(&iv);
            let (same, all) = h.iter().map(|x| ((1.0 - x.3) * (x.1 .1 - x.1 .0) as f64, (x.1 .1 - x.1 .0) as f64)).fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
            pairs.insert((i, self.locus(r).id.as_str()), (same / all, n as f64 / s.len() as f64));
            if !h.iter().any(|x| x.2) {
                continue;
            }
            let unmasked: usize = iv.iter().map(|x| s[x.0 as usize..x.1 as usize].iter().filter(|c| c.is_ascii_uppercase()).count()).sum();
            let similar = !self.dna || n >= MIN_DNA && (self.cand[i].tx.spliced() || n as f64 >= HALF * self.locus(r).len() as f64);
            if similar && n as f64 >= HALF * s.len() as f64 && unmasked as f64 >= HALF * n as f64 {
                best[i] = best[i].take().max(Some((false, n, self.locus(r).id.clone())));
            }
        }
        Ok((best, pairs))
    }

    /// The sequence test counts only for candidates that fail the protein test; both run at the same time.
    fn relatives(&self) -> Result<Vec<Option<(Relative, Similar)>>> {
        let (protein, sequence) = if self.dna { (Ok(vec![None; self.cand.len()]), self.by_sequence()) } else { rayon::join(|| self.by_protein(), || self.by_sequence()) };
        let (sequence, pairs) = sequence?;
        let one = |(i, (p, s)): (usize, (Option<(Relative, f64)>, Option<Relative>))| {
            let (relative, protein) = match (p, s) {
                (Some((r, x)), _) => (r, Some(x)),
                (None, s) => (s?, None),
            };
            let dna = pairs.get(&(i, relative.2.as_str())).copied();
            Some((relative, Similar { dna, protein }))
        };
        Ok(protein?.into_iter().zip(sequence).enumerate().map(one).collect())
    }
}

/// Best first, one chain and one cluster per place.
fn choose(cand: &[&Tx], rel: &[Option<Relative>]) -> Vec<usize> {
    let mut order: Vec<(usize, &Tx, &Relative)> = rel.iter().enumerate().filter_map(|(i, r)| Some((i, cand[i], r.as_ref()?))).collect();
    order.sort_by(|(_, a, r), (_, b, s)| {
        let key = |t: &Tx, r: &Relative| (!t.spliced() && !r.0, -t.reads.min(MIN_READS), -r.1);
        let rest = |t: &Tx| (-t.reads, -t.len());
        key(a, r).cmp(&key(b, s)).then(b.score.total_cmp(&a.score)).then_with(|| rest(a).cmp(&rest(b))).then_with(|| a.id.cmp(&b.id))
    });
    let (mut kept, mut out) = ([Cover::default(), Cover::default()], Vec::new());
    for (i, t, _) in order {
        let at = &mut kept[t.spliced() as usize];
        if at.near(t, &t.exons).iter().all(|x| (rustle::shared_bases(&t.exons, &x.exons) as f64) < HALF * t.len().min(x.len()) as f64) {
            at.add(t);
            out.push(i);
        }
    }
    out
}

/// `.oneread`, `.tail` and either with `.f1` leave the end of an id.
fn base_id(id: &str) -> &str {
    let cut = id.strip_suffix(".f1").unwrap_or(id);
    cut.strip_suffix(".oneread").or(cut.strip_suffix(".tail")).unwrap_or(id)
}

/// The names of the added models: the candidate's own with `.fam`. Tiers 2 and 3 come from two assemblies that number their
/// transcripts separately, so two candidates can share a name (HG002: 1 of 4,158): the second is `.fam2`.
fn new_ids<'a>(ids: impl Iterator<Item = &'a str>) -> Vec<String> {
    let mut n: FxHashMap<&str, usize> = FxHashMap::default();
    ids.map(|id| {
        let (id, k) = (base_id(id), n.entry(base_id(id)).or_default());
        *k += 1;
        if *k == 1 { format!("{id}.fam") } else { format!("{id}.fam{k}") }
    })
    .collect()
}

/// The models, each with what is known of its relative (attributes), as GTF. `primed "1"` = unspliced, and the 3' end looks internally primed: a label, nothing is dropped (row 2652).
fn gtf_text(models: &[(&Tx, String)], contigs: &[&str], fa: &IndexedFasta) -> Result<String> {
    let mut text = String::new();
    for ((t, relative), id) in models.iter().zip(new_ids(models.iter().map(|m| m.0.id.as_str()))) {
        let (name, st) = (contigs[t.contig], t.strand as char);
        let (start, end) = (t.exons[0].0 + 1, t.exons[t.exons.len() - 1].1);
        let a = format!("gene_id \"{id}\"; transcript_id \"{id}\";");
        let primed = !t.spliced() && crate::copy_assign::primed_end(fa, name, t.strand == b'-', if t.strand == b'-' { start } else { end })?;
        let label = if primed { " primed \"1\";" } else { "" };
        text += &format!("{name}\trustle\ttranscript\t{start}\t{end}\t.\t{st}\t.\t{a} reads \"{}\"; rescued \"family\"; {relative}{label}\n", t.reads);
        for (k, (s, e)) in t.exons.iter().enumerate() {
            text += &format!("{name}\trustle\texon\t{}\t{e}\t.\t{st}\t.\t{a} exon_number \"{}\";\n", s + 1, k + 1);
        }
    }
    Ok(text)
}

/// Exons of an alignment that starts at `start`: what lies between its introns.
fn aligned_exons(start: i64, introns: &[Iv], end: i64) -> Vec<Iv> {
    let starts = std::iter::once(start).chain(introns.iter().map(|i| i.1));
    starts.zip(introns.iter().map(|i| i.0).chain([end])).collect()
}

/// Whether no read fits the place (contig, first base, end) better than every other place. `best` = per read its highest ms and the places that have it.
fn all_tied(place: (usize, Iv), reads: &[u64], best: &FxHashMap<u64, (i64, Vec<(usize, Iv)>)>) -> bool {
    let here = |x: &(usize, Iv)| x.0 == place.0 && x.1 .0 < place.1 .1 && x.1 .1 > place.1 .0;
    !reads.is_empty() && reads.iter().all(|r| best.get(r).is_some_and(|b| !b.1.iter().all(here)))
}

/// For each model whether all its reads tie: those on its strand with a base in an exon, primary or secondary. False in a BAM without ms tags.
fn tied(bam: &str, contigs: &[(String, u64)], index: &FxHashMap<&str, usize>, models: &[&Tx]) -> Result<Vec<bool>> {
    let key = |r: &noodles_bam::Record| {
        let mut h = rustc_hash::FxHasher::default();
        std::hash::Hash::hash(&r.name().map(|n| -> &[u8] { n.as_ref() }), &mut h);
        std::hash::Hasher::finish(&h)
    };
    let reads_of = |t: &&Tx| -> Result<Vec<u64>> {
        let mut v = Vec::new();
        super::fetch(bam, &contigs[t.contig].0, t.exons[0].0, t.exons[t.exons.len() - 1].1, |r, start| {
            let against = matches!(r.data().get(b"ts").transpose()?, Some(noodles_sam::alignment::record::data::field::Value::Character(b'-')));
            if r.flags().is_supplementary() || (r.flags().is_reverse_complemented() ^ against) != (t.strand == b'-') {
                return Ok(());
            }
            let (introns, end) = rustle::bam::cigar_introns(start, r)?;
            if rustle::shared_bases(&t.exons, &aligned_exons(start, &introns, end)) > 0 {
                v.push(key(r));
            }
            Ok(())
        })?;
        Ok(v)
    };
    let reads: Vec<Vec<u64>> = models.par_iter().map(reads_of).collect::<Result<_>>()?;
    let wanted: FxHashSet<u64> = reads.iter().flatten().copied().collect();
    let scan = |w: &(&str, u64, u64)| -> Result<Vec<(u64, i64, (usize, Iv))>> {
        let mut v = Vec::new();
        each_record(bam, w.0, w.1, w.2, |r, start| {
            if r.flags().bits() & 0x804 == 0 && wanted.contains(&key(r)) {
                if let Some(ms) = super::placed::tag(r, b"ms")? {
                    v.push((key(r), ms, (index[w.0], (start, rustle::bam::cigar_introns(start, r)?.1))));
                }
            }
            Ok(())
        })?;
        Ok(v)
    };
    let mut best: FxHashMap<u64, (i64, Vec<(usize, Iv)>)> = FxHashMap::default();
    for (read, ms, at) in windows(bam, contigs, 5_000_000).par_iter().map(scan).collect::<Result<Vec<_>>>()?.into_iter().flatten() {
        let b = best.entry(read).or_insert((ms, Vec::new()));
        if ms > b.0 {
            *b = (ms, Vec::new());
        }
        if ms == b.0 {
            b.1.push(at);
        }
    }
    Ok(models.iter().zip(&reads).map(|(t, r)| all_tied((t.contig, (t.exons[0].0, t.exons[t.exons.len() - 1].1)), r, &best)).collect())
}

pub fn family_members(fin: &str, ranked: &str, bam: &str, genome: &str, out: &str, threads: usize, dna: bool, keep_fragments: bool, min_exons: usize) -> Result<()> {
    let fa = IndexedFasta::open(genome).with_context(|| format!("open {genome} and its .fai"))?;
    let with_reads: FxHashSet<String> = rustle::bam::contig_record_counts(bam)?.into_iter().filter(|c| c.1 != Some(0)).map(|c| c.0).collect();
    let mut contigs = super::contigs_of(bam)?;
    // a contig the genome lacks (spike-ins) has no sequence to compare; it used to stop the step for every other one
    contigs.retain(|c| with_reads.contains(&c.0) && fa.contig_length(&c.0).is_some());
    contigs.sort(); // the order of the sequences given to mmseqs and minimap2
    let index: FxHashMap<&str, usize> = contigs.iter().enumerate().map(|(i, c)| (c.0.as_str(), i)).collect();
    let pieces = windows(bam, &contigs, 5_000_000);
    let ((fin, chains), parts) = rayon::join(
        || rayon::join(|| load(fin, &index, false), || load(ranked, &index, true)),
        || pieces.par_iter().map(|w| scan(bam, &fa, *w)).collect::<Result<Vec<_>>>(),
    );
    let mut reads: Vec<Reads> = contigs.iter().map(|_| Reads::default()).collect();
    for (w, p) in pieces.iter().zip(parts?) {
        let r = &mut reads[index[w.0]];
        r.against += p.against;
        r.along += p.along;
        for (k, v) in p.odd {
            r.odd.entry(k).or_default().extend(v);
        }
        r.unspliced.iter_mut().zip(p.unspliced).for_each(|(a, b)| a.extend(b));
    }
    let of_contig = |(c, ((fin, mut cand), reads)): (usize, ((Vec<Tx>, Vec<Tx>), Reads))| {
        cand.extend(from_reads(reads, &fa, c, &contigs[c].0, min_exons)?);
        cand.retain(|t| t.exons.len() >= min_exons);
        prepare(&contigs[c].0, &fa, &fin, cand)
    };
    let done: Vec<_> = fin?.into_par_iter().zip(chains?).zip(reads).enumerate().map(of_contig).collect::<Result<_>>()?;
    let (mut total, mut places, mut near, mut genes) = (0, 0, Vec::new(), Vec::new());
    for (t, p, n, g) in done {
        total += t;
        places += p;
        near.extend(n);
        genes.extend(g);
    }
    let tmp = format!("{out}.d{}", std::process::id());
    std::fs::create_dir(&tmp).with_context(|| format!("create {tmp}"))?;
    let rel = Family { cand: &near, genes: &genes, tmp: &tmp, threads: &threads.to_string(), dna }.relatives();
    let _ = std::fs::remove_dir_all(&tmp);
    let (rel, similar): (Vec<Option<Relative>>, Vec<Similar>) = rel?.into_iter().map(|x| x.map_or((None, Similar::default()), |(r, s)| (Some(r), s))).unzip();
    let tx: Vec<&Tx> = near.iter().map(|m| &m.tx).collect();
    let mut kept = choose(&tx, &rel);
    let chosen = kept.len();
    kept.retain(|&i| keep_fragments || !near[i].fragment); // after the choice: the next best model of the place does not take over
    let ties = tied(bam, &contigs, &index, &kept.iter().map(|&i| tx[i]).collect::<Vec<_>>())?;
    let about = |(&i, &tie): (&usize, &bool)| {
        let label = if tie { " all_reads_tied \"1\";" } else { "" };
        (tx[i], format!("family_like \"{}\";{}{label}", rel[i].as_ref().unwrap().2, similar[i].text()))
    };
    let models: Vec<(&Tx, String)> = kept.iter().zip(&ties).map(about).collect();
    let names: Vec<&str> = contigs.iter().map(|c| c.0.as_str()).collect();
    let text = gtf_text(&models, &names, &fa)?;
    rustle::put_file(out, &text)?;
    let mono = kept.iter().filter(|&&i| !tx[i].spliced()).count();
    if !keep_fragments {
        println!("{} left out: they keep an intron of an assembled transcript or are a part of one", chosen - kept.len());
    }
    let close: Vec<f64> = kept.iter().filter_map(|&i| similar[i].dna.filter(|x| x.1 >= HALF).map(|x| x.0)).collect();
    let within = |a: f64, b: f64| close.iter().filter(|x| (a..b).contains(*x)).count();
    println!("DNA identity to the relative, at least half aligned: {} at 0.99 or more, {} at 0.95-0.99, {} at 0.90-0.95, {} below 0.90; {} without such an alignment",
        within(0.99, 2.0), within(0.95, 0.99), within(0.9, 0.95), within(0.0, 0.9), kept.len() - close.len());
    println!("{} of them have only reads that fit another place equally well or better (all_reads_tied)", ties.iter().filter(|&&t| t).count());
    println!("{} candidate members {} ({} spliced, {mono} unspliced) of {total} candidates; {places} at places without a model, {} compared, {} like another transcribed locus", kept.len(), if dna { "proposed" } else { "added" }, kept.len() - mono, near.len(), rel.iter().flatten().count());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tx(contig: usize, strand: u8, exons: &[Iv], reads: i64, id: &str) -> Tx {
        Tx { contig, strand, exons: exons.to_vec(), reads, score: 0.0, id: id.into(), gene: None }
    }

    #[test]
    fn clusters_and_tails_take_the_median_ends_of_their_reads() {
        let v = [(100, 900), (100, 900), (100, 900), (130, 880), (100, 700), (100, 700)];
        assert_eq!(clusters(&v), [(100, 900, 4)]);
        assert_eq!(tails(&[(0, 900), (10, 905), (400, 900), (700, 890)], false), [(400, 900, 3)]);
        assert_eq!(tails(&[(100, 900), (90, 500), (100, 700)], true), [(100, 500, 3)]);
        let v: Vec<Iv> = [0, 10, 20, 300, 310, 320, 330].map(|k| (k, 900)).to_vec();
        assert_eq!(tails(&v, false), [(20, 900, 3), (300, 900, 4)]);
        assert!(clusters(&[]).is_empty() && tails(&v[..2], false).is_empty());
    }

    /// `primed "1"`: unspliced, A-rich genome after the 3' end, no signal before it; nothing else of the text depends on it.
    #[test]
    fn primed_unspliced_models_carry_a_label() {
        let d = std::env::temp_dir().join(format!("family_members_primed_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut g = vec![b'C'; 2000];
        g[1000..1020].fill(b'A'); // after a model that ends at 1000 on +
        g[480..500].fill(b'T'); // the same for one that starts at 501 on -
        g[1500..1520].fill(b'A');
        g[1474..1480].copy_from_slice(b"AATAAA"); // a signal 21 to 26 bases before 1500
        let fa = d.join("g.fa");
        std::fs::write(&fa, format!(">c\n{}\n", String::from_utf8(g).unwrap())).unwrap();
        std::fs::write(d.join("g.fa.fai"), "c\t2000\t3\t2000\t2001\n").unwrap();
        let fa = IndexedFasta::open(fa.to_str().unwrap()).unwrap();
        let v = [tx(0, b'+', &[(600, 1000)], 5, "plus"), tx(0, b'-', &[(500, 900)], 5, "minus"), tx(0, b'+', &[(1100, 1500)], 5, "signal"), tx(0, b'+', &[(100, 200), (600, 1000)], 5, "spliced"), tx(0, b'-', &[(600, 1000)], 5, "other")];
        let text = gtf_text(&v.iter().map(|t| (t, "family_like \"R\";".to_string())).collect::<Vec<_>>(), &["c"], &fa).unwrap();
        let marked: Vec<&str> = text.lines().filter(|l| l.ends_with(" family_like \"R\"; primed \"1\";")).map(|l| gtf_attr(l, "transcript_id").unwrap()).collect();
        assert_eq!(marked, ["plus.fam", "minus.fam"]);
        assert_eq!((text.matches("primed").count(), text.matches("\ttranscript\t").count(), text.lines().count()), (2, 5, 11));
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn a_model_says_how_similar_its_relative_is() {
        let s = |dna, protein| Similar { dna, protein }.text();
        assert_eq!(s(Some((0.98765, 0.5)), Some(0.9)), " family_dna_identity \"0.9877\"; family_dna_aligned \"0.50\"; family_protein_identity \"0.900\";");
        assert_eq!((s(None, Some(0.41)), s(None, None)), (" family_protein_identity \"0.410\";".to_string(), String::new()));
    }

    #[test]
    fn a_name_of_two_candidates_is_given_once() {
        assert_eq!(new_ids(["T1.oneread", "T2", "T1.tail", "T1.tail.f1"].into_iter()), ["T1.fam", "T2.fam", "T1.fam2", "T1.fam3"]);
    }

    #[test]
    fn reads_against_their_strand_in_more_than_one_of_ten() {
        assert!(oriented(5, 95) && !oriented(50, 50) && oriented(9, 9));
    }

    #[test]
    fn a_reversed_read_takes_the_strand_of_its_splice_sites() {
        assert!(!minus_strand(true, 3) && minus_strand(false, -1) && minus_strand(true, -2)); // reversed twice, then a read on its own strand
        assert!(minus_strand(true, 0) && !minus_strand(false, 0)); // no signal, or as many on both strands
    }

    #[test]
    fn part_maps_the_sense_sequence_to_the_genome() {
        let e = [(0, 10), (20, 40)];
        assert_eq!(part(&tx(0, b'+', &e, 1, ""), 5, 15), [(5, 10), (20, 25)]);
        assert_eq!(part(&tx(0, b'-', &e, 1, ""), 5, 25), [(5, 10), (20, 35)]);
        assert!(part(&tx(0, b'+', &e, 1, ""), 0, 0).is_empty());
    }

    #[test]
    fn three_reads_without_a_common_end_that_contain_one_frame() {
        let g = ["C".repeat(100), "ATG".into(), "GCT".repeat(99), "TAA".into(), "C".repeat(197)].concat();
        let s = |a: i64, z: i64| Ok(g.as_bytes()[a as usize..z as usize].to_vec());
        assert_eq!(anchored(&[(0, 420), (30, 500), (90, 600)], false, s).unwrap(), [(30, 500, 2)]);
        assert!(anchored(&[(0, 420), (30, 500), (300, 600)], false, s).unwrap().is_empty());
        let r = rustle::seq_utils::revcomp_keep_case(g.as_bytes()); // the same on the minus strand
        let s = |a: i64, z: i64| Ok(rustle::seq_utils::revcomp_keep_case(&r[a as usize..z as usize]));
        assert_eq!(anchored(&[(180, 600), (100, 570), (0, 510)], true, s).unwrap(), [(100, 570, 2)]);
    }

    #[test]
    fn an_intron_at_the_same_point_of_the_alignment() {
        let (q, x) = (tx(0, b'+', &[(0, 50), (90, 150)], 1, ""), tx(1, b'-', &[(0, 58), (100, 152)], 1, ""));
        assert_eq!((junctions(&q), junctions(&x)), (vec![50], vec![52]));
        assert!(shares_intron(&q, &x, 0, 0, "110M") && !shares_intron(&q, &x, 0, 0, "20M9D90M"));
        assert!(!shares_intron(&q, &tx(1, b'+', &[(0, 100)], 1, ""), 0, 0, "100M"));
    }

    #[test]
    fn cover_and_choice() {
        assert_eq!(rustle::shared_bases(&[(0, 10), (20, 30)], &[(5, 25)]), 10);
        let t = |s, e, n, i, st| tx(0, st, &[(s, e)], n, i);
        let (a, b, d) = (t(0, 100, 1, "a", b'+'), t(50, 200, 9, "b", b'+'), t(300, 400, 1, "d", b'+'));
        let c = Cover::of([&a]);
        let shared = |x: Tx| c.shared(&x, &x.exons);
        assert_eq!((shared(t(50, 150, 1, "b", b'+')), shared(t(50, 150, 1, "b", b'-'))), (50, 0));
        let whole = |n| Some((true, n, "x".to_string()));
        assert_eq!(choose(&[&a, &b, &d], &[whole(100), whole(80), whole(60)]), [1, 2]); // b has the reads, a overlaps it
        assert_eq!(choose(&[&a, &b, &d], &[whole(100), None, Some((false, 900, "x".into()))]), [0, 2]);
        assert!(c.models(&t(0, 80, 1, "b", b'+')) && !c.models(&t(0, 80, 1, "b", b'-')));
        assert!(!c.models(&t(0, 40, 1, "b", b'+'))); // a pile over a short gene
        let gene = tx(0, b'+', &[(0, 100), (200, 300)], 5, "g");
        let c = Cover::of([&gene]);
        assert!(c.models(&t(210, 250, 3, "m", b'+')) && c.models(&tx(0, b'+', &[(0, 100), (400, 900)], 1, "x")));
        assert_eq!(c.isoforms(&tx(0, b'+', &[(90, 100), (200, 900)], 1, "x")).len(), 1);
        assert!(c.isoforms(&tx(0, b'+', &[(90, 101), (200, 900)], 1, "x")).is_empty());
    }

    /// Rows 2657 and 2659.
    #[test]
    fn a_model_that_keeps_an_intron_or_is_a_part_of_an_assembled_transcript() {
        let gene = tx(0, b'+', &[(0, 100), (200, 300), (400, 500), (600, 700)], 5, "g");
        let c = Cover::of([&gene]);
        let hit = |strand, exons: &[Iv]| c.fragment(&tx(0, strand, exons, 3, "x"));
        assert!(hit(b'+', &[(99, 201)]) && !hit(b'+', &[(100, 201)]) && !hit(b'+', &[(99, 200)])); // a base on each side
        assert!(hit(b'+', &[(250, 520), (900, 950)]) && !hit(b'-', &[(250, 520), (900, 950)]));
        assert!(hit(b'+', &[(210, 300), (400, 590)]) && hit(b'+', &gene.exons)); // one intron of three, all of them
        assert!(!hit(b'+', &[(210, 300), (600, 700)]) && !hit(b'+', &[(210, 300), (400, 500), (650, 700)])); // skips an exon, another last intron
        assert!(!hit(b'+', &[(0, 90)]) && !hit(b'+', &[(320, 380)])); // unspliced, no intron held
    }

    #[test]
    fn longest_frame() {
        assert_eq!(frame(b"ccATGGCTTAAATGa"), (b"MA".to_vec(), 1.0, 2));
        assert_eq!(frame(b"ccatggctTAA").1, 0.0);
        assert_eq!(frame(b"ATGNCCATG"), (b"MXM".to_vec(), 1.0, 0)); // open at the end, an unknown codon does not stop it
        assert_eq!((frame(b""), frame(b"CC").0.len()), ((Vec::new(), 0.0, 0), 0));
    }

    #[test]
    fn a_place_is_tied_when_every_read_fits_another_one_as_well() {
        let (here, there) = ((0, (100, 200)), (0, (900, 1000)));
        let best: FxHashMap<u64, (i64, Vec<(usize, Iv)>)> = [(1, (50, vec![here, there])), (2, (60, vec![(0, (150, 260))])), (3, (70, vec![there])), (4, (50, vec![here, (1, (100, 200))]))].into_iter().collect();
        let tied = |r: &[u64]| all_tied(here, r, &best);
        assert!(tied(&[1]) && tied(&[1, 3, 4])); // equal at another place, better there, equal on another contig
        assert!(!tied(&[1, 2]) && !tied(&[])); // one read fits best here only; no read
        assert!(!tied(&[1, 9])); // a read without ms
        assert_eq!(aligned_exons(10, &[(20, 30), (40, 60)], 70), [(10, 20), (30, 40), (60, 70)]);
    }

    #[test]
    fn ids_lose_the_mark_of_their_tier() {
        let ids = ["a.oneread", "a.tail.f1", "a.oneread.f1", "a.f1", "a.tail.oneread", "a.1"].map(base_id);
        assert_eq!(ids, ["a", "a", "a", "a.f1", "a.tail", "a.1"]);
    }
}

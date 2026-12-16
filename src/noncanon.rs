//! `bam_tables noncanon-admit BASE.gtf MAJORITY.gtf BAM FASTA OUT.gtf [THREADS]` (register 2449, opt-in, human-only claim).
//! The default output keeps strict junctions (every intron GT-AG / GC-AG / AT-AC). This step adds the transcripts of a second
//! assembly in `--assembly-junctions majority` mode whose intron chain the default output lacks and whose every NON-CANONICAL
//! intron passes:
//!   Q  no slide to a canonical site inside the direct repeat at its ends; a strand vote (primaries that also hold a canonical
//!      intron, by strand) for >= half of its primaries; >= 0.9 of its primaries clean (>= 20 aligned bases each side, no indel
//!      within 10 bp of the junction)
//!   C  minor-spliceosome (U12) signature: intron bases 3-8 ATCCTY (<= 1 mismatch) and TTCCTTRAY (<= 1 mismatch) starting
//!      within the last 40 bases of the intron
//! and the chain's longest ORF (ATG..stop, >= 100 codons) spans every such junction (F).
//! Same definitions as the readable reference r2446_noncanonical_rules/work/{junctions2,arms}.py (`--arms=C+F`). The base
//! lines are written unchanged; an added transcript keeps its lines with `nc.` before its transcript_id / gene_id and the
//! attribute `noncanonical "u12_orf"`. Rows 2447 / 2449: holds on human samples only (mouse and gorilla fail precision).
//! OUT.introns.bed lists the admitted non-canonical introns: as a junction track (register 2452) it holds in every species
//! tested (0.52-1.00 annotated, mouse / human / gorilla).

use anyhow::{Context, Result};
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::Write;

type Iv = (i64, i64); // intron, 0-based half-open

const CAN: [&[u8]; 3] = [b"GT-AG", b"GC-AG", b"AT-AC"];

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => *x }).collect()
}

struct Tx {
    contig: String,
    strand: String,
    ex: Vec<Iv>,
    lines: Vec<String>,
}

fn load(gtf: &str) -> Result<indexmap::IndexMap<String, Tx>> {
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut m: indexmap::IndexMap<String, Tx> = Default::default();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(t) = rustle::quoted(f[8], "transcript_id \"") else { continue };
        let tx = m.entry(t.to_string()).or_insert_with(|| Tx { contig: f[0].to_string(), strand: f[6].to_string(), ex: Vec::new(), lines: Vec::new() });
        if f[2] == "exon" {
            tx.ex.push((rustle::int(f[3])? - 1, rustle::int(f[4])?));
        }
        tx.lines.push(l.to_string());
    }
    m.values_mut().for_each(|t| t.ex.sort_unstable());
    Ok(m)
}

fn chain(ex: &[Iv]) -> Vec<Iv> {
    ex.windows(2).map(|w| (w[0].1, w[1].0)).collect()
}

struct Genome<'a> {
    fa: &'a rustle::genome::IndexedFasta,
    contig: &'a str,
}

impl Genome<'_> {
    fn get(&self, s: i64, e: i64) -> Vec<u8> {
        if e <= s.max(0) {
            return Vec::new();
        }
        self.fa.fetch(self.contig, s.max(0), e).unwrap_or_default().to_ascii_uppercase()
    }
    fn motif(&self, s: i64, e: i64, minus: bool) -> Vec<u8> {
        let mut m = self.get(s, s + 2);
        m.push(b'-');
        m.extend(self.get(e - 2, e));
        if minus { rc(&m) } else { m }
    }
    /// The strand on which the intron is canonical ('+' first), as junctions.py's canon().
    fn canon(&self, s: i64, e: i64) -> Option<char> {
        if CAN.contains(&self.motif(s, e, false).as_slice()) {
            Some('+')
        } else if CAN.contains(&self.motif(s, e, true).as_slice()) {
            Some('-')
        } else {
            None
        }
    }
    /// Bases the intron can slide left and right with the same spliced sequence (30 at most each way).
    fn repeat(&self, s: i64, e: i64) -> (i64, i64) {
        const L: i64 = 30;
        let (ud, ua) = (self.get(s - L, s), self.get(e - L, e));
        let (dd, da) = (self.get(s, s + L), self.get(e, e + L));
        let n = ud.len().min(ua.len());
        let back = (0..n).find(|&i| ud[ud.len() - 1 - i] != ua[ua.len() - 1 - i]).unwrap_or(L as usize) as i64;
        let n = dd.len().min(da.len());
        let fwd = (0..n).find(|&i| dd[i] != da[i]).unwrap_or(L as usize) as i64;
        (back, fwd)
    }
}

fn fits(s: &[u8], pat: &[u8], mm: usize) -> bool {
    s.len() == pat.len()
        && s.iter().zip(pat).filter(|(b, p)| !(*b == *p || (**p == b'Y' && matches!(b, b'C' | b'T')) || (**p == b'R' && matches!(b, b'A' | b'G')))).count() <= mm
}

/// U12 donor (bases 3-8 ATCCTY) and branch point (TTCCTTRAY) in the last 40 bases, on the transcript strand.
fn u12(intron: &[u8]) -> bool {
    let n = intron.len();
    if n < 9 || !fits(&intron[2.min(n)..8.min(n)], b"ATCCTY", 1) {
        return false;
    }
    // as arms.py: range(max(0, n - 49), n - 9)
    (n.saturating_sub(49)..n - 9).any(|i| fits(&intron[i..i + 9], b"TTCCTTRAY", 1))
}

/// Longest ORF (frames 0-2, first longest wins) >= 300 bases spanning every junction position of `jp`.
fn orf_spans(seq: &[u8], jp: &[i64]) -> bool {
    let mut best = (0i64, 0i64, 0i64);
    for f in 0..3usize {
        let mut start: Option<usize> = None;
        let mut i = f;
        while i + 3 <= seq.len() {
            let cod = &seq[i..i + 3];
            match start {
                None if cod == b"ATG" => start = Some(i),
                Some(st) if matches!(cod, b"TAA" | b"TAG" | b"TGA") => {
                    if (i - st) as i64 > best.0 {
                        best = ((i - st) as i64, st as i64, i as i64);
                    }
                    start = None;
                }
                _ => {}
            }
            i += 3;
        }
    }
    best.0 >= 300 && jp.iter().all(|&p| best.1 < p && p < best.2)
}

#[derive(Default, Clone)]
struct Stat {
    reads: u32,
    clean: u32,
    plus: u32,
    minus: u32,
}

/// One BAM pass (primaries only): per intron, primaries / clean / strand votes. `want` = the introns to tally (their contigs
/// only); None = every non-canonical intron of >= 4 bases on every contig (`noncanon-regions`).
fn scan(bam: &str, fa: &rustle::genome::IndexedFasta, threads: usize, want: Option<&HashMap<&str, HashSet<Iv>>>) -> Result<HashMap<(String, Iv), Stat>> {
    let contigs: Vec<(String, u64)> = crate::contigs_of(bam)?.into_iter().filter(|(c, _)| want.map_or(true, |w| w.contains_key(c.as_str()))).collect();
    let jobs = crate::windows(&contigs, 5_000_000);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let parts: Vec<HashMap<Iv, Stat>> = pool.install(|| {
        jobs.par_iter()
            .map(|&(c, lo, hi)| -> Result<HashMap<Iv, Stat>> {
                let (w, g) = (want.map(|w| &w[c]), Genome { fa, contig: c });
                let mut got: HashMap<Iv, Stat> = HashMap::new();
                let mut cache: HashMap<Iv, Option<char>> = HashMap::new();
                crate::each_record(bam, c, lo, hi, |rec, start| {
                    if u16::from(rec.flags()) & 0x904 != 0 {
                        return Ok(());
                    }
                    // ops as (kind, len, ref pos at the op's start); introns as (s, e, op index)
                    let (mut p, mut ops, mut ints) = (start, Vec::new(), Vec::new());
                    for op in rec.cigar().iter() {
                        let op = op?;
                        let n = op.len() as i64;
                        if op.kind() == Kind::Skip {
                            ints.push((p, p + n, ops.len()));
                        }
                        ops.push((op.kind(), n, p));
                        if matches!(op.kind(), Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
                            p += n;
                        }
                    }
                    if ints.is_empty() || w.is_some_and(|w| !ints.iter().any(|&(s, e, _)| w.contains(&(s, e)))) {
                        return Ok(());
                    }
                    let (mut vp, mut vm) = (false, false);
                    for &(s, e, _) in &ints {
                        match *cache.entry((s, e)).or_insert_with(|| g.canon(s, e)) {
                            Some('+') => vp = true,
                            Some(_) => vm = true,
                            None => {}
                        }
                    }
                    for &(s, e, k) in &ints {
                        let keep = match w {
                            Some(w) => w.contains(&(s, e)),
                            None => e - s >= 4 && cache[&(s, e)].is_none(),
                        };
                        if !keep {
                            continue;
                        }
                        let (mut left, mut right, mut indel) = (0i64, 0i64, false);
                        for &(kind, n, q) in ops[..k].iter().rev() {
                            if matches!(kind, Kind::Skip | Kind::SoftClip | Kind::HardClip) {
                                break;
                            }
                            if matches!(kind, Kind::Insertion | Kind::Deletion) && s - q <= 10 + if kind == Kind::Deletion { n } else { 0 } {
                                indel = true;
                            }
                            if matches!(kind, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch) {
                                left += n;
                            }
                        }
                        for &(kind, n, q) in &ops[k + 1..] {
                            if matches!(kind, Kind::Skip | Kind::SoftClip | Kind::HardClip) {
                                break;
                            }
                            if matches!(kind, Kind::Insertion | Kind::Deletion) && q - e <= 10 {
                                indel = true;
                            }
                            if matches!(kind, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch) {
                                right += n;
                            }
                        }
                        let st = got.entry((s, e)).or_default();
                        st.reads += 1;
                        st.clean += (left >= 20 && right >= 20 && !indel) as u32;
                        st.plus += vp as u32;
                        st.minus += vm as u32;
                    }
                    Ok(())
                })?;
                Ok(got)
            })
            .collect::<Result<_>>()
    })?;
    let mut stat: HashMap<(String, Iv), Stat> = HashMap::new();
    for ((c, _, _), part) in jobs.iter().zip(parts) {
        for (k, v) in part {
            let e = stat.entry((c.to_string(), k)).or_default();
            e.reads += v.reads;
            e.clean += v.clean;
            e.plus += v.plus;
            e.minus += v.minus;
        }
    }
    Ok(stat)
}

/// Q + C for one non-canonical intron (strand = the vote: minus when minus > plus).
fn q_u12(g: &Genome, (s, e): Iv, st: &Stat) -> bool {
    let minus = st.minus > st.plus;
    let (back, fwd) = g.repeat(s, e);
    let slide = (-back..=fwd).any(|d| d != 0 && g.canon(s + d, e + d).is_some());
    let q = !slide && 2 * st.plus.max(st.minus) >= st.reads && st.clean as f64 >= 0.9 * st.reads as f64;
    q && u12(&if minus { rc(&g.get(s, e)) } else { g.get(s, e) })
}

/// `bam_tables noncanon-regions BAM FASTA OUT [THREADS] [PAD]`: the loci where `noncanon-admit` can add anything. Every
/// non-canonical intron in the primaries that passes Q + C (the read and U12 parts of the rule; the ORF needs a transcript),
/// padded by PAD bases (default 200 kb) each side and merged, one `NAME:START-END` (0-based, half-open) per line, for
/// `copy_assign --regions`. An empty file = nothing can be admitted (the driver then skips the second assembly).
pub fn noncanon_regions(bam: &str, fasta: &str, out: &str, threads: usize, pad: i64) -> Result<()> {
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let lens: HashMap<String, i64> = crate::contigs_of(bam)?.into_iter().map(|(c, l)| (c, l as i64)).collect();
    let stat = scan(bam, &fa, threads, None)?;
    let mut iv: Vec<(String, i64, i64)> = Vec::new();
    for ((c, (s, e)), st) in &stat {
        if q_u12(&Genome { fa: &fa, contig: c }, (*s, *e), st) {
            iv.push((c.clone(), (s - pad).max(0), (e + pad).min(lens[c])));
        }
    }
    let n = iv.len();
    let merged = merge(iv);
    let mut o = std::io::BufWriter::new(std::fs::File::create(format!("{out}.tmp")).with_context(|| format!("write {out}.tmp"))?);
    for (c, s, e) in &merged {
        writeln!(o, "{c}:{s}-{e}")?;
    }
    o.flush()?;
    drop(o);
    std::fs::rename(format!("{out}.tmp"), out).with_context(|| format!("rename {out}.tmp"))?;
    let bases: i64 = merged.iter().map(|(_, s, e)| e - s).sum();
    eprintln!("[noncanon-regions] {} non-canonical introns judged, {} pass reads + U12 -> {} regions, {} bases ({:.2} % of the genome) -> {}", stat.len(), n, merged.len(), bases, 100.0 * bases as f64 / lens.values().sum::<i64>().max(1) as f64, out);
    Ok(())
}

/// Sorted, overlapping or touching intervals on one contig joined (copy_assign refuses overlapping regions).
fn merge(mut iv: Vec<(String, i64, i64)>) -> Vec<(String, i64, i64)> {
    iv.sort();
    let mut out: Vec<(String, i64, i64)> = Vec::new();
    for (c, s, e) in iv {
        match out.last_mut() {
            Some(l) if l.0 == c && s <= l.2 => l.2 = l.2.max(e),
            _ => out.push((c, s, e)),
        }
    }
    out
}

fn tpm_of(t: &Tx) -> Option<f64> {
    let l = t.lines.iter().find(|l| l.split('\t').nth(2) == Some("transcript"))?;
    rustle::quoted(l.split('\t').nth(8)?, "TPM \"")?.parse().ok()
}

/// Median TPM ratio base / second over the transcripts with the same contig and exons in both (1 when none).
fn tpm_scale(b: &indexmap::IndexMap<String, Tx>, m: &indexmap::IndexMap<String, Tx>) -> f64 {
    let base: HashMap<(&str, &[Iv]), f64> = b.values().filter_map(|t| Some(((t.contig.as_str(), t.ex.as_slice()), tpm_of(t)?))).collect();
    let mut r: Vec<f64> = m.values().filter_map(|t| Some((base.get(&(t.contig.as_str(), t.ex.as_slice()))?, tpm_of(t)?))).filter(|(_, y)| *y > 0.0).map(|(x, y)| x / y).collect();
    if r.is_empty() {
        return 1.0;
    }
    r.sort_by(|x, y| x.total_cmp(y));
    r[r.len() / 2]
}

/// The line with its TPM value times k (6 decimals, as the assembler writes it); unchanged when it has none.
fn scale_tpm(l: &str, k: f64) -> String {
    let Some(i) = l.find("TPM \"") else { return l.to_string() };
    let a = i + 5;
    let Some(j) = l[a..].find('"') else { return l.to_string() };
    match l[a..a + j].parse::<f64>() {
        Ok(v) => format!("{}{:.6}{}", &l[..a], v * k, &l[a + j..]),
        Err(_) => l.to_string(),
    }
}

pub fn noncanon_admit(base: &str, majority: &str, bam: &str, fasta: &str, out: &str, threads: usize) -> Result<()> {
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let (b, m) = (load(base)?, load(majority)?);
    let have: HashSet<(&str, Vec<Iv>)> = b.values().filter(|t| t.ex.len() > 1).map(|t| (t.contig.as_str(), chain(&t.ex))).collect();
    // candidates: majority transcripts with a chain the base lacks and >= 1 non-canonical intron
    let mut cand: Vec<(&String, &Tx, Vec<Iv>)> = Vec::new();
    let mut want: HashMap<&str, HashSet<Iv>> = HashMap::new();
    for (id, t) in &m {
        if t.ex.len() < 2 || have.contains(&(t.contig.as_str(), chain(&t.ex))) {
            continue;
        }
        let g = Genome { fa: &fa, contig: &t.contig };
        let nc: Vec<Iv> = chain(&t.ex).into_iter().filter(|&(s, e)| g.canon(s, e).is_none()).collect();
        if !nc.is_empty() {
            want.entry(t.contig.as_str()).or_default().extend(nc.iter().copied());
            cand.push((id, t, nc));
        }
    }
    let stat = scan(bam, &fa, threads, Some(&want))?;
    // the rule per intron (introns with no primary or shorter than 4 bases are not judged, as the reference)
    let mut o = std::io::BufWriter::new(std::fs::File::create(format!("{out}.tmp")).with_context(|| format!("write {out}.tmp"))?);
    for t in b.values() {
        for l in &t.lines {
            writeln!(o, "{l}")?;
        }
    }
    let (mut judged, mut added) = (0usize, 0usize);
    // TPM of an added transcript on the default output's scale: the second run normalises over its own reads (a sub-BAM of the
    // candidate loci, register 2455), so its TPM times the median base / second ratio over transcripts both runs hold (exact exons)
    let k = tpm_scale(&b, &m);
    // the admitted non-canonical introns, for the junction track (register 2452): (contig, start, end) -> (strand, primaries)
    let mut track: std::collections::BTreeMap<(String, i64, i64), (String, u32)> = Default::default();
    for (_, t, nc) in &cand {
        let g = Genome { fa: &fa, contig: &t.contig };
        let present: Vec<(Iv, &Stat)> = nc.iter().filter_map(|&iv| stat.get(&(t.contig.clone(), iv)).filter(|s| s.reads > 0 && iv.1 - iv.0 >= 4).map(|s| (iv, s))).collect();
        if present.is_empty() {
            continue;
        }
        judged += 1;
        let ok = present.iter().all(|&(iv, st)| q_u12(&g, iv, st));
        if !ok {
            continue;
        }
        // F on the transcript's own strand, at every judged junction
        let mut seq = Vec::new();
        let mut pos = Vec::new();
        for (i, &(a, z)) in t.ex.iter().enumerate() {
            seq.extend(g.get(a, z));
            if i + 1 < t.ex.len() && present.iter().any(|((s, e), _)| *s == z && *e == t.ex[i + 1].0) {
                pos.push(seq.len() as i64);
            }
        }
        if t.strand == "-" {
            let n = seq.len() as i64;
            seq = rc(&seq);
            pos.iter_mut().for_each(|p| *p = n - *p);
        }
        if !orf_spans(&seq, &pos) {
            continue;
        }
        added += 1;
        for &((s, e), st) in &present {
            track.entry((t.contig.clone(), s, e)).or_insert_with(|| (if st.minus > st.plus { "-" } else { "+" }.to_string(), st.reads));
        }
        for l in &t.lines {
            let l = l.replacen("transcript_id \"", "transcript_id \"nc.", 1).replacen("gene_id \"", "gene_id \"nc.", 1);
            let l = if l.split('\t').nth(2) == Some("transcript") { format!("{} noncanonical \"u12_orf\";", scale_tpm(l.trim_end(), k)) } else { l };
            writeln!(o, "{l}")?;
        }
    }
    o.flush()?;
    drop(o);
    std::fs::rename(format!("{out}.tmp"), out).with_context(|| format!("rename {out}.tmp"))?;
    // OUT.introns.bed: BED6, 0-based introns, name = donor-acceptor motif on the strand, score = primaries carrying it
    let bed = format!("{out}.introns.bed");
    let mut ob = std::io::BufWriter::new(std::fs::File::create(format!("{bed}.tmp")).with_context(|| format!("write {bed}.tmp"))?);
    for ((c, s, e), (st, n)) in &track {
        let m = Genome { fa: &fa, contig: c }.motif(*s, *e, st == "-");
        writeln!(ob, "{c}\t{s}\t{e}\t{}\t{n}\t{st}", String::from_utf8_lossy(&m))?;
    }
    ob.flush()?;
    drop(ob);
    std::fs::rename(format!("{bed}.tmp"), &bed).with_context(|| format!("rename {bed}.tmp"))?;
    eprintln!("[noncanon-admit] {} candidate transcripts with a non-canonical intron, {} judged, {} added (U12 + ORF; TPM x {:.4}), {} non-canonical introns -> {} + {}", cand.len(), judged, added, k, track.len(), out, bed);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn u12_needs_donor_and_branch_point() {
        let mut i = b"ATATCCTT".to_vec();
        i.extend(std::iter::repeat(b'G').take(60));
        i.extend(b"TTCCTTAAC");
        i.extend(b"GGGGGAG");
        assert!(u12(&i), "donor ATCCTT at 3-8 + branch point in the last 40 bases");
        let mut no_bp = i.clone();
        let n = no_bp.len();
        no_bp[n - 16..n - 7].copy_from_slice(b"GGGGGGGGG");
        assert!(!u12(&no_bp), "no branch point");
        let mut no_donor = i.clone();
        no_donor[2..8].copy_from_slice(b"GGGGGG");
        assert!(!u12(&no_donor), "no U12 donor");
    }

    #[test]
    fn orf_must_span_the_junction() {
        let mut s = b"ATG".to_vec();
        s.extend(std::iter::repeat(b"GCT").take(110).flatten());
        s.extend(b"TAA");
        assert!(orf_spans(&s, &[150]));
        assert!(!orf_spans(&s, &[400]), "junction after the stop");
        let short: Vec<u8> = [b"ATG".as_slice(), &[b'G'; 30], b"TAA"].concat();
        assert!(!orf_spans(&short, &[10]), "ORF under 100 codons");
    }

    #[test]
    fn scale_tpm_rewrites_only_the_value() {
        assert_eq!(scale_tpm("a; cov \"3.0\"; TPM \"467.570637\"; x \"1\";", 0.0334), "a; cov \"3.0\"; TPM \"15.616859\"; x \"1\";");
        assert_eq!(scale_tpm("no tpm here", 2.0), "no tpm here");
    }

    #[test]
    fn merge_joins_overlapping_and_touching() {
        let m = merge(vec![("b".into(), 5, 9), ("a".into(), 10, 20), ("a".into(), 0, 10), ("a".into(), 30, 40), ("a".into(), 15, 25)]);
        assert_eq!(m, vec![("a".into(), 0, 25), ("a".into(), 30, 40), ("b".into(), 5, 9)]);
    }

    #[test]
    fn fits_reads_iupac_and_mismatches() {
        assert!(fits(b"TTCCTTAAC", b"TTCCTTRAY", 0));
        assert!(fits(b"TTCCTTGAT", b"TTCCTTRAY", 0));
        assert!(fits(b"TACCTTAAC", b"TTCCTTRAY", 1));
        assert!(!fits(b"TACCTTCAC", b"TTCCTTRAY", 1));
    }
}

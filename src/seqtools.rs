//! Rust versions of the three C helpers of the benchmarks, same command lines, same output bytes:
//!   seqtools kscan K kmers.txt genome.fa > counts.tsv        = bench/psv_sun/kscan.c
//!   seqtools swscore < pairs.tsv > scores.tsv                = bench/psv_sun/swscore.c
//!   seqtools kmerhit qset.u64 out.i32 < reads.fa             = bench/unmapped_rescue/kmerhit.c
//! A link or copy named `kscan`, `swscore` or `kmerhit` runs that command without naming it, so the scripts that take the
//! path of the C program (POPFIX_KSCAN, SWSCORE, ...) can be given this binary under that name.
//! shortcut: kscan.c reads k-mer lines through a 256-byte buffer and so splits longer lines into pieces; here a line is a
//! line (a k-mer is at most 31 bases, so only junk lines differ).

use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::io::{BufRead, BufWriter, Read, Write};

/// The C programs' hash of a k-mer code (one multiply), in place of the standard library's slower keyed hash.
#[derive(Default)]
struct Mix(u64);
impl std::hash::Hasher for Mix {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("only u64 keys are hashed")
    }
    fn write_u64(&mut self, x: u64) {
        let x = (x ^ (x >> 33)).wrapping_mul(0xff51afd7ed558ccd);
        self.0 = x ^ (x >> 33);
    }
}
type Table<V> = HashMap<u64, V, std::hash::BuildHasherDefault<Mix>>;

fn code(c: u8) -> Option<u64> {
    match c {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// A line up to its first carriage return or line feed.
fn chomp(l: &[u8]) -> &[u8] {
    &l[..l.iter().position(|c| *c == b'\r' || *c == b'\n').unwrap_or(l.len())]
}

/// Canonical code of a k-mer (the smaller of the two strands), None with a base that is not ACGT.
fn canonical(s: &[u8]) -> Option<u64> {
    let (mut f, mut r) = (0u64, 0u64);
    for (i, c) in s.iter().enumerate() {
        let c = code(*c)?;
        f = (f << 2) | c;
        r |= (3 - c) << (2 * i);
    }
    Some(f.min(r))
}

/// Feed one base to a rolling k-mer; `len` counts the valid bases so far. Returns the canonical code once k bases are in.
fn roll(k: usize, mask: u64, c: u64, f: &mut u64, r: &mut u64, len: &mut usize) -> Option<u64> {
    *f = ((*f << 2) | c) & mask;
    *r = (*r >> 2) | ((3 - c) << (2 * (k - 1)));
    *len += 1;
    (*len >= k).then(|| (*f).min(*r))
}

/// Occurrences of the listed k-mers in a FASTA, both strands; the count stops at 65535. K-mers run across line ends;
/// a base that is not ACGT and a header break them.
fn kscan(k: usize, kmers: impl BufRead, mut genome: impl Read, out: &mut impl Write) -> Result<()> {
    let (mut names, mut count): (Vec<(Vec<u8>, u64)>, Table<u16>) = (Vec::new(), Table::default());
    for l in kmers.split(b'\n') {
        let l = l?;
        let s = chomp(&l);
        if s.len() == k {
            if let Some(c) = canonical(s) {
                count.insert(c, 0);
                names.push((s.to_vec(), c));
            }
        }
    }
    let mask = (1u64 << (2 * k)) - 1;
    let (mut f, mut r, mut len, mut header) = (0u64, 0u64, 0usize, false);
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let got = genome.read(&mut buf)?;
        if got == 0 {
            break;
        }
        for &ch in &buf[..got] {
            match ch {
                b'>' => (header, len) = (true, 0),
                b'\n' => header = false,
                _ if header || ch == b'\r' => {}
                _ => match code(ch) {
                    None => len = 0,
                    Some(c) => {
                        if let Some(n) = roll(k, mask, c, &mut f, &mut r, &mut len).and_then(|x| count.get_mut(&x)) {
                            *n = n.saturating_add(1);
                        }
                    }
                },
            }
        }
    }
    for (n, c) in &names {
        out.write_all(n)?;
        writeln!(out, "\t{}", count[c])?;
    }
    Ok(())
}

/// Best local alignment score (Smith-Waterman, affine gaps): match +2, mismatch -3, a gap of length L costs 5 + 2L.
/// Slower than the C program (2.7 v 1.6 s on 400 pairs of up to 2,500 bases, measured 2026-12-11; a version with explicit
/// branches was no faster): for a large job compile bench/psv_sun/swscore.c.
fn sw(a: &[u8], b: &[u8]) -> i32 {
    const NONE: i32 = -1_000_000;
    let (mut h, mut e, mut best) = (vec![0i32; b.len() + 1], vec![NONE; b.len() + 1], 0);
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    for x in &a {
        let (mut diag, mut f, mut left) = (0, NONE, 0); // left = this row's score one column back
        for ((hj, ej), y) in h[1..].iter_mut().zip(e[1..].iter_mut()).zip(&b) {
            *ej = (*ej - 2).max(*hj - 7);
            f = (f - 2).max(left - 7);
            let v = (diag + if x == y { 2 } else { -3 }).max(*ej).max(f).max(0);
            diag = *hj;
            *hj = v;
            left = v;
            best = best.max(v);
        }
    }
    best
}

/// id <TAB> seqA <TAB> seqB per line -> id <TAB> score; empty fields are skipped, as strtok does.
fn swscore(input: impl BufRead, out: &mut impl Write) -> Result<()> {
    for l in input.split(b'\n') {
        let l = l?;
        let mut t = chomp(&l).split(|c| *c == b'\t').filter(|x| !x.is_empty());
        if let (Some(id), Some(a), Some(b)) = (t.next(), t.next(), t.next()) {
            out.write_all(id)?;
            writeln!(out, "\t{}", sw(a, b))?;
        }
    }
    Ok(())
}

/// Occurrences of each 21-mer of the query set (canonical codes, 64-bit little endian) in a FASTA; k-mers do not run
/// across line ends. -> (counts in the order of the set, records, valid bases)
fn kmerhit(qset: &[u8], reads: impl BufRead) -> Result<(Vec<i32>, u64, u64)> {
    const K: usize = 21;
    let q: Vec<u64> = qset.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
    let mut at: Table<usize> = Table::default();
    q.iter().enumerate().for_each(|(i, x)| {
        at.entry(*x).or_insert(i); // a repeated code counts at its first place
    });
    let (mut cnt, mut recs, mut bases) = (vec![0i32; q.len()], 0, 0);
    for l in reads.split(b'\n') {
        let l = l?;
        if l.first() == Some(&b'>') {
            recs += 1;
            continue;
        }
        let (mut f, mut r, mut len) = (0u64, 0u64, 0usize);
        for &ch in &l {
            match code(ch) {
                None => (f, r, len) = (0, 0, 0),
                Some(c) => {
                    bases += 1;
                    if let Some(i) = roll(K, (1u64 << (2 * K)) - 1, c, &mut f, &mut r, &mut len).and_then(|x| at.get(&x)) {
                        cnt[*i] = cnt[*i].wrapping_add(1);
                    }
                }
            }
        }
    }
    Ok((cnt, recs, bases))
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let me = std::path::Path::new(&a[0]).file_name().and_then(|x| x.to_str()).unwrap_or("").to_string();
    let cmd = if ["kscan", "swscore", "kmerhit"].contains(&me.as_str()) { me } else if a.len() > 1 { a.remove(1) } else { String::new() };
    let (stdin, stdout) = (std::io::stdin(), std::io::stdout());
    let mut out = BufWriter::new(stdout.lock());
    match cmd.as_str() {
        "kscan" => {
            if a.len() != 4 {
                eprintln!("usage: kscan K kmers.txt genome.fa");
                std::process::exit(2);
            }
            let k: usize = a[1].trim().parse().unwrap_or(0);
            if !(1..=31).contains(&k) {
                eprintln!("K must be 1..31");
                std::process::exit(2);
            }
            let open = |p: &str| std::fs::File::open(p).with_context(|| p.to_string());
            kscan(k, std::io::BufReader::new(open(&a[2])?), open(&a[3])?, &mut out)?;
        }
        "swscore" => swscore(stdin.lock(), &mut out)?,
        "kmerhit" => {
            if a.len() < 3 {
                std::process::exit(2);
            }
            let (cnt, recs, bases) = kmerhit(&std::fs::read(&a[1]).with_context(|| a[1].clone())?, stdin.lock())?;
            std::fs::write(&a[2], cnt.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).with_context(|| a[2].clone())?;
            eprintln!("records={recs} bases={bases}");
        }
        _ => bail!("usage: seqtools kscan K kmers.txt genome.fa | seqtools swscore < pairs.tsv | seqtools kmerhit qset.u64 out.i32 < reads.fa"),
    }
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kscan_counts_both_strands_across_lines() {
        let mut out = Vec::new();
        // ACGTA occurs once forward (across the line end) and once as TACGT on the other strand; N and the header break k-mers
        kscan(5, &b"ACGTA\nacgta\r\nGGGGG\nACGT\nACGNA\n"[..], &b">s ACGTA\nAC\nGTANTACGT\n>t\nGGGG\nG\n"[..], &mut out).unwrap();
        assert_eq!(String::from_utf8(out).unwrap(), "ACGTA\t2\nacgta\t2\nGGGGG\t1\n");
    }

    #[test]
    fn local_scores() {
        assert_eq!(sw(b"ACGTACGT", b"acgtacgt"), 16);
        assert_eq!(sw(b"AAAACCCCGGGG", b"AAAAGGGG"), 8); // joining the two blocks of 4 costs a gap of 4 (13): one block alone is better
        assert_eq!(sw(b"ACGTACGTACGTTTACGTACGTACGT", b"ACGTACGTACGTACGTACGTACGT"), 39); // 24 matches minus a gap of 2 (9)
        let mut out = Vec::new();
        swscore(&b"p1\tACGT\tACGT\r\n\nbad\tACGT\np2\t\tAC\tTT\n"[..], &mut out).unwrap();
        assert_eq!(String::from_utf8(out).unwrap(), "p1\t8\np2\t0\n");
    }

    #[test]
    fn kmerhit_counts_per_line() {
        let k = b"ACGTACGTACGTACGTACGTA";
        let c = canonical(k).unwrap();
        let q: Vec<u8> = [c, 7, c].iter().flat_map(|x| x.to_le_bytes()).collect();
        let reads = [b">r1\n".to_vec(), k.to_vec(), b"C\n".to_vec(), k[..10].to_vec(), b"\n".to_vec(), k[10..].to_vec(), b"\n>r2\n".to_vec()].concat();
        let (cnt, recs, bases) = kmerhit(&q, &reads[..]).unwrap();
        assert_eq!((cnt, recs, bases), (vec![1, 0, 0], 2, 43)); // the split copy is not counted: k-mers stop at a line end
    }
}

//! tools/recurrence_test.py in Rust, same bytes (register 2570): IsoCon's decision on the tied reads of a group of loci,
//! and the parts tools/locus_sequences.py takes from it (`decide`, `by_isoform`, `fold_edited`, `read_rec`,
//! `homopolymer`, `tie_groups`).
//!
//! Not here (the script stays for them; the driver passes none): `--family-paf`, `--partial-reads`, `--cache` (a pickle).
//!
//! The script's p-value bound goes through Python's Decimal at 60 digits (`raghavan`). Here it is worked out in 256-bit
//! fixed point from the same two doubles and rounded to a double once; when the value lies too close to a rounding
//! boundary for that to be certain the command stops and names the script, so a p-value is the script's or absent.
//! The sites two candidates differ at are multiplied in sorted order; the script takes them in the order of a Python
//! set of tuples holding strings, which changes from run to run (the last bit of a product of unequal rates).
use super::eq_classes::load_meta;
use super::{check_table, contigs_of, int, lines, load_loci, load_ties, parse, scan, tie_table, windows, Iv, Loci, OUTSIDE};
use anyhow::{bail, ensure, Context, Result};
use indexmap::{IndexMap, IndexSet};
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use rustle::genome::IndexedFasta;
use rustle::{py_g, quoted};
use std::collections::{HashMap, HashSet};
use std::hint::black_box;
use std::io::BufRead as _;

// ---------------------------------------------------------------- 256-bit fixed point (192 fraction bits)
type Fx = [u64; 4]; // unsigned, little-endian limbs; limb 3 holds the whole part
const ZERO: Fx = [0; 4];
const ONE: Fx = [0, 0, 0, 1];

fn fx_add(a: &Fx, b: &Fx) -> Fx {
    let (mut o, mut c) = (ZERO, false);
    for i in 0..4 {
        let (s, c1) = a[i].overflowing_add(b[i]);
        let (s, c2) = s.overflowing_add(c as u64);
        (o[i], c) = (s, c1 || c2);
    }
    assert!(!c, "fixed point overflow");
    o
}

/// a - b for a >= b
fn fx_sub(a: &Fx, b: &Fx) -> Fx {
    let (mut o, mut c) = (ZERO, false);
    for i in 0..4 {
        let (s, c1) = a[i].overflowing_sub(b[i]);
        let (s, c2) = s.overflowing_sub(c as u64);
        (o[i], c) = (s, c1 || c2);
    }
    assert!(!c, "fixed point underflow");
    o
}

fn fx_lt(a: &Fx, b: &Fx) -> bool {
    for i in (0..4).rev() {
        if a[i] != b[i] {
            return a[i] < b[i];
        }
    }
    false
}

/// a * b, the bits below 2^-192 dropped
fn fx_mul(a: &Fx, b: &Fx) -> Fx {
    let mut r = [0u64; 8];
    for i in 0..4 {
        let mut carry = 0u128;
        for j in 0..4 {
            let t = a[i] as u128 * b[j] as u128 + r[i + j] as u128 + carry;
            (r[i + j], carry) = (t as u64, t >> 64);
        }
        r[i + 4] = carry as u64;
    }
    assert!(r[7] == 0, "fixed point overflow");
    [r[3], r[4], r[5], r[6]]
}

fn fx_div(a: &Fx, d: u64) -> Fx {
    let (mut o, mut rem) = (ZERO, 0u128);
    for i in (0..4).rev() {
        let cur = (rem << 64) | a[i] as u128;
        (o[i], rem) = ((cur / d as u128) as u64, cur % d as u128);
    }
    o
}

fn fx_shl(a: &Fx, n: u32) -> Fx {
    let (w, b, mut o) = ((n / 64) as usize, n % 64, ZERO);
    for i in (w..4).rev() {
        o[i] = a[i - w] << b;
        if b > 0 && i > w {
            o[i] |= a[i - w - 1] >> (64 - b);
        }
    }
    o
}

fn fx_shr(a: &Fx, n: u32) -> Fx {
    let (w, b, mut o) = ((n / 64) as usize, n % 64, ZERO);
    for i in 0..4 - w.min(4) {
        o[i] = a[i + w] >> b;
        if b > 0 && i + w + 1 < 4 {
            o[i] |= a[i + w + 1] << (64 - b);
        }
    }
    o
}

/// a double >= 0 below 2^63, its bits below 2^-192 dropped
fn fx_of(x: f64) -> Fx {
    let b = x.to_bits();
    let (frac, e) = (b & ((1 << 52) - 1), ((b >> 52) & 0x7ff) as i32);
    let (m, e) = if e == 0 { (frac, -1074) } else { (frac | 1 << 52, e - 1075) };
    let s = e + 192;
    if s >= 0 { fx_shl(&[m, 0, 0, 0], s as u32) } else if s > -64 { [m >> -s, 0, 0, 0] } else { ZERO }
}

/// 2 atanh(n / d) for n / d <= 1/3
fn fx_atanh2(n: u64, d: u64) -> Fx {
    let z = fx_div(&[0, 0, 0, n], d);
    let z2 = fx_mul(&z, &z);
    let (mut s, mut t, mut k) = (z, z, 3u64);
    loop {
        t = fx_mul(&t, &z2);
        if t == ZERO {
            break;
        }
        s = fx_add(&s, &fx_div(&t, k));
        k += 2;
    }
    fx_add(&s, &s)
}

fn ln2() -> &'static Fx {
    static L: std::sync::OnceLock<Fx> = std::sync::OnceLock::new();
    L.get_or_init(|| fx_atanh2(1, 3))
}

/// ln of a double > 0: (negative, magnitude)
fn fx_ln(x: f64) -> (bool, Fx) {
    let b = x.to_bits();
    let (mut m, mut e) = (b & ((1 << 52) - 1), ((b >> 52) & 0x7ff) as i64);
    if e == 0 {
        e = 1;
        while m >> 52 == 0 {
            m <<= 1;
            e -= 1;
        }
    } else {
        m |= 1 << 52;
    }
    let e = e - 1023; // x = m / 2^52 * 2^e with m / 2^52 in [1, 2)
    let lf = fx_atanh2(m - (1 << 52), m + (1 << 52));
    let t = fx_mul(ln2(), &[0, 0, 0, e.unsigned_abs()]);
    if e >= 0 {
        (false, fx_add(&t, &lf))
    } else if fx_lt(&lf, &t) {
        (true, fx_sub(&t, &lf))
    } else {
        (false, fx_sub(&lf, &t))
    }
}

/// exp(y - m) / (y / m) ^ y for y > m > 0 as the double nearest to it: what the script's Decimal lines give
/// (`k.exp() / (d + 1) ** (k + k / d)` with d = y / m - 1, k = m d, then float()). The script's value differs from the
/// exact one by less than y x 1e-57 of itself, this one by less than (y + 2) x 2^-166; a value within (y + 2) x 2^-160
/// of the middle between two doubles is refused.
fn bound(m: f64, y: f64) -> Result<f64> {
    ensure!(y < 2147483648.0, "recurrence: more than 2^31 reads in one test");
    let ((ny, ly), (nm, lm)) = (fx_ln(y), fx_ln(m));
    // a = ln y - ln m > 0
    let a = match (ny, nm) {
        (false, true) => fx_add(&ly, &lm),
        (false, false) => fx_sub(&ly, &lm),
        (true, true) => fx_sub(&lm, &ly),
        (true, false) => bail!("recurrence: the bound was asked for y <= m"),
    };
    let (fy, fm) = (fx_of(y), fx_of(m));
    let (t, u) = (fx_mul(&fy, &a), fx_sub(&fy, &fm));
    let refuse = || anyhow::anyhow!("recurrence: a p-value bound lies on a rounding boundary of a double (m {m:e}, y {y:e}): the Decimal arithmetic of tools/recurrence_test.py cannot be reproduced for it; run the script");
    if !fx_lt(&u, &t) {
        return Err(refuse());
    }
    let l = fx_sub(&t, &u); // -ln of the value
    if l[3] >= 760 {
        return Ok(0.0); // below half of the smallest double
    }
    // the value = 2^-n exp(r), r = n ln 2 - l in [0, ln 2)
    let times = |n: u64| fx_mul(ln2(), &[0, 0, 0, n]);
    let mut n = ((l[3] as f64 + l[2] as f64 / 18446744073709551616.0) / std::f64::consts::LN_2).ceil() as u64;
    while fx_lt(&times(n), &l) {
        n += 1;
    }
    while n > 0 && !fx_lt(&times(n - 1), &l) {
        n -= 1;
    }
    let r = fx_sub(&times(n), &l);
    let (mut s, mut term, mut k) = (ONE, ONE, 1u64);
    loop {
        term = fx_div(&fx_mul(&term, &r), k);
        if term == ZERO {
            break;
        }
        s = fx_add(&s, &term);
        k += 1;
    }
    // s in [1, 2) x 2^-n -> a double, half to even, subnormals included
    let top = -(n as i64);
    let unit = (top - 52).max(-1074); // exponent of the last kept bit
    let drop = (192 - (top - unit)) as u32;
    let q = fx_shr(&s, drop);
    let rem = fx_sub(&s, &fx_shl(&q, drop));
    let half = fx_shl(&[1, 0, 0, 0], drop - 1);
    let dist = if fx_lt(&rem, &half) { fx_sub(&half, &rem) } else { fx_sub(&rem, &half) };
    if !fx_lt(&fx_shl(&[y.ceil() as u64 + 2, 0, 0, 0], 33), &dist) {
        return Err(refuse());
    }
    let q = q[0] + fx_lt(&half, &rem) as u64;
    let ulp = if unit >= -1022 { f64::from_bits(((unit + 1023) as u64) << 52) } else { f64::from_bits(1u64 << (unit + 1074)) };
    Ok(q as f64 * ulp)
}

/// Python 3.12's sum() of floats from the int 0: Neumaier's compensated sum
pub(super) fn py_sum(mut it: impl Iterator<Item = f64>) -> f64 {
    let Some(first) = it.next() else { return 0.0 };
    let (mut s, mut c) = (0.0 + first, 0.0f64);
    for x in it {
        let t = s + x;
        c += if s.abs() >= x.abs() { (s - t) + x } else { (x - t) + s };
        s = t;
    }
    if c != 0.0 && c.is_finite() {
        s += c;
    }
    s
}

/// IsoCon's raghavan_upper_pvalue_bound: prob = p_i of each read of the test, support = which were seen with the variants
fn raghavan(prob: &[f64], support: &[bool]) -> Result<f64> {
    if !support.contains(&true) {
        return Ok(1.0);
    }
    let lp: Vec<f64> = prob.iter().map(|p| -p.log10()).collect();
    let mx = lp.iter().copied().fold(f64::MIN, |a, b| if b > a { b } else { a });
    let w: Vec<f64> = lp.iter().map(|x| x / mx).collect();
    let m = py_sum(w.iter().zip(prob).map(|(w, p)| w * p));
    let y = py_sum(w.iter().zip(support).filter(|x| *x.1).map(|x| *x.0));
    if m == 0.0 {
        return Ok(0.0);
    }
    if y <= m {
        return Ok(if y < m { 1.0 } else { 0.5 });
    }
    bound(m, y)
}

// ---------------------------------------------------------------- the placement factor, an exact integer
fn big_mul(v: &mut Vec<u32>, k: u64) {
    assert!(k < 1 << 32, "recurrence: a read longer than 2^30 bases");
    let mut c = 0u64;
    for x in v.iter_mut() {
        let t = *x as u64 * k + c;
        (*x, c) = (t as u32, t >> 32);
    }
    if c > 0 {
        v.push(c as u32);
    }
}

fn big_div(v: &mut Vec<u32>, d: u64) {
    let mut rem = 0u64;
    for x in v.iter_mut().rev() {
        let cur = rem << 32 | *x as u64;
        (*x, rem) = ((cur / d) as u32, cur % d);
    }
    while v.len() > 1 && v[v.len() - 1] == 0 {
        v.pop();
    }
}

/// v *= the script's choose(n, k): math.comb(max(n, 0), k) if k <= n else 1
fn big_choose(v: &mut Vec<u32>, n: i64, k: i64) {
    if k > n {
        return;
    }
    for i in 0..k {
        big_mul(v, (n - i) as u64);
        big_div(v, (i + 1) as u64);
    }
}

/// math.log10 of a Python int: of the nearest double, or log10(x) + log10(2) e from the 53-bit x 2^e form past the doubles
fn big_log10(v: &[u32]) -> f64 {
    let bits = (v.len() as i64 - 1) * 32 + (32 - v[v.len() - 1].leading_zeros() as i64);
    if bits <= 64 {
        return (((v.get(1).copied().unwrap_or(0) as u64) << 32 | v[0] as u64) as f64).log10();
    }
    let bit = |j: i64| (v[(j / 32) as usize] >> (j % 32)) as u64 & 1;
    let shift = bits - 64;
    let top = (0..64).fold(0u64, |t, i| t | bit(shift + i) << i);
    let sticky = (0..shift).any(|j| bit(j) == 1);
    let (mut mant, rem) = (top >> 11, top & 0x7ff);
    if rem > 0x400 || (rem == 0x400 && (sticky || mant & 1 == 1)) {
        mant += 1;
    }
    let (mut x, mut e) = (mant as f64 / 9007199254740992.0, bits);
    if x == 1.0 {
        (x, e) = (0.5, e + 1);
    }
    if e > 1024 {
        return x.log10() + black_box(2.0f64).log10() * e as f64;
    }
    (mant as f64 * 2f64.powi((e - 53) as i32)).log10()
}

/// log10 of (4 (m + 1)) ^ nI x C(m, nD) x C(3 (m - nD), nS)
fn log10_factor(m: i64, [ni, nd, ns]: [i64; 3]) -> f64 {
    let mut v = vec![1u32];
    for _ in 0..ni {
        big_mul(&mut v, 4 * (m as u64 + 1));
    }
    big_choose(&mut v, m, nd);
    big_choose(&mut v, 3 * (m - nd), ns);
    big_log10(&v)
}

// ---------------------------------------------------------------- reads and their differences
/// what a difference carries: a deletion its length, a substitution the read's base, an insertion its bases
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(super) enum Alt {
    N(i64),
    T(Box<str>),
}

/// a difference from the reference: 0-based position, kind S / I / D (sorted as the script's tuples are)
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(super) struct Var {
    pub pos: i64,
    pub kind: u8,
    pub alt: Alt,
}

impl std::fmt::Display for Var {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}{}", self.pos + 1, self.kind as char)?;
        match &self.alt {
            Alt::N(n) => write!(f, "{n}"),
            Alt::T(t) => write!(f, "{t}"),
        }
    }
}

/// one record as the test reads it (the script's variants(r), introns(r), query_alignment_length)
#[derive(Clone, Debug, Default)]
pub(super) struct ReadRec {
    pub vars: Vec<Var>,
    /// aligned blocks, 0-based half-open, touching ones joined
    pub blocks: Vec<Iv>,
    pub chain: Vec<Iv>,
    pub qlen: i64,
}

pub(super) fn read_rec(rec: &noodles_bam::Record, start: i64) -> Result<ReadRec> {
    let seq = rec.sequence();
    let has = !seq.is_empty();
    let base = |i: i64| seq.get(i as usize).map_or('N', |b| b as char);
    let (mut o, mut rp, mut qp) = (ReadRec::default(), start, 0i64);
    for op in rec.cigar().iter() {
        let op = op?;
        let n = op.len() as i64;
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                if op.kind() == Kind::SequenceMismatch {
                    o.vars.extend((0..n).map(|i| Var { pos: rp + i, kind: b'S', alt: Alt::T(if has { base(qp + i).to_string() } else { "N".to_string() }.into()) }));
                }
                match o.blocks.last_mut() {
                    Some(b) if b.1 == rp => b.1 = rp + n,
                    _ => o.blocks.push((rp, rp + n)),
                }
                (rp, qp, o.qlen) = (rp + n, qp + n, o.qlen + n);
            }
            Kind::Insertion => {
                let alt = if has { (qp..qp + n).map(base).collect::<String>() } else { n.to_string() };
                o.vars.push(Var { pos: rp, kind: b'I', alt: Alt::T(alt.into()) });
                (qp, o.qlen) = (qp + n, o.qlen + n);
            }
            Kind::Deletion => {
                o.vars.push(Var { pos: rp, kind: b'D', alt: Alt::N(n) });
                rp += n;
            }
            Kind::Skip => {
                o.chain.push((rp, rp + n));
                rp += n;
            }
            Kind::SoftClip => qp += n,
            _ => {}
        }
    }
    o.vars.sort_unstable();
    o.vars.dedup();
    Ok(o)
}

/// length of the run of one base the genome has at pos (0-based), read within 20 bases either side
pub(super) fn homopolymer(fa: &IndexedFasta, c: &str, pos: i64) -> Result<u32> {
    let seq = fa.fetch(c, (pos - 20).max(0), pos + 21).with_context(|| format!("the genome has no contig {c}"))?.to_ascii_uppercase();
    let i = pos.min(20) as usize;
    let b = seq.get(i).copied().unwrap_or(b'N');
    Ok(1 + seq.iter().skip(i + 1).take_while(|x| **x == b).count() as u32 + seq[..i.min(seq.len())].iter().rev().take_while(|x| **x == b).count() as u32)
}

/// the homopolymer length at every insertion and deletion of the reads
pub(super) fn indel_runs<'a>(fa: &IndexedFasta, c: &str, reads: impl Iterator<Item = &'a ReadRec>) -> Result<HashMap<i64, u32>> {
    let mut mult = HashMap::new();
    for v in reads.flat_map(|r| &r.vars).filter(|v| v.kind != b'S') {
        if !mult.contains_key(&v.pos) {
            mult.insert(v.pos, homopolymer(fa, c, v.pos)?);
        }
    }
    Ok(mult)
}

/// the genome's base at p, 0 past the contig's end (pysam gives an empty string there)
pub(super) fn base_at(fa: &IndexedFasta, c: &str, p: i64) -> Result<u8> {
    Ok(fa.fetch(c, p, p + 1).with_context(|| format!("the genome has no contig {c}"))?.first().copied().unwrap_or(0))
}

// ---------------------------------------------------------------- the decision
/// the sites a read or candidate covers (indices into the sorted sites) with whether it carries the difference
pub(super) type Pat = Vec<(u32, bool)>;

#[derive(Clone, Debug)]
pub(super) struct Cand {
    pub pat: Pat,
    /// indices into the reads given to `decide`, in the script's order
    pub reads: Vec<u32>,
    pub p: Option<f64>,
    id: usize,
}

pub(super) struct Decided {
    /// None: more than max_patterns distinct patterns (then `amb` is their number)
    pub cands: Option<Vec<Cand>>,
    pub amb: usize,
    pub sites: Vec<Var>,
}

fn allele(p: &Pat, x: u32) -> Option<bool> {
    p.binary_search_by_key(&x, |e| e.0).ok().map(|i| p[i].1)
}

/// the sites both cover and differ at
fn differ(a: &Pat, b: &Pat) -> Vec<u32> {
    let (mut i, mut j, mut d) = (0, 0, Vec::new());
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            _ => {
                if a[i].1 != b[j].1 {
                    d.push(a[i].0);
                }
                (i, j) = (i + 1, j + 1);
            }
        }
    }
    d
}

/// the script's p_read: err = (insertions, deletions, substitutions) of the read that no other read shares
fn p_read([ins, de, sub]: [u32; 3], length: i64, d: &[u32], sites: &[&Var], mult: &HashMap<i64, u32>) -> f64 {
    let (n, len) = (d.len() as f64, length as f64);
    let rate = |e: u32| if (e as f64) < n { n } else { e as f64 } / len;
    let (ps, pi, pd) = (rate(sub) / 3.0, rate(ins) / 4.0, rate(de));
    let half = |v: f64| if v < 0.5 { v } else { 0.5 };
    let mut p = 1.0f64;
    for x in d {
        let v = sites[*x as usize];
        let u = if v.kind == b'S' { 1.0 } else { mult.get(&v.pos).copied().unwrap_or(1) as f64 };
        p *= match v.kind {
            b'S' => ps * u,
            b'I' => half(pi * u),
            _ => half(pd * u),
        };
    }
    let p = if p > 1e-300 { p } else { 1e-300 };
    if p < 0.99999 { p } else { 0.99999 }
}

/// reads -> the sequences they show (the script's decide); mult = homopolymer length at the indel positions
pub(super) fn decide(reads: &[&ReadRec], mult: &HashMap<i64, u32>, alpha: f64, ratio: f64, max_patterns: usize) -> Result<Decided> {
    let mut sup: HashMap<&Var, u32> = HashMap::new();
    reads.iter().flat_map(|r| &r.vars).for_each(|v| *sup.entry(v).or_default() += 1);
    let mut sites: Vec<&Var> = sup.iter().filter(|x| *x.1 >= 2).map(|x| *x.0).collect();
    sites.sort_unstable();
    let spos: Vec<i64> = sites.iter().map(|v| v.pos).collect();
    let idx: HashMap<&Var, u32> = sites.iter().enumerate().map(|(i, v)| (*v, i as u32)).collect();
    let (mut pat, mut err, mut length) = (Vec::with_capacity(reads.len()), Vec::with_capacity(reads.len()), Vec::with_capacity(reads.len()));
    for r in reads {
        let mut on: Vec<u32> = r.vars.iter().filter_map(|v| idx.get(v).copied()).collect();
        on.sort_unstable();
        let mut p = Pat::new();
        for &(a, b) in &r.blocks {
            for i in spos.partition_point(|x| *x < a)..spos.partition_point(|x| *x < b) {
                if p.last().is_none_or(|l| l.0 < i as u32) {
                    p.push((i as u32, on.binary_search(&(i as u32)).is_ok()));
                }
            }
        }
        pat.push(p);
        let mut e = [0u32; 3];
        r.vars.iter().filter(|v| sup[v] < 2).for_each(|v| e[match v.kind { b'I' => 0, b'D' => 1, _ => 2 }] += 1);
        err.push(e);
        length.push(r.blocks.iter().map(|b| b.1 - b.0).sum::<i64>().max(1));
    }
    let own = |cands| Decided { cands, amb: 0, sites: sites.iter().map(|v| (*v).clone()).collect() };
    let mut by: IndexMap<&Pat, Vec<u32>> = IndexMap::new();
    pat.iter().enumerate().for_each(|(q, p)| by.entry(p).or_default().push(q as u32));
    if max_patterns > 0 && by.len() > max_patterns {
        return Ok(Decided { amb: by.len(), ..own(None) }); // a hypervariable locus: thousands of real sequences, not copies
    }
    let mut order: Vec<usize> = (0..by.len()).collect();
    // most sites first, then most reads, then the pattern
    order.sort_by(|&a, &b| {
        let ((pa, ra), (pb, rb)) = (by.get_index(a).unwrap(), by.get_index(b).unwrap());
        pb.len().cmp(&pa.len()).then(rb.len().cmp(&ra.len())).then(pa.cmp(pb))
    });
    let (mut cands, mut amb): (Vec<Cand>, usize) = (Vec::new(), 0);
    for k in order {
        let (p, qs) = by.get_index(k).unwrap();
        let host: Vec<usize> = (0..cands.len()).filter(|c| p.iter().all(|e| cands[*c].pat.binary_search(e).is_ok())).collect();
        match host.len() {
            1 => cands[host[0]].reads.extend(qs),
            0 => cands.push(Cand { pat: (*p).clone(), reads: qs.clone(), p: None, id: cands.len() }),
            _ => amb += qs.len(),
        }
    }
    // a merge only adds reads to its host: the sites two candidates differ at never change, and a test is the same until
    // one of its two read lists grows
    let mut diff: HashMap<(usize, usize), Vec<u32>> = HashMap::new();
    let mut seen: HashMap<(usize, usize, usize, usize), f64> = HashMap::new();
    let mut changed = true;
    while changed {
        changed = false;
        let mut order: Vec<usize> = (0..cands.len()).collect();
        order.sort_by(|&a, &b| (cands[a].reads.len(), &cands[a].pat).cmp(&(cands[b].reads.len(), &cands[b].pat)));
        for ci in order {
            let mut nb: Vec<(usize, usize)> = Vec::new();
            for ti in (0..cands.len()).filter(|t| *t != ci) {
                let d = diff.entry((cands[ci].id, cands[ti].id)).or_insert_with(|| differ(&cands[ci].pat, &cands[ti].pat));
                if !d.is_empty() {
                    nb.push((d.len(), ti));
                }
            }
            let Some(mn) = nb.iter().map(|x| x.0).min() else { continue };
            let mut worst: Option<(f64, usize)> = None;
            for &(n, ti) in &nb {
                let (c, t) = (&cands[ci], &cands[ti]);
                if n != mn || c.reads.len() as f64 >= ratio * t.reads.len() as f64 {
                    continue;
                }
                let state = (c.id, t.id, c.reads.len(), t.reads.len());
                let pv = match seen.get(&state) {
                    Some(v) => *v,
                    None => {
                        let d = &diff[&(c.id, t.id)];
                        let r: Vec<usize> = c.reads.iter().chain(&t.reads).map(|q| *q as usize).filter(|q| d.iter().all(|x| allele(&pat[*q], *x).is_some())).collect();
                        let v = if r.is_empty() {
                            1.0
                        } else {
                            let support: Vec<bool> = r.iter().map(|q| d.iter().all(|x| allele(&pat[*q], *x) == allele(&c.pat, *x))).collect();
                            let prob: Vec<f64> = r.iter().map(|q| p_read(err[*q], length[*q], d, &sites, mult)).collect();
                            let mut ls: Vec<i64> = r.iter().map(|q| length[*q]).collect();
                            ls.sort_unstable();
                            let rb = raghavan(&prob, &support)?;
                            if rb <= 0.0 {
                                0.0
                            } else {
                                // the placement factor is an exact integer and can exceed any float: combined in logs
                                let kinds = |k: u8| d.iter().filter(|x| sites[**x as usize].kind == k).count() as i64;
                                let l = rb.log10() + log10_factor(ls[r.len() / 2], [kinds(b'I'), kinds(b'D'), kinds(b'S')]);
                                let v = black_box(10.0f64).powf(if l < 0.0 { l } else { 0.0 });
                                if v < 1.0 { v } else { 1.0 }
                            }
                        };
                        seen.insert(state, v);
                        v
                    }
                };
                if worst.is_none_or(|w| pv > w.0) {
                    worst = Some((pv, ti));
                }
            }
            let Some((pv, ti)) = worst else { continue };
            cands[ci].p = Some(pv);
            if pv >= alpha {
                let c = cands.remove(ci);
                cands[ti - (ti > ci) as usize].reads.extend(c.reads);
                changed = true;
                break;
            }
        }
    }
    Ok(Decided { amb, ..own(Some(cands)) })
}

/// the substitution sites of the candidates that are A>G on the transcript strand: reference A read G, on the minus strand
/// reference T read C (`change` other than AG: a control class)
pub(super) fn ag_keys(cands: &[Cand], sites: &[Var], base_at: impl Fn(i64) -> Result<u8>, minus: bool, change: &str) -> Result<HashSet<u32>> {
    let comp = |c: u8| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', c => c };
    let ch: Vec<u8> = change.bytes().map(|c| if minus { comp(c) } else { c }).collect();
    ensure!(ch.len() == 2, "--editing-change takes two bases (got {change})");
    let mut ag = HashSet::new();
    for x in cands.iter().flat_map(|c| &c.pat).map(|e| e.0).collect::<HashSet<u32>>() {
        let v = &sites[x as usize];
        if v.kind == b'S' && matches!(&v.alt, Alt::T(t) if t.as_bytes() == [ch[1]]) && base_at(v.pos)?.to_ascii_uppercase() == ch[0] {
            ag.insert(x);
        }
    }
    Ok(ag)
}

/// RNA editing (register 2011): a candidate that differs from another one with at least as many reads only at A>G sites,
/// at least k of them, joins it -> candidates, [(site, reads carrying the G, reads of the other form)]
pub(super) fn fold_edited(mut cands: Vec<Cand>, ag: &HashSet<u32>, k: usize) -> (Vec<Cand>, Vec<(u32, usize, usize)>) {
    // register 2014: a sequence must not join one that carries another kind of difference at a site it does not reach
    let beyond = |u: &Cand, v: &Cand| u.pat.iter().any(|&(x, on)| on && !ag.contains(&x) && allele(&v.pat, x).is_none());
    let mut edits = Vec::new();
    loop {
        let mut order: Vec<usize> = (0..cands.len()).collect();
        order.sort_by(|&a, &b| (cands[a].reads.len(), &cands[a].pat).cmp(&(cands[b].reads.len(), &cands[b].pat)));
        let mut merge = None;
        for ci in order {
            let c = &cands[ci];
            let mut best: Option<(usize, Vec<u32>)> = None;
            for (ti, t) in cands.iter().enumerate() {
                if ti == ci || t.reads.len() < c.reads.len() {
                    continue;
                }
                let d = differ(&c.pat, &t.pat);
                if d.len() >= k && d.iter().all(|x| ag.contains(x)) && !beyond(c, t) && !beyond(t, c) && best.as_ref().is_none_or(|b| t.reads.len() > cands[b.0].reads.len()) {
                    best = Some((ti, d));
                }
            }
            if let Some((ti, d)) = best {
                let (nc, nt) = (c.reads.len(), cands[ti].reads.len());
                edits.extend(d.iter().map(|x| if allele(&c.pat, *x) == Some(true) { (*x, nc, nt) } else { (*x, nt, nc) }));
                merge = Some((ci, ti));
                break;
            }
        }
        let Some((ci, ti)) = merge else { return (cands, edits) };
        let c = cands.remove(ci);
        cands[ti - (ti > ci) as usize].reads.extend(c.reads);
    }
}

/// chains (one per read) -> {full chain: reads}, ambiguous reads. A chain that is a contiguous piece of exactly one longer
/// chain is a shorter read of that isoform; of several, it is ambiguous.
pub(super) fn by_isoform(chains: &[&[Iv]]) -> (IndexMap<Vec<Iv>, Vec<u32>>, Vec<u32>) {
    let cnt: IndexSet<&[Iv]> = chains.iter().copied().collect();
    let mut at: HashMap<Iv, Vec<(usize, usize)>> = HashMap::new();
    for (di, d) in cnt.iter().enumerate() {
        d.iter().enumerate().for_each(|(i, x)| at.entry(*x).or_default().push((di, i)));
    }
    let host: Vec<Vec<usize>> = cnt
        .iter()
        .map(|c| match c.first() {
            None => (0..cnt.len()).filter(|d| !cnt[*d].is_empty()).collect(),
            Some(x) => at[x].iter().filter(|(d, i)| cnt[*d].len() > c.len() && cnt[*d][*i..].starts_with(c)).map(|x| x.0).collect(),
        })
        .collect();
    let one: Vec<Option<usize>> = (0..cnt.len())
        .map(|c| {
            let h: Vec<usize> = host[c].iter().copied().filter(|d| host[*d].is_empty()).collect();
            if host[c].is_empty() { Some(c) } else if h.len() == 1 { Some(h[0]) } else { None }
        })
        .collect();
    let (mut out, mut amb): (IndexMap<Vec<Iv>, Vec<u32>>, Vec<u32>) = Default::default();
    for (q, c) in chains.iter().enumerate() {
        match one[cnt.get_index_of(c).unwrap()] {
            None => amb.push(q as u32),
            Some(d) => out.entry(cnt[d].to_vec()).or_default().push(q as u32),
        }
    }
    (out, amb)
}

// ---------------------------------------------------------------- the tied reads (tools/tie_table.py: get, groups)
pub(super) struct TieGroups {
    pub loci: Loci,
    /// the best `ms` of each read with a rival in the band
    pub best: HashMap<Vec<u8>, i64>,
    /// read -> the loci it is exactly tied between, in the table's order
    pub sets: IndexMap<Vec<u8>, Vec<u32>>,
    /// group (its root locus) -> its loci sorted by name, its tied reads (indices into `sets`)
    pub groups: IndexMap<u32, (Vec<u32>, Vec<usize>)>,
}

/// The shared pass, then tie_table.groups. `ties`: the table is read when it is of these inputs and written otherwise.
pub(super) fn tie_groups(gtf: &str, bam: &str, tab: &str, threads: usize, ties: Option<&str>) -> Result<TieGroups> {
    let loci = load_loci(gtf)?;
    let (mut best, mut sets): (HashMap<Vec<u8>, i64>, IndexMap<Vec<u8>, Vec<u32>>) = Default::default();
    let mut tied = |q: &[u8], g: u32, gap: i64| {
        if gap == 0 && g != OUTSIDE {
            let s = sets.entry(q.to_vec()).or_default();
            if !s.contains(&g) {
                s.push(g);
            }
        }
    };
    match ties {
        Some(t) => {
            tie_table(gtf, bam, tab, t, threads, true)?;
            let id: HashMap<&str, u32> = loci.names.iter().enumerate().map(|(i, n)| (n.as_str(), i as u32)).collect();
            for l in lines(t)?.lines().skip(2) {
                let l = l?;
                let f: Vec<&str> = l.split('\t').collect();
                ensure!(f.len() == 5, "{t}: not five columns: {l}");
                best.insert(f[0].as_bytes().to_vec(), int(f[3])?);
                tied(f[0].as_bytes(), if f[1] == "outside" { OUTSIDE } else { *id.get(f[1]).with_context(|| format!("{t}: locus {} is not in {gtf}", f[1]))? }, int(f[2])?);
            }
        }
        None => {
            check_table(tab, bam)?;
            best = load_ties(tab)?;
            let by_junctions = std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0");
            let contigs = contigs_of(bam)?;
            let parts = rustle::pool(threads)?.install(|| windows(&contigs, 20_000_000).par_iter().map(|w| scan(bam, *w, &loci, &best, by_junctions)).collect::<Result<Vec<_>>>())?;
            parts.iter().flat_map(|p| &p.1).for_each(|(q, g, gap, _)| tied(q, *g, *gap));
        }
    }
    // a group = loci joined by tied reads; its key is the root the script's union-find ends at
    let mut parent: HashMap<u32, u32> = HashMap::new();
    fn find(p: &mut HashMap<u32, u32>, mut x: u32) -> u32 {
        while *p.entry(x).or_insert(x) != x {
            let up = p[&p[&x]];
            p.insert(x, up);
            x = up;
        }
        x
    }
    for s in sets.values_mut().filter(|s| s.len() > 1) {
        s.sort_by(|a, b| loci.names[*a as usize].cmp(&loci.names[*b as usize]));
        for y in &s[1..] {
            let (to, from) = (find(&mut parent, s[0]), find(&mut parent, *y));
            parent.insert(from, to);
        }
    }
    let mut groups: IndexMap<u32, (Vec<u32>, Vec<usize>)> = IndexMap::new();
    for (qi, s) in sets.values().enumerate().filter(|x| x.1.len() > 1) {
        let e = groups.entry(find(&mut parent, s[0])).or_default();
        e.0.extend(s.iter().filter(|g| !e.0.contains(g)).copied().collect::<Vec<u32>>());
        e.1.push(qi);
    }
    groups.values_mut().for_each(|e| e.0.sort_by(|a, b| loci.names[*a as usize].cmp(&loci.names[*b as usize])));
    Ok(TieGroups { loci, best, sets, groups })
}

// ---------------------------------------------------------------- the command
pub struct Args<'a> {
    pub gtf: &'a str,
    pub bam: &'a str,
    pub tab: &'a str,
    pub fasta: &'a str,
    pub out: &'a str,
    pub alpha: f64,
    pub ratio: f64,
    pub threads: usize,
    pub min_reads: usize,
    pub max_patterns: usize,
    pub ties: Option<&'a str>,
    pub editing: usize,
    pub change: &'a str,
}

/// the tied reads of one group read at one of its loci
struct Unit<'a> {
    group: &'a str,
    loci: String,
    rep: &'a str,
    reads: IndexMap<&'a [u8], ReadRec>,
    mult: HashMap<i64, u32>,
}

/// the script's re.sub(r'\.\d+$', '', name): a split locus is named GENE.N
fn unsplit(name: &str) -> &str {
    match name.rfind('.') {
        Some(i) if i + 1 < name.len() && name[i + 1..].bytes().all(|b| b.is_ascii_digit()) => &name[..i],
        _ => name,
    }
}

pub fn recurrence_test(a: &Args) -> Result<()> {
    let tg = tie_groups(a.gtf, a.bam, a.tab, a.threads, a.ties)?;
    let meta = load_meta(a.gtf)?;
    let fa = IndexedFasta::open(a.fasta).with_context(|| format!("open {}", a.fasta))?;
    let name = |g: u32| tg.loci.names[g as usize].as_str();
    let at = |g: u32| meta.get(name(g)).map(|m| (m.chrom.as_str(), m.start, m.end, m.strand.as_str())).with_context(|| format!("locus {} has no exon line in {}", name(g), a.gtf));
    let mut keys: Vec<u32> = tg.groups.keys().copied().collect();
    for k in &keys {
        at(*k)?;
    }
    keys.sort_by(|x, y| {
        let (p, q) = (at(*x).unwrap(), at(*y).unwrap());
        (p.0, p.1).cmp(&(q.0, q.1)) // stable: groups of one start stay in the table's order
    });
    // the tied reads of one group, read at as many of its loci as it takes to cover them
    let collect = |k: &u32| -> Result<Vec<Unit>> {
        let (gl, gr) = &tg.groups[k];
        let loci = gl.iter().map(|g| name(*g)).collect::<Vec<_>>().join(",");
        let mut left: Vec<usize> = gr.clone();
        let mut units = Vec::new();
        while left.len() >= a.min_reads {
            let mut reach: HashMap<u32, usize> = HashMap::new();
            left.iter().flat_map(|q| &tg.sets[*q]).for_each(|g| *reach.entry(*g).or_default() += 1);
            let rep = *reach.iter().max_by(|x, y| x.1.cmp(y.1).then_with(|| name(*y.0).cmp(name(*x.0)))).unwrap().0;
            let (c, s, e, st) = at(rep)?;
            let (want, rest): (Vec<usize>, Vec<usize>) = left.iter().partition(|q| tg.sets[**q].contains(&rep));
            let want: HashMap<&[u8], i64> = want.iter().map(|q| { let n = tg.sets.get_index(*q).unwrap().0.as_slice(); (n, tg.best[n]) }).collect();
            let mut reads: IndexMap<&[u8], ReadRec> = IndexMap::new();
            rustle::bam::records_before(a.bam, c, (s - 1) as u64, 0, e as u64, |rec, start| {
                let q: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
                let Some((q, best)) = want.get_key_value(q) else { return Ok(()) };
                let Some(r) = parse(rec)? else { return Ok(()) };
                if r.blocks.last().map_or(start + 1, |b| b.1) < s {
                    return Ok(()); // it ends before the locus
                }
                if r.secondary && r.ms.with_context(|| format!("a secondary record of {} has no ms tag", String::from_utf8_lossy(q)))? != *best {
                    return Ok(());
                }
                if r.strand != st && matches!(st, "" | "+" | "-" | "+-") {
                    return Ok(());
                }
                let rr = read_rec(rec, start)?;
                if reads.get(q).is_none_or(|old| rr.qlen > old.qlen) {
                    reads.insert(*q, rr);
                }
                Ok(())
            })?;
            left = rest;
            if !reads.is_empty() {
                let mult = indel_runs(&fa, c, reads.values())?;
                units.push(Unit { group: name(*k), loci: loci.clone(), rep: name(rep), reads, mult });
            }
        }
        Ok(units)
    };
    let pool = rustle::pool(a.threads)?;
    let units: Vec<Unit> = pool.install(|| keys.par_iter().map(collect).collect::<Result<Vec<_>>>())?.into_iter().flatten().collect();
    // chromosome and strand of each locus, for the editing
    let mut loc: HashMap<String, (String, String)> = HashMap::new();
    if a.editing > 0 {
        for l in lines(a.gtf)?.lines() {
            let l = l?;
            let f: Vec<&str> = l.split('\t').collect();
            if !l.starts_with('#') && f.len() > 8 && f[2] == "transcript" {
                if let Some(g) = quoted(f[8], "gene_id \"") {
                    loc.insert(g.to_string(), (f[0].to_string(), f[6].to_string()));
                }
            }
        }
    }
    // the decisions of one locus read (independent of every other) -> its lines, skipped isoforms, editing lines
    let decide_unit = |u: &Unit| -> Result<[Vec<String>; 3]> {
        let names: Vec<&[u8]> = u.reads.keys().copied().collect();
        let chains: Vec<&[Iv]> = u.reads.values().map(|r| r.chain.as_slice()).collect();
        let (iso, amb_iso) = by_isoform(&chains);
        let (mut amb, mut skipped, mut edited, mut kept) = (amb_iso.len(), Vec::new(), Vec::new(), Vec::new());
        let mut order: Vec<&Vec<Iv>> = iso.keys().collect();
        order.sort_unstable();
        let head = format!("{}\t{}\t{}", u.group, u.loci, u.rep);
        for (ci, ch) in order.iter().enumerate().map(|(i, c)| (i + 1, *c)) {
            let r: Vec<&ReadRec> = iso[ch].iter().map(|q| &u.reads[*q as usize]).collect();
            let d = decide(&r, &u.mult, a.alpha, a.ratio, a.max_patterns)?;
            let Some(mut cs) = d.cands else {
                skipped.push(format!("{head}\t{ci}\t{}\t{}\t{}\thypervariable: more than {} distinct variant patterns in one isoform\n", r.len(), d.sites.len(), d.amb, a.max_patterns));
                continue;
            };
            amb += d.amb;
            if let Some((c, st)) = loc.get(u.rep).or_else(|| loc.get(unsplit(u.rep))).filter(|_| a.editing > 0 && !cs.is_empty()) {
                // RNA editing (register 2011): edited forms join the sequence they differ from only at A>G sites
                let ag = ag_keys(&cs, &d.sites, |p| base_at(&fa, c, p), st == "-", a.change)?;
                let (folded, ed) = fold_edited(cs, &ag, a.editing);
                cs = folded;
                edited.extend(ed.iter().map(|(x, n, m)| format!("{}\t{}\t{ci}\t{c}\t{}\t{st}\t{n}\t{m}\n", u.group, u.rep, d.sites[*x as usize].pos + 1)));
            }
            for c in cs.into_iter().filter(|c| c.reads.len() >= a.min_reads) {
                let al: Vec<String> = c.pat.iter().filter(|e| e.1).map(|e| d.sites[e.0 as usize].to_string()).collect();
                let rn: Vec<&str> = c.reads.iter().map(|q| std::str::from_utf8(names[iso[ch][*q as usize] as usize])).collect::<Result<_, _>>()?;
                kept.push((rn.len(), format!("{}\t{}", if al.is_empty() { "reference".to_string() } else { al.join(",") }, c.p.map_or("NA".to_string(), |p| py_g(p, 3))), format!("{}\t{ci}\n", rn.join(","))));
            }
        }
        kept.sort_by_key(|x| std::cmp::Reverse(x.0));
        Ok([kept.iter().enumerate().map(|(n, (reads, mid, tail))| format!("{head}\t{}\t{reads}\t{mid}\t{amb}\t{tail}", n + 1)).collect(), skipped, edited])
    };
    let res: Vec<[Vec<String>; 3]> = pool.install(|| units.par_iter().map(decide_unit).collect::<Result<_>>())?;
    let join = |i: usize, head: &str| head.to_string() + &res.iter().flat_map(|r| r[i].iter().map(String::as_str)).collect::<String>();
    rustle::put_file(a.out, &join(0, "group\tloci\tread_at\tcandidate\treads\talleles\tp\tambiguous_reads\tread_names\tisoform\n"))?;
    let stem = a.out.strip_suffix(".tsv").unwrap_or(a.out);
    let skp = format!("{stem}.skipped.tsv");
    rustle::put_file(&skp, &join(1, "group\tloci\tread_at\tisoform\treads\tsites\tpatterns\treason\n"))?;
    if a.editing > 0 {
        rustle::put_file(&format!("{stem}.editing.tsv"), &join(2, "group\tlocus\tisoform\tchrom\tsite\tstrand\treads_with_G\treads_of_the_other_form\n"))?;
    }
    let (n, sk) = (res.iter().map(|r| r[0].len()).sum::<usize>(), res.iter().map(|r| r[1].len()).sum::<usize>());
    println!("recurrence_test: {} groups, {n} sequences kept{} -> {}", tg.groups.len(), if sk > 0 { format!(", {sk} isoforms not tested as hypervariable ({skp})") } else { String::new() }, a.out);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(v: f64) -> u64 {
        v.to_bits()
    }

    #[test]
    fn the_bound_and_the_factor_are_the_scripts_doubles() {
        // tools/recurrence_test.py's raghavan (Decimal at 60 digits, Python 3.12's sum) on reads i with probability:
        // mode 0: 2^-10; mode 1: ((37 i mod 97) + 1) / 2^(10 + 3 (i mod 7)); mode 2: ((11 i mod 13) + 1) / 2^(4 + 190 (i mod 5));
        // the first k reads are the support -> the bits of its result (subnormal results and the last one above 0 included)
        let gen = |n: usize, mode: u8| -> Vec<f64> {
            (0..n).map(|i| match mode { 0 => 2f64.powi(-10), 1 => ((i * 37 % 97) + 1) as f64 / 2f64.powi(10 + (i % 7) as i32 * 3), _ => ((i * 11 % 13) + 1) as f64 / 2f64.powi(4 + (i % 5) as i32 * 190) }).collect()
        };
        let cases: [(usize, usize, u8, u64); 22] = [(1024, 150, 0, 0x998e96be6c07586), (1024, 170, 0, 0x729f73c536ead7), (1024, 172, 0, 0xa6f470f853d), (1024, 175, 0, 0x21855f), (1024, 177, 0, 0x47), (1024, 178, 0, 0x0), (1024, 179, 0, 0x0), (1024, 200, 0, 0x0), (1024, 2, 0, 0x3fe5bf0a8b145769), (1024, 1, 0, 0x3fe0000000000000), (2048, 2, 0, 0x3fe0000000000000), (2048, 3, 0, 0x3fe9c5f98863f5d2), (60, 20, 1, 0x3ba6eb140532c63e), (300, 7, 1, 0x3f74532702145c94), (300, 150, 1, 0x22c121d4184f2463), (5000, 40, 1, 0x3f28111e0864ed82), (5000, 4999, 1, 0x0), (7, 1, 1, 0x3fc52f361ae9357c), (40, 3, 2, 0x3fa6b1e6d6b1746a), (40, 39, 2, 0x335602f35b46f89e), (11, 11, 2, 0x3cc45a51650516eb), (3, 0, 1, 0x3ff0000000000000)];
        for (n, k, mode, want) in cases {
            let support: Vec<bool> = (0..n).map(|i| i < k).collect();
            assert_eq!(bits(raghavan(&gen(n, mode), &support).unwrap()), want, "raghavan {n} {k} {mode}");
        }
        // math.log10(factor(m, D)) for D of [insertions, deletions, substitutions]: integers of 1 to 2,356 bits
        let cases: [(i64, [i64; 3], u64); 10] = [(3000, [0, 0, 400], 0x408627da40eed5fc), (1500, [1, 1, 2], 0x402beb22f70cebbe), (1500, [0, 0, 1], 0x400d39c77b80063f), (2000, [3, 5, 40], 0x406027eee7d4b3d9), (900, [2, 30, 80], 0x406b219b6cf30569), (1, [0, 3, 1], 0x0), (50000, [0, 0, 70], 0x407063db18338008), (2500, [10, 12, 60], 0x406bce14f334c7e0), (700, [0, 0, 6], 0x403112a8299ca217), (700, [0, 0, 7], 0x40338c7b584cd30c)];
        for (m, d, want) in cases {
            assert_eq!(bits(log10_factor(m, d)), want, "factor {m} {d:?}");
        }
    }

    fn var(pos: i64, kind: u8, alt: &str) -> Var {
        Var { pos, kind, alt: if kind == b'D' { Alt::N(alt.parse().unwrap()) } else { Alt::T(alt.into()) } }
    }

    fn read(vars: &[Var], blocks: &[Iv]) -> ReadRec {
        let mut vars = vars.to_vec();
        vars.sort();
        ReadRec { vars, blocks: blocks.to_vec(), chain: vec![], qlen: 0 }
    }

    #[test]
    fn decide_keeps_what_the_script_keeps() {
        // the first case of tools/recurrence_test.py --selftest: a real second sequence (12 reads), the same error twice
        // (must not be a copy), a singleton (corrected); the p-values are the script's
        let bl = [(0, 1500)];
        let mut r: Vec<ReadRec> = (0..40).map(|_| read(&[], &bl)).collect();
        r.extend((0..12).map(|_| read(&[var(700, b'S', "G")], &bl)));
        r.extend([read(&[var(100, b'S', "A")], &bl), read(&[var(100, b'S', "A")], &bl), read(&[var(300, b'S', "C")], &bl)]);
        let d = decide(&r.iter().collect::<Vec<_>>(), &HashMap::new(), 0.01, 5.0, 0).unwrap();
        let c = d.cands.unwrap();
        assert_eq!(c.iter().map(|x| (x.reads.len(), x.p.map(bits), x.reads[x.reads.len() - 3..].to_vec())).collect::<Vec<_>>(), vec![(43, Some(0x24e80b043fc31617), vec![54, 52, 53]), (12, Some(0x3a51dc3284ece165), vec![49, 50, 51])]);
        assert_eq!((d.amb, d.sites), (0, vec![var(100, b'S', "A"), var(700, b'S', "G")]));
        // indels with homopolymer lengths, reads of several lengths, a deletion its carriers do not cover
        let mut r: Vec<ReadRec> = (0..30).map(|i| read(&[], &[(0, 900 + i)])).collect();
        r.extend((0..9).map(|_| read(&[var(200, b'S', "G"), var(400, b'D', "2"), var(600, b'I', "AC")], &[(0, 400), (402, 950)])));
        r.extend((0..4).map(|_| read(&[var(400, b'D', "2")], &[(0, 400), (402, 800)])));
        r.extend((0..3).map(|i| read(&[var(200, b'S', "G"), var(50 + i, b'S', "T")], &[(0, 700)])));
        let d = decide(&r.iter().collect::<Vec<_>>(), &HashMap::from([(400, 3), (600, 2)]), 0.01, 5.0, 1000).unwrap();
        let on = |c: &Cand| c.pat.iter().filter(|e| e.1).map(|e| d.sites[e.0 as usize].to_string()).collect::<Vec<_>>().join(",");
        let c = d.cands.as_ref().unwrap();
        assert_eq!(c.iter().map(|x| (x.reads.len(), x.p.map(bits), on(x), x.reads[0])).collect::<Vec<_>>(), vec![(34, None, String::new(), 0), (3, Some(0x3f83b072267b31ba), "201SG".to_string(), 43), (9, Some(0x3ba743669fd83cc2), "201SG,601IAC".to_string(), 30)]);
        // partial reads covering no site are ambiguous, not a copy; a hypervariable isoform is not tested
        let mut r: Vec<ReadRec> = (0..20).map(|_| read(&[var(10, b'S', "T")], &[(0, 1000)])).collect();
        r.extend((0..20).map(|_| read(&[], &[(0, 1000)])));
        r.extend((0..6).map(|_| read(&[], &[(500, 1000)])));
        let d = decide(&r.iter().collect::<Vec<_>>(), &HashMap::new(), 0.01, 5.0, 0).unwrap();
        assert_eq!((d.cands.unwrap().len(), d.amb), (2, 6));
        let hv: Vec<ReadRec> = (0..40).map(|i| { let j = 10 * (i - (i + 1) % 2); read(&[var(j, b'S', "A"), var(j + 5, b'S', "C")], &bl) }).collect();
        let hv: Vec<&ReadRec> = hv.iter().collect();
        let d = decide(&hv, &HashMap::new(), 0.01, 5.0, 10).unwrap();
        assert!(d.cands.is_none() && d.amb == 20);
        assert!(decide(&hv, &HashMap::new(), 0.01, 5.0, 0).unwrap().cands.is_some() && decide(&hv, &HashMap::new(), 0.01, 5.0, 1000).unwrap().cands.is_some());
    }

    #[test]
    fn isoforms_and_edited_forms_follow_the_script() {
        let (a, b): (Vec<Iv>, Vec<Iv>) = (vec![(10, 20), (30, 40)], vec![(10, 20), (50, 60)]);
        let (p1, p2, m): (Vec<Iv>, Vec<Iv>, Vec<Iv>) = (vec![(30, 40)], vec![(10, 20)], vec![]);
        // reads a1 a2 b1 p1 p2 m: a piece of one isoform joins it, a piece of two (or no intron) is ambiguous
        let (o, amb) = by_isoform(&[&a[..], &a[..], &b[..], &p1[..], &p2[..], &m[..]]);
        assert_eq!((o[&a].clone(), o[&b].clone(), amb), (vec![0, 1, 3], vec![2], vec![4, 5]));
        assert_eq!(by_isoform(&[&m[..], &m[..]]).0[&m], vec![0, 1]); // no spliced read: the unspliced ones are an isoform
        // sites 0, 1 (A>G on the transcript strand) and 2 (C>T): the two-site form folds; one A>G alone and the allele stay
        let sites = vec![var(10, b'S', "G"), var(20, b'S', "G"), var(30, b'S', "T")];
        let mk = |pat: [bool; 3], n: u32, id: usize| Cand { pat: pat.iter().enumerate().map(|(i, on)| (i as u32, *on)).collect(), reads: (0..n).collect(), p: None, id };
        let cs = vec![mk([false, false, false], 9, 0), mk([true, true, false], 4, 1), mk([false, false, true], 5, 2), mk([true, false, true], 3, 3)];
        let base = |p: i64| -> Result<u8> { Ok(match p { 10 | 20 => b'A', _ => b'C' }) };
        let ag = ag_keys(&cs, &sites, base, false, "AG").unwrap();
        assert_eq!(ag, HashSet::from([0, 1]));
        assert!(ag_keys(&cs[..2], &sites, |_| Ok(b'T'), true, "AG").unwrap().is_empty());
        let (got, edits) = fold_edited(cs, &ag, 2);
        let mut n: Vec<usize> = got.iter().map(|c| c.reads.len()).collect();
        n.sort();
        assert_eq!((n, edits), (vec![3, 5, 13], vec![(0, 4, 9), (1, 4, 9)]));
        // an insertion beyond the short one's reach blocks the fold
        let far = Cand { pat: vec![(0, true), (1, true)], reads: vec![0, 1], p: None, id: 0 };
        let ins = Cand { pat: vec![(0, false), (1, false), (3, true)], reads: (0..6).collect(), p: None, id: 1 };
        assert_eq!(fold_edited(vec![far.clone(), ins], &ag, 2).0.len(), 2);
        assert_eq!(fold_edited(vec![far, mk([false, false, false], 6, 1)], &ag, 2).0.len(), 1);
        assert_eq!((unsplit("GENE.12"), unsplit("GENE.x"), unsplit("GENE.")), ("GENE", "GENE.x", "GENE."));
    }
}

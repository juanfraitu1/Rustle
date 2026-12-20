//! SEDEF's own alignment and report steps on given seed rows, ported line by line from SEDEF e603a5c (register row 2552):
//! `sedef align bucket` (src/align_main.cc + merge.cc: extend, merge), `sedef align generate` (chain.cc anchors and
//! chaining with segment.tpp's tree, align.cc fills, refine.cc), `sedef stats generate` (stats_main.cc: splits at N runs,
//! the filters and the 34 report columns). KSW2's `ksw_extz2_sse` global alignment is ported as its scalar recurrence: the
//! same cell values, tie order and backtrack as SEDEF's SSE4.1 build. Quirks of SEDEF are kept on purpose (marked
//! `SEDEF:`): the port must give SEDEF's rows, not better ones.
//!
//! Row 2542c showed that sd-scan's rows used as SEDEF's seeds, then these steps, reproduce SEDEF's Soto families; this
//! module removes the SEDEF binary from that route (`utilities sd-sedef`).

use rayon::prelude::*;
use std::collections::{BTreeMap, VecDeque};
use std::sync::Arc;

// common.h / align_main.cc / chain.cc / refine.cc / stats_main.cc constants, written as SEDEF writes them
const MAX_ERROR: f64 = 0.30;
const MIN_READ_SIZE: i32 = (1000.0 * (1.0 - MAX_ERROR)) as i32; // 700
const MAX_CHAIN_GAP: i32 = (MAX_ERROR * MIN_READ_SIZE as f64) as i32; // 210
const MIN_UPPERCASE_MATCH: i32 = 90;
const MATCH_CHAIN_SCORE: i32 = 4;
const EXTEND_RATIO: f64 = 5.0;
const MAX_EXTEND: i32 = 15000;
const MERGE_DIST: i32 = 250;
const KMER: usize = 11;
const REFINE_MATCH: f64 = 10.0;
const REFINE_MISMATCH: f64 = 1.0;
const REFINE_GAP: f64 = 0.5;
const REFINE_GAPOPEN: f64 = 100.0;
const REFINE_MIN_READ: i32 = 900;
const REFINE_SIDE_ALIGN: i32 = 500;
const REFINE_MAX_GAP: i32 = 10000;
const MIN_ALIGNMENT_GAP_SIZE: i32 = 100;
const MATCH: i32 = 5;
const MISMATCH: i32 = -4;
const GAP_OPEN: i32 = -40;
const GAP_EXTEND: i32 = -1;
const KSW_STEP: usize = 60 * 1000;
const SEG_MIN: i32 = i32::MIN;

type Cigar = VecDeque<(u8, i32)>;

fn upper(c: u8) -> u8 {
    c.to_ascii_uppercase()
}
fn ceq(a: u8, b: u8) -> bool {
    if a == b'-' || b == b'-' {
        return false;
    }
    if upper(a) == b'N' || upper(b) == b'N' {
        return false;
    }
    upper(a) == upper(b)
}
fn hash_dna(c: u8) -> u32 {
    match c {
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 0,
    }
}
fn align_dna(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}
/// common.cc rc(): reversed, complemented with case kept, anything else 'N'.
pub fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'a' => b't',
            b'C' => b'G',
            b'c' => b'g',
            b'G' => b'C',
            b'g' => b'c',
            b'T' => b'A',
            b't' => b'a',
            _ => b'N',
        })
        .collect()
}
fn pct(p: f64, tot: f64) -> f64 {
    100.0 * p / tot
}
/// std::string::substr(pos, n): n < 0 stands for npos (the rest).
fn substr(v: &[u8], pos: i32, n: i32) -> Vec<u8> {
    let pos = (pos.max(0) as usize).min(v.len());
    let end = if n < 0 { v.len() } else { (pos + n as usize).min(v.len()) };
    v[pos..end].to_vec()
}

// ---------------------------------------------------------------------------------------------------------------- KSW2

fn ksw_has_avx2() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

/// One cell of ksw_extz2_sse's left-aligned recurrence (the SSE4.1 path, element by element): target / query codes,
/// x, v of (r-1, t-1), u, y of (r-1, t) updated in place, x, v of (r, t) written, the backtrack byte written.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn ksw_cell(sq: u8, sr: u8, xt1: i8, vt1: i8, u: &mut i8, y: &mut i8, xo: &mut i8, vo: &mut i8, po: &mut u8) {
    const Q: i8 = 40;
    const QE2: i8 = 82; // (q + e) * 2
    const MAX_SC: u8 = 87; // match + (q + e) * 2
    let s: i8 = if sq == 4 || sr == 4 {
        0
    } else if sq == sr {
        MATCH as i8
    } else {
        MISMATCH as i8
    };
    let z0 = s.wrapping_add(QE2);
    let a = xt1.wrapping_add(vt1);
    let ut = *u;
    let b = y.wrapping_add(ut);
    let mut d: u8 = (a > z0) as u8;
    let z1 = z0.max(a);
    d = if b > z1 { 2 } else { d };
    let z = ((z1 as u8).max(b as u8)).min(MAX_SC) as i8;
    *u = z.wrapping_sub(vt1);
    *vo = z.wrapping_sub(ut);
    let z = z.wrapping_sub(Q);
    let a = a.wrapping_sub(z);
    let b = b.wrapping_sub(z);
    *xo = if a > 0 { a } else { 0 };
    *y = if b > 0 { b } else { 0 };
    *po = d | if a > 0 { 0x08 } else { 0 } | if b > 0 { 0x10 } else { 0 };
}

/// The cells of one anti-diagonal after its first: no dependency between cells, so the loop vectorizes.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn ksw_row(tg: &[u8], qq: &[u8], xs: &[i8], vs: &[i8], u: &mut [i8], y: &mut [i8], xo: &mut [i8], vo: &mut [i8], po: &mut [u8]) {
    let n = tg.len();
    let (qq, xs, vs, u, y, xo, vo, po) = (&qq[..n], &xs[..n], &vs[..n], &mut u[..n], &mut y[..n], &mut xo[..n], &mut vo[..n], &mut po[..n]);
    for k in 0..n {
        ksw_cell(tg[k], qq[k], xs[k], vs[k], &mut u[k], &mut y[k], &mut xo[k], &mut vo[k], &mut po[k]);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn ksw_row_avx2(tg: &[u8], qq: &[u8], xs: &[i8], vs: &[i8], u: &mut [i8], y: &mut [i8], xo: &mut [i8], vo: &mut [i8], po: &mut [u8]) {
    ksw_row(tg, qq, xs, vs, u, y, xo, vo, po)
}
#[cfg(not(target_arch = "x86_64"))]
#[allow(clippy::too_many_arguments)]
unsafe fn ksw_row_avx2(tg: &[u8], qq: &[u8], xs: &[i8], vs: &[i8], u: &mut [i8], y: &mut [i8], xo: &mut [i8], vo: &mut [i8], po: &mut [u8]) {
    ksw_row(tg, qq, xs, vs, u, y, xo, vo, po)
}

/// ksw_extz2_sse(km, qlen, query, tlen, target, 5, mat, 40, 1, -1, -1, 0, &ez) of SEDEF's align_helper: global alignment,
/// match 5, mismatch -4, code 4 a wildcard scoring 0, gap q + k*e = 40 + k, no band, left-aligned gaps. Returns KSW ops
/// (0 M, 1 I = query only, 2 D = target only), in order.
pub fn ksw_global(query: &[u8], target: &[u8]) -> Vec<(u8, i32)> {
    let (qlen, tlen) = (query.len(), target.len());
    if qlen == 0 || tlen == 0 {
        return Vec::new();
    }
    let q = 40i8;
    // u, y are read and written at the same t; x, v of diagonal r-1 at t-1, so they are double-buffered (xp, vp)
    let (mut u, mut y) = (vec![0i8; tlen], vec![0i8; tlen]);
    let (mut xp, mut vp, mut xn, mut vn) = (vec![0i8; tlen], vec![0i8; tlen], vec![0i8; tlen], vec![0i8; tlen]);
    let qr: Vec<u8> = query.iter().rev().copied().collect(); // qr[qlen - 1 - r + t] = query[r - t]
    let nr = qlen + tlen - 1;
    let mut off = vec![0usize; nr];
    let mut off_end = vec![0usize; nr];
    let mut row_at = vec![0usize; nr + 1];
    // cells of diagonal r: target index t in [st0, en0], query index r - t
    let mut total = 0usize;
    for r in 0..nr {
        let st0 = r.saturating_sub(qlen - 1);
        let en0 = r.min(tlen - 1);
        off[r] = st0;
        off_end[r] = en0;
        row_at[r] = total;
        total += en0 + 1 - st0;
    }
    row_at[nr] = total;
    let mut p = vec![0u8; total];
    let avx2 = ksw_has_avx2();
    for r in 0..nr {
        let (st0, en0) = (off[r], off_end[r]);
        if en0 == r {
            y[r] = 0;
            u[r] = if r > 0 { q } else { 0 };
        }
        let pr = &mut p[row_at[r]..row_at[r + 1]];
        let qbase = qlen - 1 - r; // qr index of t = 0 (as isize arithmetic: qbase + t >= 0 for t >= st0)
        // the first cell's (r-1, t-1) values: the matrix edge, or x, v of the previous diagonal
        let (x1, v1) = if st0 == 0 { (0i8, if r > 0 { q } else { 0 }) } else { (xp[st0 - 1], vp[st0 - 1]) };
        let n = en0 + 1 - st0;
        let qs = (qbase as isize + st0 as isize) as usize;
        ksw_cell(target[st0], qr[qs], x1, v1, &mut u[st0], &mut y[st0], &mut xn[st0], &mut vn[st0], &mut pr[0]);
        if n > 1 {
            let a = st0 + 1;
            let (tg, qq) = (&target[a..=en0], &qr[qs + 1..qs + n]);
            let (xs, vs) = (&xp[a - 1..en0], &vp[a - 1..en0]);
            let (uu, yy) = (&mut u[a..=en0], &mut y[a..=en0]);
            let (xx, vv) = (&mut xn[a..=en0], &mut vn[a..=en0]);
            if avx2 {
                // SAFETY: AVX2 checked at run time
                unsafe { ksw_row_avx2(tg, qq, xs, vs, uu, yy, xx, vv, &mut pr[1..]) }
            } else {
                ksw_row(tg, qq, xs, vs, uu, yy, xx, vv, &mut pr[1..]);
            }
        }
        std::mem::swap(&mut xp, &mut xn);
        std::mem::swap(&mut vp, &mut vn);
    }
    // ksw_backtrack(is_rot = 1, is_rev = 0, with_N = 0) from (tlen - 1, qlen - 1)
    let mut cig: Vec<(u8, i32)> = Vec::new();
    let push = |op: u8, len: i32, cig: &mut Vec<(u8, i32)>| match cig.last_mut() {
        Some(l) if l.0 == op => l.1 += len,
        _ => cig.push((op, len)),
    };
    let (mut i, mut j, mut state) = (tlen as i64 - 1, qlen as i64 - 1, 0u8);
    while i >= 0 && j >= 0 {
        let r = (i + j) as usize;
        let mut force: i32 = -1;
        if (i as usize) < off[r] {
            force = 2;
        }
        if (i as usize) > off_end[r] {
            force = 1;
        }
        let tmp = if force < 0 { p[row_at[r] + i as usize - off[r]] } else { 0 };
        if state == 0 {
            state = tmp & 7;
        } else if (tmp >> (state + 2)) & 1 == 0 {
            state = 0;
        }
        if state == 0 {
            state = tmp & 7;
        }
        if force >= 0 {
            state = force as u8;
        }
        if state == 0 {
            push(0, 1, &mut cig);
            i -= 1;
            j -= 1;
        } else if state == 1 || state == 3 {
            push(2, 1, &mut cig);
            i -= 1;
        } else {
            push(1, 1, &mut cig);
            j -= 1;
        }
    }
    if i >= 0 {
        push(2, (i + 1) as i32, &mut cig);
    }
    if j >= 0 {
        push(1, (j + 1) as i32, &mut cig);
    }
    cig.reverse();
    cig
}

/// align.cc align_helper: KSW2 in 60 kb steps taken at the same offset of both sequences (SEDEF: the longer one's tail past
/// the shorter one's last step is left out), ops as SEDEF names them ("MDI"[op]).
fn align_helper(qseq: &[u8], tseq: &[u8]) -> Cigar {
    let mut cigar = Cigar::new();
    let n = tseq.len().min(qseq.len());
    let mut sp = 0usize;
    while sp < n {
        let ql = KSW_STEP.min(qseq.len() - sp);
        let tl = KSW_STEP.min(tseq.len() - sp);
        for (op, len) in ksw_global(&qseq[sp..sp + ql], &tseq[sp..sp + tl]) {
            cigar.push_back((b"MDI"[op as usize], len));
        }
        sp += KSW_STEP;
    }
    cigar
}

// ----------------------------------------------------------------------------------------------------------- Alignment

#[derive(Clone, Default)]
pub struct Aln {
    pub start_a: i32,
    pub end_a: i32,
    pub start_b: i32,
    pub end_b: i32,
    a: Vec<u8>,
    b: Vec<u8>,
    align_a: Vec<u8>,
    align_b: Vec<u8>,
    alignment: Vec<u8>,
    cigar: Cigar,
    gaps: i32,
    gap_bases: i32,
    mismatches: i32,
    matches: i32,
}

impl Aln {
    pub fn span(&self) -> i32 {
        self.alignment.len() as i32
    }
    fn gap_error(&self) -> f64 {
        pct(self.gap_bases as f64, (self.matches + self.gap_bases + self.mismatches) as f64)
    }
    fn mismatch_error(&self) -> f64 {
        pct(self.mismatches as f64, (self.matches + self.gap_bases + self.mismatches) as f64)
    }
    fn total_error(&self) -> f64 {
        self.mismatch_error() + self.gap_error()
    }
    pub fn cigar_string(&self) -> String {
        let mut s = String::new();
        for &(op, n) in &self.cigar {
            if n != 0 {
                s.push_str(&n.to_string());
                s.push(op as char);
            }
        }
        s
    }

    /// Alignment(fa, fb): KSW2 global alignment of two strings.
    fn pair(fa: &[u8], fb: &[u8]) -> Aln {
        let xa: Vec<u8> = fa.iter().map(|&c| align_dna(c)).collect();
        let xb: Vec<u8> = fb.iter().map(|&c| align_dna(c)).collect();
        let mut al = Aln {
            end_a: fa.len() as i32,
            end_b: fb.len() as i32,
            a: fa.to_vec(),
            b: fb.to_vec(),
            cigar: align_helper(&xa, &xb),
            ..Default::default()
        };
        al.populate();
        al
    }

    /// Alignment(fa, fb, cigar): a CIGAR string over two strings (';' skipped).
    pub fn from_cigar(fa: &[u8], fb: &[u8], cigar_str: &[u8]) -> Aln {
        let mut cigar = Cigar::new();
        let mut num = 0i32;
        for &c in cigar_str {
            if c.is_ascii_digit() {
                num = 10 * num + (c - b'0') as i32;
            } else if c == b';' {
                continue;
            } else {
                cigar.push_back((c, num));
                num = 0;
            }
        }
        let mut al =
            Aln { end_a: fa.len() as i32, end_b: fb.len() as i32, a: fa.to_vec(), b: fb.to_vec(), cigar, ..Default::default() };
        al.populate();
        al
    }

    /// The fill between two consecutive pieces (align.cc, three copies of the same block).
    fn gap_fill(&mut self, qstr: &[u8], rstr: &[u8], qpe: i32, rpe: i32, qgap: i32, rgap: i32) {
        if qgap != 0 && rgap != 0 {
            if qgap <= 1000 && rgap <= 1000 {
                let gap = Aln::pair(&substr(qstr, qpe, qgap), &substr(rstr, rpe, rgap));
                self.append_cigar(&gap.cigar);
            } else {
                // SEDEF: `ma2.total_error() < ma2.total_error() ? ma2 : ma1` always takes ma1, so ma2 is not computed
                let (ma, mi) = (qgap.max(rgap), qgap.min(rgap));
                let mut ma1 = Aln::pair(&substr(qstr, qpe, mi), &substr(rstr, rpe, mi));
                ma1.cigar.push_back((if qgap == mi { b'I' } else { b'D' }, ma - mi));
                self.append_cigar(&ma1.cigar);
            }
        } else if qgap != 0 {
            self.append_cigar(&Cigar::from([(b'D', qgap)]));
        } else if rgap != 0 {
            self.append_cigar(&Cigar::from([(b'I', rgap)]));
        }
    }

    /// Alignment(qstr, rstr, guide hits, side): the guide's alignments joined, then up to `side` bases aligned at each end
    /// and trimmed back to their best-scoring part.
    fn from_hits(qstr: &[u8], rstr: &[u8], guide: &[Hit], side: i32) -> Aln {
        let mut s = guide[0].aln.clone();
        for w in 1..guide.len() {
            let (prev, cur) = (&guide[w - 1], &guide[w]);
            let (qs, qe, qpe) = (cur.qs, cur.qe, prev.qe);
            let (rs, re, rpe) = (cur.rs, cur.re, prev.re);
            s.end_a = qe;
            s.end_b = re;
            s.a.extend_from_slice(&substr(qstr, qpe, qe - qpe));
            s.b.extend_from_slice(&substr(rstr, rpe, re - rpe));
            s.gap_fill(qstr, rstr, qpe, rpe, qs - qpe, rs - rpe);
            let c = cur.aln.cigar.clone();
            s.append_cigar(&c);
        }
        let (mut qlo, mut qhi, mut rlo, mut rhi) = (s.start_a, s.end_a, s.start_b, s.end_b);
        if side != 0 {
            let mut qlo_n = (qlo - side).max(0);
            let mut rlo_n = (rlo - side).max(0);
            if qlo - qlo_n != 0 && rlo - rlo_n != 0 {
                let mut gap = Aln::pair(&substr(qstr, qlo_n, qlo - qlo_n), &substr(rstr, rlo_n, rlo - rlo_n));
                gap.trim_front();
                qlo_n = qlo - (gap.end_a - gap.start_a);
                rlo_n = rlo - (gap.end_b - gap.start_b);
                s.prepend_cigar(&gap.cigar);
                let mut na = substr(qstr, qlo_n, qlo - qlo_n);
                na.extend_from_slice(&s.a);
                s.a = na;
                let mut nb = substr(rstr, rlo_n, rlo - rlo_n);
                nb.extend_from_slice(&s.b);
                s.b = nb;
                qlo = qlo_n;
                rlo = rlo_n;
                s.start_a = qlo;
                s.start_b = rlo;
            }
            let mut qhi_n = (qhi + side).min(qstr.len() as i32);
            let mut rhi_n = (rhi + side).min(rstr.len() as i32);
            if qhi_n - qhi != 0 && rhi_n - rhi != 0 {
                let mut gap = Aln::pair(&substr(qstr, qhi, qhi_n - qhi), &substr(rstr, rhi, rhi_n - rhi));
                gap.trim_back();
                qhi_n = qhi + gap.end_a;
                rhi_n = rhi + gap.end_b;
                s.append_cigar(&gap.cigar);
                s.a.extend_from_slice(&substr(qstr, qhi, qhi_n - qhi));
                s.b.extend_from_slice(&substr(rstr, rhi, rhi_n - rhi));
                qhi = qhi_n;
                rhi = rhi_n;
                s.end_a = qhi;
                s.end_b = rhi;
            }
        }
        let _ = (qhi, rhi);
        s.populate();
        s
    }

    /// Alignment(qstr, rstr, anchors, chain): exact anchors joined by KSW2 fills.
    fn from_anchors(qstr: &[u8], rstr: &[u8], an: &[Anchor], idx: &[usize]) -> Aln {
        if idx.is_empty() {
            return Aln::default();
        }
        let f = &an[idx[0]];
        let mut s = Aln {
            start_a: f.q,
            end_a: f.q + f.l,
            start_b: f.r,
            end_b: f.r + f.l,
            a: substr(qstr, f.q, f.l),
            b: substr(rstr, f.r, f.l),
            cigar: Cigar::from([(b'M', f.l)]),
            ..Default::default()
        };
        for w in 1..idx.len() {
            let (p, c) = (&an[idx[w - 1]], &an[idx[w]]);
            let (qs, qe, qpe) = (c.q, c.q + c.l, p.q + p.l);
            let (rs, re, rpe) = (c.r, c.r + c.l, p.r + p.l);
            s.end_a = qe;
            s.end_b = re;
            s.a.extend_from_slice(&substr(qstr, qpe, qe - qpe));
            s.b.extend_from_slice(&substr(rstr, rpe, re - rpe));
            s.gap_fill(qstr, rstr, qpe, rpe, qs - qpe, rs - rpe);
            s.append_cigar(&Cigar::from([(b'M', qe - qs)]));
        }
        s.populate();
        s
    }

    fn populate(&mut self) {
        let n: usize = self.cigar.iter().map(|c| c.1.max(0) as usize).sum();
        let (mut aa, mut ab, mut al) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
        let (mut ia, mut ib) = (0usize, 0usize);
        for &(op, len) in &self.cigar {
            for _ in 0..len.max(0) {
                let ca = self.a.get(ia).copied().unwrap_or(0);
                let cb = self.b.get(ib).copied().unwrap_or(0);
                al.push(if op == b'M' && ceq(ca, cb) { b'|' } else { b'*' });
                if op != b'D' {
                    ab.push(cb);
                    ib += 1;
                } else {
                    ab.push(b'-');
                }
                if op != b'I' {
                    aa.push(ca);
                    ia += 1;
                } else {
                    aa.push(b'-');
                }
            }
        }
        let (mut gaps, mut gap_bases, mut matches, mut mismatches) = (0, 0, 0, 0);
        for &(op, len) in &self.cigar {
            if op != b'M' {
                gaps += 1;
                gap_bases += len;
            }
        }
        for i in 0..al.len() {
            if aa[i] != b'-' && ab[i] != b'-' {
                if ceq(aa[i], ab[i]) {
                    matches += 1;
                } else {
                    mismatches += 1;
                }
            }
        }
        self.align_a = aa;
        self.align_b = ab;
        self.alignment = al;
        self.gaps = gaps;
        self.gap_bases = gap_bases;
        self.matches = matches;
        self.mismatches = mismatches;
    }

    /// trim_front: drop the prefix before the best-scoring suffix.
    fn trim_front(&mut self) {
        let len = self.alignment.len();
        let (mut max_score, mut max_i, mut score) = (0i32, self.a.len() as i64, 0i32);
        for i in (0..len).rev() {
            if self.alignment[i] == b'|' {
                score += MATCH;
            } else if self.align_a[i] != b'-' && self.align_b[i] != b'-' {
                score += MISMATCH;
            } else {
                if i == len - 1
                    || (self.align_a[i] == b'-' && self.align_a[i + 1] != b'-')
                    || (self.align_b[i] == b'-' && self.align_b[i + 1] != b'-')
                {
                    score += GAP_OPEN;
                }
                score += GAP_EXTEND;
            }
            if score >= max_score {
                max_score = score;
                max_i = i as i64;
            }
        }
        // SEDEF: the "nothing kept" sentinel is a.size(), an alignment column index
        if max_i == self.a.len() as i64 {
            self.a.clear();
            self.b.clear();
            self.start_a = self.end_a;
            self.start_b = self.end_b;
            self.cigar.clear();
            return;
        }
        let max_i = max_i as i32;
        let mut cur_len = 0;
        for ci in 0..self.cigar.len() {
            let (op, n) = self.cigar[ci];
            if n + cur_len > max_i {
                let need = max_i - cur_len;
                self.cigar[ci].1 -= need;
                for _ in 0..ci {
                    self.cigar.pop_front();
                }
                self.start_a += need;
                self.start_b += need;
                break;
            }
            cur_len += n;
            match op {
                b'M' => {
                    self.start_a += n;
                    self.start_b += n;
                }
                b'I' => self.start_b += n,
                _ => self.start_a += n,
            }
        }
        self.a = substr(&self.a, self.start_a, self.end_a - self.start_a);
        self.b = substr(&self.b, self.start_b, self.end_b - self.start_b);
        self.populate();
    }

    /// trim_back: drop the suffix after the best-scoring prefix.
    fn trim_back(&mut self) {
        let len = self.alignment.len();
        let (mut max_score, mut max_i, mut score) = (0i32, -1i32, 0i32);
        for i in 0..len {
            if self.alignment[i] == b'|' {
                score += MATCH;
            } else if self.align_a[i] != b'-' && self.align_b[i] != b'-' {
                score += MISMATCH;
            } else {
                if i == 0
                    || (self.align_a[i] == b'-' && self.align_a[i - 1] != b'-')
                    || (self.align_b[i] == b'-' && self.align_b[i - 1] != b'-')
                {
                    score += GAP_OPEN;
                }
                score += GAP_EXTEND;
            }
            if score >= max_score {
                max_score = score;
                max_i = i as i32;
            }
        }
        if max_i == -1 {
            self.a.clear();
            self.b.clear();
            self.end_a = self.start_a;
            self.end_b = self.start_b;
            self.cigar.clear();
            return;
        }
        let max_i = max_i + 1;
        self.end_a = self.start_a;
        self.end_b = self.start_b;
        let mut cur_len = 0;
        for ci in 0..self.cigar.len() {
            let (op, n) = self.cigar[ci];
            if n + cur_len >= max_i {
                let need = max_i - cur_len;
                self.cigar[ci].1 = need;
                while self.cigar.len() - 1 > ci {
                    self.cigar.pop_back();
                }
                self.end_a += need;
                self.end_b += need;
                break;
            }
            cur_len += n;
            match op {
                b'M' => {
                    self.end_a += n;
                    self.end_b += n;
                }
                b'I' => self.end_b += n,
                _ => self.end_a += n,
            }
        }
        self.a = substr(&self.a, self.start_a, self.end_a - self.start_a);
        self.b = substr(&self.b, self.start_b, self.end_b - self.start_b);
        self.populate();
    }

    fn prepend_cigar(&mut self, app: &Cigar) {
        let Some(&last) = app.back() else { return };
        if !self.cigar.is_empty() && self.cigar[0].0 == last.0 {
            self.cigar[0].1 += last.1;
            for &c in app.iter().take(app.len() - 1).rev() {
                self.cigar.push_front(c);
            }
        } else {
            for &c in app.iter().rev() {
                self.cigar.push_front(c);
            }
        }
    }

    fn append_cigar(&mut self, app: &Cigar) {
        let Some(&first) = app.front() else { return };
        match self.cigar.back_mut() {
            Some(l) if l.0 == first.0 => {
                l.1 += first.1;
                self.cigar.extend(app.iter().skip(1).copied());
            }
            _ => self.cigar.extend(app.iter().copied()),
        }
    }

    fn cigar_from_alignment(&mut self) {
        self.cigar.clear();
        let (mut sz, mut op) = (0i32, 0u8);
        for i in 0..self.alignment.len() {
            let top = if self.align_a[i] == b'-' {
                b'I'
            } else if self.align_b[i] == b'-' {
                b'D'
            } else {
                b'M'
            };
            if op != top {
                if op != 0 {
                    self.cigar.push_back((op, sz));
                }
                op = top;
                sz = 0;
            }
            sz += 1;
        }
        self.cigar.push_back((op, sz)); // SEDEF: (0, 0) when the alignment is empty
    }

    /// merge(cur): join an overlapping following alignment (refine.cc), trimming the overlap off both.
    fn merge(&mut self, cur: &mut Aln, qstr: &[u8], rstr: &[u8]) {
        let cut_back = |s: &mut Aln, trim: i32, by_a: bool| {
            let (mut q, mut r) = (0i32, 0i32);
            let mut i = s.alignment.len() as i64 - 1;
            while i >= 0 && (if by_a { q } else { r }) < trim {
                if s.align_a[i as usize] != b'-' {
                    q += 1;
                }
                if s.align_b[i as usize] != b'-' {
                    r += 1;
                }
                i -= 1;
            }
            let keep = (i + 1) as usize;
            s.align_a.truncate(keep);
            s.alignment.truncate(keep);
            s.align_b.truncate(keep);
            s.end_a = s.start_a + s.a.len() as i32 - q;
            s.end_b = s.start_b + s.b.len() as i32 - r;
            let (na, nb) = ((s.a.len() as i32 - q).max(0) as usize, (s.b.len() as i32 - r).max(0) as usize);
            s.a.truncate(na);
            s.b.truncate(nb);
        };
        let cut_front = |c: &mut Aln, trim: i32, by_a: bool| {
            let (mut q, mut r, mut i) = (0i32, 0i32, 0usize);
            while i < c.alignment.len() && (if by_a { q } else { r }) < trim {
                if c.align_a[i] != b'-' {
                    q += 1;
                }
                if c.align_b[i] != b'-' {
                    r += 1;
                }
                i += 1;
            }
            c.align_a.drain(..i);
            c.alignment.drain(..i);
            c.align_b.drain(..i);
            c.start_a += q;
            c.start_b += r;
            c.a = substr(&c.a, q, -1);
            c.b = substr(&c.b, r, -1);
        };
        let trim = self.end_a - cur.start_a;
        cut_back(self, trim, true);
        cut_front(cur, trim, true);
        let trim = self.end_b - cur.start_b;
        cut_back(self, trim, false);
        cut_front(cur, trim, false);
        self.cigar_from_alignment();
        cur.cigar_from_alignment();
        let (qgap, rgap) = (cur.start_a - self.end_a, cur.start_b - self.end_b);
        let (ea, eb) = (self.end_a, self.end_b);
        self.gap_fill(qstr, rstr, ea, eb, qgap, rgap);
        self.a.extend_from_slice(&substr(qstr, ea, qgap));
        self.a.extend_from_slice(&cur.a);
        self.b.extend_from_slice(&substr(rstr, eb, rgap));
        self.b.extend_from_slice(&cur.b);
        self.end_a = cur.end_a;
        self.end_b = cur.end_b;
        let c = cur.cigar.clone();
        self.append_cigar(&c);
        self.populate();
    }
}

// ----------------------------------------------------------------------------------------------------------------- Hit

/// A pair of spans; the query is always forward, `r_rc` marks the reference copy as reverse-complemented.
#[derive(Clone, Default)]
pub struct Hit {
    pub qname: Arc<str>,
    pub rname: Arc<str>,
    pub r_rc: bool,
    pub qs: i32,
    pub qe: i32,
    pub rs: i32,
    pub re: i32,
    pub aln: Aln,
}

impl Hit {
    fn extend(&mut self, factor: f64, max_extend: i32) {
        let w = (self.qe - self.qs).max(self.re - self.rs);
        let w = max_extend.min((factor * w as f64) as i32);
        self.qs = (self.qs - w).max(0);
        self.qe += w;
        self.rs = (self.rs - w).max(0);
        self.re += w;
    }
    fn update_from_alignment(&mut self) {
        self.qs = self.aln.start_a;
        self.qe = self.aln.end_a;
        self.rs = self.aln.start_b;
        self.re = self.aln.end_b;
    }
    fn same_chr(&self) -> bool {
        self.qname == self.rname && !self.r_rc
    }
}

/// merge.cc merge(): seed pairs within `merge_dist` on both copies joined into windows.
pub fn merge(hits: &mut [Hit], merge_dist: i32) -> Vec<Hit> {
    for h in hits.iter_mut() {
        if (&*h.qname, h.qs, h.qe) > (&*h.rname, h.rs, h.re) {
            std::mem::swap(&mut h.qname, &mut h.rname);
            std::mem::swap(&mut h.qs, &mut h.rs);
            std::mem::swap(&mut h.qe, &mut h.re);
        }
    }
    // SEDEF: std::sort on (strand, names, starts); ties are broken here by the ends (libstdc++ leaves them unspecified)
    hits.sort_by(|a, b| {
        (a.r_rc, &*a.qname, &*a.rname, a.qs, a.rs, a.qe, a.re).cmp(&(b.r_rc, &*b.qname, &*b.rname, b.qs, b.rs, b.qe, b.re))
    });
    let mut results = Vec::new();
    // multimap<int, Hit> keyed by ref end: equal keys in insertion order
    let mut windows: BTreeMap<(i32, u64), Hit> = BTreeMap::new();
    let mut seq = 0u64;
    let mut prev: Option<Hit> = None;
    for k in 0..hits.len() {
        let mut rec = hits[k].clone();
        if rec.qname == rec.rname && rec.qs == rec.rs && rec.qe == rec.re && !rec.r_rc {
            continue;
        }
        let new_window = match &prev {
            None => true,
            Some(p) => p.qe + merge_dist < rec.qs || p.qname != rec.qname || p.rname != rec.rname || p.r_rc != rec.r_rc,
        };
        if new_window {
            results.extend(std::mem::take(&mut windows).into_values());
            windows.insert((rec.re, seq), rec.clone());
            seq += 1;
        } else {
            let mut need_update = true;
            while need_update {
                need_update = false;
                let keys: Vec<(i32, u64)> = windows.range((rec.rs - merge_dist, 0)..).map(|(k, _)| *k).collect();
                for key in keys {
                    let w = &windows[&key];
                    if w.qe + merge_dist < rec.qs || w.re < rec.rs - merge_dist || w.rs > rec.re + merge_dist {
                        continue;
                    }
                    need_update = true;
                    rec.qe = rec.qe.max(w.qe);
                    rec.re = rec.re.max(w.re);
                    rec.qs = rec.qs.min(w.qs);
                    rec.rs = rec.rs.min(w.rs);
                    windows.remove(&key);
                }
            }
            windows.insert((rec.re, seq), rec.clone());
            seq += 1;
        }
        if let Some(p) = &prev {
            rec.qe = rec.qe.max(p.qe);
        }
        prev = Some(rec);
    }
    results.extend(windows.into_values());
    results
}

// -------------------------------------------------------------------------------------------------- anchors and chains

#[derive(Clone, Copy)]
struct Anchor {
    q: i32,
    r: i32,
    l: i32,
    has_u: i32,
}

/// chain.cc generate_anchors: maximal exact matches of >= k bases along each diagonal, k-mers in >= 1000 places skipped.
fn generate_anchors(query: &[u8], rf: &[u8], orig: &Hit, k: usize) -> Vec<Anchor> {
    let mask: u32 = (1u32 << (2 * k)) - 1;
    let ki = k as i64;
    let mut hashes: Vec<(u32, u32)> = Vec::with_capacity(rf.len());
    let (mut last_n, mut h) = (-ki, 0u32);
    for (i, &c) in rf.iter().enumerate() {
        let i = i as i64;
        if upper(c) == b'N' {
            last_n = i;
        }
        h = ((h << 2) | hash_dna(c)) & mask;
        if i < ki - 1 || last_n >= i - ki + 1 {
            continue;
        }
        hashes.push((h, (i - ki + 1) as u32));
    }
    hashes.sort_unstable();
    // each k-mer's run of places in `hashes` (positions ascending, the order of SEDEF's per-hash lists)
    let mut runs: rustc_hash::FxHashMap<u32, (u32, u32)> = rustc_hash::FxHashMap::default();
    runs.reserve(hashes.len() / 2);
    let mut i0 = 0usize;
    while i0 < hashes.len() {
        let mut i1 = i0 + 1;
        while i1 < hashes.len() && hashes[i1].0 == hashes[i0].0 {
            i1 += 1;
        }
        runs.insert(hashes[i0].0, (i0 as u32, i1 as u32));
        i0 = i1;
    }
    let find = |h: u32| -> &[(u32, u32)] {
        match runs.get(&h) {
            Some(&(a, b)) => &hashes[a as usize..b as usize],
            None => &[],
        }
    };
    let same_chr = orig.same_chr();
    let off = query.len() as i64;
    let mut slide = vec![-1i32; query.len() + rf.len()]; // SEDEF: vector<int>
    let mut anchors = Vec::new();
    let (mut last_n, mut h) = (-ki, 0u32);
    for (i, &c) in query.iter().enumerate() {
        let i = i as i64;
        if upper(c) == b'N' {
            last_n = i;
        }
        h = ((h << 2) | hash_dna(c)) & mask;
        if i < ki - 1 || last_n >= i - ki + 1 {
            continue;
        }
        let places = find(h);
        if places.is_empty() || places.len() >= 1000 {
            continue;
        }
        let q = i - ki + 1;
        for &(_, r) in places {
            let r = r as i64;
            if same_chr && (orig.rs as i64 + r - (orig.qs as i64 + q)).abs() <= ki {
                continue;
            }
            let d = (off + r - q) as usize;
            if q >= slide[d] as i64 {
                let (mut has_u, mut len) = (0i32, 0i64);
                while ((q + len) as usize) < query.len() && ((r + len) as usize) < rf.len() {
                    let (a, b) = (query[(q + len) as usize], rf[(r + len) as usize]);
                    if upper(a) == b'N' || upper(b) == b'N' || upper(a) != upper(b) {
                        break;
                    }
                    // SEDEF: `bool has_u; has_u += ...` saturates at 1 (any uppercase base), it is no count
                    has_u |= (a.is_ascii_uppercase() || b.is_ascii_uppercase()) as i32;
                    len += 1;
                }
                if len >= ki {
                    anchors.push(Anchor { q: q as i32, r: r as i32, l: len as i32, has_u });
                    slide[d] = (q + len) as i32;
                }
            }
        }
    }
    anchors
}

#[derive(Clone, Copy)]
struct Coor {
    x: (i32, i32),
    score: i32,
    pos: i32,
}

#[derive(Clone, Copy)]
struct Point {
    p: i32,
    a: i32,
    h: (i32, i32),
}

/// segment.tpp SegmentTree<Coor>: a max tree over the anchors' end points, with SEDEF's tie order.
struct Seg {
    tree: Vec<Point>,
}

impl Seg {
    fn new(ys: &mut [Coor]) -> Seg {
        ys.sort_by(|a, b| a.x.cmp(&b.x));
        let n = ys.len();
        let size = if n <= 1 { 1 } else { 1usize << (usize::BITS - (n - 1).leading_zeros()) };
        let mut s = Seg { tree: vec![Point { p: -1, a: -1, h: (0, 0) }; size << 1] };
        let mut ti = 0usize;
        s.init(0, 0, n, &mut ti, ys);
        s
    }
    fn init(&mut self, i: usize, st: usize, e: usize, ti: &mut usize, ys: &mut [Coor]) -> i64 {
        if i >= self.tree.len() {
            return -1;
        }
        if st + 1 == e {
            self.tree[i] = Point { p: -1, a: *ti as i32, h: ys[*ti].x };
            ys[*ti].score = SEG_MIN;
            *ti += 1;
            return i as i64;
        }
        let bnd = (st + e + 1) / 2;
        let a = self.init(2 * i + 1, st, bnd, ti, ys);
        let b = self.init(2 * i + 2, bnd, e, ti, ys);
        let hi = 2 * i + 1 + (2 * i + 2 < self.tree.len()) as usize;
        let h = self.tree.get(hi).map(|t| t.h).unwrap_or((0, 0));
        self.tree[i] = Point { p: -1, a: -1, h };
        a.max(i as i64).max(b)
    }
    fn rmq_at(&self, p: (i32, i32), q: (i32, i32), i: usize, ys: &[Coor]) -> i64 {
        if i >= self.tree.len() {
            return -1;
        }
        let t = self.tree[i];
        if t.a != -1 {
            let x = ys[t.a as usize].x;
            return if p <= x && x <= q { i as i64 } else { -1 };
        }
        if t.p == -1 {
            return -1;
        }
        let x = ys[self.tree[t.p as usize].a as usize].x;
        if p <= x && x <= q {
            return t.p as i64;
        }
        let lh = self.tree[2 * i + 1].h;
        if q <= lh {
            self.rmq_at(p, q, 2 * i + 1, ys)
        } else if p > lh {
            self.rmq_at(p, q, 2 * i + 2, ys)
        } else {
            let m1 = self.rmq_at(p, q, 2 * i + 1, ys);
            let m2 = self.rmq_at(p, q, 2 * i + 2, ys);
            if m1 == -1 {
                return m2;
            }
            if m2 == -1 {
                return m1;
            }
            let s1 = ys[self.tree[m1 as usize].a as usize].score;
            let s2 = ys[self.tree[m2 as usize].a as usize].score;
            if s1 >= s2 {
                m1
            } else {
                m2
            }
        }
    }
    /// Index into ys of the best active end in [p, q], or -1.
    fn rmq(&self, p: (i32, i32), q: (i32, i32), ys: &[Coor]) -> i64 {
        let i = self.rmq_at(p, q, 0, ys);
        if i == -1 {
            -1
        } else {
            self.tree[i as usize].a as i64
        }
    }
    fn leaf_of(&self, q: (i32, i32), ys: &[Coor]) -> usize {
        let mut leaf = 0usize;
        while leaf < self.tree.len() && (self.tree[leaf].a == -1 || q != ys[self.tree[leaf].a as usize].x) {
            leaf = 2 * leaf + 1 + (q > self.tree[2 * leaf + 1].h) as usize;
        }
        leaf
    }
    fn activate(&mut self, q: (i32, i32), score: i32, ys: &mut [Coor]) {
        let mut leaf = self.leaf_of(q, ys) as i32;
        ys[self.tree[leaf as usize].a as usize].score = score;
        let mut i = 0usize;
        while i < self.tree.len() {
            let tp = self.tree[i].p;
            if tp == -1
                || ys[self.tree[leaf as usize].a as usize].score >= ys[self.tree[tp as usize].a as usize].score
            {
                std::mem::swap(&mut self.tree[i].p, &mut leaf);
            }
            if leaf == -1 {
                break;
            }
            if 2 * i + 1 >= self.tree.len() {
                break; // SEDEF asserts here; never reached on its data
            }
            let x = ys[self.tree[leaf as usize].a as usize].x;
            i = 2 * i + 1 + (x > self.tree[2 * i + 1].h) as usize;
        }
    }
    fn deactivate(&mut self, q: (i32, i32), ys: &mut [Coor]) {
        let mut leaf = self.leaf_of(q, ys) as i32;
        ys[self.tree[leaf as usize].a as usize].score = SEG_MIN;
        let mut i = 0usize;
        while i < self.tree.len() {
            if self.tree[i].p == -1 {
                break;
            } else if self.tree[i].p == leaf {
                if self.tree[i].a != -1 {
                    self.tree[i].p = -1;
                } else {
                    let (l, r) = (2 * i + 1, 2 * i + 2);
                    let score_of = |t: &Point, ys: &[Coor]| ys[self.tree[t.p as usize].a as usize].score;
                    if r < self.tree.len()
                        && self.tree[r].p != -1
                        && (self.tree[l].p == -1 || score_of(&self.tree[r], ys) > score_of(&self.tree[l], ys))
                    {
                        leaf = self.tree[r].p;
                        self.tree[i].p = leaf;
                        i = r;
                    } else {
                        leaf = self.tree[l].p;
                        self.tree[i].p = leaf;
                        i = l;
                    }
                }
            } else {
                if 2 * i + 1 >= self.tree.len() {
                    break; // SEDEF asserts here; never reached on its data
                }
                i = 2 * i + 1 + (q > self.tree[2 * i + 1].h) as usize;
            }
        }
    }
}

/// chain.cc chain_anchors: best chains of anchors with gaps <= MAX_CHAIN_GAP; returns the anchors of each chain
/// (last anchor first) and the chain bounds with their uppercase flag.
fn chain_anchors(anchors: &[Anchor]) -> (Vec<usize>, Vec<(usize, bool)>) {
    let n = anchors.len();
    if n == 0 {
        return (Vec::new(), vec![(0, false)]);
    }
    let mut xs: Vec<Coor> = Vec::with_capacity(2 * n);
    let mut ys: Vec<Coor> = Vec::with_capacity(n);
    let (mut max_q, mut max_r) = (0i32, 0i32);
    for (i, a) in anchors.iter().enumerate() {
        let ii = i as i32;
        xs.push(Coor { x: (a.q, ii), score: SEG_MIN, pos: ii });
        xs.push(Coor { x: (a.q + a.l, ii), score: SEG_MIN, pos: ii });
        ys.push(Coor { x: (a.r + a.l - 1, ii), score: SEG_MIN, pos: ii });
        max_q = max_q.max(a.q + a.l);
        max_r = max_r.max(a.r + a.l);
    }
    xs.sort_by(|a, b| a.x.cmp(&b.x));
    let mut tree = Seg::new(&mut ys);
    let mut prev = vec![-1i64; n];
    let mut dp: Vec<(i32, i32)> = (0..n).map(|i| (0, i as i32)).collect();
    let mut bound = 0usize;
    for xi in 0..xs.len() {
        let i = xs[xi].x.1 as usize;
        let a = anchors[i];
        if xs[xi].x.0 == a.q {
            while bound < xi {
                let t = xs[bound].x.1 as usize;
                let at = anchors[t];
                if xs[bound].x.0 == at.q + at.l {
                    if a.q - (at.q + at.l) <= MAX_CHAIN_GAP {
                        break;
                    }
                    tree.deactivate((at.r + at.l - 1, t as i32), &mut ys);
                }
                bound += 1;
            }
            let w = MATCH_CHAIN_SCORE * a.has_u + (MATCH_CHAIN_SCORE / 2) * (a.l - a.has_u);
            let j = tree.rmq((a.r - MAX_CHAIN_GAP, 0), (a.r - 1, n as i32), &ys);
            if j != -1 && ys[j as usize].score != SEG_MIN {
                let j = ys[j as usize].pos as usize;
                let p = anchors[j];
                let gap = (a.q - (p.q + p.l)) + (a.r - (p.r + p.l));
                if w + dp[j].0 - gap > 0 {
                    dp[i].0 = w + dp[j].0 - gap;
                    prev[i] = j as i64;
                } else {
                    dp[i].0 = w;
                }
            } else {
                dp[i].0 = w;
            }
        } else {
            let gap = (max_q + 1 - (a.q + a.l)) + (max_r + 1 - (a.r + a.l));
            tree.activate((a.r + a.l - 1, i as i32), dp[i].0 - gap, &mut ys);
        }
    }
    dp.sort_by(|a, b| b.cmp(a));
    let mut path = Vec::with_capacity(n);
    let mut bounds = vec![(0usize, false)];
    let mut used = vec![false; n];
    for &(_, m) in &dp {
        let mut maxi = m as i64;
        if used[maxi as usize] {
            continue;
        }
        let mut has_u = 0i64;
        while maxi != -1 && !used[maxi as usize] {
            path.push(maxi as usize);
            has_u += anchors[maxi as usize].has_u as i64;
            used[maxi as usize] = true;
            maxi = prev[maxi as usize];
        }
        bounds.push((path.len(), has_u != 0));
    }
    (path, bounds)
}

/// refine.cc refine_chains: the chains joined into SDs (gaps < 10 kb), each SD aligned from its parts and side-extended.
fn refine_chains(anchors: &mut Vec<Hit>, qseq: &[u8], rseq: &[u8], orig: &Hit) {
    anchors.sort_by(|a, b| (a.qs, a.qe, a.rs, a.re).cmp(&(b.qs, b.qe, b.rs, b.re)));
    let same_chr = orig.same_chr();
    let score: Vec<i32> = anchors
        .iter()
        .map(|a| {
            (REFINE_MATCH * a.aln.matches as f64
                - REFINE_MISMATCH * a.aln.mismatches as f64
                - REFINE_GAP * a.aln.gap_bases as f64) as i32
        })
        .collect();
    let n = anchors.len();
    let mut dp = vec![0i32; n];
    let mut prev = vec![-1i64; n];
    let mut maxes: Vec<(i32, usize)> = Vec::new();
    for ai in 0..n {
        if same_chr {
            let c = &anchors[ai];
            let qo = 0.max((orig.qs + c.qe).min(orig.rs + c.re) - (orig.qs + c.qs).max(orig.rs + c.rs));
            if (c.re - c.rs) - qo < REFINE_SIDE_ALIGN && (c.qe - c.qs) - qo < REFINE_SIDE_ALIGN {
                continue;
            }
        }
        dp[ai] = score[ai];
        for aj in (0..ai).rev() {
            let (c, p) = (&anchors[ai], &anchors[aj]);
            let cqs = c.qs.max(p.qe);
            let crs = c.rs.max(p.re);
            if p.qe >= c.qe || p.re >= c.re {
                continue;
            }
            if p.rs >= c.rs {
                continue;
            }
            let ma = (cqs - p.qe).max(crs - p.re);
            let mi = (cqs - p.qe).min(crs - p.re);
            if ma >= REFINE_MAX_GAP {
                continue;
            }
            if same_chr {
                let (qlo, qhi, rlo, rhi) = (p.qe, cqs, p.re, crs);
                let qo = 0.max((orig.qs + qhi).min(orig.rs + rhi) - (orig.qs + qlo).max(orig.rs + rlo));
                if qo >= 1 {
                    continue;
                }
            }
            let mis = (REFINE_MISMATCH * mi as f64) as i32;
            let gap = (REFINE_GAPOPEN + REFINE_GAP * (ma - mi) as f64) as i32;
            let sco = dp[aj] + score[ai] - mis - gap;
            if sco >= dp[ai] {
                dp[ai] = sco;
                prev[ai] = aj as i64;
            }
        }
        maxes.push((dp[ai], ai));
    }
    // set<pair<int,int>, greater>: descending, unique
    maxes.sort_by(|a, b| b.cmp(a));
    maxes.dedup();
    let mut used = vec![false; n];
    let mut hits: Vec<Hit> = Vec::new();
    for &(m, mi) in &maxes {
        if m == 0 {
            break;
        }
        let mut maxi = mi as i64;
        if used[maxi as usize] {
            continue;
        }
        let mut path: VecDeque<usize> = VecDeque::new();
        while maxi != -1 && !used[maxi as usize] {
            path.push_front(maxi as usize);
            used[maxi as usize] = true;
            maxi = prev[maxi as usize];
        }
        let (qlo, qhi) = (anchors[path[0]].qs, anchors[*path.back().unwrap()].qe);
        let (rlo, rhi) = (anchors[path[0]].rs, anchors[*path.back().unwrap()].re);
        let mut est = anchors[path[0]].aln.span();
        for i in 1..path.len() {
            est += anchors[path[i]].aln.span();
            est += (anchors[path[i]].qs - anchors[path[i - 1]].qe).max(anchors[path[i]].rs - anchors[path[i - 1]].re);
        }
        if est < REFINE_MIN_READ - REFINE_SIDE_ALIGN {
            continue;
        }
        let overlap = hits.iter().any(|h| {
            let qo = 0.max(qhi.min(h.qe) - qlo.max(h.qs));
            let ro = 0.max(rhi.min(h.re) - rlo.max(h.rs));
            qhi - qlo - qo < REFINE_SIDE_ALIGN && rhi - rlo - ro < REFINE_SIDE_ALIGN
        });
        if overlap {
            continue;
        }
        let mut hit = Hit { qs: qlo, qe: qhi, rs: rlo, re: rhi, ..Default::default() };
        let mut guide: Vec<Hit> = Vec::new();
        let mut pv = path[0];
        for pi in 1..path.len() {
            let cu = path[pi];
            if anchors[cu].qs < anchors[pv].qe || anchors[cu].rs < anchors[pv].re {
                let mut cur_aln = std::mem::take(&mut anchors[cu].aln);
                anchors[pv].aln.merge(&mut cur_aln, qseq, rseq);
                anchors[cu].aln = cur_aln;
                anchors[pv].update_from_alignment();
            } else {
                guide.push(anchors[pv].clone());
                pv = cu;
            }
        }
        guide.push(anchors[pv].clone());
        hit.aln = Aln::from_hits(qseq, rseq, &guide, REFINE_SIDE_ALIGN);
        hit.update_from_alignment();
        if hit.aln.span() >= REFINE_MIN_READ {
            hits.push(hit);
        }
    }
    *anchors = hits;
}

/// chain.cc fast_align: anchors -> chains -> aligned chains -> refined SDs, in the two strings' coordinates.
fn fast_align(query: &[u8], rf: &[u8], orig: &Hit, k: usize) -> Vec<Hit> {
    let anchors = generate_anchors(query, rf, orig, k);
    let (chain, bounds) = chain_anchors(&anchors);
    let mut hits: Vec<Hit> = Vec::new();
    let mut guides: Vec<Vec<usize>> = Vec::new();
    for bi in 1..bounds.len() {
        let has_u = bounds[bi].1;
        let (be, bs) = (bounds[bi].0, bounds[bi - 1].0);
        let (first, last) = (anchors[chain[be - 1]], anchors[chain[bs]]);
        let (qlo, qhi, rlo, rhi) = (first.q, last.q + last.l, first.r, last.r + last.l);
        let span = (rhi - rlo).max(qhi - qlo);
        if !(has_u && span >= MIN_UPPERCASE_MATCH) && !(span as f64 >= MIN_READ_SIZE as f64 * (1.0 - MAX_ERROR)) {
            continue;
        }
        guides.push((bs..be).rev().map(|i| chain[i]).collect());
        hits.push(Hit { qs: qlo, qe: qhi, rs: rlo, re: rhi, ..Default::default() });
    }
    for (h, g) in hits.iter_mut().zip(&guides) {
        h.aln = Aln::from_anchors(query, rf, &anchors, g);
        h.update_from_alignment();
    }
    refine_chains(&mut hits, query, rf, orig);
    hits
}

// -------------------------------------------------------------------------------------------------------------- stats

/// stats_main.cc subhit: columns [start, end) of an alignment as its own hit (SEDEF: the coordinates are taken before
/// the trims).
fn subhit(hin: &Hit, start: i32, end: i32) -> Option<Hit> {
    let end = end.min(hin.aln.alignment.len() as i32);
    if start >= end {
        return None;
    }
    let mut h = hin.clone();
    let (mut sa, mut la, mut sb, mut lb) = (0, 0, 0, 0);
    for i in 0..end as usize {
        if h.aln.align_a[i] != b'-' {
            if (i as i32) < start {
                sa += 1;
            } else {
                la += 1;
            }
        }
        if h.aln.align_b[i] != b'-' {
            if (i as i32) < start {
                sb += 1;
            } else {
                lb += 1;
            }
        }
    }
    let (s, e) = (start as usize, end as usize);
    h.aln.align_a = h.aln.align_a[s..e].to_vec();
    h.aln.alignment = h.aln.alignment[s..e].to_vec();
    h.aln.align_b = h.aln.align_b[s..e].to_vec();
    h.aln.a = substr(&h.aln.a, sa, la);
    h.aln.start_a = 0;
    h.aln.end_a = la;
    h.aln.b = substr(&h.aln.b, sb, lb);
    h.aln.start_b = 0;
    h.aln.end_b = lb;
    h.aln.cigar_from_alignment();
    h.aln.trim_back();
    h.aln.trim_front();
    h.qs += sa;
    h.qe = h.qs + la;
    if h.r_rc {
        h.rs = h.re - (lb + sb);
        h.re -= sb;
    } else {
        h.rs += sb;
        h.re = h.rs + lb;
    }
    Some(h)
}

/// stats_main.cc split_alignment: split at runs of >= 100 N in either copy (gap_split returns its input: SEDEF breaks out
/// of its loop).
fn split_alignment(h: &Hit) -> Vec<Hit> {
    let mut hits = Vec::new();
    let (mut prev_an, mut prev_bn, mut begin) = (0i32, 0i32, 0i32);
    let n = h.aln.alignment.len();
    for i in 0..n {
        let ii = i as i32;
        if upper(h.aln.align_a[i]) == b'N' {
            prev_an += 1;
        } else {
            if prev_an >= MIN_ALIGNMENT_GAP_SIZE {
                if let Some(s) = subhit(h, begin, ii - prev_an) {
                    hits.push(s);
                }
                begin = ii;
            }
            prev_an = 0;
        }
        if upper(h.aln.align_b[i]) == b'N' {
            prev_bn += 1;
        } else {
            if prev_bn >= MIN_ALIGNMENT_GAP_SIZE {
                if let Some(s) = subhit(h, begin, ii - prev_bn) {
                    hits.push(s);
                }
                begin = ii;
            }
            prev_bn = 0;
        }
    }
    if begin == 0 {
        hits.push(h.clone());
    } else if let Some(s) = subhit(h, begin, n as i32) {
        hits.push(s);
    }
    hits
}

/// printf("%g") of fmt 4's `{}` for a double.
fn fmt_g(x: f64) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan".into() } else { "nan".into() };
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf".into() } else { "inf".into() };
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    let sci = format!("{:.5e}", x);
    let (mant, exp) = sci.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if !(-4..6).contains(&exp) {
        format!("{}e{}{:02}", strip(mant), if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        strip(&format!("{:.*}", (5 - exp) as usize, x))
    }
}

/// stats_main.cc process: one aligned row -> its final rows (34 columns, SEDEF's text).
fn process(hs: &Hit, cigar: &[u8], genome: &Genome) -> Vec<String> {
    let mut hs = hs.clone();
    let fa = genome.get(&hs.qname, hs.qs, &mut hs.qe);
    let mut fb = genome.get(&hs.rname, hs.rs, &mut hs.re);
    if hs.r_rc {
        fb = rc(&fb);
    }
    hs.aln = Aln::from_cigar(&fa, &fb, cigar);
    let mut out = Vec::new();
    for h in split_alignment(&hs) {
        if h.aln.alignment.len() < 900 {
            continue;
        }
        let al = &h.aln;
        let len = al.span();
        let (mut indel_a, mut indel_b, mut align_b, mut match_b, mut mismatch_b) = (0, 0, 0, 0, 0);
        let (mut ts, mut tv, mut up_a, mut up_b, mut up_m) = (0, 0, 0, 0, 0);
        for i in 0..len as usize {
            let (ra, rb) = (al.align_a[i], al.align_b[i]);
            let (a, b) = (upper(ra), upper(rb));
            indel_a += (a == b'-') as i32;
            indel_b += (b == b'-') as i32;
            match_b += (a != b'-' && a == b) as i32;
            up_a += (ra != b'-' && upper(ra) != b'N' && ra.is_ascii_uppercase()) as i32;
            up_b += (rb != b'-' && upper(rb) != b'N' && rb.is_ascii_uppercase()) as i32;
            if a != b'-' && b != b'-' {
                align_b += 1;
                if a != b {
                    mismatch_b += 1;
                    if a == b'A' || a == b'G' {
                        ts += (b == b'A' || b == b'G') as i32;
                        tv += !(b == b'A' || b == b'G') as i32;
                    } else {
                        ts += (b == b'C' || b == b'T') as i32;
                        tv += !(b == b'C' || b == b'T') as i32;
                    }
                } else if ra.is_ascii_uppercase() && rb.is_ascii_uppercase() {
                    up_m += 1;
                }
            }
        }
        let frac = match_b as f64 / align_b as f64;
        let frac_indel = match_b as f64 / len as f64;
        let jcp = mismatch_b as f64 / align_b as f64;
        let jck = -0.75 * (1.0 - 4.0 / 3.0 * jcp).ln();
        let p = ts as f64 / align_b as f64;
        let q = tv as f64 / align_b as f64;
        let w1 = 1.0 / (1.0 - 2.0 * p - q);
        let w2 = 1.0 / (1.0 - 2.0 * q);
        let k2k = 0.5 * w1.ln() + 0.25 * w2.ln();
        let same_chr = h.same_chr();
        let overlap = if !same_chr { 0 } else { 0.max(h.qe.min(h.re) - h.qs.max(h.rs)) };
        let too_big = same_chr && ((h.qe - h.qs - overlap) < 100 || (h.re - h.rs - overlap) < 100);
        let err = (al.gaps + al.mismatches) as f64 / (al.gaps + al.mismatches + al.matches) as f64;
        if up_a >= 100 && up_b >= 100 && !too_big && err <= 0.50 && up_m >= 100 {
            let score = if al.span() != 0 { format!("{:.1}", al.total_error()) } else { String::new() };
            let comment =
                if al.span() != 0 { format!("m={:.1};g={:.1}", al.mismatch_error(), al.gap_error()) } else { String::new() };
            out.push(format!(
                "{}\t{}\t{}\t{}\t{}\t{}\tS\t{}\t+\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                h.qname, h.qs, h.qe, h.rname, h.rs, h.re, score,
                if h.r_rc { '-' } else { '+' },
                (h.qe - h.qs).max(h.re - h.rs), al.span(), comment,
                len, indel_a, indel_b, align_b, match_b, mismatch_b, ts, tv,
                fmt_g(frac), fmt_g(frac_indel), fmt_g(jck), fmt_g(k2k), al.gaps,
                up_a, up_b, up_m, al.matches, al.mismatches, al.gaps, al.gap_bases, al.cigar_string()
            ));
        }
    }
    out
}

// ------------------------------------------------------------------------------------------------------------ driving

/// The genome, case kept, sequences by the first word of their header.
pub struct Genome {
    seqs: std::collections::HashMap<String, Vec<u8>>,
}

impl Genome {
    pub fn new(records: Vec<(String, Vec<u8>)>) -> Genome {
        Genome {
            seqs: records
                .into_iter()
                .map(|(h, s)| (h.split_whitespace().next().unwrap_or("").to_string(), s))
                .collect(),
        }
    }
    /// fasta.cc get_sequence: start clamped at 0, end at the sequence length (and written back).
    fn get(&self, name: &str, start: i32, end: &mut i32) -> Vec<u8> {
        let Some(s) = self.seqs.get(name) else { return Vec::new() };
        let start = start.max(0);
        if *end > s.len() as i32 {
            *end = s.len() as i32;
        }
        substr(s, start, *end - start)
    }
}

/// One `align generate` row: the SD's spans and its CIGAR (zero-length ops dropped, as the text round trip drops them).
pub struct Aligned {
    pub hit: Hit,
    pub cigar: String,
}

/// align_main.cc generate_alignments for one merged window.
pub fn generate(h: &Hit, genome: &Genome) -> Vec<Aligned> {
    let mut h = h.clone();
    let fa = genome.get(&h.qname, h.qs, &mut h.qe);
    let mut fb = genome.get(&h.rname, h.rs, &mut h.re);
    if h.r_rc {
        fb = rc(&fb);
    }
    let mut out = Vec::new();
    for mut hh in fast_align(&fa, &fb, &h, KMER) {
        hh.qs += h.qs;
        hh.qe += h.qs;
        if h.r_rc {
            let (s, e) = (hh.re, hh.rs);
            hh.rs = h.re - s;
            hh.re = h.re - e;
        } else {
            hh.rs += h.rs;
            hh.re += h.rs;
        }
        hh.r_rc = h.r_rc;
        hh.qname = h.qname.clone();
        hh.rname = h.rname.clone();
        let cigar = hh.aln.cigar_string();
        hh.aln = Aln::default();
        out.push(Aligned { hit: hh, cigar });
    }
    out
}

/// stats_main.cc stats(), one row: names / spans ordered so the query is the smaller (CIGAR I / D swapped).
pub fn stats_rows(row: &Aligned, genome: &Genome) -> Vec<String> {
    let mut h = row.hit.clone();
    let mut cigar = row.cigar.clone().into_bytes();
    if (&*h.qname, h.qs, h.qe) > (&*h.rname, h.rs, h.re) {
        std::mem::swap(&mut h.qname, &mut h.rname);
        std::mem::swap(&mut h.qs, &mut h.rs);
        std::mem::swap(&mut h.qe, &mut h.re);
        for c in cigar.iter_mut() {
            *c = match *c {
                b'I' => b'D',
                b'D' => b'I',
                x => x,
            };
        }
    }
    process(&h, &cigar, genome)
}

/// Seed rows of a BED as run_sedef.sh SEDEF_SEEDS writes them: A (cols 1-3), B (4-6), B's strand in col 10; rows with a
/// non-numeric start or a side longer than `max_side` skipped.
pub fn read_seeds(text: &str, max_side: i64) -> Vec<Hit> {
    let mut names: std::collections::HashMap<String, Arc<str>> = std::collections::HashMap::new();
    let mut intern = |s: &str| names.entry(s.to_string()).or_insert_with(|| Arc::from(s)).clone();
    let mut out = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 10 || f[1].is_empty() || !f[1].bytes().all(|c| c.is_ascii_digit()) {
            continue;
        }
        let num = |s: &str| s.trim().parse::<i64>().ok();
        let (Some(qs), Some(qe), Some(rs), Some(re)) = (num(f[1]), num(f[2]), num(f[4]), num(f[5])) else { continue };
        if qe - qs > max_side || re - rs > max_side {
            continue;
        }
        out.push(Hit {
            qname: intern(f[0]),
            rname: intern(f[3]),
            r_rc: !f[9].starts_with('+'),
            qs: qs as i32,
            qe: qe as i32,
            rs: rs as i32,
            re: re as i32,
            ..Default::default()
        });
    }
    out
}

/// Natural order of sedef.sh's `sort -k1,1V`.
fn version_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    let (mut x, mut y) = (a.as_bytes(), b.as_bytes());
    loop {
        match (x.first(), y.first()) {
            (None, None) => return std::cmp::Ordering::Equal,
            (None, _) => return std::cmp::Ordering::Less,
            (_, None) => return std::cmp::Ordering::Greater,
            (Some(c), Some(d)) if c.is_ascii_digit() && d.is_ascii_digit() => {
                let nx = x.iter().take_while(|c| c.is_ascii_digit()).count();
                let ny = y.iter().take_while(|c| c.is_ascii_digit()).count();
                let (sx, sy) = (&x[..nx], &y[..ny]);
                let tx: &[u8] = &sx[sx.iter().take_while(|&&c| c == b'0').count()..];
                let ty: &[u8] = &sy[sy.iter().take_while(|&&c| c == b'0').count()..];
                let o = tx.len().cmp(&ty.len()).then(tx.cmp(ty));
                if o != std::cmp::Ordering::Equal {
                    return o;
                }
                x = &x[nx..];
                y = &y[ny..];
            }
            (Some(c), Some(d)) => {
                if c != d {
                    return c.cmp(d);
                }
                x = &x[1..];
                y = &y[1..];
            }
        }
    }
}

/// The final table: sedef.sh's `sort -k1,1V -k9,9r -k10,10r -k4,4V -k2,2n -k3,3n -k5,5n -k6,6n | uniq`, ties by the line.
pub fn sort_rows(rows: &mut Vec<String>) {
    rows.sort_by(|a, b| {
        let (fa, fb): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        let n = |f: &[&str], i: usize| f[i].parse::<i64>().unwrap_or(0);
        version_cmp(fa[0], fb[0])
            .then(fb[8].cmp(fa[8]))
            .then(fb[9].cmp(fa[9]))
            .then(version_cmp(fa[3], fb[3]))
            .then(n(&fa, 1).cmp(&n(&fb, 1)))
            .then(n(&fa, 2).cmp(&n(&fb, 2)))
            .then(n(&fa, 4).cmp(&n(&fb, 4)))
            .then(n(&fa, 5).cmp(&n(&fb, 5)))
            .then(a.cmp(b))
    });
    rows.dedup();
}

/// bucket + generate + stats on all seeds: SEDEF's final table without its search. Windows are aligned largest first
/// on the current rayon pool.
pub fn run(seeds: Vec<Hit>, genome: &Genome, debug: Option<&str>) -> Vec<String> {
    let mut seeds = seeds;
    for h in seeds.iter_mut() {
        h.extend(EXTEND_RATIO, MAX_EXTEND);
    }
    let mut windows = merge(&mut seeds, MERGE_DIST);
    let cx = |h: &Hit| ((h.qe - h.qs) as f64 * (h.re - h.rs) as f64).sqrt() as i64;
    windows.sort_by_key(|h| std::cmp::Reverse(cx(h)));
    let aligned: Vec<Aligned> = windows.par_iter().with_max_len(1).flat_map_iter(|h| generate(h, genome)).collect();
    if let Some(p) = debug {
        let row = |h: &Hit| format!("{}\t{}\t{}\t{}\t{}\t{}\t{}", h.qname, h.qs, h.qe, h.rname, h.rs, h.re, if h.r_rc { '-' } else { '+' });
        let w: Vec<String> = windows.iter().map(|h| row(h) + "\n").collect();
        let a: Vec<String> = aligned.iter().map(|x| format!("{}\t{}\n", row(&x.hit), x.cigar)).collect();
        let _ = std::fs::write(format!("{p}.windows.tsv"), w.concat());
        let _ = std::fs::write(format!("{p}.aligned.tsv"), a.concat());
    }
    let mut rows: Vec<String> = aligned.par_iter().flat_map_iter(|a| stats_rows(a, genome)).collect();
    sort_rows(&mut rows);
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sedef_constants_match_its_build() {
        assert_eq!((MIN_READ_SIZE, MAX_CHAIN_GAP), (700, 210));
        assert!(!(489.0 >= MIN_READ_SIZE as f64 * (1.0 - MAX_ERROR)) && 490.0 >= MIN_READ_SIZE as f64 * (1.0 - MAX_ERROR));
    }

    #[test]
    fn ksw_global_aligns_a_gap_and_a_mismatch() {
        let enc = |s: &str| s.bytes().map(align_dna).collect::<Vec<u8>>();
        // identical
        assert_eq!(ksw_global(&enc("ACGTACGTAC"), &enc("ACGTACGTAC")), vec![(0, 10)]);
        // one mismatch stays a mismatch (gap open 40)
        assert_eq!(ksw_global(&enc("ACGTACGTAC"), &enc("ACGTTCGTAC")), vec![(0, 10)]);
        // query has 3 extra bases in the middle of a long match: one 3-base query-only gap (KSW op 1)
        let a = "ACGTTGCAAGCTTGACCTAGGATCCAGTCAGTTTTTTTACGGACTTACGGATCGATTCGACCTGAGCTAGCATCGACTGACTAGC";
        let b = "ACGTTGCAAGCTTGACCTAGGATCCAGTCAGTTTTACGGACTTACGGATCGATTCGACCTGAGCTAGCATCGACTGACTAGC";
        let c = ksw_global(&enc(a), &enc(b));
        assert_eq!(c.iter().filter(|x| x.0 == 1).map(|x| x.1).sum::<i32>(), 3);
        assert_eq!(c.iter().filter(|x| x.0 != 1).map(|x| x.1).sum::<i32>(), b.len() as i32);
    }

    /// Register row 2552 F0: `KSW_PAIRS=pairs.tsv KSW_OUT=out.txt cargo test --release --lib ksw_pairs -- --ignored`
    /// writes the port's CIGAR (SEDEF letters) of every "A<TAB>B" line, to compare with SEDEF's ksw_extz2_sse.
    #[test]
    #[ignore]
    fn ksw_pairs() {
        let (Ok(inp), Ok(out)) = (std::env::var("KSW_PAIRS"), std::env::var("KSW_OUT")) else { return };
        let text = std::fs::read_to_string(inp).unwrap();
        let mut o = String::new();
        for line in text.lines() {
            let (a, b) = line.split_once('\t').unwrap();
            let xa: Vec<u8> = a.bytes().map(align_dna).collect();
            let xb: Vec<u8> = b.bytes().map(align_dna).collect();
            for (op, n) in align_helper(&xa, &xb) {
                o.push_str(&format!("{n}{}", op as char));
            }
            o.push('\n');
        }
        std::fs::write(out, o).unwrap();
    }

    #[test]
    fn anchors_mark_uppercase_as_a_flag_not_a_count() {
        // SEDEF's anchor `has_u` is a bool: 1 for any uppercase base, which weighs chains (row 2552's first divergence)
        let s = b"ACGTTGCAAGCTTGACCTAGGATCCAGTCAG".to_vec();
        let lower: Vec<u8> = s.iter().map(|c| c.to_ascii_lowercase()).collect();
        let h = Hit { qname: Arc::from("a"), rname: Arc::from("b"), ..Default::default() };
        let up = generate_anchors(&s, &s, &h, KMER);
        assert_eq!((up.len(), up[0].l, up[0].has_u), (1, s.len() as i32, 1));
        let lo = generate_anchors(&lower, &lower, &h, KMER);
        assert_eq!(lo[0].has_u, 0);
    }

    fn lcg_seq(n: usize, seed: &mut u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(*seed >> 33) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn run_reports_a_planted_duplication_on_either_strand() {
        let mut seed = 2552u64;
        let chr1 = lcg_seq(30_000, &mut seed);
        let mut copy = chr1[5000..15000].to_vec();
        for i in (0..copy.len()).step_by(97) {
            copy[i] = if copy[i] == b'A' { b'C' } else { b'A' }; // ~1% substitutions
        }
        for (strand, body) in [('+', copy.clone()), ('-', rc(&copy))] {
            let mut chr2 = lcg_seq(10_000, &mut seed);
            chr2.extend_from_slice(&body);
            chr2.extend(lcg_seq(10_000, &mut seed));
            let g = Genome::new(vec![("chr1".into(), chr1.clone()), ("chr2 x".into(), chr2)]);
            // a seed over most of the copy (SEDEF extends a seed by 5x its length, at most 15 kb, and stops at the window)
            let seeds = read_seeds(&format!("chr1\t5500\t14500\tchr2\t10500\t19500\t\t\t+\t{strand}\n"), 5_000_000);
            let rows = run(seeds, &g, None);
            let best = rows
                .iter()
                .map(|r| r.split('\t').collect::<Vec<_>>())
                .find(|f| f[0] == "chr1" && f[3] == "chr2" && f[9] == strand.to_string())
                .unwrap_or_else(|| panic!("no chr1-chr2 row on {strand}: {rows:?}"));
            let n = |i: usize| best[i].parse::<i64>().unwrap();
            assert!((n(1) - 5000).abs() <= 20 && (n(2) - 15000).abs() <= 20, "{best:?}");
            assert!((n(4) - 10000).abs() <= 20 && (n(5) - 20000).abs() <= 20, "{best:?}");
            let frac: f64 = best[21].parse().unwrap();
            assert!(frac > 0.985 && frac < 0.995, "{best:?}");
            assert_eq!(best.len(), 34);
        }
    }

    #[test]
    fn fmt_g_prints_like_printf() {
        assert_eq!(fmt_g(0.920423456), "0.920423");
        assert_eq!(fmt_g(1.0), "1");
        assert_eq!(fmt_g(-0.0), "-0");
        assert_eq!(fmt_g(0.0841231), "0.0841231");
        assert_eq!(fmt_g(1e-5), "1e-05");
        assert_eq!(fmt_g(0.5), "0.5");
    }

    #[test]
    fn merge_joins_nearby_seed_pairs_and_keeps_far_ones() {
        let h = |qs, qe, rs, re| Hit {
            qname: Arc::from("c"),
            rname: Arc::from("d"),
            qs,
            qe,
            rs,
            re,
            ..Default::default()
        };
        let mut v = vec![h(0, 1000, 5000, 6000), h(1100, 2000, 6100, 7000), h(50000, 51000, 90000, 91000)];
        let m = merge(&mut v, 250);
        let mut spans: Vec<_> = m.iter().map(|h| (h.qs, h.qe, h.rs, h.re)).collect();
        spans.sort();
        assert_eq!(spans, vec![(0, 2000, 5000, 7000), (50000, 51000, 90000, 91000)]);
    }

    #[test]
    fn version_sort_orders_chromosomes_naturally() {
        let mut v = vec!["chr10", "chr2", "chrX", "chr1"];
        v.sort_by(|a, b| version_cmp(a, b));
        assert_eq!(v, vec!["chr1", "chr2", "chr10", "chrX"]);
    }
}

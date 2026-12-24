//! Exact Smith-Waterman of protein pairs, BLOSUM62, gap 11 / 1 (the first gap residue costs 11, every further one 1): the striped
//! kernels of parasail 2.6.2 (Farrar 2007), with its rules for equal scores, so that the counts are its numbers for its
//! AVX2 lane counts. `Floor` = score pass only, `Stats` = agreeing positions and length of the best alignment.
//! Values start at the type's minimum (= 0), so saturation is the local alignment's floor.

const LETTERS: &[u8; 24] = b"ARNDCQEGHILKMFPSTWYVBZX*";
#[rustfmt::skip]
const BLOSUM62: [[i8; 24]; 24] = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0, -4],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1, -4],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, -1, -4],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1, -4],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1, -4],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1, -4],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1, -4],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1, -4],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1, -4],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1, -4],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1, -4],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1, -4],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -2, -4],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 0, -4],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 0, -4],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, -2, -4],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, -1, -4],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1, -4],
    [-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, -1, -4],
    [-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4],
    [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1, -4],
    [-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1],
];
const OPEN: i8 = 11;
const EXTEND: i8 = 1;

/// Residues as rows of the matrix; a letter it lacks (U, O, J) is `*`, as in parasail.
pub fn encode(s: &[u8]) -> Vec<u8> {
    s.iter().map(|c| LETTERS.iter().position(|l| *l == c.to_ascii_uppercase()).unwrap_or(23) as u8).collect()
}

pub trait Num: Copy + Ord + From<i8> + Into<i64> {
    const MIN: Self;
    const MAX: Self;
    fn plus(self, o: Self) -> Self;
    fn minus(self, o: Self) -> Self;
}
macro_rules! num { ($($t:ty),*) => { $(impl Num for $t {
    const MIN: Self = <$t>::MIN;
    const MAX: Self = <$t>::MAX;
    #[inline(always)]
    fn plus(self, o: Self) -> Self { self.saturating_add(o) }
    #[inline(always)]
    fn minus(self, o: Self) -> Self { self.saturating_sub(o) }
})* } }
num!(i8, i16, i32);

/// One vector register: the loops over its lanes are what the compiler turns into single instructions.
#[derive(Clone, Copy)]
#[repr(align(32))]
pub struct V<T, const W: usize>([T; W]);

impl<T: Num, const W: usize> V<T, W> {
    #[inline(always)]
    fn all(x: T) -> Self {
        V([x; W])
    }
    #[inline(always)]
    fn add(mut self, o: Self) -> Self {
        for k in 0..W {
            self.0[k] = self.0[k].plus(o.0[k]);
        }
        self
    }
    #[inline(always)]
    fn sub(mut self, o: Self) -> Self {
        for k in 0..W {
            self.0[k] = self.0[k].minus(o.0[k]);
        }
        self
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        Self::if_gt(self, o, self, o)
    }
    /// `yes` where a == b (a > b), else `no`
    #[inline(always)]
    fn if_eq(a: Self, b: Self, yes: Self, no: Self) -> Self {
        let mut r = no;
        for k in 0..W {
            r.0[k] = if a.0[k] == b.0[k] { yes.0[k] } else { no.0[k] };
        }
        r
    }
    #[inline(always)]
    fn if_gt(a: Self, b: Self, yes: Self, no: Self) -> Self {
        let mut r = no;
        for k in 0..W {
            r.0[k] = if a.0[k] > b.0[k] { yes.0[k] } else { no.0[k] };
        }
        r
    }
    #[inline(always)]
    fn any_gt(self, o: Self) -> bool {
        let mut r = false;
        for k in 0..W {
            r |= self.0[k] > o.0[k];
        }
        r
    }
    /// lanes moved up by one, `x` into the first
    #[inline(always)]
    fn shift(self, x: T) -> Self {
        let mut r = Self::all(x);
        r.0[1..].copy_from_slice(&self.0[..W - 1]);
        r
    }
}

/// Position of query residue i in the striped layout: segment i % n, lane i / n.
fn profile<T: Num, const W: usize>(q: &[u8], value: impl Fn(u8, u8) -> i8) -> Vec<V<T, W>> {
    let n = q.len().div_ceil(W);
    let mut p = vec![V::all(T::from(0)); 24 * n];
    for (i, &a) in q.iter().enumerate() {
        for b in 0..24 {
            p[b * n + i % n].0[i / n] = T::from(value(b as u8, a));
        }
    }
    p
}

fn score(a: u8, b: u8) -> i8 {
    BLOSUM62[a as usize][b as usize]
}

/// The buffers of one query's score passes.
pub struct Pass<T, const W: usize> {
    p: Vec<V<T, W>>,
    store: Vec<V<T, W>>,
    load: Vec<V<T, W>>,
    e: Vec<V<T, W>>,
    lo: T,
}

impl<T: Num, const W: usize> Pass<T, W> {
    fn new(q: &[u8], lo: T) -> Self {
        let b = vec![V::all(T::MIN); q.len().div_ceil(W)];
        Pass { p: profile(q, score), store: b.clone(), load: b.clone(), e: b, lo }
    }

    /// Does the best local alignment with d score `lo` or more? Stops at the first column that does.
    #[inline(always)]
    fn reaches(&mut self, d: &[u8]) -> bool {
        let n = self.e.len();
        let (open, ext, below, zero) = (V::all(T::from(OPEN)), V::all(T::from(EXTEND)), V::all(self.lo.minus(T::from(1))), V::all(T::MIN));
        self.store.fill(zero);
        self.e.fill(zero);
        for &c in d {
            std::mem::swap(&mut self.store, &mut self.load);
            let (p, store, load, e) = (&self.p[c as usize * n..][..n], &mut self.store[..n], &self.load[..n], &mut self.e[..n]);
            let (mut f, mut max, mut h) = (zero, zero, load[n - 1].shift(T::MIN));
            for i in 0..n {
                h = h.add(p[i]).max(e[i]).max(f);
                store[i] = h;
                max = max.max(h);
                let o = h.sub(open);
                e[i] = e[i].sub(ext).max(o);
                f = f.sub(ext).max(o);
                h = load[i];
            }
            'lazy: for _ in 0..W {
                f = f.shift(T::MIN);
                for s in store.iter_mut() {
                    *s = s.max(f);
                    f = f.sub(ext);
                    if !f.any_gt(s.sub(open)) {
                        break 'lazy;
                    }
                }
            }
            if max.any_gt(below) {
                return true;
            }
        }
        false
    }
}

/// Score, agreeing positions and length of the alignments that end in one vector of cells.
#[derive(Clone, Copy)]
struct Cell<T, const W: usize> {
    h: V<T, W>,
    m: V<T, W>,
    l: V<T, W>,
}

impl<T: Num, const W: usize> Cell<T, W> {
    #[inline(always)]
    fn shift(self, l: T) -> Self {
        Cell { h: self.h.shift(T::MIN), m: self.m.shift(T::MIN), l: self.l.shift(l) }
    }
    /// a gap one residue longer, or a new one from x when that scores more (`h` = the gap's new score)
    #[inline(always)]
    fn gap(self, x: &Self, opened: V<T, W>, extended: V<T, W>, h: V<T, W>, one: V<T, W>) -> Self {
        Cell { h, m: V::if_gt(opened, extended, x.m, self.m), l: V::if_gt(opened, extended, x.l, self.l).add(one) }
    }
    /// a cell's count from the diagonal, gap e or gap f that gave its score h; equal scores: the diagonal, then f, then e
    #[inline(always)]
    fn pick(h: V<T, W>, dag: (V<T, W>, V<T, W>), e: V<T, W>, f: (V<T, W>, V<T, W>)) -> V<T, W> {
        let zero = V::all(T::MIN);
        V::if_eq(h, zero, zero, V::if_eq(h, dag.0, dag.1, V::if_eq(h, f.0, f.1, e)))
    }
}

/// (agreeing positions, length) of the best local alignment (the first end column, then the first end row) of a query of `len`
/// residues, `p` = its profiles of the scores and of the agreement; None = the type is too small.
#[inline(always)]
fn stats<T: Num, const W: usize>(p: &[Vec<V<T, W>>; 2], len: usize, d: &[u8]) -> Option<(i64, i64)> {
    let n = len.div_ceil(W);
    let (open, ext, zero, one) = (V::<T, W>::all(T::from(OPEN)), V::all(T::from(EXTEND)), V::all(T::MIN), V::all(T::from(1)));
    let first = T::MIN.plus(T::from(1));
    let none = Cell { h: zero, m: zero, l: zero };
    let gap0 = Cell { l: V::all(first), ..none };
    let (mut store, mut load, mut best, mut e) = (vec![none; n], vec![none; n], vec![none; n], vec![gap0; n]);
    let (mut max, mut longest, mut top, mut end) = (zero, zero, T::MIN, 0);
    for (j, &c) in d.iter().enumerate() {
        if end + 2 == j {
            std::mem::swap(&mut best, &mut load); // the best column is kept
        }
        std::mem::swap(&mut store, &mut load);
        let [ps, pm] = [0, 1].map(|k| &p[k][c as usize * n..][..n]);
        let (store, load, e) = (&mut store[..n], &load[..n], &mut e[..n]);
        let (mut f, mut h) = (gap0, load[n - 1].shift(T::MIN));
        for i in 0..n {
            let g = e[i];
            let dag = h.h.add(ps[i]);
            let hh = dag.max(g.h).max(f.h);
            let m = Cell::pick(hh, (dag, h.m.add(pm[i])), g.m, (f.h, f.m));
            let x = Cell { h: hh, m, l: Cell::pick(hh, (dag, h.l.add(one)), g.l, (f.h, f.l)) };
            store[i] = x;
            longest = longest.max(x.l);
            max = max.max(hh);
            let o = hh.sub(open);
            let (ee, fe) = (g.h.sub(ext), f.h.sub(ext));
            e[i] = g.gap(&x, o, ee, o.max(ee), one);
            f = f.gap(&x, o, fe, o.max(fe), one);
            h = load[i];
        }
        'lazy: for _ in 0..W {
            let mut hp = load[n - 1].h.shift(T::MIN);
            f = f.shift(first);
            for i in 0..n {
                let mut x = store[i];
                hp = hp.add(ps[i]);
                x.h = x.h.max(f.h);
                x.m = V::if_eq(x.h, hp, x.m, V::if_eq(x.h, f.h, f.m, x.m));
                x.l = V::if_eq(x.h, hp, x.l, V::if_eq(x.h, f.h, f.l, x.l));
                store[i] = x;
                longest = longest.max(x.l);
                let (o, fe) = (x.h.sub(open), f.h.sub(ext));
                // goes on while the gap scores more than a new one, or the same and not 0
                if !fe.any_gt(o.sub(one)) {
                    break 'lazy;
                }
                f = f.gap(&x, o, fe, fe, one);
                hp = load[i].h;
            }
        }
        if max.any_gt(V::all(top)) {
            top = max.0.iter().copied().max().unwrap();
            end = j;
        }
        // the next column could pass the type's maximum (12 = the matrix's best score + 1)
        if top > T::MAX.minus(T::from(12)) || longest.any_gt(V::all(T::MAX.minus(T::from(1)))) {
            return None;
        }
    }
    let col = if end + 1 == d.len() { store } else if end + 2 == d.len() { load } else { best };
    let i = (0..len).find(|i| col[i % n].h.0[i / n] == top)?;
    let at = |v: &V<T, W>| v.0[i / n].into() - T::MIN.into();
    Some((at(&col[i % n].m), at(&col[i % n].l)))
}

/// One query against many targets, score only.
pub struct Floor {
    byte: Pass<i8, 32>,
    /// for a floor that bytes cannot hold: the few pairs that pass 243 again, in full
    long: Option<Pass<i32, 8>>,
}

/// One query against many targets, the statistics of the best alignment; a position agrees when the residues are the same, or
/// (`similar`) when their score is above zero.
pub struct Stats {
    len: usize,
    byte: [Vec<V<i8, 32>>; 2],
    word: [Vec<V<i16, 16>>; 2],
    long: [Vec<V<i32, 8>>; 2],
}

/// $body compiled for AVX2 and for the build's own target, chosen at run time.
macro_rules! dispatch { ($name:ident, $wide:ident, ($($a:ident: $t:ty),*) -> $r:ty, $body:expr) => {
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn $wide($($a: $t),*) -> $r { $body }
    fn $name($($a: $t),*) -> $r {
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2") {
            // SAFETY: the CPU has AVX2
            return unsafe { $wide($($a),*) };
        }
        $body
    }
} }
dispatch!(floor, floor_avx2, (p: &mut Floor, d: &[u8]) -> bool, p.byte.reaches(d) && p.long.as_mut().is_none_or(|p| p.reaches(d)));
dispatch!(align, align_avx2, (s: &Stats, d: &[u8]) -> Option<(i64, i64)>, stats(&s.byte, s.len, d).or_else(|| stats(&s.word, s.len, d)).or_else(|| stats(&s.long, s.len, d)));

impl Floor {
    pub fn new(q: &[u8], lo: i32) -> Self {
        // a column adds at most 11 to a score below the floor, so 255 - 1 - 11 is the highest one that never saturates
        let byte = Pass::new(q, (lo.min(243) + i8::MIN as i32) as i8);
        Floor { byte, long: (lo > 243).then(|| Pass::new(q, i32::MIN + lo)) }
    }
    /// a local alignment with d scores `lo` or more
    pub fn reached(&mut self, d: &[u8]) -> bool {
        floor(self, d)
    }
}

impl Stats {
    pub fn new(q: &[u8], similar: bool) -> Self {
        fn both<T: Num, const W: usize>(q: &[u8], similar: bool) -> [Vec<V<T, W>>; 2] {
            [profile(q, score), profile(q, |a, b| if similar { score(a, b) > 0 } else { a == b } as i8)]
        }
        Stats { len: q.len(), byte: both(q, similar), word: both(q, similar), long: both(q, similar) }
    }
    /// (agreeing positions, length) of the best local alignment with d
    pub fn align(&self, d: &[u8]) -> Option<(i64, i64)> {
        align(self, d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Gotoh's recursion cell by cell: the best local score.
    fn plain(q: &[u8], d: &[u8]) -> i32 {
        let (mut h, mut e, mut best) = (vec![0; q.len() + 1], vec![i32::MIN / 2; q.len() + 1], 0);
        for &b in d {
            let (mut dag, mut f) = (0, i32::MIN / 2);
            for i in 1..=q.len() {
                e[i] = (e[i] - 1).max(h[i] - 11);
                f = (f - 1).max(h[i - 1] - 11);
                let x = (dag + score(q[i - 1], b) as i32).max(e[i]).max(f).max(0);
                dag = std::mem::replace(&mut h[i], x);
                best = best.max(x);
            }
        }
        best
    }

    #[test]
    fn floors_and_statistics_of_related_and_unrelated_pairs() {
        let mut x = 3u64;
        let mut r = move |n: usize| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (x >> 33) as usize % n };
        for len in [1, 7, 31, 32, 33, 64, 150, 700] {
            let q: Vec<u8> = (0..len).map(|_| r(20) as u8).collect();
            let mut d = q.clone();
            for _ in 0..len / 8 {
                let i = r(d.len());
                match r(4) { 0 => drop(d.remove(i)), 1 => d.insert(i, r(20) as u8), _ => d[i] = r(20) as u8 }
            }
            for d in [d, (0..len + 5).map(|_| r(20) as u8).collect()] {
                let s = plain(&q, &d);
                for lo in [1, 80, 243, 244, s, s + 1] {
                    assert_eq!(lo > 0 && Floor::new(&q, lo.max(1)).reached(&d), lo > 0 && s >= lo, "length {len}, score {s}, floor {lo}");
                }
            }
            assert_eq!(Stats::new(&q, false).align(&q), Some((len as i64, len as i64)), "a protein with itself, bytes and words");
        }
        assert_eq!(encode(b"aRU*x"), [0, 1, 23, 23, 22]);
    }

    #[test]
    fn a_long_alignment_takes_the_widest_type() {
        let q = vec![17u8; 6100]; // W, 11 each: 67,100 is above 16 bits
        let s = Stats::new(&q, true);
        assert_eq!((stats(&s.word, s.len, &q), stats(&s.long, s.len, &q)), (None, Some((6100, 6100))));
        assert_eq!(s.align(&q), Some((6100, 6100)));
    }
}

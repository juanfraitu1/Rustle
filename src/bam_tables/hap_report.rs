//! `bam_tables hap-report`: the whole of tools/hap_phase.py `report` in one process: the read pass (hap_collect.rs), then the
//! statistics and products the script computes from its tables (contig_stats, phased, the genes / junctions tables). Same
//! products, same text (PREFIX.hap.reads.tsv.gz: same content, another gzip writer), same order of the .tmp renames and the
//! same last log line. The script stays the readable reference and the fallback (HAP_INDELS=1, HAP_DUMP, a failed run).
//! The p-values: Fisher's exact test (two-sided) is scipy 1.18.1's bit for bit (its algorithm over boost's hypergeometric
//! functions, ported below); chi2_contingency (Yates at one degree of freedom) is scipy's statistic bit for bit and its chi-square
//! tail to about 1e-14 relative (cephes igamc's branches, lgamma for the prefactor): the same three printed digits (`.3g`) unless
//! a value sits within that of a rounding edge.
use super::{contigs_of, hap_collect, Iv};
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::Write as _;

const MIN_JUNCTION_READS: u64 = 3; // bench/asj_copies/asj_copies.py
const Q_MAX: f64 = 0.05;
const DPSI_MIN: f64 = 0.3;
const MIN_HAP_READS: u64 = 2;

pub struct Args<'a> {
    pub gtf: &'a str,
    pub bam: &'a str,
    pub prefix: &'a str,
    pub threads: usize,
    pub fam: &'a str,
    pub extra: bool,
    pub fasta: &'a str,
    pub one_copy: &'a str,
    pub keep_clean_third: bool,
    pub rules: hap_collect::Rules,
}

// ---- statistics: scipy's values ----

/// np.sum of a contiguous float64 array (numpy's pairwise sum, 8 accumulators): the bits of scipy's chi-square statistic
fn np_sum(a: &[f64]) -> f64 {
    fn pw(a: &[f64]) -> f64 {
        let n = a.len();
        if n < 8 {
            return a.iter().fold(0.0, |s, x| s + x);
        }
        if n <= 128 {
            let mut r: [f64; 8] = a[..8].try_into().unwrap();
            let m = n - n % 8;
            for i in (8..m).step_by(8) {
                for j in 0..8 {
                    r[j] += a[i + j];
                }
            }
            return a[m..].iter().fold(((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7])), |s, x| s + x);
        }
        let n2 = n / 2 - (n / 2) % 8;
        pw(&a[..n2]) + pw(&a[n2..])
    }
    0.0 + pw(a)
}

const MACHEP: f64 = 1.110_223_024_625_156_5e-16;
const MAXLOG: f64 = 7.097_827_128_933_84e2;

/// x^a e^-x / Gamma(a) (cephes igam_fac, by lgamma)
fn igam_fac(a: f64, x: f64) -> f64 {
    let ax = a * x.ln() - x - libm::lgamma(a);
    if ax < -MAXLOG { 0.0 } else { ax.exp() }
}

/// lower regularised incomplete gamma by its power series (cephes igam_series)
fn igam_series(a: f64, x: f64) -> f64 {
    let ax = igam_fac(a, x);
    if ax == 0.0 {
        return 0.0;
    }
    let (mut r, mut c, mut ans) = (a, 1.0, 1.0);
    for _ in 0..2000 {
        r += 1.0;
        c *= x / r;
        ans += c;
        if c <= MACHEP * ans {
            break;
        }
    }
    ans * ax / a
}

/// upper regularised incomplete gamma by its continued fraction (cephes igamc_continued_fraction)
fn igamc_cf(a: f64, x: f64) -> f64 {
    let ax = igam_fac(a, x);
    if ax == 0.0 {
        return 0.0;
    }
    let (big, biginv) = (4.503_599_627_370_496e15, 2.220_446_049_250_313e-16);
    let (mut y, mut c) = (1.0 - a, 0.0);
    let mut z = x + y + 1.0;
    let (mut pkm2, mut qkm2, mut pkm1, mut qkm1) = (1.0, x, x + 1.0, z * x);
    let mut ans = pkm1 / qkm1;
    for _ in 0..2000 {
        c += 1.0;
        y += 1.0;
        z += 2.0;
        let yc = y * c;
        let (pk, qk) = (pkm1 * z - pkm2 * yc, qkm1 * z - qkm2 * yc);
        let t = if qk != 0.0 {
            let r = pk / qk;
            let t = ((ans - r) / r).abs();
            ans = r;
            t
        } else {
            1.0
        };
        (pkm2, pkm1, qkm2, qkm1) = (pkm1, pk, qkm1, qk);
        if pk.abs() > big {
            pkm2 *= biginv;
            pkm1 *= biginv;
            qkm2 *= biginv;
            qkm1 *= biginv;
        }
        if t <= MACHEP {
            break;
        }
    }
    ans * ax
}

/// upper regularised incomplete gamma for small x (cephes igamc_series)
fn igamc_series(a: f64, x: f64) -> f64 {
    let (mut fac, mut sum) = (1.0, 0.0);
    for n in 1..2000 {
        fac *= -x / n as f64;
        let term = fac / (a + n as f64);
        sum += term;
        if term.abs() <= MACHEP * sum.abs() {
            break;
        }
    }
    let logx = x.ln();
    -(a * logx - libm::lgamma(1.0 + a)).exp_m1() - (a * logx - libm::lgamma(a)).exp() * sum
}

/// Q(a, x), cephes igamc's branches (scipy.special.gammaincc) without the asymptotic series for a > 20
fn igamc(a: f64, x: f64) -> f64 {
    if x == 0.0 {
        return 1.0;
    }
    if x.is_infinite() {
        return 0.0;
    }
    if x > 1.1 {
        if x < a { 1.0 - igam_series(a, x) } else { igamc_cf(a, x) }
    } else if x <= 0.5 {
        if -0.4 / x.ln() < a { 1.0 - igam_series(a, x) } else { igamc_series(a, x) }
    } else if x * 1.1 < a {
        1.0 - igam_series(a, x)
    } else {
        igamc_series(a, x)
    }
}

/// scipy.stats.chi2_contingency(m)[1] for a 2 x k table (k >= 2, no empty row or column): Yates' correction at one degree of freedom
fn chi2_p(m: &[Vec<u64>; 2]) -> f64 {
    let k = m[0].len();
    let rs: Vec<f64> = m.iter().map(|r| r.iter().sum::<u64>() as f64).collect();
    let n = rs[0] + rs[1];
    let mut terms = Vec::with_capacity(2 * k);
    for (i, row) in m.iter().enumerate() {
        for (j, &o) in row.iter().enumerate() {
            let e = rs[i] * (m[0][j] + m[1][j]) as f64 / n;
            let mut o = o as f64;
            if k == 2 {
                let diff = e - o;
                o += diff.abs().min(0.5) * if diff > 0.0 { 1.0 } else if diff < 0.0 { -1.0 } else { 0.0 };
            }
            terms.push((o - e) * (o - e) / e);
        }
    }
    igamc((k - 1) as f64 / 2.0, np_sum(&terms) / 2.0)
}

// scipy.stats.fisher_exact, two-sided, as scipy 1.18.1 computes it, bit for bit: its search over boost's hypergeometric pdf and
// cdf (boost math c114cf4a, scipy's vendored copy; double precision, no promotion). The bits matter: tables with a few reads give
// p-values that are decimal ties at three digits (0.4625, 0.3125), and the printed digit is the side boost's rounding puts them on.

/// n! correctly rounded, n <= 170: boost's unchecked_factorial<double> table (its literals round to these bits)
const FACT: [u64; 171] = [
    0x3ff0000000000000, 0x3ff0000000000000, 0x4000000000000000, 0x4018000000000000, 0x4038000000000000, 0x405e000000000000,
    0x4086800000000000, 0x40b3b00000000000, 0x40e3b00000000000, 0x4116260000000000, 0x414baf8000000000, 0x418308a800000000,
    0x41bc8cfc00000000, 0x41f7328cc0000000, 0x42344c3b28000000, 0x4273077775800000, 0x42b3077775800000, 0x42f437eeecd80000,
    0x4336beecca730000, 0x437b02b930689000, 0x43c0e1b3be415a00, 0x4406283be9b5c620, 0x444e77526159f06c, 0x4495e5c335f8a4ce,
    0x44e06c52687a7b9a, 0x4529a940c33f6121, 0x4574d9849ea37eeb, 0x45c19787e5d9f316, 0x460ec92dd23d6967, 0x465be6518687a785,
    0x46aa27ec6e1f2d0d, 0x46f956ad0aae33a4, 0x474956ad0aae33a4, 0x479a21627303a541, 0x47ebc3789a33df96, 0x483e5dcbe8a8bc8c,
    0x489114c2b2deea0f, 0x48e3c0011ed1bea1, 0x493774015499125f, 0x498c95619f1a8e64, 0x49e1dd5d037098fe, 0x4a36e39f2c684406,
    0x4a8e0ac0ea48d948, 0x4ae42f399d68f1fc, 0x4b3bc0ef38704cbb, 0x4b9383a833aef5f3, 0x4bec0d41ca4b818e, 0x4c4499bc508f7324,
    0x4c9ee69a78d72cb6, 0x4cf7a88e4484be3b, 0x4d527baf2587b49e, 0x4dad751f23d047dc, 0x4e07ef294d193a63, 0x4e63d20e33d8e45a,
    0x4ec0b93bfbbf00ac, 0x4f1cbe5f18b04928, 0x4f792693359a4003, 0x4fd6665b1bbd6102, 0x50344cc291239fea, 0x5092b6c35dccd76c,
    0x50f18b5727f009f5, 0x5150b8cf1210c97e, 0x51b0330899804332, 0x520fe478ee34844a, 0x526fe478ee34844a, 0x52d0320568f6ab2e,
    0x5330b395943e6087, 0x53917c0097314d0d, 0x53f293c0a0a461de, 0x5454074bad313983, 0x54b5e7fac56dd6e8, 0x55184d5a3305da69,
    0x557b5705796695b6, 0x55df2f423e7902c4, 0x564207524c1df599, 0x56a5209471331bd0, 0x570916b0466cb107, 0x576e2f4c14bac4fc,
    0x57d264d25ca1d009, 0x5836b473aa57bccc, 0x589c619094edabff, 0x5901f5bd7e3e66d7, 0x596702dac9bff3c4, 0x59cdd7b3bda4f022,
    0x5a33958df4743d96, 0x5a9a02a088aa61cb, 0x5b0179c3dbd279b5, 0x5b67c1863ed21d72, 0x5bd0550c4b30743e, 0x5c36b645188f61a6,
    0x5c9ff0512a89a152, 0x5d06b4d9b43dd8b0, 0x5d7051fc798c73bf, 0x5dd7b722e0a01831, 0x5e416a7d9cf591c4, 0x5ea9da1274fc845f,
    0x5f13638dd7bd6347, 0x5f7d62e2fafb0a78, 0x5fe67fb5c8283404, 0x605166c698cf183b, 0x60bb30964ec395dc, 0x612574569a265440,
    0x619118b502d68b23, 0x61fb83c3509147ec, 0x62665b0eb1760a70, 0x62d256b20d92d490, 0x633e5f96e67b300e, 0x63a963e824aafa2c,
    0x64156c4bdef04315, 0x64823e389bd89920, 0x64ef5af14bdc472f, 0x655b30dd3fc905ba, 0x65c7cac197cfe503, 0x663500fee805882d,
    0x66a2b4e306a4ed48, 0x6710ce83f7f82d2f, 0x677e764f3171d1e4, 0x67ebd824633209db, 0x6859ab418b722116, 0x68c7dd36efa41ac2,
    0x69365f6380a9d916, 0x69a5262c0fa08f37, 0x6a142861fee50880, 0x6a835ece2af0162b, 0x6af2c3d7b998957a, 0x6b625340ab3f01f9,
    0x6bd209f3a89205f1, 0x6c41e5dfc140e1e5, 0x6cb1e5dfc140e1e5, 0x6d2209ab80c363a9, 0x6d9251d22ec67138, 0x6e02bfbd1bdf17df,
    0x6e7355bb04be109e, 0x6ee4171452ed7d44, 0x6f55082946d09f23, 0x6fc62e9b88b007d7, 0x70379185413b0855, 0x70a939c09fd12eeb,
    0x711b3243ac4d8695, 0x718d88957d1c3026, 0x720026b1c06b6a55, 0x7271ca9fcdf65321, 0x72e3bcc9487d4439, 0x73560ce8defbf238,
    0x73c8ce85fadb707e, 0x743c19f3c62c956f, 0x74b006cd07056d39, 0x752267cf76103b70, 0x75954807e082c4b9, 0x7608c5d92b583900,
    0x767d07da7ecb62cc, 0x76f11fa1e0c9f746, 0x776455903aefd5a3, 0x77d84e466672ad5d, 0x784d3e2cb341f894, 0x78c1b4a51088f182,
    0x793594292c26e656, 0x79aa77ba8027b686, 0x7a2055e51b1882a7, 0x7a944ab297a8724b, 0x7b095d5f3d928ede, 0x7b7fe771cb7257b3,
    0x7bf4307602be5b7f, 0x7c69b5b6477e6884, 0x7ce07868c5ccfaf4, 0x7d553b370efa3b7f, 0x7dcb88cb676c8529, 0x7e41f63cb077cade,
    0x7eb7932fa79d3a43, 0x7f2f2054eb4d96ec, 0x7fa4ab7864418639,
];

fn primes() -> &'static [u64] {
    static P: std::sync::OnceLock<Vec<u64>> = std::sync::OnceLock::new();
    P.get_or_init(|| {
        let n = 104_730; // boost's prime table ends at 104,729
        let mut comp = vec![false; n];
        (2..n).filter(|&i| {
            if comp[i] {
                return false;
            }
            (i * i..n).step_by(i).for_each(|k| comp[k] = true);
            true
        })
        .map(|i| i as u64)
        .collect()
    })
}

/// boost detail::integer_power (pow<N> by squaring up to 8, then std::pow)
fn integer_power(x: f64, ex: i64) -> f64 {
    match ex {
        e if e < 0 => 1.0 / integer_power(x, -e),
        0 => 1.0,
        1 => x,
        2 => x * x,
        3 => x * x * x,
        4 => (x * x) * (x * x),
        5 => x * (x * x) * (x * x),
        6 => (x * x * x) * (x * x * x),
        7 => x * (x * x * x) * (x * x * x),
        8 => ((x * x) * (x * x)) * ((x * x) * (x * x)),
        e => x.powf(e as f64),
    }
}

/// boost detail::hypergeometric_pdf(x, r, n, N): factorials up to N = 170, prime factorisation above (boost's Lanczos branch
/// starts at N > 104,729, far beyond a gene's reads)
fn hyper_pdf(x: u64, r: u64, n: u64, nn: u64) -> f64 {
    let v = if nn <= 170 {
        let f = |k: u64| f64::from_bits(FACT[k as usize]);
        let mut result = f(n);
        let (num, den) = ([f(r), f(nn - n), f(nn - r)], [f(nn), f(x), f(n - x), f(r - x), f(nn + x - n - r)]);
        let (mut i, mut j) = (0, 0);
        while i < 3 || j < 5 {
            while j < 5 && (result >= 1.0 || i >= 3) {
                result /= den[j];
                j += 1;
            }
            while i < 3 && (result <= 1.0 || j >= 5) {
                result *= num[i];
                i += 1;
            }
        }
        result
    } else {
        let mut parts = vec![1.0f64]; // boost's list of partial products; the last is the one being multiplied
        for &p in primes().iter().take_while(|p| **p <= nn) {
            let (mut base, mut e) = (p, 0i64);
            while base <= nn {
                e += (n / base + r / base + (nn - n) / base + (nn - r) / base) as i64 - (nn / base + x / base + (n - x) / base + (r - x) / base + (nn + x - n - r) / base) as i64;
                base *= p;
            }
            if e != 0 {
                let pw = integer_power(p as f64, e);
                let cur = parts.last_mut().unwrap();
                if (pw > 1.0 && f64::MAX / pw < *cur) || (pw < 1.0 && f64::MIN_POSITIVE / pw > *cur) {
                    parts.push(pw); // would overflow / underflow: a new partial product
                } else {
                    *cur *= pw;
                }
            }
        }
        // the partial products, newest first, multiplied keeping the running product near 1
        parts.reverse();
        let next = |from: usize, big: bool| (from..parts.len()).find(|&k| (parts[k] >= 1.0) == big);
        let (mut i, mut j, mut prod) = (next(0, true), next(0, false), 1.0f64);
        while i.is_some() || j.is_some() {
            while let Some(k) = i.filter(|_| prod <= 1.0 || j.is_none()) {
                prod *= parts[k];
                i = next(k + 1, true);
            }
            while let Some(k) = j.filter(|_| prod >= 1.0 || i.is_none()) {
                prod *= parts[k];
                j = next(k + 1, false);
            }
        }
        prod
    };
    v.clamp(0.0, 1.0)
}

/// boost detail::hypergeometric_cdf_imp (invert = the complement), clamped as boost does
fn hyper_cdf(mut x: u64, r: u64, n: u64, nn: u64, mut invert: bool) -> f64 {
    let eps = f64::EPSILON;
    let mut result = 0.0;
    let mode = ((r + 1) as f64 * (n + 1) as f64 / (nn + 2) as f64).floor();
    if (x as f64) < mode {
        result = hyper_pdf(x, r, n, nn);
        let mut diff = result;
        let lower = (n + r).saturating_sub(nn);
        while diff > if invert { 1.0 } else { result } * eps {
            diff = x as f64 * (nn + x - n - r) as f64 * diff / ((1 + n - x) as f64 * (1 + r - x) as f64);
            result += diff;
            if x == lower {
                break;
            }
            x -= 1;
        }
    } else {
        invert = !invert;
        let upper = r.min(n);
        if x != upper {
            x += 1;
            result = hyper_pdf(x, r, n, nn);
            let mut diff = result;
            while x <= upper && diff > if invert { 1.0 } else { result } * eps {
                diff = (n - x) as f64 * (r - x) as f64 * diff / ((x + 1) as f64 * (nn + x + 1 - n - r) as f64);
                result += diff;
                x += 1;
            }
        }
    }
    if invert {
        result = 1.0 - result;
    }
    result.clamp(0.0, 1.0)
}

/// scipy.stats.hypergeom(M = nn, n = r good, N = n drawn) through rv_discrete: outside the support pmf 0, cdf 0 | 1, sf 1 | 0
struct Hyper {
    r: u64,
    n: u64,
    nn: u64,
}

impl Hyper {
    fn support(&self) -> (i64, i64) {
        ((self.n + self.r).saturating_sub(self.nn) as i64, self.r.min(self.n) as i64)
    }
    fn pmf(&self, k: i64) -> f64 {
        let (a, b) = self.support();
        if k < a || k > b { 0.0 } else { hyper_pdf(k as u64, self.r, self.n, self.nn) }
    }
    fn cdf(&self, k: i64) -> f64 {
        let (a, b) = self.support();
        if k >= b { 1.0 } else if k < a { 0.0 } else { hyper_cdf(k as u64, self.r, self.n, self.nn, false) }
    }
    fn sf(&self, k: i64) -> f64 {
        let (a, b) = self.support();
        if k < a { 1.0 } else if k >= b { 0.0 } else { hyper_cdf(k as u64, self.r, self.n, self.nn, true) }
    }
}

/// scipy's _binary_search_for_binom_tst: the i in [lo, hi] with f(i) <= d < f(i + 1)
fn binary_search(f: impl Fn(i64) -> f64, d: f64, mut lo: i64, mut hi: i64) -> i64 {
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let v = f(mid);
        if v < d {
            lo = mid + 1;
        } else if v > d {
            hi = mid - 1;
        } else {
            (lo, hi) = (mid, mid);
        }
    }
    if f(lo) <= d { lo } else { lo - 1 }
}

/// scipy.stats.fisher_exact([[a, b], [c, d]])[1], two-sided
pub fn fisher_p(a: u64, b: u64, c: u64, d: u64) -> f64 {
    if a + b == 0 || c + d == 0 || a + c == 0 || b + d == 0 {
        return 1.0;
    }
    let (n1, n2, n) = (a + b, c + d, a + c);
    let h = Hyper { r: n1, n, nn: n1 + n2 };
    let mode = (((n + 1) * (n1 + 1)) as f64 / (n1 + n2 + 2) as f64) as i64;
    let (a, n) = (a as i64, n as i64);
    let (pexact, pmode) = (h.pmf(a), h.pmf(mode));
    let (eps, gamma) = (1e-14, 1.0 + 1e-14);
    if (pexact - pmode).abs() / pexact.max(pmode) <= eps {
        return 1.0;
    }
    let p = if a < mode {
        let plower = h.cdf(a);
        if h.pmf(n) > pexact * gamma {
            return plower;
        }
        plower + h.sf(binary_search(|x| -h.pmf(x), -pexact * gamma, mode, n))
    } else {
        let pupper = h.sf(a - 1);
        if h.pmf(0) > pexact * gamma {
            return pupper;
        }
        pupper + h.cdf(binary_search(|x| h.pmf(x), pexact * gamma, 0, mode))
    };
    p.min(1.0)
}

/// bench/asj_copies/asj_copies.py bh: Benjamini-Hochberg q-values
fn bh(ps: &[f64]) -> Vec<f64> {
    let n = ps.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|i, j| ps[*i].partial_cmp(&ps[*j]).unwrap());
    let (mut q, mut run) = (vec![0.0; n], 1.0f64);
    for r in (1..=n).rev() {
        let i = order[r - 1];
        let v = ps[i] * n as f64 / r as f64;
        if v < run {
            run = v;
        }
        q[i] = run;
    }
    q
}

pub use rustle::py_g;

// ---- report ----

/// tools/hap_phase.py transcripts: ({gene: [(transcript, strand, sorted exons)]} of transcripts with an intron, {gene: strand})
type Tx = (String, String, Vec<Iv>);
fn transcripts(gtf: &str) -> Result<(HashMap<String, Vec<Tx>>, HashMap<String, String>)> {
    // = re.search(k + ' "([^"]*)"', s).group(1): the first occurrence
    fn attr<'a>(s: &'a str, k: &str) -> Result<&'a str> {
        rustle::gtf_attr(s, k).with_context(|| format!("no {k} in {s:?}"))
    }
    let mut ex: HashMap<String, Vec<Iv>> = HashMap::new();
    let mut meta: IndexMap<String, (String, String)> = IndexMap::new();
    for l in std::io::BufRead::lines(super::lines(gtf)?) {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let t = attr(f[8], "transcript_id")?;
            ex.entry(t.to_string()).or_default().push((rustle::int(f[3])? - 1, rustle::int(f[4])?));
            let m = (attr(f[8], "gene_id")?.to_string(), f[6].to_string());
            *meta.entry(t.to_string()).or_default() = m;
        }
    }
    let mut out: HashMap<String, Vec<Tx>> = HashMap::new();
    let mut gs = HashMap::new();
    for (t, (g, strand)) in &meta {
        let mut e = ex.remove(t).unwrap_or_default();
        if e.len() > 1 {
            e.sort();
            out.entry(g.clone()).or_default().push((t.clone(), strand.clone(), e));
        }
        gs.insert(g.clone(), strand.clone());
    }
    Ok((out, gs))
}

struct GeneRow {
    g: String,
    c: String,
    n: usize,
    h0: usize,
    h1: usize,
    ns: i64,
    p: Option<f64>,
}

struct Junction {
    g: String,
    c: String,
    j: Iv,
    u: [u64; 2],
    s: [u64; 2],
    p: f64,
    dpsi: f64,
}

struct Htx {
    g: String,
    c: String,
    t: String,
    strand: String,
    ex: Vec<Iv>,
    cnt: [u64; 3], // haplotype 0, 1, none
}

#[derive(Default)]
struct Stats {
    rd: String,
    genes: Vec<GeneRow>,
    jun: Vec<Junction>,
    htx: Vec<Htx>,
    us: String,
    nr: usize,
    na: usize,
}

/// one read of a gene: haplotype (0 | 1 | 2 = none), start, end, its chain (index into the contig's chains)
type Row = (usize, i64, i64, usize);

/// per intron on >= min reads: (intron, used by any, spanning, used [0, 1], spanning [0, 1]) (hap_phase.usage, asj_copies.junction_tests)
fn intron_use(rows: &[Row], chains: &[Vec<Iv>], min: u64) -> Vec<(Iv, u64, u64, [u64; 2], [u64; 2])> {
    let mut car: HashMap<Iv, (u64, [u64; 3])> = HashMap::new();
    for &(h, _, _, ch) in rows {
        for j in &chains[ch] {
            let e = car.entry(*j).or_default();
            e.0 += 1;
            e.1[h] += 1;
        }
    }
    let mut keep: Vec<(Iv, (u64, [u64; 3]))> = car.into_iter().filter(|(_, (n, _))| *n >= min).collect();
    keep.sort_by_key(|k| k.0);
    keep.into_iter()
        .map(|(j, (n, u))| {
            let mut s = [0u64; 3];
            for &(h, st, en, _) in rows {
                if st <= j.0 && en >= j.1 {
                    s[h] += 1;
                }
            }
            (j, n, s[0] + s[1] + s[2], [u[0], u[1]], [s[0], s[1]])
        })
        .collect()
}

/// hap_phase.contig_stats for one contig's collect table (a gene's rows are together)
fn contig_stats(d: &str, i: usize, c: &str, tx: &HashMap<String, Vec<Tx>>, extra: bool) -> Result<Stats> {
    let path = format!("{d}/{i}.tsv");
    let text = std::fs::read_to_string(&path).with_context(|| format!("read {path}"))?;
    let (mut chains, mut by_text): (Vec<Vec<Iv>>, HashMap<&str, usize>) = (Vec::new(), HashMap::new());
    let mut per: IndexMap<&str, (Vec<&str>, Vec<Row>, i64)> = IndexMap::new(); // gene -> (read names, rows, phased sites of its first row)
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() == 7, "{path}: not 7 columns: {l:?}");
        let ch = match by_text.get(f[5]) {
            Some(k) => *k,
            None => {
                let v = if f[5] == "." {
                    Vec::new()
                } else {
                    f[5].split(';').map(|x| x.split_once('-').map(|(a, b)| Ok((rustle::int(a)?, rustle::int(b)?))).context("intron")?).collect::<Result<_>>()?
                };
                chains.push(v);
                by_text.insert(f[5], chains.len() - 1);
                chains.len() - 1
            }
        };
        let h = match f[2] {
            "." => 2,
            "0" => 0,
            "1" => 1,
            x => bail!("{path}: haplotype {x:?}"),
        };
        let ns = rustle::int(f[6])?;
        let e = per.entry(f[0]).or_insert_with(|| (Vec::new(), Vec::new(), ns));
        e.0.push(f[1]);
        e.1.push((h, rustle::int(f[3])?, rustle::int(f[4])?, ch));
    }
    let mut out = Stats::default();
    for (g, (names, rows, ns)) in &per {
        let mut hc = [0usize; 3];
        for r in rows {
            hc[r.0] += 1;
        }
        out.nr += rows.len();
        out.na += hc[0] + hc[1];
        for (q, r) in names.iter().zip(rows) {
            if r.0 < 2 {
                writeln!(out.rd, "{g}\t{q}\t{}", r.0)?;
            }
        }
        let two = hc[0] >= 5 && hc[1] >= 5;
        let mut p = None;
        if two {
            // hap_phase.table_p: chains with >= 5 reads of the two haplotypes (columns in order of first sight; scipy's are a set's)
            let mut tab: IndexMap<usize, [u64; 2]> = IndexMap::new();
            for h in 0..2 {
                for r in rows.iter().filter(|r| r.0 == h) {
                    tab.entry(r.3).or_default()[h] += 1;
                }
            }
            let m: [Vec<u64>; 2] = std::array::from_fn(|h| tab.values().filter(|v| v[0] + v[1] >= 5).map(|v| v[h]).collect());
            if m[0].len() >= 2 && m.iter().all(|r| r.iter().sum::<u64>() >= 5) {
                p = Some(chi2_p(&m));
            }
            for (j, _, _, u, s) in intron_use(rows, &chains, MIN_JUNCTION_READS) {
                if s[0] == 0 || s[1] == 0 || (u[0] == s[0] && u[1] == s[1]) {
                    continue;
                }
                let p = fisher_p(u[0], s[0] - u[0], u[1], s[1] - u[1]);
                out.jun.push(Junction { g: g.to_string(), c: c.to_string(), j, u, s, p, dpsi: u[1] as f64 / s[1] as f64 - u[0] as f64 / s[0] as f64 });
            }
            if let Some(ts) = tx.get(*g) {
                let mut by: HashMap<(&[Iv], usize), u64> = HashMap::new();
                for r in rows {
                    *by.entry((&chains[r.3], r.0)).or_default() += 1;
                }
                for (t, strand, ex) in ts {
                    let chain: Vec<Iv> = rustle::introns_of(&ex).collect();
                    let cnt = std::array::from_fn(|h| by.get(&(chain.as_slice(), h)).copied().unwrap_or(0));
                    out.htx.push(Htx { g: g.to_string(), c: c.to_string(), t: t.clone(), strand: strand.clone(), ex: ex.clone(), cnt });
                }
            }
        }
        out.genes.push(GeneRow { g: g.to_string(), c: c.to_string(), n: rows.len(), h0: hc[0], h1: hc[1], ns: *ns, p });
        if extra {
            for (j, n, s, u, sh) in intron_use(rows, &chains, 3) {
                writeln!(out.us, "{g}\t{c}\t{}\t{}\t{n}\t{s}\t{}\t{}\t{}\t{}", j.0 + 1, j.1, u[0], sh[0], u[1], sh[1])?;
            }
        }
    }
    Ok(out)
}

fn editing(subs: &[String], strand: &str) -> bool {
    [("AG", "+"), ("TC", "-")].iter().any(|(e, s)| (strand == *s || strand == ".") && subs.iter().all(|x| x == e))
}

fn dense(pos: &[i64], cov: &[Iv]) -> bool {
    let (lo, hi) = (*pos.iter().min().unwrap(), pos.iter().max().unwrap() + 1);
    pos.len() >= 5 && (1000 * pos.len()) as f64 >= 10.0 * cov.iter().map(|(a, b)| 0.max(hi.min(*b) - lo.max(*a))).sum::<i64>() as f64
}

/// `--one-copy` BED rows by contig; an empty path = none.
fn bed_spans(path: &str) -> Result<HashMap<String, Vec<Iv>>> {
    let mut m: HashMap<String, Vec<Iv>> = HashMap::new();
    if !path.is_empty() {
        for l in std::fs::read_to_string(path).with_context(|| format!("read {path}"))?.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.split('\t').collect();
            anyhow::ensure!(f.len() >= 3, "{path}: not a BED row: {l:?}");
            m.entry(f[0].to_string()).or_default().push((rustle::int(f[1])?, rustle::int(f[2])?));
        }
    }
    Ok(m)
}

/// One copy in this individual: a block or a lone site there that no other rule names is no pair of alleles (register 2574).
fn one_copy(f: &'static str, pos: &[i64], one: &[Iv]) -> &'static str {
    if f.is_empty() && pos.iter().any(|p| one.iter().any(|(a, b)| a <= p && p < b)) { "onecopy" } else { f }
}

/// Register 2577: no PASS site of the gene inside the block's span, not all one editing type, every site pure (no read of a group
/// with the other group's base), the changed base on 0.3-0.7 of the block's reads. `c` = per site: group 0 reference, changed; group 1.
fn clean_third(pos: &[i64], subs: &[String], c: &[Vec<i64>], pass: &[i64]) -> bool {
    let (lo, hi) = (*pos.iter().min().unwrap(), *pos.iter().max().unwrap());
    let (alt, all): (i64, i64) = (c.iter().map(|x| x[1] + x[3]).sum(), c.iter().map(|x| x.iter().sum::<i64>()).sum());
    !pass.iter().any(|p| lo <= *p && *p <= hi)
        && !(["AG", "TC"].iter().any(|e| subs.iter().all(|s| s == e)))
        && c.iter().all(|x| x[0].min(x[1]) == 0 && x[2].min(x[3]) == 0)
        && 10 * alt >= 3 * all
        && 10 * alt <= 7 * all
}

/// hap_phase.vcf_row
#[allow(clippy::too_many_arguments)]
fn vcf_row(chrom: &str, p: i64, r: &str, alt: &str, side: i64, nsites: i64, ps: i64, gene: &str, c: &[i64], flt: &str, hap: bool) -> String {
    let (gt, ps) = if nsites > 1 { (if side == 0 { "1|0" } else { "0|1" }, ps.to_string()) } else { ("0/1", ".".to_string()) };
    let flt = if !flt.is_empty() { flt } else if nsites < 2 { "lone" } else { "PASS" };
    format!(
        "{chrom}\t{}\t.\t{r}\t{alt}\t.\t{flt}\tGENE={gene};BS={nsites}{}\tGT:PS:AD:HC\t{gt}:{ps}:{},{}:{},{},{},{}\n",
        p + 1,
        if hap { ";HAP" } else { "" },
        c[0] + c[2] + c[4],
        c[1] + c[3] + c[5],
        c[0],
        c[1],
        c[2],
        c[3]
    )
}

type Sites = HashMap<String, Vec<(i64, String, i64)>>; // gene -> (position, changed base, its haplotype)

/// hap_phase.vcf_contig: (VCF rows, sites of the genes' own haplotypes, rows by FILTER, sites written)
fn vcf_contig(d: &str, i: usize, c: &str, fa: &rustle::genome::IndexedFasta, fasta: &str, gs: &HashMap<String, String>, one: &[Iv], keep_third: bool) -> Result<(String, Sites, HashMap<&'static str, u64>, u64)> {
    let path = format!("{d}/{i}.tsv.vars");
    let text = std::fs::read_to_string(&path).with_context(|| format!("read {path}"))?;
    let mut rows: Vec<(Vec<&str>, i64, String)> = Vec::new(); // fields, position, reference base
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() == 13, "{path}: not 13 columns: {l:?}");
        let p = rustle::int(f[2])?;
        let r = fa.fetch(c, p, p + 1).with_context(|| format!("{fasta} has no contig {c}"))?;
        rows.push((f, p, String::from_utf8_lossy(&r).to_uppercase()));
    }
    let mut blk: IndexMap<(&str, &str), Vec<usize>> = IndexMap::new();
    for (k, r) in rows.iter().enumerate() {
        blk.entry((r.0[0], r.0[12])).or_default().push(k);
    }
    let sp: IndexMap<(&str, &str), Iv> = blk.iter().filter(|(_, v)| v.len() > 1).map(|(k, v)| (*k, (v.iter().map(|x| rows[*x].1).min().unwrap(), v.iter().map(|x| rows[*x].1).max().unwrap()))).collect();
    let mut cov: HashMap<String, Vec<Iv>> = HashMap::new();
    let cpath = format!("{d}/{i}.tsv.cov");
    for l in std::fs::read_to_string(&cpath).with_context(|| format!("read {cpath}"))?.lines() {
        let f: Vec<&str> = l.split_whitespace().collect();
        cov.entry(f[3].to_string()).or_default().push((rustle::int(f[1])?, rustle::int(f[2])?));
    }
    let none = Vec::new();
    let mut flt: HashMap<(&str, &str), &'static str> = HashMap::new();
    for (k, v) in &blk {
        let subs: Vec<String> = v.iter().map(|x| format!("{}{}", rows[*x].2, rows[*x].0[3])).collect();
        let pos: Vec<i64> = v.iter().map(|x| rows[*x].1).collect();
        let f = if editing(&subs, gs.get(k.0).map_or(".", |s| s.as_str())) {
            "editing"
        } else if dense(&pos, cov.get(k.0).unwrap_or(&none)) {
            "dense"
        } else if let Some(&(a, b)) = sp.get(k) {
            let kb = rustle::int(k.1)?;
            let mut third = false;
            for (j, (x, y)) in &sp {
                third |= j.0 == k.0 && rustle::int(j.1)? < kb && *x <= b && a <= *y;
            }
            if third { "third" } else { "" }
        } else {
            ""
        };
        flt.insert(*k, f);
    }
    // register 2577 (opt-in): a `third` block that is a second phase block of the gene, not a third group of reads
    let mut pass: HashMap<&str, Vec<i64>> = HashMap::new();
    for (k, v) in blk.iter().filter(|(k, v)| v.len() > 1 && flt[*k].is_empty()) {
        pass.entry(k.0).or_default().extend(v.iter().map(|x| rows[*x].1));
    }
    for (k, v) in &blk {
        let mut f = flt[k];
        if keep_third && f == "third" {
            let c: Vec<Vec<i64>> = v.iter().map(|x| rows[*x].0[6..10].iter().map(|n| rustle::int(n)).collect::<Result<_>>()).collect::<Result<_>>()?;
            let subs: Vec<String> = v.iter().map(|x| format!("{}{}", rows[*x].2, rows[*x].0[3])).collect();
            let pos: Vec<i64> = v.iter().map(|x| rows[*x].1).collect();
            if clean_third(&pos, &subs, &c, pass.get(k.0).map_or(&[][..], |p| p.as_slice())) {
                f = "";
            }
        }
        let pos: Vec<i64> = v.iter().map(|x| rows[*x].1).collect();
        flt.insert(*k, one_copy(f, &pos, one));
    }
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|x| rows[*x].1);
    let (mut sites, mut seen, mut nv, mut w): (Sites, std::collections::HashSet<i64>, HashMap<&'static str, u64>, String) = Default::default();
    for x in order {
        let (f, p, r) = &rows[x];
        let (g, n, k) = (f[0], rustle::int(f[5])?, (f[0], f[12]));
        let fl = flt[&k];
        if n > 1 && f[12] == "0" && fl.is_empty() {
            sites.entry(g.to_string()).or_default().push((*p, f[3].to_string(), rustle::int(f[4])?));
        }
        if !seen.insert(*p) {
            continue; // two genes at one position: the first is written
        }
        *nv.entry(if !fl.is_empty() { fl } else if n < 2 { "lone" } else { "PASS" }).or_default() += 1;
        let c6: Vec<i64> = f[6..12].iter().map(|v| rustle::int(v)).collect::<Result<_>>()?;
        let ps = blk[&k].iter().map(|y| rows[*y].1).min().unwrap() + 1;
        w.push_str(&vcf_row(c, *p, r, f[3], rustle::int(f[4])?, n, ps, g, &c6, fl, n > 1 && f[12] == "0"));
    }
    Ok((w, sites, nv, seen.len() as u64))
}

/// hap_phase.hap_seq without indels
fn hap_seq(seqs: &[Vec<u8>], ex: &[Iv], sites: &[&(i64, String, i64)], h: i64, strand: &str) -> String {
    let mut q: Vec<u8> = Vec::new();
    for (s, (a, b)) in seqs.iter().zip(ex) {
        let mut e: Vec<u8> = s.to_ascii_uppercase();
        for (p, base, side) in sites {
            if a <= p && p < b && *side == h {
                e[(p - a) as usize] = base.as_bytes()[0]; // a changed base is one letter
            }
        }
        q.extend(e);
    }
    if strand == "-" {
        q.reverse();
        for x in &mut q {
            *x = match *x {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                o => o,
            };
        }
    }
    String::from_utf8_lossy(&q).into_owned()
}

const VCF_HEAD: &str = concat!(
    "##FILTER=<ID=lone,Description=\"A site that links to no other site: nothing confirms it; not phased\">\n",
    "##FILTER=<ID=editing,Description=\"Every site of the block is A>G on the transcript strand: edited against unedited reads, not two haplotypes\">\n",
    "##FILTER=<ID=dense,Description=\"A block of 5 or more sites at 10 or more per kb of covered sequence: a second sequence at the place (another copy, reads of another sample), not an allele\">\n",
    "##FILTER=<ID=onecopy,Description=\"The place has one copy in this individual (--one-copy BED): two groups of reads there are not two alleles\">\n",
    "##FILTER=<ID=third,Description=\"The block lies inside the span of an earlier block of the gene: a third group of reads at one place (another copy, or editing)\">\n",
    "##INFO=<ID=HAP,Number=0,Type=Flag,Description=\"The block is the gene's two haplotypes of PREFIX.hap.reads.tsv.gz (same numbers)\">\n",
    "##INFO=<ID=GENE,Number=1,Type=String,Description=\"Gene of the assembly\">\n##INFO=<ID=BS,Number=1,Type=Integer,Description=\"Linked sites in the block (phase set)\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype; left allele = haplotype 0 of the block\">\n",
    "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set: position of the first site of the block\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reads with the reference base, with the changed base\">\n",
    "##FORMAT=<ID=HC,Number=4,Type=Integer,Description=\"Reads of haplotype 0 of the block with the reference base, with the changed base; the same for haplotype 1\">\n",
);

use rustle::create;

/// hap_phase.phased: the products of HAP_FASTA; returns the log's tail
fn phased(a: &Args, chroms: &[String], d: &str, htx: &[Htx], gs: &HashMap<String, String>, pool: &rayon::ThreadPool) -> Result<String> {
    let (prefix, fasta) = (a.prefix, a.fasta);
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let len: HashMap<String, u64> = contigs_of(a.bam)?.into_iter().collect();
    let mut w = create(&format!("{prefix}.hap.vcf.tmp"))?;
    write!(w, "##fileformat=VCFv4.2\n##source=rustle haplotypes (hap_phase.py)\n##reference={fasta}\n")?;
    for c in chroms {
        writeln!(w, "##contig=<ID={c},length={}>", len[c])?;
    }
    let base = prefix.rsplit('/').next().unwrap_or(prefix);
    write!(w, "{VCF_HEAD}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{base}\n")?;
    let one = bed_spans(a.one_copy)?;
    let parts: Vec<_> = pool.install(|| chroms.par_iter().enumerate().map(|(i, c)| vcf_contig(d, i, c, &fa, fasta, gs, one.get(c).map_or(&[][..], |v| v.as_slice()), a.keep_clean_third)).collect::<Result<_>>())?;
    let (mut sites, mut nv, mut seen): (Sites, HashMap<&str, u64>, u64) = Default::default();
    for (text, st, n, s) in parts {
        w.write_all(text.as_bytes())?;
        sites.extend(st);
        for (k, v) in n {
            *nv.entry(k).or_default() += v;
        }
        seen += s;
    }
    w.flush()?;
    let mut w = create(&format!("{prefix}.hap.callable.bed.tmp"))?;
    for i in 0..chroms.len() {
        let path = format!("{d}/{i}.tsv.cov");
        let text = std::fs::read_to_string(&path).with_context(|| format!("read {path}"))?;
        let mut ls: Vec<(i64, &str)> = text.split_inclusive('\n').map(|l| Ok((rustle::int(l.split('\t').nth(1).context("cov")?)?, l))).collect::<Result<_>>()?;
        ls.sort_by_key(|x| x.0);
        for (_, l) in ls {
            w.write_all(l.as_bytes())?;
        }
    }
    w.flush()?;
    let mut nt = 0;
    let (mut tab, mut gt, mut fo) = (create(&format!("{prefix}.hap.transcripts.tsv.tmp"))?, create(&format!("{prefix}.hap.gtf.tmp"))?, create(&format!("{prefix}.hap.fa.tmp"))?);
    tab.write_all(b"gene\ttranscript\tchrom\tstrand\thaplotype0_reads\thaplotype1_reads\tunassigned_reads\tlinked_sites_in_gene\tlinked_sites_in_exons\n")?;
    let none = Vec::new();
    for x in htx {
        let (g, c, t, strand, ex, cnt) = (&x.g, &x.c, &x.t, &x.strand, &x.ex, &x.cnt);
        let sg = sites.get(g).unwrap_or(&none);
        let inx: Vec<&(i64, String, i64)> = sg.iter().filter(|s| ex.iter().any(|(a, b)| *a <= s.0 && s.0 < *b)).collect();
        writeln!(tab, "{g}\t{t}\t{c}\t{strand}\t{}\t{}\t{}\t{}\t{}", cnt[0], cnt[1], cnt[2], sg.len(), inx.len())?;
        if sg.is_empty() {
            continue;
        }
        let seqs: Vec<Vec<u8>> = ex.iter().map(|(a, b)| fa.fetch(c, *a, *b).with_context(|| format!("{fasta} has no contig {c}"))).collect::<Result<_>>()?;
        for h in 0..2usize {
            if cnt[h] < MIN_HAP_READS {
                continue;
            }
            nt += 1;
            let at = format!("gene_id \"{g}\"; transcript_id \"{t}.h{h}\"; source_transcript \"{t}\"; haplotype \"{h}\"; haplotype_reads \"{}\"; other_haplotype_reads \"{}\"; linked_sites \"{}\";", cnt[h], cnt[1 - h], inx.len());
            writeln!(gt, "{c}\trustle_hap\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at}", ex[0].0 + 1, ex[ex.len() - 1].1)?;
            for (a, b) in ex {
                writeln!(gt, "{c}\trustle_hap\texon\t{}\t{b}\t.\t{strand}\t.\t{at}", a + 1)?;
            }
            writeln!(fo, ">{t}.h{h} gene={g} haplotype={h} reads={} linked_sites={}\n{}", cnt[h], inx.len(), hap_seq(&seqs, ex, &inx, h as i64, strand))?;
        }
    }
    for f in [&mut tab, &mut gt, &mut fo] {
        f.flush()?;
    }
    let n = |k: &str| nv.get(k).copied().unwrap_or(0);
    let ds = n("dense") as f64 / 1.max(n("dense") + n("PASS")) as f64; // 0.03-0.06 in five clean libraries, 0.32 in one with reads of another species (row 2332)
    let warn = if ds >= 0.15 && n("dense") + n("PASS") >= 200 {
        format!("; WARNING: dense blocks hold {ds:.2} of the block sites (0.03-0.06 in clean libraries): reads of another sample or species in this library? PASS is not reliable here; see HAP_MAX_SUBS")
    } else {
        String::new()
    };
    Ok(format!(
        "{warn}; phased products: {seen} sites in {prefix}.hap.vcf ({}), {nt} transcripts by haplotype in {prefix}.hap.gtf",
        ["PASS", "dense", "third", "editing", "lone", "onecopy"].iter().filter(|k| **k != "onecopy" || n(k) > 0).map(|k| format!("{k} {}", n(k))).collect::<Vec<_>>().join(", ")
    ))
}

/// The first 200 primary or supplementary records with a CIGAR have no M (hap_phase.report's check): the sites are the X operations
fn check_eqx(bam: &str) -> Result<()> {
    let mut reader = rustle::bam::open_bam(bam, 1).with_context(|| format!("open {bam}"))?;
    reader.read_header()?;
    let (mut rec, mut n) = (noodles_bam::Record::default(), 0);
    while n < 200 && reader.read_record(&mut rec)? > 0 {
        if rec.cigar().is_empty() || rec.flags().is_secondary() {
            continue;
        }
        for op in rec.cigar().iter() {
            if op?.kind() == Kind::Match {
                eprintln!("hap_phase: {bam} has M in its CIGARs; map with --eqx (= / X)");
                std::process::exit(1);
            }
        }
        n += 1;
    }
    Ok(())
}

pub fn hap_report(a: &Args) -> Result<()> {
    let prefix = a.prefix;
    check_eqx(a.bam)?;
    // the BAM header's (= FASTA's) contig order
    let mut named = std::collections::HashSet::new();
    for l in std::io::BufRead::split(super::lines(a.gtf)?, b'\n') {
        let l = l?;
        if l.first() != Some(&b'#') {
            named.insert(String::from_utf8_lossy(l.split(|x| *x == b'\t').next().unwrap_or(&[])).into_owned());
        }
    }
    let chroms: Vec<String> = contigs_of(a.bam)?.into_iter().map(|(c, _)| c).filter(|c| named.contains(c)).collect();
    let d = format!("{prefix}.hap.d");
    std::fs::create_dir_all(&d).with_context(|| format!("create {d}"))?;
    std::fs::write(format!("{d}/contigs"), chroms.iter().map(|c| format!("{c}\n")).collect::<String>())?;
    hap_collect::hap_collect(a.gtf, a.bam, &format!("{d}/contigs"), &d, a.fam, &a.rules, a.threads)?;
    std::fs::remove_file(format!("{d}/contigs"))?;
    let (tx, gs) = if a.fasta.is_empty() { Default::default() } else { transcripts(a.gtf)? };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(a.threads.max(1)).build()?;
    let parts: Vec<Stats> = pool.install(|| chroms.par_iter().enumerate().map(|(i, c)| contig_stats(&d, i, c, &tx, a.extra)).collect::<Result<_>>())?;
    {
        let path = format!("{prefix}.hap.reads.tsv.gz.tmp");
        let mut w = std::io::BufWriter::new(flate2::write::GzEncoder::new(std::fs::File::create(&path).with_context(|| format!("create {path}"))?, flate2::Compression::default()));
        w.write_all(b"gene\tread\thaplotype\n")?;
        for p in &parts {
            w.write_all(p.rd.as_bytes())?;
        }
        w.into_inner().map_err(|e| e.into_error())?.finish()?;
    }
    for i in 0..chroms.len() {
        std::fs::remove_file(format!("{d}/{i}.tsv"))?;
    }
    if a.extra {
        let mut w = create(&format!("{prefix}.hap.usage.tsv.tmp"))?;
        w.write_all(b"gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\n")?;
        for p in &parts {
            w.write_all(p.us.as_bytes())?;
        }
        w.flush()?;
        let mut w = create(&format!("{prefix}.hap.sites.tsv.tmp"))?;
        w.write_all(b"gene\tchrom\tposition\tchanged_base\thaplotype_of_changed_base\n")?;
        for i in 0..chroms.len() {
            w.write_all(&std::fs::read(format!("{d}/{i}.tsv.sites"))?)?;
        }
        w.flush()?;
    }
    let (mut genes, mut jun, mut htx, mut nr, mut na) = (Vec::new(), Vec::new(), Vec::new(), 0, 0);
    for p in parts {
        genes.extend(p.genes);
        jun.extend(p.jun);
        htx.extend(p.htx);
        nr += p.nr;
        na += p.na;
    }
    let more = if a.fasta.is_empty() { String::new() } else { phased(a, &chroms, &d, &htx, &gs, &pool)? };
    for i in 0..chroms.len() {
        for x in ["sites", "vars", "cov", "indels"] {
            let f = format!("{d}/{i}.tsv.{x}");
            if x != "indels" || std::path::Path::new(&f).exists() {
                std::fs::remove_file(&f).with_context(|| format!("remove {f}"))?;
            }
        }
    }
    std::fs::remove_dir(&d).with_context(|| format!("remove {d}"))?;
    let nt = genes.iter().filter(|x| x.p.is_some()).count();
    let (mut ni, mut nj) = (0, 0);
    let mut w = create(&format!("{prefix}.hap.genes.tsv.tmp"))?;
    w.write_all(b"gene\tchrom\treads\thaplotype0_reads\thaplotype1_reads\tphased_sites\tisoform_use_p\tisoform_use_call\n")?;
    for x in &genes {
        let call = x.p.is_some_and(|p| p < 0.05 / nt as f64);
        ni += usize::from(call);
        let (p, cl) = x.p.map_or(("NA".to_string(), "NA".to_string()), |p| (py_g(p, 3), u8::from(call).to_string()));
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{p}\t{cl}", x.g, x.c, x.n, x.h0, x.h1, x.ns)?;
    }
    w.flush()?;
    let qs = bh(&jun.iter().map(|t| t.p).collect::<Vec<_>>());
    let mut w = create(&format!("{prefix}.hap.junctions.tsv.tmp"))?;
    w.write_all(b"gene\tchrom\tintron_start\tintron_end\tused0\tspanning0\tused1\tspanning1\tp\tq\tdifference\tcall\n")?;
    for (t, q) in jun.iter().zip(&qs) {
        let call = *q < Q_MAX && t.dpsi.abs() >= DPSI_MIN;
        nj += usize::from(call);
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}", t.g, t.c, t.j.0 + 1, t.j.1, t.u[0], t.s[0], t.u[1], t.s[1], py_g(t.p, 3), py_g(*q, 3), t.dpsi, u8::from(call))?;
    }
    w.flush()?;
    drop(w);
    // every product under its final name only now, hap.genes.tsv last (hap_phase.report)
    for x in ["usage.tsv", "sites.tsv", "vcf", "callable.bed", "transcripts.tsv", "gtf", "fa", "reads.tsv.gz", "junctions.tsv", "genes.tsv"] {
        let t = format!("{prefix}.hap.{x}.tmp");
        if std::path::Path::new(&t).exists() {
            std::fs::rename(&t, format!("{prefix}.hap.{x}")).with_context(|| format!("rename {t}"))?;
        }
    }
    println!(
        "{} genes with >= 20 reads, two haplotypes in {}, {na} of {nr} reads assigned; isoform use differs in {ni} of {nt} genes; {nj} allele-specific junctions of {} tested{more}",
        genes.len(),
        genes.iter().filter(|x| x.h0 >= 5 && x.h1 >= 5).count(),
        jun.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// src/testdata/hap_stats_scipy.tsv: 2,000 random 2 x k tables (k 2-8, columns and rows >= 5 reads, as table_p asks) with
    /// scipy 1.18.1's `repr(chi2_contingency(m)[1])`, and 3,000 junction tables [[u0, s0 - u0], [u1, s1 - u1]] (spanning reads up
    /// to 2,000, a sixth with s0 = s1, a fifth near-mirrored, a fifth with nearly every read using the intron; the first six are
    /// human WTC11 junctions whose p is a three-digit decimal tie) with `repr(fisher_exact(t)[1])`; random.Random(2026), bench
    /// env, 2026-12-18. Fisher: every value bit for bit. Chi-square: every printed `.3g`, every normal value to 1e-13 relative.
    #[test]
    fn p_values_are_scipys() {
        let (mut n, mut worst) = (0, 0.0f64);
        for l in include_str!("../testdata/hap_stats_scipy.tsv").lines() {
            let f: Vec<&str> = l.split('\t').collect();
            let t: Vec<u64> = f[1].split(',').map(|x| x.parse().unwrap()).collect();
            let want: f64 = f[2].parse().unwrap();
            if f[0] == "fisher" {
                assert_eq!(fisher_p(t[0], t[1], t[2], t[3]).to_bits(), want.to_bits(), "{l}");
            } else {
                let k = t.len() / 2;
                let got = chi2_p(&[t[..k].to_vec(), t[k..].to_vec()]);
                assert_eq!(py_g(got, 3), py_g(want, 3), "{l}: {got:e}");
                if want >= f64::MIN_POSITIVE {
                    worst = worst.max((got - want).abs() / want);
                }
            }
            n += 1;
        }
        assert!(n == 5000 && worst < 1e-13, "{n} cases, chi-square worst relative error {worst:e}");
    }

    #[test]
    fn python_g_format() {
        let cases = [
            (0.0, "0"),
            (1.0, "1"),
            (0.125, "0.125"),
            (0.0625, "0.0625"),
            (1.0625, "1.06"),
            (2.675, "2.67"),
            (12.5, "12.5"),
            (125.0, "125"),
            (1250.0, "1.25e+03"),
            (1235.0, "1.24e+03"),
            (999.5, "1e+03"),
            (9.995, "9.99"),
            (0.0001, "0.0001"),
            (0.00012345, "0.000123"),
            (0.000099999, "0.0001"),
            (0.00001234, "1.23e-05"),
            (3.63e-287, "3.63e-287"),
            (5e-324, "4.94e-324"),
            (1e100, "1e+100"),
            (0.05, "0.05"),
            (1.0 / 3.0, "0.333"),
            (0.99999, "1"),
        ];
        for (v, s) in cases {
            assert_eq!(py_g(v, 3), s, "{v:e}");
        }
        assert_eq!((py_g(0.125, 2), py_g(0.375, 2), py_g(12.5, 2), py_g(125.0, 2)), ("0.12".into(), "0.38".into(), "12".into(), "1.2e+02".into()));
        assert_eq!((format!("{:.3}", 0.0625), format!("{:.3}", -0.0001), format!("{:.3}", 0.0005)), ("0.062".into(), "-0.000".into(), "0.001".into())); // as Python's .3f
    }

    #[test]
    fn numpy_sum_and_bh() {
        assert_eq!(np_sum(&[0.1; 10]), 0.0 + ((((0.1 + 0.1) + (0.1 + 0.1)) + ((0.1 + 0.1) + (0.1 + 0.1))) + 0.1) + 0.1);
        assert_eq!(bh(&[0.01, 0.04, 0.03, 0.2]), [0.04, 0.16 / 3.0, 0.16 / 3.0, 0.2]); // asj_copies.bh
        assert!(editing(&["AG".into(), "AG".into()], "+") && editing(&["TC".into()], "-") && !editing(&["AG".into()], "-") && !editing(&["AG".into(), "TC".into()], "."));
        assert!(dense(&[100, 110, 120, 130, 140], &[(0, 1000)]) && !dense(&[100, 300, 500, 700, 900], &[(0, 1000)]) && dense(&[100, 300, 500, 700, 900], &[(0, 150), (850, 1000)]));
    }

    /// hap_phase.py --selftest: hap_seq and vcf_row
    #[test]
    fn rows_and_sequences() {
        let s = [(11, "T".to_string(), 0), (21, "G".to_string(), 1), (50, "A".to_string(), 0)];
        let r: Vec<&(i64, String, i64)> = s.iter().collect();
        let seqs = [b"acgt".to_vec(), b"ttaa".to_vec()];
        assert_eq!(hap_seq(&seqs, &[(10, 14), (20, 24)], &r, 0, "+"), "ATGTTTAA");
        assert_eq!(hap_seq(&seqs, &[(10, 14), (20, 24)], &r[..2], 1, "-"), "TTCAACGT");
        assert_eq!(vcf_row("c", 9, "A", "G", 1, 3, 4, "g1", &[5, 0, 1, 6, 2, 2], "", false), "c\t10\t.\tA\tG\t.\tPASS\tGENE=g1;BS=3\tGT:PS:AD:HC\t0|1:4:8,8:5,0,1,6\n");
        let c = |v: &[[i64; 4]]| v.iter().map(|x| x.to_vec()).collect::<Vec<_>>();
        let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        assert!(clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[0, 6, 6, 0], [0, 5, 7, 0]]), &[5, 25]));
        assert!(!clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[0, 6, 6, 0], [0, 5, 7, 0]]), &[15]), "a PASS site inside");
        assert!(!clean_third(&[10, 20], &s(&["AG", "AG"]), &c(&[[0, 6, 6, 0], [0, 5, 7, 0]]), &[]), "all editing type");
        assert!(!clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[1, 6, 6, 0], [0, 5, 7, 0]]), &[]), "impure");
        assert!(!clean_third(&[10, 20], &s(&["AG", "CT"]), &c(&[[0, 2, 9, 0], [0, 2, 9, 0]]), &[]), "share under 0.3");
        assert_eq!([one_copy("", &[5, 30], &[(30, 40)]), one_copy("", &[5, 40], &[(30, 40)]), one_copy("editing", &[30], &[(30, 40)]), one_copy("", &[30], &[])], ["onecopy", "", "editing", ""]);
        assert!(vcf_row("c", 9, "A", "G", 0, 1, 10, "g1", &[0; 6], "", false).contains("\tlone\t") && vcf_row("c", 9, "A", "G", 0, 1, 10, "g1", &[0; 6], "", false).contains("0/1:.:"));
    }
}

//! The tests of `rustle hap-phase`, with scipy's values.
//! Fisher's exact test (two-sided) is scipy 1.18.1's bit for bit (its algorithm over boost's hypergeometric functions);
//! chi2_contingency (Yates at one degree of freedom) is scipy's statistic bit for bit and its chi-square tail to about 1e-14
//! relative (cephes igamc's branches, lgamma for the prefactor): the same three printed digits (`.3g`) unless a value sits
//! within that of a rounding edge.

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
pub fn chi2_p(m: &[Vec<u64>; 2]) -> f64 {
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
    igamc((k - 1) as f64 / 2.0, rustle::psum(&terms) / 2.0)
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

/// Benjamini-Hochberg q-values
pub fn bh(ps: &[f64]) -> Vec<f64> {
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

#[cfg(test)]
mod tests {
    use super::*;
    use rustle::py_g;

    /// src/testdata/hap_stats_scipy.tsv: 2,000 random 2 x k tables (k 2-8, columns and rows >= 5 reads, as table_p asks) with
    /// scipy 1.18.1's `repr(chi2_contingency(m)[1])`, and 3,000 junction tables [[u0, s0 - u0], [u1, s1 - u1]] (spanning reads up
    /// to 2,000, a sixth with s0 = s1, a fifth near-mirrored, a fifth with nearly every read using the intron; the first six are
    /// human WTC11 junctions whose p is a three-digit decimal tie) with `repr(fisher_exact(t)[1])`; random.Random(2026), bench
    /// env, 2026-12-18. Fisher: every value bit for bit. Chi-square: every printed `.3g`, every normal value to 1e-13 relative.
    #[test]
    fn p_values_are_scipys() {
        let (mut n, mut worst) = (0, 0.0f64);
        for l in include_str!("../../testdata/hap_stats_scipy.tsv").lines() {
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
        assert_eq!(rustle::psum(&[0.1; 10]), 0.0 + ((((0.1 + 0.1) + (0.1 + 0.1)) + ((0.1 + 0.1) + (0.1 + 0.1))) + 0.1) + 0.1);
        assert_eq!(bh(&[0.01, 0.04, 0.03, 0.2]), [0.04, 0.16 / 3.0, 0.16 / 3.0, 0.2]);
        assert_eq!(bh(&[0.01, 0.04, 0.03]), [0.03, 0.04, 0.04]);
    }
}

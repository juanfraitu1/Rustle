//! The tests of `rustle usage`, on count tables in TSV: `prep` (which units are tested), `test` (two groups, closed form), `glm` (a
//! design matrix), `gene` (Simes per gene), `leafcutter` (its input files). First written in Python with numpy and scipy
//! (tools/usage_test.py, usage_extra.py, until 2026-12-24); every table agrees with it to the printed six digits.
//!
//! The model (satuRn's, Gilis 2021): reads of the transcript + 1 against reads of the gene's others + 1, quasi-binomial with one
//! proportion per group (`test`: summed reads over summed totals) or per column of a design (`glm`: IRLS). Dispersion = Pearson
//! chi-square / residual df, shrunk to a common prior (limma's squeezeVar), t-test on residual + prior df, and from 500 units on
//! p-values re-scaled against an empirical null (locfdr's maximum likelihood on the middle of the z-scores).
//!
//! Copied from numpy / scipy: the pairwise sum (means and variances), the linear quantile, and the special functions (digamma,
//! Hurwitz zeta for polygamma, erfc via libm, the regularised incomplete beta for t and F tails).

use std::collections::HashMap;
use std::io::Write;
use std::process::exit;

pub const FDR: f64 = 0.05;
pub const MIN_DIFF: f64 = 0.1;
const MIN_PLAIN: usize = 10;
/// row 2672: a gene shares reads with another when at least this part of its reads fits the other equally well
const SHARED: f64 = 0.2;
const MIN_READS: f64 = 5.0; // prep: this many reads of a transcript ...
const MIN_LIBS: usize = 2; // ... in this many libraries,
const MIN_GENE: f64 = 10.0; // and this many of its gene's kept transcripts in every library

pub fn die(msg: String) -> ! {
    eprintln!("{msg}");
    exit(1)
}

pub fn read(path: &str) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| die(format!("usage: {path}: {e}")))
}

fn write_atomic(path: &str, body: &[u8]) {
    let tmp = format!("{path}.tmp");
    std::fs::write(&tmp, body).and_then(|_| std::fs::rename(&tmp, path)).unwrap_or_else(|e| die(format!("usage: {path}: {e}")));
}

// ---------------------------------------------------------------- Python / numpy behaviour
/// Python's f"{v:.6g}"
fn g6(v: f64) -> String {
    gfmt(v, 6)
}

use rustle::py_g as gfmt;

use rustle::psum;

pub(crate) fn mean(a: &[f64]) -> f64 {
    psum(a) / a.len() as f64
}

/// numpy var(ddof=1)
fn var1(a: &[f64]) -> f64 {
    let m = mean(a);
    psum(&a.iter().map(|v| (v - m) * (v - m)).collect::<Vec<_>>()) / (a.len() - 1) as f64
}

/// numpy.quantile(x, q), method linear, on a sorted copy
pub(crate) fn quantile(sorted: &[f64], q: f64) -> f64 {
    let v = (sorted.len() - 1) as f64 * q;
    let lo = v.floor() as usize;
    let (a, b, t) = (sorted[lo], sorted[(lo + 1).min(sorted.len() - 1)], v - v.floor());
    if t >= 0.5 { b - (b - a) * (1.0 - t) } else { a + (b - a) * t }
}

pub(crate) fn median(a: &[f64]) -> f64 {
    let mut s = a.to_vec();
    s.sort_by(|x, y| x.total_cmp(y));
    let n = s.len();
    if n % 2 == 1 { s[n / 2] } else { (s[n / 2 - 1] + s[n / 2]) / 2.0 }
}

/// Benjamini-Hochberg (numpy argsort of -p puts nan last)
pub fn bh(p: &[f64]) -> Vec<f64> {
    let n = p.len();
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by(|&a, &b| match (p[a].is_nan(), p[b].is_nan()) {
        (true, true) => std::cmp::Ordering::Equal,
        (true, false) => std::cmp::Ordering::Greater,
        (false, true) => std::cmp::Ordering::Less,
        _ => (-p[a]).total_cmp(&-p[b]),
    });
    let mut q = vec![0.0; n];
    let mut run = f64::INFINITY;
    for (k, &i) in o.iter().enumerate() {
        let v = p[i] * n as f64 / (n - k) as f64;
        run = if run.is_nan() || v.is_nan() { f64::NAN } else { run.min(v) };
        q[i] = run;
    }
    q
}

// ---------------------------------------------------------------- special functions
const BERN: [f64; 12] = [
    1.0 / 6.0, -1.0 / 30.0, 1.0 / 42.0, -1.0 / 30.0, 5.0 / 66.0, -691.0 / 2730.0, 7.0 / 6.0, -3617.0 / 510.0,
    43867.0 / 798.0, -174611.0 / 330.0, 854513.0 / 138.0, -236364091.0 / 2730.0,
];

fn digamma(mut x: f64) -> f64 {
    let mut r = 0.0;
    while x < 10.0 {
        r -= 1.0 / x;
        x += 1.0;
    }
    let x2 = 1.0 / (x * x);
    let mut s = 0.0;
    let mut p = x2;
    for (k, b) in BERN.iter().enumerate().take(8) {
        s += b / (2.0 * (k + 1) as f64) * p;
        p *= x2;
    }
    r + x.ln() - 0.5 / x - s
}

/// Hurwitz zeta(s, x), s > 1, x > 0: Euler-Maclaurin (as cephes zeta)
fn hurwitz(s: f64, x: f64) -> f64 {
    const N: usize = 9;
    let mut sum = 0.0;
    for k in 0..N {
        sum += (x + k as f64).powf(-s);
    }
    let a = x + N as f64;
    sum += a.powf(1.0 - s) / (s - 1.0) + 0.5 * a.powf(-s);
    let mut fact = s / a.powf(s + 1.0); // s (s+1) ... (s+2j-2) / a^(s+2j-1), j = 1
    let mut twoj_fact = 2.0; // (2j)!
    for (j, b) in BERN.iter().enumerate() {
        let t = b / twoj_fact * fact;
        sum += t;
        if (t / sum).abs() < 1e-17 {
            break;
        }
        let j2 = 2.0 * (j + 1) as f64;
        fact *= (s + j2 - 1.0) * (s + j2) / (a * a);
        twoj_fact *= (j2 + 1.0) * (j2 + 2.0);
    }
    sum
}

fn trigamma(x: f64) -> f64 {
    hurwitz(2.0, x)
}

fn tetragamma(x: f64) -> f64 {
    -2.0 * hurwitz(3.0, x)
}

fn norm_sf(x: f64) -> f64 {
    0.5 * libm::erfc(x / std::f64::consts::SQRT_2)
}

fn norm_cdf(x: f64) -> f64 {
    0.5 * libm::erfc(-x / std::f64::consts::SQRT_2)
}

fn norm_pdf(x: f64) -> f64 {
    (-0.5 * x * x).exp() / (2.0 * std::f64::consts::PI).sqrt()
}

/// normal quantile: Acklam's start, then Halley steps on erfc to full precision
fn norm_ppf(p: f64) -> f64 {
    if p.is_nan() || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return f64::NEG_INFINITY;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    const A: [f64; 6] = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2, 1.383577518672690e2, -3.066479806614716e1, 2.506628277459239];
    const B: [f64; 5] = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2, 6.680131188771972e1, -1.328068155288572e1];
    const C: [f64; 6] = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const D: [f64; 4] = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996, 3.754408661907416];
    let pl = 0.02425;
    let mut x = if p < pl {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= 1.0 - pl {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };
    for _ in 0..3 {
        // error in the tail that keeps precision
        let e = if x < 0.0 { norm_cdf(x) - p } else { (1.0 - p) - norm_sf(x) };
        let u = e / norm_pdf(x);
        if !u.is_finite() {
            break;
        }
        x -= u / (1.0 + x * u / 2.0);
    }
    x
}

fn lbeta(a: f64, b: f64) -> f64 {
    libm::lgamma(a) + libm::lgamma(b) - libm::lgamma(a + b)
}

/// regularised incomplete beta I_x(a, b); `y` = 1 - x given separately so no precision is lost near 1
fn incbet(a: f64, b: f64, x: f64, y: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if y <= 0.0 {
        return 1.0;
    }
    if x > (a + 1.0) / (a + b + 2.0) {
        return 1.0 - incbet(b, a, y, x);
    }
    let front = (a * x.ln() + b * y.ln() - lbeta(a, b)).exp() / a;
    // Lentz's continued fraction
    let tiny = 1e-300;
    let (mut c, mut d) = (1.0, 1.0 - (a + b) * x / (a + 1.0));
    if d.abs() < tiny {
        d = tiny;
    }
    d = 1.0 / d;
    let mut f = d;
    for m in 1..400 {
        let m = m as f64;
        let num = m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m));
        d = 1.0 + num * d;
        d = if d.abs() < tiny { 1.0 / tiny } else { 1.0 / d };
        c = 1.0 + num / c;
        if c.abs() < tiny {
            c = tiny;
        }
        f *= d * c;
        let num = -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0));
        d = 1.0 + num * d;
        d = if d.abs() < tiny { 1.0 / tiny } else { 1.0 / d };
        c = 1.0 + num / c;
        if c.abs() < tiny {
            c = tiny;
        }
        let del = d * c;
        f *= del;
        if (del - 1.0).abs() < 1e-16 {
            break;
        }
    }
    front * f
}

/// upper regularised incomplete gamma Q(a, x)
fn gammq(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let lg = (-x + a * x.ln() - libm::lgamma(a)).exp();
    if x < a + 1.0 {
        let (mut ap, mut sum, mut del) = (a, 1.0 / a, 1.0 / a);
        for _ in 0..1000 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-17 {
                break;
            }
        }
        1.0 - sum * lg
    } else {
        let tiny = 1e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / tiny;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..1000 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < tiny {
                d = tiny;
            }
            c = b + an / c;
            if c.abs() < tiny {
                c = tiny;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-16 {
                break;
            }
        }
        lg * h
    }
}

/// scipy stats.t.sf(t, df) for t >= 0 (df = inf: the normal tail)
pub(crate) fn t_sf(t: f64, df: f64) -> f64 {
    if df.is_infinite() {
        return norm_sf(t);
    }
    let t2 = t * t;
    0.5 * incbet(df / 2.0, 0.5, df / (df + t2), t2 / (df + t2))
}

/// scipy stats.f.sf(f, q, d); d = inf: the chi-square tail of f * q (the script does the same)
fn f_sf(f: f64, q: f64, d: f64) -> f64 {
    if d.is_infinite() {
        return gammq(q / 2.0, f * q / 2.0);
    }
    if f <= 0.0 {
        return 1.0;
    }
    incbet(d / 2.0, q / 2.0, d / (d + q * f), q * f / (d + q * f))
}

// ---------------------------------------------------------------- small dense algebra
pub(crate) type Mat = Vec<Vec<f64>>;

/// LAPACK-style LU with partial pivoting; solves A x = b for every column of `bs`
fn solve(a: &Mat, bs: &Mat) -> Option<Mat> {
    let n = a.len();
    let mut m = a.clone();
    let mut b = bs.clone();
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| m[i][k].abs().total_cmp(&m[j][k].abs()).then(j.cmp(&i)))?;
        if m[p][k] == 0.0 {
            return None;
        }
        m.swap(k, p);
        b.swap(k, p);
        for i in k + 1..n {
            let f = m[i][k] / m[k][k];
            for j in k..n {
                m[i][j] -= f * m[k][j];
            }
            for j in 0..b[i].len() {
                b[i][j] -= f * b[k][j];
            }
        }
    }
    for k in (0..n).rev() {
        for j in 0..b[k].len() {
            let mut s = b[k][j];
            for i in k + 1..n {
                s -= m[k][i] * b[i][j];
            }
            b[k][j] = s / m[k][k];
        }
    }
    Some(b)
}

fn solve_vec(a: &Mat, v: &[f64]) -> Option<Vec<f64>> {
    solve(a, &v.iter().map(|x| vec![*x]).collect()).map(|r| r.into_iter().map(|x| x[0]).collect())
}

pub(crate) fn inv(a: &Mat) -> Option<Mat> {
    let n = a.len();
    solve(a, &(0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect())
}

/// rank by elimination with full pivoting
// shortcut: numpy uses the SVD with tol = largest singular value x max(rows, cols) x eps; designs are 0 / 1 or plain
// numbers, where both agree; switch to an SVD if a covariate ever makes a near-collinear design
pub(crate) fn rank(x: &Mat) -> usize {
    let mut m = x.clone();
    let (rows, cols) = (m.len(), m[0].len());
    let scale = m.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs())).max(1e-300);
    let tol = scale * rows.max(cols) as f64 * f64::EPSILON * 16.0;
    let mut r = 0;
    let mut used = vec![false; cols];
    for _ in 0..cols.min(rows) {
        let mut best = (0.0, 0, 0);
        for (i, row) in m.iter().enumerate().skip(r) {
            for (j, v) in row.iter().enumerate() {
                if !used[j] && v.abs() > best.0 {
                    best = (v.abs(), i, j);
                }
            }
        }
        if best.0 <= tol {
            break;
        }
        let (_, pi, pj) = best;
        m.swap(r, pi);
        used[pj] = true;
        for i in r + 1..rows {
            let f = m[i][pj] / m[r][pj];
            for j in 0..cols {
                m[i][j] -= f * m[r][j];
            }
        }
        r += 1;
    }
    r
}

// ---------------------------------------------------------------- tables
struct Table {
    names: Vec<String>,
    tx: Vec<String>,
    genes: Vec<String>,
    x: Vec<Vec<f64>>,
}

/// `samples` = these columns, in this order; None = all
fn read_table(path: &str, samples: Option<&str>) -> Table {
    let text = read(path);
    let mut lines = text.lines();
    let h: Vec<String> = lines.next().unwrap_or("").split('\t').map(String::from).collect();
    let cols: Vec<usize> = samples.map_or_else(|| (2..h.len()).collect(), |s| s.split(',').map(|n| col(&h, n, path)).collect());
    let mut t = Table { names: cols.iter().map(|&c| h[c].clone()).collect(), tx: vec![], genes: vec![], x: vec![] };
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != h.len() {
            die(format!("usage: {path}: line `{l}` has {} fields, the header {}", f.len(), h.len()));
        }
        t.tx.push(f[0].into());
        t.genes.push(f[1].into());
        t.x.push(cols.iter().map(|&c| f[c].trim().parse().unwrap_or_else(|_| die(format!("usage: {path}: not a number: {}", f[c])))).collect());
    }
    t
}

/// The units to test, or the end of the run: a header alone has nothing to fit.
fn tested(path: &str) -> Table {
    let t = read_table(path, None);
    if t.tx.is_empty() {
        die(format!("usage: {path}: no unit passes the filter (>= {MIN_READS} reads in >= {MIN_LIBS} libraries, >= 2 such units and >= {MIN_GENE} reads per gene or splice site in every library): nothing to test"));
    }
    t
}

/// gene index per row (first appearance order) and the gene totals per library
pub(crate) fn gene_sums(genes: &[String], x: &[Vec<f64>]) -> (Vec<usize>, Vec<Vec<f64>>) {
    let mut idx: HashMap<&str, usize> = HashMap::new();
    let mut gi = Vec::with_capacity(genes.len());
    let mut tot: Vec<Vec<f64>> = vec![];
    for (g, row) in genes.iter().zip(x) {
        let k = *idx.entry(g).or_insert_with(|| {
            tot.push(vec![0.0; row.len()]);
            tot.len() - 1
        });
        gi.push(k);
        for (t, v) in tot[k].iter_mut().zip(row) {
            *t += v;
        }
    }
    (gi, tot)
}

/// COUNTS (transcript_id, gene_id, one column per sample) -> TABLE: the transcripts that are tested.
pub fn prep(counts: &str, table: &str, samples: Option<&str>) {
    let mut t = read_table(counts, samples);
    let all = t.tx.len();
    let mut keep = t.x.iter().map(|r| r.iter().filter(|v| **v >= MIN_READS).count() >= MIN_LIBS).collect::<Vec<_>>().into_iter();
    let mut rows: Vec<(String, String, Vec<f64>)> = t.tx.drain(..).zip(t.genes.drain(..)).zip(t.x.drain(..)).map(|((a, b), c)| (a, b, c)).collect();
    rows.retain(|_| keep.next().unwrap());
    let (genes, x): (Vec<String>, Vec<Vec<f64>>) = rows.iter().map(|r| (r.1.clone(), r.2.clone())).unzip();
    let (gi, tot) = gene_sums(&genes, &x);
    let mut n = vec![0; tot.len()];
    gi.iter().for_each(|&g| n[g] += 1);
    let ok = |g: usize| n[g] >= 2 && tot[g].iter().all(|v| *v >= MIN_GENE);
    let mut body = format!("transcript_id\tgene_id\t{}\n", t.names.join("\t"));
    for ((tx, g, r), _) in rows.iter().zip(&gi).filter(|(_, &g)| ok(g)) {
        body.push_str(&format!("{tx}\t{g}\t{}\n", r.iter().map(|v| g6(*v)).collect::<Vec<_>>().join("\t")));
    }
    write_atomic(table, body.as_bytes());
    println!("prep: {} transcripts in {} genes tested, of {all} transcripts in the table", gi.iter().filter(|&&g| ok(g)).count(), (0..n.len()).filter(|&g| ok(g)).count());
}

pub fn load_result(path: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let text = read(path);
    let mut lines = text.lines();
    let h = lines.next().unwrap_or("").split('\t').map(String::from).collect();
    (h, lines.map(|l| l.split('\t').map(String::from).collect()).collect())
}

pub fn col(h: &[String], name: &str, path: &str) -> usize {
    h.iter().position(|c| c == name).unwrap_or_else(|| die(format!("usage: {path}: no column {name}")))
}

fn fl(s: &str) -> f64 {
    match s {
        "nan" | "NA" => f64::NAN,
        _ => s.parse().unwrap_or(f64::NAN),
    }
}

/// the summary line of a result file
pub fn calls(path: &str, fdr_col: &str) {
    let (h, rows) = load_result(path);
    let (q, d) = (col(&h, fdr_col, path), col(&h, "usage_diff", path));
    let ok: Vec<&Vec<String>> = rows.iter().filter(|r| r[q] != "NA" && r[q] != "nan").collect();
    let pass = ok.iter().filter(|r| fl(&r[q]) <= FDR).count();
    let hit: Vec<&&Vec<String>> = ok.iter().filter(|r| fl(&r[q]) <= FDR && fl(&r[d]).abs() >= MIN_DIFF).collect();
    let genes: std::collections::HashSet<&str> = hit.iter().map(|r| r[1].as_str()).collect();
    println!(
        "{path}: tests {}, {fdr_col} <= {FDR}: {pass}, calls (and |usage difference| >= {MIN_DIFF}): {} = {:.5}, genes with a call {}",
        ok.len(), hit.len(), hit.len() as f64 / ok.len().max(1) as f64, genes.len()
    );
}

/// Adds the column `shares_reads_with` to a result: on a call, the other genes that have a call too and that >= SHARED of this gene's reads
/// fit equally well (`rustle sample-counts --shared`); `.` = none. A label: a switch of one gene can show in the other (rows 2670, 2672).
pub fn label_shared(path: &str, shared: &str) {
    let (h, rows) = load_result(path);
    let (d, e, r_) = (col(&h, "usage_diff", path), col(&h, "empirical_FDR", path), col(&h, "regular_FDR", path));
    let call = |r: &Vec<String>| fl(&r[d]).abs() >= MIN_DIFF && (fl(&r[e]) <= FDR || fl(&r[r_]) <= FDR);
    let called: std::collections::HashSet<&str> = rows.iter().filter(|r| call(r)).map(|r| r[1].as_str()).collect();
    let (sh, pairs) = load_result(shared);
    let [g, o, n, all] = ["gene_id", "other_gene", "shared_reads", "gene_reads"].map(|c| col(&sh, c, shared));
    let mut with = std::collections::HashMap::<&str, Vec<&str>>::new();
    for p in pairs.iter().filter(|p| called.contains(p[o].as_str()) && fl(&p[n]) > 0.0 && fl(&p[n]) >= SHARED * fl(&p[all])) {
        with.entry(&p[g]).or_default().push(&p[o]);
    }
    let (mut body, mut labelled) = (h.join("\t") + "\tshares_reads_with\n", 0);
    for r in &rows {
        let w = with.get(r[1].as_str()).filter(|_| call(r)).map_or(".".into(), |w| w.join(","));
        labelled += (w != ".") as usize;
        body += &format!("{}\t{w}\n", r.join("\t"));
    }
    write_atomic(path, body.as_bytes());
    println!("{path}: {labelled} transcripts passing either FDR lie in a gene that shares >= {SHARED} of its reads with another gene that has a call (column shares_reads_with)");
}

/// (genes with a call by the empirical step, genes by plain FDR) when the step ran and kept less than a quarter of at least MIN_PLAIN
/// genes: a result that needs a warning (register rows 2342, 2679)
fn few_calls(path: &str) -> Option<(usize, usize)> {
    let (h, rows) = load_result(path);
    let (d, e, r_) = (col(&h, "usage_diff", path), col(&h, "empirical_FDR", path), col(&h, "regular_FDR", path));
    let genes = |c: usize| rows.iter().filter(|r| fl(&r[c]) <= FDR && fl(&r[d]).abs() >= MIN_DIFF).map(|r| r[1].as_str()).collect::<std::collections::HashSet<_>>().len();
    let (kept, plain) = (genes(e), genes(r_));
    let ran = rows.iter().any(|r| !fl(&r[e]).is_nan()); // under 500 tests plain FDR is the call
    (ran && plain >= MIN_PLAIN && 4 * kept < plain).then_some((kept, plain))
}

// ---------------------------------------------------------------- design
struct Design {
    names: Vec<String>,
    x: Mat, // libraries x columns
    cond: Vec<String>,
    conds: Vec<String>,
}

pub fn design_rows(path: &str) -> Vec<Vec<String>> {
    read(path).lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(|l| l.split_whitespace().map(String::from).collect()).collect()
}

fn isnum(v: &str) -> bool {
    v.parse::<f64>().is_ok()
}

fn read_design(path: &str, samples: &[String]) -> Design {
    let rows = design_rows(path);
    let h = &rows[0];
    if h.len() < 2 || h[0] != "sample" || h[1] != "condition" {
        die(format!("usage: {path}: the first line must start `sample condition`"));
    }
    let mut by: HashMap<&str, &Vec<String>> = HashMap::new();
    for r in &rows[1..] {
        if r.len() != h.len() {
            die(format!("usage: {path}: line `{}` has {} fields, the header {}", r.join(" "), r.len(), h.len()));
        }
        by.insert(&r[0], r);
    }
    let miss: Vec<&str> = samples.iter().filter(|s| !by.contains_key(s.as_str())).map(|s| s.as_str()).collect();
    if !miss.is_empty() {
        die(format!("usage: {path}: no line for {}", miss.join(", ")));
    }
    let mut names = vec!["(intercept)".to_string()];
    let mut cols: Vec<Vec<f64>> = vec![vec![1.0; samples.len()]];
    let mut conds = vec![];
    for (j, var) in h.iter().enumerate().skip(1) {
        let vals: Vec<&str> = samples.iter().map(|s| by[s.as_str()][j].as_str()).collect();
        if j > 1 && vals.iter().all(|v| isnum(v)) {
            names.push(var.clone());
            cols.push(vals.iter().map(|v| v.parse().unwrap()).collect());
            continue;
        }
        let mut levels: Vec<&str> = vec![];
        for v in &vals {
            if !levels.contains(v) {
                levels.push(v);
            }
        }
        if j == 1 {
            conds = levels.iter().map(|s| s.to_string()).collect();
        }
        for lv in &levels[1..] {
            names.push(format!("{var}{lv}"));
            cols.push(vals.iter().map(|v| if v == lv { 1.0 } else { 0.0 }).collect());
        }
    }
    let x: Mat = (0..samples.len()).map(|i| cols.iter().map(|c| c[i]).collect()).collect();
    if rank(&x) < names.len() {
        die(format!("usage: {path}: the design is not of full rank (a covariate repeats the condition, or a level has no library)"));
    }
    if x.len() as i64 - (names.len() as i64) < 1 {
        die(format!("usage: {path}: {} libraries for {} coefficients: no residual variance", x.len(), names.len()));
    }
    let cond = samples.iter().map(|s| by[s.as_str()][1].clone()).collect();
    Design { names, x, cond, conds }
}

fn read_conditions(path: &str, samples: &[String]) -> Vec<String> {
    let rows = design_rows(path);
    if rows[0].len() < 2 || rows[0][0] != "sample" || rows[0][1] != "condition" {
        die(format!("usage: {path}: the first line must start `sample condition`"));
    }
    let by: HashMap<&str, &str> = rows[1..].iter().filter(|r| r.len() >= 2).map(|r| (r[0].as_str(), r[1].as_str())).collect();
    let miss: Vec<&str> = samples.iter().filter(|s| !by.contains_key(s.as_str())).map(|s| s.as_str()).collect();
    if !miss.is_empty() {
        die(format!("usage: {path}: no line for {}", miss.join(", ")));
    }
    samples.iter().map(|s| by[s.as_str()].to_string()).collect()
}

fn contrast_vector(names: &[String], conds: &[String], spec: &str) -> Vec<f64> {
    let parts: Vec<&str> = spec.split(':').collect();
    let bad = || die(format!("usage: --contrast {spec}: write B:A with two of the conditions ({})", conds.join(", ")));
    if parts.len() != 2 {
        bad();
    }
    let (b, a) = (parts[0], parts[1]);
    if !conds.iter().any(|c| c == b) || !conds.iter().any(|c| c == a) || a == b {
        bad();
    }
    let mut c = vec![0.0; names.len()];
    for (lv, sign) in [(b, 1.0), (a, -1.0)] {
        if lv != conds[0] {
            let k = names.iter().position(|n| *n == format!("condition{lv}")).unwrap();
            c[k] += sign;
        }
    }
    c
}

// ---------------------------------------------------------------- model
fn matvec(x: &Mat, b: &[f64]) -> Vec<f64> {
    x.iter().map(|r| r.iter().zip(b).fold(0.0, |s, (a, c)| s + a * c)).collect()
}

fn xtwx(x: &Mat, w: &[f64]) -> Mat {
    let k = x[0].len();
    (0..k).map(|a| (0..k).map(|b| x.iter().zip(w).fold(0.0, |s, (r, wi)| s + r[a] * (wi * r[b]))).collect()).collect()
}

/// binomial GLM, logit link, R's start and step halving -> (beta, X'WX)
fn irls(y: &[f64], n: &[f64], x: &Mat) -> (Vec<f64>, Vec<f64>, Mat) {
    let dev = |mu: &[f64]| -> f64 { -2.0 * y.iter().zip(n).zip(mu).fold(0.0, |s, ((yi, ni), m)| s + (yi * m.ln() + (ni - yi) * (-m).ln_1p())) };
    let mut mu: Vec<f64> = y.iter().zip(n).map(|(a, b)| a / b).collect();
    let mut eta: Vec<f64> = mu.iter().map(|m| (m / (1.0 - m)).ln()).collect();
    let mut beta: Option<Vec<f64>> = None;
    let mut old = f64::INFINITY;
    for _ in 0..50 {
        let w: Vec<f64> = n.iter().zip(&mu).map(|(ni, m)| ni * m * (1.0 - m)).collect();
        let z: Vec<f64> = (0..y.len()).map(|i| eta[i] + (y[i] - n[i] * mu[i]) / w[i]).collect();
        let k = x[0].len();
        let rhs: Vec<f64> = (0..k).map(|a| x.iter().zip(&w).zip(&z).fold(0.0, |s, ((r, wi), zi)| s + r[a] * (wi * zi))).collect();
        let mut new = solve_vec(&xtwx(x, &w), &rhs).unwrap_or_else(|| die("usage: singular matrix in the fit".into()));
        let (mut eta_n, mut mu_n, mut d);
        let mut tries = 0;
        loop {
            eta_n = matvec(x, &new);
            mu_n = eta_n.iter().map(|e| 1.0 / (1.0 + (-e).exp())).collect::<Vec<f64>>();
            d = dev(&mu_n);
            tries += 1;
            if (d.is_finite() && d <= old + 1e-12) || beta.is_none() || tries == 30 {
                break;
            }
            let b = beta.as_ref().unwrap();
            new = new.iter().zip(b).map(|(a, c)| (a + c) / 2.0).collect();
        }
        let done = beta.as_ref().is_some_and(|b| new.iter().zip(b).fold(0.0f64, |m, (a, c)| m.max((a - c).abs())) < 1e-10);
        beta = Some(new);
        eta = eta_n;
        mu = mu_n;
        old = d;
        if done {
            break;
        }
    }
    let beta = beta.unwrap();
    let mu: Vec<f64> = matvec(x, &beta).iter().map(|e| 1.0 / (1.0 + (-e).exp())).collect();
    let w: Vec<f64> = n.iter().zip(&mu).map(|(ni, m)| ni * m * (1.0 - m)).collect();
    let info = xtwx(x, &w);
    (beta, mu, info)
}

fn trigamma_inverse(x: f64) -> f64 {
    let mut y = 0.5 + 1.0 / x;
    for _ in 0..50 {
        let tri = trigamma(y);
        let dif = tri * (1.0 - tri / x) / tetragamma(y);
        y += dif;
        if -dif / y < 1e-8 {
            break;
        }
    }
    y
}

/// limma::squeezeVar, equal residual df -> (posterior variances, prior df)
pub(crate) fn squeeze_var(var: &[f64], df: f64) -> (Vec<f64>, f64) {
    let md = 1e-5 * median(var);
    let x: Vec<f64> = var.iter().map(|v| v.max(md)).collect();
    let logmdigamma = |v: f64| v.ln() - digamma(v);
    let e: Vec<f64> = x.iter().map(|v| v.ln() + logmdigamma(df / 2.0)).collect();
    let evar = var1(&e) - trigamma(df / 2.0);
    if evar <= 0.0 {
        return (vec![mean(&x); var.len()], f64::INFINITY);
    }
    let df0 = 2.0 * trigamma_inverse(evar);
    let s0 = (mean(&e) - logmdigamma(df0 / 2.0)).exp();
    (var.iter().map(|v| (df * v + df0 * s0) / (df + df0)).collect(), df0)
}

fn comb(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// locfdr's locmle
fn locmle(z: &[f64], centre: f64, width: f64, mut d: f64, mut s: f64) -> (f64, f64) {
    let (a, b) = (centre - width, centre + width);
    let z0: Vec<f64> = z.iter().copied().filter(|v| *v >= a && *v <= b).collect();
    let yv = [mean(&z0), mean(&z0.iter().map(|v| v * v).collect::<Vec<_>>())];
    for j in 1..36 {
        let bet = [d / (s * s), -1.0 / (2.0 * s * s)];
        let (aa, bb) = ((a - d) / s, (b - d) / s);
        let (h0, fa, fb) = (norm_cdf(bb) - norm_cdf(aa), norm_pdf(aa), norm_pdf(bb));
        let h = [
            h0,
            fa - fb,
            h0 + aa * fa - bb * fb,
            (2.0 + aa * aa) * fa - (2.0 + bb * bb) * fb,
            3.0 * h0 + (3.0 * aa + aa.powi(3)) * fa - (3.0 * bb + bb.powi(3)) * fb,
        ];
        let r = d / s;
        let mut e = [0.0; 5];
        for (i, ei) in e.iter_mut().enumerate() {
            let row: Vec<f64> = (0..5).map(|k| if k <= i { comb(i, k) * r.powi((i - k) as i32) * s.powi(i as i32) } else { 0.0 }).collect();
            *ei = row.iter().zip(&h).fold(0.0, |acc, (p, q)| acc + p * q) / h0;
        }
        let v: Mat = vec![vec![e[2] - e[1] * e[1], e[3] - e[1] * e[2]], vec![e[3] - e[1] * e[2], e[4] - e[2] * e[2]]];
        let st = solve_vec(&v, &[yv[0] - e[1], yv[1] - e[2]]).unwrap_or_else(|| die("usage: empirical null: singular".into()));
        let damp = 1.0 + 1.0 / (j * j) as f64;
        let step = [st[0] / damp, st[1] / damp];
        let mut bett = [bet[0] + step[0], bet[1] + step[1]];
        if bett[1] > 0.0 {
            bett = [bet[0] + 0.1 * step[0], bet[1] + 0.1 * step[1]];
        }
        if !(bett[1] < 0.0) {
            die("usage: empirical null: no fit".into());
        }
        d = -bett[0] / (2.0 * bett[1]);
        s = 1.0 / (-2.0 * bett[1]).sqrt();
        if ((bett[0] - bet[0]).powi(2) + (bett[1] - bet[1]).powi(2)).sqrt() < 1e-5 {
            break;
        }
    }
    (d, s)
}

/// satuRn's p.adjust_empirical -> (empirical p, centre, sd)
fn empirical(p: &[f64], t: &[f64]) -> (Vec<f64>, f64, f64) {
    let z: Vec<f64> = p.iter().zip(t).map(|(pi, ti)| norm_ppf(pi / 2.0) * if *ti > 0.0 { 1.0 } else if *ti < 0.0 { -1.0 } else { 0.0 }).collect();
    let mid: Vec<f64> = z.iter().copied().filter(|v| v.abs() < 10.0).collect();
    let b = 4.3 * (-0.26 * (mid.len() as f64).log10()).exp();
    let mut s = mid.clone();
    s.sort_by(|a, c| a.total_cmp(c));
    let (q1, med, q3) = (quantile(&s, 0.25), quantile(&s, 0.5), quantile(&s, 0.75));
    let (d, sd) = locmle(&mid, med, b * (q3 - q1) / (2.0 * norm_ppf(0.75)), 0.0, 1.0);
    let (d, sd) = locmle(&mid, d, b * sd, d, sd);
    (z.iter().map(|v| 2.0 * norm_sf(((v - d) / sd).abs())).collect(), d, sd)
}

struct Fit {
    est: Vec<f64>,
    se: Vec<f64>,
    dft: f64,
    stat: Vec<f64>,
    p: Vec<f64>,
}

fn glm_fit(x: &[Vec<f64>], gi: &[usize], tot: &[Vec<f64>], des: &Mat, c: &Mat) -> Fit {
    let m = x.len();
    let k = des[0].len();
    let df = (des.len() - k) as f64;
    let mut betas = Vec::with_capacity(m);
    let mut covs = Vec::with_capacity(m);
    let mut chi = Vec::with_capacity(m);
    for i in 0..m {
        let y: Vec<f64> = x[i].iter().map(|v| v + 1.0).collect();
        let n: Vec<f64> = tot[gi[i]].iter().map(|v| v + 2.0).collect();
        let (b, mu, info) = irls(&y, &n, des);
        covs.push(inv(&info).unwrap_or_else(|| die("usage: singular information matrix".into())));
        betas.push(b);
        chi.push(psum(&(0..y.len()).map(|j| n[j] * (y[j] / n[j] - mu[j]).powi(2) / (mu[j] * (1.0 - mu[j]))).collect::<Vec<_>>()));
    }
    let (post, df0) = squeeze_var(&chi.iter().map(|v| v / df).collect::<Vec<_>>(), df);
    let dft = df + df0;
    let q = c.len();
    let mut f = Fit { est: vec![0.0; m], se: vec![0.0; m], dft, stat: vec![0.0; m], p: vec![0.0; m] };
    for i in 0..m {
        let e: Vec<f64> = matvec(c, &betas[i]);
        // V = post C cov C'
        let ccov: Mat = c.iter().map(|cr| (0..k).map(|b| (0..k).fold(0.0, |s, a| s + cr[a] * covs[i][a][b])).collect()).collect();
        let v: Mat = ccov.iter().map(|r| c.iter().map(|cr| post[i] * r.iter().zip(cr).fold(0.0, |s, (a, b)| s + a * b)).collect()).collect();
        f.est[i] = e[0];
        f.se[i] = v[0][0].sqrt();
        if q == 1 {
            f.stat[i] = e[0] / f.se[i];
            f.p[i] = 2.0 * t_sf(f.stat[i].abs(), dft);
        } else {
            let sol = solve_vec(&v, &e).unwrap_or_else(|| die("usage: singular contrast covariance".into()));
            f.stat[i] = e.iter().zip(&sol).fold(0.0, |s, (a, b)| s + a * b) / q as f64;
            f.p[i] = f_sf(f.stat[i], q as f64, dft);
        }
    }
    f
}

/// The result file (from 500 units on, but not for an F-test, with the empirical null) -> the FDR column its calls are read from.
fn results(t: &Table, f: &Fit, diff: &[f64], stat: &str, out: &str) -> &'static str {
    let reg = bh(&f.p);
    let nan = vec![f64::NAN; f.p.len()];
    let (pe, emp, column) = if stat == "t" && f.p.len() >= 500 {
        let (pe, c, s) = empirical(&f.p, &f.stat);
        // a centre that rounds to zero prints without its sign: its last bits differ from numpy's (files are unaffected)
        println!("empirical null: centre {:.4}, sd {s:.4}", if c.abs() < 5e-5 { 0.0 } else { c });
        let emp = bh(&pe);
        (pe, emp, "empirical_FDR")
    } else {
        (nan.clone(), nan, "regular_FDR")
    };
    let mut body = format!("transcript_id\tgene_id\testimates\tse\tdf\t{stat}\tpval\tregular_FDR\tempirical_pval\tempirical_FDR\tusage_diff\n");
    for i in 0..t.tx.len() {
        let vals = [f.est[i], f.se[i], f.dft, f.stat[i], f.p[i], reg[i], pe[i], emp[i], diff[i]];
        body.push_str(&format!("{}\t{}\t{}\n", t.tx[i], t.genes[i], vals.iter().map(|v| g6(*v)).collect::<Vec<_>>().join("\t")));
    }
    write_atomic(out, body.as_bytes());
    column
}

/// OUT.warning when the empirical step left few calls or none (see `few_calls`), and no such file (an earlier run's) otherwise.
fn write_warning(out: &str, why: &str) {
    let wf = format!("{out}.warning");
    if let Some((kept, plain)) = few_calls(out) {
        let msg = format!(
            "WARNING: the empirical-null step left calls in {kept} gene(s), but {plain} genes pass plain FDR <= {FDR} with |usage difference| >= {MIN_DIFF}{why}: \
             read the regular_FDR column before concluding that the others do not switch."
        );
        println!("{msg}");
        std::fs::write(&wf, format!("{msg}\n")).unwrap_or_else(|e| die(format!("usage: {wf}: {e}")));
    } else if std::path::Path::new(&wf).exists() {
        std::fs::remove_file(&wf).unwrap_or_else(|e| die(format!("usage: {wf}: {e}")));
    }
}

/// Two groups of libraries: one proportion per group, in closed form -> (fit of the logit difference b - a, difference of mean usage)
fn two_groups(x: &[Vec<f64>], gi: &[usize], tot: &[Vec<f64>], a: &[usize], b: &[usize]) -> (Fit, Vec<f64>) {
    let df = (a.len() + b.len() - 2) as f64;
    let (mut est, mut inv, mut var, mut diff) = (vec![], vec![], vec![], vec![]);
    for (r, &g) in x.iter().zip(gi) {
        let (y, n) = (|j: usize| r[j] + 1.0, |j: usize| tot[g][j] + 2.0); // the transcript + 1 against the gene's others + 1
        let sum = |js: &[usize], f: &dyn Fn(usize) -> f64| js.iter().fold(0.0, |s, &j| s + f(j));
        let side = |js: &[usize]| {
            let p = sum(js, &y) / sum(js, &n);
            let chi = sum(js, &|j| n(j) * (y(j) / n(j) - p).powi(2)) / (p * (1.0 - p));
            ((p / (1.0 - p)).ln(), sum(js, &n) * p * (1.0 - p), chi, sum(js, &|j| r[j] / tot[g][j]) / js.len() as f64)
        };
        let (sa, sb) = (side(a), side(b));
        est.push(sb.0 - sa.0);
        inv.push(1.0 / sa.1 + 1.0 / sb.1);
        var.push((sa.2 + sb.2) / df);
        diff.push(sb.3 - sa.3);
    }
    let (post, df0) = squeeze_var(&var, df);
    let se: Vec<f64> = post.iter().zip(&inv).map(|(v, w)| (v * w).sqrt()).collect();
    let stat: Vec<f64> = est.iter().zip(&se).map(|(e, s)| e / s).collect();
    let p = stat.iter().map(|t| 2.0 * t_sf(t.abs(), df + df0)).collect();
    (Fit { est, se, dft: df + df0, stat, p }, diff)
}

/// The usage test of group `b` against group `a` (comma-separated columns of TABLE).
pub fn test(table: &str, out: &str, a: &str, b: &str, warn: bool) {
    let t = tested(table);
    let group = |v: &str| v.split(',').map(|s| t.names.iter().position(|n| n == s).unwrap_or_else(|| die(format!("usage: {table}: no column {s}")))).collect::<Vec<_>>();
    let (a, b) = (group(a), group(b));
    if a.len() + b.len() < 3 {
        die("usage: one library against one has no replicate variance; a contrast needs >= 3 libraries".into());
    }
    let (gi, tot) = gene_sums(&t.genes, &t.x);
    let (f, diff) = two_groups(&t.x, &gi, &tot, &a, &b);
    calls(out, results(&t, &f, &diff, "t", out));
    if warn {
        write_warning(out, ". This happens when a large share of the units differ (register rows 2338-2340, 2342)");
    }
}

pub fn glm(table: &str, design: &str, out: &str, contrast: Option<&str>, joint: bool, warn: bool) {
    let t = tested(table);
    let d = read_design(design, &t.names);
    let (gi, tot) = gene_sums(&t.genes, &t.x);
    // mean usage per condition
    let gu: Vec<Vec<f64>> = (0..t.x.len())
        .map(|i| {
            d.conds.iter().map(|lv| mean(&(0..t.names.len()).filter(|&j| d.cond[j] == *lv).map(|j| t.x[i][j] / tot[gi[i]][j]).collect::<Vec<_>>())).collect()
        })
        .collect();
    let (cmat, diff): (Mat, Vec<f64>) = if joint {
        if d.conds.len() < 2 {
            die("usage: --joint needs >= 2 conditions".into());
        }
        let c = d.conds[1..].iter().map(|lv| d.names.iter().map(|n| if *n == format!("condition{lv}") { 1.0 } else { 0.0 }).collect()).collect();
        (c, gu.iter().map(|r| r.iter().fold(f64::NEG_INFINITY, |a, b| a.max(*b)) - r.iter().fold(f64::INFINITY, |a, b| a.min(*b))).collect())
    } else {
        let spec = contrast.unwrap();
        let c = contrast_vector(&d.names, &d.conds, spec);
        let (b, a) = spec.split_once(':').unwrap();
        let (ib, ia) = (d.conds.iter().position(|x| x == b).unwrap(), d.conds.iter().position(|x| x == a).unwrap());
        (vec![c], gu.iter().map(|r| r[ib] - r[ia]).collect())
    };
    let f = glm_fit(&t.x, &gi, &tot, &d.x, &cmat);
    let null = results(&t, &f, &diff, if joint { "F" } else { "t" }, out);
    let what = if joint {
        format!("joint test of {} against {}", d.conds[1..].join(", "), d.conds[0])
    } else {
        format!("contrast {}", contrast.unwrap())
    };
    println!("design: {}; {} libraries, residual df {}, {what}", d.names.join(" + "), t.names.len(), d.x.len() - d.names.len());
    if joint {
        calls(out, "regular_FDR");
    } else {
        calls(out, null);
        if warn {
            write_warning(out, " (register rows 2338-2342)");
        }
    }
}

// ---------------------------------------------------------------- gene level
fn simes(p: &[f64]) -> f64 {
    let mut s = p.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let m = s.len() as f64;
    let mn = s.iter().enumerate().fold(f64::INFINITY, |a, (i, v)| a.min(v * m / (i + 1) as f64));
    mn.min(1.0)
}

pub fn gene(result: &str, out: &str, p_col: &str) {
    let (h, rows) = load_result(result);
    let (pc, dc) = (col(&h, p_col, result), col(&h, "usage_diff", result));
    let mut order: Vec<&str> = vec![];
    let mut by: HashMap<&str, Vec<&Vec<String>>> = HashMap::new();
    for r in &rows {
        if r[pc] != "nan" && r[pc] != "NA" {
            by.entry(&r[1]).or_insert_with(|| {
                order.push(&r[1]);
                vec![]
            });
            by.get_mut(r[1].as_str()).unwrap().push(r);
        }
    }
    let sp: Vec<f64> = order.iter().map(|g| simes(&by[g].iter().map(|r| fl(&r[pc])).collect::<Vec<_>>())).collect();
    let q = bh(&sp);
    let maxd = |g: &str| by[g].iter().fold(f64::NEG_INFINITY, |a, r| a.max(fl(&r[dc]).abs()));
    let mut idx: Vec<usize> = (0..order.len()).collect();
    idx.sort_by(|&a, &b| sp[a].total_cmp(&sp[b]).then(order[a].cmp(order[b])));
    let mut body = String::from("gene_id\tn_units\tsimes_p\tgene_FDR\ttop_unit\ttop_p\tmax_abs_usage_diff\n");
    for &i in &idx {
        let g = order[i];
        let top = by[g].iter().fold(None::<&&Vec<String>>, |best, r| match best {
            Some(b) if fl(&b[pc]) <= fl(&r[pc]) => Some(b),
            _ => Some(r),
        });
        let top = top.unwrap();
        body.push_str(&format!("{g}\t{}\t{}\t{}\t{}\t{}\t{}\n", by[g].len(), g6(sp[i]), g6(q[i]), top[0], g6(fl(&top[pc])), g6(maxd(g))));
    }
    write_atomic(out, body.as_bytes());
    let hit = (0..order.len()).filter(|&i| q[i] <= FDR && maxd(order[i]) >= MIN_DIFF).count();
    println!("{out}: {} genes, gene_FDR <= {FDR} and max |usage_diff| >= {MIN_DIFF}: {hit}", order.len());
}

// ---------------------------------------------------------------- leafcutter
pub type Intron = (String, String, i64, i64);

/// shared donor or acceptor on one strand, union-find in the order given
fn clusters(introns: &[Intron]) -> Vec<usize> {
    let mut up: Vec<usize> = (0..introns.len()).collect();
    use rustle::uf_find as find;
    let mut seen: HashMap<(String, String, bool, i64), usize> = HashMap::new();
    for (i, (c, s, a, b)) in introns.iter().enumerate() {
        for key in [(c.clone(), s.clone(), true, *a), (c.clone(), s.clone(), false, *b)] {
            if let Some(&j) = seen.get(&key) {
                let (ra, rb) = (find(&mut up, i), find(&mut up, j));
                if ra != rb {
                    up[ra] = rb;
                }
            } else {
                seen.insert(key, i);
            }
        }
    }
    let mut root: HashMap<usize, usize> = HashMap::new();
    (0..introns.len())
        .map(|i| {
            let r = find(&mut up, i);
            let n = root.len() + 1;
            *root.entry(r).or_insert(n)
        })
        .collect()
}

pub fn leafcutter(prefix: &str, inputs: &[String], colname: &str, design: Option<&str>, min_reads: f64) {
    let mut samples = vec![];
    let mut tabs: Vec<HashMap<Intron, f64>> = vec![];
    for s in inputs {
        let Some((name, path)) = s.split_once('=') else { die("usage leafcutter: give inputs as SAMPLE=SAMPLE.introns.tsv".into()) };
        samples.push(name.to_string());
        let text = read(path);
        let mut lines = text.lines();
        let h: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
        let k = h.iter().position(|c| *c == colname).unwrap_or_else(|| die(format!("usage: {path}: no column {colname}")));
        let mut t = HashMap::new();
        for l in lines {
            let f: Vec<&str> = l.split('\t').collect();
            let num = |v: &str| v.parse::<i64>().unwrap_or_else(|_| die(format!("usage: {path}: not an integer: {v}")));
            t.insert((f[0].to_string(), f[1].to_string(), num(f[2]), num(f[3])), f[k].parse::<f64>().unwrap_or(f64::NAN));
        }
        tabs.push(t);
    }
    let mut introns: Vec<Intron> = tabs.iter().flat_map(|t| t.keys().cloned()).collect::<std::collections::HashSet<_>>().into_iter().collect();
    introns.sort();
    let cl = clusters(&introns);
    let mut tot: HashMap<usize, f64> = HashMap::new();
    let mut size: HashMap<usize, usize> = HashMap::new();
    for (i, c) in introns.iter().zip(&cl) {
        let s = tabs.iter().fold(0.0, |a, t| a + t.get(i).copied().unwrap_or(0.0));
        *tot.entry(*c).or_insert(0.0) += s;
        *size.entry(*c).or_insert(0) += 1;
    }
    let keep: std::collections::HashSet<usize> = tot.iter().filter(|(c, v)| **v >= min_reads && size[c] >= 2).map(|(c, _)| *c).collect();
    let out = format!("{prefix}_perind_numers.counts.gz");
    let tmp = format!("{out}.tmp");
    let mut n = 0;
    {
        let fh = std::fs::File::create(&tmp).unwrap_or_else(|e| die(format!("usage: {tmp}: {e}")));
        let mut gz = flate2::write::GzEncoder::new(std::io::BufWriter::new(fh), flate2::Compression::new(9));
        let mut body = format!("{}\n", samples.join(" "));
        for (i, c) in introns.iter().zip(&cl) {
            if keep.contains(c) {
                // leafcutter counts are whole reads; ties split by weight are rounded (half to even, as Python's round)
                let v: Vec<String> = tabs.iter().map(|t| format!("{}", t.get(i).copied().unwrap_or(0.0).round_ties_even() as i64)).collect();
                body.push_str(&format!("{}:{}:{}:clu_{c}_{} {}\n", i.0, i.2, i.3, i.1, v.join(" ")));
                n += 1;
            }
        }
        gz.write_all(body.as_bytes()).and_then(|_| gz.finish().map(|_| ())).unwrap_or_else(|e| die(format!("usage: {tmp}: {e}")));
    }
    std::fs::rename(&tmp, &out).unwrap_or_else(|e| die(format!("usage: {out}: {e}")));
    println!("{out}: {n} introns in {} clusters (of {} introns, {} clusters), column {colname}", keep.len(), introns.len(), tot.len());
    if let Some(dp) = design {
        let cond = read_conditions(dp, &samples);
        let body: String = samples.iter().zip(&cond).map(|(s, c)| format!("{s}\t{c}\n")).collect();
        let gp = format!("{prefix}_groups.txt");
        std::fs::write(&gp, body).unwrap_or_else(|e| die(format!("usage: {gp}: {e}")));
        println!("then: leafcutter_ds.R {out} {prefix}_groups.txt");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_g_format() {
        let cases = [(1e-7, "1e-07"), (123456.5, "123456"), (1234567.0, "1.23457e+06"), (0.0001, "0.0001"), (-0.0, "-0"), (5.0, "5"), (0.4156331, "0.415633"), (4.3517, "4.3517"), (f64::NAN, "nan"), (f64::INFINITY, "inf"), (9.9999995, "10"), (-1.25781e-5, "-1.25781e-05")];
        for (v, s) in cases {
            assert_eq!(g6(v), s, "{v}");
        }
    }

    #[test]
    fn special_functions_match_scipy() {
        // values printed by scipy 1.18.1
        let close = |a: f64, b: f64, tol: f64| assert!((a - b).abs() <= tol * b.abs().max(1e-300), "{a} v {b}");
        close(digamma(0.7), -1.2200235536979347, 1e-14);
        close(tetragamma(3.0), -0.15411380631918856, 1e-14);
        close(trigamma(3.0), 0.39493406684822646, 1e-14);
        close(trigamma_inverse(trigamma(3.0)), 3.0, 1e-7);
        close(t_sf(2.0, f64::INFINITY), 0.02275013194817922, 1e-13);
        close(t_sf(2.28431, 4.3517), 0.03951221834559974, 1e-12);
        close(f_sf(2.0, 2.0, f64::INFINITY), 0.1353352832366127, 1e-13);
        close(norm_ppf(0.75), 0.6744897501960817, 1e-14);
        close(norm_ppf(1e-10), -6.361340902404056, 1e-13);
    }

    #[test]
    fn bh_and_simes() {
        let q = bh(&[0.01, 0.04, 0.03]);
        assert!((q[0] - 0.03).abs() < 1e-15 && (q[1] - 0.04).abs() < 1e-15 && (q[2] - 0.04).abs() < 1e-15);
        assert!((simes(&[0.01, 0.04, 0.5]) - 0.03).abs() < 1e-12 && simes(&[0.9]) == 0.9);
    }

    #[test]
    fn clusters_chain_shared_sites() {
        let i = |s: &str, a, b| ("c".to_string(), s.to_string(), a, b);
        assert_eq!(clusters(&[i("+", 10, 50), i("+", 10, 80), i("+", 60, 80), i("-", 10, 50), i("+", 200, 300)]), vec![1, 1, 1, 2, 3]);
    }

    #[test]
    fn rank_of_designs() {
        let full = vec![vec![1.0, 0.0, 0.0], vec![1.0, 1.0, 0.0], vec![1.0, 0.0, 1.0], vec![1.0, 1.0, 1.0]];
        assert_eq!(rank(&full), 3);
        let dup = vec![vec![1.0, 0.0, 0.0], vec![1.0, 1.0, 1.0], vec![1.0, 0.0, 0.0], vec![1.0, 1.0, 1.0]];
        assert_eq!(rank(&dup), 2);
    }

    #[test]
    fn three_conditions_joint_finds_the_switch() {
        // deterministic counts: 20 genes switch in the third condition, 80 do not
        let mut x = vec![];
        let mut genes = vec![];
        for g in 0..100 {
            for (k, sign) in [(0, 1.0), (1, -1.0)] {
                let row: Vec<f64> = (0..9)
                    .map(|j| {
                        let c = j / 3;
                        let wobble = [3.0, -2.0, 1.0, -1.0, 2.0, -3.0, 0.0, 1.0, -1.0][j] + (g % 5) as f64;
                        let share = if g < 20 && c == 2 { 0.8 } else { 0.5 };
                        let base = 150.0 * if k == 0 { share } else { 1.0 - share };
                        (base + sign * wobble).max(1.0)
                    })
                    .collect();
                x.push(row);
                genes.push(format!("g{g}"));
            }
        }
        let (gi, tot) = gene_sums(&genes, &x);
        let des: Mat = (0..9).map(|j| vec![1.0, if j / 3 == 1 { 1.0 } else { 0.0 }, if j / 3 == 2 { 1.0 } else { 0.0 }]).collect();
        let c = vec![vec![0.0, 1.0, 0.0], vec![0.0, 0.0, 1.0]];
        let f = glm_fit(&x, &gi, &tot, &des, &c);
        let q = bh(&f.p);
        assert!((0..40).step_by(2).filter(|&i| q[i] <= 0.05).count() >= 18);
        assert!((40..200).step_by(2).filter(|&i| q[i] <= 0.05).count() <= 4);
    }

    /// the numbers of tests/usage.rs's generator
    fn lcg(state: &mut u64) -> f64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }

    #[test]
    fn null_and_prior_are_recovered() {
        // a null that is not N(0, 1), plus real effects
        let mut z: Vec<f64> = (0..20000).map(|i| 0.2 + 1.3 * norm_ppf((i as f64 + 0.5) / 20000.0)).collect();
        z.extend((0..300).map(|i| 6.0 + norm_ppf((i as f64 + 0.5) / 300.0)));
        let (d, s) = locmle(&z, median(&z), 2.0, 0.0, 1.0);
        assert!((d - 0.2).abs() < 0.05 && (s - 1.3).abs() < 0.05, "{d} {s}");
        // variances on 2 df from a scaled inverse chi-square prior with 4 df (chi-square with 2k df = -2 ln of k uniforms)
        let r = &mut 1;
        let v: Vec<f64> = (0..5000).map(|_| -lcg(r).ln() * 2.0 / (-(lcg(r) * lcg(r)).ln())).collect();
        let (_, df0) = squeeze_var(&v, 2.0);
        assert!(3.0 < df0 && df0 < 5.5, "{df0}");
    }

    #[test]
    fn design_of_two_groups_equals_the_closed_form_and_pairs_absorb_donors() {
        let r = &mut 7;
        let genes: Vec<String> = (0..300).map(|i| format!("g{}", i / 3)).collect();
        let x: Vec<Vec<f64>> = (0..300).map(|_| { let m = 3.0 + 57.0 * lcg(r); (0..6).map(|_| (m * (0.6 + 0.8 * lcg(r))).round()).collect() }).collect();
        let (gi, tot) = gene_sums(&genes, &x);
        let (f, _) = two_groups(&x, &gi, &tot, &[0, 1, 2], &[3, 4, 5]);
        let des: Mat = (0..6).map(|j| vec![1.0, (j >= 3) as u8 as f64]).collect();
        let g = glm_fit(&x, &gi, &tot, &des, &vec![vec![0.0, 1.0]]);
        for i in 0..300 {
            assert!((f.est[i] - g.est[i]).abs() < 1e-7 * (1.0 + f.est[i].abs()) && (f.se[i] / g.se[i] - 1.0).abs() < 1e-6 && (f.p[i] - g.p[i]).abs() < 1e-5 * f.p[i], "{i}");
        }
        // four donors with both conditions: donors differ a lot, 40 of 200 genes switch
        let (mut x, mut genes) = (vec![], vec![]);
        for g in 0..200 {
            let (base, shift) = (0.2 + 0.6 * lcg(r), if g < 40 { 0.25 } else { 0.0 });
            let donor: Vec<f64> = (0..4).map(|_| 0.4 * (lcg(r) - 0.5)).collect();
            let row: Vec<(f64, f64)> = (0..8).map(|j| {
                let (p, n) = ((base + shift * (j % 2) as f64 + donor[j / 2]).clamp(0.02, 0.98), (170.0 + 60.0 * lcg(r)).round());
                let a = (n * p + 2.0 * (n * p * (1.0 - p)).sqrt() * (lcg(r) + lcg(r) - 1.0)).round().clamp(0.0, n);
                (a, n - a)
            }).collect();
            x.push(row.iter().map(|v| v.0).collect::<Vec<f64>>());
            x.push(row.iter().map(|v| v.1).collect());
            genes.extend([format!("g{g}"), format!("g{g}")]);
        }
        let (gi, tot) = gene_sums(&genes, &x);
        let hits = |donors: usize| {
            let des: Mat = (0..8).map(|j| [1.0, (j % 2) as f64].into_iter().chain((1..donors).map(|d| (j / 2 == d) as u8 as f64)).collect()).collect();
            let c: Vec<f64> = (0..des[0].len()).map(|k| (k == 1) as u8 as f64).collect();
            bh(&glm_fit(&x, &gi, &tot, &des, &vec![c]).p)[..80].iter().step_by(2).filter(|q| **q <= 0.05).count()
        };
        assert!(hits(4) > hits(1) && hits(4) >= 30, "{} {}", hits(4), hits(1));
    }

    #[test]
    fn warning_when_the_empirical_step_is_silent() {
        let p = std::env::temp_dir().join(format!("rustle_usage_warning_{}", std::process::id())).display().to_string();
        let table = |first: &str, n: usize| {
            let rows: String = (0..n).map(|i| format!("t{i}\tg{i}\t{}\t{}\t0.3\n", if i < 12 { "0.03" } else { "0.5" }, if i == 0 { first } else { "0.06" })).collect();
            std::fs::write(&p, format!("transcript_id\tgene_id\tregular_FDR\tempirical_FDR\tusage_diff\n{rows}")).unwrap();
        };
        table("0.06", 40);
        assert_eq!(few_calls(&p), Some((0, 12)));
        write_warning(&p, "");
        assert!(read(&format!("{p}.warning")).contains("12 genes pass plain FDR"));
        table("0.01", 40); // calls in 1 gene of the 12 with plain FDR: under a quarter
        assert_eq!(few_calls(&p), Some((1, 12)));
        let few = read(&p).replacen("0.03\t0.06", "0.03\t0.01", 2);
        std::fs::write(&p, few).unwrap(); // 3 of 12, a quarter: no warning, and the earlier run's goes
        assert_eq!(few_calls(&p), None);
        write_warning(&p, "");
        assert!(!std::path::Path::new(&format!("{p}.warning")).exists());
        table("0.06", 9);
        assert_eq!(few_calls(&p), None); // fewer than 10 pass plain FDR
        std::fs::remove_file(&p).unwrap();
    }
}

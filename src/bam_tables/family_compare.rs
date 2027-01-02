//! `family-compare`: families compared between samples (row 2588; tools/family_compare.py until 2026-12-24), on loci, families and
//! read-only sequences defined ONCE on the pooled reads:
//!   rustle run all --bam a.bam,b.bam,... --samples a,b,... --fasta G --out PREFIX        the pooled run
//!   rustle run placed --bam PREFIX.pooled.bam --fasta G --out PREFIX                     optional: sequences the genome lacks
//!   RUSTLE_ON=copies-clusters rustle run copies --bam PREFIX.pooled.bam --fasta G --out PREFIX
//!   rustle family-compare PREFIX design.tsv OUT_DIR [--contrast B:A] [--threads N]
//! design.tsv = the one of the usage tests, with the BAM: `sample condition bam [covariate ...]` (say `donor`). Numbers enter as
//! numbers. Every sample's BAM is counted on the pooled loci by the rule of `family-expression` (each read once).
//! OUT_DIR/counts.tsv   family_id level unit loci, one column of reads per sample; level = family / group / read_only (PLACED_i: reads
//!                      carry it, the genome lacks it: a copy OR an allele). `unresolved` reads are in the family row only
//! OUT_DIR/family.tsv   per family: log2 fold change of reads per million (B over A), p, FDR. log2 CPM on condition + covariates,
//!                      variance shrunk as in limma. Tested: >= 10 reads in >= 2 samples. call = FDR <= 0.05 and |log2| >= 1
//! OUT_DIR/shares.tsv   per group / read-only sequence: its share of the family, B against A (the usage test's two-group fit;
//!                      covariates do not enter). Tested: >= 5 reads in >= 2 samples, family >= 10 resolved reads in every sample.
//!                      call = FDR <= 0.05 and |difference| >= 0.1. `seen_in` = samples with a read of it
//! A read-only sequence seen in one person alone is a difference of genotype, not of expression: read `seen_in` before `call`.
use super::family_expression::{count, load, Counts, Input};
use crate::usage::stats::{bh, design_rows, gene_sums, inv, mean, rank, squeeze_var, t_sf, Mat};
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::{psum, put_file, py_g};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;

#[derive(clap::Args)]
pub struct Args {
    prefix: String,
    design: String,
    out: String,
    /// condition B against condition A (default with two conditions: the later against the earlier)
    #[arg(long, value_name = "B:A")]
    contrast: Option<String>,
    #[arg(long, default_value_t = 8)]
    threads: usize,
}

struct Sample {
    name: String,
    condition: String,
    bam: String,
    covariates: Vec<String>,
}

fn read_design(path: &str) -> Result<Vec<Sample>> {
    let rows = design_rows(path);
    let h = rows.first().with_context(|| format!("family_compare: {path} is empty"))?;
    ensure!(
        h.len() > 1 && h[0] == "sample" && h[1] == "condition" && !h[2..].iter().skip(1).any(|c| c == "bam") && h.iter().collect::<BTreeSet<_>>().len() == h.len(),
        "family_compare: {path}: the first line must be `sample condition bam [covariate ...]` (names once)"
    );
    ensure!(h.get(2).is_some_and(|c| c == "bam"), "family_compare: the design needs the bam column");
    let mut out: Vec<Sample> = Vec::new();
    for r in &rows[1..] {
        ensure!(r.len() == h.len(), "family_compare: {path}: line `{}` has {} fields, the header {}", r.join(" "), r.len(), h.len());
        ensure!(!out.iter().any(|s| s.name == r[0]), "family_compare: {path}: sample {} is listed twice", r[0]);
        ensure!(Path::new(&format!("{}.bai", r[2])).exists(), "family_compare: {path}: no {}.bai (the BAM of {} must exist and be indexed)", r[2], r[0]);
        out.push(Sample { name: r[0].clone(), condition: r[1].clone(), bam: r[2].clone(), covariates: r[3..].to_vec() });
    }
    Ok(out)
}

/// intercept, condition (1 = B), covariates: numbers as numbers, anything else one column per further category
fn design_matrix(samples: &[Sample], b: &str) -> Result<Mat> {
    let yes = |v: bool| v as u8 as f64;
    let mut m: Mat = samples.iter().map(|s| vec![1.0, yes(s.condition == b)]).collect();
    for i in 0..samples[0].covariates.len() {
        let v: Vec<&str> = samples.iter().map(|s| s.covariates[i].as_str()).collect();
        match v.iter().map(|x| x.parse()).collect::<Result<Vec<f64>, _>>() {
            Ok(x) => m.iter_mut().zip(x).for_each(|(r, x)| r.push(x)),
            Err(_) => v.iter().collect::<BTreeSet<_>>().into_iter().skip(1).for_each(|k| m.iter_mut().zip(&v).for_each(|(r, x)| r.push(yes(x == k)))),
        }
    }
    let k = m[0].len();
    ensure!(rank(&m) == k, "family_compare: the covariates and the condition cannot be told apart in this design");
    ensure!(m.len() > k, "family_compare: {} samples leave no degree of freedom for {k} terms: replicates are needed", m.len());
    Ok(m)
}

/// -> log2 fold (column 1 of the design), p: least squares on log2 CPM, variances squeezed to a common prior (limma)
fn moderated(x: &[&Vec<f64>], total: &[f64], m: &Mat) -> Result<(Vec<f64>, Vec<f64>)> {
    let k = m[0].len();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).fold(0.0, |s, (x, y)| s + x * y);
    let xtx: Mat = (0..k).map(|a| (0..k).map(|b| m.iter().fold(0.0, |s, r| s + r[a] * r[b])).collect()).collect();
    let iv = inv(&xtx).context("family_compare: singular design")?;
    let df = (m.len() - k) as f64;
    let (mut fold, mut var) = (Vec::new(), Vec::new());
    for row in x {
        let y: Vec<f64> = row.iter().zip(total).map(|(x, t)| ((x + 0.5) / (t + 1.0) * 1e6).log2()).collect();
        let xty: Vec<f64> = (0..k).map(|a| m.iter().zip(&y).fold(0.0, |s, (r, y)| s + r[a] * y)).collect();
        let b: Vec<f64> = iv.iter().map(|r| dot(r, &xty)).collect();
        var.push(psum(&y.iter().zip(m).map(|(y, r)| (y - dot(r, &b)).powi(2)).collect::<Vec<_>>()) / df);
        fold.push(b[1]);
    }
    let (post, df0) = squeeze_var(&var, df);
    let p = fold.iter().zip(&post).map(|(b, v)| 2.0 * t_sf(b.abs() / (v * iv[1][1]).sqrt(), df + df0)).collect();
    Ok((fold, p))
}

/// usage_test.fit: reads of a unit against the family's other reads, each plus one, quasi-binomial with one proportion per group
/// (closed form) -> p, difference of the mean shares B - A
fn two_groups(x: &[&Vec<f64>], gi: &[usize], tot: &[Vec<f64>], a: &[usize], b: &[usize]) -> (Vec<f64>, Vec<f64>) {
    let df = (a.len() + b.len() - 2) as f64;
    let (mut var, mut fit) = (Vec::new(), Vec::new());
    for (x, g) in x.iter().zip(gi) {
        let (mut chi, mut est, mut w) = (0.0, [0.0; 2], [0.0; 2]);
        for (k, s) in [a, b].into_iter().enumerate() {
            let y: Vec<f64> = s.iter().map(|j| x[*j] + 1.0).collect();
            let n: Vec<f64> = s.iter().map(|j| tot[*g][*j] + 2.0).collect();
            let p = psum(&y) / psum(&n);
            chi += psum(&y.iter().zip(&n).map(|(y, n)| n * (y / n - p).powi(2)).collect::<Vec<_>>()) / (p * (1.0 - p));
            (est[k], w[k]) = ((p / (1.0 - p)).ln(), psum(&n) * p * (1.0 - p));
        }
        let share = |s: &[usize]| mean(&s.iter().map(|j| x[*j] / tot[*g][*j]).collect::<Vec<_>>());
        var.push(chi / df);
        fit.push((est[1] - est[0], 1.0 / w[0] + 1.0 / w[1], share(b) - share(a)));
    }
    let (post, df0) = squeeze_var(&var, df);
    let p = fit.iter().zip(&post).map(|((e, w, _), v)| 2.0 * t_sf((e / (v * w).sqrt()).abs(), df + df0)).collect();
    (p, fit.iter().map(|x| x.2).collect())
}

/// A row of counts.tsv.
struct Unit {
    family: String,
    level: &'static str,
    name: String,
    loci: String,
    x: Vec<f64>,
}

/// smallest p first, equal ones in table order
fn by_p(p: &[f64]) -> Vec<usize> {
    let mut o: Vec<usize> = (0..p.len()).collect();
    o.sort_by(|&a, &b| p[a].partial_cmp(&p[b]).unwrap_or(p[a].is_nan().cmp(&p[b].is_nan())));
    o
}

/// -> family.tsv, shares.tsv; [families called, tested, units called, tested]
fn compare(units: &[Unit], total: &[f64], m: &Mat, a: &[usize], b: &[usize], out: &str, samples: &[&str]) -> Result<[usize; 4]> {
    let over = |u: &Unit, least: f64| u.x.iter().filter(|v| **v >= least).count() >= 2;
    let yes = |k: bool| if k { "yes" } else { "no" };
    let ok: Vec<&Unit> = units.iter().filter(|u| u.level == "family" && over(u, 10.0)).collect();
    let mut n = [0, ok.len(), 0, 0];
    let mut text = String::from("family_id\tlog2_fold\tpval\tFDR\tcall\n");
    if ok.len() > 1 {
        let (f, p) = moderated(&ok.iter().map(|u| &u.x).collect::<Vec<_>>(), total, m)?;
        let q = bh(&p);
        for j in by_p(&p) {
            let k = q[j] <= 0.05 && f[j].abs() >= 1.0;
            n[0] += k as usize;
            text += &format!("{}\t{:.4}\t{}\t{}\t{}\n", ok[j].family, f[j], py_g(p[j], 4), py_g(q[j], 4), yes(k));
        }
    }
    put_file(&format!("{out}/family.tsv"), &text)?;
    let sums = |ok: &[&Unit]| gene_sums(&ok.iter().map(|u| u.family.clone()).collect::<Vec<_>>(), &ok.iter().map(|u| u.x.clone()).collect::<Vec<_>>());
    let mut ok: Vec<&Unit> = units.iter().filter(|u| u.level != "family" && over(u, 5.0)).collect();
    // families with two units or more, and enough resolved reads in every sample
    let (gi, tot) = sums(&ok);
    let mut per = vec![0; tot.len()];
    gi.iter().for_each(|g| per[*g] += 1);
    let mut g = gi.iter();
    ok.retain(|_| g.next().is_some_and(|g| per[*g] >= 2 && tot[*g].iter().all(|t| *t >= 10.0)));
    n[3] = ok.len();
    let mut text = String::from("family_id\tlevel\tunit\tloci\tshare_A\tshare_B\tshare_difference\tpval\tFDR\tcall\tseen_in\n");
    if ok.len() > 1 {
        let (gi, tot) = sums(&ok);
        let (p, d) = two_groups(&ok.iter().map(|u| &u.x).collect::<Vec<_>>(), &gi, &tot, a, b);
        let q = bh(&p);
        for j in by_p(&p) {
            let k = q[j] <= 0.05 && d[j].abs() >= 0.1;
            n[2] += k as usize;
            let u = ok[j];
            let share = |s: &[usize]| mean(&s.iter().map(|i| u.x[*i] / tot[gi[j]][*i]).collect::<Vec<_>>());
            let seen: Vec<&str> = samples.iter().zip(&u.x).filter(|x| *x.1 != 0.0).map(|x| *x.0).collect();
            text += &format!(
                "{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\n",
                u.family, u.level, u.name, u.loci, share(a), share(b), d[j], py_g(p[j], 4), py_g(q[j], 4), yes(k), seen.join(",")
            );
        }
    }
    put_file(&format!("{out}/shares.tsv"), &text)?;
    Ok(n)
}

fn modified(p: &str) -> Result<std::time::SystemTime> {
    Ok(std::fs::metadata(p).with_context(|| format!("stat {p}"))?.modified()?)
}

/// One sample's reads on the pooled loci: its score table (when it has none), tie table and read classes, each a run of this program.
fn count_sample(s: &Sample, prefix: &str, out: &str, threads: usize, placed: Option<&str>) -> Result<(Counts, IndexMap<String, String>)> {
    let p = format!("{out}/samples/{}", s.name);
    let run = |log: &str, args: &[&str]| -> Result<()> {
        let log = format!("{p}.{log}.log");
        let f = std::fs::File::create(&log).with_context(|| format!("create {log}"))?;
        let st = std::process::Command::new(std::env::current_exe()?).args(args).stdout(f.try_clone()?).stderr(f).status()?;
        ensure!(st.success(), "family_compare: {}: {} failed (see {log})", s.name, args[0]);
        Ok(())
    };
    let mut tab = format!("{}.as_table.tsv", s.bam);
    if !Path::new(&tab).exists() || modified(&tab)? < modified(&s.bam)? {
        tab = format!("{p}.as_table.tsv");
        run("as_table", &["as-table", "--bam", &s.bam, "--out", &tab])?;
    }
    let (ties, own, t) = (format!("{p}.copies.ties.tsv.gz"), format!("{p}.copies"), threads.to_string());
    let (multi, copies) = (format!("{prefix}.multicopy.gtf"), format!("{prefix}.copies.gtf"));
    run("ties", &["tie-table", &multi, &s.bam, &tab, &ties, "--threads", &t])?;
    run("read_class", &["read-class", &copies, &s.bam, &ties, &own, "--threads", &t])?;
    let (r, u, near) = load(&Input {
        ties,
        classes: format!("{own}.read_class.tsv.gz"),
        copies: format!("{prefix}.copies.copies.tsv"),
        clusters: format!("{prefix}.copies.cluster_loci.tsv"),
        placed: placed.map(|x| (x, multi, s.bam.as_str())),
    })?;
    Ok((count(&r, &u), near))
}

pub(super) fn run(a: Args) -> Result<()> {
    let p = &a.prefix;
    for f in ["multicopy.gtf", "copies.gtf", "copies.copies.tsv", "copies.cluster_loci.tsv"] {
        ensure!(Path::new(&format!("{p}.{f}")).exists(), "family_compare: missing {p}.{f} (run stage copies on the pooled BAM with RUSTLE_ON=copies-clusters)");
    }
    let mut samples = read_design(&a.design)?;
    let conds: indexmap::IndexSet<String> = samples.iter().map(|s| s.condition.clone()).collect();
    let (cb, ca) = match (a.contrast.as_deref().map(|c| c.split(':').collect::<Vec<_>>()).as_deref(), conds.len()) {
        (Some([b, a]), _) => (b.to_string(), a.to_string()),
        (None, 2) => (conds[1].clone(), conds[0].clone()),
        _ => bail!("family_compare: name the contrast: --contrast B:A"),
    };
    let names = conds.iter().map(String::as_str).collect::<Vec<_>>().join(", ");
    ensure!(conds.contains(&ca) && conds.contains(&cb) && ca != cb, "family_compare: the contrast must name two of the conditions ({names})");
    samples.retain(|s| s.condition == ca || s.condition == cb);
    let m = design_matrix(&samples, &cb)?; // before the counting: a design that cannot be fitted stops here
    let placed = Some(format!("{p}.placed")).filter(|x| ["tsv", "reads.tsv.gz"].iter().all(|e| Path::new(&format!("{x}.{e}")).exists()));
    if let Some(x) = &placed {
        ensure!(modified(&format!("{x}.tsv"))? >= modified(&format!("{p}.gtf"))?, "family_compare: {x}.tsv is older than {p}.gtf (another assembly): run placed again");
    }
    std::fs::create_dir_all(format!("{}/samples", a.out)).with_context(|| format!("create {}/samples", a.out))?;
    let at_once = samples.len().min(4);
    let res: Vec<(Counts, IndexMap<String, String>)> =
        rustle::pool(at_once)?.install(|| samples.par_iter().map(|s| count_sample(s, p, &a.out, (a.threads / at_once).max(1), placed.as_deref())).collect::<Result<_>>())?;
    let near = &res[0].1;
    // family -> its groups in any sample: loci, reads per sample
    let mut fams: BTreeMap<&str, HashMap<&str, (BTreeSet<&str>, Vec<f64>)>> = BTreeMap::new();
    for (c, _) in &res {
        fams.extend(c.families.keys().map(|f| (f.as_str(), HashMap::new())));
    }
    for (i, (c, _)) in res.iter().enumerate() {
        for ((f, g), (t, loci)) in &c.groups {
            let Some(gs) = fams.get_mut(f.as_str()) else { continue };
            let e = gs.entry(g).or_insert_with(|| (BTreeSet::new(), vec![0.0; res.len()]));
            e.0.extend(loci.iter().map(String::as_str));
            e.1[i] = t.reads as f64;
        }
    }
    let mut units: Vec<Unit> = Vec::new();
    for (f, gs) in fams {
        let x = res.iter().map(|(c, _)| c.families.get(f).map_or(0.0, |t| t.reads as f64)).collect();
        units.push(Unit { family: f.into(), level: "family", name: ".".into(), loci: ".".into(), x });
        let mut gs: Vec<_> = gs.into_iter().map(|(g, (l, x))| (-x.iter().sum::<f64>() as i64, g, l, x)).collect();
        gs.sort_unstable_by_key(|g| (g.0, g.1));
        let mut i = 0;
        for (_, g, loci, x) in gs {
            let (level, name, loci) = match near.get(g) {
                Some(at) => ("read_only", g.to_string(), at.clone()),
                None => {
                    i += 1;
                    ("group", format!("{f}.G{i}"), loci.into_iter().collect::<Vec<_>>().join(","))
                }
            };
            units.push(Unit { family: f.into(), level, name, loci, x });
        }
    }
    let total: Vec<f64> = res.iter().map(|r| r.0.total as f64).collect();
    let tabs = |x: &[f64]| x.iter().map(f64::to_string).collect::<Vec<_>>().join("\t"); // whole numbers
    let names: Vec<&str> = samples.iter().map(|s| s.name.as_str()).collect();
    let mut text = format!("family_id\tlevel\tunit\tloci\t{}\n.\ttotal\t.\t.\t{}\n", names.join("\t"), tabs(&total));
    units.iter().for_each(|u| text += &format!("{}\t{}\t{}\t{}\t{}\n", u.family, u.level, u.name, u.loci, tabs(&u.x)));
    put_file(&format!("{}/counts.tsv", a.out), &text)?;
    let of = |c: &str| (0..samples.len()).filter(|i| samples[*i].condition == c).collect::<Vec<_>>();
    let n = compare(&units, &total, &m, &of(&ca), &of(&cb), &a.out, &names)?;
    println!(
        "family_compare: {cb} against {ca}, {} samples: {} of {} families change, {} of {} groups / read-only sequences change their share; {} read-only sequences -> {}/",
        samples.len(), n[0], n[1], n[2], n[3], units.iter().filter(|u| u.level == "read_only").count(), a.out
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn samples(cov: &[&str]) -> Vec<Sample> {
        (0..cov.len()).map(|i| Sample { name: format!("s{i}"), condition: if 2 * i < cov.len() { "A" } else { "B" }.into(), bam: String::new(), covariates: vec![cov[i].into()] }).collect()
    }

    #[test]
    fn planted_changes_are_called_and_nothing_else() {
        // 60 families of two units, 3 v 3: F0-F4 four times the reads in B, F5-F9 a share of 0.85 in place of 0.5
        let mut x = 7u64;
        let mut noise = |v: f64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (v + v.sqrt() * (((x >> 33) % 2001) as f64 / 1000.0 - 1.0) * 1.7).round().max(0.0)
        };
        let mut units = Vec::new();
        for f in 0..60 {
            let lam = |j: usize| if j >= 3 && f < 5 { 800.0 } else { 200.0 };
            let share = |j: usize| if j >= 3 && (5..10).contains(&f) { 0.85 } else { 0.5 };
            let a: Vec<f64> = (0..6).map(|j| noise(lam(j) * share(j))).collect();
            let b: Vec<f64> = (0..6).map(|j| noise(lam(j) * (1.0 - share(j)))).collect();
            let sum = a.iter().zip(&b).map(|(a, b)| a + b).collect();
            let unit = |level, name: String, x| Unit { family: format!("F{f}"), level, name, loci: "l".into(), x };
            units.extend([unit("family", ".".into(), sum), unit("group", format!("F{f}.G1"), a), unit("read_only", format!("P{f}"), b)]);
        }
        let m = design_matrix(&samples(&["u", "v", "w", "u", "v", "w"]), "B").unwrap();
        assert_eq!((m.len(), m[0].len()), (6, 4));
        let d = tempfile::tempdir().unwrap();
        let out = d.path().display().to_string();
        let n = compare(&units, &[1e6; 6], &m, &[0, 1, 2], &[3, 4, 5], &out, &["s0", "s1", "s2", "s3", "s4", "s5"]).unwrap();
        assert_eq!(n, [5, 60, 10, 120]);
        let got = |f: &str| std::fs::read_to_string(format!("{out}/{f}.tsv")).unwrap().lines().filter(|l| l.contains("\tyes")).map(|l| l.split('\t').next().unwrap().to_string()).collect::<BTreeSet<_>>();
        let want = |r: std::ops::Range<i32>| r.map(|i| format!("F{i}")).collect::<BTreeSet<_>>();
        assert_eq!((got("family"), got("shares")), (want(0..5), want(5..10)));
        assert_eq!(compare(&units[..1], &[1e6; 6], &m, &[0, 1, 2], &[3, 4, 5], &out, &[]).unwrap(), [0, 1, 0, 0]); // one family: nothing to share a variance with
    }

    #[test]
    fn a_design_that_cannot_be_fitted_stops() {
        let e = |c: &[&str]| design_matrix(&samples(c), "B").unwrap_err().to_string();
        assert!(e(&["u", "u", "v", "v"]).contains("told apart"));
        assert!(e(&["1", "3"]).contains("degree of freedom") || e(&["1", "3"]).contains("told apart"));
        assert_eq!(design_matrix(&samples(&["1", "3.5", "2", "1"]), "B").unwrap()[1], [1.0, 0.0, 3.5]); // numbers enter as numbers
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("d").display().to_string();
        let e = |t: &str| {
            std::fs::write(&p, t).unwrap();
            read_design(&p).err().unwrap().to_string()
        };
        assert!(e("sample condition donor\n").contains("needs the bam column"));
        assert!(e("name condition bam\n").contains("first line"));
        assert!(e("sample condition bam\na x /no/such.bam\n").contains("no /no/such.bam.bai"));
        assert!(e("sample condition bam\na x\n").contains("2 fields"));
    }
}

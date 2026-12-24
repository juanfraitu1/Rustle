//! `rustle hap-phase models` and `compare`: two samples' haplotype reports on the same gene models (rows 2214, 2215).
use super::stats::fisher_p;
use crate::usage::stats::bh;
use super::{int, lines, Q_MAX};
use anyhow::{Context, Result};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::BufRead as _;

const D_MIN: f64 = 0.3; // difference in usage of a differential junction
const D_REPEAT: f64 = 0.15; // of an allele-specific junction seen again in the other sample
const MIN_SPAN: i64 = 10;

type Key = (String, String, i64, i64); // gene, chrom, intron start, end
type Phased = HashMap<(String, String), i64>; // one gene's sites: (position, changed base) -> its haplotype
type Counts = BTreeMap<String, i64>;

struct Sample {
    sites: HashMap<String, Phased>,
    two: HashSet<String>,             // genes with >= 5 reads on both haplotypes
    usage: BTreeMap<Key, [i64; 6]>,   // used, spanning, of haplotype 0, of haplotype 1
    tested: HashMap<Key, (f64, bool)>, // difference between the haplotypes, call
}

/// The rows of PREFIX.hap.NAME.tsv, `cols` picked by the header.
fn table<const N: usize>(prefix: &str, name: &str, cols: [&str; N], mut f: impl FnMut([&str; N]) -> Result<()>) -> Result<()> {
    let path = format!("{prefix}.hap.{name}.tsv");
    let mut rows = lines(&path)?.lines();
    let head = rows.next().with_context(|| format!("{path} is empty"))??;
    let head: Vec<&str> = head.split('\t').collect();
    let at = cols.iter().map(|c| head.iter().position(|h| h == c).with_context(|| format!("{path} has no column {c}"))).collect::<Result<Vec<_>>>()?;
    for l in rows {
        let l = l?;
        let v: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(v.len() == head.len(), "{path}: a row of {} columns, the header has {}: {l}", v.len(), head.len());
        f(std::array::from_fn(|i| v[at[i]])).with_context(|| format!("{path}: {l}"))?;
    }
    Ok(())
}

fn load(prefix: &str) -> Result<Sample> {
    let mut s = Sample { sites: HashMap::new(), two: HashSet::new(), usage: BTreeMap::new(), tested: HashMap::new() };
    let key = |g: &str, c: &str, a: &str, b: &str| -> Result<Key> { Ok((g.into(), c.into(), int(a)?, int(b)?)) };
    table(prefix, "sites", ["gene", "position", "changed_base", "haplotype_of_changed_base"], |[g, p, b, h]| {
        s.sites.entry(g.into()).or_default().insert((p.into(), b.into()), int(h)?);
        Ok(())
    })?;
    table(prefix, "genes", ["gene", "haplotype0_reads", "haplotype1_reads"], |[g, a, b]| {
        if int(a)? >= 5 && int(b)? >= 5 {
            s.two.insert(g.into());
        }
        Ok(())
    })?;
    table(prefix, "usage", ["gene", "chrom", "intron_start", "intron_end", "used", "spanning", "used0", "spanning0", "used1", "spanning1"], |[g, c, a, b, v @ ..]| {
        let mut n = [0; 6];
        for (n, v) in n.iter_mut().zip(v) {
            *n = int(v)?;
        }
        s.usage.insert(key(g, c, a, b)?, n);
        Ok(())
    })?;
    table(prefix, "junctions", ["gene", "chrom", "intron_start", "intron_end", "difference", "call"], |[g, c, a, b, d, call]| {
        s.tested.insert(key(g, c, a, b)?, (d.parse()?, call == "1"));
        Ok(())
    })?;
    Ok(s)
}

/// Phased sites of one gene in two samples -> (same | swapped | tie | no_shared, shared, agreeing).
fn matched(a: &Phased, b: &Phased) -> (&'static str, usize, usize) {
    let shared: Vec<bool> = a.iter().filter_map(|(k, h)| b.get(k).map(|x| x == h)).collect();
    let (n, ag) = (shared.len(), shared.iter().filter(|x| **x).count());
    (if n == 0 { "no_shared" } else if 2 * ag == n { "tie" } else if 2 * ag > n { "same" } else { "swapped" }, n, ag)
}

fn informative([ua, sa, ub, sb]: [i64; 4]) -> bool {
    sa >= MIN_SPAN && sb >= MIN_SPAN && !(ua == sa && ub == sb) && !(ua == 0 && ub == 0)
}

fn fisher([ua, sa, ub, sb]: [i64; 4]) -> f64 {
    fisher_p(ua as u64, (sa - ua) as u64, ub as u64, (sb - ub) as u64)
}

fn share(u: i64, s: i64) -> f64 {
    u as f64 / s as f64
}

/// (used, spanning) in A and in B per key -> the calls with their difference (q < 0.05, >= 0.3), and the number tested.
fn differential<K>(pairs: impl IntoIterator<Item = (K, [i64; 4])>) -> (Vec<(K, f64)>, usize) {
    let t: Vec<(K, [i64; 4])> = pairs.into_iter().filter(|(_, v)| informative(*v)).collect();
    let (n, qs) = (t.len(), bh(&t.iter().map(|(_, v)| fisher(*v)).collect::<Vec<_>>()));
    let calls = t.into_iter().zip(qs).map(|((k, [ua, sa, ub, sb]), q)| (k, q, share(ub, sb) - share(ua, sa)));
    (calls.filter(|(_, q, d)| *q < Q_MAX && d.abs() >= D_MIN).map(|(k, _, d)| (k, d)).collect(), n)
}

/// The introns in both usage tables, all reads: (used, spanning) in A, in B.
fn pooled(a: &Sample, b: &Sample) -> Vec<(Key, [i64; 4])> {
    a.usage.iter().filter_map(|(k, x)| b.usage.get(k).map(|y| (k.clone(), [x[0], x[1], y[0], y[1]]))).collect()
}

fn add(n: &mut Counts, k: impl Into<String>, v: bool) {
    *n.entry(k.into()).or_default() += i64::from(v);
}

fn listed(n: &Counts) -> String {
    n.iter().map(|(k, v)| format!("{k} {v}\n")).collect()
}

fn ratio(a: i64, b: i64) -> f64 {
    a as f64 / b.max(1) as f64
}

pub fn same(pa: &str, pb: &str, out: &str) -> Result<String> {
    let (a, b) = (load(pa)?, load(pb)?);
    let (mut n, mut swapped, none) = (Counts::new(), HashMap::new(), Phased::new());
    for g in a.two.intersection(&b.two) {
        let (st, k, ag) = matched(a.sites.get(g).unwrap_or(&none), b.sites.get(g).unwrap_or(&none));
        add(&mut n, "genes with two haplotypes in both", true);
        add(&mut n, format!("match {st}"), true);
        if st == "same" || st == "swapped" {
            swapped.insert(g.as_str(), st == "swapped");
        }
        if k >= 2 {
            add(&mut n, "genes with >= 2 shared sites", true);
            add(&mut n, "of them all sites agree", ag == 0 || ag == k);
        }
    }
    n.insert("matched".into(), swapped.len() as i64);
    for (x, y, lab) in [(&a, &b, "A in B"), (&b, &a, "B in A")] {
        for (k, (d, _)) in x.tested.iter().filter(|t| t.1 .1) {
            add(&mut n, format!("calls {lab}"), true);
            let (Some(sw), Some(&[_, _, u0, s0, u1, s1])) = (swapped.get(k.0.as_str()), y.usage.get(k)) else {
                add(&mut n, format!("calls {lab}: gene not matched or junction absent"), true);
                continue;
            };
            if s0 == 0 || s1 == 0 {
                add(&mut n, format!("calls {lab}: not testable"), true);
                continue;
            }
            add(&mut n, format!("calls {lab}: testable"), true);
            let d2 = if *sw { -1.0 } else { 1.0 } * (share(u1, s1) - share(u0, s0));
            add(&mut n, format!("calls {lab}: repeated"), fisher([u0, s0, u1, s1]) < 0.05 && d2 * d > 0.0 && d2.abs() >= D_REPEAT);
        }
    }
    let pairs = pooled(&a, &b);
    // haplotype h of A, and of B in A's numbering
    let hap = |k: &Key, h: usize| -> Option<[i64; 4]> {
        let i = 2 + 2 * if *swapped.get(k.0.as_str())? { 1 - h } else { h };
        let (x, y) = (&a.usage[k], &b.usage[k]);
        Some([x[2 + 2 * h], x[3 + 2 * h], y[i], y[i + 1]])
    };
    let (pool, npool) = differential(pairs.iter().map(|(k, v)| (k, *v)));
    let (byhap, nhap) = differential(pairs.iter().flat_map(|(k, _)| [0, 1].into_iter().filter_map(move |h| Some(((k, h), hap(k, h)?)))));
    let dp: HashSet<&Key> = pool.iter().map(|x| x.0).collect();
    let dh: HashSet<(&Key, usize)> = byhap.iter().map(|x| x.0).collect();
    let mut t = String::from("gene\tchrom\tintron_start\tintron_end\thaplotypes_matched\tA_used0\tA_spanning0\tA_used1\tA_spanning1\tB_used0\tB_spanning0\tB_used1\tB_spanning1\tA_call\tB_call\tdifferential_pooled\tdifferential_haplotype0\tdifferential_haplotype1\n");
    let call = |s: &Sample, k: &Key| u8::from(s.tested.get(k).is_some_and(|x| x.1));
    for (k, _) in &pairs {
        write!(t, "{}\t{}\t{}\t{}\t", k.0, k.1, k.2, k.3)?;
        match (hap(k, 0), hap(k, 1)) {
            (Some(x), Some(y)) => write!(t, "1\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", x[0], x[1], y[0], y[1], x[2], x[3], y[2], y[3])?,
            _ => t.push_str("0\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA"),
        }
        writeln!(t, "\t{}\t{}\t{}\t{}\t{}", call(&a, k), call(&b, k), u8::from(dp.contains(k)), u8::from(dh.contains(&(k, 0))), u8::from(dh.contains(&(k, 1))))?;
    }
    rustle::put_file(out, &t)?;
    let mut log = listed(&n);
    let c = |k: &str| n.get(k).copied().unwrap_or(0);
    let (t2, s2) = (c("genes with two haplotypes in both"), c("genes with >= 2 shared sites"));
    let (m, all) = (c("matched"), c("of them all sites agree"));
    writeln!(log, "M1 matched {m} of {t2} = {:.3}; M1b all shared sites agree {all} of {s2} = {:.3}", ratio(m, t2), ratio(all, s2))?;
    for lab in ["A in B", "B in A"] {
        let (r, te) = (c(&format!("calls {lab}: repeated")), c(&format!("calls {lab}: testable")));
        writeln!(log, "R1 repeat {lab}: {r} of {te} testable = {:.3} (calls {})", ratio(r, te), c(&format!("calls {lab}")))?;
    }
    let r = |x: usize, y: usize| ratio(x as i64, y as i64);
    writeln!(log, "D1 differential pooled: {} of {npool} = {:.5}; per haplotype: {} of {nhap} = {:.5}", pool.len(), r(pool.len(), npool), byhap.len(), r(byhap.len(), nhap))?;
    Ok(log)
}

pub fn across(pa: &str, pb: &str, out: &str) -> Result<String> {
    let (a, b) = (load(pa)?, load(pb)?);
    let mut n = Counts::new();
    let call = |s: &Sample, k: &Key| s.tested.get(k).is_some_and(|x| x.1);
    for k in a.tested.keys().chain(b.tested.keys().filter(|k| !a.tested.contains_key(*k))) {
        let what = match (call(&a, k), call(&b, k)) {
            (false, false) => continue,
            (true, true) => "allele-specific in both".to_string(),
            (ca, _) => format!("only in {}{}", if ca { "A" } else { "B" }, if (if ca { &b } else { &a }).tested.contains_key(k) { ": tested in the other, no call" } else { ": not testable in the other" }),
        };
        add(&mut n, what, true);
    }
    n.insert("tested in both".into(), a.tested.keys().filter(|k| b.tested.contains_key(*k)).count() as i64);
    for (s, lab) in [(&a, "calls A"), (&b, "calls B")] {
        n.insert(lab.into(), s.tested.values().filter(|x| x.1).count() as i64);
    }
    let pairs = pooled(&a, &b);
    let (calls, npool) = differential(pairs.iter().map(|(k, v)| (k, *v)));
    let dp: HashMap<&Key, f64> = calls.into_iter().collect();
    let mut t = String::from("gene\tchrom\tintron_start\tintron_end\tA_used\tA_spanning\tB_used\tB_spanning\tA_tested\tA_call\tB_tested\tB_call\tdifferential_pooled\tdifference_B_minus_A\n");
    for (k, v) in &pairs {
        let has = |s: &Sample| format!("{}\t{}", u8::from(s.tested.contains_key(k)), u8::from(call(s, k)));
        let d = dp.get(k).map_or("0\tNA".to_string(), |d| format!("1\t{d:.3}"));
        writeln!(t, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{d}", k.0, k.1, k.2, k.3, v[0], v[1], v[2], v[3], has(&a), has(&b))?;
    }
    rustle::put_file(out, &t)?;
    let both = pairs.len();
    Ok(format!(
        "{}D2 differential pooled: {} of {npool} = {:.5}; junctions in both usage tables {both}, only A {}, only B {}\n",
        listed(&n),
        dp.len(),
        ratio(dp.len() as i64, npool as i64),
        a.usage.len() - both,
        b.usage.len() - both
    ))
}

/// Does a differential junction follow the tissue or the individual?
pub fn follow(prefixes: [&str; 4]) -> Result<String> {
    let s = prefixes.into_iter().map(load).collect::<Result<Vec<_>>>()?; // a1, a2, b1, b2
    let mut log = String::new();
    let (mut calls, mut tested, mut diff) = (Vec::new(), Vec::new(), Vec::new());
    for (name, x, y) in [("T_a (a1 v a2)", 0, 1), ("T_b (b1 v b2)", 2, 3), ("I_1 (a1 v b1)", 0, 2), ("I_2 (a2 v b2)", 1, 3)] {
        let pairs = pooled(&s[x], &s[y]);
        let (c, n) = differential(pairs.iter().map(|(k, v)| (k.clone(), *v)));
        writeln!(log, "{name}: differential {} of {n} = {:.5}", c.len(), ratio(c.len() as i64, n as i64))?;
        calls.push(c.into_iter().collect::<HashMap<Key, f64>>());
        tested.push(pairs.iter().filter(|p| informative(p.1)).map(|p| p.0.clone()).collect::<HashSet<Key>>());
        diff.push(pairs.into_iter().filter(|(_, v)| v[1] > 0 && v[3] > 0).map(|(k, [ua, sa, ub, sb])| (k, share(ub, sb) - share(ua, sa))).collect::<HashMap<Key, f64>>());
    }
    let called: BTreeSet<&Key> = calls.iter().flat_map(|c| c.keys()).collect();
    let everywhere = |k: &Key| tested.iter().all(|t| t.contains(k));
    let (mut n, mut m) = (Counts::new(), Counts::new());
    for k in &called {
        if !everywhere(k) {
            add(&mut n, "called somewhere, not testable in all four pairs", true);
            continue;
        }
        let both = |p: usize| calls[p].get(*k).zip(calls[p + 1].get(*k)).is_some_and(|(x, y)| x * y > 0.0);
        let any = |p: usize| calls[p].contains_key(*k) || calls[p + 1].contains_key(*k);
        let (t, i) = (both(0), both(2));
        let what = if t && !any(2) {
            "follows the tissue (both tissue pairs, no individual pair)"
        } else if i && !any(0) {
            "follows the individual (both individual pairs, no tissue pair)"
        } else if t && i {
            "both tissue pairs and both individual pairs"
        } else {
            "neither (one pair only, or mixed)"
        };
        add(&mut n, what, true);
        let mean = |p: usize| (diff[p][*k] + diff[p + 1][*k]).abs() / 2.0;
        let (et, ei) = (mean(0), mean(2));
        let what = if et >= 0.2 && ei < 0.1 {
            "by size: tissue (mean tissue difference >= 0.2, individual < 0.1)"
        } else if ei >= 0.2 && et < 0.1 {
            "by size: individual (mean individual difference >= 0.2, tissue < 0.1)"
        } else {
            "by size: neither"
        };
        add(&mut m, what, true);
    }
    writeln!(log, "junctions testable in all four pairs {}; called in at least one pair {}", tested[0].iter().filter(|k| everywhere(k)).count(), called.len())?;
    Ok(log + &listed(&n) + &listed(&m))
}

/// The transcript spans of several assemblies, overlapping ones joined, strand ignored (a haplotype belongs to the place), as GTF.
pub fn models(gtfs: &[String]) -> Result<String> {
    let mut spans: BTreeMap<String, Vec<(i64, i64)>> = BTreeMap::new();
    for g in gtfs {
        for l in lines(g)?.lines() {
            let l = l?;
            let f: Vec<&str> = l.splitn(6, '\t').collect();
            if f.len() > 4 && f[2] == "transcript" {
                spans.entry(f[0].into()).or_default().push((int(f[3])?, int(f[4])?));
            }
        }
    }
    let mut out = String::new();
    for (c, v) in spans {
        for (s, e) in rustle::merge_ivs(v) {
            writeln!(out, "{c}\thapcompare\ttranscript\t{s}\t{e}\t.\t.\t.\tgene_id \"{c}:{s}-{e}\"; transcript_id \"{c}:{s}-{e}\";")?;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dir(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("hap_compare_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn haplotypes_are_matched_by_the_shared_sites() {
        let g = |v: &[(&str, &str, i64)]| -> Phased { v.iter().map(|(p, b, h)| ((p.to_string(), b.to_string()), *h)).collect() };
        let a = g(&[("5", "A", 0), ("9", "C", 1)]);
        assert_eq!(matched(&a, &g(&[("5", "A", 1), ("9", "C", 0), ("7", "G", 0)])), ("swapped", 2, 0));
        assert_eq!(matched(&a, &g(&[])), ("no_shared", 0, 0));
        assert_eq!(matched(&a, &g(&[("5", "A", 0), ("9", "C", 0)])).0, "tie");
        assert_eq!(matched(&a, &g(&[("5", "T", 1), ("9", "C", 1)])), ("same", 1, 1)); // another base at a position is another site
    }

    #[test]
    fn only_informative_junctions_are_tested() {
        let (c, n) = differential([("x", [2, 100, 90, 100]), ("y", [50, 100, 52, 100]), ("z", [100, 100, 100, 100]), ("w", [1, 5, 5, 5])]);
        assert!(n == 2 && c.len() == 1 && c[0].0 == "x");
    }

    /// PREFIX.hap.*: junction 1 at c:1-9 and 2 at c:20-30 with these [used, spanning, used0, spanning0, used1, spanning1]
    fn sample(prefix: &str, sites: &str, j: [[i64; 6]; 2], call: &str) {
        let w = |n: &str, t: String| std::fs::write(format!("{prefix}.hap.{n}.tsv"), t).unwrap();
        let u = j.map(|v| v.map(|x| x.to_string()).join("\t"));
        w("sites", format!("gene\tchrom\tposition\tchanged_base\thaplotype_of_changed_base\n{sites}"));
        w("genes", "gene\thaplotype0_reads\thaplotype1_reads\ng\t50\t50\n".into());
        w("junctions", format!("gene\tchrom\tintron_start\tintron_end\tdifference\tcall\n{call}"));
        w("usage", format!("gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\ng\tc\t1\t9\t{}\ng\tc\t20\t30\t{}\n", u[0], u[1]));
    }

    #[test]
    fn a_junction_follows_the_tissue_or_the_individual() {
        let d = dir("follow");
        let p = ["a1", "a2", "b1", "b2"].map(|x| d.join(x).display().to_string());
        for (p, (u1, u2)) in p.iter().zip([(5, 90), (90, 90), (5, 5), (90, 5)]) {
            sample(p, "", [[u1, 100, 0, 0, 0, 0], [u2, 100, 0, 0, 0, 0]], "");
        }
        let log = follow([&p[0], &p[1], &p[2], &p[3]]).unwrap();
        assert!(log.contains("follows the tissue (both tissue pairs, no individual pair) 1\n") && log.contains("follows the individual (both individual pairs, no tissue pair) 1\n"), "{log}");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// B numbers the haplotypes the other way round: its columns are swapped and A's allele-specific junction repeats there
    #[test]
    fn same_and_across_write_their_tables() {
        let d = dir("same");
        let [a, b, o] = ["a", "b", "o.tsv"].map(|x| d.join(x).display().to_string());
        sample(&a, "g\tc\t5\tA\t0\ng\tc\t9\tC\t1\n", [[45, 100, 5, 50, 40, 50], [50, 100, 25, 50, 25, 50]], "g\tc\t1\t9\t0.700\t1\n");
        sample(&b, "g\tc\t5\tA\t1\ng\tc\t9\tC\t0\n", [[45, 100, 40, 50, 5, 50], [95, 100, 45, 50, 50, 50]], "g\tc\t1\t9\t-0.700\t0\n");
        let log = same(&a, &b, &o).unwrap();
        assert!(log.starts_with("calls A in B 1\ncalls A in B: repeated 1\ncalls A in B: testable 1\ngenes with >= 2 shared sites 1\n") && log.contains("\nM1 matched 1 of 1 = 1.000; M1b all shared sites agree 1 of 1 = 1.000\nR1 repeat A in B: 1 of 1 testable = 1.000 (calls 1)\nR1 repeat B in A: 0 of 0 testable = 0.000 (calls 0)\nD1 differential pooled: 1 of 2 = 0.50000; per haplotype: 2 of 4 = 0.50000\n"), "{log}");
        let t = std::fs::read_to_string(&o).unwrap();
        assert_eq!(t.split_once('\n').unwrap().1, "g\tc\t1\t9\t1\t5\t50\t40\t50\t5\t50\t40\t50\t1\t0\t0\t0\t0\ng\tc\t20\t30\t1\t25\t50\t25\t50\t50\t50\t45\t50\t0\t0\t1\t1\t1\n");
        let log = across(&a, &b, &o).unwrap();
        assert_eq!(log, "calls A 1\ncalls B 0\nonly in A: tested in the other, no call 1\ntested in both 1\nD2 differential pooled: 1 of 2 = 0.50000; junctions in both usage tables 2, only A 0, only B 0\n");
        assert_eq!(std::fs::read_to_string(&o).unwrap().split_once('\n').unwrap().1, "g\tc\t1\t9\t45\t100\t45\t100\t1\t1\t1\t0\t0\tNA\ng\tc\t20\t30\t50\t100\t95\t100\t0\t0\t0\t0\t1\t0.450\n");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn models_join_overlapping_spans_of_either_strand() {
        let d = dir("models");
        let [a, b] = ["a", "b"].map(|x| d.join(x).display().to_string());
        std::fs::write(&a, "c1\tx\ttranscript\t10\t50\t.\t+\t.\tg\nc1\tx\texon\t10\t50\t.\t+\t.\tg\nc1\tx\ttranscript\t200\t300\t.\t-\t.\tg\n").unwrap();
        std::fs::write(&b, "c1\tx\ttranscript\t40\t90\t.\t-\t.\tg\nc2\tx\ttranscript\t5\t9\t.\t+\t.\tg\n").unwrap();
        let row = |c: &str, s: i64, e: i64| format!("{c}\thapcompare\ttranscript\t{s}\t{e}\t.\t.\t.\tgene_id \"{c}:{s}-{e}\"; transcript_id \"{c}:{s}-{e}\";\n");
        assert_eq!(models(&[a, b]).unwrap(), row("c1", 10, 90) + &row("c1", 200, 300) + &row("c2", 5, 9));
        let _ = std::fs::remove_dir_all(&d);
    }
}

//! tools/cluster_verdict.py in Rust, same bytes (register 2570; stage copies, RUSTLE_ON=copies-clusters): the loci tied
//! reads touch are compared with each other (minimap2 on PATH) and joined into clusters of near-identical sequence; a tied
//! read is decided for a cluster when every alignment within --lead `ms` of its best lies in that one cluster.
use super::{int, lines, Iv};
use anyhow::{Context, Result};
use indexmap::IndexMap;
use rustle::{cigar_ops, quoted};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::BufRead as _;

const OUTSIDE: &str = "outside";

pub struct Args<'a> {
    pub gtf: &'a str,
    pub fasta: &'a str,
    pub ties: &'a str,
    pub out: &'a str,
    pub identity: f64,
    pub lead: i64,
    pub threads: usize,
    pub genomic: bool,
    pub complete: bool,
    pub snv: bool,
}

type Pair = (String, String);

fn pair(a: &str, b: &str) -> Pair {
    if a < b { (a.to_string(), b.to_string()) } else { (b.to_string(), a.to_string()) }
}

/// {(a, b) a < b: (aligned share of the shorter, identity)} from the ONE alignment line of the pair with the most aligned
/// bases; identity = 1 - substitutions / aligned columns without gaps (the cg tag written with --eqx)
fn pair_stats(paf: &[&str]) -> Result<HashMap<Pair, (f64, f64)>> {
    let mut best: HashMap<Pair, (f64, f64)> = HashMap::new();
    for l in paf {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] == f[5] {
            continue;
        }
        let ops = cigar_ops(f[12..].iter().find_map(|x| x.strip_prefix("cg:Z:")).unwrap_or(""), b"=XID");
        let n = |k: u8| ops.iter().filter(|o| o.1 == k).map(|o| o.0).sum::<i64>();
        let (eq, x) = (n(b'='), n(b'X'));
        let share = (eq + x) as f64 / int(f[1])?.min(int(f[6])?).max(1) as f64;
        let v = (if share < 1.0 { share } else { 1.0 }, eq as f64 / (eq + x).max(1) as f64);
        let k = pair(f[0], f[5]);
        if best.get(&k).is_none_or(|b| v > *b) {
            best.insert(k, v);
        }
    }
    Ok(best)
}

/// -> {locus: cluster representative}. single linkage: a chain of passing pairs is one cluster; complete: every pair of a
/// cluster passes (pairs taken from the most similar down; two clusters merge only when all their cross pairs pass)
fn join<'a>(loci: impl Iterator<Item = &'a str>, paf: &[&str], identity: f64, complete: bool, snv: bool) -> Result<HashMap<String, String>> {
    let mut p: HashMap<Pair, f64> = HashMap::new();
    if snv {
        p = pair_stats(paf)?.into_iter().filter(|(_, v)| v.0 >= 0.5 && v.1 >= identity).map(|(k, v)| (k, v.1)).collect();
    } else {
        // as since row 1974: a pair passes when ONE alignment line covers >= half of the shorter at the identity
        for l in paf {
            let f: Vec<&str> = l.split('\t').collect();
            let (cols, idn) = (int(f[10])?, int(f[9])? as f64 / int(f[10])?.max(1) as f64);
            if f[0] != f[5] && cols as f64 >= 0.5 * int(f[1])?.min(int(f[6])?) as f64 && idn >= identity {
                let e = p.entry(pair(f[0], f[5])).or_insert(0.0);
                if idn > *e {
                    *e = idn;
                }
            }
        }
    }
    let mut parent: HashMap<String, String> = HashMap::new();
    fn find(p: &mut HashMap<String, String>, x: &str) -> String {
        let mut x = x.to_string();
        while *p.entry(x.clone()).or_insert_with(|| x.clone()) != x {
            let up = p[&p[&x]].clone();
            p.insert(x, up.clone());
            x = up;
        }
        x
    }
    let mut members: HashMap<String, BTreeSet<String>> = HashMap::new();
    let mut order: Vec<(&Pair, f64)> = p.iter().map(|(k, v)| (k, *v)).collect();
    order.sort_by(|x, y| y.1.total_cmp(&x.1).then_with(|| x.0.cmp(y.0)));
    for ((a, b), _) in order {
        let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
        if ra == rb {
            continue;
        }
        let (ra, rb) = if ra < rb { (ra, rb) } else { (rb, ra) };
        if complete {
            let mb = members.remove(&rb).unwrap_or_else(|| BTreeSet::from([rb.clone()]));
            let ma = members.entry(ra.clone()).or_insert_with(|| BTreeSet::from([ra.clone()]));
            if !ma.iter().all(|x| mb.iter().all(|y| p.contains_key(&pair(x, y)))) {
                members.insert(rb, mb);
                continue;
            }
            ma.extend(mb);
        }
        parent.insert(rb, ra);
    }
    Ok(loci.map(|g| (g.to_string(), find(&mut parent, g))).collect())
}

/// rows {locus: gap} of one read -> the cluster it is decided for, or None (ambiguous)
fn verdict<'a>(rows: &IndexMap<String, i64>, cluster: &'a HashMap<String, String>, lead: i64) -> Option<&'a str> {
    let cs: HashSet<Option<&str>> = rows.iter().filter(|x| *x.1 < lead).map(|(g, _)| if g == OUTSIDE { None } else { cluster.get(g).map(String::as_str) }).collect();
    if cs.len() == 1 { cs.into_iter().next().unwrap() } else { None }
}

pub fn cluster_verdict(a: &Args) -> Result<()> {
    // {read: {locus: smallest gap}}, in the table's order
    let mut t: IndexMap<String, IndexMap<String, i64>> = IndexMap::new();
    for l in lines(a.ties)?.lines() {
        let l = l?;
        if l.starts_with('#') || l.starts_with("read\t") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() >= 3, "{}: a line with fewer than three fields: {l}", a.ties);
        let (gap, e) = (int(f[2])?, t.entry(f[0].to_string()).or_default());
        let g = e.entry(f[1].to_string()).or_insert(gap);
        *g = gap.min(*g);
    }
    let mut placed: HashMap<String, i64> = HashMap::new();
    for l in lines(&format!("{}.placed.tsv", a.ties))?.lines().skip(1) {
        let l = l?;
        let (g, n) = l.split_once('\t').with_context(|| format!("{}.placed.tsv: not two columns: {l}", a.ties))?;
        placed.insert(g.to_string(), int(n)?);
    }
    let want: HashSet<&str> = t.values().flat_map(|r| r.keys()).map(String::as_str).filter(|g| *g != OUTSIDE).collect();
    // per locus: chrom, strand, the exons of its transcript with the most exon bases (the first of equals), in the order
    // of the loci's first exon lines
    let mut ex: IndexMap<(String, String), Vec<Iv>> = IndexMap::new();
    let mut at: HashMap<String, (String, String)> = HashMap::new();
    for l in lines(a.gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let g = quoted(f[8], "gene_id \"").with_context(|| format!("{}: an exon line without gene_id: {l}", a.gtf))?;
        if want.contains(g) {
            let tx = quoted(f[8], "transcript_id \"").with_context(|| format!("{}: an exon line without transcript_id: {l}", a.gtf))?;
            ex.entry((g.to_string(), tx.to_string())).or_default().push((int(f[3])? - 1, int(f[4])?));
            at.insert(g.to_string(), (f[0].to_string(), f[6].to_string()));
        }
    }
    let mut longest: IndexMap<&str, (i64, Vec<Iv>)> = IndexMap::new();
    for ((g, _), e) in &ex {
        let n: i64 = e.iter().map(|x| x.1 - x.0).sum();
        if n > longest.get(g.as_str()).map_or(0, |b| b.0) {
            let mut e = e.clone();
            e.sort_unstable();
            longest.insert(g.as_str(), (n, e));
        }
    }
    let fa = rustle::genome::IndexedFasta::open(a.fasta).with_context(|| format!("open {}", a.fasta))?;
    let dir = std::path::Path::new(a.out).parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(std::path::Path::new(".")).join(format!("cluster_verdict.{}.tmp", std::process::id()));
    std::fs::create_dir_all(&dir).with_context(|| format!("create {}", dir.display()))?;
    let run = || -> Result<std::process::Output> {
        let mut text = Vec::new();
        for (g, (_, e)) in &longest {
            let (c, s) = &at[*g];
            let get = |x: i64, y: i64| fa.fetch(c, x, y).with_context(|| format!("{} has no contig {c}", a.fasta));
            let mut seq = if a.genomic { get(e[0].0, e[e.len() - 1].1)? } else { e.iter().map(|x| get(x.0, x.1)).collect::<Result<Vec<_>>>()?.concat() };
            if s == "-" {
                seq.reverse();
                seq.iter_mut().for_each(|b| *b = match *b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', b'a' => b't', b'c' => b'g', b'g' => b'c', b't' => b'a', x => x });
            }
            text.extend_from_slice(format!(">{g}\n").as_bytes());
            text.extend_from_slice(&seq);
            text.push(b'\n');
        }
        let f = dir.join("loci.fa");
        std::fs::write(&f, text).with_context(|| format!("write {}", f.display()))?;
        std::process::Command::new("minimap2").args(["-cx", "asm20", "-X", "--eqx", "-N", "100", "-p", "0.3", "-t", &a.threads.to_string()]).args([&f, &f]).output().context("run minimap2")
    };
    let r = run();
    let _ = std::fs::remove_dir_all(&dir);
    let r = r?;
    if !r.status.success() {
        let e = String::from_utf8_lossy(&r.stderr);
        let tail: String = e.chars().rev().take(300).collect::<Vec<_>>().into_iter().rev().collect();
        eprintln!("cluster_verdict: minimap2 failed: {tail}");
        std::process::exit(1);
    }
    let paf = String::from_utf8(r.stdout).context("minimap2's output is not UTF-8")?;
    let cl = join(want.iter().copied(), &paf.lines().collect::<Vec<_>>(), a.identity, a.complete, a.snv)?;
    let mut members: HashMap<&str, Vec<&str>> = HashMap::new();
    cl.iter().for_each(|(g, c)| members.entry(c.as_str()).or_default().push(g.as_str()));
    members.values_mut().for_each(|m| m.sort_unstable());
    let (mut dec, mut amb, mut ldec, mut lamb): (HashMap<&str, i64>, HashMap<&str, i64>, HashMap<&str, i64>, HashMap<&str, i64>) = Default::default();
    let (mut nd, mut na, mut one) = (0usize, 0usize, 0usize);
    for rows in t.values() {
        let near: Vec<&str> = rows.iter().filter(|x| *x.1 < a.lead && x.0 != OUTSIDE).map(|x| x.0.as_str()).collect();
        match verdict(rows, &cl, a.lead) {
            None => {
                na += 1;
                near.iter().for_each(|g| *lamb.entry(*g).or_default() += 1);
                near.iter().map(|g| cl[*g].as_str()).collect::<HashSet<_>>().into_iter().for_each(|c| *amb.entry(c).or_default() += 1);
            }
            Some(v) => {
                nd += 1;
                *dec.entry(v).or_default() += 1;
                one += (near.len() == 1) as usize;
                near.iter().for_each(|g| *ldec.entry(*g).or_default() += 1);
            }
        }
    }
    let n = |m: &HashMap<&str, i64>, k: &str| m.get(k).copied().unwrap_or(0);
    let pl = |g: &str| placed.get(g).copied().unwrap_or(0);
    let mut order: Vec<&str> = members.keys().copied().collect();
    order.sort_by_key(|c| (std::cmp::Reverse(members[*c].len()), *c));
    let ids: HashMap<&str, String> = order.iter().enumerate().map(|(i, c)| (*c, format!("C{}", i + 1))).collect();
    let mut text = String::from("cluster\tloci\treads_placed_alone\ttied_reads_decided\tambiguous_reads_touching\tmembers\n");
    for c in &order {
        let m = &members[*c];
        writeln!(text, "{}\t{}\t{}\t{}\t{}\t{}", ids[*c], m.len(), m.iter().map(|g| pl(g)).sum::<i64>(), n(&dec, c), n(&amb, c), m.join(","))?;
    }
    let mut loci_text = String::from("locus\tcluster\tloci_in_cluster\treads_placed_alone\ttied_reads_decided_for_the_cluster\tambiguous_reads\n");
    let mut sorted: Vec<&String> = cl.keys().collect();
    sorted.sort_unstable();
    for g in sorted {
        let c = cl[g].as_str();
        writeln!(loci_text, "{g}\t{}\t{}\t{}\t{}\t{}", ids[c], members[c].len(), pl(g), n(&ldec, g), n(&lamb, g))?;
    }
    let (p1, p2) = (format!("{}.clusters.tsv", a.out), format!("{}.cluster_loci.tsv", a.out));
    std::fs::write(format!("{p1}.tmp"), text).with_context(|| format!("write {p1}.tmp"))?;
    std::fs::write(format!("{p2}.tmp"), loci_text).with_context(|| format!("write {p2}.tmp"))?;
    std::fs::rename(format!("{p1}.tmp"), &p1)?;
    std::fs::rename(format!("{p2}.tmp"), &p2)?;
    // the loci a decided read names, in the median
    let mut sz: Vec<(usize, i64)> = dec.iter().map(|(c, k)| (members[*c].len(), *k)).collect();
    sz.sort_unstable();
    let (mut med, mut left) = (0, (nd / 2) as i64);
    for (s, k) in sz {
        med = s;
        left -= k;
        if left < 0 {
            break;
        }
    }
    println!(
        "cluster_verdict: {} tied reads: {nd} decided for a cluster ({:.3}; {one} of them for a single locus), {na} ambiguous; {} clusters over {} loci, {} with several loci, largest {}; a decided read names {med} loci in the median -> {}.clusters.tsv, .cluster_loci.tsv",
        t.len(),
        nd as f64 / t.len().max(1) as f64,
        members.len(),
        cl.len(),
        members.values().filter(|m| m.len() > 1).count(),
        members.values().map(Vec::len).max().unwrap_or(0),
        a.out
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linkage_pair_statistics_and_verdicts_follow_the_script() {
        // the cases of tools/cluster_verdict.py --selftest
        let l3 = ["A\t1000\t0\t1000\t+\tB\t1000\t0\t1000\t995\t1000\t60\tcg:Z:995=5X", "B\t1000\t0\t1000\t+\tC\t1000\t0\t1000\t995\t1000\t60\tcg:Z:995=5X", "A\t1000\t0\t1000\t+\tC\t1000\t0\t1000\t985\t1000\t60\tcg:Z:985=15X"];
        let abc = || ["A", "B", "C"].into_iter();
        let (s1, c1) = (join(abc(), &l3, 0.99, false, false).unwrap(), join(abc(), &l3, 0.99, true, false).unwrap());
        assert!(s1["A"] == s1["B"] && s1["B"] == s1["C"] && c1["A"] == c1["B"] && c1["B"] != c1["C"]); // the chain A-B-C is one cluster by single linkage only
        let p = pair_stats(&["A\t1000\t0\t1000\t+\tB\t1000\t0\t1010\t990\t1010\t60\tcg:Z:500=10I490=10X"]).unwrap();
        assert_eq!(p[&pair("A", "B")].1, 990.0 / 1000.0); // gaps do not count as variants
        let p = pair_stats(&["A\t1000\t0\t300\t+\tB\t1000\t0\t300\t300\t300\t0\ttp:A:P\tcg:Z:300=", "A\t1000\t0\t900\t+\tB\t1000\t0\t900\t891\t900\t0\ttp:A:S\tcg:Z:891=9X"]).unwrap();
        assert_eq!(p[&pair("A", "B")], (0.9, 0.99)); // the longer line, secondary or not
        let cl = join(["A", "B", "C", "D"].into_iter(), &["A\t1000\t0\t1000\t+\tB\t1000\t0\t1000\t995\t1000\t60", "A\t1000\t0\t400\t+\tC\t1000\t0\t400\t400\t400\t60", "C\t1000\t0\t1000\t+\tD\t1000\t0\t1000\t980\t1000\t60"], 0.99, false, false).unwrap();
        assert_eq!((cl["A"].as_str(), cl["B"].as_str(), cl["C"].as_str(), cl["D"].as_str()), ("A", "A", "C", "D")); // short hit and 98% hit join nothing
        let rows = |v: &[(&str, i64)]| v.iter().map(|x| (x.0.to_string(), x.1)).collect::<IndexMap<String, i64>>();
        assert_eq!((verdict(&rows(&[("A", 0), ("B", 0)]), &cl, 10), verdict(&rows(&[("A", 0), ("C", 4)]), &cl, 10), verdict(&rows(&[("A", 0), ("C", 10)]), &cl, 10)), (Some("A"), None, Some("A")));
        assert_eq!((verdict(&rows(&[("A", 0), (OUTSIDE, 3)]), &cl, 10), verdict(&rows(&[("A", 0), (OUTSIDE, 10)]), &cl, 10), verdict(&rows(&[(OUTSIDE, 0)]), &cl, 10)), (None, Some("A"), None));
    }
}

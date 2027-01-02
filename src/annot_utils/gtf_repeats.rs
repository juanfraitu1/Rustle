//! `rustle gtf-repeats IN.gtf REPEATS OUT.gtf`: `repeat_class` and `repeat_share` on the transcripts that lie in repeats. A label
//! only: no transcript is dropped or changed. Driver: `--label-repeats FILE`, run on PREFIX.final.gtf after its last step.
//!
//! REPEATS = RepeatMasker's .out table, or a BED with the class in column 4 (`LINE/L1`, `Satellite`); either may be gzipped. A
//! transcript gets the label when at least half of its exon bases lie in elements of one class (the part before the `/`).
//! `repeat_class` is the class/family holding most of those bases, `repeat_share` the share of the exon bases in the class.

use super::each_line;
use anyhow::{ensure, Context, Result};
use rustle::{int, quoted};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

/// contig -> disjoint elements (start, end, class) by position, 1-based closed; a base in two elements belongs to the first
type Elements = HashMap<String, Vec<(i64, i64, usize)>>;

fn elements(path: &str) -> Result<(Vec<String>, Elements)> {
    let (mut ids, mut el): (HashMap<String, usize>, Elements) = Default::default();
    each_line(path, path.ends_with(".gz"), |l, _| {
        let t: Vec<&str> = l.split('\t').collect();
        let (c, a, b, k) = if t.len() >= 3 && rustle::digits(t[1]) && rustle::digits(t[2]) {
            let k = t.get(3).filter(|k| !k.is_empty()).with_context(|| format!("{path}: no repeat class in column 4: {l}"))?;
            (t[0], int(t[1])? + 1, int(t[2])?, *k)
        } else {
            let f: Vec<&str> = l.split_whitespace().collect();
            if f.len() < 11 || ![f[0], f[5], f[6]].iter().all(|x| rustle::digits(x)) {
                return Ok(()); // a header line
            }
            (f[4], int(f[5])?, int(f[6])?, f[10])
        };
        let k = k.replace('?', ""); // RepeatMasker's mark of an uncertain class
        let n = ids.len();
        let k = *ids.entry(k).or_insert(n);
        if !el.contains_key(c) {
            el.insert(c.to_string(), Vec::new());
        }
        el.get_mut(c).unwrap().push((a, b, k));
        Ok(())
    })?;
    for v in el.values_mut() {
        v.sort_unstable();
        let mut end = 0;
        v.retain_mut(|x| {
            x.0 = x.0.max(end + 1);
            end = end.max(x.1);
            x.0 <= x.1
        });
    }
    let mut names = vec![String::new(); ids.len()];
    for (k, i) in ids {
        names[i] = k;
    }
    Ok((names, el))
}

/// contig -> merged elements (starts, ends) of the classes in `list` (`SINE,LINE`, `Alu`, `LINE/L1`: a class, a family or both).
pub(crate) fn of_classes(path: &str, list: &str) -> Result<HashMap<String, (Vec<i64>, Vec<i64>)>> {
    let (names, el) = elements(path)?;
    let is = |k: &str, w: &str| k.eq_ignore_ascii_case(w) || k.split('/').any(|p| p.eq_ignore_ascii_case(w));
    let want: Vec<&str> = list.split(',').map(str::trim).filter(|w| !w.is_empty()).collect();
    let mut all: Vec<&str> = names.iter().map(String::as_str).collect();
    all.sort_unstable();
    ensure!(!want.is_empty(), "no repeat class named; {path} has {}", all.join(", "));
    for w in &want {
        ensure!(names.iter().any(|k| is(k, w)), "no repeat class {w} in {path}; it has {}", all.join(", "));
    }
    let take: Vec<bool> = names.iter().map(|k| want.iter().any(|w| is(k, w))).collect();
    let pick = |v: Vec<(i64, i64, usize)>| v.into_iter().filter(|x| take[x.2]).map(|x| (x.0, x.1)).unzip();
    Ok(el.into_iter().map(|(c, v)| (c, pick(v))).collect())
}

pub fn run(gtf: &str, repeats: &str, out: &str) -> Result<()> {
    let (names, el) = elements(repeats)?;
    let mut tx: HashMap<String, (i64, BTreeMap<usize, i64>)> = HashMap::new(); // transcript -> exon bases, of them per class/family
    let mut fits = false;
    each_line(gtf, false, |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let (s, e) = (int(f[3])?, int(f[4])?);
            let x = tx.entry(quoted(f[8], "transcript_id \"").with_context(|| format!("{gtf}: no transcript_id: {l}"))?.to_string()).or_default();
            x.0 += e - s + 1;
            if let Some(v) = el.get(f[0]) {
                fits = true;
                for (a, b, k) in v[v.partition_point(|y| y.1 < s)..].iter().take_while(|y| y.0 <= e) {
                    *x.1.entry(*k).or_default() += e.min(*b) - s.max(*a) + 1;
                }
            }
        }
        Ok(())
    })?;
    ensure!(fits, "no contig of {gtf} is in {repeats}: another genome, other contig names, or not a RepeatMasker .out / BED file");
    let label = |t: &str| {
        let (all, by) = tx.get(t)?;
        let class = |k: usize| names[k].split('/').next().unwrap_or("");
        let mut sum: BTreeMap<&str, i64> = BTreeMap::new();
        for (k, n) in by {
            *sum.entry(class(*k)).or_default() += n;
        }
        let (c, n) = sum.into_iter().max_by_key(|x| x.1).filter(|x| 2 * x.1 >= *all)?;
        let k = by.iter().filter(|x| class(*x.0) == c).max_by_key(|x| x.1)?.0;
        Some((&names[*k], n as f64 / *all as f64))
    };
    let (mut n, mut classes) = (0, BTreeMap::<&str, usize>::new());
    let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
    each_line(gtf, false, |l, nl| {
        let end = if nl { "\n" } else { "" };
        if l.split('\t').nth(2) == Some("transcript") {
            n += 1;
            let had = quoted(l, "repeat_class \"").is_some();
            if let Some((k, share)) = quoted(l, "transcript_id \"").filter(|_| !had).and_then(label) {
                *classes.entry(k.split('/').next().unwrap_or("")).or_default() += 1;
                let l = l.trim_end();
                write!(w, "{l}{} repeat_class \"{k}\"; repeat_share \"{share:.2}\";{end}", if l.ends_with(';') { "" } else { ";" })?;
                return Ok(());
            }
        }
        Ok(write!(w, "{l}{end}")?)
    })?;
    w.flush()?;
    let per: Vec<String> = classes.iter().map(|(k, m)| format!("{k} {m}")).collect();
    println!("{} of {n} transcripts labelled as repeat ({})", classes.values().sum::<usize>(), per.join(", "));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tx(c: &str, id: &str, exons: &[(i64, i64)]) -> String {
        let a = format!("gene_id \"g\"; transcript_id \"{id}\";");
        let mut s = format!("{c}\trustle\ttranscript\t{}\t{}\t.\t+\t.\t{a}\n", exons[0].0, exons[exons.len() - 1].1);
        for (x, y) in exons {
            s += &format!("{c}\trustle\texon\t{x}\t{y}\t.\t+\t.\t{a}\n");
        }
        s
    }

    fn dir(name: &str) -> impl Fn(&str) -> String {
        let d = std::env::temp_dir().join(format!("rustle_gtf_repeats_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        move |f| d.join(f).display().to_string()
    }

    fn labels(gtf: &str) -> Vec<(String, String, String)> {
        let q = |l: &str, k: &str| quoted(l, k).unwrap_or("-").to_string();
        std::fs::read_to_string(gtf).unwrap().lines().filter(|l| l.split('\t').nth(2) == Some("transcript"))
            .map(|l| (q(l, "transcript_id \""), q(l, "repeat_class \""), q(l, "repeat_share \""))).collect()
    }

    /// Exons count, introns do not; families of one class add up, two classes do not; overlapping elements count a base once.
    #[test]
    fn transcripts_mostly_in_one_class_are_labelled() {
        let p = dir("label");
        let gtf = [
            tx("c", "half", &[(1001, 1100)]),
            tx("c", "less", &[(1002, 1101)]),
            tx("c", "intron", &[(901, 950), (1101, 1150)]),
            tx("c", "families", &[(2001, 2100)]),
            tx("c", "classes", &[(3001, 3100)]),
            tx("c", "twice", &[(4001, 4100)]),
            tx("d", "elsewhere", &[(1001, 1100)]),
        ]
        .concat();
        std::fs::write(p("in.gtf"), &gtf).unwrap();
        let el = [(950, 1050, "LINE/L1"), (2000, 2030, "LTR/ERV1"), (2060, 2100, "LTR/ERVL?"), (3000, 3040, "SINE/Alu"), (3060, 3100, "LINE/L1"), (4000, 4040, "Satellite"), (4010, 4040, "Satellite")];
        // the same elements as a BED and as a gzipped RepeatMasker table, which counts from 1
        std::fs::write(p("r.bed"), el.iter().map(|(a, b, k)| format!("c\t{a}\t{b}\t{k}\n")).collect::<String>()).unwrap();
        let mut gz = flate2::write::GzEncoder::new(std::fs::File::create(p("r.out.gz")).unwrap(), flate2::Compression::default());
        write!(gz, "   SW  perc perc perc  query      position in query           matching       repeat\nscore  div. del. ins.  sequence    begin     end    (left)    repeat         class/family\n\n").unwrap();
        for (a, b, k) in el {
            writeln!(gz, "  311  32.7  3.2  3.9  c   {}  {b}   (14400) +  NAME   {k}   3753 3907 (1128) 7", a + 1).unwrap();
        }
        gz.finish().unwrap();
        let want: Vec<(String, String, String)> = [("half", "LINE/L1", "0.50"), ("less", "-", "-"), ("intron", "-", "-"), ("families", "LTR/ERVL", "0.70"), ("classes", "-", "-"), ("twice", "-", "-"), ("elsewhere", "-", "-")]
            .iter().map(|(a, b, c)| (a.to_string(), b.to_string(), c.to_string())).collect();
        for r in ["r.bed", "r.out.gz"] {
            run(&p("in.gtf"), &p(r), &p("out.gtf")).unwrap();
            assert_eq!(labels(&p("out.gtf")), want, "{r}");
        }
        // nothing but the labels is new, and a second run (transcripts appended in between) labels only what has none
        let text = std::fs::read_to_string(p("out.gtf")).unwrap();
        assert_eq!(text.replace(" repeat_class \"LINE/L1\"; repeat_share \"0.50\";", "").replace(" repeat_class \"LTR/ERVL\"; repeat_share \"0.70\";", ""), gtf);
        std::fs::write(p("more.gtf"), text.clone() + &tx("c", "late", &[(1001, 1050)])).unwrap();
        run(&p("more.gtf"), &p("r.bed"), &p("again.gtf")).unwrap();
        let again = std::fs::read_to_string(p("again.gtf")).unwrap();
        assert!(again.starts_with(&text));
        assert_eq!(labels(&p("again.gtf")).last().unwrap(), &("late".to_string(), "LINE/L1".to_string(), "1.00".to_string()));
    }

    /// Another genome's table, and a BED without classes, must not pass as "no repeats".
    #[test]
    fn a_table_that_cannot_label_is_an_error() {
        let p = dir("errors");
        std::fs::write(p("in.gtf"), tx("c", "t", &[(1001, 1100)])).unwrap();
        for (text, say) in [("chrC\t0\t9\tLINE/L1\n", "no contig"), ("", "no contig"), ("c\t1000\t1100\n", "column 4")] {
            std::fs::write(p("r.bed"), text).unwrap();
            let e = run(&p("in.gtf"), &p("r.bed"), &p("out.gtf")).err().unwrap_or_else(|| panic!("{text:?} was taken")).to_string();
            assert!(e.contains(say), "{e}");
        }
    }
}

//! Stage `multicopy` after its candidates (`utilities multicopy-candidates`, mod one_read): the ports of
//! tools/multicopy_rescue.py `select` and `annotate` (rows 1863-1871), same files and same stdout line.
//!   utilities multicopy-select BASE.gtf CAND.gtf UNION.fam.copies.tsv OUT.gtf OUT.tsv
//!     after the families stage has run on BASE + CAND: keep the candidates whose locus is a copy of a family of >= 2
//!     loci. OUT.gtf = BASE + the kept candidates (transcript lines tagged multicopy_rescue "1", or "mono" for a
//!     single-exon one); OUT.tsv = one line per kept locus: gene_id, family_id, family_copies, base_copies.
//!   utilities multicopy-annotate MULTICOPY.gtf EQ.loci.tsv OUT.gtf GROUPS.tsv
//!     read counts that do not multiply over indistinguishable copies (row 1871). Every transcript line gets its LOCUS's
//!     reads_placed, reads_em, reads_max, tie_group, tie_group_loci and reads_tieadj = its own `reads` x reads_em /
//!     reads_max (the split is the locus's, not the transcript's). GROUPS.tsv = one line per tie group: loci, molecules
//!     placed in it, tied molecules, min_expressed = max(1, loci with >= 2 placed molecules) .. max_expressed = its loci.
use anyhow::{anyhow, bail, Context, Result};
use indexmap::IndexMap;
use rustle::quoted;
use std::collections::{BTreeSet, HashMap, HashSet};

/// A text file with Python's line ends (text mode turns `\r\n` and a lone `\r` into `\n`).
fn read(path: &str) -> Result<String> {
    let t = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    Ok(if t.contains('\r') { t.replace("\r\n", "\n").replace('\r', "\n") } else { t })
}

fn put(path: &str, text: &str) -> Result<()> {
    let tmp = format!("{path}.tmp");
    std::fs::write(&tmp, text).with_context(|| format!("write {tmp}"))?;
    std::fs::rename(&tmp, path).with_context(|| format!("rename {tmp} to {path}"))
}

/// (column -> index, rows) of a tab-separated table with a header line.
fn table<'a>(text: &'a str, path: &str) -> Result<(HashMap<&'a str, usize>, Vec<Vec<&'a str>>)> {
    let mut rows = text.split_inclusive('\n').map(|l| l.strip_suffix('\n').unwrap_or(l).split('\t').collect::<Vec<_>>());
    let h = rows.next().with_context(|| format!("{path} is empty"))?;
    Ok((h.into_iter().enumerate().map(|(i, c)| (c, i)).collect(), rows.collect()))
}

/// The indices of the named columns; every row must reach the last of them.
fn columns<const N: usize>(h: &HashMap<&str, usize>, rows: &[Vec<&str>], names: [&str; N], path: &str) -> Result<[usize; N]> {
    let mut ix = [0; N];
    for (i, c) in ix.iter_mut().zip(names) {
        *i = *h.get(c).ok_or_else(|| anyhow!("{path} has no column {c}"))?;
    }
    let need = ix.iter().max().map_or(0, |m| m + 1);
    match rows.iter().position(|r| r.len() < need) {
        Some(n) => bail!("{path}: line {} has {} fields, {need} needed", n + 2, rows[n].len()),
        None => Ok(ix),
    }
}

/// A transcript line with one more attribute at its end.
fn tagged(line: &str, attrs: &str) -> String {
    format!("{}; {attrs};\n", line.trim_end().trim_end_matches(';'))
}

/// -> (kept loci, their transcripts)
pub fn select(base: &str, cand: &str, copies: &str, out: &str, tsv: &str) -> Result<(usize, usize)> {
    let (ct, cand_text) = (read(copies)?, read(cand)?);
    let (h, rows) = table(&ct, copies)?;
    let [gi, fi] = columns(&h, &rows, ["gene_id", "family_id"], copies)?;
    let (mut fam, mut of): (HashMap<&str, HashSet<&str>>, HashMap<&str, &str>) = Default::default();
    for r in &rows {
        fam.entry(r[fi]).or_default().insert(r[gi]);
        of.insert(r[gi], r[fi]);
    }
    let have: HashSet<&str> = cand_text.lines().filter_map(|l| quoted(l, "gene_id \"")).collect();
    let keep: BTreeSet<&str> = of.iter().filter(|(g, k)| have.contains(*g) && fam[*k].len() >= 2).map(|(g, _)| *g).collect();
    let id = |a: &'_ str, key: &str| quoted(a, key).map(str::to_string).with_context(|| format!("{cand}: a line without {key}...\""));
    let mut exons: HashMap<String, usize> = HashMap::new();
    for l in cand_text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if *f.get(2).with_context(|| format!("{cand}: a line with fewer than 3 fields"))? == "exon" {
            *exons.entry(id(f.get(8).with_context(|| format!("{cand}: an exon line with fewer than 9 fields"))?, "transcript_id \"")?).or_default() += 1;
        }
    }
    let (mut gtf, mut n) = (read(base)?, 0);
    for l in cand_text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && keep.contains(id(f[8], "gene_id \"")?.as_str()) {
            if f[2] == "transcript" {
                n += 1;
                let mono = exons.get(&id(f[8], "transcript_id \"")?) == Some(&1);
                gtf += &tagged(l, &format!("multicopy_rescue \"{}\"", if mono { "mono" } else { "1" }));
            } else {
                gtf += l;
            }
        }
    }
    put(out, &gtf)?;
    let mut t = "gene_id\tfamily_id\tfamily_copies\tbase_copies\n".to_string();
    for g in &keep {
        let members = &fam[of[g]];
        t += &format!("{g}\t{}\t{}\t{}\n", of[g], members.len(), members.iter().filter(|x| !x.starts_with("MC_")).count());
    }
    put(tsv, &t)?;
    Ok((keep.len(), n))
}

/// The value of `reads "..."` as a whole attribute made of digits and dots (re: `(?:^|[ ;])reads "([0-9.]+)"`).
fn reads_attr(a: &str) -> Option<&str> {
    let mut from = 0;
    while let Some(p) = a[from..].find("reads \"") {
        let (i, v) = (from + p, from + p + 7);
        let n = a[v..].find('"')?;
        if (i == 0 || a[..i].ends_with([' ', ';'])) && n > 0 && a[v..v + n].bytes().all(|b| b.is_ascii_digit() || b == b'.') {
            return Some(&a[v..v + n]);
        }
        from = i + 1;
    }
    None
}

fn num(s: &str) -> Result<f64> {
    s.trim().parse().with_context(|| format!("not a number: {s:?}"))
}

/// Python's sum() of floats (3.12 on: Neumaier's compensated sum), so a group total rounds as the script's did.
fn pysum(xs: impl Iterator<Item = f64>) -> f64 {
    let (mut s, mut c) = (0.0f64, 0.0f64);
    for x in xs {
        let t = s + x;
        c += if s.abs() >= x.abs() { (s - t) + x } else { (x - t) + s };
        s = t;
    }
    if c != 0.0 && c.is_finite() { s + c } else { s }
}

/// -> (transcripts annotated, tie groups)
pub fn annotate(gtf: &str, eq: &str, out: &str, groups: &str) -> Result<(usize, usize)> {
    let et = read(eq)?;
    let (h, rows) = table(&et, eq)?;
    let [locus, chrom, placed, max, em, group, group_loci] = columns(&h, &rows, ["locus", "chrom", "placed", "max", "em", "group", "group_loci"], eq)?;
    let loc: IndexMap<&str, &Vec<&str>> = rows.iter().map(|r| (r[locus], r)).collect();
    let (mut text, mut n) = (String::new(), 0);
    for l in read(gtf)?.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        let e = if f.len() > 8 && f[2] == "transcript" { loc.get(quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: a transcript line without gene_id"))?) } else { None };
        let Some(e) = e else {
            text += l;
            continue;
        };
        let mx = num(e[max])?;
        let adj = match reads_attr(f[8]) {
            Some(r) if mx > 0.0 => format!("{:.1}", num(r)? * num(e[em])? / mx),
            _ => ".".to_string(),
        };
        text += &tagged(l, &format!("reads_placed \"{}\"; reads_em \"{}\"; reads_max \"{}\"; tie_group \"{}\"; tie_group_loci \"{}\"; reads_tieadj \"{adj}\"", e[placed], e[em], e[max], e[group], e[group_loci]));
        n += 1;
    }
    put(out, &text)?;
    let mut gr: IndexMap<&str, Vec<&Vec<&str>>> = IndexMap::new();
    for e in loc.values().copied().filter(|e| e[group] != ".") {
        gr.entry(e[group]).or_default().push(e);
    }
    let mut order: Vec<(&str, Vec<&Vec<&str>>)> = gr.into_iter().collect();
    order.sort_by(|a, b| b.1.len().cmp(&a.1.len()).then(a.0.cmp(b.0)));
    let mut t = "tie_group\tloci\tchroms\tplaced\ttied\tmin_expressed\tmax_expressed\tmembers(locus:placed:em)\n".to_string();
    for (k, es) in &mut order {
        let p = es.iter().map(|e| num(e[placed])).collect::<Result<Vec<f64>>>()?;
        let (ps, ems) = (pysum(p.iter().copied()), pysum(es.iter().map(|e| num(e[em])).collect::<Result<Vec<f64>>>()?.into_iter()));
        let lo = p.iter().filter(|x| **x >= 2.0).count().max(1);
        let chroms = es.iter().map(|e| e[chrom]).collect::<HashSet<_>>().len();
        let k_loci = es.len();
        es.sort_by_key(|e| e[locus]);
        let members: Vec<String> = es.iter().map(|e| format!("{}:{}:{}", e[locus], e[placed], e[em])).collect();
        t += &format!("{k}\t{k_loci}\t{chroms}\t{ps:.0}\t{:.0}\t{lo}\t{k_loci}\t{}\n", ems - ps, members.join(","));
    }
    put(groups, &t)?;
    Ok((n, order.len()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tx(c: &str, s: &str, g: &str, t: &str, exons: &[(i64, i64)], extra: &str) -> String {
        let a = format!("gene_id \"{g}\"; transcript_id \"{t}\";{extra}");
        let mut o = format!("{c}\tx\ttranscript\t{}\t{}\t.\t{s}\t.\t{a}\n", exons[0].0, exons[exons.len() - 1].1);
        exons.iter().for_each(|(x, y)| o += &format!("{c}\tx\texon\t{x}\t{y}\t.\t{s}\t.\t{a}\n"));
        o
    }
    fn dir(name: &str) -> impl Fn(&str) -> String {
        let d = std::env::temp_dir().join(format!("multicopy_rescue_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        move |n| d.join(n).display().to_string()
    }
    fn text(p: &str) -> String {
        std::fs::read_to_string(p).unwrap()
    }

    /// the script's selftest of `select`: the candidates are what `candidates` wrote there (ids prefixed MC_)
    #[test]
    fn select_keeps_the_candidates_of_families() {
        let p = dir("select");
        std::fs::write(p("b.gtf"), tx("c1", "+", "G1", "G1.1", &[(100, 200), (300, 400)], "")).unwrap();
        let c = tx("c1", "-", "MC_G2", "MC_G2.1", &[(150, 200), (300, 450)], "") + &tx("c1", "+", "MC_G3", "MC_G3.1", &[(1000, 1100), (1200, 1300)], "") + &tx("c2", "+", "MC_G5", "MC_G5.1", &[(10, 20), (30, 40)], "");
        std::fs::write(p("c.gtf"), &c).unwrap();
        std::fs::write(p("cm.gtf"), c + &tx("c1", "+", "MC_G4", "MC_G4.1", &[(5000, 5100)], "")).unwrap();
        std::fs::write(p("km.tsv"), "family_id\tcopy_idx\tgene_id\nF0\t0\tG1\nF0\t1\tMC_G4\n").unwrap();
        assert_eq!(select(&p("b.gtf"), &p("cm.gtf"), &p("km.tsv"), &p("om.gtf"), &p("om.tsv")).unwrap(), (1, 1));
        assert!(text(&p("om.gtf")).contains("transcript_id \"MC_G4.1\"; multicopy_rescue \"mono\";\n"));
        // G3 (with a base copy), G2 (a family of two candidates); G5 is alone in its family
        std::fs::write(p("k.tsv"), "family_id\tcopy_idx\tgene_id\nF0\t0\tG1\nF0\t1\tMC_G3\nF1\t0\tMC_G5\nF2\t0\tMC_G2\nF2\t1\tMC_G9\n").unwrap();
        assert_eq!(select(&p("b.gtf"), &p("c.gtf"), &p("k.tsv"), &p("o.gtf"), &p("o.tsv")).unwrap(), (2, 2));
        let o = text(&p("o.gtf"));
        assert!(o.matches("multicopy_rescue \"1\"").count() == 2 && !o.contains("MC_G5") && o.starts_with(&text(&p("b.gtf"))) && o.lines().count() == 3 + 6, "{o}");
        assert_eq!(text(&p("o.tsv")), "gene_id\tfamily_id\tfamily_copies\tbase_copies\nMC_G2\tF2\t2\t0\nMC_G3\tF0\t2\t1\n");
    }

    /// the script's selftest of `annotate`
    #[test]
    fn annotate_shares_the_reads_out() {
        let p = dir("annotate");
        std::fs::write(p("e.tsv"), "locus\tchrom\tplaced\tmax\tem\tgroup\tgroup_loci\nG1\tc1\t0\t30\t10.0\tG7\t3\nMC_G3\tc1\t4\t34\t14.0\tG7\t3\nMC_G2\tc1\t5\t5\t5.0\t.\t0\n").unwrap();
        let b = tx("c1", "+", "G1", "G1.1", &[(100, 200), (300, 400)], " reads \"30\";") + &tx("c1", "+", "MC_G3", "MC_G3.1", &[(1000, 1100), (1200, 1300)], " reads \"17\";")
            + &tx("c1", "-", "MC_G2", "MC_G2.1", &[(150, 200), (300, 450)], " reads \"5\";") + &tx("c1", "+", "G8", "G8.1", &[(9000, 9100), (9200, 9300)], " reads \"2\";");
        std::fs::write(p("b2.gtf"), &b).unwrap();
        assert_eq!(annotate(&p("b2.gtf"), &p("e.tsv"), &p("a.gtf"), &p("g.tsv")).unwrap(), (3, 1));
        let a = text(&p("a.gtf"));
        assert!(a.contains("reads_tieadj \"10.0\"") && a.contains("reads_tieadj \"7.0\"") && a.contains("reads_tieadj \"5.0\"") && a.matches("tie_group \"G7\"").count() == 2 && a.matches("tie_group").count() == 6, "{a}");
        assert!(a.contains("gene_id \"G1\"; transcript_id \"G1.1\"; reads \"30\"; reads_placed \"0\"; reads_em \"10.0\"; reads_max \"30\"; tie_group \"G7\"; tie_group_loci \"3\"; reads_tieadj \"10.0\";\n"), "{a}");
        assert_eq!(a.lines().count(), b.lines().count());
        assert_eq!(text(&p("g.tsv")).lines().nth(1), Some("G7\t2\t1\t4\t20\t1\t2\tG1:0:10.0,MC_G3:4:14.0"));
    }

    /// the pieces the bytes rest on: the reads attribute as the script's pattern finds it, Python's sum and rounding
    #[test]
    fn numbers_are_pythons() {
        assert_eq!(reads_attr("gene_id \"g\"; matched_reads \"9\"; reads \"x\"; reads \"3.5\";"), Some("3.5"));
        assert_eq!(reads_attr("reads \"12\";"), Some("12"));
        assert_eq!(reads_attr("gene_id \"g\"; reads \"\";"), None);
        assert_eq!(pysum([0.1; 10].into_iter()), 1.0); // the plain sum gives 0.9999999999999999
        assert_eq!(pysum([1e100, 1.0, -1e100].into_iter()), 1.0);
        assert_eq!((format!("{:.0}", 0.5), format!("{:.0}", 1.5), format!("{:.0}", 2.5), format!("{:.1}", 0.25), format!("{:.1}", 0.35)), ("0".into(), "2".into(), "2".into(), "0.2".into(), "0.3".into()));
    }
}

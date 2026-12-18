//! Unspliced relatives joined to the family of the gene their reads are spliced like (register 1995; end of stage
//! `families` when PREFIX.gtf holds models with `relative_of`, i.e. with RUSTLE_UNSPLICED_RELATIVES=1). The port of
//! tools/relative_links.py, byte for byte.
//!   annot_utils relative-links PREFIX.gtf PREFIX.fam.copies.tsv OUT_PREFIX
//! OUT_PREFIX.fam.links.tsv   one row per unspliced relative: where it is, its spliced gene, and the family the stage gave each
//! OUT_PREFIX.fam.linked.tsv  linked_family, member, kind (family = a copy of the stage, spliced_gene = a locus only a link
//!                            names, unspliced_relative), families_stage_id: the stage's families JOINED through the links.
//! The family tables of the stage are not changed. A link is a read-given relation: >= 2 reads lie unspliced at the
//! relative and spliced, through an intron of the gene, at the gene.
use anyhow::{Context, Result};
use indexmap::{IndexMap, IndexSet};
use rustle::{int, quoted};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;

type Loci = HashMap<String, Vec<(i64, i64, String)>>;
type Link = (String, String, Option<String>, Option<String>); // relative, spliced gene, family of each

/// family of a gene: by its id, else the family locus that covers most (at least half) of its span
fn lookup(gene: &str, (c, a, b): (&str, i64, i64), by: &HashMap<String, String>, iv: &Loci) -> Option<String> {
    if let Some(f) = by.get(gene) {
        return Some(f.clone()).filter(|f| !f.is_empty());
    }
    let best = iv.get(c)?.iter().filter(|l| l.0 < b && a < l.1).map(|l| (b.min(l.1) - a.max(l.0), &l.2)).max()?;
    (2 * best.0 >= b - a).then(|| best.1.clone()).filter(|f| !f.is_empty())
}

/// members of the families and of the links -> the root of each. The root's NAME orders the output, so the unions are
/// the script's, statement by statement.
fn linked(fam: &IndexMap<String, Vec<String>>, links: &[Link]) -> BTreeMap<String, String> {
    fn find(names: &mut IndexSet<String>, par: &mut Vec<usize>, x: &str) -> usize {
        let (mut x, new) = names.insert_full(x.to_string());
        if new {
            par.push(x);
        }
        while par[x] != x {
            par[x] = par[par[x]];
            x = par[x];
        }
        x
    }
    let (mut names, mut par) = (IndexSet::new(), Vec::new());
    for (f, ms) in fam {
        for m in ms {
            let (r, m) = (find(&mut names, &mut par, &format!("F:{f}")), find(&mut names, &mut par, m));
            par[m] = r;
        }
    }
    for (copy, parent, fc, fp) in links {
        let side = |names: &mut IndexSet<String>, par: &mut Vec<usize>, f: &Option<String>, x: &str| find(names, par, &f.as_ref().map_or(x.to_string(), |f| format!("F:{f}")));
        let a = side(&mut names, &mut par, fc, copy);
        let b = side(&mut names, &mut par, fp, parent);
        let c = find(&mut names, &mut par, copy);
        par[c] = a;
        let p = find(&mut names, &mut par, parent);
        par[p] = b;
        par[a] = b;
    }
    let members: Vec<String> = names.iter().filter(|m| !m.starts_with("F:")).cloned().collect();
    let roots: Vec<usize> = members.iter().map(|m| find(&mut names, &mut par, m)).collect();
    members.into_iter().zip(roots).map(|(m, r)| (m, names[r].clone())).collect()
}

/// the value of attribute KEY: matched at the start of a name, so `reads` is not found inside `signature_reads` / `relative_reads`
fn attr<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let pat = format!("{key} \"");
    let mut from = 0;
    while let Some(p) = line[from..].find(&pat) {
        let i = from + p;
        if i == 0 || line[..i].ends_with([' ', ';', '\t']) {
            return quoted(&line[i..], &pat);
        }
        from = i + 1;
    }
    None
}

fn create(path: &str) -> Result<std::io::BufWriter<std::fs::File>> {
    Ok(std::io::BufWriter::new(std::fs::File::create(path).with_context(|| format!("write {path}"))?))
}

pub fn relative_links(gtf: &str, copies: &str, out: &str) -> Result<()> {
    // oneread.py `models`: transcript -> (contig, sorted 0-based exons, its first line), in file order
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut models: IndexMap<&str, (&str, Vec<(i64, i64)>, &str)> = IndexMap::new();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || (f[2] != "transcript" && f[2] != "exon") {
            continue;
        }
        let m = models.entry(quoted(f[8], "transcript_id \"").with_context(|| format!("no transcript_id: {l}"))?).or_insert((f[0], Vec::new(), l));
        if f[2] == "exon" {
            m.1.push((int(f[3])? - 1, int(f[4])?));
        }
    }
    let mut span: HashMap<&str, (&str, i64, i64)> = HashMap::new();
    for (t, (c, ex, line)) in models.iter_mut() {
        ex.sort_unstable();
        let (g, first, last) = (quoted(line, "gene_id \"").with_context(|| format!("no gene_id: {line}"))?, ex.first().with_context(|| format!("{t} has no exon"))?.0, ex[ex.len() - 1].1);
        let s = span.get(g).map_or((*c, first, last), |x| (*c, first.min(x.1), last.max(x.2)));
        span.insert(g, s);
    }
    // shortcut: fields are split at tabs (csv.DictReader also reads quoted fields); the copy table has no quotes
    let (mut by, mut iv, mut fam): (HashMap<String, String>, Loci, IndexMap<String, Vec<String>>) = Default::default();
    if std::path::Path::new(copies).exists() {
        let table = std::fs::read_to_string(copies).with_context(|| format!("read {copies}"))?;
        let mut rows = table.lines().filter(|l| !l.is_empty()).map(|l| l.split('\t').collect::<Vec<_>>());
        let head = rows.next().unwrap_or_default();
        let col = |name: &str| head.iter().position(|h| *h == name).with_context(|| format!("{copies}: no column {name}"));
        let (g, t, f, c, s, e) = (col("gene_id")?, col("tid")?, col("family_id")?, col("chrom")?, col("locus_start")?, col("locus_end")?);
        for r in rows {
            anyhow::ensure!(r.len() > g.max(t).max(f).max(c).max(s).max(e), "{copies}: a short row");
            by.insert(r[g].to_string(), r[f].to_string());
            by.insert(r[t].to_string(), r[f].to_string());
            iv.entry(r[c].to_string()).or_default().push((int(r[s])?, int(r[e])?, r[f].to_string()));
            fam.entry(r[f].to_string()).or_default().push(r[g].to_string());
        }
    }
    let mut links: Vec<Link> = Vec::new();
    let (tmp_links, tmp_linked) = (format!("{out}.fam.links.tsv.tmp"), format!("{out}.fam.linked.tsv.tmp"));
    let mut o = create(&tmp_links)?;
    writeln!(o, "relative\tchrom\tstart\tend\treads\tsignature_reads\tspliced_gene\trelative_reads\tgene_chrom\tgene_start\tgene_end\trelative_family\tgene_family")?;
    for (t, (c, ex, line)) in &models {
        let Some((p, (pc, pa, pb))) = quoted(line, "relative_of \"").and_then(|p| span.get(p).map(|s| (p, *s))) else { continue };
        let a = |k: &str| attr(line, k).with_context(|| format!("{t}: no {k}"));
        let (fc, fp) = (lookup(t, (*c, ex[0].0, ex[0].1), &by, &iv), lookup(p, (pc, pa, pb), &by, &iv));
        let dot = |f: &Option<String>| f.clone().unwrap_or_else(|| ".".into());
        writeln!(o, "{t}\t{c}\t{}\t{}\t{}\t{}\t{p}\t{}\t{pc}\t{}\t{pb}\t{}\t{}", ex[0].0 + 1, ex[0].1, a("reads")?, a("signature_reads")?, a("relative_reads")?, pa + 1, dot(&fc), dot(&fp))?;
        links.push((t.to_string(), p.to_string(), fc, fp));
    }
    o.flush()?;
    let root = linked(&fam, &links);
    let mut groups: BTreeMap<&str, Vec<&str>> = BTreeMap::new(); // root -> members, both in name order
    root.iter().for_each(|(m, r)| groups.entry(r).or_default().push(m));
    let copy_ids: HashSet<&str> = links.iter().map(|l| l.0.as_str()).collect();
    let fam_of: HashMap<&str, &str> = fam.iter().flat_map(|(f, ms)| ms.iter().map(move |g| (g.as_str(), f.as_str()))).collect();
    let mut order: Vec<(&str, &Vec<&str>)> = groups.iter().map(|(r, ms)| (*r, ms)).collect();
    order.sort_by_key(|(_, ms)| std::cmp::Reverse(ms.len())); // stable: equal sizes stay in root order
    let mut o = create(&tmp_linked)?;
    writeln!(o, "linked_family\tmember\tkind\tfamilies_stage_id")?;
    for (i, (_, ms)) in order.iter().enumerate() {
        for m in ms.iter() {
            let kind = if copy_ids.contains(m) { "unspliced_relative" } else if fam_of.contains_key(m) { "family" } else { "spliced_gene" };
            writeln!(o, "L{i}\t{m}\t{kind}\t{}", fam_of.get(m).unwrap_or(&"."))?;
        }
    }
    o.flush()?;
    std::fs::rename(&tmp_links, format!("{out}.fam.links.tsv"))?;
    std::fs::rename(&tmp_linked, format!("{out}.fam.linked.tsv"))?;
    let big = |r: &str| groups[r].len() >= 2;
    let in_big = links.iter().filter(|l| root.get(&l.0).is_some_and(|r| big(r))).count();
    let stage_roots: HashSet<&str> = fam.values().map(|ms| root.get(&ms[0]).map(String::as_str).with_context(|| format!("member {} has no group", ms[0]))).collect::<Result<_>>()?;
    println!(
        "{} links; unspliced relatives in a linked family of >= 2 members {in_big}; linked families {} (families stage: {}); families of the stage joined together by links {}",
        links.len(),
        groups.values().filter(|ms| ms.len() >= 2).count(),
        fam.len(),
        fam.len() - stage_roots.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// relative_links.py --selftest
    #[test]
    fn links_join_families_and_a_gene_is_found_by_id_or_span() {
        let s = |x: &str| x.to_string();
        let fam: IndexMap<String, Vec<String>> = [(s("A"), vec![s("g1"), s("g2")]), (s("B"), vec![s("g3"), s("g4")])].into_iter().collect();
        let links = [(s("pc1"), s("g1"), None, Some(s("A"))), (s("pc2"), s("x"), None, None), (s("pc3"), s("g3"), Some(s("A")), Some(s("B")))];
        let r = linked(&fam, &links);
        assert!(r["pc1"] == r["g1"] && r["g1"] == r["g2"] && r["pc2"] == r["x"] && r["x"] != r["g1"] && r["g3"] == r["g1"] && r["g1"] == r["pc3"], "{r:?}");
        assert_eq!((r["g4"].as_str(), r["x"].as_str(), r.len()), ("F:B", "x", 8)); // the family names are no members
        let by: HashMap<String, String> = [(s("g1"), s("A")), (s("t1"), s("A"))].into();
        let iv: Loci = [(s("c"), vec![(100, 900, s("A"))])].into();
        assert_eq!(lookup("g1", ("c", 0, 1), &by, &iv), Some(s("A")));
        assert_eq!(lookup("zz", ("c", 200, 800), &by, &iv), Some(s("A")));
        assert_eq!(lookup("zz", ("c", 850, 5000), &by, &iv), None);
        assert_eq!(lookup("zz", ("d", 200, 800), &by, &iv), None);
    }

    /// the two tables of a small run, as the script writes them
    #[test]
    fn tables_follow_the_script() {
        let dir = tempfile::tempdir().unwrap();
        let p = |n: &str| dir.path().join(n).to_str().unwrap().to_string();
        let tx = |c: &str, a: i64, b: i64, attr: &str| format!("{c}\tR\ttranscript\t{a}\t{b}\t.\t+\t.\t{attr}\n{c}\tR\texon\t{a}\t{b}\t.\t+\t.\t{attr}\n");
        let gtf = tx("c", 101, 900, "gene_id \"g1\"; transcript_id \"t1\";")
            + &tx("c", 5001, 5400, "gene_id \"UR_1\"; transcript_id \"UR_1.1\"; unspliced_relative \"1\"; relative_of \"g1\"; signature_reads \"3\"; reads \"7\"; relative_reads \"4\";")
            + &tx("d", 11, 400, "gene_id \"UR_2\"; transcript_id \"UR_2.1\"; relative_of \"nowhere\"; reads \"2\"; signature_reads \"2\"; relative_reads \"2\";");
        std::fs::write(p("r.gtf"), gtf).unwrap();
        std::fs::write(p("r.fam.copies.tsv"), "family_id\ttid\tchrom\tgene_id\tlocus_start\tlocus_end\nMCL0\tt1\tc\tg1\t100\t900\nMCL0\tt9\tc\tg9\t9000\t9900\nMCL1\tt8\tc\tg8\t20000\t20900\n").unwrap();
        relative_links(&p("r.gtf"), &p("r.fam.copies.tsv"), &p("r")).unwrap();
        // `reads` is read as its own attribute, not inside signature_reads (the deleted script's regular expression gave 3)
        assert_eq!(
            std::fs::read_to_string(p("r.fam.links.tsv")).unwrap(),
            "relative\tchrom\tstart\tend\treads\tsignature_reads\tspliced_gene\trelative_reads\tgene_chrom\tgene_start\tgene_end\trelative_family\tgene_family\nUR_1.1\tc\t5001\t5400\t7\t3\tg1\t4\tc\t101\t900\t.\tMCL0\n"
        );
        assert_eq!(
            std::fs::read_to_string(p("r.fam.linked.tsv")).unwrap(),
            "linked_family\tmember\tkind\tfamilies_stage_id\nL0\tUR_1.1\tunspliced_relative\t.\nL0\tg1\tfamily\tMCL0\nL0\tg9\tfamily\tMCL0\nL1\tg8\tfamily\tMCL1\n"
        );
    }
}

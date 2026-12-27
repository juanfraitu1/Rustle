//! Family-wise assembly inside the called families (row 2642; opt-in RUSTLE_FAMILY_MEMBERS=dna, stage `families`).
//!   rustle family-wise CAND.gtf BASE NEW OUT ADDED.gtf      (BASE, NEW, OUT: prefixes of a copy table .tsv/.fa/.regions)
//! CAND.gtf = left-out transcripts with a DNA-similar locus (`rustle family-members --dna`); BASE = the families of the run;
//! NEW = the families of the same loci with the candidates among them.
//!   added     a candidate that shares a family of NEW with a locus of the assembly elsewhere (no overlap on either strand)
//!   families  those of BASE keep every member. An added transcript joins the one most of its partners are in, or forms a new family
//!             (MCLW0, ...) with partners that have none; at the place of a member it changes no table
use super::{copy_fasta, write_copy_table, CopySource};
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use rustle::{gtf_attr, int, shared_bases};
use std::collections::{HashMap, HashSet};

#[derive(Clone)]
struct Row {
    f: Vec<String>,
    exons: Vec<(i64, i64)>,
}

/// The columns used, by their place in the header.
struct Cols {
    tid: usize,
    gene: usize,
    chrom: usize,
    strand: usize,
}

fn table(path: &str) -> Result<(String, Cols, Vec<Row>)> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    let mut lines = text.lines();
    let head = lines.next().with_context(|| format!("{path} is empty"))?;
    let names: Vec<&str> = head.split('\t').collect();
    ensure!(names.starts_with(&["family_id", "copy_idx"]), "{path}: not a copy table");
    let col = |k: &str| names.iter().position(|c| *c == k).with_context(|| format!("{path}: no column {k}"));
    let (c, ex) = (Cols { tid: col("tid")?, gene: col("gene_id")?, chrom: col("chrom")?, strand: col("strand")? }, col("exons")?);
    let row = |l: &str| -> Result<Row> {
        let f: Vec<String> = l.split('\t').map(Into::into).collect();
        ensure!(f.len() == names.len(), "{path}: a row of {} columns, not {}", f.len(), names.len());
        let exon = |x: &str| x.split_once('-').context("an exon without -").and_then(|(a, b)| Ok((int(a)?, int(b)?)));
        let exons = f[ex].split(',').map(exon).collect::<Result<Vec<_>>>().with_context(|| format!("{path}: {l}"))?;
        Ok(Row { f, exons })
    };
    Ok((head.to_string(), c, lines.map(row).collect::<Result<_>>()?))
}

/// `GENE.p3`, a piece of a locus -> GENE
fn whole(gene: &str) -> &str {
    gene.rsplit_once(".p").filter(|x| !x.1.is_empty() && x.1.bytes().all(|c| c.is_ascii_digit())).map_or(gene, |x| x.0)
}

pub fn family_wise(cand: &str, base: &str, new: &str, out: &str, added_gtf: &str) -> Result<()> {
    let gtf = std::fs::read_to_string(cand).with_context(|| format!("read {cand}"))?;
    let id = |l: &str| l.split('\t').nth(8).and_then(|a| gtf_attr(a, "transcript_id").map(str::to_string));
    let ids: HashSet<String> = gtf.lines().filter_map(id).collect();
    let (head, c, old) = table(&format!("{base}.tsv"))?;
    let (head2, _, found) = table(&format!("{new}.tsv"))?;
    ensure!(head == head2, "{base}.tsv and {new}.tsv have different columns");
    let name = |r: &Row| [r.f[c.tid].as_str(), whole(&r.f[c.gene])].into_iter().find(|x| ids.contains(*x)).map(str::to_string);
    let meet = |a: &Row, b: &Row| a.f[c.chrom] == b.f[c.chrom] && a.exons[0].0 < b.exons[b.exons.len() - 1].1 && b.exons[0].0 < a.exons[a.exons.len() - 1].1;
    let bases = |r: &Row| r.exons.iter().map(|e| e.1 - e.0).sum::<i64>();
    let same = |a: &Row, b: &Row| meet(a, b) && a.f[c.strand] == b.f[c.strand] && 2 * shared_bases(&a.exons, &b.exons) >= bases(a).min(bases(b));
    let mut family: HashMap<&str, &str> = HashMap::new(); // transcript or gene -> its family of BASE
    for k in [c.tid, c.gene] {
        family.extend(old.iter().map(|r| (r.f[k].as_str(), r.f[0].as_str())));
    }
    let family_of = |r: &Row| family.get(r.f[c.tid].as_str()).or_else(|| family.get(r.f[c.gene].as_str())).copied();
    let mut clusters: IndexMap<&str, Vec<&Row>> = IndexMap::new();
    for r in &found {
        clusters.entry(&r.f[0]).or_default().push(r);
    }
    let mut join: IndexMap<String, Vec<&Row>> = old.iter().map(|r| (r.f[0].clone(), Vec::new())).collect();
    let (mut added, mut n_new, mut n_join): (HashMap<String, String>, usize, usize) = Default::default();
    for m in clusters.values() {
        let known: Vec<&Row> = m.iter().copied().filter(|r| name(r).is_none()).collect();
        let ok = m.iter().copied().filter(|r| name(r).is_some() && known.iter().any(|k| !meet(r, k)));
        let (mut fresh, mut n): (Vec<&Row>, HashMap<&str, usize>) = Default::default();
        for r in ok {
            match old.iter().find(|b| same(r, b)) {
                Some(b) => drop(added.insert(name(r).unwrap(), b.f[0].clone())),
                None => fresh.push(r),
            }
        }
        if fresh.is_empty() {
            continue;
        }
        known.iter().filter(|k| fresh.iter().any(|r| !meet(r, k))).filter_map(|k| family_of(k)).for_each(|f| *n.entry(f).or_default() += 1);
        let to = match n.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))) {
            Some((f, _)) => {
                n_join += fresh.len();
                f.to_string()
            }
            None => {
                n_new += 1;
                format!("MCLW{}", n_new - 1)
            }
        };
        fresh.iter().for_each(|r| drop(added.insert(name(r).unwrap(), to.clone())));
        if n.is_empty() {
            fresh.extend(known.iter().filter(|k| family_of(k).is_none()));
        }
        join.entry(to).or_default().extend(fresh);
    }
    let mut members: HashMap<&str, Vec<&Row>> = HashMap::new();
    for r in &old {
        members.entry(&r.f[0]).or_default().push(r);
    }
    let mut rows: Vec<(Vec<String>, CopySource)> = Vec::new();
    for (f, extra) in &join {
        let kept = members.remove(f.as_str()).unwrap_or_default();
        let n = kept.len();
        rows.extend(kept.into_iter().map(|r| (r.f.clone(), ('A', r.f[0].clone(), r.f[1].clone()))));
        for (k, r) in extra.iter().enumerate() {
            let mut x = r.f.clone();
            (x[0], x[1]) = (f.clone(), (n + k).to_string());
            rows.push((x, ('C', r.f[0].clone(), r.f[1].clone())));
        }
    }
    write_copy_table(out, &head, &rows, &[copy_fasta(&format!("{base}.fa"))?, copy_fasta(&format!("{new}.fa"))?])?;
    let mut text = String::new();
    for l in gtf.lines() {
        if let Some(f) = id(l).and_then(|t| added.get(&t)) {
            text += l;
            if l.split('\t').nth(2) == Some("transcript") {
                text += &format!(" family_id \"{f}\";");
            }
            text.push('\n');
        }
    }
    rustle::put_file(added_gtf, &text)?;
    println!("family-wise assembly: {} of {} DNA-similar candidates share a family with another locus and were added; {n_join} new members in called families, {n_new} new families", added.len(), ids.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn additions_join_the_called_families_and_leave_them_whole() {
        let d = std::env::temp_dir().join(format!("family_wise_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        // (family, idx, transcript, contig, start)
        let write = |n: &str, rows: &[(&str, usize, &str, &str, i64)]| {
            let mut t = "family_id\tcopy_idx\ttid\tgene_id\tchrom\tstart\tend\tn_exon\tstrand\texons\n".to_string();
            let mut q = String::new();
            for (f, i, x, c, s) in rows {
                t += &format!("{f}\t{i}\t{x}\t{x}\t{c}\t{s}\t{}\t1\t+\t{s}-{}\n", s + 100, s + 100);
                q += &format!(">{f}|{i}|x\nSEQ{x}\n");
            }
            std::fs::write(p(&format!("{n}.tsv")), t).unwrap();
            std::fs::write(p(&format!("{n}.fa")), q).unwrap();
        };
        write("base", &[("MCL0", 0, "a", "c1", 0), ("MCL0", 1, "b", "c1", 1000), ("MCL1", 0, "d", "c2", 0), ("MCL1", 1, "e", "c2", 1000)]);
        // the new grouping splits MCL0; x1 sits with a, x2 with g (no family yet), x3 with nothing but x4, x5 on top of its only partner b,
        // x6 at the place of member e
        write("new", &[("N0", 0, "a", "c1", 0), ("N0", 1, "x1", "c3", 0), ("N1", 0, "g", "c4", 0), ("N1", 1, "x2", "c3", 1000), ("N2", 0, "x3", "c3", 2000), ("N2", 1, "x4", "c3", 3000),
            ("N3", 0, "b", "c1", 1000), ("N3", 1, "x5", "c1", 1050), ("N4", 0, "d", "c2", 0), ("N4", 1, "x6", "c2", 1010)]);
        let line = |x: &str, kind: &str| format!("c\tr\t{kind}\t1\t2\t.\t+\t.\tgene_id \"{x}\"; transcript_id \"{x}\";\n");
        std::fs::write(p("cand.gtf"), (1..7).map(|k| line(&format!("x{k}"), "transcript") + &line(&format!("x{k}"), "exon")).collect::<String>()).unwrap();
        family_wise(&p("cand.gtf"), &p("base"), &p("new"), &p("out"), &p("added.gtf")).unwrap();
        let read = |n: &str| std::fs::read_to_string(p(n)).unwrap();
        let ids: Vec<String> = read("out.tsv").lines().skip(1).map(|l| l.split('\t').take(3).collect::<Vec<_>>().join(" ")).collect();
        assert_eq!(ids, ["MCL0 0 a", "MCL0 1 b", "MCL0 2 x1", "MCL1 0 d", "MCL1 1 e", "MCLW0 0 x2", "MCLW0 1 g"]);
        assert_eq!(read("out.fa").lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>().join(" "), "SEQa SEQb SEQx1 SEQd SEQe SEQx2 SEQg");
        assert_eq!(super::super::copy_table_problems(&p("out")).unwrap(), Vec::<String>::new());
        let got: Vec<_> = read("added.gtf").lines().filter_map(|l| Some((gtf_attr(l, "transcript_id")?.to_string(), gtf_attr(l, "family_id")?.to_string()))).collect();
        assert_eq!(got, [("x1", "MCL0"), ("x2", "MCLW0"), ("x6", "MCL1")].map(|(a, b)| (a.to_string(), b.to_string())));
        assert_eq!(read("added.gtf").lines().count(), 6);
        assert_eq!((whole("G.p12"), whole("G.p"), whole("G.px1")), ("G", "G.p", "G.px1"));
        let _ = std::fs::remove_dir_all(&d);
    }
}

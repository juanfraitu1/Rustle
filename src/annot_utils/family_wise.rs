//! Family-wise assembly inside the called families (row 2642; opt-in RUSTLE_FAMILY_MEMBERS=dna, stage `families`).
//!   rustle family-wise CAND.gtf BASE NEW OUT ADDED.gtf [--primed FASTA PRIMED.gtf]   (BASE, NEW, OUT: prefixes of a copy table .tsv/.fa/.regions)
//! CAND.gtf = left-out transcripts with a DNA-similar locus (`rustle family-members --dna`); BASE = the families of the run;
//! NEW = the families of the same loci with the candidates among them.
//!   added     a candidate that shares a family of NEW with a locus of the assembly elsewhere (no overlap on either strand)
//!   families  those of BASE keep every member. An added transcript joins the one most of its partners are in, or forms a new family
//!             (MCLW0, ...) with partners that have none; at the place of a member it changes no table
//!   shares_family_locus "1"   (row 2666) two or more exons of an added transcript overlap those of another locus of its family on its strand. A locus that shares half of the
//!             bases of the shorter one is the transcript's own place, not another. A label: nothing is dropped
//!   primed    with --primed (row 2649; RUSTLE_ON=family-primed-drop): an added unspliced transcript whose 3' end looks internally primed goes to
//!             PRIMED.gtf instead of ADDED.gtf. The locus is a member either way: the tables are the same
use super::{copy_fasta, write_copy_table, CopySource};
use crate::copy_assign::primed_end;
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

/// The transcripts of `ids` in a GTF that have one exon and an internally primed 3' end.
fn primed_ones(gtf: &str, ids: &HashMap<String, String>, fasta: &str) -> Result<HashSet<String>> {
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta} and its .fai"))?;
    let mut exons: HashMap<&str, Vec<Vec<&str>>> = HashMap::new();
    for l in gtf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if let (Some(&"exon"), Some(t)) = (f.get(2), f.get(8).and_then(|a| gtf_attr(a, "transcript_id"))) {
            exons.entry(t).or_default().push(f);
        }
    }
    let mut out = HashSet::new();
    for (t, e) in exons.iter().filter(|(t, e)| e.len() == 1 && ids.contains_key(**t)) {
        let (f, minus) = (&e[0], e[0][6] == "-");
        if primed_end(&fa, f[0], minus, int(f[if minus { 3 } else { 4 }])?)? {
            out.insert(t.to_string());
        }
    }
    Ok(out)
}

/// How many exons of `a` have a base in common with an exon of `b`.
fn exons_shared(a: &[(i64, i64)], b: &[(i64, i64)]) -> usize {
    a.iter().filter(|x| b.iter().any(|y| x.0 < y.1 && y.0 < x.1)).count()
}

/// Exons (0-based half-open) of the transcripts of a GTF, with contig and strand.
fn exons_of(gtf: &str) -> Result<HashMap<&str, (&str, &str, Vec<(i64, i64)>)>> {
    let mut out: HashMap<&str, (&str, &str, Vec<(i64, i64)>)> = HashMap::new();
    for l in gtf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if let (Some(&"exon"), Some(t)) = (f.get(2), f.get(8).and_then(|a| gtf_attr(a, "transcript_id"))) {
            out.entry(t).or_insert((f[0], f[6], Vec::new())).2.push((int(f[3])? - 1, int(f[4])?));
        }
    }
    Ok(out)
}

pub fn family_wise(cand: &str, base: &str, new: &str, out: &str, added_gtf: &str, primed: Option<(&str, &str)>) -> Result<()> {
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
    let exons = exons_of(&gtf)?;
    let on_family = |(t, f): (&String, &String)| {
        let (contig, strand, e) = exons.get(t.as_str())?;
        let mut loci = old.iter().filter(|r| r.f[0] == *f).chain(join.get(f).into_iter().flatten().copied());
        let len = |x: &[(i64, i64)]| x.iter().map(|e| e.1 - e.0).sum::<i64>();
        let own = |r: &Row| 2 * shared_bases(e, &r.exons) >= len(e).min(len(&r.exons)); // `same`, for the transcript itself
        loci.any(|r| r.f[c.chrom] == *contig && r.f[c.strand] == *strand && !own(r) && exons_shared(e, &r.exons) > 1).then(|| t.clone())
    };
    let shares: HashSet<String> = added.iter().filter_map(on_family).collect();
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
    let apart = primed.map_or(Ok(HashSet::new()), |(fasta, _)| primed_ones(&gtf, &added, fasta))?;
    let mut texts = [String::new(), String::new()];
    for l in gtf.lines() {
        if let Some((t, f)) = id(l).and_then(|t| added.get_key_value(&t)) {
            let text = &mut texts[apart.contains(t) as usize];
            *text += l;
            if l.split('\t').nth(2) == Some("transcript") {
                *text += &format!(" family_id \"{f}\";{}", if shares.contains(t) { " shares_family_locus \"1\";" } else { "" });
            }
            text.push('\n');
        }
    }
    rustle::put_file(added_gtf, &texts[0])?;
    if let Some((_, path)) = primed {
        rustle::put_file(path, &texts[1])?;
        println!("internal priming: {} of the added transcripts left out of the assembly, their loci stay in the families", apart.len());
    }
    println!("{} of the added transcripts share two or more exons with another locus of their family (shares_family_locus)", shares.len());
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
        family_wise(&p("cand.gtf"), &p("base"), &p("new"), &p("out"), &p("added.gtf"), None).unwrap();
        let read = |n: &str| std::fs::read_to_string(p(n)).unwrap();
        let ids: Vec<String> = read("out.tsv").lines().skip(1).map(|l| l.split('\t').take(3).collect::<Vec<_>>().join(" ")).collect();
        assert_eq!(ids, ["MCL0 0 a", "MCL0 1 b", "MCL0 2 x1", "MCL1 0 d", "MCL1 1 e", "MCLW0 0 x2", "MCLW0 1 g"]);
        assert_eq!(read("out.fa").lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>().join(" "), "SEQa SEQb SEQx1 SEQd SEQe SEQx2 SEQg");
        assert_eq!(super::super::copy_table_problems(&p("out")).unwrap(), Vec::<String>::new());
        let got: Vec<_> = read("added.gtf").lines().filter_map(|l| Some((gtf_attr(l, "transcript_id")?.to_string(), gtf_attr(l, "family_id")?.to_string()))).collect();
        assert_eq!(got, [("x1", "MCL0"), ("x2", "MCLW0"), ("x6", "MCL1")].map(|(a, b)| (a.to_string(), b.to_string())));
        assert_eq!(read("added.gtf").lines().count(), 6);
        // m1 (three exons) runs over two exons of a, m2 over one, m3 over two on the other strand; m4 lies on a
        let row = |f: &str, i: usize, x: &str, st: char, e: &str| format!("{f}\t{i}\t{x}\t{x}\tc1\t0\t900\t3\t{st}\t{e}\n");
        let head = "family_id\tcopy_idx\ttid\tgene_id\tchrom\tstart\tend\tn_exon\tstrand\texons\n";
        let known = |f: &str| row(f, 0, "a", '+', "0-100,200-300,400-500") + &row(f, 1, "b", '+', "20000-20100,20200-20300");
        let models = [("m1", '+', [(250, 300), (450, 480), (8000, 9000)]), ("m2", '+', [(450, 480), (1000, 1100), (3000, 3100)]), ("m3", '-', [(250, 300), (450, 480), (8000, 9000)]), ("m4", '+', [(0, 100), (200, 300), (8000, 8100)])];
        let more: String = models.iter().enumerate().map(|(k, (x, st, e))| row("N0", k + 2, x, *st, &e.map(|(a, b)| format!("{a}-{b}")).join(","))).collect();
        std::fs::write(p("base.tsv"), head.to_string() + &known("MCL0")).unwrap();
        std::fs::write(p("new.tsv"), head.to_string() + &known("N0") + &more).unwrap();
        std::fs::write(p("base.fa"), ">MCL0|0|x\nA\n>MCL0|1|x\nC\n").unwrap();
        std::fs::write(p("new.fa"), (0..6).map(|k| format!(">N0|{k}|x\nG\n")).collect::<String>()).unwrap();
        let one = |x: &str, st: char, kind: &str, a: i32, b: i32| format!("c1\tr\t{kind}\t{}\t{b}\t.\t{st}\t.\tgene_id \"{x}\"; transcript_id \"{x}\";\n", a + 1);
        std::fs::write(p("cand.gtf"), models.iter().map(|(x, st, e)| one(x, *st, "transcript", e[0].0, e[2].1) + &e.map(|(a, b)| one(x, *st, "exon", a, b)).concat()).collect::<String>()).unwrap();
        family_wise(&p("cand.gtf"), &p("base"), &p("new"), &p("out3"), &p("added.gtf"), None).unwrap();
        let got: Vec<String> = read("added.gtf").lines().filter(|l| l.contains("shares_family_locus \"1\"")).filter_map(|l| gtf_attr(l, "transcript_id").map(Into::into)).collect();
        assert_eq!((got, read("added.gtf").matches("\ttranscript\t").count()), (vec!["m1".to_string()], 4));
        write("base", &[("MCL0", 0, "a", "c1", 0), ("MCL0", 1, "b", "c1", 1000), ("MCL1", 0, "d", "c2", 0), ("MCL1", 1, "e", "c2", 1000)]);
        write("new", &[("N0", 0, "a", "c1", 0), ("N0", 1, "x1", "c3", 0), ("N1", 0, "g", "c4", 0), ("N1", 1, "x2", "c3", 1000), ("N2", 0, "x3", "c3", 2000), ("N2", 1, "x4", "c3", 3000),
            ("N3", 0, "b", "c1", 1000), ("N3", 1, "x5", "c1", 1050), ("N4", 0, "d", "c2", 0), ("N4", 1, "x6", "c2", 1010)]);
        // x1 and x6 end at base 60 before an A run, x6 with a signal; x2 on the minus strand starts after a T run at base 41
        let ends = [("x1", "p", 11, 60, '+'), ("x2", "m", 41, 90, '-'), ("x6", "s", 11, 60, '+')];
        let line = |(x, c, a, b, s): (&str, &str, i32, i32, char), kind: &str| format!("{c}\tr\t{kind}\t{a}\t{b}\t.\t{s}\t.\tgene_id \"{x}\"; transcript_id \"{x}\";\n");
        std::fs::write(p("cand.gtf"), ends.iter().map(|&e| line(e, "transcript") + &line(e, "exon")).collect::<String>()).unwrap();
        let (c, a) = (|n: usize| "c".repeat(n), "a".repeat(20)); // soft-masked
        let seqs = [("p", c(60) + &a + &c(20)), ("m", c(20) + &"t".repeat(20) + &c(60)), ("s", c(34) + "AATAAA" + &c(20) + &a + &c(20))];
        std::fs::write(p("g.fa"), seqs.iter().map(|(n, s)| format!(">{n}\n{s}\n")).collect::<String>()).unwrap();
        std::fs::write(p("g.fa.fai"), "p\t100\t3\t100\t101\nm\t100\t107\t100\t101\ns\t100\t211\t100\t101\n").unwrap();
        family_wise(&p("cand.gtf"), &p("base"), &p("new"), &p("out2"), &p("added.gtf"), Some((&p("g.fa"), &p("primed.gtf")))).unwrap();
        let ids = |n: &str| read(n).lines().filter(|l| l.contains("\ttranscript\t")).map(|l| gtf_attr(l, "transcript_id").unwrap().to_string()).collect::<Vec<_>>();
        assert_eq!((ids("added.gtf"), ids("primed.gtf")), (vec!["x6".to_string()], vec!["x1".to_string(), "x2".to_string()]));
        assert_eq!(read("out.tsv"), read("out2.tsv")); // the tables do not know the difference
        assert_eq!((whole("G.p12"), whole("G.p"), whole("G.px1")), ("G", "G.p", "G.px1"));
        let _ = std::fs::remove_dir_all(&d);
    }
}

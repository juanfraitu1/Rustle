//! `annot_utils family-relations-gtf PREFIX [--gtf GTF] [--joins TABLE] [--members-only] [--out FILE]`: tools/family_relations_gtf.py
//! in Rust (register 2570), same bytes: one GTF that keeps the relations of a `families` run (stage `famgtf`). The script stays
//! the readable reference and documents the attributes; this file follows it function by function. Python dict order matters
//! (the attributes of a line, the loci a fold appends), hence the IndexMaps.
//! shortcut: table fields are split at tabs (csv.DictReader also reads quoted fields); the family tables have no quotes.
use anyhow::{Context, Result};
use indexmap::IndexMap;
use rustle::{create, quoted, read_text};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::Write;

#[derive(clap::Args)]
pub struct Args {
    prefix: String,
    #[arg(long)]
    gtf: Option<String>,
    /// unspliced_locus, joined_to, evidence (`rustle protein-members`)
    #[arg(long)]
    joins: Option<String>,
    /// write only the loci that are in a family
    #[arg(long)]
    members_only: bool,
    #[arg(long)]
    out: Option<String>,
}

type Attrs = IndexMap<&'static str, String>;
type Rel = IndexMap<String, Attrs>;

/// the rows of a tab-separated table by column name; a file that is not there has no rows
struct Table {
    path: String,
    head: Vec<String>,
    rows: Vec<Vec<String>>,
}

fn table(path: &str) -> Result<Table> {
    let text = if std::path::Path::new(path).exists() { read_text(path)? } else { String::new() };
    let mut rows = text.lines().filter(|l| !l.is_empty()).map(|l| l.split('\t').map(String::from).collect::<Vec<_>>());
    let head = rows.next().unwrap_or_default();
    Ok(Table { path: path.to_string(), head, rows: rows.collect() })
}

impl Table {
    fn opt<'a>(&self, r: &'a [String], name: &str) -> Option<&'a str> {
        self.head.iter().position(|h| h == name).and_then(|i| r.get(i)).map(String::as_str)
    }
    fn get<'a>(&self, r: &'a [String], name: &str) -> Result<&'a str> {
        self.opt(r, name).with_context(|| format!("{}: no column {name} (or a short row)", self.path))
    }
}

fn attrs<const N: usize>(kv: [(&'static str, &str); N]) -> Attrs {
    kv.into_iter().map(|(k, v)| (k, v.to_string())).collect()
}

fn sizes(rel: &Rel) -> HashMap<String, usize> {
    let mut n = HashMap::new();
    rel.values().for_each(|r| *n.entry(r["family_id"].clone()).or_default() += 1);
    n
}

/// (locus -> attributes in order, members that are no gene of `genes`). GENE.pK pieces fold onto GENE (when `genes` is
/// given) BEFORE the joins and the family sizes.
fn relations(prefix: &str, joins: Option<&str>, genes: Option<&HashSet<&str>>) -> Result<(Rel, Vec<String>)> {
    let t = table(&format!("{prefix}.fam.mingled.tsv"))?;
    let mut fam: IndexMap<String, (String, String)> = IndexMap::new();
    for r in &t.rows {
        fam.insert(t.get(r, "member")?.to_string(), (t.get(r, "family")?.to_string(), t.get(r, "kind")?.to_string()));
    }
    let t = table(&format!("{prefix}.fam.copy_label.tsv"))?;
    let label: HashMap<&str, &str> = t.rows.iter().map(|r| (t.opt(r, "gene_id").or(t.opt(r, "copy")).unwrap_or(""), t.opt(r, "copy_label").unwrap_or(""))).collect();
    let mut out: Rel = IndexMap::new();
    for (g, (f, k)) in &fam {
        let mut a = attrs([("family_id", f.as_str()), ("family_size", ""), ("member_kind", k.as_str())]);
        if let Some(l) = label.get(g.as_str()).filter(|l| !l.is_empty()) {
            a.insert("copy_label", l.to_string());
        }
        out.insert(g.clone(), a);
    }
    let mut kids: IndexMap<String, Vec<String>> = IndexMap::new();
    let t = table(&format!("{prefix}.fam.unspliced.tsv"))?;
    for r in &t.rows {
        let (u, s) = (t.get(r, "unspliced_locus")?, t.get(r, "spliced_locus")?);
        if let Some(a) = out.get_mut(u) {
            a.insert("parent_locus", s.to_string());
            a.insert("parent_junctions", t.get(r, "junctions")?.to_string());
            a.insert("parent_identity", t.get(r, "identity")?.to_string());
            kids.entry(s.to_string()).or_default().push(u.to_string());
        }
    }
    let mut lost = genes.map_or(Vec::new(), |g| fold(&mut out, g));
    let n = sizes(&out);
    out.retain(|_, r| n[&r["family_id"]] >= 2);
    if let Some(j) = joins {
        let t = table(j)?;
        for r in &t.rows {
            let (u, s) = (t.get(r, "unspliced_locus")?, t.get(r, "joined_to")?);
            if out.contains_key(u) {
                continue;
            }
            if !out.contains_key(s) {
                out.insert(s.to_string(), attrs([("family_id", format!("PM_{s}").as_str()), ("family_size", "1"), ("member_kind", "spliced_locus")]));
            }
            let f = out[s]["family_id"].clone();
            out.insert(u.to_string(), attrs([("family_id", f.as_str()), ("family_size", "0"), ("member_kind", "protein_member"), ("parent_locus", s), ("parent_evidence", t.get(r, "evidence")?)]));
            kids.entry(s.to_string()).or_default().push(u.to_string());
        }
    }
    let n = sizes(&out);
    for r in out.values_mut() {
        let size = n[&r["family_id"]].to_string();
        r.insert("family_size", size);
    }
    for (s, v) in &kids {
        if out.contains_key(s) {
            let mut x: Vec<&str> = v.iter().filter(|x| out.contains_key(*x)).map(String::as_str).collect();
            x.sort_unstable();
            let x = x.join(",");
            out[s].insert("retrocopies", x);
        }
    }
    lost.retain(|g| out.contains_key(g));
    Ok((out, lost))
}

/// The families stage names a locus's extra representatives GENE.pK (annot_utils locus_base): they are not genes of the
/// GTF, so they fold onto GENE; a second family reached that way is kept as other_families. Returns the names left over.
fn fold(rel: &mut Rel, genes: &HashSet<&str>) -> Vec<String> {
    let base = super::locus_base;
    let to: HashMap<String, String> = rel.keys().filter(|g| !genes.contains(g.as_str()) && genes.contains(base(g))).map(|g| (g.clone(), base(g).to_string())).collect();
    let mut order: Vec<&String> = rel.keys().filter(|g| to.contains_key(*g)).collect();
    let piece = |g: &str| g.rsplit_once(".p").and_then(|x| x.1.parse::<u64>().ok()).unwrap_or(0);
    order.sort_by_key(|g| (&to[*g], piece(g))); // stable: equal keys stay in table order
    let order: Vec<String> = order.into_iter().cloned().collect();
    for g in order {
        let (r, b) = (rel.shift_remove(&g).expect("a key of the table"), &to[&g]);
        match rel.get_mut(b) {
            None => {
                rel.insert(b.clone(), r);
            }
            Some(x) => {
                let (f, other) = (&r["family_id"], x.get("other_families").cloned().unwrap_or_default());
                if f != &x["family_id"] && !other.split(',').any(|o| o == f) {
                    let v: Vec<&str> = [other.as_str(), f.as_str()].into_iter().filter(|s| !s.is_empty()).collect();
                    x.insert("other_families", v.join(","));
                }
            }
        }
    }
    for r in rel.values_mut() {
        if let Some(p) = r.get_mut("parent_locus") {
            if let Some(b) = to.get(p.as_str()) {
                *p = b.clone();
            }
        }
        if let Some(c) = r.get_mut("retrocopies") {
            let set: BTreeSet<&str> = c.split(',').map(|x| to.get(x).map_or(x, String::as_str)).collect();
            *c = set.into_iter().collect::<Vec<_>>().join(",");
        }
    }
    let mut left: Vec<String> = rel.keys().filter(|g| !genes.contains(g.as_str())).cloned().collect();
    left.sort_unstable();
    left
}

/// the lines of the GTF with the relation attributes on the transcript lines of family loci (`lines` keep their line ends)
fn annotate<'a>(lines: impl Iterator<Item = &'a str> + 'a, rel: &'a Rel, members_only: bool) -> impl Iterator<Item = String> + 'a {
    lines.filter_map(move |l| {
        let f: Vec<&str> = l.strip_suffix('\n').unwrap_or(l).split('\t').collect();
        if f.len() < 9 {
            return (!members_only || l.starts_with('#')).then(|| l.to_string());
        }
        let g = f[8].split_once("gene_id \"").map(|x| x.1.split('"').next().unwrap_or(""));
        let r = g.and_then(|g| rel.get(g));
        if members_only && r.is_none() {
            return None;
        }
        if let (Some(r), "transcript") = (r, f[2]) {
            let add: String = r.iter().filter(|(k, _)| !f[8].contains(&format!("{k} \""))).map(|(k, v)| format!(" {k} \"{v}\";")).collect();
            let (a9, mut g) = (format!("{}{add}", f[8].trim_end()), f.clone());
            g[8] = &a9;
            return Some(g.join("\t") + "\n");
        }
        Some(f.join("\t") + "\n")
    })
}

pub fn run(a: Args) -> Result<()> {
    let prefix = &a.prefix;
    let out = a.out.clone().unwrap_or_else(|| format!("{prefix}.relations.gtf"));
    let gtf = a.gtf.clone().unwrap_or_else(|| format!("{prefix}.gtf"));
    let text = read_text(&gtf)?;
    let genes: HashSet<&str> = text.lines().filter_map(|l| quoted(l, "gene_id \"")).collect();
    let (rel, lost) = relations(prefix, a.joins.as_deref(), Some(&genes))?;
    if rel.is_empty() {
        eprintln!("{prefix}.fam.mingled.tsv: no family of two or more loci (run stage families first)");
        std::process::exit(1);
    }
    if !lost.is_empty() {
        eprintln!("family_relations_gtf: WARNING {} family members are no gene_id of {gtf} (first: {}); was the table made from another assembly?", lost.len(), lost[0]);
    }
    let tmp = format!("{out}.tmp");
    let mut w = create(&tmp)?;
    let mut n = 0;
    for l in annotate(text.split_inclusive('\n'), &rel, a.members_only) {
        w.write_all(l.as_bytes())?;
        n += l.contains("\ttranscript\t") as usize;
    }
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, &out).with_context(|| format!("rename {tmp} to {out}"))?;
    let fams: HashSet<&str> = rel.values().map(|r| r["family_id"].as_str()).collect();
    println!("family_relations_gtf: {} loci in {} families, {n} transcripts written -> {out}", rel.len() - lost.len(), fams.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// family_relations_gtf.py --selftest
    #[test]
    fn selftest_of_the_script() {
        let mut r: Rel = IndexMap::new();
        r.insert("G.p1".into(), attrs([("family_id", "F1")]));
        r.insert("G.p2".into(), attrs([("family_id", "F2"), ("parent_locus", "H.p1")]));
        r.insert("H.p1".into(), attrs([("family_id", "F1"), ("retrocopies", "G.p2")]));
        r.insert("X.p1".into(), attrs([("family_id", "F3")]));
        r.insert("Q".into(), attrs([("family_id", "F3")]));
        assert_eq!(fold(&mut r, &HashSet::from(["G", "H", "X.p1"])), ["Q"]);
        assert!(r["G"] == attrs([("family_id", "F1"), ("other_families", "F2")]) && r["H"]["retrocopies"] == "G" && r.contains_key("X.p1"), "{r:?}");
        assert_eq!(r.keys().collect::<Vec<_>>(), ["X.p1", "Q", "G", "H"]); // a folded locus goes to the end, as in the dict

        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x").to_str().unwrap().to_string();
        let put = |s: &str, t: &str| std::fs::write(format!("{p}{s}"), t).unwrap();
        put(".fam.mingled.tsv", "family\tmember\tkind\tfamilies_stage_id\nF1\tA\tfamily_copy\tF1\nF1\tP\tunspliced_member\t.\nF2\tS\tfamily_copy\tF2\n");
        put(".fam.unspliced.tsv", "unspliced_locus\tchrom\tstart\tend\tspliced_locus\tjunctions\tidentity\tfamily\tstatus\tfrom_family\nP\tc\t1\t9\tA\t3\t0.950\tF1\tjoined\t.\n");
        let gtf = [
            "c\tx\ttranscript\t1\t9\t.\t+\t.\tgene_id \"A\"; transcript_id \"A.1\"; gene_biotype \"protein_coding\";\n",
            "c\tx\texon\t1\t9\t.\t+\t.\tgene_id \"A\"; transcript_id \"A.1\";\n",
            "c\tx\ttranscript\t20\t30\t.\t+\t.\tgene_id \"P\"; transcript_id \"P.1\";\n",
            "c\tx\ttranscript\t40\t50\t.\t+\t.\tgene_id \"S\"; transcript_id \"S.1\";\n",
        ];
        let (rel, _) = relations(&p, None, None).unwrap();
        let out: Vec<String> = annotate(gtf.into_iter(), &rel, false).collect();
        let small: Vec<String> = annotate(gtf.into_iter(), &rel, true).collect();
        assert!(out[0].contains("family_id \"F1\"; family_size \"2\"; member_kind \"family_copy\"; retrocopies \"P\";") && out[0].contains("gene_biotype \"protein_coding\";"), "{}", out[0]);
        assert!(out[1] == gtf[1] && out[2].contains("parent_locus \"A\"; parent_junctions \"3\"; parent_identity \"0.950\";"), "{}", out[2]);
        put(".j.tsv", "unspliced_locus\tjoined_to\tevidence\nS\tQ\tcover 0.9, score 300\nP\tQ\tx\n");
        let (j, _) = relations(&p, Some(&format!("{p}.j.tsv")), None).unwrap();
        assert_eq!(j["S"], attrs([("family_id", "PM_Q"), ("family_size", "2"), ("member_kind", "protein_member"), ("parent_locus", "Q"), ("parent_evidence", "cover 0.9, score 300")]));
        assert!(j["Q"]["retrocopies"] == "S" && j["P"]["parent_locus"] == "A", "{j:?}");
        assert!(out[3] == gtf[3] && small.len() == 3 && !small.concat().contains("S.1")); // a family of one locus is no family
        // pieces fold first: a join to split G lands in G's family F1, H counts 2 loci, K (pieces of one locus only) is no family
        put(".fam.mingled.tsv", "family\tmember\tkind\tfamilies_stage_id\nF1\tG.p1\tfamily_copy\tF1\nF1\tG.p2\tfamily_copy\tF1\nF1\tH\tfamily_copy\tF1\nF2\tK.p1\tfamily_copy\tF2\nF2\tK.p2\tfamily_copy\tF2\n");
        std::fs::remove_file(format!("{p}.fam.unspliced.tsv")).unwrap();
        put(".j.tsv", "unspliced_locus\tjoined_to\tevidence\nU\tG\tx\n");
        let (k, lost) = relations(&p, Some(&format!("{p}.j.tsv")), Some(&HashSet::from(["G", "H", "K", "U"]))).unwrap();
        assert!(k["U"]["family_id"] == "F1" && k["G"]["family_id"] == "F1" && k["H"]["family_size"] == "3" && !k.contains_key("K") && lost.is_empty(), "{k:?}");
    }
}

//! `rustle protein-bridge PROT.gtf PF_PREFIX STAGE.copies.tsv UNION.copies.tsv GENOME.fa OUT` (stage `bridge`; gffread, miniprot
//! on PATH; rows 2296 / 2297): a translated search as the bridge from the protein tier to loci without a protein of their own.
//!
//! Bare locus = a gene_id of PROT.gtf with no transcript holding a protein unit and no row in the stage table.
//! Link = the best-scoring protein on any transcript of the bare locus (transcript strand), aligned over --cover of the protein
//! or more, with a score above the floor = the best score any REVERSED protein reaches under the same rule; when no reversed
//! protein reaches the cover, the best reversed score at any cover.
//! The bare locus gets one row in the family of that protein's unit; nothing else in the union table changes.
//! Writes OUT.paf and OUT.copies.tsv.
use super::protein_members::queries;
use super::transcript_proteins::tool;
use anyhow::{Context, Result};
use rustle::types::IndexMap;
use rustle::{create, int, quoted, read_text};
use rustle::types::{HashMap, HashSet};
use std::collections::BTreeMap;
use std::io::Write;

#[derive(clap::Args)]
pub struct Args {
    gtf: String,
    pf: String,
    stage: String,
    union: String,
    /// with its .fai
    genome: String,
    out: String,
    #[arg(long, default_value_t = 0.35)]
    cover: f64,
    #[arg(long, default_value_t = 4)]
    threads: usize,
}

struct Tx<'a> {
    gene: &'a str,
    chrom: &'a str,
    strand: &'a str,
    exons: Vec<(i64, i64)>,
}

impl Tx<'_> {
    /// chrom, strand, exons as in the copies tables
    fn key(&self) -> String {
        let mut ex = self.exons.clone();
        ex.sort_unstable();
        format!("{}\t{}\t{}", self.chrom, self.strand, ex.iter().map(|(a, b)| format!("{a}-{b}")).collect::<Vec<_>>().join(","))
    }
}

fn transcripts(gtf: &str) -> Result<IndexMap<&str, Tx<'_>>> {
    let (mut txs, mut genes) = (IndexMap::default(), HashMap::default());
    for l in gtf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let (t, gene) = (quoted(f[8], "transcript_id \""), quoted(f[8], "gene_id \""));
        if let ("transcript", Some(t), Some(g)) = (f[2], t, gene) {
            genes.insert(t, g);
        }
        if f[2] == "exon" {
            let t = t.with_context(|| format!("no transcript_id: {l}"))?;
            // ORFanage (proteins --gff) names the gene on the transcript line only
            let gene = gene.or_else(|| genes.get(t).copied()).with_context(|| format!("no gene_id: {l}"))?;
            txs.entry(t).or_insert_with(|| Tx { gene, chrom: f[0], strand: f[6], exons: vec![] }).exons.push((int(f[3])? - 1, int(f[4])?));
        }
    }
    Ok(txs)
}

/// The loci with no protein unit and no stage row (`taken`: transcripts with a unit; `stage`: gene and transcript ids of the stage).
fn bare<'a>(txs: &IndexMap<&'a str, Tx<'a>>, taken: &HashSet<&str>, stage: &HashSet<&str>) -> HashSet<&'a str> {
    let out: HashSet<&str> = txs.iter().filter(|(t, x)| taken.contains(*t) || stage.contains(*t) || stage.contains(x.gene)).map(|(_, x)| x.gene).collect();
    txs.values().map(|x| x.gene).filter(|g| !out.contains(g)).collect()
}

/// miniprot's PAF -> bare gene: (score, protein) of its best protein above the floor, and the floor.
fn best_links<'a>(paf: &'a str, txs: &IndexMap<&str, Tx<'a>>, cover: f64) -> Result<(BTreeMap<&'a str, (i64, &'a str)>, i64)> {
    let (mut real, mut floor, mut low) = (BTreeMap::<&str, (i64, &str)>::new(), 0, 0);
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let Some(x) = f.get(5).and_then(|t| txs.get(t)).filter(|_| f.len() >= 12) else { continue };
        if matches!(x.strand, "" | "+" | "-") && f[4] != "+" {
            continue; // transcripts are in their own orientation
        }
        let score = f[12..].iter().find_map(|x| x.strip_prefix("AS:i:")).map_or(Ok(0), int)?;
        let rev = f[0].starts_with("rev_");
        if rev {
            low = low.max(score);
        }
        if ((int(f[3])? - int(f[2])?) as f64 / int(f[1])? as f64) < cover {
            continue;
        }
        if rev {
            floor = floor.max(score);
        } else if score > real.get(x.gene).map_or(0, |b| b.0) {
            real.insert(x.gene, (score, f[0]));
        }
    }
    let floor = if floor > 0 { floor } else { low };
    real.retain(|_, v| v.0 > floor);
    Ok((real, floor))
}

pub fn run(a: Args) -> Result<()> {
    let (gtf, units, stage, union) = (read_text(&a.gtf)?, read_text(&format!("{}.units.tsv", a.pf))?, read_text(&a.stage)?, read_text(&a.union)?);
    let txs = transcripts(&gtf)?;
    let taken: HashSet<&str> = units.lines().filter_map(|l| l.split('\t').next()).collect();
    let head: Vec<&str> = stage.lines().next().unwrap_or("").split('\t').collect();
    let col = |n: &str| head.iter().position(|h| *h == n).with_context(|| format!("{}: no column {n}", a.stage));
    let ids = [col("gene_id")?, col("tid")?];
    let ids: HashSet<&str> = stage.lines().skip(1).flat_map(|l| { let r: Vec<&str> = l.split('\t').collect(); ids.map(|i| r.get(i).copied().unwrap_or("")) }).collect();
    let genes = bare(&txs, &taken, &ids);
    let keep: HashSet<&str> = txs.iter().filter(|(_, x)| genes.contains(x.gene)).map(|(t, _)| *t).collect();
    let [bare_gtf, fa, query, paf] = ["bare.gtf", "bare.fa", "query.faa", "paf"].map(|x| format!("{}.{x}", a.out));
    let mut w = create(&bare_gtf)?;
    for l in gtf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && matches!(f[2], "transcript" | "exon") && quoted(f[8], "transcript_id \"").is_some_and(|t| keep.contains(t)) {
            writeln!(w, "{l}")?;
        }
    }
    w.flush()?;
    let n = queries(&read_text(&format!("{}.faa", a.pf))?, &query, |name, s| !name.is_empty() && !s.is_empty(), &['*'])?;
    println!("loci {}, bare {} ({} transcripts), proteins {n}", txs.values().map(|x| x.gene).collect::<HashSet<_>>().len(), genes.len(), keep.len());
    tool("gffread", &["-w", &fa, "-g", &a.genome, &bare_gtf])?;
    let text = tool("miniprot", &["-S", "-t", &a.threads.to_string(), &fa, &query])?;
    std::fs::write(&paf, &text)?;
    [bare_gtf, fa, query].iter().try_for_each(std::fs::remove_file)?;

    let (links, floor) = best_links(&text, &txs, a.cover)?;
    let mut fam: HashMap<String, String> = HashMap::default();
    let mut table = String::from("family_id\tchrom\tstrand\texons\n");
    for l in union.lines().skip(1) {
        table += &format!("{l}\n");
        let r: Vec<&str> = l.split('\t').collect();
        fam.insert(r[1..r.len().min(4)].join("\t"), r[0].to_string());
    }
    let (mut n, mut new) = (0, 0);
    for (g, (_, p)) in links {
        let Some(k) = txs.get(p).map(Tx::key) else { continue };
        let f = fam.entry(k.clone()).or_insert_with(|| {
            new += 1; // the protein's locus was in no family
            table += &format!("B{p}\t{k}\n");
            format!("B{p}")
        });
        let bases = |x: &Tx| x.exons.iter().map(|(a, b)| b - a).sum::<i64>();
        let longest = txs.values().filter(|x| x.gene == g).reduce(|o, x| if bases(x) > bases(o) { x } else { o }).unwrap(); // the first of equals
        table += &format!("{f}\t{}\n", longest.key());
        n += 1;
    }
    rustle::put_file(&format!("{}.copies.tsv", a.out), &table)?;
    println!("cover {}: floor {floor} (best reversed protein), bare loci attached {n}, protein loci newly in a family {new}", a.cover);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_gene_of_an_exon_line_without_one_is_its_transcripts() {
        let gtf = "c\tO\ttranscript\t1\t90\t.\t+\t.\ttranscript_id \"T\"; gene_id \"G\";\nc\tO\texon\t1\t90\t.\t+\t.\ttranscript_id \"T\";\n";
        assert_eq!(transcripts(gtf).unwrap()["T"].gene, "G");
        assert!(transcripts(gtf.split_once('\n').unwrap().1).is_err());
    }

    #[test]
    fn links_floor_and_bare_loci() {
        let t = |gene, strand, exons| Tx { gene, chrom: "c", strand, exons };
        let txs = IndexMap::from_iter([("b1", t("B", "+", vec![(0, 300)])), ("b2", t("B", "+", vec![(200, 900), (0, 100)])), ("n1", t("N", "-", vec![(0, 500)])),
                                  ("p1", t("P", "+", vec![(5000, 5600)])), ("s1", t("S", "+", vec![(9000, 9500)]))]);
        assert_eq!(bare(&txs, &HashSet::from_iter(["p1"]), &HashSet::from_iter(["S"])), HashSet::from_iter(["B", "N"]));
        assert_eq!(txs["b2"].key(), "c\t+\t0-100,200-900");
        let paf = ["q\t200\t0\t150\t+\tb2\t800\t0\t450\t100\t150\t0\tAS:i:400", "q2\t200\t0\t190\t+\tb1\t300\t0\t300\t90\t190\t0\tAS:i:300",
                   "q\t200\t0\t60\t+\tb1\t300\t0\t180\t50\t60\t0\tAS:i:900",   // covers 0.30 of the protein: out
                   "q\t200\t0\t180\t-\tn1\t500\t0\t500\t90\t180\t0\tAS:i:500", // wrong strand: out
                   "rev_q\t200\t0\t120\t+\tn1\t500\t0\t360\t30\t120\t0\tAS:i:310"];
        let best = |l: &[&str], c| best_links(&l.join("\n"), &txs, c).map(|(m, f)| (m.into_iter().map(|(g, (s, q))| (g.to_string(), s, q.to_string())).collect::<Vec<_>>(), f)).unwrap();
        let b = |s, q: &str| vec![("B".to_string(), s, q.to_string())];
        assert_eq!(best(&paf, 0.5), (b(400, "q"), 310));
        assert_eq!(best(&paf, 0.25).0, b(900, "q"));
        let low = [&paf[..4], &["rev_q\t200\t0\t40\t+\tn1\t500\t0\t120\t30\t40\t0\tAS:i:350"]].concat();
        assert_eq!(best(&low, 0.5), (b(400, "q"), 350), "no reversed protein over the cover: its best score at any cover");
    }
}

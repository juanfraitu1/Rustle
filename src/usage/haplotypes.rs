//! `rustle usage --haplotypes`: junction usage per phased haplotype (rows 2343, 2350), from each library's `hap-report --extra`.
use super::junctions::Tx;
use super::stats::{col, load_result};
use anyhow::{Context, Result};
use rustle::int;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;

/// Libraries of one individual reach 0.92 or more.
const ONE_INDIVIDUAL: f64 = 0.80;

/// a gene's phased sites: (position, changed base) -> its haplotype
type Sites = HashMap<(String, String), i64>;
/// gene, contig, first and last base of the intron
type Key = (String, String, i64, i64);

struct Library {
    sites: HashMap<String, Sites>,
    /// genes with >= 5 reads on each haplotype
    two: HashSet<String>,
    /// used, spanning reads: of all, of haplotype 0, of haplotype 1
    usage: HashMap<Key, [i64; 6]>,
}

/// The named columns of PREFIX.hap.TABLE.tsv.
fn columns<const N: usize>(prefix: &str, table: &str, want: [&str; N]) -> Vec<[String; N]> {
    let path = format!("{prefix}.hap.{table}.tsv");
    let (h, rows) = load_result(&path);
    let at = want.map(|w| col(&h, w, &path));
    rows.iter().map(|r| at.map(|i| r[i].clone())).collect()
}

fn load(prefix: &str) -> Result<Library> {
    let mut l = Library { sites: HashMap::new(), two: HashSet::new(), usage: HashMap::new() };
    for [g, p, b, h] in columns(prefix, "sites", ["gene", "position", "changed_base", "haplotype_of_changed_base"]) {
        l.sites.entry(g).or_default().insert((p, b), int(&h)?);
    }
    for [g, a, b] in columns(prefix, "genes", ["gene", "haplotype0_reads", "haplotype1_reads"]) {
        if int(&a)? >= 5 && int(&b)? >= 5 {
            l.two.insert(g);
        }
    }
    for [g, c, s, e, n @ ..] in columns::<10>(prefix, "usage", ["gene", "chrom", "intron_start", "intron_end", "used", "spanning", "used0", "spanning0", "used1", "spanning1"]) {
        let mut v = [0; 6];
        for (x, t) in v.iter_mut().zip(&n) {
            *x = int(t)?;
        }
        l.usage.insert((g, c, int(&s)?, int(&e)?), v);
    }
    Ok(l)
}

/// Phased sites of one gene in two libraries -> (are the haplotypes numbered the other way round? None = no shared site, or an even split; shared sites)
fn match_haplotypes(a: Option<&Sites>, b: Option<&Sites>) -> (Option<bool>, usize) {
    let (Some(a), Some(b)) = (a, b) else { return (None, 0) };
    let shared: Vec<bool> = a.iter().filter_map(|(k, h)| b.get(k).map(|x| x == h)).collect();
    let same = shared.iter().filter(|s| **s).count();
    ((2 * same != shared.len()).then_some(2 * same < shared.len()), shared.len())
}

/// Per intron and haplotype two units, reads using it and spanning reads that do not, for the genes with two haplotypes matched to
/// the first library's in every library. Group = GENE|chrom|start|end|hH (GENE = the GTF's gene of the intron). Writes OUT and
/// OUT.flips.tsv (gene, library, swapped), and OUT.warning when the libraries do not look like one individual. -> the units
pub fn table(out: &str, tx: &[Tx], libs: &[(&str, String)]) -> Result<usize> {
    let mut genes: HashMap<(&str, i64, i64), &str> = HashMap::new();
    for t in tx {
        for (a, b) in rustle::introns_of(&t.exons) {
            genes.entry((&t.chrom, a, b)).or_insert(&t.gene);
        }
    }
    let l: Vec<Library> = libs.iter().map(|x| load(&x.1)).collect::<Result<_>>()?;
    let mut low = vec![];
    for ((name, _), o) in libs.iter().zip(&l).skip(1) {
        let st: Vec<_> = l[0].two.intersection(&o.two).map(|g| match_haplotypes(l[0].sites.get(g), o.sites.get(g))).collect();
        let m: Vec<usize> = st.iter().filter(|x| x.0.is_some()).map(|x| x.1).collect();
        let share = m.len() as f64 / st.len().max(1) as f64;
        println!("haptable: {name} against {}: {} of {} genes phased in both share a phased site = {share:.3} (on one site only {})", libs[0].0, m.len(), st.len(), m.iter().filter(|n| **n == 1).count());
        if !st.is_empty() && share < ONE_INDIVIDUAL {
            low.push(format!("{name} ({share:.2})"));
        }
    }
    let warning = format!("{out}.warning");
    if !low.is_empty() {
        let msg = format!(
            "WARNING: {} share(s) a phased site with {} in fewer than {ONE_INDIVIDUAL} of the genes both phase. Libraries of one individual \
             reach 0.92 or more (register rows 2343, 2350). Haplotypes of different people cannot be matched: do not read this table per haplotype.",
            low.join(", "),
            libs[0].0
        );
        println!("{msg}");
        std::fs::write(&warning, msg + "\n").with_context(|| format!("write {warning}"))?;
    } else if std::path::Path::new(&warning).exists() {
        std::fs::remove_file(&warning).with_context(|| format!("remove {warning}"))?;
    }
    let two: BTreeSet<&String> = l[0].two.iter().filter(|g| l[1..].iter().all(|o| o.two.contains(*g))).collect();
    let flips: BTreeMap<&str, Vec<bool>> = two.iter().filter_map(|g| Some((g.as_str(), l.iter().enumerate().map(|(i, o)| if i == 0 { Some(false) } else { match_haplotypes(l[0].sites.get(*g), o.sites.get(*g)).0 }).collect::<Option<_>>()?))).collect();
    let keys: BTreeSet<&Key> = l.iter().flat_map(|o| o.usage.keys()).filter(|k| flips.contains_key(k.0.as_str())).collect();
    let mut ft = String::new();
    for (g, f) in &flips {
        libs.iter().zip(f).try_for_each(|(n, s)| writeln!(ft, "{g}\t{}\t{}", n.0, *s as u8))?;
    }
    let mut text = format!("transcript_id\tgene_id\t{}\n", libs.iter().map(|x| x.0).collect::<Vec<_>>().join("\t"));
    for k in &keys {
        let (g, c, s, e) = k;
        let gene = genes.get(&(c.as_str(), s - 1, e + 1)).copied().unwrap_or(g);
        for h in 0..2 {
            let v: Vec<(i64, i64)> = l.iter().zip(&flips[g.as_str()]).map(|(o, f)| (o.usage.get(*k).copied().unwrap_or_default(), h ^ *f as usize)).map(|(x, h)| (x[2 + 2 * h], x[3 + 2 * h] - x[2 + 2 * h])).collect();
            let row = |f: fn(&(i64, i64)) -> i64| v.iter().map(|x| f(x).to_string()).collect::<Vec<_>>().join("\t");
            for (tag, row) in [("used", row(|x| x.0)), ("rest", row(|x| x.1))] {
                writeln!(text, "{c}:{s}-{e}:h{h}:{tag}\t{gene}|{c}|{s}|{e}|h{h}\t{row}")?;
            }
        }
    }
    rustle::put_file(&format!("{out}.flips.tsv"), &ft)?;
    rustle::put_file(out, &text)?;
    println!("haptable: genes with two haplotypes in every library {}, matched in every library {}, units {}", two.len(), flips.len(), 4 * keys.len());
    Ok(4 * keys.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn haplotypes_are_matched_by_the_shared_sites() {
        let s = |v: &[(&str, i64)]| v.iter().map(|(p, h)| ((p.to_string(), "A".to_string()), *h)).collect::<Sites>();
        let a = s(&[("10", 0), ("20", 1), ("30", 0)]);
        assert_eq!(match_haplotypes(Some(&a), Some(&s(&[("10", 0), ("20", 1), ("99", 1)]))), (Some(false), 2));
        assert_eq!(match_haplotypes(Some(&a), Some(&s(&[("10", 1), ("20", 0), ("30", 0)]))), (Some(true), 3));
        assert_eq!(match_haplotypes(Some(&a), Some(&s(&[("10", 1), ("20", 1)]))), (None, 2)); // an even split
        assert_eq!((match_haplotypes(Some(&a), Some(&s(&[("11", 1)]))), match_haplotypes(Some(&a), None)), ((None, 0), (None, 0)));
    }
}

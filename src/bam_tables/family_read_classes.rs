//! `family-read-classes`: per family the share of its reads that the reads themselves cannot give to one place (user 2026-12-07;
//! the "dark" list of Ebbert 2019 / Wadsworth 2026 and the multimapping ratio of Nolte 2026, read from RNA;
//! tools/family_read_classes.py until 2026-12-24). Both inputs are default products of stage `copies`; no BAM pass. A read is in
//! exactly one row of the merged counts, so the rows add up:
//!   reads                  reads whose primary (or a place identical to it) is at a member of the family
//!   shared                 reads on a merged row: another place fits them with no difference at all
//!   contested              reads with a near-tied place that differs (also counted inside `shared` when the read has both)
//!   ambiguous_share        (shared + contested reads of unmerged rows) / reads: each read once
//!   shared_outside_family  reads on a merged row that also holds a locus outside every member span of this family. An UPPER bound:
//!                          with gene names a row joins all loci of those names, tied or not, and the MC_ loci have no family row
//!   loci                   members with a read
//! Limit: with an annotation two loci of one gene NAME are one row of the merged counts; a read shared between them is not
//! counted as shared. `reads` of PREFIX.copies.families.tsv is NOT this total (it counts reads in assembled transcripts).
use super::family_expression::Families;
use super::placed::Tsv;
use anyhow::Result;
use std::collections::{HashMap, HashSet};

#[derive(Default)]
struct Row {
    reads: i64,
    shared: i64,
    contested: i64,
    ambiguous: i64,
    outside: i64,
    loci: HashSet<String>,
}

fn table(fam: &Families, t: &Tsv) -> Result<HashMap<String, Row>> {
    let of = |l: &str| fam.of(l, |r| r.is_empty() || r.strip_prefix('.').is_some_and(|d| !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit())));
    let (li, re, co, ge) = (t.col("loci")?, t.col("reads")?, t.col("reads_contested")?, t.col("genes")?);
    let mut out: HashMap<String, Row> = HashMap::new();
    for r in &t.rows {
        let loci: Vec<(&str, Option<&str>)> = r[li].split(',').map(|l| (l, of(l))).collect();
        let (n, c) = (rustle::int(&r[re])?, rustle::int(&r[co])?);
        let merged = rustle::int(&r[ge])? > 1; // several loci of ONE named gene are one row and not shared
        for f in loci.iter().filter_map(|x| x.1).collect::<HashSet<_>>() {
            let t = out.entry(f.to_string()).or_default();
            t.reads += n;
            t.contested += c;
            t.ambiguous += if merged { n } else { c };
            t.shared += if merged { n } else { 0 };
            t.outside += if merged && loci.iter().any(|x| x.1 != Some(f)) { n } else { 0 };
            t.loci.extend(loci.iter().filter(|x| x.1 == Some(f)).map(|x| x.0.to_string()));
        }
    }
    Ok(out)
}

pub(super) fn family_read_classes(copies: &str, counts: &str, out: &str) -> Result<()> {
    let t = table(&Families::read(copies)?, &Tsv::read(counts)?)?;
    let share = |r: &Row| if r.reads != 0 { r.ambiguous as f64 / r.reads as f64 } else { 0.0 };
    let mut rows: Vec<(&String, &Row)> = t.iter().collect();
    rows.sort_unstable_by(|a, b| share(b.1).total_cmp(&share(a.1)).then(b.1.reads.cmp(&a.1.reads)).then(a.0.cmp(b.0)));
    let mut text = String::from("family_id\treads\tshared\tcontested\tambiguous_share\tshared_outside_family\tloci\n");
    for (f, r) in rows {
        text += &format!("{f}\t{}\t{}\t{}\t{:.3}\t{}\t{}\n", r.reads, r.shared, r.contested, share(r), r.outside, r.loci.len());
    }
    rustle::put_file(out, &text)?;
    let n = t.values().map(|r| r.reads).sum::<i64>();
    let n = if n == 0 { 1 } else { n };
    println!("family_read_classes: {} families with reads, {n} reads, ambiguous {:.3} -> {out}", t.len(), t.values().map(|r| r.ambiguous).sum::<i64>() as f64 / n as f64);
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_read_is_ambiguous_at_most_once() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).display().to_string();
        std::fs::write(p("c"), "gene_id\tfamily_id\tchrom\tstart\tend\na\tF1\t\t\t\nb\tF1\t\t\t\nc\tF2\t\t\t\nDN_c1_100_2\tF3\tc1\t100\t900\n").unwrap();
        let rows = "a\t1\t10\t2\ta\na--b\t2\t5\t1\ta,b\nb--x\t2\t3\t0\tb,x\nG\t1\t4\t0\tc,d\ny\t1\t9\t9\ty\nz\t2\t7\t0\tDN_c1_100_2,MC_DN_c1_500_3\nw\t1\t2\t0\tDN_c1_950_1\n";
        std::fs::write(p("m"), format!("feature\tgenes\treads\treads_contested\tloci\n{rows}")).unwrap();
        super::family_read_classes(&p("c"), &p("m"), &p("o")).unwrap();
        // F3: a second locus inside the member's span is the member; F1: the contested read of a--b is counted once; F2: two loci of one named gene are not shared
        assert_eq!(std::fs::read_to_string(p("o")).unwrap().lines().skip(1).collect::<Vec<_>>(), ["F3\t7\t7\t0\t1.000\t0\t2", "F1\t18\t8\t3\t0.556\t3\t2", "F2\t4\t0\t0\t0.000\t0\t1"]);
    }
}

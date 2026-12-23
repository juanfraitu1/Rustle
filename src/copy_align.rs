//! The transcript alignments of a family table's members against each other (PREFIX.fam.copies.fa, minimap2 -c -X --eqx), as
//! `annot_utils copy-label --psv` and `bam_tables group-counts` read them.
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use std::collections::HashMap;

/// A locus's extra representatives are GENE.pK: the name without that ending.
pub fn locus_base(g: &str) -> &str {
    match g.rfind(".p") {
        Some(i) if g.len() > i + 2 && g[i + 2..].bytes().all(|c| c.is_ascii_digit()) => &g[..i],
        _ => g,
    }
}

/// The gene of a PREFIX.fam.copies.fa record (`family|copy_idx|...`).
pub fn tx_gene<'a>(tx: &HashMap<String, &'a str>, n: &str) -> Option<&'a str> {
    let mut it = n.splitn(3, '|');
    let (a, b) = (it.next()?, it.next());
    tx.get(&match b { Some(b) => format!("{a}|{b}"), None => a.to_string() }).copied()
}

/// minimap2 of the copies' transcripts against each other: the child, its PAF on stdout.
pub fn align_copies(fa: &str, threads: usize) -> Result<std::process::Child> {
    std::process::Command::new(std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".into()))
        .args(["-x", "asm20", "-c", "-X", "--eqx", "-t", &threads.to_string(), fa, fa])
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .context("start minimap2")
}

/// Two members of one family (not pieces of one locus) and the differences between their transcripts.
pub struct Pair<'a> {
    pub a: &'a str,
    pub b: &'a str,
    pub psv: i64,
    pub indel: i64,
}

/// The alignments that cover >= `cover` of the shorter transcript at >= `identity` (rows 2611, 2613). An indel counts as one
/// difference whatever its length: two copies whose representatives differ by an exon are still compared on the exons they share.
pub fn pairs<'a>(paf: &str, members: &IndexMap<String, String>, tx: &HashMap<String, &'a str>, cover: f64, identity: f64) -> Result<Vec<Pair<'a>>> {
    let mut out = Vec::new();
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 12 {
            bail!("a PAF line with fewer than 12 columns: {l}");
        }
        let (Some(a), Some(b)) = (tx_gene(tx, f[0]), tx_gene(tx, f[5])) else { continue };
        if locus_base(a) == locus_base(b) || members.get(a) != members.get(b) {
            continue;
        }
        let n = |i: usize| crate::int(f[i]);
        if (((n(3)? - n(2)?).min(n(8)? - n(7)?)) as f64) < cover * n(1)?.min(n(6)?) as f64 {
            continue;
        }
        let cg = f[12..].iter().find_map(|x| x.strip_prefix("cg:Z:")).context("a PAF line without a cg tag")?;
        let (mut same, mut psv, mut indel, mut k) = (0, 0, 0, 0);
        for c in cg.bytes() {
            match c {
                b'0'..=b'9' => k = k * 10 + (c - b'0') as i64,
                _ => {
                    match c {
                        b'=' => same += k,
                        b'X' => psv += k,
                        b'I' | b'D' => indel += 1,
                        _ => bail!("CIGAR operation {} in {cg}: --eqx alignments are needed", c as char),
                    }
                    k = 0;
                }
            }
        }
        if (same as f64) >= identity * (same + psv + indel) as f64 {
            out.push(Pair { a, b, psv, indel });
        }
    }
    Ok(out)
}

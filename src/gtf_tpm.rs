//! Count-based `cov` / `TPM` on every transcript line of a GTF (§6r5), shared by `copy_assign --gtf-tpm` and
//! `rustle gtf-tpm`. `TPM_i = reads_i / sum_j(reads_j) * 1e6`: a long read is one molecule, so no length division
//! (measured against StringTie's TPM on chr20, 507 shared chains: count-based rho 0.879, length-normalised 0.714).
//! Existing `cov` / `TPM` attributes are replaced, so the driver can renormalise PREFIX.final.gtf / PREFIX.guided.gtf after
//! the steps that add models without them (rescues, one-read tier, guide) or drop models (row 2499: 4 % / 18 % had none).
//! With per-transcript counts (`gtf-tpm --bam`, row 2607) those take the place of `reads` and are written as `count`: `reads`
//! holds only the reads that carry the whole chain, and a tied read once at every place it seeds.

use std::collections::HashMap;

fn attr(attrs: &str, key: &str) -> Option<String> {
    crate::gtf_attr(attrs, key).map(String::from)
}

/// The attribute string without the entries this module writes (other bytes kept).
fn strip(attrs: &str) -> String {
    attrs
        .split(';')
        .filter(|s| !matches!(s.trim_start().split(' ').next(), Some("count") | Some("cov") | Some("TPM") | Some("unresolved_copies") | Some("unresolved_reads")))
        .collect::<Vec<_>>()
        .join(";")
}

/// Rewrite `cov` and `TPM` on every transcript line from its `reads`; returns the number of lines annotated.
/// A transcript lifted to another copy (`lifted_from`) repeats its source's reads: not counted, given no TPM.
pub fn annotate_tpm(lines: &mut [String]) -> usize {
    annotate(lines, None)
}

/// `annotate_tpm` from `counts` (transcript id -> count; an id it lacks counts 0) instead of `reads` when given.
pub fn annotate(lines: &mut [String], counts: Option<&HashMap<String, f64>>) -> usize {
    let reads_of = |line: &str| -> Option<f64> {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "transcript" || f[8].contains("lifted_from \"") {
            return None;
        }
        match counts {
            Some(c) => attr(f[8], "transcript_id").map(|t| c.get(&t).copied().unwrap_or(0.0)),
            None => attr(f[8], "reads").and_then(|v| v.parse::<f64>().ok()),
        }
    };
    let total: f64 = lines.iter().filter_map(|l| reads_of(l)).sum();
    if total <= 0.0 {
        return 0;
    }
    let mut len: HashMap<(String, String), i64> = HashMap::new(); // spliced length per (contig, transcript id)
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let (Some(t), Ok(a), Ok(b)) = (attr(f[8], "transcript_id"), f[3].parse::<i64>(), f[4].parse::<i64>()) else { continue };
        *len.entry((f[0].to_string(), t)).or_insert(0) += b - a + 1;
    }
    let mut n = 0;
    for line in lines.iter_mut() {
        let Some(r) = reads_of(line) else { continue };
        let mut f: Vec<String> = line.split('\t').map(String::from).collect();
        let l = attr(&f[8], "transcript_id").and_then(|t| len.get(&(f[0].clone(), t)).copied()).unwrap_or(0).max(1) as f64;
        let mut a = strip(&f[8]);
        if counts.is_some() {
            a.push_str(&format!(" count \"{r:.2}\";"));
        }
        a.push_str(&format!(" cov \"{:.6}\"; TPM \"{:.6}\";", r / (l / 1000.0), r / total * 1e6));
        f[8] = a;
        *line = f.join("\t");
        n += 1;
    }
    n
}

/// transcript id -> `reads` of its transcript line (reads with the whole chain).
pub fn whole_chain_reads(gtf: &str) -> anyhow::Result<HashMap<String, usize>> {
    let text = std::fs::read_to_string(gtf)?;
    let of = |l: &str| -> Option<(String, usize)> {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "transcript" {
            return None;
        }
        Some((attr(f[8], "transcript_id")?, attr(f[8], "reads")?.parse().ok()?))
    };
    Ok(text.lines().filter_map(of).collect())
}

/// `rustle gtf-tpm IN OUT`: IN with every transcript's `cov` / `TPM` recomputed over the whole file, from `counts` when given;
/// `unresolved`: transcript id -> (copies, different reads) of `sample_counts::unresolved_copies`.
pub fn run(gtf: &str, out: &str, counts: Option<&HashMap<String, f64>>, unresolved: &HashMap<String, (usize, usize)>) -> anyhow::Result<()> {
    let text = std::fs::read_to_string(gtf)?;
    let mut lines: Vec<String> = text.lines().map(String::from).collect();
    let n = annotate(&mut lines, counts);
    // no read fits any transcript: an empty table must not leave the old values standing as if they were counts
    anyhow::ensure!(counts.is_none() || n > 0 || lines.is_empty(), "gtf-tpm: no read of the BAM fits a transcript of {gtf}");
    for l in lines.iter_mut().filter(|l| !unresolved.is_empty() && l.contains("\ttranscript\t")) {
        if let Some((copies, reads)) = attr(l, "transcript_id").and_then(|t| unresolved.get(&t)) {
            l.push_str(&format!(" unresolved_copies \"{copies}\"; unresolved_reads \"{reads}\";"));
        }
    }
    let tmp = format!("{out}.tmp");
    std::fs::write(&tmp, lines.join("\n") + if lines.is_empty() { "" } else { "\n" })?;
    std::fs::rename(&tmp, out)?;
    let none = lines.iter().filter(|l| l.contains("\ttranscript\t") && !l.contains(" TPM \"")).count();
    let what = if counts.is_some() { "count, cov and TPM from the reads of the BAM" } else { "cov and TPM" };
    eprintln!("gtf-tpm: {what} recomputed on {n} transcripts ({none} without reads or lifted keep none) -> {out}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn tx(id: &str, reads: &str, extra: &str) -> Vec<String> {
        vec![
            format!("c\tR\ttranscript\t1\t1000\t.\t+\t.\tgene_id \"g\"; transcript_id \"{id}\"; reads \"{reads}\";{extra}"),
            format!("c\tR\texon\t1\t1000\t.\t+\t.\tgene_id \"g\"; transcript_id \"{id}\";"),
        ]
    }
    #[test]
    fn fills_missing_and_renormalises() {
        // A had a stale TPM from before a filter; B (a rescued model) had none
        let mut l = [tx("A", "3", " cov \"9.0\"; TPM \"500000.0\"; ptc \"0\";"), tx("B", "1", " rescued \"frac\";")].concat();
        assert_eq!(annotate_tpm(&mut l), 2);
        assert!(l[0].ends_with("reads \"3\"; ptc \"0\"; cov \"3.000000\"; TPM \"750000.000000\";"), "{}", l[0]);
        assert!(l[2].ends_with("rescued \"frac\"; cov \"1.000000\"; TPM \"250000.000000\";"), "{}", l[2]);
        assert_eq!(l[0].matches("TPM").count(), 1);
    }
    #[test]
    fn counts_replace_reads_and_a_second_pass_changes_nothing() {
        let mut l = [tx("A", "3", ""), tx("B", "1", " cov \"1.0\"; TPM \"9.0\";"), tx("C", "5", "")].concat();
        let c = HashMap::from([("A".to_string(), 1.5), ("B".to_string(), 4.5)]); // C: a model no primary read fits
        assert_eq!(annotate(&mut l, Some(&c)), 3);
        assert!(l[0].ends_with("reads \"3\"; count \"1.50\"; cov \"1.500000\"; TPM \"250000.000000\";"), "{}", l[0]);
        assert!(l[2].ends_with("reads \"1\"; count \"4.50\"; cov \"4.500000\"; TPM \"750000.000000\";"), "{}", l[2]);
        assert!(l[4].ends_with("reads \"5\"; count \"0.00\"; cov \"0.000000\"; TPM \"0.000000\";"), "{}", l[4]);
        let first = l.clone();
        annotate(&mut l, Some(&c));
        assert_eq!(l, first);
    }
    #[test]
    fn fresh_lines_get_the_old_format() {
        // copy_assign's lines carry no cov / TPM yet: the appended text is what the old in-binary function wrote
        let mut l = tx("A", "2", "");
        annotate_tpm(&mut l);
        assert!(l[0].ends_with("reads \"2\"; cov \"2.000000\"; TPM \"1000000.000000\";"), "{}", l[0]);
        let mut z = tx("Z", "0", "");
        assert_eq!(annotate_tpm(&mut z), 0);
    }
}

//! Family skip lists of `assign` and the repeat table of stage `repeatloci` (register 2570), the scripts' bytes:
//!   annot_utils softmask-families COPIES_TSV GENOME_FASTA FRAC > ids.txt                     = tools/softmask_families.py
//!   annot_utils sequence-families COPIES_FA REFERENCE_FA [FRAC] [--per-copy] [--threads N]   = tools/sequence_families.py
//!   annot_utils repeat-loci GTF FASTA LABELS.tsv|- RDNA.fa OUT_PREFIX [--threads N]          = tools/repeat_loci.py
//! The scripts stay the readable reference. `--threads` stands where the scripts read RUSTLE_SEQFAM_THREADS (only the driver set it).
//! shortcut: table fields are split at tabs (csv.DictReader also reads quoted fields); the copy table has no quotes.
use anyhow::{Context, Result};
use indexmap::IndexMap;
use rustle::genome::IndexedFasta;
use rustle::{create, int, py_g, quoted, read_text};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

fn die(tool: &str, msg: &str) -> ! {
    eprintln!("[{tool}] {msg}");
    std::process::exit(2)
}

fn frac_arg(tool: &str, s: &str, tail: &str) -> f64 {
    match s.trim().parse::<f64>() {
        Ok(v) if 0.0 < v && v <= 1.0 => v,
        _ => die(tool, &format!("FRAC must be a number in (0, 1], got '{s}'{tail}")),
    }
}

/// families where strictly more than half of the copies count: (copies, copies that count) per family -> sorted ids
fn majority(n: &IndexMap<String, (usize, usize)>) -> Vec<String> {
    let mut out: Vec<String> = n.iter().filter(|(_, (n, hit))| hit * 2 > *n).map(|(f, _)| f.clone()).collect();
    out.sort_unstable();
    out
}

/// softmask_families.listed: (listed families, families in the table)
fn softmask_listed(copies: &str, fasta: &str, frac: f64) -> Result<(Vec<String>, usize)> {
    const T: &str = "softmask_families";
    let fa = IndexedFasta::open(fasta).unwrap_or_else(|e| die(T, &format!("{e} (run samtools faidx)")));
    let text = read_text(copies)?;
    let mut rows = text.lines().filter(|l| !l.is_empty()).map(|l| l.split('\t').collect::<Vec<_>>());
    let head = rows.next().unwrap_or_default();
    let col = |name: &str| head.iter().position(|h| *h == name).with_context(|| format!("{copies}: no column {name}"));
    let (c, x, f) = (col("chrom")?, col("exons")?, col("family_id")?);
    let mut n: IndexMap<String, (usize, usize)> = IndexMap::new();
    for r in rows {
        anyhow::ensure!(r.len() > c.max(x).max(f), "{copies}: a short row");
        let Some(length) = fa.contig_length(r[c]) else { die(T, &format!("contig {} of {copies} is not in {fasta}.fai", r[c])) };
        let (mut low, mut tot) = (0usize, 0usize);
        for e in r[x].split(',') {
            let (a, b) = e.split_once('-').with_context(|| format!("{copies}: exon {e:?}"))?;
            let (a, b) = (int(a)?, int(b)?); // 0-based half-open (mcl_families unit_seq)
            if !(0 <= a && a < b && b <= length as i64) {
                die(T, &format!("{}:{a}-{b} is outside the contig ({length} bp)", r[c]));
            }
            let s = fa.fetch(r[c], a, b).with_context(|| format!("read {fasta} at {}:{a}-{b}", r[c]))?;
            tot += s.len();
            low += s.iter().filter(|c| c.is_ascii_lowercase()).count();
        }
        let e = n.entry(r[f].to_string()).or_default();
        e.0 += 1;
        e.1 += (tot > 0 && low as f64 >= frac * tot as f64) as usize;
    }
    Ok((majority(&n), n.len()))
}

pub fn softmask_families(copies: &str, fasta: &str, frac: &str) -> Result<()> {
    let f = frac_arg("softmask_families", frac, " (0.9 is the tested value)");
    let (out, total) = softmask_listed(copies, fasta, f)?;
    println!("{}", out.join("\n")); // an empty list is one empty line, as the script prints it
    eprintln!("[softmask_families] {total} families, {} listed (most copies >= {} lowercase exon bases)", out.len(), py_g(f, 6));
    Ok(())
}

/// sequence_families.covered: query name -> fraction of the query covered by the union of its alignments
fn covered<'a>(paf: impl Iterator<Item = &'a str>) -> HashMap<&'a str, f64> {
    let mut iv: HashMap<&str, (i64, Vec<(i64, i64)>)> = HashMap::new();
    for l in paf {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 12 {
            continue;
        }
        let (Ok(len), Ok(a), Ok(b)) = (int(f[1]), int(f[2]), int(f[3])) else { continue };
        let e = iv.entry(f[0]).or_default();
        e.0 = len;
        e.1.push((a, b));
    }
    iv.into_iter()
        .map(|(q, (len, mut v))| {
            v.sort_unstable();
            let (mut tot, mut end) = (0, 0);
            for (a, b) in v {
                if b > end {
                    tot += b - a.max(end);
                    end = b;
                }
            }
            (q, tot as f64 / len as f64)
        })
        .collect()
}

/// `minimap2 -x asm20 -N 50` of the copies on the reference: its PAF (-N 50: one copy may tile the unit in pieces)
fn align(copies: &str, reference: &str, threads: &str) -> String {
    const T: &str = "sequence_families";
    for p in [copies, reference] {
        if !std::fs::metadata(p).is_ok_and(|m| m.is_file() && m.len() > 0) {
            die(T, &format!("{p} is missing or empty"));
        }
    }
    let mm = std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".into());
    let o = std::process::Command::new(&mm).args(["-x", "asm20", "-N", "50", "-t", threads, reference, copies]).output().unwrap_or_else(|e| die(T, &format!("cannot run {mm}: {e}")));
    if !o.status.success() {
        let err = String::from_utf8_lossy(&o.stderr);
        let tail: String = err.chars().rev().take(300).collect::<Vec<_>>().into_iter().rev().collect();
        die(T, &format!("minimap2 failed: {tail}"));
    }
    String::from_utf8_lossy(&o.stdout).into_owned()
}

/// the first word of every header line
fn fasta_names(text: &str) -> Vec<&str> {
    text.lines().filter_map(|l| l.strip_prefix('>')).map(|l| l.split_whitespace().next().unwrap_or("")).collect()
}

pub fn sequence_families(copies: &str, reference: &str, frac: Option<&str>, per_copy: bool, threads: &str) -> Result<()> {
    let f = frac.map_or(0.5, |s| frac_arg("sequence_families", s, ""));
    let paf = align(copies, reference, threads);
    let cov = covered(paf.lines());
    let text = read_text(copies)?;
    let names = fasta_names(&text);
    let of = |q: &str| cov.get(q).copied().unwrap_or(0.0);
    if per_copy {
        println!("{}", names.iter().map(|n| format!("{n}\t{:.3}", of(n))).collect::<Vec<_>>().join("\n"));
        return Ok(());
    }
    let mut n: IndexMap<String, (usize, usize)> = IndexMap::new();
    for q in &names {
        let e = n.entry(q.split('|').next().unwrap_or("").to_string()).or_default();
        e.0 += 1;
        e.1 += (of(q) >= f) as usize;
    }
    let out = majority(&n);
    println!("{}", out.join("\n"));
    eprintln!("[sequence_families] {} families, {} listed (most copies >= {} covered by {})", n.len(), out.len(), py_g(f, 6), basename(reference));
    Ok(())
}

fn basename(p: &str) -> &str {
    p.rsplit('/').next().unwrap_or(p)
}

type Tx = Vec<(i64, i64)>;
type Locus<'a> = (i64, i64, &'a str, Vec<Tx>);

/// bench/famcmp/sec_only_loci.py read_loci: contig -> (start, end, strand, exon lists per transcript); a locus = merged
/// same-strand overlapping transcripts. Contigs, strands and transcripts in the order the file first names them.
fn read_loci(text: &str) -> Result<IndexMap<&str, Vec<Locus<'_>>>> {
    let mut ex: IndexMap<(&str, &str, &str), Tx> = IndexMap::new();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let t = quoted(f[8], "transcript_id \"").with_context(|| format!("no transcript_id: {l}"))?;
            ex.entry((f[0], f[6], t)).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
    }
    let mut by: IndexMap<(&str, &str), Vec<Tx>> = IndexMap::new();
    for ((c, s, _), mut e) in ex {
        e.sort_unstable();
        by.entry((c, s)).or_default().push(e);
    }
    let mut out: IndexMap<&str, Vec<Locus>> = IndexMap::new();
    for ((c, s), mut ts) in by {
        ts.sort_by_key(|e| e[0].0); // stable, as the script's sort
        let o = out.entry(c).or_default();
        let mut ts = ts.into_iter();
        let first = ts.next().expect("a strand has a transcript");
        let (mut start, mut end, mut cur) = (first[0].0, first[first.len() - 1].1, vec![first]);
        for e in ts {
            if e[0].0 < end {
                end = end.max(e[e.len() - 1].1);
                cur.push(e);
            } else {
                o.push((start, end, s, std::mem::take(&mut cur)));
                (start, end) = (e[0].0, e[e.len() - 1].1);
                cur.push(e);
            }
        }
        o.push((start, end, s, cur));
    }
    out.values_mut().for_each(|v| v.sort_by_key(|x| (x.0, x.1)));
    Ok(out)
}

pub fn repeat_loci(gtf: &str, fasta: &str, labels: &str, rdna: &str, out: &str, threads: &str) -> Result<()> {
    let text = read_text(gtf)?;
    let loci = read_loci(&text)?;
    let fa = IndexedFasta::open(fasta).with_context(|| format!("open {fasta} (+ .fai)"))?;
    let label_text = if labels == "-" { String::new() } else { read_text(labels)? };
    let mut flag: HashMap<(&str, i64, i64), &str> = HashMap::new();
    for l in label_text.lines().skip(1) {
        let r: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(r.len() > 2, "{labels}: a short row");
        flag.insert((r[0], int(r[1])?, int(r[2])?), r[r.len() - 1]);
    }
    let mut rows: Vec<(String, &str, &str, f64)> = Vec::new();
    let out_fa = format!("{out}.fa");
    let mut w = create(&out_fa)?;
    for (c, v) in &loci {
        if fa.contig_length(c).is_none() {
            continue;
        }
        for (s, e, _, ts) in v {
            let len = |t: &Tx| t.iter().map(|(a, b)| b - a).sum::<i64>();
            let t = ts.iter().fold(&ts[0], |best, t| if len(t) > len(best) { t } else { best }); // the first of the longest
            let mut seq = Vec::new();
            for &(a, b) in t {
                seq.extend(fa.fetch(c, a, b).with_context(|| format!("read {fasta} at {c}:{a}-{b}"))?);
            }
            let name = format!("{c}:{s}-{e}");
            w.write_all(format!(">{name}\n").as_bytes())?;
            w.write_all(&seq)?;
            w.write_all(b"\n")?;
            let mask = seq.iter().filter(|x| x.is_ascii_lowercase()).count() as f64 / seq.len().max(1) as f64;
            rows.push((name, if c.starts_with("JAK") { "scaffold" } else { "chromosome" }, flag.get(&(*c, *s, *e)).copied().unwrap_or("not flagged"), mask));
        }
    }
    w.flush()?;
    drop(w);
    let paf = align(&out_fa, rdna, threads);
    let cov = covered(paf.lines());
    let mut g: BTreeMap<(&str, &str), [usize; 4]> = BTreeMap::new();
    let out_tsv = format!("{out}.tsv");
    let mut w = create(&out_tsv)?;
    writeln!(w, "locus\twhere\tlabel\tmask\trdna_cov\trepeat")?;
    for (name, place, lab, m) in &rows {
        // the script reads the share back from sequence_families' three decimals: the rounded value is compared and printed
        let r: f64 = format!("{:.3}", cov.get(name.as_str()).copied().unwrap_or(0.0)).parse()?;
        let (a, b) = (*m >= 0.9, r >= 0.5);
        writeln!(w, "{name}\t{place}\t{lab}\t{m:.3}\t{r:.3}\t{}", (a || b) as u8)?;
        let x = g.entry((place, lab)).or_default();
        x[0] += 1;
        x[1] += a as usize;
        x[2] += b as usize;
        x[3] += (a || b) as usize;
    }
    w.flush()?;
    println!("where\tlabel\tn\tmask>=0.9\trdna>=0.5\tREPEAT\tshare");
    for ((place, lab), [n, a, b, c]) in &g {
        println!("{place}\t{lab}\t{n}\t{a}\t{b}\t{c}\t{:.3}", *c as f64 / *n as f64);
    }
    let sum = |i: usize| g.values().map(|v| v[i]).sum::<usize>();
    println!("{} of {} loci marked repeat (exons >= 0.9 soft-masked or >= 0.5 covered by {})", sum(3), sum(0), basename(rdna));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// tools/test_softmask_families.py
    #[test]
    fn majority_of_copies_lowercase() {
        let dir = tempfile::tempdir().unwrap();
        let p = |n: &str| dir.path().join(n).to_str().unwrap().to_string();
        let seq = "ACGTACGTACacgtacgtacACGTAacgta"; // 10 upper, 10 lower, 5 + 5; lines of 7 bases
        let lines: Vec<&str> = (0..30).step_by(7).map(|i| &seq[i..(i + 7).min(30)]).collect();
        std::fs::write(p("g.fa"), format!(">c1\n{}\n", lines.join("\n"))).unwrap();
        std::fs::write(p("g.fa.fai"), "c1\t30\t4\t7\t8\n").unwrap();
        std::fs::write(p("c.tsv"), "family_id\tchrom\texons\nSAT\tc1\t10-20\nSAT\tc1\t11-15,16-20\nSAT\tc1\t0-10\nGENE\tc1\t0-10\nGENE\tc1\t10-20\nHALF\tc1\t20-30\n").unwrap();
        assert_eq!(softmask_listed(&p("c.tsv"), &p("g.fa"), 0.9).unwrap(), (vec!["SAT".to_string()], 3));
        assert_eq!(softmask_listed(&p("c.tsv"), &p("g.fa"), 0.5).unwrap(), (vec!["HALF".to_string(), "SAT".to_string()], 3));
    }

    /// tools/test_sequence_families.py
    #[test]
    fn union_of_overlapping_alignments() {
        let paf = ["q1\t100\t0\t40\t+\tr\t500\t0\t40\t40\t40\t60", "q1\t100\t30\t60\t+\tr\t500\t90\t120\t30\t30\t60", "q1\t100\t80\t90\t-\tr\t500\t0\t10\t10\t10\t60", "q2\t50\t0\t50\t+\tr\t500\t0\t50\t50\t50\t60", "short line"];
        let c = covered(paf.into_iter());
        assert_eq!((c.len(), c["q1"], c["q2"]), (2, 0.7, 1.0));
        assert_eq!(fasta_names(">F1|c1|x more\nACGT\n>F2|c2\nAC\n"), ["F1|c1|x", "F2|c2"]);
    }

    /// loci = merged same-strand overlapping transcripts, in start order; the two strands stay apart
    #[test]
    fn loci_merge_overlapping_transcripts_of_one_strand() {
        let e = |c: &str, s: &str, t: &str, a: i64, b: i64| format!("{c}\tx\texon\t{a}\t{b}\t.\t{s}\t.\tgene_id \"g\"; transcript_id \"{t}\";\n");
        let gtf = e("c", "+", "t2", 501, 600) + &e("c", "+", "t1", 101, 200) + &e("c", "+", "t1", 301, 550) + &e("c", "-", "t3", 151, 180) + &e("c", "+", "t4", 601, 700);
        let l = read_loci(&gtf).unwrap();
        assert_eq!(l["c"], vec![(100, 600, "+", vec![vec![(100, 200), (300, 550)], vec![(500, 600)]]), (150, 180, "-", vec![vec![(150, 180)]]), (600, 700, "+", vec![vec![(600, 700)]])]);
    }
}

//! `annot_utils sibling-chains emit DEFAULT_GTF PROJECT_OUTDIR OUT_GTF | REFSEQ_GTF[.gz] DEFAULT_GTF PROJECT_OUTDIR`:
//! tools/sibling_chains.py in Rust (register 2570), same bytes. `emit` is the product of stage `siblings` (register 1628):
//! DEFAULT_GTF + one model per projected chain that is not in it and has exactly one primary record, from a molecule with no
//! rival placement. The other form prints the score table of the pre-registration. The script stays the readable reference.
//! shortcut: the attribute scan splits at ASCII white space (Python's \S also knows the Unicode spaces).
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rustle::{create, gtf_attr, int, open_text, read_text};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{Read, Write};

type Key<'a> = (&'a str, &'a str, &'a str); // contig, strand, transcript
type Chain<'a> = (&'a str, &'a str, Vec<(i64, i64)>); // contig, strand, introns
type Meta<'a> = HashMap<Key<'a>, HashMap<&'a str, &'a str>>;

/// dict(re.findall(r'(\S+) "([^"]*)"', s)): a run of non-space characters, one space, a quoted value; the last value of a name stays
fn attr_pairs(s: &str) -> HashMap<&str, &str> {
    let (b, mut out, mut i) = (s.as_bytes(), HashMap::new(), 0);
    let space = |c: u8| b" \t\n\r\x0b\x0c".contains(&c);
    while i < b.len() {
        if space(b[i]) {
            i += 1;
            continue;
        }
        let j = (i..b.len()).find(|&j| space(b[j])).unwrap_or(b.len());
        if b[j..].starts_with(b" \"") {
            if let Some(n) = s[j + 2..].find('"') {
                out.insert(&s[i..j], &s[j + 2..j + 2 + n]);
                i = j + 3 + n;
                continue;
            }
        }
        i = j;
    }
    out
}

fn load(path: &str) -> Result<String> {
    if !path.ends_with(".gz") {
        return read_text(path);
    }
    let mut t = String::new();
    open_text(path)?.read_to_string(&mut t).with_context(|| format!("read {path}"))?;
    Ok(if t.contains('\r') { t.replace("\r\n", "\n").replace('\r', "\n") } else { t })
}

/// the intron chain of every multi-exon transcript, in file order, and (with `want_attr`) the attributes of the transcript lines
fn chains(text: &str, want_attr: bool) -> Result<(IndexMap<Key<'_>, Chain<'_>>, Meta<'_>)> {
    let (mut ex, mut meta): (IndexMap<Key, Vec<(i64, i64)>>, Meta) = Default::default();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || (f[2] != "exon" && f[2] != "transcript") {
            continue;
        }
        let k = (f[0], f[6], gtf_attr(f[8], "transcript_id").with_context(|| format!("no transcript_id: {l}"))?);
        if f[2] == "exon" {
            ex.entry(k).or_default().push((int(f[3])? - 1, int(f[4])?));
        } else if want_attr {
            meta.insert(k, attr_pairs(f[8]));
        }
    }
    let mut out = IndexMap::new();
    for (k, mut e) in ex {
        e.sort_unstable();
        let c: Vec<(i64, i64)> = e.windows(2).map(|w| (w[0].1, w[1].0)).collect();
        if !c.is_empty() {
            out.insert(k, (k.0, k.1, c));
        }
    }
    Ok((out, meta))
}

fn num(meta: &Meta, k: &Key, name: &str) -> Result<i64> {
    let a = meta.get(k).with_context(|| format!("transcript {} has no transcript line", k.2))?;
    int(a.get(name).with_context(|| format!("transcript {}: no attribute {name}", k.2))?)
}

/// the product: DEFAULT_GTF + the kept projected models, source `sibling`, sibling_rule "r1628"
pub fn emit(default: &str, d: &str, out: &str) -> Result<()> {
    let (dtext, ptext) = (read_text(default)?, read_text(&format!("{d}/projected.gtf"))?);
    let dflt: HashSet<Chain> = chains(&dtext, false)?.0.into_values().collect();
    let (proj, meta) = chains(&ptext, true)?;
    let mut best: IndexMap<&Chain, (i64, i64, Key)> = IndexMap::new();
    for (k, c) in &proj {
        if dflt.contains(c) {
            continue;
        }
        let (p, n) = (num(&meta, k, "n_primary")?, num(&meta, k, "n_clean")?);
        let v = best.entry(c).or_insert((0, 0, *k));
        (v.0, v.1) = (v.0.max(p), v.1.max(n));
    }
    let keep: HashSet<Key> = best.values().filter(|v| v.0 == 1 && v.1 == 1).map(|v| v.2).collect();
    let mut w = create(out)?;
    w.write_all(dtext.as_bytes())?;
    for l in ptext.lines() {
        let mut f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !gtf_attr(f[8], "transcript_id").is_some_and(|t| keep.contains(&(f[0], f[6], t))) {
            continue;
        }
        let a9 = format!("{} sibling_rule \"r1628\";", f[8].trim_end());
        f[1] = "sibling";
        f[8] = &a9;
        writeln!(w, "{}", f.join("\t"))?;
    }
    w.flush()?;
    eprintln!("sibling chains added {}", keep.len());
    Ok(())
}

/// the score table (PREREG r1627): classes of projected chains absent from the default GTF, correct = a RefSeq chain
pub fn score(reference: &str, default: &str, d: &str) -> Result<()> {
    let (rtext, dtext, ptext, btext) = (load(reference)?, read_text(default)?, read_text(&format!("{d}/projected.gtf"))?, read_text(&format!("{d}/base.gtf"))?);
    let truth: HashSet<Chain> = chains(&rtext, false)?.0.into_values().collect();
    let dflt: HashSet<Chain> = chains(&dtext, false)?.0.into_values().collect();
    let (proj, meta) = chains(&ptext, true)?;
    let mut cls: IndexMap<&Chain, [i64; 3]> = IndexMap::new();
    for (k, c) in &proj {
        if dflt.contains(c) {
            continue;
        }
        let n = [num(&meta, k, "n_primary")?, num(&meta, k, "n_tied")?, num(&meta, k, "n_clean")?];
        let v = cls.entry(c).or_default();
        (0..3).for_each(|i| v[i] = v[i].max(n[i]));
    }
    let mut rows: BTreeMap<&str, [i64; 2]> = BTreeMap::new();
    fn add(rows: &mut BTreeMap<&'static str, [i64; 2]>, k: &'static str, correct: bool) {
        let r = rows.entry(k).or_default();
        r[0] += 1;
        r[1] += correct as i64;
    }
    for (c, [npri, ntied, nclean]) in &cls {
        let k = if *nclean > 0 { "S" } else if *npri > 0 { "T" } else if *ntied > 0 { "X" } else { "N" };
        let ok = truth.contains(*c);
        add(&mut rows, k, ok);
        if k == "S" {
            add(&mut rows, if *nclean == 1 { "S: 1 clean read" } else { "S: 2+ clean reads" }, ok);
        }
        if *npri == 1 && *nclean == 1 {
            add(&mut rows, "S1", ok); // r1628: one read short of the floor, and that read has no rival
        }
    }
    let (base, bmeta) = chains(&btext, true)?;
    let mut seen: HashSet<&Chain> = HashSet::new();
    for (k, c) in &base {
        if !seen.insert(c) {
            continue;
        }
        let a = bmeta.get(k).with_context(|| format!("transcript {} of base.gtf has no transcript line", k.2))?;
        add(&mut rows, if a.get("reads") == Some(&"2") { "base: 2-read default chains" } else { "base: other default chains" }, truth.contains(c));
    }
    println!("class\tchains\tcorrect\tshare");
    let sh = |v: [i64; 2]| v[1] as f64 / v[0].max(1) as f64;
    for (k, v) in &rows {
        println!("{k}\t{}\t{}\t{:.3}", v[0], v[1], sh(*v));
    }
    let of = |k: &str| rows.get(k).copied().unwrap_or_default();
    let (n, b) = (of("N"), of("base: 2-read default chains"));
    let pass = |x: bool| if x { "PASS" } else { "FAIL" };
    for name in ["S", "S1"] {
        let s = of(name);
        println!("{name}: B1 correct {}; B2 share {:.3} >= base 2-read {:.3}: {}; B3 >= 1.5 x N {:.3}: {}", s[1], sh(s), sh(b), pass(sh(s) >= sh(b)), 1.5 * sh(n), pass(sh(s) >= 1.5 * sh(n)));
    }
    Ok(())
}

pub fn run(a: &[String]) -> Result<()> {
    match a {
        [m, default, d, out] if m == "emit" => emit(default, d, out),
        [reference, default, d] if reference != "emit" => score(reference, default, d),
        _ => bail!("usage: annot_utils sibling-chains emit DEFAULT_GTF PROJECT_OUTDIR OUT_GTF | REFSEQ_GTF[.gz] DEFAULT_GTF PROJECT_OUTDIR"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tx(c: &str, t: &str, exons: &[(i64, i64)], attr: &str) -> String {
        let a = format!("gene_id \"g\"; transcript_id \"{t}\";{attr}");
        let mut s = format!("{c}\tP\ttranscript\t{}\t{}\t.\t+\t.\t{a}\n", exons[0].0, exons[exons.len() - 1].1);
        exons.iter().for_each(|(x, y)| s += &format!("{c}\tP\texon\t{x}\t{y}\t.\t+\t.\t{a}\n"));
        s
    }

    #[test]
    fn attributes_as_the_regular_expression_reads_them() {
        let a = attr_pairs("gene_id \"g\"; transcript_id \"t 1\"; n_primary \"1\"; n_primary \"2\"; empty \"\"; bare 3;");
        assert_eq!((a["gene_id"], a["transcript_id"], a["n_primary"], a["empty"], a.len()), ("g", "t 1", "2", "", 4));
    }

    /// one projected chain with one clean primary read is added; a chain of the default GTF and a chain with two are not
    #[test]
    fn emit_adds_the_one_read_chains_only() {
        let dir = tempfile::tempdir().unwrap();
        let p = |n: &str| dir.path().join(n).to_str().unwrap().to_string();
        let default = tx("c", "d1", &[(1, 100), (201, 300)], "");
        let n = |p: u8, t: u8, c: u8| format!(" n_primary \"{p}\"; n_tied \"{t}\"; n_clean \"{c}\";");
        let proj = tx("c", "known", &[(11, 100), (201, 290)], &n(1, 0, 1)) + &tx("c", "one", &[(1, 100), (401, 500)], &n(1, 0, 1)) + &tx("c", "two", &[(1, 100), (601, 700)], &n(2, 0, 1)) + &tx("c", "one_again", &[(1, 100), (401, 480)], &n(0, 0, 0));
        std::fs::write(p("d.gtf"), &default).unwrap();
        std::fs::write(p("projected.gtf"), &proj).unwrap();
        std::fs::write(p("base.gtf"), tx("c", "b", &[(1, 100), (201, 300)], " reads \"2\";")).unwrap();
        std::fs::write(p("ref.gtf"), tx("c", "r", &[(1, 100), (401, 900)], "")).unwrap();
        emit(&p("d.gtf"), dir.path().to_str().unwrap(), &p("out.gtf")).unwrap();
        let out = std::fs::read_to_string(p("out.gtf")).unwrap();
        let added = &out[default.len()..];
        assert!(out.starts_with(&default) && added.lines().count() == 3 && added.lines().all(|l| l.starts_with("c\tsibling\t") && l.contains("transcript_id \"one\";") && l.ends_with("n_clean \"1\"; sibling_rule \"r1628\";")), "{added}");
        score(&p("ref.gtf"), &p("d.gtf"), dir.path().to_str().unwrap()).unwrap();
    }
}

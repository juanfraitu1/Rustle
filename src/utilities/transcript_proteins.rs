//! `rustle transcript-proteins --gtf ASSEMBLY.gtf --clusters PREFIX.fam.clusters.tsv --genome GENOME.fa --out OUT
//! [--annotation ANNOTATION.gff3[.gz]] [--open-all] [--threads N]` (stage `proteins`; gffread on PATH, with an annotation also
//! orfanage and miniprot): RNA to protein continuity. Every transcript keeps its id and gets its coding region as CDS lines, its
//! protein under the same id, and the source of the reading frame. Families are read, never changed. An open frame is NOT a coding /
//! pseudogene label (row 2120).
//!
//! frame_source of a transcript, first that applies:
//!   annotated    ORFanage carries the CDS of an overlapping annotated gene onto the transcript (all transcripts);
//!   sibling      family transcripts left without one: the proteins of the family's `annotated` transcripts are aligned to the
//!                transcript (miniprot, no splicing); the best hit on the transcript's strand picks the frame, the coding region is the
//!                first ATG to the stop of the stop-to-stop window that holds most of the hit;
//!   open_frame   else the longest ATG-to-stop frame, at least RUSTLE_PROTEINS_MIN_AA (100) amino acids (--open-all: of every
//!                transcript, row 2195, not only of family transcripts);
//!   none         no such frame.
//! A transcript is in a family when it overlaps a locus of the clusters table by half of the shorter of the two.
//! Writes OUT.gtf (the assembly + CDS lines, `frame_source` on the transcript lines), OUT.faa (gffread -y), OUT.tsv.
//! shortcut: the sibling frame is one frame from the hit's window; a frameshifted copy gets the part up to its first stop.
//! shortcut: a sibling or open frame needs an ATG; a transcript cut at its 5' end gets a shorter protein or none.
use super::gtf_ptc::orf;
use anyhow::{ensure, Context, Result};
use rustle::types::IndexMap;
use rayon::prelude::*;
use rustle::genome::IndexedFasta;
use rustle::{create, env_parse, int, quoted, read_text, seq_utils::revcomp_keep_case};
use rustle::types::{HashMap, HashSet};
use std::collections::BTreeMap;
use std::io::Write;
use std::process::{Command, Stdio};

#[derive(clap::Args)]
pub struct Args {
    #[arg(long)]
    gtf: String,
    #[arg(long)]
    clusters: String,
    /// with its .fai
    #[arg(long)]
    genome: String,
    #[arg(long)]
    annotation: Option<String>,
    #[arg(long)]
    out: String,
    /// every transcript gets its open frame, not only the family transcripts
    #[arg(long)]
    open_all: bool,
    #[arg(long, default_value_t = 4)]
    threads: usize,
}

type Iv = (i64, i64);

/// A program that must succeed; its standard output, its standard error goes to ours.
pub(super) fn tool(name: &str, args: &[&str]) -> Result<String> {
    let o = Command::new(name).args(args).stderr(Stdio::inherit()).output().with_context(|| format!("run {name}"))?;
    ensure!(o.status.success(), "{name} failed ({})", o.status);
    Ok(String::from_utf8(o.stdout)?)
}

/// The records of a FASTA file: the first word of each header, its lines with `trim` taken off the end of EACH line.
pub(super) fn faa<'a>(text: &'a str, trim: &[char]) -> IndexMap<&'a str, String> {
    let (mut out, mut k) = (IndexMap::default(), "");
    for l in text.lines() {
        match l.strip_prefix('>') {
            Some(h) => {
                k = h.split_whitespace().next().unwrap_or("");
                out.entry(k).or_insert_with(String::new);
            }
            None => out.entry(k).or_insert_with(String::new).push_str(l.trim().trim_end_matches(trim)),
        }
    }
    out
}

fn translate(s: &[u8]) -> String {
    const AAS: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    let aa = |c: &[u8]| c.iter().try_fold(0, |k, b| Some(4 * k + b"TCAG".iter().position(|x| x == b)?)).map_or('X', |k| AAS[k] as char);
    s.chunks_exact(3).map(aa).collect()
}

/// The stop-to-stop windows of the three frames: (start, end, has a stop).
fn windows(s: &[u8]) -> Vec<(i64, i64, bool)> {
    let mut out = Vec::new();
    for f in 0..3 {
        let mut a = f;
        for i in (f..s.len().saturating_sub(2)).step_by(3) {
            if matches!(&s[i..i + 3], b"TAA" | b"TAG" | b"TGA") {
                out.push((a as i64, i as i64 + 3, true));
                a = i + 3;
            }
        }
        if a + 2 < s.len() {
            out.push((a as i64, (a + (s.len() - a) / 3 * 3) as i64, false));
        }
    }
    out
}

/// A protein hit at [hs, he) of the transcript -> (start, end, complete) of the frame that holds most of it.
fn sibling_orf(s: &[u8], hs: i64, he: i64) -> Option<(i64, i64, bool)> {
    let held = |a: i64, b: i64| if (a - hs).rem_euclid(3) == 0 { he.min(b) - hs.max(a) } else { 0 };
    let (ov, a, b, stop) = windows(s).into_iter().map(|(a, b, st)| (held(a, b), a, b, st)).max()?;
    let i = (a..b - 2).step_by(3).find(|&i| &s[i as usize..i as usize + 3] == b"ATG")?;
    (ov > 0 && i < he).then_some((i, b, stop))
}

/// The longest complete ATG-to-stop frame.
fn open_orf(s: &[u8], min_aa: usize) -> Option<(i64, i64, bool)> {
    let (n, e) = orf(s);
    (n > 0 && n / 3 > min_aa).then_some(((e - n) as i64, e as i64, true))
}

/// An interval of the transcript as pieces of the genome.
fn to_genome(exons: &[Iv], strand: &str, (mut a, mut b): Iv) -> Vec<Iv> {
    if strand == "-" {
        let len: i64 = exons.iter().map(|(s, e)| e - s).sum();
        (a, b) = (len - b, len - a);
    }
    let (mut out, mut k, mut ex) = (Vec::new(), 0, exons.to_vec());
    ex.sort_unstable();
    for (s, e) in ex {
        let (lo, hi) = (a.max(k), b.min(k + e - s));
        if lo < hi {
            out.push((s + lo - k, s + hi - k));
        }
        k += e - s;
    }
    out
}

struct Tx<'a> {
    chrom: &'a str,
    strand: &'a str,
    ex: Vec<Iv>,
    cds: Vec<Iv>,
    template: &'a str,
    source: &'static str,
    /// family, locus
    fam: Option<(&'a str, String)>,
    complete: &'static str,
}

/// The assembly with ORFanage's CDS lines (it reads plain text only: a .gz annotation is unpacked for the call).
fn orfanage(a: &Args, ann: &str, out: &str) -> Result<()> {
    let mut plain = ann.to_string();
    if ann.ends_with(".gz") {
        // the plain copy (1-2 GB) goes to the node's $TMPDIR when there is one, else beside the output
        plain = match std::env::var("TMPDIR") {
            Ok(d) if std::path::Path::new(&d).is_dir() => format!("{d}/{}.{}.annotation.gff3", a.out.rsplit('/').next().unwrap_or(""), std::process::id()),
            _ => format!("{}.annotation.gff3", a.out),
        };
        std::io::copy(&mut rustle::open_text(ann)?, &mut create(&plain)?).with_context(|| format!("unpack {ann}"))?;
    }
    let r = tool("orfanage", &["--reference", &a.genome, "--query", &a.gtf, "--output", out, "--cleanq", "--threads", &a.threads.to_string(), &plain]);
    if plain != ann {
        std::fs::remove_file(&plain)?;
    }
    r.map(|_| ())
}

pub fn run(a: Args) -> Result<()> {
    let min_aa = env_parse("RUSTLE_PROTEINS_MIN_AA", 100); // row 2232
    let carried = format!("{}.orfanage.gtf", a.out);
    if let Some(ann) = &a.annotation {
        orfanage(&a, ann, &carried)?;
    }
    let clusters = read_text(&a.clusters)?;
    let mut loci: HashMap<&str, Vec<(i64, i64, &str)>> = HashMap::default();
    for l in clusters.lines() {
        let x: Vec<&str> = l.split('\t').collect();
        if x[0] != "cluster_id" {
            ensure!(x.len() > 7, "{}: short row {l:?}", a.clusters);
            loci.entry(x[5]).or_default().push((int(x[6])?, int(x[7])?, x[0]));
        }
    }
    let family = |c: &str, s: i64, e: i64| {
        let held = |&&(lo, hi, _): &&(i64, i64, &str)| lo < e && s < hi && 2 * (e.min(hi) - s.max(lo)) >= (e - s).min(hi - lo);
        loci.get(c)?.iter().find(held).map(|&(lo, hi, k)| (k, format!("{c}:{lo}-{hi}")))
    };
    // without an annotation the assembly is read as it is (row 2173)
    let text = read_text(if a.annotation.is_some() { &carried } else { &a.gtf })?;
    let mut lines: Vec<(Vec<&str>, &str)> = Vec::new();
    let mut txs: IndexMap<&str, Tx> = IndexMap::default();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let t = quoted(f[8], "transcript_id \"").with_context(|| format!("no transcript_id: {l}"))?;
        let r = txs.entry(t).or_insert_with(|| Tx { chrom: f[0], strand: f[6], ex: vec![], cds: vec![], template: "-", source: "none", fam: None, complete: "" });
        let iv = || -> Result<Iv> { Ok((int(f[3])? - 1, int(f[4])?)) };
        match f[2] {
            "transcript" => {
                let (s, e) = iv()?;
                r.fam = family(f[0], s, e);
                r.template = quoted(f[8], "orfanage_template \"").unwrap_or("-");
            }
            "exon" => r.ex.push(iv()?),
            "CDS" => {
                r.cds.push(iv()?);
                r.source = "annotated";
            }
            _ => {}
        }
        lines.push((f, t));
    }
    let genome = IndexedFasta::open(&a.genome).with_context(|| format!("open {} (+ .fai)", a.genome))?;
    let rna = |r: &Tx, iv: &[Iv]| -> Result<Vec<u8>> {
        let (mut iv, mut s) = (iv.to_vec(), Vec::new());
        iv.sort_unstable();
        for (x, y) in iv {
            s.extend(genome.fetch(r.chrom, x, y).with_context(|| format!("contig {} is not in {}", r.chrom, a.genome))?);
        }
        s.make_ascii_uppercase();
        Ok(if r.strand == "-" { revcomp_keep_case(&s) } else { s })
    };
    // the family's annotated proteins, identical ones once, and the transcripts still without a frame
    let mut prot: IndexMap<String, Vec<&str>> = IndexMap::default();
    for (&t, r) in txs.iter().filter(|(_, r)| r.fam.is_some() && r.source == "annotated") {
        prot.entry(translate(&rna(r, &r.cds)?).trim_end_matches('*').to_string()).or_default().push(t);
    }
    let fam = |t: &str| txs[t].fam.as_ref().map(|f| f.0);
    let fams: HashSet<_> = prot.values().flatten().map(|t| fam(t)).collect();
    let open: Vec<&str> = txs.iter().filter(|(_, r)| (r.fam.is_some() || a.open_all) && r.source == "none" && matches!(r.strand, "" | "+" | "-")).map(|(&t, _)| t).collect();
    let pool = rustle::pool(a.threads)?;
    let gap: Vec<Vec<u8>> = pool.install(|| open.par_iter().map(|t| rna(&txs[t], &txs[t].ex)).collect::<Result<_>>())?;
    let mut hit: HashMap<&str, (i64, &str, i64, i64)> = HashMap::default(); // transcript -> score, sibling, start, end
    let targets: String = open.iter().zip(&gap).filter(|(t, _)| fam(t).is_some() && fams.contains(&fam(t))).map(|(t, s)| format!(">{t}\n{}\n", String::from_utf8_lossy(s))).collect();
    if !targets.is_empty() {
        let (sib, gfa) = (format!("{}.sib.faa", a.out), format!("{}.gap.fa", a.out));
        std::fs::write(&sib, prot.keys().enumerate().map(|(i, p)| format!(">p{i}\n{p}\n")).collect::<String>())?;
        std::fs::write(&gfa, targets)?;
        let paf = tool("miniprot", &["-S", "-t", &a.threads.to_string(), "--outs=0.5", "--outn=1000", "-N", "1000", &gfa, &sib]);
        std::fs::remove_file(&sib)?;
        std::fs::remove_file(&gfa)?;
        for l in paf?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() > 8, "miniprot: short line {l:?}");
            if f[4] != "+" {
                continue;
            }
            let (t, _) = txs.get_key_value(f[5]).with_context(|| format!("miniprot: unknown transcript {}", f[5]))?;
            let score = int(f.iter().skip(12).find_map(|x| x.strip_prefix("ms:i:")).with_context(|| format!("miniprot: no ms:i: in {l:?}"))?)?;
            let sibling = prot[int(&f[0][1..])? as usize].iter().find(|s| fam(s) == fam(t));
            if let Some(s) = sibling.filter(|_| hit.get(t).is_none_or(|h| score > h.0)) {
                hit.insert(t, (score, s, int(f[7])?, int(f[8])?));
            }
        }
    }
    let frames: Vec<_> = pool.install(|| {
        let one = |(t, s): (&&str, &Vec<u8>)| {
            let sib = hit.get(t).and_then(|h| Some((sibling_orf(s, h.2, h.3)?, "sibling", h.1)));
            sib.or_else(|| Some((open_orf(s, min_aa)?, "open_frame", "")))
        };
        open.par_iter().zip(&gap).map(one).collect()
    });
    let mut new = String::new();
    for (t, frame) in open.iter().zip(frames) {
        let Some(((s, e, stop), source, sibling)) = frame else { continue };
        let r = &mut txs[t];
        (r.source, r.complete) = (source, if stop { "true" } else { "false" });
        if source == "sibling" {
            r.template = sibling;
        }
        r.cds = to_genome(&r.ex, r.strand, (s, e - if stop { 3 } else { 0 })); // CDS lines without the stop, as ORFanage
        for (x, y) in &r.cds {
            new += &format!("{}\trustle\tCDS\t{}\t{y}\t.\t{}\t.\ttranscript_id \"{t}\";\n", r.chrom, x + 1, r.strand);
        }
    }
    let (gtf, tmp, prots) = (format!("{}.gtf", a.out), format!("{}.gtf.tmp", a.out), format!("{}.faa", a.out));
    let mut w = create(&tmp)?;
    for (f, t) in &lines {
        if f[2] == "transcript" {
            let tail: String = f[9..].iter().map(|x| format!("\t{x}")).collect();
            writeln!(w, "{}\t{} frame_source \"{}\";{tail}", f[..8].join("\t"), f[8].trim_end(), txs[t].source)?;
        } else {
            writeln!(w, "{}", f.join("\t"))?;
        }
    }
    w.write_all(new.as_bytes())?;
    w.flush()?;
    std::fs::rename(&tmp, &gtf)?;
    if a.annotation.is_some() {
        std::fs::remove_file(&carried)?;
    }
    tool("gffread", &[&gtf, "-g", &a.genome, "-y", &prots])?;
    let text = read_text(&prots)?;
    let plen: HashMap<&str, usize> = faa(&text, &['.', '*']).into_iter().map(|(k, s)| (k, s.len())).collect();
    let mut count: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    let mut table = String::from("transcript\tfamily\tlocus\tframe_source\ttemplate\tprotein_aa\ttemplate_aa\tcomplete\n");
    for (t, r) in &txs {
        *count.entry((if r.fam.is_some() { "in a family" } else { "outside a family" }, r.source)).or_default() += 1;
        let Some((family, locus)) = &r.fam else { continue };
        let sib = plen.get(r.template).filter(|_| r.source == "sibling").map_or(String::new(), |n| n.to_string());
        table += &format!("{t}\t{family}\t{locus}\t{}\t{}\t{}\t{sib}\t{}\n", r.source, r.template, plen.get(t).unwrap_or(&0), r.complete);
    }
    rustle::put_file(&format!("{}.tsv", a.out), &table)?;
    for ((place, source), n) in count {
        println!("{place:18} {source:12} {n}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frames_and_coordinates() {
        let s = b"CCATGGCTGAAAAGTAAG"; // frame 2: M A E K *
        assert_eq!(translate(b"ATGGCTGAAAAGTAANNNA"), "MAEK*X");
        assert_eq!(sibling_orf(s, 5, 14), Some((2, 17, true)));
        assert_eq!(sibling_orf(s, 6, 15), None, "a hit in another frame finds no ATG before its end");
        assert_eq!(to_genome(&[(100, 110), (200, 208)], "+", (2, 17)), [(102, 110), (200, 207)]);
        assert_eq!(to_genome(&[(200, 208), (100, 110)], "-", (1, 16)), [(102, 110), (200, 207)]);
        assert_eq!(open_orf(s, 3), Some((2, 17, true)));
        assert_eq!((open_orf(b"CCATGGCTGAAAAG", 3), open_orf(s, 5)), (None, None), "no stop; shorter than the floor");
    }

    /// open_orf against its definition: the first longest ATG..stop over the stop-to-stop windows
    #[test]
    fn the_open_frame_is_the_longest_of_the_windows() {
        let mut x = 7u64;
        for n in 0..3000 {
            let s: Vec<u8> = (0..n % 90).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 33) as usize % 4] }).collect();
            let mut best: Option<(i64, i64, bool)> = None;
            for (a, b, _) in windows(&s).into_iter().filter(|w| w.2) {
                if let Some(i) = (a..b - 2).step_by(3).find(|&i| &s[i as usize..i as usize + 3] == b"ATG") {
                    if (b - i) / 3 > 3 && best.is_none_or(|o| b - i > o.1 - o.0) {
                        best = Some((i, b, true));
                    }
                }
            }
            assert_eq!(open_orf(&s, 3), best, "{}", String::from_utf8_lossy(&s));
        }
    }

    #[test]
    fn protein_lines_lose_their_stops_line_by_line() {
        let f = faa(">a b\nMK.\nLL*\n>c\n>a\nQ\n", &['.', '*']);
        assert_eq!(f.into_iter().collect::<Vec<_>>(), [("a", "MKLLQ".to_string()), ("c", String::new())]);
    }
}

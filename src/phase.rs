//! copy_phasing — `bench/missing_graph/missing_port.py run` in Rust, byte-identical products (plan
//! docs/superpowers/plans/2026-10-24-missing_port-rust.md; the algorithm is documented in `rustle::copy_phasing` and in the Python).
//!
//! usage: copy_phasing run --bam B --copies COPIES.tsv --genome G.fa --net net_reads.tsv --out PREFIX [--families F1,F2]
//!        [--slot-order divergence|support] [--isocon PREFIX] [--clusterer cc|lp] [--coverage] [--semi] [--anchor] [--one-site]
//!        [--guard] [--prefer] [--no-reconstruct] [--no-clipping] [--correct] [--no-structure] [--v5-clique] [--absorb]
//!        [--tie-structure | --tie-ms W] [--certify-all-records] [--isocon-rule no-pile|via-b] [--dump PATH] [--threads N]
//! `--threads` (default 4) never changes a product. Exit status 2: a usage error.

use anyhow::{bail, Context, Result};
use rustle::copy_phasing::pile::{pile_records, Bam};
use rustle::genome::IndexedFasta;
use rustle::copy_phasing::{Clusterer, Copy, Params, ReadId, SlotOrder, TieWindow};
use std::collections::{BTreeMap, BTreeSet, HashMap};

const USAGE: &str = "usage: copy_phasing run --bam B --copies COPIES.tsv --genome G.fa --net net_reads.tsv --out PREFIX [--families F1,F2] \
[--slot-order divergence|support] [--isocon PREFIX] [--clusterer cc|lp] [--coverage] [--semi] [--anchor] [--one-site] [--guard] \
[--prefer] [--no-reconstruct] [--no-clipping] [--correct] [--no-structure] [--v5-clique] [--absorb] [--tie-structure | --tie-ms W] [--certify-all-records] \
[--isocon-rule no-pile|via-b] [--dump PATH] [--threads N]";

#[derive(Debug)]
struct Args {
    bam: String,
    copies: String,
    genome: String,
    net: String,
    out: String,
    families: Option<BTreeSet<String>>,
    isocon: Option<String>,
    isocon_via_b: bool,
    dump: Option<String>,
    threads: usize,
    params: Params,
}

pub fn main(argv: Vec<String>) {
    let raw: Vec<String> = argv[1..].to_vec();
    match parse_args(&raw).and_then(|a| run(&a)) {
        Ok(()) => {}
        Err(e) if e.to_string().starts_with("usage") || e.to_string().starts_with("copy_phasing: ") => {
            eprintln!("{e}");
            std::process::exit(2);
        }
        Err(e) => {
            eprintln!("copy_phasing: {e:#}");
            std::process::exit(1);
        }
    }
}

fn parse_args(raw: &[String]) -> Result<Args> {
    if raw.first().map(String::as_str) != Some("run") {
        bail!("{USAGE}");
    }
    let mut kv: BTreeMap<&str, String> = BTreeMap::new();
    let mut p = Params::default();
    let mut it = raw[1..].iter();
    while let Some(a) = it.next() {
        let (flag, inline) = match a.split_once('=') {
            Some((f, v)) if f.starts_with("--") => (f, Some(v.to_string())),
            _ => (a.as_str(), None),
        };
        match flag {
            "--coverage" => p.coverage = true,
            "--semi" => p.semi = true,
            "--anchor" => p.anchor = true,
            "--one-site" => p.one_site = true,
            "--guard" => p.guard = true,
            "--prefer" => p.prefer = true,
            "--no-reconstruct" => p.reconstruct = false,
            "--no-clipping" => p.clipping = false,
            "--correct" => p.correct = true,
            "--no-structure" => p.structure = false,
            "--v5-clique" => p.floor_first = false,
            "--absorb" => p.absorb = true,
            "--tie-structure" => p.window = TieWindow::Structure,
            "--certify-all-records" => p.certify_all = true,
            "--bam" | "--copies" | "--genome" | "--net" | "--out" | "--families" | "--slot-order" | "--isocon" | "--clusterer"
            | "--isocon-rule" | "--dump" | "--threads" | "--tie-ms" => {
                let v = match inline {
                    Some(v) => v,
                    None => it.next().cloned().with_context(|| format!("copy_phasing: {flag} needs a value\n{USAGE}"))?,
                };
                kv.insert(flag, v);
            }
            "-h" | "--help" => bail!("{USAGE}"),
            _ => bail!("copy_phasing: unknown argument {a:?}\n{USAGE}"),
        }
    }
    let need = |k: &str| kv.get(k).cloned().with_context(|| format!("copy_phasing: {k} is required\n{USAGE}"));
    if let Some(w) = kv.get("--tie-ms") {
        // --tie-ms takes precedence over --tie-structure, as in missing_port.py
        p.window = TieWindow::Ms(w.parse().with_context(|| format!("copy_phasing: --tie-ms {w:?} (an integer ms margin)\n{USAGE}"))?);
    }
    p.clusterer = match kv.get("--clusterer").map(String::as_str) {
        None | Some("cc") => Clusterer::Cc,
        Some("lp") => Clusterer::Lp,
        Some(v) => bail!("copy_phasing: --clusterer {v:?} (cc or lp)\n{USAGE}"),
    };
    p.slot_order = match kv.get("--slot-order").map(String::as_str) {
        None | Some("divergence") => SlotOrder::Divergence,
        Some("support") => SlotOrder::Support,
        Some(v) => bail!("copy_phasing: --slot-order {v:?} (divergence or support)\n{USAGE}"),
    };
    let isocon_via_b = match kv.get("--isocon-rule").map(String::as_str) {
        None | Some("no-pile") => false,
        Some("via-b") => true,
        Some(v) => bail!("copy_phasing: --isocon-rule {v:?} (no-pile or via-b)\n{USAGE}"),
    };
    let threads = match kv.get("--threads") {
        None => 4,
        Some(v) => v.parse::<usize>().ok().filter(|&n| n > 0).with_context(|| format!("copy_phasing: --threads {v:?}\n{USAGE}"))?,
    };
    Ok(Args {
        bam: need("--bam")?,
        copies: need("--copies")?,
        genome: need("--genome")?,
        net: need("--net")?,
        out: need("--out")?,
        families: kv.get("--families").filter(|v| !v.is_empty()).map(|v| v.split(',').map(str::to_string).collect()),
        isocon: kv.get("--isocon").filter(|v| !v.is_empty()).cloned(),
        isocon_via_b,
        dump: kv.get("--dump").filter(|v| !v.is_empty()).cloned(),
        threads,
        params: p,
    })
}

/// Rows of a TSV with a header, as {column: value}.
fn tsv(path: &str) -> Result<Vec<BTreeMap<String, String>>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {path}"))?;
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    Ok(lines
        .filter(|l| !l.is_empty())
        .map(|l| head.iter().zip(l.split('\t')).map(|(h, v)| (h.to_string(), v.to_string())).collect())
        .collect())
}

/// `load_copies`: {family: [copy]} in file order; a copy spans its first sorted exon's start to its last sorted exon's end.
fn load_copies(path: &str) -> Result<BTreeMap<String, Vec<Copy>>> {
    let mut by_fam: BTreeMap<String, Vec<Copy>> = BTreeMap::new();
    for r in tsv(path)? {
        let mut blocks: Vec<(i64, i64)> = Vec::new();
        for b in r["exons"].split(',').filter(|b| !b.is_empty()) {
            let (s, e) = b.split_once('-').with_context(|| format!("{path}: exon {b:?}"))?;
            blocks.push((s.parse()?, e.parse()?));
        }
        blocks.sort();
        let (start, end) = (blocks[0].0, blocks[blocks.len() - 1].1);
        by_fam.entry(r["family_id"].clone()).or_default().push(Copy {
            tid: r["tid"].clone(),
            chrom: r["chrom"].clone(),
            start,
            end,
        });
    }
    Ok(by_fam)
}

/// `load_net`: ({family: used reads}, {family: rows}) of the families asked for.
#[allow(clippy::type_complexity)]
fn load_net(path: &str, families: &Option<BTreeSet<String>>) -> Result<(BTreeMap<String, BTreeSet<String>>, BTreeMap<String, usize>)> {
    let (mut net, mut n_net): (BTreeMap<String, BTreeSet<String>>, BTreeMap<String, usize>) = Default::default();
    for r in tsv(path)? {
        let f = &r["family"];
        if families.as_ref().is_some_and(|fs| !fs.contains(f)) {
            continue;
        }
        *n_net.entry(f.clone()).or_default() += 1;
        if r["used"] == "1" {
            net.entry(f.clone()).or_default().insert(r["read"].clone());
        }
    }
    Ok((net, n_net))
}

fn run(a: &Args) -> Result<()> {
    use rustle::copy_phasing::family::{isocon_keep, isocon_side, run_family};
    use rustle::copy_phasing::pyjson::{dict_repr, fmt3, Json};
    use rustle::copy_phasing::slots::landing_loci;
    use rustle::copy_phasing::{AS_TIE, MIN_SUPPORT};
    use std::io::Write;
    let by_fam = load_copies(&a.copies)?;
    let (net, n_net) = load_net(&a.net, &a.families)?;
    // a family asked for that neither the net nor the copy table holds (a typo) used to give headers only and exit 0
    if let Some(fs) = &a.families {
        let missing: Vec<&String> = fs.iter().filter(|f| !n_net.contains_key(*f) && !by_fam.contains_key(*f)).collect();
        anyhow::ensure!(missing.is_empty(), "--families: {missing:?} in neither {} nor {}", a.net, a.copies);
    }
    // the run's read table: every used net read, sorted, so ReadId order = name order
    let table: Vec<String> = net.values().flatten().cloned().collect::<BTreeSet<_>>().into_iter().collect();
    let names: HashMap<Vec<u8>, ReadId> = table.iter().enumerate().map(|(i, n)| (n.as_bytes().to_vec(), i as ReadId)).collect();
    // cheap input checks before the whole-BAM pass and before any product is truncated
    if let Some(f) = net.keys().find(|f| !by_fam.contains_key(*f)) {
        anyhow::bail!("family {f} is in --net but not in --copies (tables from different runs?)");
    }
    let genome = IndexedFasta::open(&a.genome).with_context(|| format!("opening --genome {} (and its .fai)", a.genome))?;
    for c in net.keys().filter_map(|f| by_fam.get(f)).flatten() {
        // a missing contig used to become an empty sequence: divergence 0.0, or an index panic under --semi
        anyhow::ensure!(genome.contig_length(&c.chrom).is_some(), "copy {} is on {}, which --genome {} lacks", c.tid, c.chrom, a.genome);
    }
    let iso = match &a.isocon {
        Some(prefix) => isocon_side(prefix, &a.net)?,
        None => BTreeMap::new(),
    };
    let bam = Bam::open(&a.bam)?;
    let (prim, records) = bam.read_primaries(&names)?;
    let out_dir = std::path::Path::new(&a.out).parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(std::path::Path::new("."));
    let tmp = out_dir.join(format!(".copy_phasing.{}", std::process::id()));
    std::fs::create_dir_all(&tmp).with_context(|| format!("creating {}", tmp.display()))?;
    // removed on every way out: a failed family used to leave it, under a pid no rerun cleans (speed audit 2026-12-07)
    struct RmDir(std::path::PathBuf);
    impl Drop for RmDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let _rm_tmp = RmDir(tmp.clone());
    let open = |suffix: &str| -> Result<std::io::BufWriter<std::fs::File>> {
        let path = format!("{}.{suffix}", a.out);
        Ok(std::io::BufWriter::new(std::fs::File::create(&path).with_context(|| format!("creating {path}"))?))
    };
    let (mut ct, mut cf, mut cl, mut rd, mut ft) = (open("candidates.tsv")?, open("contigs.fa")?, open("clusters.tsv")?, open("reads.tsv")?, open("families.tsv")?);
    let (mut lh, mut lf, mut lo, mut copies_f) = (open("putative.tsv")?, open("putative.fa")?, open("loci.tsv")?, open("copies.tsv")?);
    let mut dump_fh = match &a.dump {
        Some(d) => Some(std::io::BufWriter::new(std::fs::File::create(d).with_context(|| format!("creating {d}"))?)),
        None => None,
    };
    writeln!(ct, "family\tcandidate\tn_clusters\tn_reads\tflagged\tunion_len\tnearest_locus\td\tn_net\tn_used")?;
    writeln!(cl, "family\tcluster\tcandidate\tn_reads\tconsensus_len\tfate\tlinked_to\td")?;
    writeln!(rd, "read\tfamily\tcluster")?;
    writeln!(ft, "family\tn_net\tn_used\tpiles\tpile_reads\tclusters\tconflicting\thaplotypes\tcertified")?;
    writeln!(lh, "family\tcandidate\tcopy\tn_reads\tmulti\tother_holders_multi\tconsensus_len")?;
    writeln!(lo, "family\tlocus\tn_reads\tnear_best\tweaker_only")?;
    writeln!(copies_f, "family\tread\tassigned\tn_piles")?;
    let nm = |r: ReadId| table[r as usize].as_str();
    let dumping = dump_fh.is_some();
    // one family's products as text (families run in parallel; the text is written in family order)
    let family_text = |fam: &String, reads: &BTreeSet<String>| -> Result<[String; 11]> {
        use std::fmt::Write as _;
        let mut t: [String; 11] = Default::default(); // ct cf cl rd ft lh lf lo placed dump log
        let ids: BTreeSet<ReadId> = reads.iter().map(|r| names[r.as_bytes()]).collect();
        // a --net family the --copies table lacks used to run with no copies and write an all-zero row
        let copies = by_fam
            .get(fam)
            .with_context(|| format!("family {fam} is in --net but not in --copies (tables from different runs?)"))?;
        let piles = pile_records(&bam, copies, &ids, &prim, &names, a.params.window)?;
        let ftmp = tmp.join(fam.replace('/', "_"));
        std::fs::create_dir_all(&ftmp)?;
        let out = run_family(fam, copies, &piles, &prim, &genome, &a.params, &ftmp, dumping.then_some(&table[..]), &records)?;
        let _ = std::fs::remove_dir_all(&ftmp);
        let mut placed: Vec<(&str, &str, usize)> = out.placed.iter().map(|(r, c, k)| (nm(*r), c.as_str(), *k)).collect();
        placed.sort();
        for (r, c, k) in placed {
            writeln!(t[8], "{fam}\t{r}\t{c}\t{k}")?;
        }
        for (k, (x, rs, seq, mi, mc)) in out.looks.iter().enumerate() {
            let mc: Vec<String> = mc.iter().map(|v| fmt3(*v)).collect();
            writeln!(t[5], "{fam}\tputative_{fam}_{k}\t{x}\t{}\t{}\t{}\t{}", rs.len(), fmt3(*mi), mc.join(","), seq.len())?;
            writeln!(t[6], ">putative_{fam}_{k}\n{}", String::from_utf8_lossy(seq))?;
        }
        let mut recs = Vec::new();
        for &n in &ids {
            let rs = records.get(&n).map_or(&[][..], |v| &v[..]);
            match a.params.window {
                // the default window anchors on the best AS over the read's summarised records (as before the windows were flags)
                TieWindow::BestAs => {
                    if let Some(b) = rs.iter().map(|x| x.3).max() {
                        recs.extend(rs.iter().map(|(ch, s0, e0, asc, _, _, _)| (ch.to_string(), *s0, *e0, n, *asc >= b - AS_TIE)));
                    }
                }
                w => {
                    let pr = prim.get(&n);
                    recs.extend(rs.iter().map(|(ch, s0, e0, asc, _, ni, ms)| (ch.to_string(), *s0, *e0, n, pr.is_some_and(|p| p.near(*asc, *ni, *ms, w)))));
                }
            }
        }
        let spans: Vec<(String, i64, i64)> = copies.iter().map(|c| (c.chrom.clone(), c.start, c.end)).collect();
        for (ch, s0, e0, nr, nb, so) in landing_loci(&recs, &spans, MIN_SUPPORT) {
            writeln!(t[7], "{fam}\t{ch}:{s0}-{e0}\t{nr}\t{nb}\t{so}")?;
        }
        let piled: BTreeSet<String> = out.piled.iter().map(|&r| nm(r).to_string()).collect();
        let side: Vec<(&String, &BTreeSet<String>, &Vec<u8>)> = iso
            .get(fam)
            .map_or(&[][..], |v| &v[..])
            .iter()
            .filter(|(_, rs, _, vb)| isocon_keep(rs, *vb, &piled, a.isocon_via_b))
            .map(|(c, rs, seq, _)| (c, rs, seq))
            .collect();
        if let Some(mut d) = out.dump {
            d.push((
                "isocon".into(),
                Json::List(
                    side.iter()
                        .map(|(c, rs, _)| Json::Obj(vec![("candidate".into(), Json::str((*c).clone())), ("reads".into(), Json::List(rs.iter().map(|r| Json::str(r.clone())).collect()))]))
                        .collect(),
                ),
            ));
            writeln!(t[9], "{}", Json::Obj(d).dumps())?;
        }
        let mut certified: Vec<(String, BTreeSet<String>, &[u8])> =
            out.certified.iter().map(|(h, rs, seq)| (h.clone(), rs.iter().map(|&r| nm(r).to_string()).collect(), &seq[..])).collect();
        certified.extend(side.iter().map(|(c, rs, seq)| (format!("isocon:{c}"), (*rs).clone(), &seq[..])));
        let (s0, s1, s2) = out.per_copy.values().fold((0, 0, 0), |t, v| (t.0 + v.0, t.1 + v.1, t.2 + v.2));
        writeln!(t[4], "{fam}\t{}\t{}\t{}\t{s0}\t{s1}\t{s2}\t{}\t{}", n_net[fam], reads.len(), out.per_copy.len(), out.n_h, certified.len())?;
        for (k, (home, rs, seq)) in certified.iter().enumerate() {
            let cand = format!("cand_{fam}_{k}");
            writeln!(t[0], "{fam}\t{cand}\t1\t{}\t1\t{}\t{home}\tNA\t{}\t{}", rs.len(), seq.len(), n_net[fam], reads.len())?;
            writeln!(t[1], ">{cand}\n{}", String::from_utf8_lossy(seq))?;
            writeln!(t[2], "{fam}\t{fam}:h{k}\t{cand}\t{}\t{}\tnew_copy\t-\tNA", rs.len(), seq.len())?;
            for r in rs {
                writeln!(t[3], "{r}\t{fam}\t{fam}:h{k}")?;
            }
        }
        writeln!(
            t[10],
            "[copy_phasing] {fam}: reads {}, piles {}, haplotypes {} {}, certified {}, putative {}",
            reads.len(),
            out.per_copy.len(),
            out.n_h,
            dict_repr(&out.why),
            certified.len(),
            out.looks.len()
        )?;
        Ok(t)
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(a.threads).build()?;
    let fams: Vec<(&String, &BTreeSet<String>)> = net.iter().collect();
    let texts: Vec<[String; 11]> = pool.install(|| {
        use rayon::prelude::*;
        fams.par_iter().map(|(f, r)| family_text(f, r).with_context(|| format!("family {f}"))).collect::<Result<Vec<_>>>()
    })?;
    for t in &texts {
        for (w, x) in [&mut ct, &mut cf, &mut cl, &mut rd, &mut ft, &mut lh, &mut lf, &mut lo, &mut copies_f].into_iter().zip(t.iter()) {
            w.write_all(x.as_bytes())?;
        }
        if let Some(fh) = dump_fh.as_mut() {
            fh.write_all(t[9].as_bytes())?;
        }
        eprint!("{}", t[10]);
    }
    for w in [&mut ct, &mut cf, &mut cl, &mut rd, &mut ft, &mut lh, &mut lf, &mut lo, &mut copies_f] {
        w.flush()?;
    }
    if let Some(fh) = dump_fh.as_mut() {
        fh.flush()?;
    }
    let _ = std::fs::remove_dir_all(&tmp);
    Ok(())
}

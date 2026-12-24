//! `rustle partial-copies` (stage `partialcopies`): partial copies of named genes located from the genes' own reads, and which
//! of them are exons of other transcripts. -> PREFIX.partialcopies.tsv (one row per place), PREFIX.partialcopies.summary.tsv
//! (one row per gene).
//!
//! Whole reads of a gene are aligned again with minimap2 -s 0 -p 0.001 -N 10000. The -s 0 matters: when a read has two places
//! within 10 % of each other, minimap2 re-scores its hits with a mismatch penalty of up to 25 and drops those under -s, which
//! removes diverged partial copies of duplicated genes at any -p (register 2616). Rules and bars: registers 2614, 2616, 2617.
//!
//! place      blocks covered by >= 3 reads of the gene, joined within 10 kb, held by >= 3 and >= 10 % of the reads used
//! left out   repeats (no block with >= 100 bp in a row that is not soft-masked) and read-through (within 10 kb of the gene, or
//!            one alignment over both)
//! exon       >= 3 primaries of the whole sample (MAPQ >= 20, same strand, >= 50 bp in the blocks at >= 0.99 identity), half of
//!            them splicing within 5 bp of one block edge
//! background the exon rule on the same blocks moved by 20 and 50 kb to either side
//! A place is homologous sequence, not proof of a gene; `exon` says the piece is spliced into a transcript there, not what it does.
use super::{fetch, rc, Iv};
use crate::annot_utils::expansions::{overlap, read_annot, Gene};
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use rustle::{int, merge_ivs};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

const READS: usize = 100;
const MIN_READS: usize = 3;
const SHARE: f64 = 0.10;
const GAP: i64 = 10000;
const MIN_BP: i64 = 50;
const PLAIN: usize = 100;
const SHIFTS: [i64; 4] = [-50000, -20000, 20000, 50000];

#[derive(clap::Args)]
pub struct Args {
    /// the sample, minimap2 --eqx, indexed
    #[arg(long)]
    bam: String,
    /// soft-masked genome with its .fai
    #[arg(long)]
    fasta: String,
    /// GFF3 or GTF with gene records
    #[arg(long)]
    annot: String,
    /// comma list of gene names
    #[arg(long)]
    genes: String,
    #[arg(long, value_name = "PREFIX")]
    out: String,
    /// minimap2 splice index of the genome (.mmi)
    #[arg(long)]
    index: Option<String>,
    #[arg(long, default_value_t = 8)]
    threads: usize,
}

/// regions covered by at least MIN_READS of the blocks (one merged list per read, concatenated)
fn deep(blocks: impl Iterator<Item = Iv>) -> Vec<Iv> {
    let mut ev: Vec<(i64, i32)> = blocks.flat_map(|(s, e)| [(s, 1), (e, -1)]).collect();
    ev.sort_unstable();
    let (k, mut d, mut a, mut out) = (MIN_READS as i32, 0, 0, Vec::new());
    for (x, v) in ev {
        let was = d;
        d += v;
        if was < k && k <= d {
            a = x;
        } else if d < k && k <= was && x > a {
            out.push((a, x));
        }
    }
    merge_ivs(out)
}

/// longest run of bases that are not soft-masked
fn plain(seq: &[u8]) -> usize {
    seq.split(u8::is_ascii_lowercase).map(<[u8]>::len).max().unwrap_or(0)
}

/// regions joined where at most GAP lies between them
fn group(regions: Vec<Iv>) -> Vec<Vec<Iv>> {
    let mut out: Vec<Vec<Iv>> = Vec::new();
    for r in regions {
        match out.last_mut() {
            Some(g) if r.0 <= g[g.len() - 1].1 + GAP => g.push(r),
            _ => out.push(vec![r]),
        }
    }
    out
}

/// primaries with at least half of their aligned bases in the gene -> (READS of them by md5 of the name: name, sequence as
/// sequenced; how many there are)
fn own_reads(bam: &str, g: &Gene) -> Result<(Vec<(Vec<u8>, Vec<u8>)>, usize)> {
    let mut got: HashMap<Vec<u8>, Vec<u8>> = HashMap::new();
    fetch(bam, &g.contig, g.s, g.e, |r, start| {
        let fl = r.flags();
        if !fl.is_secondary() && !fl.is_supplementary() && !r.sequence().is_empty() {
            let (mut p, mut all, mut inside) = (start, 0, 0);
            for op in r.cigar().iter() {
                let op = op?;
                let n = op.len() as i64;
                match op.kind() {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        all += n;
                        inside += overlap(&[(g.s, g.e)], p, p + n);
                        p += n;
                    }
                    Kind::Deletion | Kind::Skip => p += n,
                    _ => {}
                }
            }
            if 2 * inside >= all {
                let s: Vec<u8> = r.sequence().iter().collect();
                got.insert(r.name().map_or(vec![], |n| n.to_vec()), if fl.is_reverse_complemented() { rc(&s) } else { s });
            }
        }
        Ok(())
    })?;
    let n = got.len();
    let mut v: Vec<_> = got.into_iter().collect();
    v.sort_by_cached_key(|x| super::hap::collect::md5(&x.0));
    v.truncate(READS);
    Ok((v, n))
}

/// one alignment of a gene's read
struct Hit {
    contig: String,
    read: String,
    rev: bool,
    blocks: Vec<Iv>,
}

#[derive(Debug)]
struct Place {
    contig: String,
    start: i64,
    end: i64,
    blocks: Vec<Iv>,
    reads: usize,
    rev: bool,
    through: bool,
    repeat: bool,
}

/// the alignments of one gene's reads (n used) -> places outside the gene
fn places(hits: &[Hit], g: &Gene, n: usize) -> Vec<Place> {
    let (mut by, mut over): (IndexMap<&str, IndexMap<&str, Vec<&Hit>>>, Vec<Iv>) = Default::default();
    for h in hits {
        let b = &h.blocks;
        if h.contig == g.contig && b[0].0 < g.e && b[b.len() - 1].1 > g.s {
            over.extend(b.iter().filter(|x| x.1 <= g.s || x.0 >= g.e));
        } else {
            by.entry(&h.contig).or_default().entry(&h.read).or_default().push(h);
        }
    }
    let mut out = Vec::new();
    for (c, reads) in by {
        let per: Vec<Vec<Iv>> = reads.values().map(|v| merge_ivs(v.iter().flat_map(|h| h.blocks.iter().copied()).collect())).collect();
        for iv in group(deep(per.iter().flatten().copied())) {
            let (s, e) = (iv[0].0, iv[iv.len() - 1].1);
            let k = per.iter().filter(|b| b.iter().filter(|x| x.1 > s && x.0 < e).map(|x| overlap(&iv, x.0, x.1)).sum::<i64>() >= MIN_BP).count();
            if (k as f64) < (MIN_READS as f64).max(SHARE * n as f64) || iv.iter().map(|x| x.1 - x.0).sum::<i64>() < MIN_BP {
                continue;
            }
            let rev: Vec<bool> = reads.values().flatten().filter(|h| h.blocks[0].0 < e && h.blocks[h.blocks.len() - 1].1 > s).map(|h| h.rev).collect();
            let near = s < g.e + GAP && e > g.s - GAP;
            out.push(Place {
                contig: c.to_string(),
                start: s,
                end: e,
                reads: k,
                rev: 2 * rev.iter().filter(|r| **r).count() > rev.len(),
                through: c == g.contig && (near || over.iter().any(|x| overlap(&iv, x.0, x.1) > 0)),
                blocks: iv,
                repeat: false,
            });
        }
    }
    out
}

/// (sample reads on the blocks, reads splicing at the best block edge, exon?), or None off the contig
fn exon(bam: &str, c: &str, len: i64, iv: &[Iv], rev: bool) -> Result<Option<(usize, usize, bool)>> {
    if iv[0].0 < 0 || iv[iv.len() - 1].1 > len {
        return Ok(None);
    }
    let (mut seen, mut edges) = (HashSet::<Vec<u8>>::new(), HashMap::<i64, usize>::new());
    for &(a, b) in iv {
        fetch(bam, c, a, b, |r, start| {
            let (fl, name) = (r.flags(), r.name().map_or(vec![], |n| n.to_vec()));
            let mapq = r.mapping_quality().map_or(255, u8::from);
            if fl.is_secondary() || fl.is_supplementary() || mapq < 20 || fl.is_reverse_complemented() != rev || seen.contains(&name) {
                return Ok(());
            }
            let (mut p, mut al, mut ma, mut introns) = (start, 0, 0, Vec::new());
            for op in r.cigar().iter() {
                let op = op?;
                let (kind, n) = (op.kind(), op.len() as i64);
                match kind {
                    Kind::Deletion | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        let k = overlap(iv, p, p + n);
                        al += k;
                        ma += if kind == Kind::SequenceMatch { k } else { 0 };
                        p += n;
                    }
                    Kind::Insertion if iv.iter().any(|x| x.0 <= p && p < x.1) => al += n,
                    Kind::Skip => {
                        introns.push((p, p + n));
                        p += n;
                    }
                    _ => {}
                }
            }
            if al < MIN_BP || (ma as f64) < 0.99 * al as f64 {
                return Ok(());
            }
            seen.insert(name);
            let at: HashSet<i64> = introns.iter().flat_map(|&(i, j)| iv.iter().flat_map(move |&(s, e)| [((j - s).abs() <= 5).then_some(s), ((i - e).abs() <= 5).then_some(e)])).flatten().collect();
            at.into_iter().for_each(|x| *edges.entry(x).or_default() += 1);
            Ok(())
        })?;
    }
    let (n, t) = (seen.len(), edges.values().copied().max().unwrap_or(0));
    Ok(Some((n, t, n >= MIN_READS && 2 * t >= n)))
}

/// the alignments of the reads in `fa` (named GENE_INDEX|READ), one list per gene
fn align(fa: &str, target: &str, threads: usize, genes: usize) -> Result<Vec<Vec<Hit>>> {
    let mm2 = std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".into());
    let mut child = std::process::Command::new(&mm2)
        .args("-ax splice:hq -uf --eqx --secondary=yes -s 0 -p 0.001 -N 10000 -I8G -t".split(' '))
        .args([&threads.to_string(), target, fa])
        .stdout(std::process::Stdio::piped())
        .spawn()
        .with_context(|| format!("run {mm2}"))?;
    let mut hits: Vec<Vec<Hit>> = (0..genes).map(|_| Vec::new()).collect();
    for l in std::io::BufReader::with_capacity(1 << 20, child.stdout.take().unwrap()).lines() {
        let l = l?;
        let f: Vec<&str> = l.splitn(7, '\t').collect();
        if l.starts_with('@') || f.len() < 7 || int(f[1])? & 4 != 0 {
            continue;
        }
        let (i, read) = f[0].split_once('|').context("a read name without its gene")?;
        let (mut p, mut blocks) = (int(f[3])? - 1, Vec::new());
        for (n, op) in rustle::cigar_ops(f[5], b"MIDNSHP=X") {
            if b"M=X".contains(&op) {
                blocks.push((p, p + n));
            }
            if b"M=XDN".contains(&op) {
                p += n;
            }
        }
        hits[i.parse::<usize>()?].push(Hit { contig: f[2].to_string(), read: read.to_string(), rev: int(f[1])? & 16 != 0, blocks });
    }
    ensure!(child.wait()?.success(), "[partialcopies] {mm2} failed");
    Ok(hits)
}

pub fn run(a: &Args) -> Result<()> {
    let contigs: HashMap<String, i64> = super::contigs_of(&a.bam)?.into_iter().map(|(c, n)| (c, n as i64)).collect();
    let fa = rustle::genome::IndexedFasta::open(&a.fasta).with_context(|| format!("read {} and its .fai", a.fasta))?;
    let mut reader = rustle::bam::open_bam(&a.bam, 1)?;
    reader.read_header()?;
    let mut plain_m = false;
    for r in reader.records().take(1000) {
        plain_m |= r?.cigar().iter().any(|o| o.is_ok_and(|o| o.kind() == Kind::Match));
    }
    ensure!(!plain_m, "[partialcopies] {} has M in its CIGARs; the identity test needs =/X (minimap2 --eqx)", a.bam);
    let annot = read_annot(&a.annot)?.0;
    let mut genes: IndexMap<String, &Gene> = IndexMap::new();
    for name in a.genes.split(',').map(str::trim).filter(|x| !x.is_empty()) {
        let mut found = false;
        for g in annot.values().filter(|g| g.name.as_deref() == Some(name) && contigs.contains_key(&g.contig)) {
            found = true;
            genes.insert(format!("{name}|{}:{}-{}", g.contig, g.s + 1, g.e), g);
        }
        if !found {
            eprintln!("[partialcopies] WARNING: no gene named {name} in {} on a contig of the BAM", a.annot);
        }
    }
    if genes.is_empty() {
        bail!("[partialcopies] none of the genes is in the annotation");
    }
    let q = format!("{}.partialcopies.reads.{}.fa", a.out, std::process::id());
    let (mut used, mut held) = (Vec::new(), Vec::new());
    let mut w = rustle::create(&q)?;
    let hits = (|| {
        for (i, (id, g)) in genes.iter().enumerate() {
            let (got, n) = own_reads(&a.bam, g)?;
            if n < 20 {
                eprintln!("[partialcopies] WARNING: {id} has {n} reads; the rules were tested on genes with at least 20");
            }
            for (name, s) in &got {
                w.write_all(&[format!(">{i}|").as_bytes(), name, b"\n", s, b"\n"].concat())?;
            }
            used.push(got.len());
            held.push(n);
        }
        w.flush()?;
        if used.iter().all(|n| *n == 0) { Ok(genes.iter().map(|_| Vec::new()).collect()) } else { align(&q, a.index.as_ref().unwrap_or(&a.fasta), a.threads, genes.len()) }
    })();
    let _ = std::fs::remove_file(&q);
    let hits = hits?;
    // jobs: row, shift, blocks; shift 0 = the place itself
    let (mut summary, mut rows, mut jobs, mut masked, mut any) = (Vec::new(), Vec::<(usize, Place)>::new(), Vec::new(), false, false);
    for (i, g) in genes.values().enumerate() {
        let mut all = places(&hits[i], g, used[i]);
        any |= !all.is_empty();
        for p in &mut all {
            let mut longest = 0;
            for &(s, e) in &p.blocks {
                let seq = fa.fetch(&p.contig, s, e).with_context(|| format!("{} has no contig {}", a.fasta, p.contig))?;
                masked |= seq.iter().any(u8::is_ascii_lowercase);
                longest = longest.max(plain(&seq));
            }
            p.repeat = longest < PLAIN;
        }
        let spans: Vec<(String, i64, i64)> = all.iter().map(|p| (p.contig.clone(), p.start, p.end)).chain([(g.contig.clone(), g.s, g.e)]).collect();
        let n = [all.len(), all.iter().filter(|p| p.repeat).count(), all.iter().filter(|p| p.through && !p.repeat).count()];
        for p in all.into_iter().filter(|p| !p.repeat && !p.through) {
            for d in std::iter::once(0).chain(SHIFTS) {
                let (s, e) = (p.start + d, p.end + d);
                if d == 0 || !spans.iter().any(|x| x.0 == p.contig && s < x.2 && e > x.1) {
                    jobs.push((rows.len(), d, p.blocks.iter().map(|x| (x.0 + d, x.1 + d)).collect::<Vec<Iv>>()));
                }
            }
            rows.push((i, p));
        }
        summary.push(n);
    }
    if any && !masked {
        eprintln!("[partialcopies] WARNING: {} is not soft-masked, so NO repeat was left out: expect mostly repeats among the places", a.fasta);
    }
    let res: Vec<Option<(usize, usize, bool)>> = rustle::pool(a.threads)?.install(|| {
        jobs.par_iter()
            .map(|(k, _, iv)| {
                let p = &rows[*k].1;
                exon(&a.bam, &p.contig, *contigs.get(&p.contig).with_context(|| format!("{} has no contig {}", a.bam, p.contig))?, iv, p.rev)
            })
            .collect::<Result<_>>()
    })?;
    let mut names: HashMap<&str, Vec<&Gene>> = HashMap::new();
    annot.values().for_each(|g| names.entry(&g.contig).or_default().push(g));
    let mut out = String::from("gene\tcontig\tstart\tend\tstrand\tpiece_bp\tblocks\tgene_reads\tsample_reads\tedge_reads\texon\tannotated_genes\n");
    let (mut n_exon, mut n_kept, mut back) = (vec![0; genes.len()], vec![0; genes.len()], (0, 0));
    for ((k, d, _), r) in jobs.iter().zip(&res) {
        let (i, p) = &rows[*k];
        if *d != 0 {
            back = (back.0 + r.is_some_and(|r| r.2) as usize, back.1 + r.is_some() as usize);
            continue;
        }
        let (n, t, x) = r.with_context(|| format!("a place past the end of {}", p.contig))?;
        n_exon[*i] += x as usize;
        n_kept[*i] += 1;
        let hit: BTreeSet<&str> = names.get(&p.contig[..]).into_iter().flatten().filter(|g| g.s < p.end && g.e > p.start).map(|g| g.name.as_deref().context("a gene record without ID, gene_id and name")).collect::<Result<_>>()?;
        out += &format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{n}\t{t}\t{}\t{}\n",
            genes.get_index(*i).unwrap().0,
            p.contig,
            p.start + 1,
            p.end,
            if p.rev { '-' } else { '+' },
            p.blocks.iter().map(|x| x.1 - x.0).sum::<i64>(),
            p.blocks.len(),
            p.reads,
            if x { "yes" } else { "no" },
            if hit.is_empty() { ".".to_string() } else { hit.into_iter().collect::<Vec<_>>().join(",") }
        );
    }
    std::fs::write(format!("{}.partialcopies.tsv", a.out), out)?;
    let mut out = String::from("gene\treads\treads_used\tplaces\trepeat\tread_through\tkept\texon\n");
    for (i, (id, [n, repeat, through])) in genes.keys().zip(&summary).enumerate() {
        out += &format!("{id}\t{}\t{}\t{n}\t{repeat}\t{through}\t{}\t{}\n", held[i], used[i], n_kept[i], n_exon[i]);
    }
    std::fs::write(format!("{}.partialcopies.summary.tsv", a.out), out)?;
    eprintln!(
        "[partialcopies] {} genes, {} places kept, {} are exons of a transcript there (background {} of {} moved positions) -> {}.partialcopies.tsv",
        genes.len(),
        rows.len(),
        n_exon.iter().sum::<usize>(),
        back.0,
        back.1,
        a.out
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn places_are_deep_near_and_shared() {
        assert_eq!(deep([(0, 100), (10, 90), (20, 200), (300, 400)].into_iter()), [(20, 90)]);
        assert_eq!((plain(b"acgtACGaTTTTc"), plain(b"acg")), (4, 0));
        assert_eq!(group(vec![(0, 10), (5000, 5010), (20000, 20010)]), [vec![(0, 10), (5000, 5010)], vec![(20000, 20010)]]);
        let g = Gene { contig: "c1".into(), s: 1000, e: 2000, strand: "+".into(), name: Some("G".into()) };
        let hit = |c: &str, r: String, blocks: Vec<Iv>| Hit { contig: c.into(), read: r, rev: false, blocks };
        let rec = |c: &str, s: i64, n: usize| (0..n).map(|i| hit(c, format!("r{i}"), vec![(s, s + 200)])).collect::<Vec<_>>();
        let three = [rec("c2", 500, 4), rec("c1", 9000, 4), rec("c1", 90000, 4)].into_iter().flatten().collect::<Vec<_>>();
        let p: Vec<_> = places(&three, &g, 4).into_iter().map(|p| (p.contig, p.start, p.reads, p.through)).collect();
        assert_eq!(p, [("c2".into(), 500, 4, false), ("c1".into(), 9000, 4, true), ("c1".into(), 90000, 4, false)]);
        // one alignment over gene and place
        let over = (0..3).map(|i| hit("c1", format!("t{i}"), vec![(1500, 1900), (90000, 90100)])).chain(rec("c1", 90000, 4)).collect::<Vec<_>>();
        let p = places(&over, &g, 7);
        assert!(p.len() == 1 && p[0].through);
        assert!(places(&rec("c2", 500, 2), &g, 2).is_empty() && places(&rec("c2", 500, 4), &g, 100).is_empty());
    }

    #[test]
    fn an_exon_has_reads_that_splice_at_its_edge() {
        let d = tempfile::tempdir().unwrap();
        // exon 1000-1100, intron, exon 3000-3200
        let sam: String = (0..4).map(|i| format!("r{i}\t0\tc\t1001\t60\t100=1900N200=\t*\t0\t0\t{}\t*\n", "A".repeat(300))).collect();
        let bam = super::super::toy_bam(&d.path().join("x.bam"), &format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:9000\n{sam}"));
        let ex = |iv: Iv, rev: bool| exon(&bam, "c", 9000, &[iv], rev).unwrap();
        assert_eq!(ex((3000, 3150), false), Some((4, 4, true)));
        assert_eq!(ex((3040, 3150), false), Some((4, 0, false))); // reads, but no splice at the edge
        assert_eq!((ex((3000, 3150), true), ex((8900, 9100), false)), (Some((0, 0, false)), None));
    }
}

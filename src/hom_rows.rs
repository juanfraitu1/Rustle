//! Homozygous non-reference substitutions from RNA reads (register 2424, user 2026-12-14: an opt-in product of the
//! `haplotypes` stage, `RUSTLE_HAP_HOM=1`). The port of `hom.py call` (r2424_homozygous_second); same files, same line.
//!   utilities hom-rows GTF FAM_LOCI BAM FASTA OUT_PREFIX [THREADS]
//! Genes = gene_id groups of the GTF's exons, left out when their span overlaps a `chrom:start-end` locus of FAM_LOCI.
//! Exonic positions with >= 10 A/C/G/T bases of primaries (MAPQ >= 20, no duplicates) are callable; one non-reference
//! base on >= 0.9 of them is a row, FILTER `diverged` when the median `de` of the reads carrying it is >= 0.015.
//! OUT_PREFIX.hom.tsv (rows) and OUT_PREFIX.hom.callable.bed (chrom start end gene).
use anyhow::{bail, Context, Result};
use noodles_sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::Write as _;

const DEPTH: u32 = 10;
const SHARE: f64 = 0.9;
const MAPQ: u8 = 20;
const DE: f64 = 0.015;
const CAP: usize = 200;
const CHUNKS: usize = 400; // hom.py's chunking decides which gene keeps a row two genes share

type Iv = (i64, i64);
#[derive(Debug, PartialEq)]
struct Gene {
    id: String,
    chrom: String,
    strand: String,
    ex: Vec<Iv>, // merged, 0-based half-open
}
type Row = (String, i64, u8, u8, u32, u32, String, String, &'static str); // chrom, 1-based pos, ref, alt, depth, alt reads, gene, strand, filter
type Bed = (String, i64, i64, String);

/// hom.py's `gene_id "([^"]+)"`: the first such match anywhere in the attributes
fn gene_id(attr: &str) -> Option<&str> {
    let mut from = 0;
    while let Some(i) = attr[from..].find("gene_id \"") {
        let s = from + i + 9;
        match attr[s..].find('"') {
            Some(j) if j > 0 => return Some(&attr[s..s + j]),
            Some(_) => from = from + i + 1,
            None => return None,
        }
    }
    None
}

/// genes in order of their first exon line; chrom of the last exon line, majority strand (ties: the first seen)
fn genes(text: &str) -> Result<Vec<Gene>> {
    let mut order: Vec<String> = Vec::new();
    let mut by: HashMap<String, (String, Vec<(String, usize)>, Vec<Iv>)> = HashMap::new();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let g = gene_id(f[8]).with_context(|| format!("an exon line without gene_id: {l}"))?;
        let iv = (f[3].trim().parse::<i64>()? - 1, f[4].trim().parse::<i64>()?);
        let e = by.entry(g.to_string()).or_insert_with(|| {
            order.push(g.to_string());
            Default::default()
        });
        e.0 = f[0].to_string();
        match e.1.iter_mut().find(|x| x.0 == f[6]) {
            Some(x) => x.1 += 1,
            None => e.1.push((f[6].to_string(), 1)),
        }
        e.2.push(iv);
    }
    Ok(order
        .into_iter()
        .map(|id| {
            let (chrom, st, mut v) = by.remove(&id).unwrap();
            v.sort();
            let mut ex: Vec<Iv> = Vec::new();
            for (a, b) in v {
                match ex.last_mut() {
                    Some(m) if a <= m.1 => m.1 = m.1.max(b),
                    _ => ex.push((a, b)),
                }
            }
            let mut strand = &st[0];
            for x in &st[1..] {
                if x.1 > strand.1 {
                    strand = x;
                }
            }
            Gene { id, chrom, strand: strand.0.clone(), ex }
        })
        .collect())
}

/// every `chrom:start-end` token (1-based inclusive) -> 0-based half-open, per chrom
fn family_spans(text: &str) -> HashMap<String, Vec<Iv>> {
    let mut s: HashMap<String, Vec<Iv>> = HashMap::new();
    for x in text.split_whitespace() {
        let Some((c, r)) = x.rsplit_once(':') else { continue };
        let Some((a, b)) = r.split_once('-') else { continue };
        let num = |t: &str| (!t.is_empty() && t.bytes().all(|b| b.is_ascii_digit())).then(|| t.parse::<i64>().ok()).flatten();
        if let (false, Some(a), Some(b)) = (c.is_empty(), num(a), num(b)) {
            s.entry(c.to_string()).or_default().push((a - 1, b));
        }
    }
    s
}

fn keep(r: &noodles_bam::Record) -> bool {
    let f = r.flags();
    // a missing mapping quality is 255 in pysam
    !(f.is_secondary() || f.is_supplementary() || f.is_duplicate() || f.is_unmapped()) && r.mapping_quality().map_or(255, |q| q.get()) >= MAPQ
}

/// the aligned (M / = / X) blocks of a read: (reference start, query start, length), pysam's get_blocks
fn blocks(r: &noodles_bam::Record) -> Result<Vec<(i64, usize, usize)>> {
    let (Some(start), mut out) = (r.alignment_start().transpose()?, Vec::new()) else { return Ok(Vec::new()) };
    let (mut rp, mut qp) = (usize::from(start) as i64 - 1, 0usize);
    for op in r.cigar().iter() {
        let op = op?;
        let n = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                out.push((rp, qp, n));
                rp += n as i64;
                qp += n;
            }
            Kind::Insertion | Kind::SoftClip => qp += n,
            Kind::Deletion | Kind::Skip => rp += n as i64,
            Kind::HardClip | Kind::Pad => {}
        }
    }
    Ok(out)
}

fn base_index(b: u8) -> Option<usize> {
    b"ACGT".iter().position(|&x| x == b)
}

type Reader = noodles_bam::io::Reader<noodles_bgzf::Reader<std::fs::File>>;
struct Bam {
    reader: Reader, // single-threaded: a multithreaded one inflates blocks ahead of each short query and throws them away
    header: noodles_sam::Header,
}

/// every kept read overlapping [lo, hi) of `chrom`, in file order (pysam's fetch)
fn fetch(bam: &mut Bam, index: &noodles_bam::bai::Index, chrom: &str, (lo, hi): Iv, mut f: impl FnMut(&noodles_bam::Record) -> Result<()>) -> Result<()> {
    let region: noodles_core::Region = format!("{chrom}:{}-{hi}", lo + 1).parse()?;
    for r in bam.reader.query(&bam.header, index, &region).with_context(|| format!("query {chrom}:{lo}-{hi}"))? {
        let r = r?;
        if keep(&r) {
            f(&r)?;
        }
    }
    Ok(())
}

/// hom.py `divergence` at each (0-based position, base), sorted by position: the median `de` of up to CAP kept reads of
/// `span` carrying the base, in file order (a missing `de` is 0); 0 without such reads
fn divergence(bam: &mut Bam, index: &noodles_bam::bai::Index, chrom: &str, span: Iv, at: &[(i64, u8)]) -> Result<Vec<f64>> {
    let mut de: Vec<Vec<f64>> = vec![Vec::new(); at.len()];
    fetch(bam, index, chrom, span, |r| {
        let seq = r.sequence();
        let mut v = None;
        for (rs, qs, n) in blocks(r)? {
            let from = at.partition_point(|x| x.0 < rs);
            for (j, &(p, alt)) in at.iter().enumerate().skip(from).take_while(|(_, x)| x.0 < rs + n as i64) {
                if de[j].len() < CAP && seq.get(qs + (p - rs) as usize) == Some(alt) {
                    let v = *v.get_or_insert_with(|| rustle::bam::record_de(r).map_or(0.0, f64::from));
                    de[j].push(v);
                }
            }
        }
        Ok(())
    })?;
    Ok(de
        .into_iter()
        .map(|mut v| {
            v.sort_by(f64::total_cmp);
            v.get(v.len() / 2).copied().unwrap_or(0.0)
        })
        .collect())
}

/// hom.py `call_gene` for one gene: its rows (FILTER set) and its callable runs
fn call_gene(bam: &mut Bam, index: &noodles_bam::bai::Index, fa: &rustle::genome::IndexedFasta, g: &Gene) -> Result<(Vec<Row>, Vec<Bed>)> {
    let (g0, g1) = (g.ex[0].0, g.ex.last().unwrap().1);
    // pysam count_coverage(quality_threshold=0): A/C/G/T bases of aligned pairs only (no deletions, no N)
    let mut cov = vec![[0u32; 4]; (g1 - g0) as usize];
    fetch(bam, index, &g.chrom, (g0, g1), |r| {
        let seq = r.sequence();
        for (rs, qs, n) in blocks(r)? {
            for i in (rs.max(g0) - rs)..((rs + n as i64).min(g1) - rs).max(0) {
                if let Some(k) = seq.get(qs + i as usize).and_then(base_index) {
                    cov[(rs + i - g0) as usize][k] += 1;
                }
            }
        }
        Ok(())
    })?;
    let (mut rows, mut bed): (Vec<(i64, u8, u8, u32, u32)>, Vec<Bed>) = (Vec::new(), Vec::new());
    for &(a, b) in &g.ex {
        let mut refs = fa.fetch(&g.chrom, a, b).with_context(|| format!("no contig {} in the genome", g.chrom))?;
        refs.make_ascii_uppercase();
        let mut run = false;
        for i in 0..(b - a) {
            let n = cov[(a - g0 + i) as usize];
            let d: u32 = n.iter().sum();
            if d >= DEPTH {
                if run {
                    bed.last_mut().unwrap().2 = a + i + 1;
                } else {
                    bed.push((g.chrom.clone(), a + i, a + i + 1, g.id.clone()));
                    run = true;
                }
            } else {
                run = false;
            }
            let r = *refs.get(i as usize).with_context(|| format!("exon {}:{a}-{b} of {} runs past the contig", g.chrom, g.id))?;
            let Some(rk) = base_index(r).filter(|_| d >= DEPTH) else { continue };
            // the most frequent other base, ties to the first in A, C, G, T order (Python's max)
            let k = (0..4).filter(|&k| k != rk).fold(None::<usize>, |best, k| if best.is_none_or(|b| n[k] > n[b]) { Some(k) } else { best }).unwrap();
            if n[k] as f64 >= SHARE * d as f64 {
                rows.push((a + i, r, b"ACGT"[k], d, n[k]));
            }
        }
    }
    let med = if rows.is_empty() { Vec::new() } else { divergence(bam, index, &g.chrom, (g0, g1), &rows.iter().map(|x| (x.0, x.2)).collect::<Vec<_>>())? };
    let rows = rows
        .into_iter()
        .zip(med)
        .map(|((p, r, alt, d, k), med)| {
            (g.chrom.clone(), p + 1, r, alt, d, k, g.id.clone(), g.strand.clone(), if med >= DE { "diverged" } else { "PASS" })
        })
        .collect();
    Ok((rows, bed))
}

pub(crate) fn write(path: &str, header: Option<&str>, lines: impl Iterator<Item = String>) -> Result<()> {
    let tmp = format!("{path}.tmp");
    let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("write {tmp}"))?);
    if let Some(h) = header {
        writeln!(w, "{h}")?;
    }
    for l in lines {
        writeln!(w, "{l}")?;
    }
    w.flush()?;
    Ok(std::fs::rename(&tmp, path)?)
}

pub fn run(gtf: &str, fam: &str, bam: &str, fasta: &str, out: &str, threads: usize) -> Result<()> {
    let all = genes(&std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?)?;
    let fs = family_spans(&std::fs::read_to_string(fam).with_context(|| format!("read {fam}"))?);
    let ok: Vec<&Gene> = all.iter().filter(|g| !fs.get(&g.chrom).is_some_and(|v| v.iter().any(|&(a, b)| a < g.ex.last().unwrap().1 && g.ex[0].0 < b))).collect();
    eprintln!("genes {}, outside family loci {}", all.len(), ok.len());
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let bai = format!("{bam}.bai");
    if !std::path::Path::new(&bai).exists() {
        bail!("no .bai index beside {bam}");
    }
    let index = rustle::bam::shared_bai(&bai)?;
    let open = || -> Result<Bam> {
        let mut reader = noodles_bam::io::reader::Builder::default().build_from_path(bam).with_context(|| format!("open {bam}"))?;
        let header = reader.read_header()?;
        Ok(Bam { reader, header })
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let res: Vec<(Vec<Row>, Vec<Bed>)> = pool.install(|| {
        ok.par_iter()
            .map_init(open, |bam, g| call_gene(bam.as_mut().map_err(|e| anyhow::anyhow!("{e:#}"))?, &index, &fa, g))
            .collect::<Result<_>>()
    })?;
    // hom.py keeps the first row of a position in the order of its chunks (gene i in chunk i % 400) and then sorts
    let mut order: Vec<usize> = (0..res.len()).collect();
    order.sort_by_key(|&i| (i % CHUNKS, i / CHUNKS));
    let (mut seen, mut rows, mut bed) = (HashSet::new(), Vec::new(), Vec::new());
    for i in order {
        bed.extend(res[i].1.iter().cloned());
        for x in &res[i].0 {
            if seen.insert((x.0.clone(), x.1)) {
                rows.push(x.clone());
            }
        }
    }
    rows.sort();
    bed.sort();
    write(
        &format!("{out}.hom.tsv"),
        Some("#chrom\tpos\tref\talt\tdepth\talt_reads\tgene\tstrand\tfilter"),
        rows.iter().map(|x| format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", x.0, x.1, x.2 as char, x.3 as char, x.4, x.5, x.6, x.7, x.8)),
    )?;
    write(&format!("{out}.hom.callable.bed"), None, bed.iter().map(|(c, a, b, g)| format!("{c}\t{a}\t{b}\t{g}")))?;
    let pass = rows.iter().filter(|x| x.8 == "PASS").count();
    eprintln!("rows {} (PASS {pass}), callable positions {}", rows.len(), bed.iter().map(|x| x.2 - x.1).sum::<i64>());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles_sam::alignment::io::Write as _;
    use noodles_sam::alignment::record::data::field::Tag;
    use noodles_sam::alignment::Record as _;
    use noodles_sam::alignment::record::Flags;
    use noodles_sam::alignment::record_buf::data::field::Value;
    use noodles_sam::alignment::RecordBuf;
    use noodles_sam::header::record::value::{map::ReferenceSequence, Map};

    fn scratch(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("hom_rows_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// reads (sequence, start 0-based, cigar M length, de, mapq, flags) on contig `c` of length `len` -> indexed BAM
    fn write_bam(path: &std::path::Path, len: usize, reads: &[(&str, i64, Option<f32>, u8, u16)]) {
        use noodles_sam::alignment::record::cigar::op::Op;
        let header = noodles_sam::Header::builder().add_reference_sequence("c", Map::<ReferenceSequence>::new(std::num::NonZeroUsize::new(len).unwrap())).build();
        {
            let mut w = noodles_bam::io::Writer::new(std::fs::File::create(path).unwrap());
            w.write_header(&header).unwrap();
            for (i, &(seq, start, de, mq, flags)) in reads.iter().enumerate() {
                let data: noodles_sam::alignment::record_buf::Data = de.map(|d| (Tag::new(b'd', b'e'), Value::Float(d))).into_iter().collect();
                let r = RecordBuf::builder()
                    .set_name(format!("r{i}"))
                    .set_flags(Flags::from(flags))
                    .set_reference_sequence_id(0)
                    .set_alignment_start(noodles_core::Position::try_from(start as usize + 1).unwrap())
                    .set_mapping_quality(noodles_sam::alignment::record::MappingQuality::new(mq).unwrap())
                    .set_cigar([Op::new(Kind::Match, seq.len())].into_iter().collect())
                    .set_sequence(seq.as_bytes().to_vec().into())
                    .set_data(data)
                    .build();
                w.write_alignment_record(&header, &r).unwrap();
            }
            w.try_finish().unwrap();
        }
        let mut reader = noodles_bam::io::Reader::new(std::fs::File::open(path).unwrap());
        let header = reader.read_header().unwrap();
        let mut indexer = noodles_csi::binning_index::Indexer::default();
        let mut chunk_start = reader.get_ref().virtual_position();
        let mut record = noodles_bam::Record::default();
        while reader.read_record(&mut record).unwrap() != 0 {
            let chunk_end = reader.get_ref().virtual_position();
            let ctx = Some((0, record.alignment_start().unwrap().unwrap(), record.alignment_end().unwrap().unwrap(), true));
            indexer.add_record(ctx, noodles_csi::binning_index::index::reference_sequence::bin::Chunk::new(chunk_start, chunk_end)).unwrap();
            chunk_start = chunk_end;
        }
        let index: noodles_bam::bai::Index = indexer.build(header.reference_sequences().len());
        noodles_bam::bai::write(format!("{}.bai", path.display()), &index).unwrap();
    }

    /// hom.py --selftest: exons merged (touching or overlapping), majority strand, family tokens 1-based -> half-open
    #[test]
    fn genes_merge_their_exons_and_family_loci_are_read() {
        let g = genes("c\tr\texon\t11\t20\t.\t+\t.\tgene_id \"a\"; transcript_id \"a.1\";\nc\tr\texon\t15\t30\t.\t+\t.\tgene_id \"a\"; transcript_id \"a.2\";\nc\tr\texon\t101\t110\t.\t-\t.\tgene_id \"b\"; transcript_id \"b.1\";\nc\tr\texon\t31\t40\t.\t-\t.\tgene_id \"a\";\n").unwrap();
        assert_eq!(g[0], Gene { id: "a".into(), chrom: "c".into(), strand: "+".into(), ex: vec![(10, 40)] });
        assert_eq!(g[1], Gene { id: "b".into(), chrom: "c".into(), strand: "-".into(), ex: vec![(100, 110)] });
        assert_eq!(family_spans("annotation\trepresentative\nc:95-120\tc:95-120 x:y:1-2 bad:1-\n")["c"], vec![(94, 120), (94, 120)]);
        assert_eq!(family_spans("x:y:1-2")["x:y"], vec![(0, 2)]);
        assert_eq!(gene_id("ref_gene_id \"\"; gene_id \"g\";"), Some("g"));
    }

    fn genome_files(d: &std::path::Path, seq: &str) -> String {
        std::fs::write(d.join("g.fa"), format!(">c\n{seq}\n")).unwrap();
        std::fs::write(d.join("g.fa.fai"), format!("c\t{}\t3\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1)).unwrap();
        d.join("g.fa").display().to_string()
    }

    /// hom.py --selftest: the median de of the reads carrying the base; a read with the reference base and a MAPQ 5 read do not count
    #[test]
    fn divergence_is_the_median_de_of_the_reads_carrying_the_base() {
        let d = scratch("de");
        let bam = d.join("r.bam");
        let alt = "AAAAGAAAAA";
        write_bam(&bam, 100, &[(alt, 10, Some(0.01), 60, 0), (alt, 10, Some(0.05), 60, 0), (alt, 10, Some(0.002), 60, 0), ("AAAAAAAAAA", 10, Some(0.9), 60, 0), (alt, 10, Some(0.9), 5, 0)]);
        let mut reader = noodles_bam::io::reader::Builder::default().build_from_path(&bam).unwrap();
        let header = reader.read_header().unwrap();
        let index = noodles_bam::bai::read(format!("{}.bai", bam.display())).unwrap();
        let med = divergence(&mut Bam { reader, header }, &index, "c", (0, 100), &[(14, b'G'), (15, b'G')]).unwrap();
        assert!((med[0] - 0.01).abs() < 1e-6 && med[1] == 0.0, "{med:?}");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// end to end: a PASS row, a `diverged` row, callable runs per exon; a duplicate, a secondary and a MAPQ 5 read not
    /// counted; the gene inside a family locus left out
    #[test]
    fn rows_filter_and_callable_bed_end_to_end() {
        let d = scratch("e2e");
        let genome = "ACGT".repeat(25);
        let fa = genome_files(&d, &genome);
        let with = |lo: usize, at: usize, b: u8| {
            let mut s = genome.as_bytes()[lo..lo + 12].to_vec();
            s[at - lo] = b;
            String::from_utf8(s).unwrap()
        };
        let (a, b) = (with(10, 15, b'C'), with(25, 30, b'A')); // reference T at 15, G at 30
        let mut reads: Vec<(&str, i64, Option<f32>, u8, u16)> = vec![(&genome[10..22], 10, None, 60, 0x400), (&genome[10..22], 10, None, 60, 0x100), (&genome[10..22], 10, None, 5, 0)];
        reads.extend((0..12).map(|_| (a.as_str(), 10, Some(0.001), 60, 0)));
        reads.push((&genome[25..37], 25, None, 60, 0));
        reads.extend((0..11).map(|_| (b.as_str(), 25, Some(0.03), 60, 0)));
        let bam = d.join("r.bam");
        write_bam(&bam, 100, &reads);
        std::fs::write(d.join("g.gtf"), "c\tr\texon\t11\t20\t.\t+\t.\tgene_id \"a\";\nc\tr\texon\t26\t35\t.\t+\t.\tgene_id \"a\";\nc\tr\texon\t11\t40\t.\t-\t.\tgene_id \"f\";\nc\tr\texon\t50\t60\t.\t-\t.\tgene_id \"f\";\n").unwrap();
        std::fs::write(d.join("f.tsv"), "c:55-58\n").unwrap();
        let p = |x: &std::path::Path| x.display().to_string();
        let out = p(&d.join("x"));
        run(&p(&d.join("g.gtf")), &p(&d.join("f.tsv")), &p(&bam), &fa, &out, 2).unwrap();
        assert_eq!(
            std::fs::read_to_string(format!("{out}.hom.tsv")).unwrap(),
            "#chrom\tpos\tref\talt\tdepth\talt_reads\tgene\tstrand\tfilter\nc\t16\tT\tC\t12\t12\ta\t+\tPASS\nc\t31\tG\tA\t12\t11\ta\t+\tdiverged\n"
        );
        assert_eq!(std::fs::read_to_string(format!("{out}.hom.callable.bed")).unwrap(), "c\t10\t20\ta\nc\t25\t35\ta\n");
        let _ = std::fs::remove_dir_all(&d);
    }
}

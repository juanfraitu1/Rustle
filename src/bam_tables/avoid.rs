//! `rustle avoid-regions IN.bam BED OUT.bam [--repeats FILE --classes SINE,LINE]`: a copy of a BAM without the reads of the regions of a BED (rRNA arrays, satellites, any
//! repeat that costs time or gives models nobody wants). The driver's `--avoid BED` runs it before the first stage.
//!
//! A read is left out, with all its alignments, when at least half of the aligned bases of its primary lie in the BED (exons; an
//! intron over a region does not count). Of the other reads only the secondary and supplementary alignments that lie in it by the
//! same measure are left out, so no read is placed there. With --repeats the same holds for the elements of the named classes, but
//! only for alignments without an intron: spliced transcripts in SINEs and LINEs include annotated ones (row 2710). Unmapped reads stay. OUT.bam is reused when BAM and BED are the same
//! files as last time (OUT.bam.key).

use crate::annot_utils::{bed_bases, gtf_repeats::of_classes, merged_bed};
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use rustle::bam_file::{Out, Raw};
use std::collections::{HashMap, HashSet};

type Bed = HashMap<String, (Vec<i64>, Vec<i64>)>;

/// What to avoid: regions, and elements of repeat classes (unspliced alignments only).
struct Avoid {
    bed: Bed,
    repeats: Bed,
}

struct Counts {
    /// mapped reads (primaries)
    reads: usize,
    /// of them left out
    avoided: usize,
    /// secondary and supplementary alignments of the reads that stay, left out
    other: usize,
}

fn inside(avoid: &Avoid, contig: &str, start: i64, rec: &noodles_bam::Record) -> Result<bool> {
    let (introns, end) = rustle::bam::cigar_introns(start, rec)?;
    let (mut from, mut all, mut hit) = (start, 0, 0);
    let in_repeat = introns.is_empty() && end > start && 2 * bed_bases(&avoid.repeats, contig, start + 1, end) >= end - start;
    for (a, b) in introns.into_iter().chain([(end, end)]) {
        all += a - from;
        hit += bed_bases(&avoid.bed, contig, from + 1, a);
        from = b;
    }
    Ok(in_repeat || all > 0 && 2 * hit >= all)
}

fn select(bam: &str, bedpath: &str, repeats: Option<(&str, &str)>, out: &str, threads: usize) -> Result<Counts> {
    let avoid = Avoid {
        bed: if bedpath == "-" { Bed::new() } else { merged_bed(bedpath)? },
        repeats: repeats.map_or(Ok(Bed::new()), |(file, classes)| of_classes(file, classes))?,
    };
    let contigs = super::contigs_of(bam)?;
    let fits = |b: &Bed| contigs.iter().any(|(c, _)| b.contains_key(c));
    for (file, b) in [(bedpath, &avoid.bed)].into_iter().filter(|x| x.0 != "-").chain(repeats.map(|r| (r.0, &avoid.repeats))) {
        ensure!(fits(b), "no contig of {file} is in {bam}: another genome, other contig names, or no BED");
    }
    let there: Vec<(String, u64)> = contigs.iter().filter(|(c, _)| avoid.bed.contains_key(c) || avoid.repeats.contains_key(c)).cloned().collect();
    let part: Vec<Vec<Vec<u8>>> = rustle::pool(threads)?.install(|| {
        super::windows(bam, &there, 20_000_000)
            .into_par_iter()
            .map(|(c, lo, hi)| {
                let mut v = Vec::new();
                rustle::bam::each_record(bam, c, lo, hi, |r, start| {
                    let f = r.flags();
                    if !(f.is_unmapped() || f.is_secondary() || f.is_supplementary()) && inside(&avoid, c, start, r)? {
                        v.push(r.name().map_or(vec![], |n| n.to_vec()));
                    }
                    Ok(())
                })?;
                Ok(v)
            })
            .collect::<Result<_>>()
    })?;
    let names: HashSet<Vec<u8>> = part.into_iter().flatten().collect();
    let tmp = format!("{out}.tmp.{}", std::process::id());
    let mut n = Counts { reads: 0, avoided: 0, other: 0 };
    let done = rustle::pool(threads)?.install(|| {
        let mut r = Raw::open(bam, (threads / 2).max(1))?;
        let mut w = Out::create(&tmp, &r.text, &r.contigs, noodles_bgzf::writer::CompressionLevel::default())?;
        let mut b = Vec::new();
        while r.next(&mut b)? {
            let mut rec = noodles_bam::Record::default();
            noodles_bam::io::Reader::from(&b[..]).read_record(&mut rec)?;
            let f = rec.flags();
            let primary = !(f.is_unmapped() || f.is_secondary() || f.is_supplementary());
            n.reads += primary as usize;
            if rec.name().is_some_and(|q| names.contains(&q[..])) {
                n.avoided += primary as usize;
                continue;
            }
            if !primary && !f.is_unmapped() {
                let c = rec.reference_sequence_id().transpose()?.context("a mapped record without a contig")?;
                let start = usize::from(rec.alignment_start().transpose()?.context("a mapped record without a position")?) as i64 - 1;
                if inside(&avoid, &contigs[c].0, start, &rec)? {
                    n.other += 1;
                    continue;
                }
            }
            w.push(&b)?;
        }
        ensure!(n.avoided < n.reads, "no mapped read of {bam} is left outside {bedpath} {}", repeats.map_or("", |r| r.0));
        w.finish(Some(&format!("{tmp}.bai")))?;
        std::fs::rename(&tmp, out)?;
        Ok(std::fs::rename(format!("{tmp}.bai"), format!("{out}.bai"))?)
    });
    if done.is_err() {
        let _ = (std::fs::remove_file(&tmp), std::fs::remove_file(format!("{tmp}.bai")));
    }
    done.map(|()| n)
}

/// What OUT.bam was made from: the files, their sizes and times.
fn key(files: &[&str]) -> Result<String> {
    files
        .iter()
        .map(|p| {
            let m = std::fs::metadata(p).with_context(|| format!("read {p}"))?;
            Ok(format!("{}\t{}\t{:?}\n", std::fs::canonicalize(p)?.display(), m.len(), m.modified()?))
        })
        .collect()
}

pub fn avoid_regions(bam: &str, bed: &str, repeats: Option<(&str, &str)>, out: &str, threads: usize) -> Result<()> {
    let files: Vec<&str> = [bam, bed].into_iter().filter(|f| *f != "-").chain(repeats.map(|r| r.0)).collect();
    let now = key(&files)? + &repeats.map_or(String::new(), |r| format!("classes\t{}\n", r.1));
    let (keyfile, bai) = (format!("{out}.key"), format!("{out}.bai"));
    if [out, &bai].iter().all(|p| std::path::Path::new(p).is_file()) && std::fs::read_to_string(&keyfile).is_ok_and(|k| k == now) {
        eprintln!("avoid: {out} present (same BAM, regions and classes)");
        return Ok(());
    }
    ensure!(std::path::Path::new(&format!("{bam}.bai")).is_file(), "{bam} has no index {bam}.bai (rustle bam-index)");
    let _ = std::fs::remove_file(&keyfile);
    let n = select(bam, bed, repeats, out, threads)?;
    rustle::put_file(&keyfile, &now)?;
    let share = 100.0 * n.avoided as f64 / n.reads as f64;
    let what = match (bed, repeats) {
        (b, None) => b.to_string(),
        ("-", Some((f, c))) => format!("{c} of {f} (unspliced)"),
        (b, Some((f, c))) => format!("{b} or {c} of {f} (unspliced)"),
    };
    eprintln!("avoid: {} of {} mapped reads ({share:.2} %) lie in {what} and are left out, with {} other alignments of the reads that stay -> {out}", n.avoided, n.reads, n.other);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:100000\n@SQ\tSN:d\tLN:100000\n\
        spans\t0\tc\t101\t60\t50M9000N50M\t*\t0\t0\t*\t*\n\
        array\t0\tc\t2001\t60\t100M\t*\t0\t0\t*\t*\n\
        gene\t256\tc\t2101\t0\t100M\t*\t0\t0\t*\t*\n\
        half\t0\tc\t2951\t60\t100M\t*\t0\t0\t*\t*\n\
        less\t0\tc\t2952\t60\t100M\t*\t0\t0\t*\t*\n\
        array\t256\td\t101\t0\t100M\t*\t0\t0\t*\t*\n\
        gene\t0\td\t501\t60\t100M\t*\t0\t0\t*\t*\n";

    fn dir(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("rustle_avoid_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn toy(d: &std::path::Path) -> String {
        crate::bam_tables::toy_bam(&d.join("in.bam"), SAM)
    }

    fn left(bam: &str) -> Vec<(String, u16, usize)> {
        let mut r = rustle::bam::open_bam(bam, 1).unwrap();
        r.read_header().unwrap();
        r.records().map(|x| x.unwrap()).map(|x| (x.name().unwrap().to_string(), u16::from(x.flags()), usize::from(x.alignment_start().unwrap().unwrap()))).collect()
    }

    /// An intron over the region is no reason; half of the aligned bases is; a read goes with its secondaries elsewhere, and a
    /// read of another place loses only its alignment in the region.
    #[test]
    fn reads_of_the_regions_are_left_out() {
        let d = dir("reads");
        let (bam, bed, out) = (toy(&d), d.join("r.bed").display().to_string(), d.join("out.bam").display().to_string());
        std::fs::write(&bed, "track name=x\nc\t2000\t2500\trDNA\nc\t2500\t3000\trDNA\nzz\t0\t9\n").unwrap();
        let n = select(&bam, &bed, None, &out, 2).unwrap();
        assert_eq!(left(&out), [("spans".to_string(), 0, 101), ("less".into(), 0, 2952), ("gene".into(), 0, 501)]);
        assert_eq!((n.reads, n.avoided, n.other), (5, 2, 1));
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// The chosen classes only, and only alignments without an intron; class, family and class/family name them; with a BED both count.
    #[test]
    fn unspliced_reads_of_repeat_classes_are_left_out() {
        let d = dir("classes");
        let (bam, rep, bed, out) = (toy(&d), d.join("rep.bed").display().to_string(), d.join("r.bed").display().to_string(), d.join("out.bam").display().to_string());
        std::fs::write(&rep, "c\t100\t150\tSINE/Alu\nc\t9150\t9200\tSINE/Alu\nc\t2000\t2050\tSINE/Alu\nc\t2950\t3100\tLINE/L1\nd\t500\t600\tLTR/ERV1\n").unwrap();
        std::fs::write(&bed, "d\t500\t600\n").unwrap();
        let names = |bed: &str, classes: &str| {
            select(&bam, bed, Some((&rep, classes)), &out, 2).unwrap();
            left(&out).into_iter().map(|x| format!("{}{}", x.0, if x.1 == 0 { "" } else { "*" })).collect::<Vec<_>>()
        };
        assert_eq!(names("-", "alu"), ["spans", "gene*", "half", "less", "gene"]);
        assert_eq!(names("-", "SINE/Alu, L1"), ["spans", "gene*", "gene"]);
        assert_eq!(names("-", "SINE,LINE,LTR"), ["spans"]);
        assert_eq!(names(&bed, "LINE"), ["spans", "array", "array*"]);
        let e = select(&bam, "-", Some((&rep, "SINES")), &out, 2).err().unwrap().to_string();
        assert!(e.contains("no repeat class SINES") && e.contains("LINE/L1, LTR/ERV1, SINE/Alu"), "{e}");
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// A BED of another genome (or with its contigs named another way) must not pass as "nothing to avoid".
    #[test]
    fn a_bed_that_fits_no_contig_and_a_bed_of_everything_are_errors() {
        let d = dir("errors");
        let (bam, bed, out) = (toy(&d), d.join("r.bed").display().to_string(), d.join("out.bam").display().to_string());
        for (text, say) in [("chrC\t2000\t3000\n", "no contig"), ("", "no contig"), ("c\t0\t100000\nd\t0\t100000\n", "no mapped read")] {
            std::fs::write(&bed, text).unwrap();
            let e = select(&bam, &bed, None, &out, 2).err().unwrap_or_else(|| panic!("{text:?} was taken")).to_string();
            assert!(e.contains(say), "{e}");
            assert!(!std::path::Path::new(&out).exists());
        }
        std::fs::remove_dir_all(&d).unwrap();
    }
}

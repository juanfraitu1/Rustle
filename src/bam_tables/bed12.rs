//! `bam-to-bed12`: what FLAIR 3.0.1's flair_align.dofiltering() writes with `--quality 0 --filtertype removesup`, one line per
//! mapped alignment that is not secondary; a supplementary one only when it has no SA tag. Its rules are kept as they are.

use anyhow::{Context, Result};
use noodles_bam::Record;
use noodles_sam::alignment::record::cigar::op::Kind;
use rustle::bam::{bgzf_workers, open_bam, record_ts};
use rustle::create;
use std::io::Write;

/// The strand of the transcript, `None` when neither the aligner's `ts` nor a clipped tail of ten A or T tells it.
fn strand(ts: Option<char>, flag: u16, seq: &[u8], ends: (usize, usize)) -> Option<char> {
    if let Some(t) = ts {
        // relative to the read; FLAIR compares the whole flag, so any other bit leaves the tag as it is
        return match (flag, t) {
            (16, '+') => Some('-'),
            (16, '-') => Some('+'),
            _ => Some(t),
        };
    }
    let run = |s: &[u8], b: u8| s.windows(10).any(|w| w.iter().all(|x| *x == b));
    let t = ends.0 >= 10 && run(&seq[..seq.len().min(50)], b'T');
    let a = ends.1 >= 10 && run(&seq[seq.len().saturating_sub(50)..], b'A');
    match (t, a) {
        (true, false) => Some(if flag == 16 { '-' } else { '+' }),
        (false, true) => Some(if flag == 16 { '+' } else { '-' }),
        _ => None,
    }
}

/// End of the alignment and its introns; an intron before the first aligned base is not one and moves nothing.
fn introns(start: usize, ops: &[(Kind, usize)]) -> (usize, Vec<(usize, usize)>) {
    let (mut p, mut v, mut matched) = (start, Vec::new(), false);
    for &(k, n) in ops {
        match k {
            Kind::Skip if matched => {
                v.push((p, p + n));
                p += n;
            }
            Kind::Deletion => p += n,
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                p += n;
                matched = true;
            }
            _ => {}
        }
    }
    (p, v)
}

pub fn bam_to_bed12(bam: &str, bed: &str) -> Result<()> {
    let mut r = open_bam(bam, bgzf_workers()).with_context(|| format!("open {bam}"))?;
    let head = r.read_header()?;
    let contigs: Vec<String> = head.reference_sequences().keys().map(|k| String::from_utf8_lossy(k).into_owned()).collect();
    let mut w = create(bed)?;
    let (mut rec, mut n) = (Record::default(), 0u64);
    while r.read_record(&mut rec)? > 0 {
        let f = rec.flags();
        if f.is_unmapped() || f.is_secondary() || f.is_supplementary() && rec.data().get(b"SA").is_some() {
            continue;
        }
        let ops: Vec<(Kind, usize)> = rec.cigar().iter().map(|o| o.map(|o| (o.kind(), o.len()))).collect::<std::io::Result<_>>()?;
        let ts = record_ts(&rec);
        let clip = |o: Option<&(Kind, usize)>| o.map_or(0, |o| if o.0 == Kind::SoftClip { o.1 } else { 0 });
        let seq: Vec<u8> = if ts.is_none() { rec.sequence().iter().collect() } else { Vec::new() };
        let s = strand(ts, f.bits(), &seq, (clip(ops.first()), clip(ops.last())));
        let start = usize::from(rec.alignment_start().context("a mapped read without a position")??) - 1;
        let (end, v) = introns(start, &ops);
        let color = match s {
            Some('+') => "27,158,119",
            Some('-') => "217,95,2",
            _ => "99,99,99",
        };
        let s = s.filter(|c| matches!(c, '+' | '-')).unwrap_or(if f.is_reverse_complemented() { '-' } else { '+' });
        let contig = &contigs[rec.reference_sequence_id().context("a mapped read without a contig")??];
        w.write_all(format!("{contig}\t{start}\t{end}\t").as_bytes())?;
        w.write_all(rec.name().context("a read without a name")?)?;
        write!(w, "\t{}\t{s}\t{start}\t{end}\t{color}\t{}\t", rec.mapping_quality().map_or(255, u8::from), v.len() + 1)?;
        let mut from = start;
        for &(a, b) in v.iter().chain([&(end, 0)]) {
            write!(w, "{},", a - from)?;
            from = b;
        }
        write!(w, "\t0,")?;
        for (_, b) in &v {
            write!(w, "{},", b - start)?;
        }
        writeln!(w)?;
        n += 1;
    }
    w.flush()?;
    eprintln!("[bam-to-bed12] {n} alignments");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strands_from_tails_and_the_ts_tag() {
        let at = |s: &str, flag, ends| strand(None, flag, s.as_bytes(), ends);
        let (t, a) = ("TTTTTTTTTTTTCG", "CGAAAAAAAAAAAA");
        assert_eq!([at(t, 0, (12, 0)), at(t, 16, (12, 0)), at(a, 0, (0, 12)), at(a, 16, (0, 12))], [Some('+'), Some('-'), Some('-'), Some('+')]);
        assert_eq!([at(t, 0, (9, 0)), at(&(t.to_string() + a), 0, (12, 12)), at("", 0, (0, 0))], [None; 3]);
        assert_eq!([strand(Some('-'), 16, b"", (0, 0)), strand(Some('-'), 0, b"", (0, 0)), strand(Some('-'), 2064, b"", (0, 0))], [Some('+'), Some('-'), Some('-')]);
    }

    #[test]
    fn introns_after_the_first_match() {
        use Kind::*;
        assert_eq!(introns(100, &[(SoftClip, 5), (Skip, 7), (Match, 10), (Skip, 50), (Deletion, 2), (Insertion, 3), (SequenceMatch, 8)]), (170, vec![(110, 160)]));
    }
}

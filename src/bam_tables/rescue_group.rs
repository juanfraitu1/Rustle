//! `rustle rescue-group COPIES.gtf BAM OUT.gtf OUT.tsv [THREADS]` (stage copies, default; register rows 2591 / 2592): the group of each
//! rescued transcript. A transcript of the one-read rescue (`multicopy_rescue`) says "this locus is expressed"; on five individuals that
//! is true in 0.64-0.81 of the cases, while "this locus or an assembled locus its reads also align to" is true in 0.92-0.96. The group
//! goes on the transcript line as `rescue_group "GENE,GENE"` ("." = its reads align to no other assembled locus) and into OUT.tsv.
//!
//! Group = the assembled, not rescued loci under the other alignments of the reads that show a junction of the transcript (per read its
//! other records, primary first, then by `ms`, at most CAPC; at most CAPR reads per transcript).
use super::{contigs_of, each_record, int, records_before, windows, Iv};
use anyhow::Result;
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::bam::{cigar_introns, record_ms};
use rustle::gtf_attr;
use std::collections::{BTreeSet, HashMap};

const CAPR: usize = 20;
const CAPC: usize = 6;

/// One alignment of a read.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Place<'a> {
    contig: &'a str,
    start: i64,
    end: i64,
    ms: i32,
    primary: bool,
}

/// The other alignments of a read placed at (contig, start): primary first, then by ms, at most CAPC.
fn others<'a>(recs: &[Place<'a>], contig: &str, start: i64) -> Vec<Place<'a>> {
    let Some(own) = recs.iter().position(|x| x.contig == contig && x.start == start) else { return Vec::new() };
    let mut v = recs.to_vec();
    v.remove(own);
    v.sort_by_key(|x| (!x.primary, -(x.ms as i64)));
    v.truncate(CAPC);
    v
}

/// contig -> loci (start, end, gene) sorted, and the longest one
#[derive(Default)]
struct Index<'a>(HashMap<&'a str, (Vec<(i64, i64, &'a str)>, i64)>);

impl<'a> Index<'a> {
    fn add(&mut self, contig: &'a str, locus: (i64, i64, &'a str)) {
        let v = self.0.entry(contig).or_default();
        v.1 = v.1.max(locus.1 - locus.0);
        v.0.push(locus);
    }
    fn at(&self, x: &Place) -> impl Iterator<Item = &'a str> + '_ {
        let (s, e) = (x.start, x.end);
        let v = self.0.get(x.contig).map_or(&[][..], |(v, longest)| &v[v.partition_point(|l| l.0 < s - longest)..]);
        v.iter().take_while(move |l| l.0 < e).filter(move |l| l.1 > s).map(|l| l.2)
    }
}

struct Rescued<'a> {
    line: usize,
    contig: &'a str,
    gene: &'a str,
    exons: Vec<Iv>,
}

/// The first CAPR alignments (read, start) that show a junction of the transcript.
fn supporting(bam: &str, d: &Rescued) -> Result<Vec<(Vec<u8>, i64)>> {
    let mut v = Vec::new();
    let want: Vec<Iv> = rustle::introns_of(&d.exons).collect();
    if want.is_empty() {
        return Ok(v);
    }
    records_before(bam, d.contig, d.exons[0].0 as u64, 0, d.exons[d.exons.len() - 1].1 as u64, |r, start| {
        if v.len() < CAPR && r.flags().bits() & 0x804 == 0 && cigar_introns(start, r)?.0.iter().any(|i| want.contains(i)) {
            v.push((r.name().map(|n| n.to_vec()).unwrap_or_default(), start));
        }
        Ok(())
    })?;
    Ok(v)
}

pub fn rescue_group(gtf: &str, bam: &str, out_gtf: &str, out_tsv: &str) -> Result<()> {
    let text = rustle::read_text(gtf)?;
    let mut lines: Vec<std::borrow::Cow<str>> = text.split('\n').map(Into::into).collect();
    let (mut loci, mut rescued) = (Index::default(), IndexMap::<&str, Rescued>::new());
    for (i, l) in text.split('\n').enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !matches!(f[2], "transcript" | "exon") {
            continue;
        }
        let (t, gene) = (gtf_attr(f[8], "transcript_id").unwrap_or(""), || gtf_attr(f[8], "gene_id").unwrap_or(""));
        if f[2] == "exon" {
            if let Some(d) = rescued.get_mut(t) {
                d.exons.push((int(f[3])? - 1, int(f[4])?));
            }
        } else if f[8].contains("multicopy_rescue") {
            rescued.insert(t, Rescued { line: i, contig: f[0], gene: gene(), exons: Vec::new() });
        } else {
            loci.add(f[0], (int(f[3])? - 1, int(f[4])?, gene()));
        }
    }
    loci.0.values_mut().for_each(|v| v.0.sort_unstable());
    rescued.values_mut().for_each(|d| d.exons.sort_unstable());
    let support: Vec<Vec<(Vec<u8>, i64)>> = rescued.values().collect::<Vec<_>>().into_par_iter().map(|d| supporting(bam, d)).collect::<Result<_>>()?;
    let reads: std::collections::HashSet<&[u8]> = support.iter().flatten().map(|x| x.0.as_slice()).collect();
    let mut places: HashMap<Vec<u8>, Vec<Place>> = HashMap::new(); // in file order
    let contigs = contigs_of(bam)?;
    if !reads.is_empty() {
        let parts: Vec<Vec<(Vec<u8>, Place)>> = windows(&contigs, 5_000_000)
            .into_par_iter()
            .map(|(contig, lo, hi)| {
                let mut v = Vec::new();
                each_record(bam, contig, lo, hi, |r, start| {
                    let name: &[u8] = r.name().map(|n| n.as_ref()).unwrap_or(b"");
                    if reads.contains(name) && r.flags().bits() & 0x804 == 0 {
                        v.push((name.to_vec(), Place { contig, start, end: cigar_introns(start, r)?.1, ms: record_ms(r).unwrap_or(0), primary: !r.flags().is_secondary() }));
                    }
                    Ok(())
                })?;
                Ok(v)
            })
            .collect::<Result<_>>()?;
        for (name, p) in parts.into_iter().flatten() {
            places.entry(name).or_default().push(p);
        }
    }
    let mut tsv = String::from("transcript\tgene\treads\tgroup_loci\tgroup\n");
    let mut sizes = Vec::new();
    for ((t, d), sup) in rescued.iter().zip(&support) {
        let mut group: BTreeSet<&str> = sup.iter().flat_map(|(r, s)| others(places.get(r).map_or(&[], |v| v), d.contig, *s)).flat_map(|p| loci.at(&p).collect::<Vec<_>>()).collect();
        group.remove(d.gene);
        let g = if group.is_empty() { ".".to_string() } else { group.iter().copied().collect::<Vec<_>>().join(",") };
        sizes.push(group.len());
        lines[d.line] = format!("{}; rescue_group \"{g}\";", lines[d.line].trim_end().trim_end_matches(';')).into();
        tsv += &format!("{t}\t{}\t{}\t{}\t{g}\n", d.gene, sup.len(), group.len());
    }
    rustle::put_file(out_tsv, &tsv)?;
    rustle::put_file(out_gtf, &lines.join("\n"))?;
    println!("rescue_group: {} rescued transcripts, {} with another assembled locus in their group, {} with more than two -> {out_tsv}", rescued.len(), sizes.iter().filter(|s| **s > 0).count(), sizes.iter().filter(|s| **s > 2).count());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loci_under_an_alignment_and_the_order_of_the_other_alignments() {
        let mut x = Index::default();
        for l in [(10, 20, "A"), (15, 400, "B"), (500, 600, "C")] {
            x.add("c", l);
        }
        let p = |contig, start, end, ms, primary| Place { contig, start, end, ms, primary };
        let at = |c, s, e| x.at(&p(c, s, e, 0, true)).collect::<Vec<_>>();
        assert_eq!(at("c", 19, 30), ["A", "B"]);
        assert!(at("c", 450, 500).is_empty() && at("x", 1, 2).is_empty()); // touching is not under
        let r = [p("c", 5, 9, 50, true), p("c", 100, 200, 70, false), p("d", 1, 2, 90, false)];
        assert_eq!(others(&r, "c", 100), [r[0], r[2]]);
        assert!(others(&r, "c", 7).is_empty());
        let many: Vec<Place> = (0..9).map(|k| p("c", k, k + 1, 9, false)).collect();
        assert_eq!(others(&many, "c", 0), many[1..7]); // equal scores keep the file order, at most six
    }
}

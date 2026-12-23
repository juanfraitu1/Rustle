//! Per-sample read counts on a final assembly (docs/superpowers/specs/2026-11-02-multi-sample-design.md). A primary mapped read
//! is compatible with a transcript when its intron chain is a contiguous block of the transcript's chain and its first / last
//! exon ends lie within END_TOL_BP outside the matching transcript exons (a single-exon read: inside one transcript exon
//! +/- END_TOL_BP). Strand is not a filter. A read compatible with k transcripts is shared among them by `Split`.

pub const END_TOL_BP: i64 = 10;

pub struct Tx {
    pub id: String,
    pub gene: String,
    pub chrom: String,
    /// 0-based half-open, sorted
    pub exons: Vec<(i64, i64)>,
}

pub fn compatible(read: &[(i64, i64)], tx: &Tx) -> bool {
    let (t, m) = (&tx.exons, read.len());
    if m == 0 || t.len() < m {
        return false;
    }
    let (r0, r1) = (read[0].0, read[m - 1].1);
    if m == 1 {
        return t.iter().any(|&(a, b)| r0 >= a - END_TOL_BP && r1 <= b + END_TOL_BP);
    }
    // the read's first intron starts at read[0].1; find the transcript exon ending there
    (0..=t.len() - m).any(|k| {
        (0..m - 1).all(|i| t[k + i].1 == read[i].1 && t[k + i + 1].0 == read[i + 1].0)
            && r0 >= t[k].0 - END_TOL_BP
            && r1 <= t[k + m - 1].1 + END_TOL_BP
    })
}

/// Transcripts spanning more than LONG_BP are scanned separately, so one giant model does not widen every read's window.
const LONG_BP: i64 = 100_000;

/// How a read that fits several transcripts is shared among them.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Split {
    /// 1/k to each of the k transcripts it fits
    Even,
    /// EM on the transcript abundances, every fit weighted alike. An isoform whose reads all fit a longer one too
    /// gets nothing (the likelihood is highest with all of them on the longer one): kept for comparison only.
    Em,
    /// EM with an end term: a read end within END_FIT_BP of the transcript's end has density 1 / (2 END_FIT_BP + 1),
    /// any other end 1 / transcript length (a cut read may end anywhere). A read that spans a short isoform end to
    /// end is then far more likely its own than a cut read of a longer one.
    EmEnds,
}

impl std::str::FromStr for Split {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "even" => Ok(Split::Even),
            "em" => Ok(Split::Em),
            "em-ends" => Ok(Split::EmEnds),
            _ => Err(format!("--split must be even, em or em-ends (got '{s}')")),
        }
    }
}

pub const END_FIT_BP: i64 = 50;
const EM_MAX_ITER: usize = 1000;
/// stop when no transcript's count moves by more than this many reads in one round
const EM_TOL: f64 = 0.01;

/// Classes = (transcripts a read fits, each with its number of fitting ends 0..=2) -> reads. Returns counts per transcript.
fn em(classes: &[(Vec<(u32, u8)>, f64)], len: &[f64], split: Split) -> Vec<f64> {
    let w = (2 * END_FIT_BP + 1) as f64;
    // weight of a fit relative to "both ends cut": (L / w) per fitting end
    let wt = |&(t, f): &(u32, u8)| if split == Split::EmEnds { (len[t as usize].max(w) / w).powi(f as i32) / len[t as usize].max(w).powi(2) } else { 1.0 };
    let mut theta = vec![0.0; len.len()];
    for (k, n) in classes {
        for x in k {
            theta[x.0 as usize] += n / k.len() as f64;
        }
    }
    if split == Split::Even {
        return theta;
    }
    for _ in 0..EM_MAX_ITER {
        let mut next = vec![0.0; len.len()];
        for (k, n) in classes {
            let z: f64 = k.iter().map(|x| theta[x.0 as usize] * wt(x)).sum();
            if z > 0.0 {
                for x in k {
                    next[x.0 as usize] += n * theta[x.0 as usize] * wt(x) / z;
                }
            } else {
                for x in k {
                    next[x.0 as usize] += n / k.len() as f64;
                }
            }
        }
        let d = next.iter().zip(&theta).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        theta = next;
        if d < EM_TOL {
            break;
        }
    }
    theta
}

/// Per-transcript counts (same order as `txs`), reads seen, reads compatible. `reads`: (chrom, exons), streamed.
pub fn count(txs: &[Tx], reads: impl Iterator<Item = (String, Vec<(i64, i64)>)>, split: Split) -> (Vec<f64>, u64, u64) {
    use std::collections::HashMap;
    // per chrom: short transcripts (start, end, index) sorted by start, and the long ones
    let mut by: HashMap<&str, (Vec<(i64, i64, usize)>, Vec<(i64, i64, usize)>)> = HashMap::new();
    for (i, t) in txs.iter().enumerate() {
        let (s, e) = (t.exons[0].0, t.exons[t.exons.len() - 1].1);
        let v = by.entry(t.chrom.as_str()).or_default();
        if e - s > LONG_BP { v.1.push((s, e, i)) } else { v.0.push((s, e, i)) }
    }
    for v in by.values_mut() {
        v.0.sort_unstable();
    }
    let (mut seen, mut comp) = (0u64, 0u64);
    let mut classes: HashMap<Vec<(u32, u8)>, f64> = HashMap::new();
    let mut hits = Vec::new();
    for (chrom, ex) in reads {
        seen += 1;
        let Some((short, long)) = by.get(chrom.as_str()) else { continue };
        let (r0, r1) = (ex[0].0, ex[ex.len() - 1].1);
        hits.clear();
        let lo = short.partition_point(|x| x.0 < r0 - LONG_BP - END_TOL_BP);
        for &(s, e, i) in short[lo..].iter().take_while(|x| x.0 <= r1 + END_TOL_BP).chain(long.iter()) {
            if s <= r1 + END_TOL_BP && e >= r0 - END_TOL_BP && compatible(&ex, &txs[i]) {
                let fits = if split == Split::EmEnds { ((r0 - s).abs() <= END_FIT_BP) as u8 + ((r1 - e).abs() <= END_FIT_BP) as u8 } else { 0 };
                hits.push((i as u32, fits));
            }
        }
        if !hits.is_empty() {
            comp += 1;
            hits.sort_unstable();
            *classes.entry(hits.clone()).or_insert(0.0) += 1.0;
        }
    }
    // sorted: the sums of `em` depend on the order of the classes, and a hash map has another one in every run
    let mut classes: Vec<_> = classes.into_iter().collect();
    classes.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    let len: Vec<f64> = txs.iter().map(|t| t.exons.iter().map(|e| (e.1 - e.0) as f64).sum()).collect();
    (em(&classes, &len, split), seen, comp)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tx(e: &[(i64, i64)]) -> Tx {
        Tx { id: "t".into(), gene: "g".into(), chrom: "c".into(), exons: e.to_vec() }
    }

    #[test]
    fn chain_must_be_a_contiguous_block() {
        let r = [(100, 200), (300, 400)];
        assert!(compatible(&r, &tx(&[(50, 200), (300, 500)])));
        assert!(compatible(&r, &tx(&[(50, 200), (300, 500), (600, 700)])));
        assert!(!compatible(&r, &tx(&[(50, 200), (310, 500)])));
    }

    #[test]
    fn ends_within_ten_bp() {
        let r = [(100, 200), (300, 400)];
        assert!(compatible(&r, &tx(&[(95, 200), (300, 405)])));
        assert!(compatible(&r, &tx(&[(105, 200), (300, 400)])));
        assert!(!compatible(&r, &tx(&[(115, 200), (300, 400)])));
    }

    #[test]
    fn single_exon_read_inside_one_exon() {
        assert!(compatible(&[(120, 180)], &tx(&[(100, 200)])));
        assert!(!compatible(&[(120, 180)], &tx(&[(100, 150), (300, 400)])));
    }

    #[test]
    fn a_long_transcript_does_not_hide_short_ones_or_get_missed() {
        // review finding 4: a 2 Mb model on the contig; reads far from it still find their short transcript, and a read
        // inside the long model's last exon finds the long model
        let t = vec![tx(&[(0, 100), (1_999_000, 2_000_000)]), tx(&[(1_500_000, 1_500_200)])];
        let reads = vec![
            ("c".to_string(), vec![(1_500_050, 1_500_150)]),
            ("c".to_string(), vec![(1_999_100, 1_999_900)]),
        ];
        let (c, _, comp) = count(&t, reads.into_iter(), Split::Even);
        assert_eq!((c, comp), (vec![1.0, 1.0], 2));
    }

    #[test]
    fn a_read_on_two_transcripts_adds_half_to_each() {
        let t = vec![tx(&[(50, 200), (300, 500)]), tx(&[(80, 200), (300, 450)])];
        let (c, seen, comp) = count(&t, vec![("c".to_string(), vec![(100, 200), (300, 400)])].into_iter(), Split::Even);
        assert_eq!((c, seen, comp), (vec![0.5, 0.5], 1, 1));
    }

    /// long = three exons, short = its last two exons (a contained isoform). 10 reads only the long one explains,
    /// 6 reads that span the short one end to end, 2 cut reads that end inside both.
    fn contained() -> (Vec<Tx>, Vec<(String, Vec<(i64, i64)>)>) {
        let t = vec![tx(&[(0, 1000), (2000, 3000), (4000, 5000)]), tx(&[(2000, 3000), (4000, 5000)])];
        let mut r = vec![("c".to_string(), vec![(100, 1000), (2000, 3000), (4000, 5000)]); 10];
        r.extend(vec![("c".to_string(), vec![(2005, 3000), (4000, 4995)]); 6]);
        r.extend(vec![("c".to_string(), vec![(2500, 3000), (4000, 4990)]); 2]);
        (t, r)
    }

    #[test]
    fn even_split_gives_the_contained_isoform_half_of_the_shared_reads() {
        let (t, r) = contained();
        assert_eq!(count(&t, r.into_iter(), Split::Even).0, vec![14.0, 4.0]);
    }

    #[test]
    fn plain_em_starves_the_contained_isoform() {
        let (t, r) = contained();
        let c = count(&t, r.into_iter(), Split::Em).0;
        assert!(c[1] < 0.5 && (c[0] + c[1] - 18.0).abs() < 1e-6, "{c:?}");
    }

    #[test]
    fn the_same_reads_give_the_same_bits() {
        // 300 transcripts that share reads in thousands of ways: the hash order differs between two maps of one process
        let t: Vec<Tx> = (0..300).map(|i| tx(&[(i, 5000 + 7 * i)])).collect();
        let run = || count(&t, (0..4000i64).map(|i| ("c".to_string(), vec![(i * 13 % 400, 3000 + i * 37 % 4000)])), Split::EmEnds).0;
        let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(bits(run()), bits(run()));
    }

    #[test]
    fn em_with_ends_keeps_the_reads_that_span_the_contained_isoform() {
        let (t, r) = contained();
        let c = count(&t, r.into_iter(), Split::EmEnds).0;
        // the 6 end-to-end reads stay with the short isoform; the 2 cut reads go mostly to the long one (more abundant)
        assert!(c[1] > 5.5 && c[1] < 7.5 && (c[0] + c[1] - 18.0).abs() < 1e-6, "{c:?}");
    }
}

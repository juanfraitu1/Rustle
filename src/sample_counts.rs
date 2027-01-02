//! Per-sample read counts on a final assembly (docs/superpowers/specs/2026-11-02-multi-sample-design.md). A primary mapped read
//! is compatible with a transcript when its intron chain is a contiguous block of the transcript's chain and its first / last
//! exon ends lie within END_TOL_BP outside the matching transcript exons (a single-exon read: inside one transcript exon
//! +/- END_TOL_BP). Strand is not a filter. A read compatible with k transcripts is shared among them by `Split`.

use rustc_hash::FxHashMap;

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

/// How close a read that is NOT `compatible` comes to a transcript, 0 = not at all: its introns are a run of the transcript's
/// and it only runs past the transcript's own end; else the introns they share, when at least half of the read's; an
/// unspliced read: more than 80 % inside one exon.
fn nearness(read: &[(i64, i64)], tx: &Tx) -> usize {
    let (t, m) = (&tx.exons, read.len());
    let (r0, r1) = (read[0].0, read[m - 1].1);
    if m == 1 {
        return t.iter().any(|&(a, b)| 10 * (r1.min(b) - r0.max(a)) > 8 * (r1 - r0)) as usize;
    }
    let past_end = m <= t.len()
        && (0..=t.len() - m).any(|k| {
            (0..m - 1).all(|i| t[k + i].1 == read[i].1 && t[k + i + 1].0 == read[i + 1].0)
                && (k == 0 || r0 >= t[k].0 - END_TOL_BP)
                && (k + m == t.len() || r1 <= t[k + m - 1].1 + END_TOL_BP)
        });
    if past_end {
        return usize::MAX;
    }
    // exons are sorted, so are the introns: one merge pass
    let (mut i, mut j, mut shared) = (1, 1, 0);
    while i < m && j < t.len() {
        let (x, y) = ((read[i - 1].1, read[i].0), (t[j - 1].1, t[j].0));
        shared += (x == y) as usize;
        if x <= y { i += 1 } else { j += 1 }
    }
    if 2 * shared >= m - 1 { shared } else { 0 }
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
    /// EmEnds, and a read with a transcript's introns that only runs past that transcript's own end counts for it (row 2623)
    EmEndsPast,
    /// EmEnds, and a read that fits no transcript counts for the nearest ones (`nearness`, row 2623)
    EmEndsNear,
}

impl Split {
    fn ends(self) -> bool {
        matches!(self, Split::EmEnds | Split::EmEndsPast | Split::EmEndsNear)
    }
}

impl std::str::FromStr for Split {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "even" => Ok(Split::Even),
            "em" => Ok(Split::Em),
            "em-ends" => Ok(Split::EmEnds),
            "em-ends-past" => Ok(Split::EmEndsPast),
            "em-ends-near" => Ok(Split::EmEndsNear),
            _ => Err(format!("--split must be even, em, em-ends, em-ends-past or em-ends-near (got '{s}')")),
        }
    }
}

/// The transcripts a read fits at one place, each with its number of fitting ends.
pub type Hits = Vec<(u32, u8)>;

pub const END_FIT_BP: i64 = 50;
const EM_MAX_ITER: usize = 1000;
/// stop when no transcript's count moves by more than this many reads in one round
const EM_TOL: f64 = 0.01;

/// Classes = (transcripts a read fits, each with its number of fitting ends 0..=2) -> reads. Returns counts per transcript.
fn em(classes: &[(Vec<(u32, u8)>, f64)], len: &[f64], split: Split) -> Vec<f64> {
    let w = (2 * END_FIT_BP + 1) as f64;
    // weight of a fit relative to "both ends cut": (L / w) per fitting end
    let wt = |&(t, f): &(u32, u8)| if split.ends() { (len[t as usize].max(w) / w).powi(f as i32) / len[t as usize].max(w).powi(2) } else { 1.0 };
    let mut em = crate::em::Classes::default();
    for (k, n) in classes {
        em.push(*n, k.iter().map(|x| (x.0 as usize, wt(x), n / k.len() as f64)));
    }
    em.run(&vec![0.0; len.len()], if split == Split::Even { 0 } else { EM_MAX_ITER }, EM_TOL, |n, t, w, z| n * t * w / z).0
}

/// The transcripts by contig: (start, end, index) of the short ones by start, and the long ones.
pub struct Finder<'a> {
    txs: &'a [Tx],
    by: FxHashMap<&'a str, (Vec<(i64, i64, usize)>, Vec<(i64, i64, usize)>)>,
}

/// Reads by what they fit, for each of the splits asked for; tallies of parts of a BAM add up.
#[derive(Default)]
pub struct Tally {
    pub seen: u64,
    /// per split: reads that fit a transcript, and the classes
    by_split: Vec<(u64, FxHashMap<Vec<(u32, u8)>, f64>)>,
}

/// Row 2708. Spliced transcripts at different places that one tied read fits with its whole intron chain are copies of one isoform (`whole`: per tied
/// read its transcripts; `reads`: id -> reads with the whole chain, a tied one counted at every copy). Returned, id -> (copies, different reads):
/// the groups with fewer than two different reads per copy, where the same reads carried more than one copy over the two-read minimum.
pub fn unresolved_copies(txs: &[Tx], whole: &[Vec<u32>], reads: &std::collections::HashMap<String, usize>) -> std::collections::HashMap<String, (usize, usize)> {
    type Copy<'a> = (&'a str, Vec<(i64, i64)>); // contig and introns: transcripts that differ only in their ends are one copy
    let copy = |t: u32| -> Copy { let x = &txs[t as usize]; (x.chrom.as_str(), x.exons.windows(2).map(|e| (e[0].1, e[1].0)).collect()) };
    let mut index: FxHashMap<Copy, usize> = Default::default();
    let mut members: Vec<(std::collections::BTreeSet<u32>, usize)> = Vec::new(); // per copy its transcripts and tied reads
    let mut group: Vec<usize> = Vec::new();
    let mut first = Vec::with_capacity(whole.len()); // a copy of each tied read
    for r in whole {
        let mut at: Vec<usize> = Vec::new();
        for &t in r {
            let i = *index.entry(copy(t)).or_insert(members.len());
            if i == members.len() {
                members.push(Default::default());
                group.push(i);
            }
            members[i].0.insert(t);
            at.push(i);
        }
        at.sort_unstable();
        at.dedup();
        at.iter().for_each(|&i| members[i].1 += 1);
        at.windows(2).for_each(|w| crate::uf_union(&mut group, w[0], w[1]));
        first.extend(at.first());
    }
    let mut total = vec![(0usize, 0usize); members.len()]; // per group: copies, different reads
    for i in first {
        total[crate::uf_find(&mut group, i)].1 += 1;
    }
    for (i, (ts, tied)) in members.iter().enumerate() {
        let most = ts.iter().filter_map(|&t| reads.get(&txs[t as usize].id)).max().copied().unwrap_or(0);
        let g = &mut total[crate::uf_find(&mut group, i)];
        *g = (g.0 + 1, g.1 + most.saturating_sub(*tied));
    }
    let mut out = std::collections::HashMap::new();
    for (i, (ts, _)) in members.iter().enumerate() {
        let (copies, n) = total[crate::uf_find(&mut group, i)];
        if copies > 1 && n < 2 * copies {
            out.extend(ts.iter().map(|&t| (txs[t as usize].id.clone(), (copies, n))));
        }
    }
    out
}

/// (gene, other gene) -> the part of the gene's count that comes from reads that fit the other gene equally well; other gene `*` = any
pub type Shared<'a> = std::collections::BTreeMap<(&'a str, &'a str), f64>;

/// Adds one tied read, `at` = its hits per place: each place gives its genes an equal share of the read, as `Tally::tied` does.
pub fn share_genes<'a>(txs: &'a [Tx], at: &[&Hits], out: &mut Shared<'a>) {
    let genes: Vec<std::collections::BTreeSet<&str>> = at.iter().filter(|h| !h.is_empty()).map(|h| h.iter().map(|x| txs[x.0 as usize].gene.as_str()).collect()).collect();
    let all: std::collections::BTreeSet<&str> = genes.iter().flatten().copied().collect();
    for &g in genes.iter().flatten().filter(|_| all.len() > 1) {
        for h in all.iter().copied().filter(|h| *h != g).chain(["*"]) {
            *out.entry((g, h)).or_default() += 1.0 / genes.len() as f64;
        }
    }
}

impl Tally {
    /// One read with several equally good places, `at` = per place its hits per split: shared equally over those where it fits a transcript
    /// (row 2668; the aligner's choice of the primary among them is arbitrary).
    pub fn tied(&mut self, at: &[Vec<Hits>], n_splits: usize) {
        self.seen += 1;
        self.by_split.resize_with(n_splits, Default::default);
        for (s, (comp, classes)) in self.by_split.iter_mut().enumerate() {
            let fits: Vec<&Hits> = at.iter().map(|p| &p[s]).filter(|h| !h.is_empty()).collect();
            *comp += !fits.is_empty() as u64;
            let share = 1.0 / fits.len() as f64;
            fits.into_iter().for_each(|h| *classes.entry(h.clone()).or_default() += share);
        }
    }

    pub fn add(&mut self, o: Tally) {
        self.seen += o.seen;
        self.by_split.resize_with(self.by_split.len().max(o.by_split.len()), Default::default);
        for (a, b) in self.by_split.iter_mut().zip(o.by_split) {
            a.0 += b.0;
            b.1.into_iter().for_each(|(k, n)| *a.1.entry(k).or_default() += n);
        }
    }
}

impl<'a> Finder<'a> {
    pub fn new(txs: &'a [Tx]) -> Self {
        let mut by: FxHashMap<&str, (Vec<_>, Vec<_>)> = Default::default();
        for (i, t) in txs.iter().enumerate() {
            let (s, e) = (t.exons[0].0, t.exons[t.exons.len() - 1].1);
            let v = by.entry(t.chrom.as_str()).or_default();
            if e - s > LONG_BP { v.1.push((s, e, i)) } else { v.0.push((s, e, i)) }
        }
        by.values_mut().for_each(|v| v.0.sort_unstable());
        Finder { txs, by }
    }

    /// One read, by its exons.
    pub fn read(&self, chrom: &str, ex: &[(i64, i64)], splits: &[Split], out: &mut Tally) {
        out.seen += 1;
        out.by_split.resize_with(splits.len(), Default::default);
        for (hits, (comp, classes)) in self.hits(chrom, ex, splits).into_iter().zip(&mut out.by_split) {
            if !hits.is_empty() {
                *comp += 1;
                *classes.entry(hits).or_default() += 1.0;
            }
        }
    }

    /// Per split the transcripts an alignment fits.
    pub fn hits(&self, chrom: &str, ex: &[(i64, i64)], splits: &[Split]) -> Vec<Hits> {
        let Some((short, long)) = self.by.get(chrom) else { return vec![Hits::new(); splits.len()] };
        let (r0, r1) = (ex[0].0, ex[ex.len() - 1].1);
        let lo = short.partition_point(|x| x.0 < r0 - LONG_BP - END_TOL_BP);
        let near = || short[lo..].iter().take_while(|x| x.0 <= r1 + END_TOL_BP).chain(long.iter()).filter(|x| x.0 <= r1 + END_TOL_BP && x.1 >= r0 - END_TOL_BP);
        let fitting: Vec<(i64, i64, usize)> = near().filter(|x| compatible(ex, &self.txs[x.2])).copied().collect();
        let of = |split: &Split| {
            let fits = |s: i64, e: i64| if split.ends() { ((r0 - s).abs() <= END_FIT_BP) as u8 + ((r1 - e).abs() <= END_FIT_BP) as u8 } else { 0 };
            let mut hits: Hits = fitting.iter().map(|&(s, e, i)| (i as u32, fits(s, e))).collect();
            if hits.is_empty() && matches!(split, Split::EmEndsPast | Split::EmEndsNear) {
                let mut best = if *split == Split::EmEndsPast { usize::MAX } else { 1 };
                for &(s, e, i) in near() {
                    let n = nearness(ex, &self.txs[i]);
                    if n > best {
                        hits.clear();
                        best = n;
                    }
                    if n == best {
                        hits.push((i as u32, fits(s, e)));
                    }
                }
            }
            hits.sort_unstable();
            hits
        };
        splits.iter().map(of).collect()
    }

    /// Per split the counts per transcript (order of `txs`) and the reads that fit one.
    pub fn counts(&self, t: Tally, splits: &[Split]) -> Vec<(Vec<f64>, u64)> {
        let len: Vec<f64> = self.txs.iter().map(|t| t.exons.iter().map(|e| (e.1 - e.0) as f64).sum()).collect();
        let mut by_split = t.by_split;
        by_split.resize_with(splits.len(), Default::default); // no read at all
        by_split
            .into_iter()
            .zip(splits)
            .map(|((comp, classes), split)| {
                // sorted: the sums of `em` depend on the order of the classes
                let mut classes: Vec<_> = classes.into_iter().collect();
                classes.sort_unstable_by(|a, b| a.0.cmp(&b.0));
                (em(&classes, &len, *split), comp)
            })
            .collect()
    }
}

/// Counts per transcript, reads seen, reads that fit one. `reads`: (chrom, exons).
#[cfg(test)]
fn count(txs: &[Tx], reads: impl Iterator<Item = (String, Vec<(i64, i64)>)>, split: Split) -> (Vec<f64>, u64, u64) {
    let (f, mut t) = (Finder::new(txs), Tally::default());
    reads.for_each(|(c, ex)| f.read(&c, &ex, &[split], &mut t));
    let seen = t.seen;
    let (c, comp) = f.counts(t, &[split]).remove(0);
    (c, seen, comp)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tx(e: &[(i64, i64)]) -> Tx {
        Tx { id: "t".into(), gene: "g".into(), chrom: "c".into(), exons: e.to_vec() }
    }

    #[test]
    fn a_tied_read_is_shared_over_its_places() {
        let h = |t: u32| vec![vec![(t, 2u8)]];
        let len = [tx(&[(0, 100)]), tx(&[(200, 300)]), tx(&[(400, 500)])];
        let f = Finder::new(&len);
        let mut t = Tally::default();
        f.read("c", &[(0, 100)], &[Split::EmEnds], &mut t); // a read of its own at the first
        t.tied(&[h(0), h(1), vec![Hits::new()]], 1); // three places, transcripts at two
        t.tied(&[vec![Hits::new()]], 1); // no transcript at any place
        assert_eq!((t.seen, f.counts(t, &[Split::EmEnds]).remove(0)), (3, (vec![1.5, 0.5, 0.0], 2)));
    }

    #[test]
    fn copies_without_two_reads_each_are_unresolved() {
        let t = |id: &str, at: i64| Tx { id: id.into(), ..tx(&[(at, at + 100), (at + 200, at + 300)]) };
        let txs = [t("a", 0), t("b", 1000), t("c", 2000), t("d", 3000), t("e", 4000)];
        let n = |v: &[(&str, usize)]| v.iter().map(|x| (x.0.to_string(), x.1)).collect::<std::collections::HashMap<_, _>>();
        let two = vec![vec![0, 1], vec![1, 0]]; // CFC1: the same two reads at both copies
        let got = unresolved_copies(&txs, &two, &n(&[("a", 2), ("b", 2), ("c", 2)]));
        assert_eq!((got.len(), got["a"], got["b"]), (2, (2, 2), (2, 2)));
        // two reads that only b has: four different reads for two copies
        assert!(unresolved_copies(&txs, &two, &n(&[("a", 2), ("b", 4)])).is_empty());
        // a chain of ties is one group; a read tied to no second transcript makes none
        let got = unresolved_copies(&txs, &[vec![0, 1], vec![1, 2], vec![0, 2], vec![3], vec![]], &n(&[("a", 2), ("b", 2), ("c", 2), ("d", 1)]));
        assert_eq!((got.len(), got["c"]), (3, (3, 3)));
    }

    #[test]
    fn genes_that_share_reads_are_recorded_with_their_part() {
        let t: Vec<Tx> = ["a", "a", "b", "c"].iter().map(|g| Tx { gene: g.to_string(), ..tx(&[(0, 100)]) }).collect();
        let h = |i: &[u32]| i.iter().map(|&i| (i, 2u8)).collect::<Hits>();
        let mut s = Shared::new();
        share_genes(&t, &[&h(&[0, 1]), &h(&[2])], &mut s);
        share_genes(&t, &[&h(&[0]), &h(&[2]), &h(&[3]), &h(&[])], &mut s);
        share_genes(&t, &[&h(&[0]), &h(&[1])], &mut s); // two places in one gene
        let third = 1.0 / 3.0;
        assert_eq!(s, Shared::from([(("a", "*"), 0.5 + third), (("a", "b"), 0.5 + third), (("a", "c"), third), (("b", "*"), 0.5 + third), (("b", "a"), 0.5 + third), (("b", "c"), third), (("c", "*"), third), (("c", "a"), third), (("c", "b"), third)]));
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

    #[test]
    fn a_read_that_fits_no_transcript_counts_for_the_nearest() {
        let t = vec![tx(&[(100, 200), (300, 400), (500, 600)]), tx(&[(100, 200), (300, 400), (700, 800)])];
        let n = |e: &[(i64, i64)], s| { let (c, _, k) = count(&t, std::iter::once(("c".to_string(), e.to_vec())), s); (c, k) };
        let past = [(20, 200), (300, 400), (500, 590)]; // starts 80 bases before the model
        assert_eq!(n(&past, Split::EmEnds), (vec![0.0, 0.0], 0));
        assert_eq!(n(&past, Split::EmEndsNear), (vec![1.0, 0.0], 1));
        assert_eq!(n(&past, Split::EmEndsPast), (vec![1.0, 0.0], 1));
        assert_eq!(n(&[(100, 200), (300, 400), (420, 470)], Split::EmEndsPast).1, 0);
        assert_eq!(n(&[(100, 200), (300, 400), (420, 470)], Split::EmEndsNear), (vec![0.5, 0.5], 1)); // one of two introns, on both
        assert_eq!(n(&[(100, 190), (300, 400), (505, 600)], Split::EmEndsNear).1, 0); // no intron shared
        assert_eq!(n(&[(100, 200), (300, 440), (460, 480), (490, 600)], Split::EmEndsNear).1, 0); // one of three
        assert_eq!(n(&[(710, 815)], Split::EmEndsNear), (vec![0.0, 1.0], 1)); // 90 of 105 bases inside the exon
        assert_eq!(n(&[(780, 880)], Split::EmEndsNear).1, 0);
        // a read that fits is counted as before
        assert_eq!(n(&[(100, 200), (300, 400), (500, 600)], Split::EmEndsNear), n(&[(100, 200), (300, 400), (500, 600)], Split::EmEnds));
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

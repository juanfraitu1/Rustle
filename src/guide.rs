//! Guided mode (register 1622, docs/PREREG_guided_assembly_2026-11-10.md, rule G1d): a guide GTF applied to a finished
//! de novo assembly. Guide chains with a full-chain primary alignment are added; de novo multi-exon chains outside the guide
//! are dropped when they are a fragment or an intron-retaining version of a guide chain, need NEW_INTRON_READS when they put
//! a new intron beside guide introns, and NOVEL_READS otherwise. Single-exon models and chains in the guide pass unchanged.

use std::collections::{HashMap, HashSet};

pub const NEW_INTRON_READS: u32 = 10;
pub const NOVEL_READS: u32 = 3;
/// Bases a read end may run into a path's neighbouring intron and still fit it (register 2327, the window of the junction snap).
pub const END_TOL: i64 = 10;

/// Shortest gap between two exons of a guide transcript that is read as an intron (as in `rustle psi`).
pub const MIN_INTRON: i64 = 20;

/// Default since 2026-12-29 (user; register 2680; `RUSTLE_GUIDE_CLOSE_GAPS=0` = off): joins sorted exons less than MIN_INTRON apart. RefSeq splits an exon by a
/// gap of 1 or 2 bases to repair a reading frame; as an intron no read can carry it.
pub fn close_gaps(exons: &mut Vec<(i64, i64)>) {
    exons.dedup_by(|b, a| b.0 - a.1 < MIN_INTRON && {
        a.1 = a.1.max(b.1);
        true
    });
}

/// Introns, 0-based half-open, sorted.
pub type Chain = Vec<(i64, i64)>;

pub fn chain(exons: &[(i64, i64)]) -> Chain {
    crate::introns_of(&exons).collect()
}

/// The guide's multi-exon chains on one (chrom, strand), indexed by intron.
#[derive(Default)]
pub struct GuideSet {
    pub chains: HashSet<Chain>,
    by_intron: HashMap<(i64, i64), Vec<Chain>>,
}

impl GuideSet {
    pub fn insert(&mut self, ch: Chain) {
        if !ch.is_empty() && self.chains.insert(ch.clone()) {
            for i in &ch {
                self.by_intron.entry(*i).or_default().push(ch.clone());
            }
        }
    }

    /// Guide chains that `ch` is a contiguous run of.
    pub fn containers<'a>(&'a self, ch: &'a Chain) -> impl Iterator<Item = &'a Chain> {
        ch.first().and_then(|i| self.by_intron.get(i)).into_iter().flatten().filter(move |g| within(ch, g, true))
    }

    pub fn has_intron(&self, i: &(i64, i64)) -> bool {
        self.by_intron.contains_key(i)
    }
}

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum Verdict {
    /// single-exon, or its chain is a guide chain
    Keep,
    /// contiguous run of a guide chain
    Fragment,
    /// a guide chain with one or more introns left out
    Retained,
    /// new intron beside guide introns, reads below NEW_INTRON_READS
    NewIntronLow,
    /// outside the guide, reads below NOVEL_READS
    NovelLow,
}

/// `ch` taken from `g` in order (introns may be skipped); `contiguous`: no skipping.
fn within(ch: &Chain, g: &Chain, contiguous: bool) -> bool {
    if contiguous {
        return g.windows(ch.len()).any(|w| w == ch.as_slice());
    }
    let mut it = g.iter();
    ch.iter().all(|i| it.any(|j| j == i))
}

/// The verdict for a de novo model with this chain and read count; `guide` = the guide on the model's (chrom, strand).
pub fn verdict(guide: Option<&GuideSet>, ch: &Chain, reads: u32) -> Verdict {
    let floor = |r: u32| if r >= NOVEL_READS { Verdict::Keep } else { Verdict::NovelLow };
    if ch.is_empty() {
        return Verdict::Keep;
    }
    let Some(gs) = guide else { return floor(reads) };
    if gs.chains.contains(ch) {
        return Verdict::Keep;
    }
    let n = ch.iter().filter(|i| gs.by_intron.contains_key(i)).count();
    if n == ch.len() {
        if gs.containers(ch).next().is_some() {
            return Verdict::Fragment;
        }
        // every guide chain that could contain `ch` holds its first intron
        if gs.by_intron[&ch[0]].iter().any(|g| within(ch, g, false)) {
            return Verdict::Retained;
        }
        return floor(reads);
    }
    if n > 0 {
        return if reads >= NEW_INTRON_READS { Verdict::Keep } else { Verdict::NewIntronLow };
    }
    floor(reads)
}

/// Opt-in `RUSTLE_GUIDE_PARTIAL=1` (register 2327, Amendment 2): a read with intron chain `ch` aligned over `start..end` fits
/// path `g` at intron `j` when the chain is a contiguous run of the path from there and neither read end runs more than
/// END_TOL bases into the path's neighbouring intron. A guide chain no read carries whole is added when a primary read fits
/// it and no other path (guide chains plus assembled chains the guide does not explain).
pub fn fits(g: &Chain, j: usize, ch: &Chain, start: i64, end: i64) -> bool {
    let k = j + ch.len();
    k <= g.len() && g[j..k] == ch[..] && (j == 0 || start >= g[j - 1].1 - END_TOL) && (k == g.len() || end <= g[k].0 + END_TOL)
}

/// Default since 2026-12-10 (user; register 2328, the gate of StringTie -G; `RUSTLE_GUIDE_JUNCTIONS=0` = off): a guide chain no read carries whole is added
/// when every one of its introns is in a primary read (`seen`) and `fit` >= 1 primary reads fit it (other paths or not).
pub fn gated(g: &Chain, seen: &crate::types::HashSet<(i64, i64)>, fit: u32) -> bool {
    fit > 0 && g.iter().all(|x| seen.contains(x))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_junction_gate_needs_every_intron_seen_and_a_fitting_read() {
        let g: Chain = vec![(100, 200), (300, 400)];
        let seen: crate::types::HashSet<(i64, i64)> = g.iter().copied().collect();
        assert!(gated(&g, &seen, 1));
        assert!(!gated(&g, &seen, 0), "no read fits it");
        assert!(!gated(&g, &[(100, 200)].into_iter().collect(), 5), "one intron is in no read");
    }

    fn set(chains: &[&[(i64, i64)]]) -> GuideSet {
        let mut g = GuideSet::default();
        chains.iter().for_each(|c| g.insert(c.to_vec()));
        g
    }
    fn guide() -> GuideSet {
        set(&[&[(10, 20), (30, 40), (50, 60)], &[(10, 20), (50, 60)]])
    }

    #[test]
    fn guide_chains_and_single_exon_models_pass_at_any_support() {
        let g = guide();
        assert_eq!(verdict(Some(&g), &vec![(10, 20), (50, 60)], 1), Verdict::Keep);
        assert_eq!(verdict(Some(&g), &vec![], 1), Verdict::Keep);
    }

    #[test]
    fn a_contiguous_run_of_a_guide_chain_is_a_fragment_whatever_its_reads() {
        assert_eq!(verdict(Some(&guide()), &vec![(30, 40), (50, 60)], 500), Verdict::Fragment);
    }

    #[test]
    fn a_guide_chain_minus_an_intron_is_retained_unless_that_is_itself_a_guide_chain() {
        let g = set(&[&[(10, 20), (30, 40), (50, 60), (70, 80)]]);
        assert_eq!(verdict(Some(&g), &vec![(10, 20), (50, 60)], 500), Verdict::Retained);
        assert_eq!(verdict(Some(&g), &vec![(50, 60), (10, 20)], 500), Verdict::Keep); // not in the guide's order: novel
    }

    #[test]
    fn a_new_intron_beside_guide_introns_needs_ten_reads() {
        let g = guide();
        assert_eq!(verdict(Some(&g), &vec![(10, 20), (33, 40)], 9), Verdict::NewIntronLow);
        assert_eq!(verdict(Some(&g), &vec![(10, 20), (33, 40)], 10), Verdict::Keep);
    }

    #[test]
    fn chains_with_no_guide_intron_need_three_reads() {
        let g = guide();
        assert_eq!(verdict(Some(&g), &vec![(100, 200)], 2), Verdict::NovelLow);
        assert_eq!(verdict(Some(&g), &vec![(100, 200)], 3), Verdict::Keep);
        assert_eq!(verdict(None, &vec![(100, 200)], 2), Verdict::NovelLow);
    }

    #[test]
    fn a_read_fits_a_path_as_a_run_whose_ends_stay_out_of_the_next_introns() {
        let g: Chain = vec![(100, 200), (300, 400), (500, 600)];
        let ch: Chain = vec![(300, 400)];
        assert!(fits(&g, 1, &ch, 250, 450));
        assert!(fits(&g, 1, &ch, 190, 510)); // END_TOL bases into either neighbouring intron
        assert!(!fits(&g, 1, &ch, 189, 450) && !fits(&g, 1, &ch, 250, 511));
        assert!(!fits(&g, 0, &ch, 250, 450) && !fits(&g, 2, &vec![(500, 600), (700, 800)], 450, 900));
        assert!(fits(&g, 0, &g, 0, 9999)); // the whole path: no neighbouring intron on either side
    }

    #[test]
    fn chain_is_the_gaps_between_sorted_exons() {
        assert_eq!(chain(&[(0, 10), (20, 30), (40, 50)]), vec![(10, 20), (30, 40)]);
        assert!(chain(&[(0, 10)]).is_empty());
    }
}

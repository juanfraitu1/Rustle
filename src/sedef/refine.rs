//! Stage 3: per-block refinement -- strand, exact boundaries, identity.
//!
//! Stage 2 blocks are quantised to the window grid and their identity
//! estimate measures k-mer mass, not collinearity, so mosaic hubs inflate
//! it. This stage re-examines each block's two sequences directly:
//!
//! 1. **Anchors** -- shared canonical k-mers between A and B (canonical =
//!    strand-agnostic, so they serve both orientations), with a
//!    too-common filter like stage 1.
//! 2. **Anchor chaining in BOTH strand spaces** -- the same anchor list is
//!    walked once with B in forward coordinates and once with B
//!    reverse-complemented; each run must advance both coordinates by at
//!    most `max_gap` bp with per-step diagonal drift <= `diag_bin`. The
//!    winning space declares the strand -- collinearity, not voting.
//! 3. **Boundaries + identity** -- the best run's extent gives bp-exact
//!    coordinates on both sides; identity is anchor-interval coverage
//!    averaged over both spans, which only collinear matching sequence
//!    satisfies (mosaic blocks deflate to their real core).
//!
//! Cost per block is O(lenA + lenB) hashing -- no alignment is run, so the
//! whole stage stays laptop-cheap.

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::collections::HashMap;

use crate::sedef::anchors::BlockAnchors;
use crate::sedef::chain::Block;
use crate::sedef::kmer::for_each_kmer;

pub struct RefineParams {
    pub k: usize,
    /// Max bp gap between consecutive anchors inside a run.
    pub max_gap: u64,
    /// Per-step diagonal drift tolerance in bp (also the bin width).
    pub diag_bin: i64,
    /// Blocks refining to a shorter span than this are flagged.
    pub min_span: u64,
    /// Max anchor pairs emitted per k-mer hash; higher-multiplicity hashes
    /// are deterministically subsampled instead of truncated (truncation
    /// starves late positions in satellite arrays).
    pub max_pairs: u64,
    /// Scan v2 (SEDEF's final filter, stats_main.cc): an ok pair, with the other pieces of its duplication, needs at least
    /// this many uppercase (unmasked) bases on each side and this many aligned matches between uppercase bases; otherwise
    /// it is a `repeat` record. 0 disables
    /// the filter.
    pub min_uppercase: u64,
    /// Scan v2: a chain whose alignment identity is below this (percent) is not a pair and shadows no other chain.
    pub min_identity: f64,
    /// Scan v4: SEDEF's long joins in `join_chains` (v3's chains kept as fallback candidates).
    pub long_joins: bool,
    /// Scan v4: the unmasked filter sums the pieces of one duplication across the whole genome (`genome_filter`), not
    /// within one block.
    pub genome_groups: bool,
    /// Scan v5: one SEDEF BED row per collinear run of a duplication's pieces (`merge_rows`), with the stretches between
    /// them aligned; needs `genome_groups`.
    pub merge_rows: bool,
    /// Scan v5.2: bases refined around each block on every side (SEDEF's MAX_EXTEND, 15 kb; 0 = the block only), seeding
    /// in the flanks through unmasked bases only (unmasked flanks made satellite-flanked blocks take 45 min, SDSCAN5).
    pub block_pad: usize,
    /// Scan v5: pairs kept from a block whose two sides overlap (a tandem array against itself), most A coverage first.
    pub tandem_pairs: usize,
}

pub struct Refined {
    pub chr_a: String,
    pub ra0: u64,
    pub ra1: u64,
    pub chr_b: String,
    pub rb0: u64,
    pub rb1: u64,
    pub strand: char,
    pub anchors: usize,
    pub est_id: f64,
    /// Refined coordinates are trustworthy (enough anchors/span).
    pub ok: bool,
    /// A and B intervals are (nearly) the same locus -- tandem-overlap
    /// artifact rather than an interlocus duplication.
    pub self_pair: bool,
    /// Scan v2: an otherwise ok pair below `min_uppercase` (made of soft-masked repeats).
    pub repeat: bool,
    /// Scan v4: (unmasked matches, unmasked bases on A, on B) of an ok record, for `genome_filter`.
    pub up: (u64, u64, u64),
    /// Stage-2 identity for comparison.
    pub stage2_id: f64,
    /// Scan v4: an ok record's alignment as SEDEF's final.bed row: (start_a, end_a, start_b, end_b) of the aligned
    /// stretch (B forward) and columns 7-34 (`sedef_bed_columns`).
    pub bed: Option<(u64, u64, u64, u64, String)>,
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Union length of half-open intervals.
pub fn covered_len(intervals: &[(u64, u64)]) -> u64 {
    if intervals.is_empty() {
        return 0;
    }
    let mut v: Vec<(u64, u64)> = intervals.to_vec();
    v.sort_unstable();
    let mut total = 0u64;
    let (mut cs, mut ce) = v[0];
    for &(s, e) in &v[1..] {
        if s <= ce {
            ce = ce.max(e);
        } else {
            total += ce - cs;
            cs = s;
            ce = e;
        }
    }
    total + (ce - cs)
}

fn get_seq<'a>(seqs: &'a HashMap<String, Vec<u8>>, chr: &str) -> Option<&'a [u8]> {
    seqs.get(chr).map(|v| v.as_slice()).or_else(|| {
        // Block names are full FASTA headers; fall back to the first token.
        let first = chr.split_whitespace().next()?;
        seqs.get(first).map(|v| v.as_slice())
    })
}

/// One anchor run: consecutive collinear shared k-mers.
pub struct Run {
    pub pts: Vec<(u32, u32)>, // (posA, posB-in-current-strand-space)
    pub cov_a: u64,
    pub cov_b: u64,
    pub span_a: u64,
    pub span_b: u64,
}

/// Extract shared canonical k-mer anchor pairs between two sequences.
/// Emission per hash is capped by interleaved subsampling so late
/// positions in satellite arrays are not starved.
pub fn extract_anchors(sa: &[u8], sb: &[u8], k: usize, max_pairs: u64) -> Vec<(u32, u32)> {
    let mut pos: FxHashMap<u64, Vec<u32>> = FxHashMap::default();
    for_each_kmer(sa, k, |pa, h| {
        pos.entry(h).or_default().push(pa as u32);
    });
    let mut cnt_b: FxHashMap<u64, u64> = FxHashMap::default();
    for_each_kmer(sb, k, |_, h| {
        if pos.contains_key(&h) {
            *cnt_b.entry(h).or_insert(0) += 1;
        }
    });
    let mut seen_b: FxHashMap<u64, u64> = FxHashMap::default();
    let mut anchors: Vec<(u32, u32)> = Vec::new();
    for_each_kmer(sb, k, |pb, h| {
        let Some(v) = pos.get(&h) else { return };
        let i = *seen_b.entry(h).or_insert(0);
        seen_b.insert(h, i + 1);
        let prod = v.len() as u64 * cnt_b[&h];
        let stride = prod.div_ceil(max_pairs).max(1);
        for (j, &pa) in v.iter().enumerate() {
            if (i * v.len() as u64 + j as u64) % stride == 0 {
                anchors.push((pa, pb as u32));
            }
        }
    });
    anchors
}

/// Union length of k-mer intervals given run points in ascending `pa`
/// order (runs are pushed one point per A-position, sorted).
fn cov_pa(pts: &[(u32, i64)], k: usize) -> u64 {
    let mut total = 0u64;
    let mut cs = 0u64;
    let mut ce = 0u64;
    let mut first = true;
    for &(pa, _) in pts {
        let (s, e) = (pa as u64, pa as u64 + k as u64);
        if first {
            cs = s;
            ce = e;
            first = false;
        } else if s <= ce {
            ce = ce.max(e);
        } else {
            total += ce - cs;
            cs = s;
            ce = e;
        }
    }
    if !first {
        total += ce - cs;
    }
    total
}

/// Union length of intervals [s, s+k) from arbitrary start positions.
fn cov_starts(starts: &mut Vec<u64>, k: u64) -> u64 {
    starts.sort_unstable();
    let mut total = 0u64;
    let mut cs = 0u64;
    let mut ce = 0u64;
    let mut first = true;
    for &s in starts.iter() {
        let e = s + k;
        if first {
            cs = s;
            ce = e;
            first = false;
        } else if s <= ce {
            ce = ce.max(e);
        } else {
            total += ce - cs;
            cs = s;
            ce = e;
        }
    }
    if !first {
        total += ce - cs;
    }
    total
}

fn flush_run(
    run: &mut Vec<(u32, i64)>,
    best_pts: &mut Vec<(u32, u32)>,
    best_cov: &mut u64,
    k: usize,
) {
    if run.len() < 3 {
        run.clear();
        return;
    }
    let cov = cov_pa(run, k);
    if cov > *best_cov {
        *best_cov = cov;
        *best_pts = run.iter().map(|&(pa, pb)| (pa, pb as u32)).collect();
    }
    run.clear();
}

/// The run of `runs` with the most A coverage (the first on ties): scan v1's refined core, and decompose's peeling step.
pub fn best_run(
    anchors: &[(u32, u32)],
    k: usize,
    max_gap: u64,
    diag_bin: i64,
    pb_map: impl Fn(u32) -> i64,
) -> Option<Run> {
    let mut best_pts: Vec<(u32, u32)> = Vec::new();
    let mut best_cov = 0u64;
    for mut run in runs(anchors, k, max_gap, diag_bin, pb_map) {
        flush_run(&mut run, &mut best_pts, &mut best_cov, k);
    }
    if best_pts.is_empty() {
        return None;
    }
    let pa_min = best_pts.first().unwrap().0 as u64;
    let pa_max = best_pts.last().unwrap().0 as u64 + k as u64;
    let mut scratch: Vec<u64> = best_pts.iter().map(|&(_, pb)| pb as u64).collect();
    let pb_min = *scratch.iter().min().unwrap();
    let pb_max = scratch.iter().max().unwrap() + k as u64;
    let cov_a = cov_pa(
        &best_pts
            .iter()
            .map(|&(pa, pb)| (pa, pb as i64))
            .collect::<Vec<_>>(),
        k,
    );
    let cov_b = cov_starts(&mut scratch, k as u64);
    Some(Run {
        pts: best_pts,
        cov_a,
        cov_b,
        span_a: pa_max - pa_min,
        span_b: pb_max - pb_min,
    })
}

/// Every run of the walker below with at least 3 points, in walk order; each run is (posA, posB in the chaining strand
/// space) in ascending posA.
///
/// The walk: greedy chaining of anchors within diagonal bins, with diagonal locking: candidates are grouped per
/// A-position and the walk always continues with the candidate closest to the run's current diagonal. This ignores
/// combinatorial junk pairs (multiple B positions for the same k-mer in repeat hubs) instead of letting them break or
/// pollute the run. `pb_map` converts anchor B positions into the chaining strand space.
///
/// Implementation: one sort by (bin, pa, pb) followed by a linear scan -- no hash maps, no per-bin vectors, no repeated
/// sorting.
pub fn runs(
    anchors: &[(u32, u32)],
    _k: usize,
    max_gap: u64,
    diag_bin: i64,
    pb_map: impl Fn(u32) -> i64,
) -> Vec<Vec<(u32, i64)>> {
    let mut out: Vec<Vec<(u32, i64)>> = Vec::new();
    if anchors.len() < 3 {
        return out;
    }
    let mut cells: Vec<(i64, u32, i64)> = Vec::with_capacity(anchors.len());
    for &(pa, pb) in anchors {
        let pb_m = pb_map(pb);
        let d = pb_m - pa as i64;
        cells.push((d.div_euclid(diag_bin), pa, pb_m));
    }
    cells.sort_unstable();

    let mut run: Vec<(u32, i64)> = Vec::new();
    let mut diag: i64 = 0; // current diagonal pb_m - pa
    let mut end_run = |run: &mut Vec<(u32, i64)>| {
        if run.len() >= 3 {
            out.push(std::mem::take(run));
        } else {
            run.clear();
        }
    };

    let mut i = 0;
    let n = cells.len();
    while i < n {
        let bin = cells[i].0;
        let mut j = i + 1;
        while j < n && cells[j].0 == bin {
            j += 1;
        }
        // Process [i, j): groups of equal pa (candidates sorted by pb_m).
        let mut g = i;
        while g < j {
            let pa = cells[g].1;
            let mut h = g + 1;
            while h < j && cells[h].1 == pa {
                h += 1;
            }
            let cands = &cells[g..h];
            let pick = if run.is_empty() {
                // Start a run on this group's median-ish candidate.
                cands[cands.len() / 2].2
            } else {
                // Continue with the candidate closest to the current
                // diagonal; break the run if none fits.
                let pa0 = run[run.len() - 1].0;
                let gap_ok = (pa - pa0) as u64 <= max_gap;
                let best = cands
                    .iter()
                    .min_by_key(|c| (c.2 - pa as i64 - diag).abs())
                    .map(|c| c.2)
                    .unwrap();
                let drift = (best - pa as i64 - diag).abs();
                if gap_ok && drift <= diag_bin {
                    best
                } else {
                    end_run(&mut run);
                    cands[cands.len() / 2].2
                }
            };
            diag = pick - pa as i64;
            run.push((pa, pick));
            g = h;
        }
        end_run(&mut run);
        i = j;
    }
    out
}

/// Scan v2: join runs of one strand space into chains. Runs are taken in ascending start; a run extends the chain whose
/// last point it follows with a step of at most `max_gap` on both axes (the walker's own gap rule, now allowing the
/// diagonal to move: an indel or a diverged stretch), closest diagonal first. Points of a run that do not advance past
/// the chain's last point on both axes are dropped (a run split at a diagonal-bin edge overlaps its neighbour).
pub fn chain_runs(mut runs: Vec<Vec<(u32, i64)>>, max_gap: u64) -> Vec<Vec<(u32, i64)>> {
    runs.sort_by_key(|r| (r[0].0, r[0].1));
    let mut chains: Vec<Vec<(u32, i64)>> = Vec::new();
    let mut active: Vec<usize> = Vec::new(); // chains whose last point may still be followed
    for run in runs {
        let start = run[0].0;
        active.retain(|&c| chains[c].last().unwrap().0 as u64 + max_gap >= start as u64);
        let mut best: Option<(i64, usize, usize)> = None; // (diagonal change, chain, first kept point of the run)
        for &c in &active {
            let (lpa, lpb) = *chains[c].last().unwrap();
            let Some(f) = run.iter().position(|&(pa, pb)| pa > lpa && pb > lpb) else { continue };
            let (pa, pb) = run[f];
            if (pa - lpa) as u64 > max_gap || (pb - lpb) as u64 > max_gap {
                continue;
            }
            let dd = ((pb - pa as i64) - (lpb - lpa as i64)).abs();
            if best.is_none_or(|b| (dd, c) < (b.0, b.1)) {
                best = Some((dd, c, f));
            }
        }
        match best {
            Some((_, c, f)) => chains[c].extend_from_slice(&run[f..]),
            None => {
                chains.push(run);
                active.push(chains.len() - 1);
            }
        }
    }
    chains
}

/// BISER's refine (`align.codon`, `refine`): a chain scores MATCH per matched base and -MISMATCH per other spanned base;
/// joining chain p to a later chain c costs GAPOPEN + MISMATCH x the shorter gap + GAP x (longer - shorter), for gaps
/// below MAX_GAP; at most MAX_ITER predecessors are tried per chain. Values are BISER's.
const BISER_MATCH: f64 = 10.0;
const BISER_MISMATCH: f64 = 1.0;
const BISER_GAP: f64 = 0.5;
const BISER_GAPOPEN: f64 = 100.0;
const BISER_MAX_GAP: i64 = 10 * 1024;
const BISER_MAX_ITER: usize = 500;

/// Scan v2: BISER's second-level chaining over the chains of one strand space. Chains sorted by end; each takes the
/// best-scoring predecessor (ending before it on both axes, an overlap clipped as BISER does, the longer gap < MAX_GAP, the shorter <= `max_gap` so the
/// stretch both copies have is aligned, not assumed: BISER aligns it afterwards); paths are read from the best scores
/// down, each chain used once, and concatenated into one chain.
///
/// `long_joins` (scan v4): SEDEF's rule (refine.cc), every join whose longer gap is under MAX_GAP, the shorter gap
/// aligned by `chain_identity`; without it the shorter gap is at most `max_gap` (scan v3).
pub fn join_chains(mut chains: Vec<Vec<(u32, i64)>>, k: usize, max_gap: u64, long_joins: bool) -> Vec<Vec<(u32, i64)>> {
    if chains.len() < 2 {
        return chains;
    }
    let end = |c: &Vec<(u32, i64)>| {
        let l = c[c.len() - 1];
        (l.0 as i64 + k as i64, l.1 + k as i64)
    };
    chains.sort_by_key(|c| (end(c), c[0].0, c[0].1));
    let score: Vec<f64> = chains
        .iter()
        .map(|c| {
            let cov = cov_pa(c, k) as f64;
            let span = (end(c).0 - c[0].0 as i64) as f64;
            BISER_MATCH * cov - BISER_MISMATCH * (span - cov)
        })
        .collect();
    let n = chains.len();
    let mut dp = score.clone();
    let mut prev = vec![usize::MAX; n];
    for c in 0..n {
        let (cs_a, cs_b) = (chains[c][0].0 as i64, chains[c][0].1);
        let mut tried = 0;
        for p in (0..c).rev() {
            let (pe_a, pe_b) = end(&chains[p]);
            if pe_a + BISER_MAX_GAP <= cs_a {
                break; // sorted by end: every earlier chain ends even further away
            }
            // every examined predecessor counts (BISER counts only the feasible ones; a tandem block has thousands of
            // overlapping chains)
            tried += 1;
            if tried > BISER_MAX_ITER {
                break;
            }
            // BISER: the predecessor ends first on both axes and starts first on B; an overlap is clipped (the later
            // chain starts where the predecessor ends), so its gap is 0. An overlap is a negative gap, bounded as the
            // shorter gap is (BISER's hits overlap by little; a long one would put one stretch into both chains).
            let (ce_a, ce_b) = end(&chains[c]);
            if pe_a >= ce_a || pe_b >= ce_b || chains[p][0].1 >= cs_b {
                continue;
            }
            if pe_a - cs_a > max_gap as i64 || pe_b - cs_b > max_gap as i64 {
                continue;
            }
            let (ga, gb) = ((cs_a - pe_a).max(0), (cs_b - pe_b).max(0));
            let (mi, ma) = (ga.min(gb), ga.max(gb));
            if ma >= BISER_MAX_GAP || (!long_joins && mi > max_gap as i64) {
                continue;
            }
            let sc = dp[p] + score[c] - BISER_MISMATCH * mi as f64 - BISER_GAPOPEN - BISER_GAP * (ma - mi) as f64;
            if sc >= dp[c] {
                dp[c] = sc;
                prev[c] = p;
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&x, &y| dp[y].total_cmp(&dp[x]).then(x.cmp(&y)));
    let mut used = vec![false; n];
    let mut out = Vec::new();
    for top in order {
        if used[top] {
            continue;
        }
        let mut path = Vec::new();
        let mut i = top;
        while i != usize::MAX && !used[i] {
            used[i] = true;
            path.push(i);
            i = prev[i];
        }
        path.reverse();
        let mut pts: Vec<(u32, i64)> = Vec::new();
        for i in path {
            // the clipped overlap: k-mers of the later chain that start inside the predecessor's last k-mer are dropped
            let from = pts.last().map_or(0, |&(la, lb)| {
                chains[i].iter().position(|&(pa, pb)| pa >= la + k as u32 && pb >= lb + k as i64).unwrap_or(chains[i].len())
            });
            pts.extend_from_slice(&chains[i][from..]);
        }
        out.push(pts);
    }
    out
}

/// Unit-cost global alignment of two short sequences (case-insensitive): (matches, mismatches, matches of two uppercase
/// bases) on one optimal path, preferring the diagonal on ties.
pub fn align_counts(a: &[u8], b: &[u8]) -> (u64, u64, u64) {
    let t = (a.len().abs_diff(b.len()) + 16).min(a.len().max(b.len()));
    let ops = align_ops(a, b, t, usize::MAX).expect("no band cap");
    ops_counts(&ops, a, b)
}

/// Alignment column kinds of `align_ops`: both bases (match or mismatch), an A base only, a B base only.
pub const OP_DIAG: u8 = 0;
pub const OP_A: u8 = 1;
pub const OP_B: u8 = 2;

/// (matches, mismatches, matches of two uppercase bases) of an alignment path (case-insensitive matches).
pub fn ops_counts(ops: &[u8], a: &[u8], b: &[u8]) -> (u64, u64, u64) {
    let (mut i, mut j, mut mat, mut mis, mut up) = (0, 0, 0u64, 0u64, 0u64);
    for &o in ops {
        match o {
            OP_DIAG => {
                if a[i].eq_ignore_ascii_case(&b[j]) {
                    mat += 1;
                    up += (a[i].is_ascii_uppercase() && b[j].is_ascii_uppercase()) as u64;
                } else {
                    mis += 1;
                }
                i += 1;
                j += 1;
            }
            OP_A => i += 1,
            _ => j += 1,
        }
    }
    (mat, mis, up)
}

/// Unit-cost global alignment path of `a` and `b` (case-insensitive), in order; ties prefer the diagonal, then an A
/// base. Ukkonen's band: only diagonals |j - i| <= t are filled, starting at `t0`; a cell whose true distance is <= t
/// has its optimal path inside the band, so when the corner's distance is <= t the path is the full DP's. A corner
/// above t is an upper bound on the distance, so a second pass with t = that bound is final. None when the distance
/// exceeds `t_max` (the caller's cost cap). Traceback is one byte per banded cell.
pub fn align_ops(a: &[u8], b: &[u8], t0: usize, t_max: usize) -> Option<Vec<u8>> {
    let (n, m) = (a.len(), b.len());
    if n == 0 || m == 0 {
        let mut ops = vec![OP_A; n];
        ops.resize(n + m, OP_B);
        return Some(ops);
    }
    const INF: u32 = u32::MAX / 2;
    let mut t = t0.max(n.abs_diff(m)).min(n.max(m));
    loop {
        let w = 2 * t + 1;
        let mut tb = vec![0u8; (n + 1) * w];
        let mut prev = vec![INF; w];
        let mut cur = vec![INF; w];
        // offset of (i, j) in a row: j + t - i
        for j in 0..=t.min(m) {
            prev[j + t] = j as u32;
            tb[j + t] = OP_B;
        }
        for i in 1..=n {
            cur.fill(INF);
            let ai = a[i - 1].to_ascii_uppercase();
            let (lo, hi) = (i.saturating_sub(t), (i + t).min(m));
            for j in lo..=hi {
                let off = j + t - i;
                if j == 0 {
                    cur[off] = i as u32;
                    tb[i * w + off] = OP_A;
                    continue;
                }
                let sub = prev[off] + (ai != b[j - 1].to_ascii_uppercase()) as u32;
                let del = if off + 1 < w { prev[off + 1] + 1 } else { INF };
                let ins = if j > lo { cur[off - 1] + 1 } else { INF };
                let (v, o) = if sub <= del && sub <= ins {
                    (sub, OP_DIAG)
                } else if del <= ins {
                    (del, OP_A)
                } else {
                    (ins, OP_B)
                };
                cur[off] = v;
                tb[i * w + off] = o;
            }
            std::mem::swap(&mut prev, &mut cur);
        }
        let score = prev[m + t - n] as usize;
        if score > t {
            if t >= t_max {
                return None;
            }
            t = score.min(t_max).min(n.max(m));
            continue;
        }
        let mut ops = Vec::with_capacity(n.max(m) + t);
        let (mut i, mut j) = (n, m);
        while i > 0 || j > 0 {
            let o = if i == 0 { OP_B } else { tb[i * w + j + t - i] };
            ops.push(o);
            match o {
                OP_DIAG => {
                    i -= 1;
                    j -= 1;
                }
                OP_A => i -= 1,
                _ => j -= 1,
            }
        }
        ops.reverse();
        return Some(ops);
    }
}

/// A long gap between joined chains (over `max_gap`^2 cells) is aligned when its edit distance is at most the longer
/// side's excess plus this share of the shorter side (SEDEF's Search::MAX_ERROR, 0.30); otherwise it is unaligned.
const LONG_GAP_MAX_ERROR: f64 = 0.30;

/// The alignment of one gap between anchors: the full banded DP up to `max_gap`^2 cells; a longer gap (a long join)
/// banded at LONG_GAP_MAX_ERROR, past which its shorter side is paired base to base and the excess is an indel.
fn gap_ops(x: &[u8], y: &[u8], max_gap: u64) -> Vec<u8> {
    let short = x.len().min(y.len());
    let diff = x.len().abs_diff(y.len());
    if (x.len() as u64) * (y.len() as u64) <= max_gap * max_gap {
        return align_ops(x, y, diff + 16, usize::MAX).expect("no band cap");
    }
    let t_max = diff + (LONG_GAP_MAX_ERROR * short as f64) as usize + 16;
    align_ops(x, y, 16, t_max).unwrap_or_else(|| {
        let mut ops = vec![OP_DIAG; short];
        ops.resize(short + diff, if x.len() > y.len() { OP_A } else { OP_B });
        ops
    })
}

/// Scan v4: the alignment path of a chain (anchors matched base to base, the stretches between them aligned as
/// `chain_identity` aligns them), from its first anchor; an anchor overlapping the path so far contributes its bases
/// past it. Returns (end on A, end on B, path); `b` is in the chain's strand space.
pub fn chain_ops(pts: &[(u32, i64)], a: &[u8], b: &[u8], k: usize, max_gap: u64) -> (usize, usize, Vec<u8>) {
    let (mut ca, mut cb) = (pts[0].0 as usize, pts[0].1 as usize);
    let mut ops = Vec::new();
    for &(qa, qb) in pts {
        let (qa, qb) = (qa as usize, qb as usize);
        let s = ca.saturating_sub(qa).max(cb.saturating_sub(qb));
        if s >= k {
            continue;
        }
        ops.extend(gap_ops(&a[ca..qa + s], &b[cb..qb + s], max_gap));
        ops.resize(ops.len() + k - s, OP_DIAG);
        (ca, cb) = (qa + k, qb + k);
    }
    (ca, cb, ops)
}

/// C's `%g` (six significant digits), as SEDEF's fmt prints its doubles.
fn fmt_g(x: f64) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    if x == 0.0 {
        return "0".into();
    }
    let e: i32 = format!("{x:.5e}").split('e').nth(1).unwrap().parse().unwrap();
    let trim = |t: String| if t.contains('.') { t.trim_end_matches('0').trim_end_matches('.').to_string() } else { t };
    if !(-4..6).contains(&e) {
        let m = format!("{x:.5e}");
        let (mant, ex) = m.split_once('e').unwrap();
        let ex: i32 = ex.parse().unwrap();
        return format!("{}e{}{:02}", trim(mant.to_string()), if ex < 0 { '-' } else { '+' }, ex.abs());
    }
    trim(format!("{:.*}", (5 - e) as usize, x))
}

/// Columns 7-34 of SEDEF's final.bed (stats_main.cc and Hit::to_bed) for an alignment path of `x` (A, forward) and `y`
/// (B in the strand space): name, score, strands, max span, alignment length, m/g comment, indel_a .. CIGAR (M, D = A
/// base only, I = B base only), 1 - scaled error.
pub fn sedef_bed_columns(ops: &[u8], x: &[u8], y: &[u8], strand: char) -> String {
    let (mut i, mut j) = (0usize, 0usize);
    let (mut indel_a, mut indel_b, mut align_b, mut match_b, mut mis_b, mut ts, mut tv) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let (mut up_a, mut up_b, mut up_m, mut gaps) = (0u64, 0u64, 0u64, 0u64);
    let mut cigar = String::new();
    let mut run: Option<(u8, u64)> = None;
    let mut last = u8::MAX;
    for &o in ops {
        match o {
            OP_DIAG => {
                let (ra, rb) = (x[i], y[j]);
                let (ua, ub) = (ra.to_ascii_uppercase(), rb.to_ascii_uppercase());
                align_b += 1;
                up_a += (ua != b'N' && ra.is_ascii_uppercase()) as u64;
                up_b += (ub != b'N' && rb.is_ascii_uppercase()) as u64;
                if ua == ub {
                    match_b += 1;
                    up_m += (ra.is_ascii_uppercase() && rb.is_ascii_uppercase()) as u64;
                } else {
                    mis_b += 1;
                    let purine = |c: u8| c == b'A' || c == b'G';
                    let transition = if purine(ua) { purine(ub) } else { ub == b'C' || ub == b'T' };
                    ts += transition as u64;
                    tv += !transition as u64;
                }
                i += 1;
                j += 1;
            }
            OP_A => {
                indel_b += 1;
                up_a += (x[i].to_ascii_uppercase() != b'N' && x[i].is_ascii_uppercase()) as u64;
                i += 1;
            }
            _ => {
                indel_a += 1;
                up_b += (y[j].to_ascii_uppercase() != b'N' && y[j].is_ascii_uppercase()) as u64;
                j += 1;
            }
        }
        if o != OP_DIAG && o != last {
            gaps += 1;
        }
        last = o;
        let c = [b'M', b'D', b'I'][o as usize];
        run = match run {
            Some((rc, n)) if rc == c => Some((rc, n + 1)),
            Some((rc, n)) => {
                cigar.push_str(&format!("{n}{}", rc as char));
                Some((c, 1))
            }
            None => Some((c, 1)),
        };
    }
    if let Some((rc, n)) = run {
        cigar.push_str(&format!("{n}{}", rc as char));
    }
    let span = ops.len() as u64;
    let gap_bases = indel_a + indel_b;
    let pct = |v: u64| 100.0 * v as f64 / (match_b + gap_bases + mis_b).max(1) as f64;
    let (frac, frac_indel) = (match_b as f64 / align_b.max(1) as f64, match_b as f64 / span.max(1) as f64);
    let jcp = mis_b as f64 / align_b.max(1) as f64;
    let jck = -0.75 * (1.0 - 4.0 / 3.0 * jcp).ln();
    let (pp, qq) = (ts as f64 / align_b.max(1) as f64, tv as f64 / align_b.max(1) as f64);
    let k2k = 0.5 * (1.0 / (1.0 - 2.0 * pp - qq)).ln() + 0.25 * (1.0 / (1.0 - 2.0 * qq)).ln();
    let err_scaled = (gaps + mis_b) as f64 / (gaps + mis_b + match_b).max(1) as f64;
    format!(
        "S\t{:.1}\t+\t{}\t{}\t{span}\tm={:.1};g={:.1}\t{indel_a}\t{indel_b}\t{align_b}\t{match_b}\t{mis_b}\t{ts}\t{tv}\t{}\t{}\t{}\t{}\t{gaps}\t{up_a}\t{up_b}\t{up_m}\t{match_b}\t{mis_b}\t{gaps}\t{gap_bases}\t{cigar}\t{}",
        pct(mis_b) + pct(gap_bases),
        strand,
        x.len().max(y.len()),
        pct(mis_b),
        pct(gap_bases),
        // fracMatch always carries a '.': tools/sdcore.py finds the column by it, from the first row
        if frac == 1.0 { "1.0".to_string() } else { fmt_g(frac) },
        fmt_g(frac_indel),
        fmt_g(jck),
        fmt_g(k2k),
        fmt_g(1.0 - err_scaled)
    )
}

/// Scan v2 identity of a chain: anchors are k-mer matches, the stretches between consecutive anchors are aligned;
/// (100 x matches / (matches + mismatches), matches of two uppercase bases), indels left out of the identity (SEDEF's
/// fracMatch). `b` is in the chain's strand space.
/// A gap is aligned only up to `max_gap`^2 DP cells, the largest a run's own steps make; a longer gap of a BISER join
/// counts as an indel plus its shorter side as mismatches.
/// Once even all-matching remaining A bases cannot lift the identity to `floor`, it stops and returns that bound (below
/// `floor`); an identity at or above `floor` is exact.
pub fn chain_identity(pts: &[(u32, i64)], a: &[u8], b: &[u8], k: usize, max_gap: u64, floor: f64) -> (f64, u64) {
    let both_up = |i: usize, j: usize| a[i].is_ascii_uppercase() && b[j].is_ascii_uppercase();
    // uppercase matches of `n` matched bases starting at a[i], b[j]
    let up_run = |i: usize, j: usize, n: usize| (0..n).filter(|&t| both_up(i + t, j + t)).count() as u64;
    let (p0a, p0b) = (pts[0].0 as usize, pts[0].1 as usize);
    let mut mat = k as u64;
    let mut up = up_run(p0a, p0b, k);
    let mut mis = 0u64;
    let last = pts[pts.len() - 1].0 as u64;
    for w in pts.windows(2) {
        // the identity if every A base after this anchor matched
        let rest = last - w[0].0 as u64;
        let bound = 100.0 * (mat + rest) as f64 / (mat + mis + rest).max(1) as f64;
        if bound < floor {
            return (bound, up);
        }
        let ((pa, pb), (qa, qb)) = (w[0], w[1]);
        let (da, db) = ((qa - pa) as i64, qb - pb);
        if da == db && da as usize <= k {
            mat += da as u64;
            up += up_run(pa as usize + k, pb as usize + k, da as usize);
            continue;
        }
        let (ga, gb) = (pa as usize + k, (pb + k as i64) as usize);
        let cells = (qa as usize).saturating_sub(ga) * (qb.max(0) as usize).saturating_sub(gb);
        if qa as usize >= ga && qb >= 0 && qb as usize >= gb && (qb as usize) <= b.len() && cells as u64 > max_gap * max_gap {
            // a long gap between joined chains (SEDEF / BISER align it): aligned with a band capped at
            // LONG_GAP_MAX_ERROR; past the cap its longer side's excess is an indel, and the shorter side's bases are
            // unverified, so they count as mismatches (identity stays a lower bound)
            let (x, y) = (&a[ga..qa as usize], &b[gb..qb as usize]);
            let short = x.len().min(y.len());
            let t_max = x.len().abs_diff(y.len()) + (LONG_GAP_MAX_ERROR * short as f64) as usize + 16;
            match align_ops(x, y, 16, t_max) {
                Some(ops) => {
                    let (m2, x2, u2) = ops_counts(&ops, x, y);
                    mat += m2;
                    mis += x2;
                    up += u2;
                }
                None => mis += short as u64,
            }
            mat += k as u64;
            up += up_run(qa as usize, qb as usize, k);
        } else if qa as usize >= ga && qb >= 0 && qb as usize >= gb && (qb as usize) <= b.len() {
            let (m2, x2, u2) = align_counts(&a[ga..qa as usize], &b[gb..qb as usize]);
            mat += m2 + k as u64;
            mis += x2;
            up += u2 + up_run(qa as usize, qb as usize, k);
        } else {
            // the two k-mers overlap off one diagonal (a short indel inside them): count the new A bases both advance
            mat += da.min(db).max(0) as u64;
        }
    }
    if mat + mis == 0 {
        return (0.0, 0);
    }
    (100.0 * mat as f64 / (mat + mis) as f64, up)
}

/// Scan v2: every chain of the block (`chain_runs` in both strand spaces) whose two spans reach `min_span` is a pair,
/// in ascending A start; a block with none gives its best chain (or, without any run, the block itself) as one weak
/// record, as scan v1 did.

fn refine_block(b: &Block, seqs: &HashMap<String, Vec<u8>>, p: &RefineParams) -> Vec<(Refined, BlockAnchors)> {
    let (Some(sa_full), Some(sb_full)) = (get_seq(seqs, &b.chr_a), get_seq(seqs, &b.chr_b)) else {
        return Vec::new();
    };
    // scan v5.2: SEDEF extends a hit up to MAX_EXTEND (15 kb) each way; a block is refined with that much around it, so a
    // gene's exons beyond the seeded window join its retrocopy's piece
    // on one chromosome the padded sides stay apart: overlapping windows align a stretch with itself (the self diagonal
    // beats the duplication's anchors), so the pad is at most half the space between the sides
    let pad = if b.chr_a == b.chr_b {
        let space = (b.b0 as i64 - b.a1 as i64).max(b.a0 as i64 - b.b1 as i64).max(0) as usize;
        p.block_pad.min(space / 2)
    } else {
        p.block_pad
    };
    let (a0, a1) = (
        (b.a0 as usize).saturating_sub(pad).min(sa_full.len()),
        (b.a1 as usize + pad).min(sa_full.len()),
    );
    let (b0, b1) = (
        (b.b0 as usize).saturating_sub(pad).min(sb_full.len()),
        (b.b1 as usize + pad).min(sb_full.len()),
    );
    if a1 <= a0 || b1 <= b0 {
        return Vec::new();
    }
    let sa = &sa_full[a0..a1];
    let sb = &sb_full[b0..b1];
    let k = p.k;
    let sb_len = sb.len() as i64;

    // ---- anchors: shared canonical k-mers (strand-agnostic) -------------
    let anchors = if pad == 0 {
        extract_anchors(sa, sb, k, p.max_pairs)
    } else {
        // the padded flanks seed only through unmasked bases: a flank reaching a satellite array adds no anchors there
        let flank_masked = |s: &[u8], lo: usize, core: (usize, usize)| -> Vec<u8> {
            s.iter()
                .enumerate()
                .map(|(i, &c)| if (lo + i < core.0 || lo + i >= core.1) && c.is_ascii_lowercase() { b'N' } else { c })
                .collect()
        };
        let ma = flank_masked(sa, a0, (b.a0 as usize, b.a1 as usize));
        let mb = flank_masked(sb, b0, (b.b0 as usize, b.b1 as usize));
        extract_anchors(&ma, &mb, k, p.max_pairs)
    };

    // ---- chains in both strand spaces -----------------------------------
    let mut chains: Vec<(char, Vec<(u32, i64)>)> = Vec::new();
    for strand in ['+', '-'] {
        let rs = if strand == '+' {
            runs(&anchors, k, p.max_gap, p.diag_bin, |pb| pb as i64)
        } else {
            runs(&anchors, k, p.max_gap, p.diag_bin, |pb| sb_len - pb as i64 - k as i64)
        };
        let runs = chain_runs(rs, p.max_gap);
        let short = join_chains(runs.clone(), k, p.max_gap, false);
        if p.long_joins {
            // scan v4: SEDEF's long joins, and v3's chains as fallback candidates (a join whose aligned stretch drops it
            // below min_identity shadows nothing, so the pieces it joined are still tried)
            let seen: std::collections::HashSet<_> =
                short.iter().map(|c| (c[0], c[c.len() - 1], c.len())).collect();
            let long = join_chains(runs, k, p.max_gap, true);
            chains.extend(long.into_iter().filter(|c| !seen.contains(&(c[0], c[c.len() - 1], c.len()))).map(|c| (strand, c)));
        }
        chains.extend(short.into_iter().map(|c| (strand, c)));
    }
    if chains.is_empty() {
        let rec = Refined {
            chr_a: b.chr_a.clone(),
            ra0: b.a0,
            ra1: b.a1,
            chr_b: b.chr_b.clone(),
            rb0: b.b0,
            rb1: b.b1,
            strand: '+',
            anchors: 0,
            est_id: b.est_id,
            ok: false,
            self_pair: false,
            repeat: false,
            up: (0, 0, 0),
            stage2_id: b.est_id,
            bed: None,
        };
        // No refined core exists; decompose only consumes ok records,
        // so store an empty anchor list.
        let ba = BlockAnchors {
            chr_a: b.chr_a.clone(),
            a0: b.a0,
            a1: b.a1,
            chr_b: b.chr_b.clone(),
            b0: b.b0,
            b1: b.b1,
            status: 0,
            anchors: Vec::new(),
        };
        return vec![(rec, ba)];
    }
    let sb_rc = if chains.iter().any(|(s, _)| *s == '-') { revcomp(sb) } else { Vec::new() };

    // ---- refined coordinates per chain ----------------------------------
    // (strand, points, ra0, ra1, rb0, rb1, A coverage) for every chain
    let mut cands: Vec<(char, &Vec<(u32, i64)>, u64, u64, u64, u64, u64)> = Vec::new();
    for (strand, pts) in &chains {
        let pa_min = pts.first().unwrap().0 as u64;
        let pa_max = pts.last().unwrap().0 as u64 + k as u64;
        let (ra0, ra1) = (a0 as u64 + pa_min, a0 as u64 + pa_max);
        // chain pb coords are in the strand space: original sb (+) or revcomp(sb) (-), where position q corresponds to
        // the sb interval [L-q-k, L-q).
        let pb_min = pts.iter().map(|&(_, pb)| pb as u64).min().unwrap();
        let pb_max = pts.iter().map(|&(_, pb)| pb as u64).max().unwrap() + k as u64;
        let (rb0, rb1) = if *strand == '-' {
            (b0 as u64 + sb_len as u64 - pb_max, b0 as u64 + sb_len as u64 - pb_min)
        } else {
            (b0 as u64 + pb_min, b0 as u64 + pb_max)
        };
        cands.push((*strand, pts, ra0, ra1, rb0, rb1, cov_pa(pts, k)));
    }
    // Most A coverage first; a chain is kept when its A x B rectangle meets no kept chain's (shifted diagonals of a
    // tandem array, or the other strand of a palindrome, chain the same two stretches again). Chains below min_span are
    // only the fallback weak record.
    cands.sort_by_key(|c| (std::cmp::Reverse(c.6), c.2, c.4, c.0));
    let is_ok = |c: &(char, &Vec<(u32, i64)>, u64, u64, u64, u64, u64)| {
        c.3 - c.2 >= p.min_span && c.5 - c.4 >= p.min_span && c.1.len() >= 3
    };
    let ident = |i: usize, floor: f64| {
        let (strand, pts, ..) = cands[i];
        chain_identity(pts, sa, if strand == '-' { &sb_rc } else { sb }, k, p.max_gap, floor)
    };
    // (candidate, identity, uppercase matches) of the kept chains
    let mut chosen: Vec<(usize, f64, u64)> = Vec::new();
    let meets = |chosen: &[(usize, f64, u64)], i: usize| {
        let c = &cands[i];
        chosen.iter().any(|&(j, ..)| {
            let d = &cands[j];
            c.2 < d.3 && d.2 < c.3 && c.4 < d.5 && d.4 < c.5
        })
    };
    // Identities of the next few unshadowed candidates are computed in parallel, then the selection is replayed in
    // order, so the kept chains are the sequential selection's (a candidate shadowed within its batch costs only work).
    const BATCH: usize = 8;
    // scan v5: a block whose two sides overlap is a tandem array against itself, its shifted diagonals a pair each;
    // its largest few pieces only (the rest cost most of a high-copy scan's refine and are mostly not SEDEF's)
    let tandem = b.chr_a == b.chr_b && b.a0 < b.b1 && b.b0 < b.a1;
    let mut next = 0;
    while next < cands.len() && !(tandem && chosen.len() >= p.tandem_pairs) {
        let mut batch = Vec::with_capacity(BATCH);
        while next < cands.len() && batch.len() < BATCH {
            if is_ok(&cands[next]) && !meets(&chosen, next) {
                batch.push(next);
            }
            next += 1;
        }
        let ids: Vec<(f64, u64)> = batch.par_iter().map(|&i| ident(i, p.min_identity)).collect();
        for (&i, &(id, up)) in batch.iter().zip(&ids) {
            if id >= p.min_identity && !meets(&chosen, i) && !(tandem && chosen.len() >= p.tandem_pairs) {
                chosen.push((i, id, up));
            }
        }
    }
    let mut fallback = false;
    if chosen.is_empty() {
        let (id, up) = ident(0, 0.0);
        chosen.push((0, id, up)); // the best chain, as a weak record
        fallback = true;
    }
    let mut up_stats: Vec<(u64, u64, u64)> = Vec::new(); // per kept record: unmasked matches, unmasked bases A, B
    let mut kept: Vec<Refined> = chosen
        .into_iter()
        .map(|(i, est_id, up_matches)| {
            let (strand, pts, ra0, ra1, rb0, rb1, _) = cands[i];
            let ok = is_ok(&cands[i]) && !fallback;
            let upper = |seq: &[u8], x0: u64, x1: u64| seq[x0 as usize..x1 as usize].iter().filter(|c| c.is_ascii_uppercase()).count() as u64;
            up_stats.push((up_matches, upper(sa_full, ra0, ra1), upper(sb_full, rb0, rb1)));
            // "Self" only when the two sides land on (nearly) the SAME locus --
            // a refinement collapse artifact. Shifted copies (offset >= 1 kb)
            // are genuine tandem duplications.
            let self_pair = b.chr_a == b.chr_b && ra0.abs_diff(rb0) < 1000 && ra1.abs_diff(rb1) < 1000;
            let bed = (is_ok(&cands[i]) && !fallback && !self_pair).then(|| {
                let bs: &[u8] = if strand == '-' { &sb_rc } else { sb };
                let (ea, eb, ops) = chain_ops(pts, sa, bs, k, p.max_gap);
                let (qa, qb) = (pts[0].0 as usize, pts[0].1 as usize);
                let cols = sedef_bed_columns(&ops, &sa[qa..ea], &bs[qb..eb], strand);
                let (fb0, fb1) = if strand == '-' {
                    (b0 + sb.len() - eb, b0 + sb.len() - qb)
                } else {
                    (b0 + qb, b0 + eb)
                };
                ((a0 + qa) as u64, (a0 + ea) as u64, fb0 as u64, fb1 as u64, cols)
            });
            Refined {
                chr_a: b.chr_a.clone(),
                ra0,
                ra1,
                chr_b: b.chr_b.clone(),
                rb0,
                rb1,
                strand,
                anchors: pts.len(),
                est_id,
                ok,
                self_pair,
                repeat: false,
                up: *up_stats.last().unwrap(),
                stage2_id: b.est_id,
                bed,
            }
        })
        .collect();
    // SEDEF's final filter (stats_main.cc): unmasked matches and unmasked bases per side, per duplication. SEDEF judges
    // one alignment; ours may be pieces of it, so pieces of one strand in order on both copies whose boundary is an indel
    // (the shorter gap at most max_gap, an overlap at most max_gap) are summed. Copies of a tandem array have equal gaps
    // on both axes, so each stays alone (summing them would pass the array on one or two unmasked bases per copy).
    if p.min_uppercase > 0 && !p.genome_groups {
        let live: Vec<usize> = (0..kept.len()).filter(|&i| kept[i].ok && !kept[i].self_pair).collect();
        let mut group: Vec<usize> = (0..kept.len()).collect();
        fn root(g: &mut [usize], mut x: usize) -> usize {
            while g[x] != x {
                g[x] = g[g[x]];
                x = g[x];
            }
            x
        }
        let mg = p.max_gap as i64;
        for &i in &live {
            for &j in &live {
                let (x, y) = (&kept[i], &kept[j]);
                if x.strand != y.strand || x.ra0 >= y.ra0 {
                    continue;
                }
                let ga = y.ra0 as i64 - x.ra1 as i64;
                let gb = if x.strand == '-' { x.rb0 as i64 - y.rb1 as i64 } else { y.rb0 as i64 - x.rb1 as i64 };
                if ga >= -mg && gb >= -mg && ga.min(gb) <= mg {
                    let (ri, rj) = (root(&mut group, i), root(&mut group, j));
                    group[ri] = rj;
                }
            }
        }
        let mut sums: HashMap<usize, (u64, u64, u64)> = HashMap::new();
        for &i in &live {
            let (m, a, b) = up_stats[i];
            let e = sums.entry(root(&mut group, i)).or_default();
            *e = (e.0 + m, e.1 + a, e.2 + b);
        }
        for &i in &live {
            let (m, a, b) = sums[&root(&mut group, i)];
            if m < p.min_uppercase || a < p.min_uppercase || b < p.min_uppercase {
                kept[i].repeat = true;
                kept[i].bed = None;
            }
        }
    }
    kept.sort_by_key(|r| (r.ra0, r.ra1, r.rb0, r.rb1, r.strand));

    // Re-extract anchors on each refined core (not the wider stage-2
    // block) so the stored set is exactly what `decompose` would extract
    // from the refined intervals. Filtering the block-frame anchors is
    // NOT equivalent: subsampling under the max_pairs cap depends on
    // per-hash multiplicities, which change with the interval.
    kept.into_iter()
        .map(|r| {
            let status: u8 = if !r.ok {
                0
            } else if r.self_pair {
                2
            } else if r.repeat {
                3
            } else {
                1
            };
            let ra1_c = (r.ra1 as usize).min(sa_full.len());
            let rb1_c = (r.rb1 as usize).min(sb_full.len());
            let anchors = if status == 1 {
                extract_anchors(&sa_full[r.ra0 as usize..ra1_c], &sb_full[r.rb0 as usize..rb1_c], k, p.max_pairs)
            } else {
                Vec::new() // decompose reads ok records only
            };
            let ba = BlockAnchors {
                chr_a: r.chr_a.clone(),
                a0: r.ra0,
                a1: r.ra1,
                chr_b: r.chr_b.clone(),
                b0: r.rb0,
                b1: r.rb1,
                status,
                anchors,
            };
            (r, ba)
        })
        .collect()
}

static BLOCK_US: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

pub fn refine_blocks(
    blocks: &[Block],
    seqs: &HashMap<String, Vec<u8>>,
    p: &RefineParams,
) -> Vec<(Refined, BlockAnchors)> {
    // diagnostics only: RUSTLE_SDSCAN_SLOW_BLOCK=SECONDS logs each block whose refine takes longer
    let slow: Option<f64> = std::env::var("RUSTLE_SDSCAN_SLOW_BLOCK").ok().and_then(|v| v.parse().ok());
    let t_all = std::time::Instant::now();
    // largest blocks first, one per task (a tail of big blocks left 1-2 of 8 threads busy on CHM13); output in block order
    let mut order: Vec<usize> = (0..blocks.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse((blocks[i].a1 - blocks[i].a0).max(blocks[i].b1 - blocks[i].b0)));
    let mut done: Vec<(usize, Vec<(Refined, BlockAnchors)>)> = order
        .into_par_iter()
        .with_max_len(1)
        .map(|i| {
            let b = &blocks[i];
            let t = std::time::Instant::now();
            let r = refine_block(b, seqs, p);
            if let Some(s) = slow {
                let dt = t.elapsed().as_secs_f64();
                BLOCK_US.fetch_add((dt * 1e6) as u64, std::sync::atomic::Ordering::Relaxed);
                if dt >= s {
                    eprintln!("[sd-scan] slow block {:.1} s: {}:{}-{} {}:{}-{} -> {} records", dt, b.chr_a, b.a0, b.a1, b.chr_b, b.b0, b.b1, r.len());
                }
            }
            (i, r)
        })
        .collect();
    done.sort_unstable_by_key(|(i, _)| *i);
    let mut out: Vec<(Refined, BlockAnchors)> = done.into_iter().flat_map(|(_, r)| r).collect();
    // padded blocks overlap: a piece two of them refine is kept once
    let mut seen = rustc_hash::FxHashSet::default();
    out.retain(|(r, _)| !r.ok || seen.insert((r.chr_a.clone(), r.ra0, r.ra1, r.chr_b.clone(), r.rb0, r.rb1, r.strand)));
    if p.genome_groups && p.min_uppercase > 0 {
        if slow.is_some() {
            eprintln!("[sd-scan] blocks refined in {:.1} s wall", t_all.elapsed().as_secs_f64());
            eprintln!("[sd-scan] refine_block total {:.1} s (summed over threads)", BLOCK_US.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e6);
        }
        let t = std::time::Instant::now();
        genome_filter(&mut out, seqs, p);
        if slow.is_some() {
            eprintln!("[sd-scan] genome_filter {:.1} s over {} records", t.elapsed().as_secs_f64(), out.len());
        }
    }
    out
}

/// Scan v4: a duplication's pieces may join across up to twice SEDEF's MAX_EXTEND (15 kb: every hit is extended by
/// up to 15 kb on each side before it is aligned) ...
const GROUP_MAX_GAP: i64 = 30_000;

/// Scan v4: whether two stretches (B in the strand space) are homologous all along, as an alignment through them would
/// need: the shorter is cut into GAP_WINDOW windows, each compared only with its proportional place in the longer
/// (widened by the length difference and one window); a window's identity is estimated from its distinct canonical
/// k-mers found there, c^(1/k) (a base differs with probability 1 - identity, a k-mer survives with identity^k), and every
/// window must reach `min_identity`. Within a window the divergence is close to uniform, which the estimate assumes; over
/// a whole gap it is not (one identical repeat copy in unrelated spacers reads as ~90% from distinct-k-mer containment).
fn gap_homologous(x: &[u8], y: &[u8], k: usize, min_identity: f64) -> bool {
    const GAP_WINDOW: usize = 1000;
    let (short, long) = if x.len() <= y.len() { (x, y) } else { (y, x) };
    if short.len() < k {
        return false;
    }
    let diff = long.len() - short.len();
    let mut pos: FxHashMap<u64, Vec<u32>> = FxHashMap::default();
    for_each_kmer(long, k, |q, h| pos.entry(h).or_default().push(q as u32));
    let r = long.len() as f64 / short.len() as f64;
    let mut s = 0;
    while s < short.len() {
        let mut e = (s + GAP_WINDOW).min(short.len());
        if short.len() - e < GAP_WINDOW / 2 {
            e = short.len(); // a short tail joins the last window
        }
        let lo = ((s as f64 * r) as i64 - (diff + GAP_WINDOW) as i64).max(0) as u32;
        let hi = ((e as f64 * r) as usize + diff + GAP_WINDOW) as u32;
        let mut seen = rustc_hash::FxHashSet::default();
        let mut hit = 0usize;
        for_each_kmer(&short[s..e], k, |_, h| {
            if seen.insert(h) && pos.get(&h).is_some_and(|v| v.iter().any(|&q| q >= lo && q < hi)) {
                hit += 1;
            }
        });
        if seen.is_empty() || 100.0 * (hit as f64 / seen.len() as f64).powf(1.0 / k as f64) < min_identity {
            return false;
        }
        s = e;
    }
    true
}

/// Scan v4: SEDEF's final filter (stats_main.cc: unmasked bases per side and unmasked matches, each >= min_uppercase)
/// over the pieces of one duplication anywhere in the genome. SEDEF judges one long alignment, which reaches across
/// blocks: a 300 kb SD that is 99% soft-masked passes on its few hundred unmasked bases, while each of our 30-90 kb pieces
/// of it falls short (dev: 11.7% of SEDEF's bases were only in such pieces). Pieces = ok records of one chromosome pair
/// and strand, in order on both copies, linked when both gaps are in [-max_gap, GROUP_MAX_GAP] (scan v5: whatever their
/// difference -- a gene against its retrocopy has its introns' total as one; v4 capped it at 10 kb); when both gaps are
/// longer than max_gap, the stretch between the pieces must be one SEDEF would align through (`gap_homologous` at min_identity; a tandem array's copies have
/// unrelated spacers between them). A failing piece becomes `repeat` (status 3, no anchors,
/// no BED row).
fn genome_filter(recs: &mut [(Refined, BlockAnchors)], seqs: &HashMap<String, Vec<u8>>, p: &RefineParams) {
    let mut by: HashMap<(String, String, char), Vec<usize>> = HashMap::new();
    for (i, (r, _)) in recs.iter().enumerate() {
        if r.ok && !r.self_pair {
            by.entry((r.chr_a.clone(), r.chr_b.clone(), r.strand)).or_default().push(i);
        }
    }
    // a group never spans two (chromosomes, strand) keys: the keys are grouped in parallel
    let keys: Vec<Vec<usize>> = by.into_values().collect();
    let diag = std::env::var("RUSTLE_SDSCAN_SLOW_BLOCK").is_ok();
    let t = std::time::Instant::now();
    if diag {
        eprintln!("[sd-scan] genome_filter: {} keys, largest {} pieces", keys.len(), keys.iter().map(|k| k.len()).max().unwrap_or(0));
    }
    let view: &[(Refined, BlockAnchors)] = recs;
    let groups: Vec<Vec<usize>> = keys.into_par_iter().flat_map_iter(|ids| link_pieces(view, ids, seqs, p)).collect();
    if diag {
        eprintln!("[sd-scan] genome_filter: linking {:.1} s, {} groups, largest {}", t.elapsed().as_secs_f64(), groups.len(), groups.iter().map(|g| g.len()).max().unwrap_or(0));
    }
    let t = std::time::Instant::now();
    let mut merge: Vec<Vec<usize>> = Vec::new();
    for g in groups {
        let (m, a, b) = g.iter().fold((0, 0, 0), |s, &i| {
            let u = recs[i].0.up;
            (s.0 + u.0, s.1 + u.1, s.2 + u.2)
        });
        if m < p.min_uppercase || a < p.min_uppercase || b < p.min_uppercase {
            for &i in &g {
                let (r, ba) = &mut recs[i];
                r.repeat = true;
                r.bed = None;
                ba.status = 3;
                ba.anchors.clear();
            }
        } else if p.merge_rows {
            let with_bed: Vec<usize> = g.into_iter().filter(|&i| recs[i].0.bed.is_some()).collect();
            if with_bed.len() > 1 {
                merge.push(with_bed);
            }
        }
    }
    let merged: Vec<Vec<(Vec<usize>, (u64, u64, u64, u64, String))>> =
        { let view: &[(Refined, BlockAnchors)] = recs; merge.par_iter().map(|ids| merge_rows(view, ids, seqs, p)).collect() };
    if diag {
        eprintln!("[sd-scan] genome_filter: merging {:.1} s over {} groups", t.elapsed().as_secs_f64(), merge.len());
    }
    for (members, row) in merged.into_iter().flatten() {
        for &i in &members {
            recs[i].0.bed = None;
        }
        recs[members[0]].0.bed = Some(row);
    }
}

/// The pieces of one (chromosomes, strand) key linked into duplications (union-find): see `genome_filter`.
fn link_pieces(recs: &[(Refined, BlockAnchors)], mut ids: Vec<usize>, seqs: &HashMap<String, Vec<u8>>, p: &RefineParams) -> Vec<Vec<usize>> {
    let mg = p.max_gap as i64;
    ids.sort_by_key(|&i| (recs[i].0.ra0, recs[i].0.rb0));
    let mut group: Vec<usize> = (0..ids.len()).collect();
    fn root(g: &mut [usize], mut x: usize) -> usize {
        while g[x] != x {
            g[x] = g[g[x]];
            x = g[x];
        }
        x
    }
    for n in 0..ids.len() {
        let x = &recs[ids[n]].0;
        for m in n + 1..ids.len() {
            let y = &recs[ids[m]].0;
            let ga = y.ra0 as i64 - x.ra1 as i64;
            if ga > GROUP_MAX_GAP {
                break; // later pieces start even further on A
            }
            if y.ra0 == x.ra0 {
                continue;
            }
            let gb = if x.strand == '-' { x.rb0 as i64 - y.rb1 as i64 } else { y.rb0 as i64 - x.rb1 as i64 };
            // pieces overlapping by about as much on both copies share a diagonal (adjacent blocks grown into each other
            // by their flanks): merge_rows trims the overlap
            let same_diag = ga < 0 && gb < 0 && (ga - gb).abs() <= mg && y.ra1 > x.ra1;
            if !(same_diag || (ga >= -mg && gb >= -mg && gb <= GROUP_MAX_GAP)) {
                continue;
            }
            let (rn, rm) = (root(&mut group, n), root(&mut group, m));
            if rn == rm {
                continue;
            }
            if ga.min(gb) > mg {
                let (Some(sa), Some(sb)) = (get_seq(seqs, &x.chr_a), get_seq(seqs, &x.chr_b)) else { continue };
                let cut = |s: &[u8], lo: u64, hi: u64| s[(lo as usize).min(s.len())..(hi as usize).min(s.len())].to_vec();
                let gap_b = if x.strand == '-' { revcomp(&cut(sb, y.rb1, x.rb0)) } else { cut(sb, x.rb1, y.rb0) };
                if !gap_homologous(&cut(sa, x.ra1, y.ra0), &gap_b, p.k, p.min_identity) {
                    continue;
                }
            }
            group[rn] = rm;
        }
    }
    let mut out: HashMap<usize, Vec<usize>> = HashMap::new();
    for n in 0..ids.len() {
        out.entry(root(&mut group, n)).or_default().push(ids[n]);
    }
    out.into_values().collect()
}

/// Candidates `merge_rows` tries for one extension of a run.
const MERGE_TRIES: usize = 8;
/// The largest banded alignment (cells) `merge_rows` makes of the stretch between two pieces.
const MERGE_MAX_CELLS: u64 = 20_000_000;

/// Masked pass: a BED row of the projected genome (soft-masked bases removed, scan::project) as a row of the genome.
/// `map_a` / `map_b` give the genome position of a projected one; the masked stretches the projection removed before a
/// base are put back and aligned to each other (banded; a stretch pair too large for MERGE_MAX_CELLS paired base to base,
/// the excess one indel). `ga` / `gb` are the genome sequences of the row's chromosomes.
pub fn unproject_row(
    row: &(u64, u64, u64, u64, String),
    strand: char,
    ga: &[u8],
    gb: &[u8],
    map_a: impl Fn(u64) -> u64,
    map_b: impl Fn(u64) -> u64,
    max_gap: u64,
) -> (u64, u64, u64, u64, String) {
    let (pa0, pa1, pb0, pb1, cols) = row;
    let ops = cigar_ops(cols);
    let (ga0, ga1) = (map_a(*pa0), map_a(pa1 - 1) + 1);
    let (gb0, gb1) = (map_b(*pb0), map_b(pb1 - 1) + 1);
    let x = &ga[ga0 as usize..ga1 as usize];
    let y: Vec<u8> = if strand == '-' { revcomp(&gb[gb0 as usize..gb1 as usize]) } else { gb[gb0 as usize..gb1 as usize].to_vec() };
    // genome offsets (in x, and in y's strand space) of the i-th / j-th projected base of the row
    let off_a = |i: u64| (map_a(pa0 + i) - ga0) as usize;
    let off_b = |j: u64| if strand == '-' { (gb1 - 1 - map_b(pb1 - 1 - j)) as usize } else { (map_b(pb0 + j) - gb0) as usize };
    let gap = |s: &[u8], t: &[u8]| -> Vec<u8> {
        if s.is_empty() || t.is_empty() {
            return vec![if s.is_empty() { OP_B } else { OP_A }; s.len() + t.len()];
        }
        let (short, diff) = (s.len().min(t.len()), s.len().abs_diff(t.len()));
        if (s.len() as u64) * (t.len() as u64) <= max_gap * max_gap {
            return align_ops(s, t, diff + 16, usize::MAX).expect("no band cap");
        }
        let t_max = diff + (LONG_GAP_MAX_ERROR * short as f64) as usize + 16;
        if s.len().max(t.len()) as u64 * (2 * t_max as u64 + 1) <= MERGE_MAX_CELLS {
            if let Some(o) = align_ops(s, t, 16, t_max) {
                return o;
            }
        }
        let mut o = vec![OP_DIAG; short];
        o.resize(short + diff, if s.len() > t.len() { OP_A } else { OP_B });
        o
    };
    let (mut i, mut j, mut xa, mut xb) = (0u64, 0u64, 0usize, 0usize);
    let mut out = Vec::with_capacity(ops.len());
    for &o in &ops {
        let ta = if o != OP_B { off_a(i) } else { xa };
        let tb = if o != OP_A { off_b(j) } else { xb };
        if ta > xa || tb > xb {
            out.extend(gap(&x[xa..ta], &y[xb..tb]));
            (xa, xb) = (ta, tb);
        }
        out.push(o);
        if o != OP_B {
            (i, xa) = (i + 1, xa + 1);
        }
        if o != OP_A {
            (j, xb) = (j + 1, xb + 1);
        }
    }
    debug_assert_eq!((xa, xb), (x.len(), y.len()));
    (ga0, ga1, gb0, gb1, sedef_bed_columns(&out, x, &y, strand))
}

/// The ops of a SEDEF BED row's CIGAR (column 33).
pub fn cigar_ops(cols: &str) -> Vec<u8> {
    let cigar = cols.split('\t').nth(26).expect("SEDEF columns 7-34");
    let mut ops = Vec::new();
    let mut n = 0usize;
    for c in cigar.bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + (c - b'0') as usize;
            continue;
        }
        ops.resize(ops.len() + n, match c { b'M' => OP_DIAG, b'D' => OP_A, _ => OP_B });
        n = 0;
    }
    ops
}

/// Scan v5: the BED rows of one `genome_filter` group (same chromosomes and strand), walked in A order; a piece that
/// starts after the run's end on both A and B (in B's strand space) extends the run, its overlap with the run trimmed off
/// and the stretch between aligned (banded at LONG_GAP_MAX_ERROR when longer than `max_gap`^2 cells; a stretch that does
/// not align ends the run). Returns (members, merged row) for each run of two or more pieces; other rows are unchanged.
fn merge_rows(
    recs: &[(Refined, BlockAnchors)],
    ids: &[usize],
    seqs: &HashMap<String, Vec<u8>>,
    p: &RefineParams,
) -> Vec<(Vec<usize>, (u64, u64, u64, u64, String))> {
    let r0 = &recs[ids[0]].0;
    let (Some(sa), Some(sb)) = (get_seq(seqs, &r0.chr_a), get_seq(seqs, &r0.chr_b)) else { return Vec::new() };
    let (minus, len_b) = (r0.strand == '-', sb.len() as u64);
    // B in the strand space: position s is forward base len_b - 1 - s, complemented, on '-'
    let sspan = |b0: u64, b1: u64| if minus { (len_b - b1, len_b - b0) } else { (b0, b1) };
    let sslice = |s0: u64, s1: u64| if minus { revcomp(&sb[(len_b - s1) as usize..(len_b - s0) as usize]) } else { sb[s0 as usize..s1 as usize].to_vec() };
    let mut order: Vec<(u64, u64, u64, u64, usize)> = ids
        .iter()
        .map(|&i| {
            let (a0, a1, b0, b1, _) = recs[i].0.bed.as_ref().unwrap();
            let (s0, s1) = sspan(*b0, *b1);
            (*a0, *a1, s0, s1, i)
        })
        .collect();
    order.sort();
    let mut out = Vec::new();
    let mut used = vec![false; order.len()];
    for start in 0..order.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let (a_start, mut ea, s_start, mut es, first) = order[start];
        let mut ops = cigar_ops(&recs[first].0.bed.as_ref().unwrap().4);
        let mut members = vec![first];
        let mut tries = 0;
        for n in start + 1..order.len() {
            let (a0, a1, s0, s1, i) = order[n];
            if a0 as i64 - ea as i64 > GROUP_MAX_GAP {
                break; // sorted by A start: the rest start further still
            }
            if used[n] || a1 <= ea || s1 <= es || a0 < a_start || s0 < s_start || s0 as i64 - es as i64 > GROUP_MAX_GAP {
                continue;
            }
            // a tandem array's group holds hundreds of consistent pieces: a run tries a few per extension
            tries += 1;
            if tries > MERGE_TRIES {
                break;
            }
            // trim the piece's start until it is past the run's end on both sides
            let q = cigar_ops(&recs[i].0.bed.as_ref().unwrap().4);
            let (mut x, mut y, mut t) = (a0, s0, 0usize);
            while t < q.len() && (x < ea || y < es) {
                x += (q[t] != OP_B) as u64;
                y += (q[t] != OP_A) as u64;
                t += 1;
            }
            if t == q.len() || x < ea || y < es {
                continue;
            }
            let (gx, gy) = (&sa[ea as usize..x as usize], sslice(es, y));
            let (short, diff) = (gx.len().min(gy.len()), gx.len().abs_diff(gy.len()));
            let gap = if (gx.len() as u64) * (gy.len() as u64) <= p.max_gap * p.max_gap {
                align_ops(gx, &gy, diff + 16, usize::MAX)
            } else if short as u64 > p.max_gap && !gap_homologous(gx, &gy, p.k, p.min_identity) {
                None // the k-mer test first: unrelated stretches never reach the banded alignment
            } else {
                let t_max = diff + (LONG_GAP_MAX_ERROR * short as f64) as usize + 16;
                if gx.len().max(gy.len()) as u64 * (2 * t_max as u64 + 1) <= MERGE_MAX_CELLS {
                    align_ops(gx, &gy, 16, t_max)
                } else {
                    // a long indel's band is too wide: the shorter stretch (homologous, tested above, when longer than
                    // max_gap) paired base to base, the excess one indel (gap_ops' fallback; the counts are the bases')
                    let mut o = vec![OP_DIAG; short];
                    o.resize(short + diff, if gx.len() > gy.len() { OP_A } else { OP_B });
                    Some(o)
                }
            };
            let Some(gap) = gap else { continue };
            tries = 0;
            used[n] = true;
            ops.extend_from_slice(&gap);
            ops.extend_from_slice(&q[t..]);
            (ea, es) = (a1, s1);
            members.push(i);
        }
        if members.len() > 1 {
            let cols = sedef_bed_columns(&ops, &sa[a_start as usize..ea as usize], &sslice(s_start, es), r0.strand);
            let (b0, b1) = if minus { (len_b - es, len_b - s_start) } else { (s_start, es) };
            out.push((members, (a_start, ea, b0, b1, cols)));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    // Deterministic pseudo-DNA so tests are reproducible.
    fn synth(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 62) as usize]
            })
            .collect()
    }

    /// Mutate `rate` percent of bases (deterministic, no indels).
    fn mutate(seq: &[u8], rate: u32, seed: u64) -> Vec<u8> {
        let mut x = seed;
        seq.iter()
            .map(|&b| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                if (x >> 32) % 100 < rate as u64 {
                    b"ACGT"[((x >> 40) % 4) as usize]
                } else {
                    b
                }
            })
            .collect()
    }

    fn params() -> RefineParams {
        RefineParams {
            k: 16,
            max_gap: 200,
            diag_bin: 50,
            min_span: 500,
            max_pairs: 1024,
            min_uppercase: 0,
            min_identity: 90.0,
            long_joins: false,
            genome_groups: false,
            merge_rows: false,
            block_pad: 0,
            tandem_pairs: 8,
        }
    }

    fn block(a0: u64, a1: u64, b0: u64, b1: u64) -> Block {
        Block {
            chr_a: "c".into(),
            a0,
            a1,
            chr_b: "c".into(),
            b0,
            b1,
            cells: 1,
            score: 100,
            est_id: 99.0,
            upper_seed: true,
        }
    }

    #[test]
    fn refines_direct_duplication() {
        let core = mutate(&synth(7, 20_000), 5, 99); // ~95% identical copy
        let mut seq = synth(1, 60_000);
        seq[10_000..30_000].copy_from_slice(&core);
        seq[40_000..60_000].copy_from_slice(&core);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);

        let r = refine_block(&block(9_000, 31_000, 39_000, 61_000), &seqs, &params()).swap_remove(0).0;
        assert_eq!(r.strand, '+');
        assert!(r.ok, "expected ok refinement");
        assert!(r.ra0.abs_diff(10_000) <= 50, "ra0={}", r.ra0);
        assert!(r.ra1.abs_diff(30_000) <= 50, "ra1={}", r.ra1);
        assert!(r.rb0.abs_diff(40_000) <= 50, "rb0={}", r.rb0);
        assert!(r.rb1.abs_diff(60_000) <= 50, "rb1={}", r.rb1);
        assert!(r.est_id > 88.0 && r.est_id <= 100.0, "est_id={}", r.est_id);
    }

    #[test]
    fn detects_inverted_duplication() {
        let core = mutate(&synth(7, 20_000), 5, 99);
        let mut seq = synth(1, 60_000);
        seq[10_000..30_000].copy_from_slice(&core);
        let rc = revcomp(&core);
        seq[40_000..60_000].copy_from_slice(&rc);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);

        let r = refine_block(&block(9_000, 31_000, 39_000, 61_000), &seqs, &params()).swap_remove(0).0;
        assert_eq!(r.strand, '-');
        assert!(r.ok);
        assert!(r.rb0.abs_diff(40_000) <= 50, "rb0={}", r.rb0);
        assert!(r.rb1.abs_diff(60_000) <= 50, "rb1={}", r.rb1);
        assert!(r.est_id > 88.0, "est_id={}", r.est_id);
    }

    #[test]
    fn mosaic_hub_deflates_identity() {
        // A = X ++ Y, B = X ++ Z  (shares only half with A)
        let x = mutate(&synth(11, 10_000), 5, 5);
        let y = synth(13, 10_000);
        let z = synth(17, 10_000);
        let mut seq = synth(1, 60_000);
        seq[10_000..20_000].copy_from_slice(&x);
        seq[20_000..30_000].copy_from_slice(&y);
        seq[40_000..50_000].copy_from_slice(&x);
        seq[50_000..60_000].copy_from_slice(&z);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);

        let r = refine_block(&block(9_000, 31_000, 39_000, 61_000), &seqs, &params()).swap_remove(0).0;
        // stage-2-style estimate would be ~99 (k-mer mass of shared X);
        // refinement must collapse to the ~10 kb real shared core.
        assert!(r.ra1 - r.ra0 < 12_000, "span={}", r.ra1 - r.ra0);
        assert!(r.est_id > 90.0, "est_id={}", r.est_id);
    }

    #[test]
    fn stored_anchors_match_fresh_extraction_on_refined_coords() {
        // The invariant behind `decompose --anchors`: the rebased anchor
        // list stored by refine must equal freshly extracted anchors on
        // the refined intervals -- for BOTH strands.
        let core = mutate(&synth(7, 20_000), 5, 99);
        let rc = revcomp(&core);

        for (want_strand, b_copy) in [('+', &core[..]), ('-', &rc[..])] {
            let mut a_seq = synth(1, 40_000);
            a_seq[10_000..30_000].copy_from_slice(&core);
            let mut b_seq = synth(2, 80_000);
            b_seq[40_000..60_000].copy_from_slice(b_copy);
            let mut seqs = HashMap::new();
            seqs.insert("c1".to_string(), a_seq);
            seqs.insert("c2".to_string(), b_seq);

            let blk = Block {
                chr_a: "c1".into(),
                a0: 9_000,
                a1: 31_000,
                chr_b: "c2".into(),
                b0: 39_000,
                b1: 61_000,
                cells: 1,
                score: 100,
                est_id: 99.0,
                upper_seed: true,
            };
            let (rec, ba) = refine_block(&blk, &seqs, &params()).swap_remove(0);
            assert_eq!(rec.strand, want_strand);
            assert_eq!((ba.a0, ba.a1), (rec.ra0, rec.ra1));
            assert_eq!((ba.b0, ba.b1), (rec.rb0, rec.rb1));

            let sa = &seqs["c1"][ba.a0 as usize..ba.a1 as usize];
            let sb = &seqs["c2"][ba.b0 as usize..ba.b1 as usize];
            let mut got = ba.anchors.clone();
            got.sort_unstable();
            let mut want = extract_anchors(sa, sb, 16, 1024);
            want.sort_unstable();
            assert_eq!(got, want, "strand {}", want_strand);
        }
    }

    fn ok_records(b: &Block, seqs: &HashMap<String, Vec<u8>>) -> Vec<Refined> {
        refine_block(b, seqs, &params()).into_iter().map(|(r, _)| r).filter(|r| r.ok).collect()
    }

    #[test]
    fn an_indel_does_not_cut_the_pair() {
        // ~95% copy with a 150 bp insertion in the B copy halfway: one pair over the whole copy.
        let core = mutate(&synth(7, 20_000), 5, 99);
        let mut b_copy = core[..10_000].to_vec();
        b_copy.extend_from_slice(&synth(21, 150));
        b_copy.extend_from_slice(&core[10_000..]);
        let mut seq = synth(1, 70_000);
        seq[10_000..30_000].copy_from_slice(&core);
        seq[40_000..60_150].copy_from_slice(&b_copy);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);
        let recs = ok_records(&block(9_000, 31_000, 39_000, 61_000), &seqs);
        assert!(recs.iter().any(|r| r.ra1 - r.ra0 >= 19_500 && r.rb1 - r.rb0 >= 19_600), "spans {:?}",
            recs.iter().map(|r| (r.ra0, r.ra1, r.rb0, r.rb1)).collect::<Vec<_>>());
    }

    #[test]
    fn a_long_insertion_inside_a_copy_is_bridged() {
        // a 2 kb insertion in the B copy: BISER's gap-scored join keeps one pair over both halves
        let core = mutate(&synth(7, 10_000), 3, 9);
        let mut b_copy = core[..5_000].to_vec();
        b_copy.extend_from_slice(&synth(23, 2_000));
        b_copy.extend_from_slice(&core[5_000..]);
        let mut seq = synth(1, 60_000);
        seq[10_000..20_000].copy_from_slice(&core);
        seq[30_000..42_000].copy_from_slice(&b_copy);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);
        let recs = ok_records(&block(9_000, 21_000, 29_000, 43_000), &seqs);
        assert!(recs.iter().any(|r| r.ra1 - r.ra0 >= 9_900 && r.rb1 - r.rb0 >= 11_900),
            "{:?}", recs.iter().map(|r| (r.ra0, r.ra1, r.rb0, r.rb1)).collect::<Vec<_>>());
    }

    #[test]
    fn a_long_insertion_whose_ends_repeat_a_few_bases_is_bridged() {
        // the B copy repeats 50 bases of A after its 2 kb insertion (microhomology at the breakpoints), so the two
        // halves overlap on A: BISER clips the later half's start (align.codon `refine`) and joins them
        let core = mutate(&synth(7, 10_000), 3, 9);
        let mut b_copy = core[..5_000].to_vec();
        b_copy.extend_from_slice(&synth(23, 2_000));
        b_copy.extend_from_slice(&core[4_950..]);
        let mut seq = synth(1, 60_000);
        seq[10_000..20_000].copy_from_slice(&core);
        seq[30_000..42_050].copy_from_slice(&b_copy);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);
        let recs = ok_records(&block(9_000, 21_000, 29_000, 43_000), &seqs);
        assert!(recs.iter().any(|r| r.ra1 - r.ra0 >= 9_900 && r.rb1 - r.rb0 >= 11_900),
            "{:?}", recs.iter().map(|r| (r.ra0, r.ra1, r.rb0, r.rb1)).collect::<Vec<_>>());
    }

    #[test]
    fn pieces_stay_pairs_when_their_join_fails_the_identity() {
        // two 1.5 kb pieces of a duplication with 400 unrelated bases between them on both copies: the joined chain is
        // below 90% identity, the pieces are not, so both pieces are pairs
        let (x, y) = (synth(51, 1_500), synth(53, 1_500));
        let mut a_copy = x.clone();
        a_copy.extend_from_slice(&synth(55, 400));
        a_copy.extend_from_slice(&y);
        let mut b_copy = mutate(&x, 2, 4);
        b_copy.extend_from_slice(&synth(57, 400));
        b_copy.extend_from_slice(&mutate(&y, 2, 6));
        let mut seq = synth(1, 40_000);
        seq[10_000..13_400].copy_from_slice(&a_copy);
        seq[25_000..28_400].copy_from_slice(&b_copy);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);
        let recs = ok_records(&block(9_000, 14_000, 24_000, 29_000), &seqs);
        let near = |r: &Refined, a0: u64, b0: u64| r.ra0.abs_diff(a0) <= 50 && r.rb0.abs_diff(b0) <= 50;
        let got: Vec<_> = recs.iter().map(|r| (r.ra0, r.ra1, r.rb0, r.rb1, r.est_id)).collect();
        assert!(recs.iter().any(|r| near(r, 10_000, 25_000)), "first piece: {got:?}");
        assert!(recs.iter().any(|r| near(r, 11_900, 26_900)), "second piece: {got:?}");
    }

    #[test]
    fn a_join_clips_a_short_overlap_but_not_a_long_one() {
        let chain = |a0: u32, a1: u32, shift: i64| (a0..a1).step_by(10).map(|a| (a, a as i64 + shift)).collect::<Vec<_>>();
        // the later chain starts 26 bases before the first ends on A (k = 16), 1.4 kb later on B: one chain
        let short = join_chains(vec![chain(0, 3_000, 0), chain(2_980, 6_000, 1_400)], 16, 400, false);
        assert_eq!(short.len(), 1);
        assert!(short[0].windows(2).all(|w| w[1].0 > w[0].0 && w[1].1 > w[0].1), "monotone");
        // the later chain lies over most of the first on A: two chains
        let long = join_chains(vec![chain(0, 3_000, 0), chain(100, 3_100, 5_000)], 16, 400, false);
        assert_eq!(long.len(), 2);
    }

    #[test]
    fn the_unmasked_filter_counts_the_pieces_of_one_duplication_together() {
        // two masked 2 kb halves with 60 unmasked bases each; the B copy has a 12 kb insertion between them (beyond
        // BISER's join), so they are two pieces, each under 100 unmasked matches but 120 together
        let half = |seed: u64| {
            let mut h = synth(seed, 2_000).to_ascii_lowercase();
            for c in h.iter_mut().step_by(33).take(60) {
                c.make_ascii_uppercase();
            }
            h
        };
        let (x, y) = (half(61), half(63));
        let mut seq = synth(1, 60_000);
        seq[10_000..12_000].copy_from_slice(&x);
        seq[12_000..14_000].copy_from_slice(&y);
        seq[30_000..32_000].copy_from_slice(&x);
        seq[44_000..46_000].copy_from_slice(&y);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);
        let p = RefineParams { min_uppercase: 100, ..params() };
        let recs: Vec<Refined> = refine_block(&block(9_000, 15_000, 29_000, 47_000), &seqs, &p)
            .into_iter().map(|(r, _)| r).filter(|r| r.ok && !r.self_pair).collect();
        let got: Vec<_> = recs.iter().map(|r| (r.ra0, r.ra1, r.rb0, r.rb1, r.repeat)).collect();
        assert_eq!(recs.len(), 2, "{got:?}");
        assert!(recs.iter().all(|r| !r.repeat), "{got:?}");
    }

    /// Matches of a SEDEF BED row recounted from its CIGAR over the genome (B reverse-complemented on '-'), and the
    /// CIGAR's lengths on A (M + D) and B (M + I).
    fn cigar_check(seq: &[u8], r: &Refined) -> (u64, u64, u64, u64) {
        let (a0, a1, b0, b1, cols) = r.bed.as_ref().expect("bed row");
        let f: Vec<&str> = cols.split('\t').collect();
        assert_eq!(f.len(), 28, "columns 7-34");
        let x = &seq[*a0 as usize..*a1 as usize];
        let y = if r.strand == '-' { revcomp(&seq[*b0 as usize..*b1 as usize]) } else { seq[*b0 as usize..*b1 as usize].to_vec() };
        let (mut i, mut j, mut mat) = (0usize, 0usize, 0u64);
        let num = |c: &str| c.parse::<usize>().unwrap();
        let mut n = String::new();
        for c in f[26].chars() {
            if c.is_ascii_digit() {
                n.push(c);
                continue;
            }
            let len = num(&n);
            n.clear();
            match c {
                'M' => {
                    mat += (0..len).filter(|t| x[i + t].eq_ignore_ascii_case(&y[j + t])).count() as u64;
                    i += len;
                    j += len;
                }
                'D' => i += len,
                _ => j += len,
            }
        }
        assert_eq!(f[10].parse::<u64>().unwrap(), mat, "matchB = the CIGAR's matches");
        (i as u64, a1 - a0, j as u64, b1 - b0)
    }

    #[test]
    fn a_long_join_aligns_through_a_diverged_stretch_both_copies_have() {
        // X (5 kb, 98%), M (1.5 kb, 75%: too few anchors for a run), Y (5 kb, 98%), on both strands: scan v3 gives two
        // pieces (M's gap is over max_gap on both copies), SEDEF's long join one pair over X M Y at >= 90%
        let (x, m, y) = (synth(71, 5_000), synth(73, 1_500), synth(79, 5_000));
        let copy_a: Vec<u8> = [x.clone(), m.clone(), y.clone()].concat();
        let copy_b: Vec<u8> = [mutate(&x, 2, 1), mutate(&m, 33, 2), mutate(&y, 2, 3)].concat();
        for minus in [false, true] {
            let mut seq = synth(1, 60_000);
            seq[10_000..21_500].copy_from_slice(&copy_a);
            seq[35_000..46_500].copy_from_slice(&if minus { revcomp(&copy_b) } else { copy_b.clone() });
            let mut seqs = HashMap::new();
            seqs.insert("c".to_string(), seq.clone());
            let blk = block(9_000, 22_500, 34_000, 47_500);
            let v3 = ok_records(&blk, &seqs);
            assert_eq!(v3.len(), 2, "v3 pieces, minus {minus}: {:?}", v3.iter().map(|r| (r.ra0, r.ra1)).collect::<Vec<_>>());
            let p = RefineParams { long_joins: true, ..params() };
            let v4: Vec<Refined> = refine_block(&blk, &seqs, &p).into_iter().map(|(r, _)| r).filter(|r| r.ok).collect();
            let got: Vec<_> = v4.iter().map(|r| (r.ra0, r.ra1, r.rb0, r.rb1, r.strand, r.est_id)).collect();
            assert_eq!(v4.len(), 1, "minus {minus}: {got:?}");
            let r = &v4[0];
            assert!(r.ra0 <= 10_050 && r.ra1 >= 21_450 && r.est_id >= 90.0, "{got:?}");
            assert_eq!(r.strand, if minus { '-' } else { '+' });
            let (ca, la, cb, lb) = cigar_check(&seq, r);
            assert_eq!((ca, cb), (la, lb), "CIGAR spans the row's coordinates");
        }
    }

    #[test]
    fn the_genome_filter_sums_a_duplications_pieces_across_blocks() {
        let rec = |ra0: u64, rb0: u64, chr_b: &str| {
            let r = Refined {
                chr_a: "c".into(),
                ra0,
                ra1: ra0 + 2_000,
                chr_b: chr_b.into(),
                rb0,
                rb1: rb0 + 2_000,
                strand: '+',
                anchors: 10,
                est_id: 99.0,
                ok: true,
                self_pair: false,
                repeat: false,
                up: (60, 60, 60),
                stage2_id: 99.0,
                bed: Some((ra0, ra0 + 2_000, rb0, rb0 + 2_000, String::new())),
            };
            let ba = BlockAnchors { chr_a: "c".into(), a0: ra0, a1: ra0 + 2_000, chr_b: chr_b.into(), b0: rb0, b1: rb0 + 2_000, status: 1, anchors: vec![(0, 0)] };
            (r, ba)
        };
        let make = || {
            vec![
                rec(100_000, 500_000, "d"), // with the next: 20 kb gaps on both copies, one duplication (120 unmasked)
                rec(122_000, 522_000, "d"),
                rec(200_000, 600_000, "d"), // 76 kb after the last on both: alone (60)
                rec(300_000, 700_000, "d"), // with the next: gaps 5 kb and 25 kb differ by 20 kb: not one duplication
                rec(307_000, 727_000, "d"),
                rec(400_000, 800_000, "d"), // the same places on another chromosome pair: alone
                rec(422_000, 822_000, "e"),
            ]
        };
        // c and d share 100-124 kb / 500-524 kb (the first two pieces and the 20 kb between them); the rest is unrelated
        let c = synth(5, 1_000_000);
        let mut d = synth(6, 1_000_000);
        d[500_000..524_000].copy_from_slice(&mutate(&c[100_000..124_000], 3, 9));
        let mut seqs: HashMap<String, Vec<u8>> = [("c".to_string(), c), ("d".to_string(), d.clone()), ("e".to_string(), d)].into();
        let p = RefineParams { min_uppercase: 100, genome_groups: true, ..params() };
        let mut recs = make();
        genome_filter(&mut recs, &seqs, &p);
        let rep: Vec<bool> = recs.iter().map(|(r, _)| r.repeat).collect();
        assert_eq!(rep, vec![false, false, true, true, true, true, true]);
        for (r, ba) in &recs {
            assert_eq!((ba.status, ba.anchors.is_empty(), r.bed.is_none()), if r.repeat { (3, true, true) } else { (1, false, false) });
        }
        // the same two pieces with an unrelated 20 kb between them on B (a tandem array's spacer): no group
        seqs.get_mut("d").unwrap()[502_000..522_000].copy_from_slice(&synth(7, 20_000));
        let mut recs = make();
        genome_filter(&mut recs, &seqs, &p);
        assert!(recs[0].0.repeat && recs[1].0.repeat);
        // unrelated spacers around one identical (masked) copy at the same place in both gaps, as in a tandem array of
        // copies: still no group
        let shared = seqs["c"][110_000..112_000].to_vec();
        seqs.get_mut("d").unwrap()[510_000..512_000].copy_from_slice(&shared);
        let mut recs = make();
        genome_filter(&mut recs, &seqs, &p);
        assert!(recs[0].0.repeat && recs[1].0.repeat);
        // the minus strand: B's copy reverse-complemented, its gap read from the far end
        let c = seqs["c"].clone();
        let mut d = synth(6, 1_000_000);
        d[500_000..524_000].copy_from_slice(&revcomp(&mutate(&c[100_000..124_000], 3, 9)));
        seqs.insert("d".to_string(), d);
        let mut recs = make();
        for (r, ba) in recs.iter_mut().take(2) {
            r.strand = '-';
            (r.rb0, r.rb1) = if r.ra0 == 100_000 { (522_000, 524_000) } else { (500_000, 502_000) };
            (ba.b0, ba.b1) = (r.rb0, r.rb1);
        }
        genome_filter(&mut recs, &seqs, &p);
        assert!(!recs[0].0.repeat && !recs[1].0.repeat);
    }

    #[test]
    fn merge_rows_makes_one_bed_row_of_a_duplications_pieces() {
        // a 40 kb duplication refined as two blocks with 4 kb between them: one row over both pieces and the stretch
        // between, its CIGAR consistent with the genome, on both strands
        let src = synth(41, 40_000);
        for minus in [false, true] {
            let mut seq = synth(1, 300_000);
            seq[10_000..50_000].copy_from_slice(&src);
            let copy = mutate(&src, 3, 5);
            seq[200_000..240_000].copy_from_slice(&if minus { revcomp(&copy) } else { copy });
            let seqs: HashMap<String, Vec<u8>> = [("c".to_string(), seq.clone())].into();
            let (b1, b2) = if minus { ((222_000, 240_000), (200_000, 218_000)) } else { ((200_000, 218_000), (222_000, 240_000)) };
            let p = RefineParams { min_uppercase: 100, genome_groups: true, merge_rows: true, ..params() };
            let mut recs: Vec<(Refined, BlockAnchors)> = [block(10_000, 28_000, b1.0, b1.1), block(32_000, 50_000, b2.0, b2.1)]
                .iter()
                .flat_map(|b| refine_block(b, &seqs, &p))
                .filter(|(r, _)| r.ok && !r.self_pair)
                .collect();
            assert_eq!(recs.len(), 2, "two pieces");
            genome_filter(&mut recs, &seqs, &p);
            let rows: Vec<&Refined> = recs.iter().map(|(r, _)| r).filter(|r| r.bed.is_some()).collect();
            assert_eq!(rows.len(), 1, "minus={minus}: one merged row");
            let (a0, a1, b0, b1, _) = rows[0].bed.as_ref().unwrap();
            assert!(*a0 < 10_100 && *a1 > 49_900 && *b0 < 200_100 && *b1 > 239_900, "{:?}", (a0, a1, b0, b1));
            let (ca, la, cb, lb) = cigar_check(&seq, rows[0]);
            assert_eq!((ca, cb), (la, lb), "the CIGAR spans the row");
        }
    }

    #[test]
    fn a_gene_and_its_retrocopy_make_one_bed_row() {
        // the gene: 2 kb exon, 5 kb intron, 300 bp exon, 5 kb intron, 300 bp exon, 5 kb intron, 2 kb exon; its retrocopy
        // has the four exons back to back. Pieces over the end exons: the stretch between them is 15.6 kb on the gene and
        // 600 bp on the copy (a 15 kb difference, past v4's 10 kb), the copy's 600 bp found in the gene's: one row.
        let ex: Vec<Vec<u8>> = [(51, 2_000), (52, 300), (53, 300), (54, 2_000)].iter().map(|&(s, n)| synth(s, n)).collect();
        let mut seq = synth(1, 200_000);
        let mut at = 10_000;
        for (i, e) in ex.iter().enumerate() {
            seq[at..at + e.len()].copy_from_slice(e);
            at += e.len() + if i < 3 { 5_000 } else { 0 };
        }
        let copy = mutate(&ex.concat(), 2, 7);
        seq[100_000..100_000 + copy.len()].copy_from_slice(&copy);
        let seqs: HashMap<String, Vec<u8>> = [("c".to_string(), seq.clone())].into();
        let p = RefineParams { min_uppercase: 100, genome_groups: true, merge_rows: true, ..params() };
        let gene_end = 10_000 + 2_000 + 300 + 300 + 2_000 + 15_000;
        let mut recs: Vec<(Refined, BlockAnchors)> = [block(10_000, 12_000, 100_000, 102_000), block(gene_end - 2_000, gene_end, 102_600, 104_600)]
            .iter()
            .flat_map(|b| refine_block(b, &seqs, &p))
            .filter(|(r, _)| r.ok && !r.self_pair)
            .collect();
        assert_eq!(recs.len(), 2, "two pieces");
        genome_filter(&mut recs, &seqs, &p);
        let rows: Vec<&Refined> = recs.iter().map(|(r, _)| r).filter(|r| r.bed.is_some()).collect();
        assert_eq!(rows.len(), 1, "one row over gene and copy");
        let (a0, a1, b0, b1, _) = rows[0].bed.as_ref().unwrap();
        assert!(*a0 < 10_100 && *a1 > gene_end as u64 - 100 && *b0 < 100_100 && *b1 > 104_500, "{:?}", (a0, a1, b0, b1));
        let (ca, la, cb, lb) = cigar_check(&seq, rows[0]);
        assert_eq!((ca, cb), (la, lb));
    }

    #[test]
    fn pieces_overlapping_on_one_diagonal_make_one_bed_row() {
        // a 20 kb duplication (copies 100 kb apart) refined as two blocks that overlap by 6 kb on both copies (adjacent
        // blocks grown into each other by their flanks): the pieces share a diagonal and must merge into one row
        let dup = mutate(&synth(71, 20_000), 2, 9);
        let mut seq = synth(1, 200_000);
        seq[20_000..40_000].copy_from_slice(&synth(71, 20_000));
        seq[120_000..140_000].copy_from_slice(&dup);
        let seqs: HashMap<String, Vec<u8>> = [("c".to_string(), seq.clone())].into();
        let p = RefineParams { min_uppercase: 100, genome_groups: true, merge_rows: true, ..params() };
        let mut recs: Vec<(Refined, BlockAnchors)> = [block(20_000, 33_000, 120_000, 133_000), block(27_000, 40_000, 127_000, 140_000)]
            .iter()
            .flat_map(|b| refine_block(b, &seqs, &p))
            .filter(|(r, _)| r.ok && !r.self_pair)
            .collect();
        assert_eq!(recs.len(), 2, "two pieces");
        genome_filter(&mut recs, &seqs, &p);
        let rows: Vec<&Refined> = recs.iter().map(|(r, _)| r).filter(|r| r.bed.is_some()).collect();
        assert_eq!(rows.len(), 1, "one row {:?}", rows.iter().map(|r| r.bed.as_ref().map(|b| (b.0, b.1, b.2, b.3))).collect::<Vec<_>>());
        let (a0, a1, b0, b1, _) = rows[0].bed.as_ref().unwrap();
        assert!(*a0 < 20_100 && *a1 > 39_900 && *b0 < 120_100 && *b1 > 139_900, "{:?}", (a0, a1, b0, b1));
        let (ca, la, cb, lb) = cigar_check(&seq, rows[0]);
        assert_eq!((ca, cb), (la, lb));
    }

    #[test]
    fn a_padded_block_reaches_flanking_exons_but_not_masked_flanks() {
        // a duplication 4 kb long with only its first 1 kb seeded; the copies are 40 kb apart on one chromosome, and a
        // masked repeat shared by both flanks beyond the duplication must add no anchors (the row stops at its end)
        let dup = synth(61, 4_000);
        let rep: Vec<u8> = synth(62, 3_000).to_ascii_lowercase();
        let mut seq = synth(1, 120_000);
        for at in [20_000usize, 60_000] {
            seq[at..at + 4_000].copy_from_slice(&dup);
            seq[at + 4_000..at + 7_000].copy_from_slice(&rep);
        }
        let seqs: HashMap<String, Vec<u8>> = [("c".to_string(), seq.clone())].into();
        let refine = |pad: usize| -> Vec<Refined> {
            let p = RefineParams { block_pad: pad, ..params() };
            refine_block(&block(20_000, 21_000, 60_000, 61_000), &seqs, &p).into_iter().map(|(r, _)| r).filter(|r| r.ok && !r.self_pair).collect()
        };
        let span = |rs: &[Refined]| rs.iter().map(|r| r.ra1 - r.ra0).max().unwrap_or(0);
        assert!(span(&refine(0)) < 1_500, "unpadded: the seeded kb");
        let padded = refine(15_000);
        assert!(span(&padded) > 3_800, "padded: the whole duplication {:?}", padded.iter().map(|r| (r.ra0, r.ra1)).collect::<Vec<_>>());
        assert!(padded.iter().all(|r| r.ra1 <= 24_100), "masked flank not aligned");
        // copies 6 kb apart (blocks 8 kb): the pad shrinks to 4 kb and no self-aligned record replaces the duplication
        let mut near = synth(1, 60_000);
        near[20_000..24_000].copy_from_slice(&dup);
        near[30_000..34_000].copy_from_slice(&dup);
        let seqs: HashMap<String, Vec<u8>> = [("c".to_string(), near)].into();
        let p = RefineParams { block_pad: 15_000, ..params() };
        let rs: Vec<Refined> = refine_block(&block(21_000, 23_000, 31_000, 33_000), &seqs, &p).into_iter().map(|(r, _)| r).filter(|r| r.ok && !r.self_pair).collect();
        assert!(rs.iter().any(|r| r.ra1 - r.ra0 > 3_800 && r.rb0 >= 29_900), "{:?}", rs.iter().map(|r| (r.ra0, r.ra1, r.rb0, r.rb1)).collect::<Vec<_>>());
    }

    #[test]
    fn sedef_columns_follow_stats_main() {
        // A: ACGTACGTAC, B: ACGAACGTTTAC (one mismatch T>A, a transversion; a 2-base insertion in B); lowercase counts
        // nowhere in the uppercase columns
        let (x, y) = (b"ACGTACgtAC".to_vec(), b"ACGAACGTTTAC".to_vec());
        let ops = [vec![OP_DIAG; 8], vec![OP_B; 2], vec![OP_DIAG; 2]].concat();
        let c = sedef_bed_columns(&ops, &x, &y, '+');
        let f: Vec<&str> = c.split('\t').collect();
        // name score s1 s2 maxlen span comment indel_a indel_b alignB matchB mismatchB ts tv fracMatch fracMatchIndel
        assert_eq!(&f[..16], &["S", "25.0", "+", "+", "12", "12", "m=8.3;g=16.7", "2", "0", "10", "9", "1", "0", "1", "0.9", "0.75"]);
        // gaps upA upB upMatches matches mismatches gaps gap_bases CIGAR 1-errorScaled
        assert_eq!(&f[18..], &["1", "8", "12", "7", "9", "1", "1", "2", "8M2I2M", "0.818182"]);
        assert_eq!(fmt_g(1.0), "1");
        assert_eq!(fmt_g(0.0000123456789), "1.23457e-05");
        assert_eq!(fmt_g(0.0841231), "0.0841231");
    }

    #[test]
    fn two_duplications_in_one_block_are_two_pairs() {
        // X and Y are both duplicated, with 5 kb between them on A and 7 kb on B: two pairs, not the better one only.
        let x = mutate(&synth(31, 5_000), 5, 1);
        let y = mutate(&synth(37, 5_000), 5, 2);
        let mut seq = synth(1, 70_000);
        seq[10_000..15_000].copy_from_slice(&x);
        seq[20_000..25_000].copy_from_slice(&y);
        seq[40_000..45_000].copy_from_slice(&x);
        seq[52_000..57_000].copy_from_slice(&y);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);
        let recs = ok_records(&block(9_000, 26_000, 39_000, 58_000), &seqs);
        let near = |r: &Refined, a0: u64, b0: u64| r.ra0.abs_diff(a0) <= 50 && r.rb0.abs_diff(b0) <= 50;
        assert!(recs.iter().any(|r| near(r, 10_000, 40_000)), "X missing");
        assert!(recs.iter().any(|r| near(r, 20_000, 52_000)), "Y missing");
    }

    #[test]
    fn a_tandem_array_gives_disjoint_pairs_not_one_per_diagonal() {
        // 20 tandem copies of a 1 kb unit on A and on B: every shifted diagonal chains, but the kept pairs must not
        // overlap each other on both axes.
        let unit = synth(51, 1_000);
        let mut seq = synth(1, 80_000);
        for i in 0..20 {
            seq[5_000 + i * 1_000..6_000 + i * 1_000].copy_from_slice(&unit);
            seq[45_000 + i * 1_000..46_000 + i * 1_000].copy_from_slice(&mutate(&unit, 3, i as u64));
        }
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);
        let recs = ok_records(&block(4_000, 26_000, 44_000, 66_000), &seqs);
        assert!(!recs.is_empty());
        for (i, r) in recs.iter().enumerate() {
            for q in &recs[i + 1..] {
                let over = |a0: u64, a1: u64, b0: u64, b1: u64| a0 < b1 && b0 < a1;
                assert!(!(over(r.ra0, r.ra1, q.ra0, q.ra1) && over(r.rb0, r.rb1, q.rb0, q.rb1)), "overlapping pairs");
            }
        }
    }

    /// The full unit-cost DP that `align_counts` bands (scan v2 before the band).
    fn align_counts_full(a: &[u8], b: &[u8]) -> (u64, u64, u64) {
        let (n, m) = (a.len(), b.len());
        if n == 0 || m == 0 {
            return (0, 0, 0);
        }
        let w = m + 1;
        let mut d = vec![0u32; (n + 1) * w];
        for j in 0..=m {
            d[j] = j as u32;
        }
        for i in 1..=n {
            d[i * w] = i as u32;
            let ai = a[i - 1].to_ascii_uppercase();
            for j in 1..=m {
                let sub = d[(i - 1) * w + j - 1] + (ai != b[j - 1].to_ascii_uppercase()) as u32;
                let del = d[(i - 1) * w + j] + 1;
                let ins = d[i * w + j - 1] + 1;
                d[i * w + j] = sub.min(del).min(ins);
            }
        }
        let (mut i, mut j) = (n, m);
        let (mut mat, mut mis, mut up) = (0u64, 0u64, 0u64);
        while i > 0 && j > 0 {
            let same = a[i - 1].to_ascii_uppercase() == b[j - 1].to_ascii_uppercase();
            if d[i * w + j] == d[(i - 1) * w + j - 1] + (!same) as u32 {
                if same {
                    mat += 1;
                    up += (a[i - 1].is_ascii_uppercase() && b[j - 1].is_ascii_uppercase()) as u64;
                } else {
                    mis += 1;
                }
                i -= 1;
                j -= 1;
            } else if d[i * w + j] == d[(i - 1) * w + j] + 1 {
                i -= 1;
            } else {
                j -= 1;
            }
        }
        (mat, mis, up)
    }

    #[test]
    fn the_banded_alignment_counts_what_the_full_dp_counts() {
        let mut x = 5u64;
        let mut r = |n: u64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) % n
        };
        for _ in 0..3_000 {
            let n = r(400) as usize;
            let a: Vec<u8> = (0..n).map(|_| b"ACGTacgt"[r(8) as usize]).collect();
            // b: a with substitutions, insertions and deletions at a random rate, or unrelated sequence
            let rate = r(40);
            let mut b = Vec::new();
            if r(10) == 0 {
                b = (0..r(400)).map(|_| b"ACGT"[r(4) as usize]).collect();
            } else {
                for &c in &a {
                    match r(100) {
                        e if e < rate / 2 => b.push(b"ACGT"[r(4) as usize]),
                        e if e < rate * 3 / 4 => {}
                        e if e < rate => {
                            b.push(c);
                            b.push(b"acgt"[r(4) as usize]);
                        }
                        _ => b.push(c),
                    }
                }
            }
            assert_eq!(align_counts(&a, &b), align_counts_full(&a, &b), "a {} b {}", a.len(), b.len());
            assert_eq!(align_counts(&b, &a), align_counts_full(&b, &a));
        }
    }

    #[test]
    fn an_identity_floor_changes_no_decision_and_no_identity_above_it() {
        // chains of anchors every 60 bases on one diagonal, between a sequence and copies of it at 0-45% substitutions
        let a = synth(77, 20_000);
        for rate in [0u32, 3, 8, 12, 20, 45] {
            let b = mutate(&a, rate, 3);
            let pts: Vec<(u32, i64)> = (0..330).map(|i| (i * 60, i as i64 * 60)).collect();
            let exact = chain_identity(&pts, &a, &b, 16, 400, 0.0);
            let floored = chain_identity(&pts, &a, &b, 16, 400, 90.0);
            assert_eq!(exact.0 >= 90.0, floored.0 >= 90.0, "rate {rate}: {exact:?} {floored:?}");
            if exact.0 >= 90.0 {
                assert_eq!(exact, floored, "rate {rate}");
            }
        }
    }

    #[test]
    fn identity_is_the_alignment_identity() {
        // mutate(rate) substitutes rate% of bases by a random base, a quarter of them by the same base:
        // the true identity is 100 - 0.75 * rate.
        for rate in [4u32, 8, 10] {
            let core = mutate(&synth(41, 10_000), rate, 7);
            let mut seq = synth(1, 40_000);
            seq[5_000..15_000].copy_from_slice(&synth(41, 10_000));
            seq[25_000..35_000].copy_from_slice(&core);
            let mut seqs = HashMap::new();
            seqs.insert("c".to_string(), seq);
            let recs = ok_records(&block(4_000, 16_000, 24_000, 36_000), &seqs);
            let best = recs.iter().max_by_key(|r| r.ra1 - r.ra0).expect("a pair");
            let want = 100.0 - 0.75 * rate as f64;
            assert!((best.est_id - want).abs() <= 1.0, "rate {rate}: est_id {} want {want}", best.est_id);
        }
    }

    #[test]
    fn combinatorial_junk_doesnt_form_long_runs() {
        // A and B both contain 30 copies of a 300 bp repeat, plus a single
        // 2 kb shared core. Only the core should chain; the combinatorial
        // repeat pairs must not inflate coverage.
        let core = mutate(&synth(3, 2_000), 4, 42);
        let rep = synth(9, 300);
        let mut seq = synth(1, 40_000);
        for i in 0..30 {
            let s = 1_000 + i * 500;
            seq[s..s + 300].copy_from_slice(&rep);
        }
        seq[5_000..7_000].copy_from_slice(&core);
        for i in 0..30 {
            let s = 20_000 + i * 500;
            seq[s..s + 300].copy_from_slice(&rep);
        }
        seq[25_000..27_000].copy_from_slice(&core);
        let mut seqs = HashMap::new();
        seqs.insert("c".to_string(), seq);

        let r = refine_block(&block(0, 18_000, 19_000, 37_000), &seqs, &params()).swap_remove(0).0;
        assert_eq!(r.strand, '+');
        assert!(r.ra1 - r.ra0 < 4_000, "span={}", r.ra1 - r.ra0);
        assert!(r.est_id > 90.0, "est_id={}", r.est_id);
    }
}

//! Stage 2: chain candidate window pairs into SD blocks.
//!
//! Deliberately cheap so it runs comfortably on a laptop:
//!
//! 1. Cells (window-index pairs) are grouped into bands of two diagonals
//!    (`diag = b - a`). Within a band, a duplicated segment appears as a
//!    monotonically increasing run even when the two copies drift out of
//!    grid phase by one window.
//! 2. A single sorted walk per band extends a chain while both coordinates
//!    advance by at most `gap` windows -- this bridges small indel gaps
//!    without any k-mer re-extraction.
//! 3. Chains whose A-intervals AND B-intervals overlap by at least
//!    `merge_frac` of the smaller span are unioned (union-find with an
//!    interval sweep line). This reconnects phase-shifted fragments while
//!    refusing to merge merely-nested distinct duplications.
//!
//! Everything is integer sorting and linear scans: ~O(n log n), low memory.

use std::collections::HashMap;
use std::error::Error;
use std::io::BufRead;

#[derive(Debug, Clone)]
pub struct PairRec {
    pub chr_a: String,
    pub s_a: u64,
    pub e_a: u64,
    pub chr_b: String,
    pub s_b: u64,
    pub e_b: u64,
    pub shared: u32,
    /// Scan v2: the window pair shares an all-unmasked seed k-mer (candidates.tsv column 9; true when absent).
    pub upper_seed: bool,
}

#[derive(Debug, Clone)]
pub struct Chain {
    pub ca: String,
    pub cb: String,
    pub a0: u32,
    pub a1: u32, // inclusive window indices, side A
    pub b0: u32,
    pub b1: u32, // side B
    pub score: u32,
    pub cells: u32,
    pub upper_seed: bool,
}

#[derive(Debug, Clone)]
pub struct Block {
    pub chr_a: String,
    pub a0: u64, // 0-based, half-open genomic coords
    pub a1: u64,
    pub chr_b: String,
    pub b0: u64,
    pub b1: u64,
    pub cells: u32,
    pub score: u32,
    pub est_id: f64,
    /// Scan v2: one of the block's cells shares an all-unmasked seed k-mer.
    pub upper_seed: bool,
}

pub struct ChainParams {
    pub window: u64,
    /// Seeding windows start every `stride` bp (a divisor of `window`; scan v1: `window`). Cells are indexed in stride
    /// units, so bands, `gap` (in windows) and block ends keep their bp meaning for any stride.
    pub stride: u64,
    pub gap: u32,
    pub min_score: u32,
    pub merge_frac: f64,
    pub sketch: usize,
    pub k: usize,
    /// Cells below this estimated identity are discarded before chaining.
    pub min_cell_id: f64,
    /// Blocks below this estimated identity are dropped at the end.
    pub min_block_id: f64,
    /// Precomputed: min `shared` count corresponding to `min_cell_id`.
    pub min_shared_cell: u32,
    /// Scan v2 (SEDEF's seed rule): keep only blocks with an `upper_seed` cell.
    pub require_upper_seed: bool,
    /// With require_upper_seed: a block without an unmasked seed is still kept when a block with one, on the same
    /// chromosome pair, is within this many bp on both copies (SEDEF reaches masked stretches by extending from an
    /// unmasked seed). 0 = SEDEF's rule alone.
    pub upper_reach: u64,
}

pub fn load_pairs(
    path: &std::path::Path,
    min_shared: u32,
) -> Result<Vec<PairRec>, Box<dyn Error>> {
    let f = std::fs::File::open(path)?;
    let reader = std::io::BufReader::new(f);
    let mut out = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let t: Vec<&str> = line.split('\t').collect();
        if t.len() < 7 {
            continue;
        }
        let shared: u32 = t[6].parse()?;
        if shared < min_shared {
            continue;
        }
        out.push(PairRec {
            chr_a: t[0].to_string(),
            s_a: t[1].parse()?,
            e_a: t[2].parse()?,
            chr_b: t[3].to_string(),
            s_b: t[4].parse()?,
            e_b: t[5].parse()?,
            shared,
            upper_seed: t.get(8).is_none_or(|v| *v == "1"),
        });
    }
    Ok(out)
}

/// Load a blocks TSV produced by `chain_and_merge` (via the `chain`
/// subcommand). Extra columns (cells/score/est_id) are preserved.
pub fn load_blocks(path: &std::path::Path) -> Result<Vec<Block>, Box<dyn Error>> {
    let f = std::fs::File::open(path)?;
    let reader = std::io::BufReader::new(f);
    let mut out = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let t: Vec<&str> = line.split('\t').collect();
        if t.len() < 9 {
            continue;
        }
        out.push(Block {
            chr_a: t[0].to_string(),
            a0: t[1].parse()?,
            a1: t[2].parse()?,
            chr_b: t[3].to_string(),
            b0: t[4].parse()?,
            b1: t[5].parse()?,
            cells: t[6].parse()?,
            score: t[7].parse()?,
            est_id: t[8].parse()?,
            upper_seed: true,
        });
    }
    Ok(out)
}

/// Invert est_identity: the `shared` count that corresponds to a given
/// per-base identity for full-coverage 2 kb windows.
/// For each block: is a block with an unmasked seed, on the same chromosome pair, within `reach` bp on both copies?
fn near_upper_seed(blocks: &[Block], reach: u64) -> Vec<bool> {
    if reach == 0 {
        return vec![false; blocks.len()];
    }
    let mut up: HashMap<(&str, &str), Vec<(u64, u64, u64, u64)>> = HashMap::new();
    for b in blocks.iter().filter(|b| b.upper_seed) {
        up.entry((b.chr_a.as_str(), b.chr_b.as_str())).or_default().push((b.a0, b.a1, b.b0, b.b1));
    }
    for v in up.values_mut() {
        v.sort_unstable();
    }
    let near = |x0: u64, x1: u64, y0: u64, y1: u64| x0 <= y1 + reach && y0 <= x1 + reach;
    blocks
        .iter()
        .map(|b| {
            let Some(v) = up.get(&(b.chr_a.as_str(), b.chr_b.as_str())) else { return false };
            // upper blocks starting before b.a1 + reach; their A end must reach b.a0 - reach
            let hi = v.partition_point(|u| u.0 <= b.a1 + reach);
            v[..hi].iter().rev().any(|u| near(u.0, u.1, b.a0, b.a1) && near(u.2, u.3, b.b0, b.b1))
        })
        .collect()
}

pub fn shared_for_identity(p: f64, sketch: usize, k: usize) -> u32 {
    let j = p.powi(k as i32) / (2.0 - p.powi(k as i32));
    let s = sketch as f64;
    let shared = (2.0 * s * j / (1.0 + j)).ceil();
    shared.max(1.0) as u32
}

/// Rough per-base identity estimate from mean shared sketch mass.
/// If J is the k-mer-set Jaccard and p the per-base identity, a k-mer
/// survives with probability p^k = J / (J + 1), so invert that.
pub fn est_identity(mean_shared: f64, sketch: usize, k: usize) -> f64 {
    let s = sketch as f64;
    if mean_shared <= 0.0 {
        return 0.0;
    }
    if mean_shared >= s {
        return 100.0;
    }
    let j = mean_shared / (2.0 * s - mean_shared);
    let p = (2.0 * j / (1.0 + j)).powf(1.0 / k as f64);
    100.0 * p
}

fn overlap_frac(x0: u32, x1: u32, y0: u32, y1: u32) -> f64 {
    let hi = x1.min(y1);
    let lo = x0.max(y0);
    if hi < lo {
        return 0.0;
    }
    let ov = (hi - lo + 1) as f64;
    ov / ((x1 - x0 + 1).min(y1 - y0 + 1)) as f64
}

/// Half-open u64 variant for genomic coordinates.
pub(super) fn overlap_frac64(x0: u64, x1: u64, y0: u64, y1: u64) -> f64 {
    let hi = x1.min(y1);
    let lo = x0.max(y0);
    if hi <= lo {
        return 0.0;
    }
    let ov = (hi - lo) as f64;
    ov / ((x1 - x0).min(y1 - y0)) as f64
}

pub(super) struct Dsu {
    parent: Vec<usize>,
}

impl Dsu {
    pub(super) fn new(n: usize) -> Self {
        Dsu {
            parent: (0..n).collect(),
        }
    }
    pub(super) fn find(&mut self, x: usize) -> usize {
        let mut r = x;
        while self.parent[r] != r {
            r = self.parent[r];
        }
        let mut c = x;
        while self.parent[c] != r {
            let n = self.parent[c];
            self.parent[c] = r;
            c = n;
        }
        r
    }
    pub(super) fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent[ra] = rb;
        }
    }
}

pub struct ChainStats {
    pub n_pairs: usize,
    pub n_chains: usize,
    pub n_blocks: usize,
}

pub fn chain_and_merge(pairs: &[PairRec], p: &ChainParams) -> (Vec<Block>, ChainStats) {
    // ---- pass 1: band grouping + per-band diagonal walk ----------------
    // The band (d.div_euclid(2)) groups diagonals in pairs so a one-window
    // phase drift between copies stays inside one chain.
    let stride = p.stride.max(1);
    let per_window = (p.window / stride).max(1) as u32; // stride units per window
    let mut groups: HashMap<(String, String, i64), Vec<(u32, u32, u32, bool)>> = HashMap::new();
    for r in pairs {
        let a = (r.s_a / stride) as u32;
        let b = (r.s_b / stride) as u32;
        let d = b as i64 - a as i64;
        groups
            .entry((r.chr_a.clone(), r.chr_b.clone(), d.div_euclid(2 * per_window as i64)))
            .or_default()
            .push((a, b, r.shared, r.upper_seed));
    }

    let mut chains: Vec<Chain> = Vec::new();
    for ((ca, cb, _band), mut cells) in groups {
        cells.sort_unstable();
        let mut open: Option<Chain> = None;
        let mut i = 0;
        while i < cells.len() {
            // The same `a` can appear on both diagonals of a band; keep the
            // strongest cell so the walk stays strictly increasing.
            let mut j = i;
            let mut best = cells[i];
            let mut up = cells[i].3;
            while j + 1 < cells.len() && cells[j + 1].0 == cells[i].0 {
                j += 1;
                up |= cells[j].3;
                if cells[j].2 > best.2 {
                    best = cells[j];
                }
            }
            i = j + 1;
            let (a, b, s, _) = best;
            let extend = matches!(&open, Some(c) if
                c.a1 < a && c.b1 < b
                && a - c.a1 <= p.gap * per_window && b - c.b1 <= p.gap * per_window);
            if extend {
                let c = open.as_mut().unwrap();
                c.a1 = a;
                c.b1 = b;
                c.score += s;
                c.cells += 1;
                c.upper_seed |= up;
            } else {
                if let Some(c) = open.take() {
                    chains.push(c);
                }
                open = Some(Chain {
                    ca: ca.clone(),
                    cb: cb.clone(),
                    a0: a,
                    a1: a,
                    b0: b,
                    b1: b,
                    score: s,
                    cells: 1,
                    upper_seed: up,
                });
            }
        }
        if let Some(c) = open.take() {
            chains.push(c);
        }
    }
    let n_pairs = pairs.len();
    chains.retain(|c| c.score >= p.min_score);
    let n_chains = chains.len();

    // ---- pass 2: merge chains overlapping on both sides ----------------
    let mut dsu = Dsu::new(chains.len());
    let mut order: Vec<usize> = (0..chains.len()).collect();
    order.sort_by_key(|&i| (chains[i].a0, chains[i].b0));
    let mut active: Vec<usize> = Vec::new();
    for &i in &order {
        active.retain(|&j| chains[j].a1 >= chains[i].a0);
        for &j in &active {
            if chains[i].ca == chains[j].ca
                && chains[i].cb == chains[j].cb
                && overlap_frac(chains[i].a0, chains[i].a1, chains[j].a0, chains[j].a1)
                    >= p.merge_frac
                && overlap_frac(chains[i].b0, chains[i].b1, chains[j].b0, chains[j].b1)
                    >= p.merge_frac
            {
                dsu.union(i, j);
            }
        }
        active.push(i);
    }

    let mut agg: HashMap<usize, (String, String, u32, u32, u32, u32, u32, u32, bool)> = HashMap::new();
    for (i, c) in chains.iter().enumerate() {
        let root = dsu.find(i);
        let e = agg
            .entry(root)
            .or_insert_with(|| (c.ca.clone(), c.cb.clone(), u32::MAX, 0, u32::MAX, 0, 0, 0, false));
        e.2 = e.2.min(c.a0);
        e.3 = e.3.max(c.a1);
        e.4 = e.4.min(c.b0);
        e.5 = e.5.max(c.b1);
        e.6 += c.score;
        e.7 += c.cells;
        e.8 |= c.upper_seed;
    }

    let (w, st) = (p.window, stride);
    let mut blocks: Vec<Block> = agg
        .into_iter()
        .map(|(_, (ca, cb, a0, a1, b0, b1, score, cells, upper_seed))| {
            let mean_shared = score as f64 / cells as f64;
            Block {
                chr_a: ca,
                a0: a0 as u64 * st,
                a1: a1 as u64 * st + w,
                chr_b: cb,
                b0: b0 as u64 * st,
                b1: b1 as u64 * st + w,
                cells,
                score,
                est_id: est_identity(mean_shared, p.sketch, p.k),
                upper_seed,
            }
        })
        .collect();
    blocks.sort_by(|x, y| y.score.cmp(&x.score));
    blocks.retain(|b| b.est_id >= p.min_block_id);

    // Chain-level merging can still leave near-duplicate blocks behind
    // (aggregate intervals overlap even though no individual chain pair
    // qualified). Blocks are few; merge once more at block level.
    let blocks = merge_blocks(blocks, p.merge_frac, p.sketch, p.k);
    let blocks = {
        let mut b = blocks;
        let near_upper = near_upper_seed(&b, p.upper_reach);
        let mut i = 0;
        b.retain(|x| {
            i += 1;
            x.est_id >= p.min_block_id && (!p.require_upper_seed || x.upper_seed || near_upper[i - 1])
        });
        b.sort_by(|x, y| y.score.cmp(&x.score));
        b
    };

    let n_blocks = blocks.len();
    (
        blocks,
        ChainStats {
            n_pairs,
            n_chains,
            n_blocks,
        },
    )
}

/// Union blocks that overlap on both sides by at least `merge_frac` of the
/// smaller span (second-level cleanup of grid-phase near-duplicates).
fn merge_blocks(blocks: Vec<Block>, merge_frac: f64, sketch: usize, k: usize) -> Vec<Block> {
    let n = blocks.len();
    if n <= 1 {
        return blocks;
    }
    let mut dsu = Dsu::new(n);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| (blocks[i].a0, blocks[i].b0));
    let mut active: Vec<usize> = Vec::new();
    for &i in &order {
        active.retain(|&j| blocks[j].a1 > blocks[i].a0);
        for &j in &active {
            if blocks[i].chr_a == blocks[j].chr_a
                && blocks[i].chr_b == blocks[j].chr_b
                && overlap_frac64(blocks[i].a0, blocks[i].a1, blocks[j].a0, blocks[j].a1)
                    >= merge_frac
                && overlap_frac64(blocks[i].b0, blocks[i].b1, blocks[j].b0, blocks[j].b1)
                    >= merge_frac
            {
                dsu.union(i, j);
            }
        }
        active.push(i);
    }

    let mut agg: HashMap<usize, Block> = HashMap::new();
    for (i, b) in blocks.into_iter().enumerate() {
        let root = dsu.find(i);
        match agg.get_mut(&root) {
            None => {
                agg.insert(root, b);
            }
            Some(m) => {
                m.a0 = m.a0.min(b.a0);
                m.a1 = m.a1.max(b.a1);
                m.b0 = m.b0.min(b.b0);
                m.b1 = m.b1.max(b.b1);
                m.cells += b.cells;
                m.score += b.score;
                m.upper_seed |= b.upper_seed;
            }
        }
    }
    let mut out: Vec<Block> = agg.into_values().collect();
    for b in &mut out {
        let mean_shared = b.score as f64 / b.cells as f64;
        b.est_id = est_identity(mean_shared, sketch, k);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params() -> ChainParams {
        ChainParams {
            window: 2000,
            stride: 2000,
            gap: 2,
            min_score: 10,
            merge_frac: 0.5,
            sketch: 256,
            k: 16,
            min_cell_id: 0.0,
            min_block_id: 0.0,
            min_shared_cell: 1,
            require_upper_seed: false,
            upper_reach: 0,
        }
    }

    fn rec(s_a: u64, s_b: u64, shared: u32) -> PairRec {
        PairRec {
            chr_a: "c".into(),
            s_a,
            e_a: s_a + 2000,
            chr_b: "c".into(),
            s_b,
            e_b: s_b + 2000,
            shared, upper_seed: true
        }
    }

    #[test]
    fn diagonal_run_forms_one_chain() {
        let pairs = vec![
            rec(0, 10 * 2000, 30),
            rec(2000, 11 * 2000, 30),
            rec(4000, 12 * 2000, 30),
        ];
        let (blocks, stats) = chain_and_merge(&pairs, &params());
        assert_eq!(stats.n_chains, 1);
        assert_eq!(blocks.len(), 1);
        assert_eq!((blocks[0].a0, blocks[0].a1), (0, 6000));
        assert_eq!((blocks[0].b0, blocks[0].b1), (20_000, 26_000));
    }

    #[test]
    fn phase_drift_stays_in_one_chain() {
        // copies drift by one window (delta diag = 1 -> same band)
        let pairs = vec![rec(0, 0, 30), rec(2000, 2000, 30), rec(4000, 6000, 30)];
        let (blocks, stats) = chain_and_merge(&pairs, &params());
        assert_eq!(stats.n_chains, 1);
        assert_eq!((blocks[0].a0, blocks[0].a1), (0, 6000));
        assert_eq!((blocks[0].b0, blocks[0].b1), (0, 8000));
    }

    #[test]
    fn distinct_nested_duplications_do_not_merge() {
        // chain 1: big duplication A[0..9k] ~ B[20..29k]
        // chain 2: small duplication A[2..6k] ~ B[80..83k] (different partner)
        let pairs = vec![
            rec(0, 20_000, 30),
            rec(2000, 22_000, 30),
            rec(4000, 24_000, 30),
            rec(6000, 26_000, 30),
            rec(8000, 28_000, 30),
            rec(2000, 80_000, 30),
            rec(4000, 82_000, 30),
        ];
        let (blocks, _) = chain_and_merge(&pairs, &params());
        assert_eq!(blocks.len(), 2);
    }

    #[test]
    fn phase_shifted_fragments_merge_into_one_block() {
        // Same SD in two fragments: first 2 cells on diag 0, next 2 cells
        // shifted by one window (diag 1 -> different band -> second chain).
        // Fragments overlap completely on both sides -> one block.
        let pairs = vec![
            rec(0, 0, 30),
            rec(2000, 2000, 30),
            rec(4000, 6000, 30),
            rec(6000, 8000, 30),
        ];
        let (blocks, _) = chain_and_merge(&pairs, &params());
        assert_eq!(blocks.len(), 1);
        assert_eq!((blocks[0].a0, blocks[0].a1), (0, 8000));
    }

    /// One run of three cells at the same window coordinates on each of two chromosome pairs; the blocks as
    /// `(chr_a, a0, a1, chr_b, b0, b1)`, sorted, and the stats.
    fn two_runs(first: (&str, &str), second: (&str, &str)) -> (Vec<(String, u64, u64, String, u64, u64)>, ChainStats) {
        let on = |ca: &str, cb: &str, s_a: u64, s_b: u64| PairRec {
            chr_a: ca.into(),
            s_a,
            e_a: s_a + 2000,
            chr_b: cb.into(),
            s_b,
            e_b: s_b + 2000,
            shared: 30, upper_seed: true
        };
        let mut pairs = vec![];
        for i in 0..3u64 {
            pairs.push(on(first.0, first.1, i * 2000, 20_000 + i * 2000));
            pairs.push(on(second.0, second.1, i * 2000, 20_000 + i * 2000));
        }
        let (blocks, stats) = chain_and_merge(&pairs, &params());
        let mut got: Vec<(String, u64, u64, String, u64, u64)> =
            blocks.iter().map(|b| (b.chr_a.clone(), b.a0, b.a1, b.chr_b.clone(), b.b0, b.b1)).collect();
        got.sort();
        (got, stats)
    }

    fn block(ca: &str, cb: &str) -> (String, u64, u64, String, u64, u64) {
        (ca.to_string(), 0, 6000, cb.to_string(), 20_000, 26_000)
    }

    #[test]
    fn chains_and_blocks_of_different_chromosome_pairs_never_merge() {
        // vendored change (2026-10-13): one run of three cells at the same window coordinates on (a, b) and on (x, y)
        // gives two blocks, each with its own names (the sandbox merged them into one block named after whichever
        // chain its HashMap met first)
        let (got, stats) = two_runs(("a", "b"), ("x", "y"));
        assert_eq!(stats.n_chains, 2);
        assert_eq!(got, vec![block("a", "b"), block("x", "y")]);
    }

    #[test]
    fn runs_on_the_same_first_chromosome_but_different_second_ones_never_merge() {
        // (a, b) against (a, y): the second names alone keep the chains (pass 2) and the blocks (merge_blocks) apart
        let (got, stats) = two_runs(("a", "b"), ("a", "y"));
        assert_eq!(stats.n_chains, 2);
        assert_eq!(got, vec![block("a", "b"), block("a", "y")]);
    }

    #[test]
    fn runs_on_different_first_chromosomes_but_the_same_second_one_never_merge() {
        // (a, b) against (x, b): the first names alone keep the chains and the blocks apart
        let (got, stats) = two_runs(("a", "b"), ("x", "b"));
        assert_eq!(stats.n_chains, 2);
        assert_eq!(got, vec![block("a", "b"), block("x", "b")]);
    }

    #[test]
    fn a_masked_block_is_kept_next_to_an_unmasked_seeded_one() {
        let blk = |a0: u64, b0: u64, up: bool, cb: &str| Block { chr_a: "c".into(), a0, a1: a0 + 10_000, chr_b: cb.into(), b0, b1: b0 + 10_000, cells: 5, score: 200, est_id: 95.0, upper_seed: up };
        let bs = vec![
            blk(0, 100_000, true, "c"),
            blk(20_000, 120_000, false, "c"), // 10 kb past it on both copies: kept
            blk(60_000, 160_000, false, "c"), // 50 kb away: not
            blk(20_000, 300_000, false, "c"), // near on A only: not
            blk(20_000, 120_000, false, "d"), // other chromosome: not
        ];
        assert_eq!(near_upper_seed(&bs, 15_000), vec![true, true, false, false, false]);
        assert_eq!(near_upper_seed(&bs, 0), vec![false; 5]);
    }

}

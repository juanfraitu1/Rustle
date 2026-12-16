// Best co-linear subset per chain for graph_paf.py (register 2445): stdin = k chains, each "len" then a, b, n (i64 LE);
// stdout = one byte per anchor (1 = kept). Weighted DP, each anchor looks back over 50 predecessors (as minimap2).
use std::io::{Read, Write};
fn main() {
    let mut buf = Vec::new();
    std::io::stdin().read_to_end(&mut buf).unwrap();
    let v: Vec<i64> = buf.chunks_exact(8).map(|c| i64::from_le_bytes(c.try_into().unwrap())).collect();
    let (mut i, mut out) = (0usize, Vec::new());
    while i < v.len() {
        let k = v[i] as usize;
        let (a, b, n) = (&v[i + 1..i + 1 + k], &v[i + 1 + k..i + 1 + 2 * k], &v[i + 1 + 2 * k..i + 1 + 3 * k]);
        let (mut f, mut pr) = (n.to_vec(), vec![usize::MAX; k]);
        for x in 0..k {
            for y in x.saturating_sub(50)..x {
                if a[y] + n[y] <= a[x] && b[y] + n[y] <= b[x] && f[y] + n[x] > f[x] { f[x] = f[y] + n[x]; pr[x] = y; }
            }
        }
        let mut m = vec![0u8; k];
        let mut x = (0..k).max_by_key(|&x| (f[x], std::cmp::Reverse(x))).unwrap();
        loop { m[x] = 1; if pr[x] == usize::MAX { break; } x = pr[x]; }
        out.extend_from_slice(&m);
        i += 1 + 3 * k;
    }
    std::io::stdout().write_all(&out).unwrap();
}

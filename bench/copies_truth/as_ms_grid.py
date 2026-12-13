#!/usr/bin/env python3
"""Row 2002: the primary against the truth by its lead on ms AND on AS (user: has ms already decided the near ties?).

    as_ms_grid.py READS.tsv AS_TABLE S1_TOTAL S2_TOTAL LABEL     READS.tsv = neutral_truth.py's table (row 1785)

Lead of the primary over the read's best other alignment: on AS from READS.tsv's loci, on ms from the score table
(columns 7-9: best ms, second ms, primary's ms). Bins: below a rival, 0, 1-5, 6-10, > 10. Per cell (weighted to the sample
as as10_truth.py): reads, primary at the origin, primary not at it, several copies fit equally (truth: tie), truth cannot judge."""
import sys, collections
BINS = ('below a rival', '0', '1-5', '6-10', '> 10')
def b(d): return BINS[0] if d < 0 else BINS[1] if d == 0 else BINS[2] if d <= 5 else BINS[3] if d <= 10 else BINS[4]
assert [b(x) for x in (-3, 0, 5, 6, 10, 11)] == ['below a rival', '0', '1-5', '6-10', '6-10', '> 10']
def ms_lead(best, second, prim): return prim - best if prim < best else (best - second if second >= 0 else 10 ** 6)
assert ms_lead(100, 90, 100) == 10 and ms_lead(100, 100, 100) == 0 and ms_lead(100, 95, 95) == -5 and ms_lead(100, -1, 100) > 10

def main():
    tsv, table, n1, n2, lab = sys.argv[1:]
    rows = [f for f in (l.rstrip('\n').split('\t') for l in open(tsv)) if f[0] != 'read' and f[1] != 'S0']
    took = collections.Counter(f[1] for f in rows); w = {'S1': int(n1) / took['S1'], 'S2': int(n2) / took['S2']}
    want = {f[0] for f in rows}; ms = {}
    for l in open(table):
        if l[0] != '#' and l.split('\t', 1)[0] in want:
            f = l.split('\t', 9); ms[f[0]] = ms_lead(int(f[6]), int(f[7]), int(f[8]))
    K = ('right', 'wrong', 'several', 'unjudged'); C = collections.Counter(); N = collections.Counter()
    for f in rows:
        AS = [int(x.rsplit(':AS', 1)[1]) for x in f[6].split(';')]; p = int(f[4].split(';')[0].split('=')[1])
        if f[0] not in ms or len(AS) < 2 or p >= len(AS): continue
        org = {int(i) for i in f[5].split(',') if i}
        k = ('right' if p in org else 'wrong') if f[3] == 'decidable' else 'several' if f[3] == 'tie' else 'unjudged'
        for key in ((b(ms[f[0]]), b(AS[p] - max(a for i, a in enumerate(AS) if i != p))), (b(ms[f[0]]), 'ALL'), ('ALL', b(AS[p] - max(a for i, a in enumerate(AS) if i != p)))):
            C[key + (k,)] += w[f[1]]; N[key + (k,)] += 1
    print(f'## {lab}: {len(rows)} sampled reads (weights S1 {w["S1"]:.2f}, S2 {w["S2"]:.2f}); counts weighted, [sampled decidable reads]')
    print('ms lead\tAS lead\treads\tprimary right\tprimary wrong\tseveral copies fit\tunjudged\tprimary right of decidable\tseveral of (decidable + several)')
    for m in BINS + ('ALL',):
        for a in BINS + ('ALL',):
            if m == 'ALL' and a == 'ALL': continue
            r, x, s, u = (C[(m, a, k)] for k in K); n = N[(m, a, 'right')] + N[(m, a, 'wrong')]
            if r + x + s + u: print(f'{m}\t{a}\t{r + x + s + u:.0f}\t{r:.0f}\t{x:.0f}\t{s:.0f}\t{u:.0f}\t' + (f'{r / (r + x):.3f} [{n}]' if r + x else 'NA') + '\t' + (f'{s / (r + x + s):.3f}' if r + x + s else 'NA'))

if __name__ == '__main__': main()

#!/usr/bin/env python3
"""Is a locus inside a tandem (satellite) array? No annotation: 15-mer recurrence in the locus +- 5 kb (PREREG Amendment 4).
usage: satkind.py --selftest
       satkind.py fit FASTA TRUTH.bed                    T from random 12 kb stretches of chr1-chr12
       satkind.py loci FAM_DIR FASTA OUT.tsv [TRUTH.bed]  share per family locus; with TRUTH also truth_frac
"""
import sys, random, collections, bisect
import numpy as np
K, PAD, MIN_OCC = 15, 5000, 3
CODE = np.full(256, 4, np.uint8); CODE[[65, 67, 71, 84]] = [0, 1, 2, 3]


def share(seq):
    """Share of 15-mer positions (no N) whose 15-mer occurs >= 3 times in seq, either strand not merged."""
    c = CODE[np.frombuffer(seq.upper().encode(), np.uint8)].astype(np.int64)
    if len(c) < K + 1:
        return 0.0
    bad = np.convolve(c == 4, np.ones(K, int), 'valid') > 0
    h = np.zeros(len(c) - K + 1, np.int64)
    for i in range(K):
        h = h * 4 + (c[i:len(c) - K + 1 + i] & 3)
    h = h[~bad]
    if not len(h):
        return 0.0
    _, inv, cnt = np.unique(h, return_inverse=True, return_counts=True)
    return float((cnt[inv] >= MIN_OCC).mean())


def load_bed(path, keep=None):
    d = collections.defaultdict(list)
    for l in open(path):
        f = l.split('\t')
        if keep is None or keep(f): d[f[0]].append((int(f[1]), int(f[2])))
    out = {}
    for c, v in d.items():                      # merged, sorted
        v.sort(); m = [list(v[0])]
        for s, e in v[1:]:
            if s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        out[c] = ([x[0] for x in m], [x[1] for x in m])
    return out


def frac(bed, c, s, e):
    if c not in bed or e <= s: return 0.0
    S, E = bed[c]; i = max(0, bisect.bisect_right(S, s) - 1); n = 0
    while i < len(S) and S[i] < e:
        n += max(0, min(e, E[i]) - max(s, S[i])); i += 1
    return n / (e - s)


def pr(rows, T):
    tp = sum(t and x >= T for x, t in rows); p = sum(x >= T for x, _ in rows); t = sum(t for _, t in rows)
    return tp / max(1, t), tp / max(1, p)


def fit(fa_path, truth):
    import pysam
    fa = pysam.FastaFile(fa_path); bed = load_bed(truth); rng = random.Random(0)
    chroms = [f'chr{i}' for i in range(1, 13)]; L = [fa.get_reference_length(c) for c in chroms]
    rows = []
    while len(rows) < 4000:
        c = rng.choices(chroms, L)[0]; s = rng.randrange(0, fa.get_reference_length(c) - 12000)
        rows.append((share(fa.fetch(c, s, s + 12000)), frac(bed, c, s + 5000, s + 7000) >= 0.5))
    best = max((t / 100 for t in range(2, 96)), key=lambda T: min(pr(rows, T)))
    print(f'development stretches {len(rows)}, in satellite {sum(t for _, t in rows)}')
    for T in sorted({0.05, 0.1, 0.2, 0.3, 0.5, best}):
        print(f"T={T:.2f} recall {pr(rows, T)[0]:.3f} precision {pr(rows, T)[1]:.3f}{'   <- chosen' if T == best else ''}")
    print(f'T\t{best}')


def loci(fam, fa_path, out, truth=None):
    import pysam
    fa = pysam.FastaFile(fa_path); bed = load_bed(truth) if truth else None
    members = {g for l in open(f'{fam}/pair_family.tsv') for g in l.split()[:2]}
    with open(out, 'w') as fh:
        print('locus', 'chrom', 'start', 'end', 'share', 'truth_frac', sep='\t', file=fh)
        for i, l in enumerate(open(f'{fam}/genes.tsv')):
            f = l.split('\t')
            if not i or f[0] not in members: continue
            c, s, e = f[6], int(f[7]) - 1, int(f[8])
            x = share(fa.fetch(c, max(0, s - PAD), min(fa.get_reference_length(c), e + PAD)))
            print(f[0], c, s, e, f'{x:.4f}', f'{frac(bed, c, s, e):.3f}' if bed else '', sep='\t', file=fh)


def selftest():
    rng = random.Random(1); rs = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    mut = lambda s, p: ''.join(c if rng.random() > p else rng.choice('ACGT') for c in s)
    assert share(rs(12000)) < 0.01
    unit = rs(171); assert share(''.join(mut(unit, 0.02) for _ in range(70))) > 0.8        # array of near-identical monomers
    assert share(rs(6000) + 'CA' * 150 + rs(6000)) < 0.05                                  # one microsatellite in unique sequence
    two = rs(6000); assert share(two + mut(two, 0.02)) < 0.01                              # a duplication (2 copies) is not an array
    assert share('ACGTN' * 10) == 0.0
    b = {'c': ([10, 100], [20, 200])}; assert frac(b, 'c', 0, 40) == 0.25 and frac(b, 'x', 0, 9) == 0
    print('selftest ok')


if __name__ == '__main__':
    selftest() if sys.argv[1] == '--selftest' else fit(*sys.argv[2:4]) if sys.argv[1] == 'fit' else loci(*sys.argv[2:])

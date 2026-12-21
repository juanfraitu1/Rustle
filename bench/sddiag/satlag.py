#!/usr/bin/env python3
"""POST HOC diagnosis of the missed beta-satellite loci: identity between a stretch and itself shifted by d bases
(d = 2..500), the best d and its match rate. An array of diverged monomers has a high rate at its monomer length even
when no 15-mer recurs exactly. usage: satlag.py TAG FASTA   -> fam_TAG.lag.tsv (locus, best_lag, rate, base)"""
import sys, csv, numpy as np, pysam, satkind as S


def lag(seq, maxlag=500):
    """(best lag, match rate at it, match rate expected from base composition)"""
    c = S.CODE[np.frombuffer(seq.upper().encode(), np.uint8)]
    if len(c) < 2 * maxlag: return 0, 0.0, 0.0
    ok = c < 4; best = (0, 0.0)
    for d in range(2, maxlag + 1):
        v = ok[d:] & ok[:-d]; n = int(v.sum())
        if n < 500: continue
        r = float(((c[d:] == c[:-d]) & v).sum()) / n
        if r > best[1]: best = (d, r)
    p = np.bincount(c[ok], minlength=4) / max(1, int(ok.sum()))
    return best[0], best[1], float((p ** 2).sum())


if __name__ == '__main__':
    import random
    rng = random.Random(2); rs = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    mut = lambda s, p: ''.join(c if rng.random() > p else rng.choice('ACGT') for c in s)
    u = rs(68); d, r, b = lag(''.join(mut(u, 0.2) for _ in range(150)))      # 20 % changed per monomer: no exact 15-mers left, lag still sees it
    assert d % 68 == 0 and r > 0.6 and S.share(''.join(mut(u, 0.2) for _ in range(150))) < 0.23, (d, r)
    assert lag(rs(12000))[1] < 0.3
    t, fa = sys.argv[1], pysam.FastaFile(sys.argv[2])
    with open(f'fam_{t}.lag.tsv', 'w') as fh:
        print('locus', 'best_lag', 'rate', 'base', sep='\t', file=fh)
        for r in csv.DictReader(open(f'fam_{t}.sat.tsv'), delimiter='\t'):
            s, e = int(r['start']), int(r['end'])
            d, x, b = lag(fa.fetch(r['chrom'], max(0, s - S.PAD), e + S.PAD))
            print(r['locus'], d, f'{x:.3f}', f'{b:.3f}', sep='\t', file=fh)

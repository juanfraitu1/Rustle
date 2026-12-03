#!/usr/bin/env python3
"""PREREG r2076 (docs/PREREG_reference_fit_2026-12-03.md), report only: is a close assembly "close enough" per FAMILY?
Cross of row 1972 (per read: the paralog its own-haplotype mapping retains, and the paralog under its CHM13 primary) with
row 2058 (per family: loci on CHM13, HG002 mat, HG002 pat). Per family: AGREEMENT = share of retained reads whose CHM13
primary is on the same paralog. A family DIFFERS when mat or pat loci != CHM13 loci.

  reference_fit.py score AGREE.tsv IN_COPIES.tsv R2058_RESULT
  reference_fit.py --selftest"""
import sys, collections, statistics
MINREADS, BAD = 50, 0.80

def table(agree, gene_fam, loci):
    """agree rows (read, verdict, own paralog, chm13 paralog, tie) -> {family: [reads, same, clear reads, clear same]}"""
    T = collections.defaultdict(lambda: [0, 0, 0, 0])
    for q, v, par, chm, tie in agree:
        f = gene_fam.get(par)
        if v != 'retained' or f not in loci: continue
        t = T[f]; t[0] += 1; t[1] += chm == par
        if tie == 'clear': t[2] += 1; t[3] += chm == par
    return T

def score(agree_p, copies_p, r58):
    gene_fam = {f[2]: f[0] for f in (l.split('\t') for l in list(open(copies_p))[1:])}
    loci = {}
    for l in open(r58):
        f = l.rstrip('\n').split('\t')
        if f[0].startswith(('#', 'family')) or len(f) < 6: continue
        loci[f[0]] = (int(f[2]), int(f[3]), int(f[4]))
    rows = [l.rstrip('\n').split('\t') for l in open(agree_p)]
    T = table(rows, gene_fam, loci)
    nmap = sum(1 for r in rows if r[1] == 'retained'); nin = sum(t[0] for t in T.values())
    print(f'# retained reads {nmap}, in a row 2058 family {nin} ({nin / max(1, nmap):.3f})')
    print(f'# S0 at least 0.80 of the retained reads fall in a row 2058 family -> ' + ('HOLDS' if nin >= 0.8 * nmap else 'FAILS'))
    print('family\tchm13_loci\tmat_loci\tpat_loci\tdiffers\treads\tagreement\tclear_reads\tclear_agreement')
    F = {}
    for f, (n, s, cn, cs) in sorted(T.items(), key=lambda x: x[1][1] / x[1][0]):
        c, m, p = loci[f]; d = int(m != c or p != c)
        if n >= MINREADS: F[f] = (d, s / n, n, n - s)
        print(f, c, m, p, d, n, f'{s / n:.3f}', cn, f'{cs / cn:.3f}' if cn else '-', sep='\t')
    A = {d: [v[1] for v in F.values() if v[0] == d] for d in (0, 1)}
    print(f'# families with >= {MINREADS} retained reads: {len(F)} (differ {len(A[1])}, same count {len(A[0])})')
    if min(len(A[0]), len(A[1])) < 10: print('# READING: fewer than 10 families in a class -> too few to read'); return
    m0, m1 = statistics.median(A[0]), statistics.median(A[1])
    print(f'# X1 median agreement: same count {m0:.3f}, differ {m1:.3f}; gap {m0 - m1:.3f} (bar >= 0.10) -> ' + ('HOLDS' if m0 - m1 >= 0.10 else 'FAILS'))
    bad = [f for f, v in F.items() if v[1] < BAD]; bd = sum(F[f][0] for f in bad)
    print(f'# X2 families with agreement < {BAD}: {len(bad)}; of them differ {bd} (bar >= 2/3) -> ' + ('too few (< 10)' if len(bad) < 10 else 'HOLDS' if bd >= 2 * len(bad) / 3 else 'FAILS'))
    dis = sum(v[3] for v in F.values()); disd = sum(v[3] for v in F.values() if v[0]); rd = sum(v[2] for v in F.values() if v[0]); r = sum(v[2] for v in F.values())
    print(f'# X3 disagreeing reads {dis}: in families that differ {disd} = {disd / max(1, dis):.3f} (bar >= 0.60); those families hold {rd / max(1, r):.3f} of the reads -> ' + ('HOLDS' if disd >= 0.6 * dis else 'FAILS'))
    for d, name in ((0, 'same count'), (1, 'differ')):
        print(f'# reported, {name}: families with agreement >= 0.90: {sum(a >= 0.9 for a in A[d])} of {len(A[d])}')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        rows = [('r1', 'retained', 'g1', 'g1', 'clear'), ('r2', 'retained', 'g1', 'g2', 'exact tie'), ('r3', 'ambiguous', '.', 'g1', 'clear'), ('r4', 'retained', 'gx', 'gx', 'clear')]
        T = table(rows, {'g1': 'F1', 'g2': 'F1', 'gx': 'F9'}, {'F1': (2, 2, 3)})
        assert dict(T) == {'F1': [2, 1, 1, 1]}, dict(T)   # ambiguous reads and families outside row 2058 are left out
        print('selftest ok')
    else: score(*a[1:4])

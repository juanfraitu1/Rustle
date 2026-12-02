#!/usr/bin/env python3
"""PREREG r2058 (docs/PREREG_assembly_copies_2026-12-02.md): an assembly-level truth for extra copies. Every CHM13 copy's gene
span is aligned (minimap2 asm20, secondaries) to CHM13, HG002 mat and HG002 pat; a hit counts when it covers >= 0.80 of the
copy at >= 0.90 identity; a family's hits on one genome merged by overlap = its loci there. EXTRA = max(mat, pat) > CHM13 loci.
T0 (truth sanity, before any rule is judged): on families where mat + pat - 2 x CHM13 != 0 and the DNA excess |E| >= 0.75,
the signs agree on >= 0.70. Then rows 2056 and 2057 are re-scored on this truth with their own bars.

  assembly_copies.py score CHM.paf MAT.paf PAT.paf R2056_RESULT R2057_RESULT
  assembly_copies.py --selftest"""
import sys, collections
COV, IDN = 0.80, 0.90

def hits(paf):
    H = collections.defaultdict(list)
    for l in open(paf):
        f = l.split('\t'); ql, qs, qe, m, a = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
        if (qe - qs) / ql >= COV and m / a >= IDN: H[f[0].split('|')[0]].append((f[5], int(f[7]), int(f[8])))
    return H

def nloci(iv):
    n = 0; last = {}
    for c, s, e in sorted(iv):
        if c in last and s < last[c]: last[c] = max(last[c], e)
        else: n += 1; last[c] = e
    return n

def table(path):
    rows = {}
    for l in open(path):
        if l.startswith(('#', 'family')): continue
        f = l.rstrip('\n').split('\t'); rows[f[0]] = f
    return rows

def judge(name, fams, over, extra, put):
    K = collections.Counter()
    for f in fams:
        o, x, p = over[f], extra[f], put[f]
        K['over'] += o; K['extra'] += x; K['both'] += o and x
        K['put no-extra'] += 0 if x else p; K['kept no-extra'] += p if o and not x else 0
        K['put extra'] += p if x else 0; K['kept extra'] += p if o and x else 0
    drop = 1 - K['kept no-extra'] / max(1, K['put no-extra']); keep = K['kept extra'] / max(1, K['put extra'])
    pr = K['both'] / max(1, K['over']); rc = K['both'] / max(1, K['extra'])
    print(f'# {name}: over {K["over"]} extra {K["extra"]} both {K["both"]}; precision {pr:.3f} recall {rc:.3f}; '
          f'drop {drop:.3f} of {K["put no-extra"]}; keep {K["kept extra"]} of {K["put extra"]}')
    return drop, keep, K['put extra'], pr, rc

def score(chm, mat, pat, r56, r57):
    C, M, P = hits(chm), hits(mat), hits(pat); A = table(r56); B = table(r57); fams = sorted(A)
    T = {f: (nloci(C[f]), nloci(M[f]), nloci(P[f])) for f in fams}
    print('family\tannotated\tchm13_loci\tmat_loci\tpat_loci\textra\tdna_excess')
    agree = n = 0
    for f in fams:
        c, m, p = T[f]; d = m + p - 2 * c; E = float(B[f][2])
        print(f, A[f][1], c, m, p, int(max(m, p) > c), f'{E:.2f}', sep='\t')
        if d != 0 and abs(E) >= 0.75: n += 1; agree += (d > 0) == (E > 0)
    t0 = agree / n if n else float('nan')
    print(f'# T0 sign agreement assembly v DNA {agree} of {n} = {t0:.3f} (bar 0.70) -> {"HOLDS" if n and t0 >= 0.70 else "FAILS: rules not judged"}')
    print(f'# families with no CHM13 self-hit (copy filter too strict?) {sum(1 for f in fams if T[f][0] == 0)}')
    if not (n and t0 >= 0.70): return
    extra = {f: int(max(T[f][1], T[f][2]) > T[f][0]) for f in fams}; put = {f: int(A[f][8]) for f in fams}
    d, k, pe, _, _ = judge('row 2056 counting rule', fams, {f: int(A[f][7]) for f in fams}, extra, put)
    print(f'#   2056 K1 (drop >= 0.80, keep >= 0.50 on >= 5) -> {"HOLDS" if d >= 0.8 and pe >= 5 and k >= 0.5 else "keep NOT TESTABLE, drop " + ("holds" if d >= 0.8 else "fails") if pe < 5 else "FAILS"}')
    d, k, pe, pr, rc = judge('row 2057 DNA rule', fams, {f: int(B[f][3]) for f in fams}, extra, put)
    print(f'#   2057 K1 drop >= 0.80 and K2 precision, recall >= 0.50 -> {"HOLD" if d >= 0.8 and pr >= 0.5 and rc >= 0.5 else "FAIL"}')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert nloci([('a', 0, 10), ('a', 5, 20), ('a', 30, 40), ('b', 0, 5)]) == 3
        print('selftest ok')
    else: score(*a[1:6])

#!/usr/bin/env python3
"""PREREG r2061 (docs/PREREG_putative_where_2026-12-02.md): do the putative consensuses whose bases HG002's DNA lacks at
their copy (row 2059 median AF < 0.05 on >= 5 sites) exist elsewhere in HG002? Consensus -> CHM13, mat, pat (splice:hq -c,
secondaries). EXISTS = best hap hit covers >= 0.90 at identity >= 0.995 and beats CHM13's best identity; AT COPY = that hit
overlaps a row 2058 hit of the call's own copy on the same haplotype; else ELSEWHERE.

  putative_where.py score R2059_RESULT CHM.paf MAT.paf PAT.paf R2058_MAT.paf R2058_PAT.paf
  putative_where.py --selftest"""
import sys, collections
COV, IDN = 0.90, 0.995

def best(paf):
    B = {}
    for l in open(paf):
        f = l.split('\t'); ql, qs, qe, m, a = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
        x = ((qe - qs) / ql, m / a, f[5], int(f[7]), int(f[8]))
        if f[0] not in B or (x[0] >= COV, x[1]) > (B[f[0]][0] >= COV, B[f[0]][1]): B[f[0]] = x
    return B

def copy_hits(paf):
    H = collections.defaultdict(list)
    for l in open(paf):
        f = l.split('\t')
        if (int(f[3]) - int(f[2])) / int(f[1]) >= 0.80 and int(f[9]) / int(f[10]) >= 0.90: H[f[0].split('|')[1]].append((f[5], int(f[7]), int(f[8])))
    return H

def where(hit, own):
    _, _, c, s, e = hit
    return 'at copy' if any(c == oc and s < oe and os < e for oc, os, oe in own) else 'elsewhere'

def score(r59, chm, mat, pat, cm, cp):
    calls = [f for f in (l.rstrip('\n').split('\t') for l in open(r59)) if not f[0].startswith(('#', 'candidate'))
             and int(f[3]) >= 5 and f[4] != 'nan' and float(f[4]) < 0.05]
    C, M, P = best(chm), best(mat), best(pat); O = {'mat': copy_hits(cm), 'pat': copy_hits(cp)}
    print('candidate\tfamily\tfamily_extra\tchm13_cov_id\tmat_cov_id\tpat_cov_id\tverdict')
    K = collections.Counter()
    for f in calls:
        q = f[0]; cid = C.get(q, (0, 0))[1]; v = []
        for h, B in (('mat', M), ('pat', P)):
            x = B.get(q)
            if x and x[0] >= COV and x[1] >= IDN and x[1] > cid: v.append(f'{h} {where(x, O[h][f[2]])}')
        verdict = '; '.join(v) or 'not in HG002'
        fmt = lambda x: f'{x[0]:.2f}/{x[1]:.4f}' if x else '-'
        print(q, f[1], f[6], fmt(C.get(q)), fmt(M.get(q)), fmt(P.get(q)), verdict, sep='\t')
        K['calls'] += 1; K['exists elsewhere'] += 'elsewhere' in verdict; K['exists at copy only'] += bool(v) and 'elsewhere' not in verdict
        K['not in HG002'] += not v
    for k, n in K.items(): print(f'# {k}\t{n}')
    r = K['exists elsewhere'] / max(1, K['calls'])
    print(f'# W1 exists elsewhere {r:.3f} (bar 0.50) -> {"HOLDS" if r >= 0.5 else "FAILS"}')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert where((1, 1, 'c', 10, 20), [('c', 15, 30)]) == 'at copy' and where((1, 1, 'c', 10, 20), [('d', 0, 30)]) == 'elsewhere'
        print('selftest ok')
    else: score(*a[1:7])

#!/usr/bin/env python3
"""PREREG r2091 (docs/PREREG_read_class_2026-12-03.md): checks of tools/read_class.py.
  planted PLANT_DIR SCENARIO READ_CLASS.tsv.gz [PLANT_DIR SCENARIO READ_CLASS.tsv.gz ...]
      V1: planted reads of copies that have an identical twin (unit of >= 2 copies) are `shared`; reads of copies without one are not
  flag READ_CLASS.loci.tsv TIES.placed.tsv copies.gtf CHM.copies.tsv NAME=TABLE ...
      V2: per annotation family the contested share of its reads; does it separate the families that fail on at least half
      of the eight human references (row 2086 tables) from those that never fail? (rank AUC)
  read_class_check.py --selftest"""
import sys, os, re, gzip, collections

def auc(pos, neg):
    """probability that a positive ranks above a negative (ties = 1/2)"""
    if not pos or not neg: return None
    return sum((p > n) + 0.5 * (p == n) for p in pos for n in neg) / (len(pos) * len(neg))

def planted(*a):
    T = collections.Counter(); I = collections.Counter()
    for i in range(0, len(a), 3):
        d, sc, rc = a[i:i + 3]
        U = {f[1]: int(f[4]) for f in (l.rstrip('\n').split('\t') for l in list(open(f'{d}/units.tsv'))[1:])}
        cls = {}; ident = {}
        with gzip.open(rc, 'rt') as f:
            for l in f:
                x = l.rstrip('\n').split('\t'); cls[x[0]] = x[1]; ident[x[0]] = x[3] != '.'
        for l in open(f'{d}/{sc}.truth.tsv'):
            q, cp = l.rstrip('\n').split('\t')[:2]
            if cp in U: k = 'twin' if U[cp] >= 2 else 'single'; T[(k, cls.get(q, 'clear'))] += 1; I[(k, ident.get(q, False))] += 1
    for k in ('twin', 'single'):
        n = sum(v for (a_, _), v in T.items() if a_ == k)
        print(f'# reads of copies {"with an identical twin" if k == "twin" else "without one"}: {n}: ' + ', '.join(f'{c} {T[(k, c)]} ({T[(k, c)] / max(1, n):.3f})' for c in ('shared', 'shared_contested', 'contested', 'clear')))
    nt = sum(v for (a_, _), v in T.items() if a_ == 'twin'); ns = sum(v for (a_, _), v in T.items() if a_ == 'single')
    a1 = T[('twin', 'shared')] / max(1, nt); a2 = T[('single', 'shared')] / max(1, ns)
    b1 = I[('twin', True)] / max(1, nt); b2 = I[('single', True)] / max(1, ns)
    print(f'# V1b (set after V1 failed) reads with an identical place listed: with a twin {b1:.3f} (bar >= 0.80); without a twin {b2:.3f} (reported) -> ' + ('HOLDS' if b1 >= 0.80 else 'FAILS'))
    print(f'# V1 shared among reads with a twin {a1:.3f} (bar >= 0.80) and among reads without {a2:.3f} (bar <= 0.05) -> ' + ('HOLDS' if a1 >= 0.80 and a2 <= 0.05 else 'FAILS'))

def flag(loci_p, placed_p, gtf, chm_cop, *tables):
    L = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); s, e = int(f[3]) - 1, int(f[4]); x = L.get(g)
            L[g] = (f[0], min(s, x[1]) if x else s, max(e, x[2]) if x else e)
    byc = collections.defaultdict(list)
    for g, (c, s, e) in L.items(): byc[c].append((s, e, g))
    rc = {f[0]: (int(f[1]), int(f[2])) for f in (l.rstrip('\n').split('\t') for l in list(open(loci_p))[1:])}
    placed = {f[0]: int(f[1]) for f in (l.rstrip('\n').split('\t') for l in list(open(placed_p))[1:]) if len(f) > 1 and f[1].isdigit()}
    fam_loci = collections.defaultdict(set)
    for f in (l.rstrip('\n').split('\t') for l in list(open(chm_cop))[1:]):
        c, s, e = f[2], int(f[3]), int(f[4])
        for a, b, g in byc.get(c, ()):
            if min(b, e) - max(a, s) >= min(1000, 0.5 * (e - s)): fam_loci[f[0]].add(g)
    share = {}
    for fam, gs in fam_loci.items():
        co = sum(rc.get(g, (0, 0))[1] for g in gs); tot = sum(placed.get(g, 0) + sum(rc.get(g, (0, 0))) for g in gs)
        if tot >= 50: share[fam] = co / tot
    T = {}
    for x in tables:
        n, p = x.split('=', 1); T[n] = {}
        for l in open(p):
            f = l.rstrip('\n').split('\t')
            if l[0] != '#' and f[0] != 'family' and f[7] != '-' and int(f[1]) - int(f[6]) >= 50: T[n][f[0]] = float(f[7])
    refs = sorted(T); fails = collections.Counter(f for n in refs for f, a in T[n].items() if a < 0.98); seen = collections.Counter(f for n in refs for f in T[n])
    often = [f for f, k in fails.items() if k >= len(refs) / 2 and f in share]; never = [f for f, k in seen.items() if k == len(refs) and f not in fails and f in share]
    a = auc([share[f] for f in often], [share[f] for f in never])
    print(f'# families with >= 50 reads at their loci: {len(share)}; failing on at least half of the references {len(often)}, never failing {len(never)}')
    med = lambda v: sorted(v)[len(v) // 2] if v else float('nan')
    print(f'# median contested share: failing {med([share[f] for f in often]):.4f}, never failing {med([share[f] for f in never]):.4f}')
    print('# V2 ' + ('too few families (< 8 in a class)' if min(len(often), len(never)) < 8 else f'contested share separates them, rank AUC {a:.3f} (bar >= 0.75) -> ' + ('HOLDS' if a >= 0.75 else 'FAILS')))
    print('# highest contested share: ' + '; '.join(f'{f} {share[f]:.3f}{" *" if f in often else ""}' for f in sorted(share, key=lambda f: -share[f])[:15]) + '   (* = fails on at least half of the references)')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert auc([3, 4], [1, 2]) == 1.0 and auc([1], [1]) == 0.5 and auc([1, 3], [2]) == 0.5 and auc([], [1]) is None
        print('selftest ok')
    else: {'planted': planted, 'flag': flag}[a[0]](*a[1:])

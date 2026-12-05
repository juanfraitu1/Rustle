#!/usr/bin/env python3
"""Row 2139 (docs/PREREG_family_reference_2026-12-05.md): one reference per family, chosen by read fit.

    family_reference.py NAME=READTAB.tsv ...      (read tables of own_genome_sim.py readtab; CHM13 must be one NAME)"""
import sys, collections
DEN = ('RIGHT', 'WRONG', 'ABSENT', 'UNMAPPED')

def load(p):
    """-> {read: (family, wrong 0/1, de, contested 0/1)}"""
    T = {}
    for l in list(open(p))[1:]:
        f = l.rstrip('\n').split('\t')
        if f[2] in DEN: T[f[0]] = (f[1], int(f[2] != 'RIGHT'), float(f[5]), int(int(f[6]) <= 10))
    return T

def tables(T, order, minreads=50):
    """-> {family: {ref: (n, wrong, mean de, contested share)}} on the reads scored in every table"""
    common = set.intersection(*(set(t) for t in T.values())); byf = collections.defaultdict(list)
    for q in common: byf[T['CHM13'][q][0]].append(q)
    F = {}
    for f, qs in byf.items():
        if len(qs) < minreads: continue
        F[f] = {r: (len(qs), sum(T[r][q][1] for q in qs), sum(T[r][q][2] for q in qs) / len(qs), sum(T[r][q][3] for q in qs) / len(qs)) for r in order}
    return F, len(common)

def bars(F, pool, base):
    """-> {arm: (W choice, W oracle, W base, families chosen != base better / worse)}; base = a reference name or 'random'"""
    out = {}
    wb = lambda f: F[f][base][1] if base != 'random' else sum(F[f][r][1] for r in pool) / len(pool)
    for arm, k in (('D', 2), ('C', 3)):
        ch = {f: min(pool, key=lambda r: (F[f][r][k], pool.index(r))) for f in F}
        out[arm] = (sum(F[f][ch[f]][1] for f in F), sum(min(F[f][r][1] for r in pool) for f in F), sum(wb(f) for f in F),
                    sum(F[f][ch[f]][1] < wb(f) for f in F), sum(F[f][ch[f]][1] > wb(f) for f in F), ch)
    return out

def selftest():
    T = {'CHM13': {f'q{i}': ('F1', int(i < 10), 0.02, 0) for i in range(60)}, 'A': {f'q{i}': ('F1', 0, 0.01, 0) for i in range(60)}}
    F, n = tables(T, ['CHM13', 'A']); b = bars(F, ['CHM13', 'A'], 'CHM13')['D']
    assert n == 60 and b[:5] == (0, 0, 10, 1, 0), b
    print('family_reference selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    T = dict((a.split('=', 1)[0], load(a.split('=', 1)[1])) for a in sys.argv[1:])
    order = ['CHM13'] + sorted(r for r in T if r != 'CHM13'); hp = order[1:]
    F, n = tables(T, order); nr = sum(v['CHM13'][0] for v in F.values())
    print(f'references {len(order)}; reads scored on all {n}; families with >= 50 such reads {len(F)} ({nr} reads)')
    for r in order: print(f'  fixed {r}: wrong {sum(F[f][r][1] for f in F)}')
    A = bars(F, order, 'CHM13'); B = bars(F, hp, 'random'); best = min(sum(F[f][r][1] for f in F) for r in hp)
    for arm, name in (('D', 'lowest mean de'), ('C', 'lowest contested share')):
        w, o, b, up, dn, ch = A[arm]; p1 = b - w >= 0.30 * (b - o)
        print(f'arm {arm} ({name}), 17 references: W choice {w}, CHM13 {b}, oracle {o}; recovered {(b - w) / (b - o) if b != o else 0:.2f} of the gap; families better {up} / worse {dn} than CHM13; families not on CHM13 {sum(v != "CHM13" for v in ch.values())}; P1 {"HOLDS" if p1 else "FAILS"}')
        w, o, b, up, dn, ch = B[arm]; p2 = b - w >= 0.30 * (b - o); p3 = w <= best
        print(f'arm {arm}, 16 haplotypes: W choice {w}, random {b:.1f}, oracle {o}, best single {best}; recovered {(b - w) / (b - o):.2f}; P2 {"HOLDS" if p2 else "FAILS"}; P3 {"HOLDS" if p3 else "FAILS"}; arm {"HELPS" if p1 or (p2 and p3) else "DOES NOT HELP"}')
    ch = A['D'][5]
    for f in sorted(F, key=lambda f: F[f]['CHM13'][1] - F[f][ch[f]][1])[:5] + sorted(F, key=lambda f: F[f][ch[f]][1] - F[f]['CHM13'][1])[:5]:
        print(f'  {f}: reads {F[f]["CHM13"][0]}, wrong on CHM13 {F[f]["CHM13"][1]}, arm D picks {ch[f]} wrong {F[f][ch[f]][1]}, oracle {min(F[f][r][1] for r in order)}')

if __name__ == '__main__':
    main()

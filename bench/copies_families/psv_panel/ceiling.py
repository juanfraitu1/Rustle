#!/usr/bin/env python3
"""row 2444 step 14 (goal 4 step 1): ceiling.py CEILING.tsv...  |  --selftest
Every near-tied read by tier x truth status; decidable = what any method could place; primary right = already placed; gap = rest."""
import collections, csv, sys
T = ['identical', '>=0.999', '0.995-0.999', '0.99-0.995', '<0.99', 'no family alignment', 'no rival in band']
S = ['tie', 'decidable', 'no near-perfect hit', 'outside', 'competitor unlocatable', 'not run by the truth']


def count(rows):
    C = collections.defaultdict(collections.Counter)
    for r in rows:
        for k in (r['tier'], 'ALL'):
            for g in ('pooled', r['sample']):
                c = C[g, k]; c['n'] += 1; c[r['status']] += 1
                if r['status'] == 'decidable': c['primary right'] += r['primary_right'] == '1'
    return C


def show(C):
    print('group\ttier\tnear-tied reads\t' + '\t'.join(S) + '\tprimary right\tgap (decidable, primary wrong)')
    for g, k in sorted(C, key=lambda x: (x[0] != 'pooled', x[0], (T + ['ALL']).index(x[1]))):
        c = C[g, k]; n = c['n']
        f = lambda x: f'{x} ({x / n:.1%})'
        print(f'{g}\t{k}\t{n}\t' + '\t'.join(f(c[s]) for s in S) + f"\t{f(c['primary right'])}\t{f(c['decidable'] - c['primary right'])}")


def selftest():
    rows = [{'sample': 'a', 'tier': '>=0.999', 'status': 'tie', 'primary_right': 'NA'},
            {'sample': 'a', 'tier': '>=0.999', 'status': 'decidable', 'primary_right': '0'},
            {'sample': 'b', 'tier': '<0.99', 'status': 'decidable', 'primary_right': '1'}]
    C = count(rows)
    assert C['pooled', 'ALL']['n'] == 3 and C['pooled', 'ALL']['decidable'] == 2 and C['pooled', 'ALL']['primary right'] == 1
    assert C['a', '>=0.999']['tie'] == 1 and C['b', 'ALL']['n'] == 1
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    rows = [r for f in sys.argv[1:] for r in csv.DictReader(open(f), delimiter='\t')]
    show(count(rows))

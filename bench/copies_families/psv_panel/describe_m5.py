#!/usr/bin/env python3
"""row 2444 step 11 (goal 3 step 3): describe_m5.py TAG...  |  --selftest
M5's wrong v right real picks per tier: deciding positions, how many are heterozygous sites of the sample's own calls, how many are
clustered (another deciding position within 5 read bases: an alignment shift). Inputs: panel/all_TAG.tsv (real.py) and
all_TAG/assign_ms.tsv (near_tie_psv.py with HET_VCF)."""
import collections, csv, statistics, sys

TIERS = ['identical', '>=0.999', '0.995-0.999', '0.99-0.995']


def summarise(rows):
    """rows: (tier, right 0/1, positions, het, clustered) -> {(tier, right): Counter}"""
    X = collections.defaultdict(lambda: collections.Counter())
    P = collections.defaultdict(list)
    for t, ok, n, h, c in rows:
        k = (t, ok); x = X[k]; x['reads'] += 1; x['any het'] += h > 0; x['any clustered'] += c > 0; x['all het'] += n > 0 and h == n
        P[k].append(n)
    return X, P


def main(*tags):
    rows = []
    for t in tags:
        A = {r['read']: r for r in csv.DictReader(open(f'all_{t}/assign_ms.tsv'), delimiter='\t')}
        for r in csv.DictReader(open(f'panel/all_{t}.tsv'), delimiter='\t'):
            if r['tier'] not in TIERS or r['M5'] in ('NA', ''): continue
            a = A[r['read']]
            rows.append((r['tier'], int(r['M5']), int(a['positions']), int(a['lik_het_positions']), int(a['lik_clustered_positions'])))
    X, P = summarise(rows)
    print('tier\tM5 pick\treads\tmedian deciding positions\t>= 1 het site\tall het\t>= 1 clustered')
    for t in TIERS:
        for ok in (0, 1):
            x = X[t, ok]
            if not x['reads']: continue
            n = x['reads']
            print(f"{t}\t{'right' if ok else 'WRONG'}\t{n}\t{statistics.median(P[t, ok])}\t{x['any het'] / n:.2f}\t{x['all het'] / n:.2f}\t{x['any clustered'] / n:.2f}")


def selftest():
    X, P = summarise([('>=0.999', 0, 2, 2, 0), ('>=0.999', 0, 3, 0, 2), ('>=0.999', 1, 1, 0, 0)])
    w = X['>=0.999', 0]
    assert (w['reads'], w['any het'], w['all het'], w['any clustered']) == (2, 1, 1, 1) and P['>=0.999', 0] == [2, 3]
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: main(*sys.argv[1:])

#!/usr/bin/env python3
"""row 2444 step 13: fixbreak.py COLUMN PER_READ...  among decided reads: primary wrong -> method fixes / also wrong / abstains;
primary right -> method breaks; plus the method's accuracy and B3 per tier (pooled and per individual with >= 50 decided)."""
import collections, csv, sys
T = ['identical', '>=0.999', '0.995-0.999', '0.99-0.995', '<0.99', 'no family alignment']


def count(rows, col):
    C = collections.defaultdict(collections.Counter)
    for s, r in rows:
        for k in (r['tier'], f"{r['tier']} [{s}]"):
            c = C[k]; c['decided'] += 1; p, m = r['M1'], r[col]
            if m in ('0', '1'): c['assigned'] += 1; c['right'] += m == '1'
            if p == '0': c['pw'] += 1; c['fix'] += m == '1'; c['also'] += m == '0'; c['abst'] += m not in ('0', '1')
            else: c['break'] += m == '0'
            if m in ('0', '1'): c['m wrong'] += m == '0'; c['p wrong'] += p == '0'
    return C


def selftest():
    rows = [('a', {'tier': '>=0.999', 'M1': '0', 'X': '1'}), ('a', {'tier': '>=0.999', 'M1': '1', 'X': '0'}), ('a', {'tier': '>=0.999', 'M1': '0', 'X': 'NA'})]
    c = count(rows, 'X')['>=0.999']
    assert (c['pw'], c['fix'], c['break'], c['abst'], c['m wrong'], c['p wrong']) == (2, 1, 1, 1, 1, 1)
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    col = sys.argv[1]; rows = []
    for f in sys.argv[2:]:
        for r in csv.DictReader(open(f), delimiter='\t'):
            if r['tier'] in T: rows.append((r['sample'], r))
    C = count(rows, col)
    print(f'{col}\ttier\tdecided\tprimary wrong\tfixes\talso wrong\tabstains\tbreaks right\tnet\tassigned\taccuracy\tB3 (method v primary errors, same reads)')
    for k in sorted(C, key=lambda k: (T.index(k.split(' [')[0]), k)):
        c = C[k]
        if '[' in k and c['decided'] < 50: continue
        acc = f"{c['right'] / c['assigned']:.3f}" if c['assigned'] else '-'
        print(f"{col}\t{k}\t{c['decided']}\t{c['pw']}\t{c['fix']}\t{c['also']}\t{c['abst']}\t{c['break']}\t{c['fix'] - c['break']:+d}\t{c['assigned']}\t{acc}\t{c['m wrong']} v {c['p wrong']} {'HOLDS' if c['m wrong'] <= c['p wrong'] else 'FAILS'}")

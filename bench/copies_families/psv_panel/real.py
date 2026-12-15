#!/usr/bin/env python3
"""row 2444 step 7 (goal step 3): real.py TAG ASSIGN_MS.tsv REALIGN.tsv [PER_READ_OUT.tsv]  |  real.py pool PER_READ.tsv...  |  --selftest
TAG kb / hg: row 2429 runs + row 2440 reads; any other TAG (e.g. PPY_fib): apes/TAG run + realape_TAG reads (goal 2 step 9).
Real near-tied reads the truth decides (row 2440 sel.bam + truth), by step 0's tier: M1, M5, M6, M8, M8-set, M9 with Wilson
intervals. Rules in PREREG.md step 7."""
import collections, csv, math, os, sys


def wilson(k, n, z=1.96):
    if not n: return (float('nan'),) * 2
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def cell(k, n):
    if not n: return '-'
    lo, hi = wilson(k, n); return f'{k}/{n} {k / n:.3f} [{lo:.2f}-{hi:.2f}]'


def main(t, assign, realign, per_read=None):
    import pysam
    sys.path.insert(0, '/home/hpc/v138da/v138da13/Rustle/bench/copies_families')
    from near_tie_psv import loci_with_records
    W = '/anvme/workspace/v138da13-rustle'; A = f'{W}/r2429_family_sites/{t}/g.'; E = f'{W}/r2440_near_tie_psv/{t}'
    if t not in ('kb', 'hg'): A = f'{W}/r2444_similar_copy_psvs/apes/{t}/g.'; E = f'{W}/r2444_similar_copy_psvs/realape_{t}'
    E = os.environ.get('REAL_E', E)              # step 11: the all-near-tied selection (all_TAG)
    rows = []
    BIN = 100_000
    mem = collections.defaultdict(list); span = {}
    for r in csv.DictReader(open(A + 'fam.copies.tsv'), delimiter='\t'):
        c, s, e = r['chrom'], int(r['locus_start']), int(r['locus_end'])
        for b in range(s // BIN, (e - 1) // BIN + 1): mem[c, b].append((s, e, r['gene_id'], r['family_id']))
        span.setdefault(r['gene_id'], set()).update({f'{c}:{s + 1}-{e}', f'{c}:{s}-{e}'})
    ident = {}
    for l in open(A + 'fam.loci.gated.paf'):
        p = l.split('\t'); al = int(p[10])
        if al: k = frozenset((p[0], p[5])); ident[k] = max(ident.get(k, 0), int(p[9]) / al)
    def tier(i):
        if i is None: return TIERS[5]
        return TIERS[0] if i >= 1 else TIERS[1] if i >= .999 else TIERS[2] if i >= .995 else TIERS[3] if i >= .99 else TIERS[4]
    def member(L):
        best, ov = None, 0
        for s, e, g, f in mem.get((L['chrom'], L['s'] // BIN), ()):
            o = min(e, L['e']) - max(s, L['s'])
            if o > ov: best, ov = (g, f), o
        return best
    def pair_identity(a, b):
        if not a or not b or a[1] != b[1] or a[0] == b[0]: return None
        v = [ident[k] for x in span.get(a[0], ()) for y in span.get(b[0], ()) for k in [frozenset((x, y))] if k in ident]
        return max(v) if v else None
    T = {r['read']: r for r in csv.DictReader(open(E + '/truth/reads.tsv'), delimiter='\t')}
    G = {r['read']: r for r in csv.DictReader(open(assign), delimiter='\t')}
    for r in csv.DictReader(open(realign), delimiter='\t'): G.setdefault(r['read'], {}).update(r)
    recs = collections.defaultdict(list)
    for r in pysam.AlignmentFile(E + '/sel.bam', check_sq=False):
        if not r.is_unmapped and not r.is_supplementary: recs[r.query_name].append(r)
    X = collections.defaultdict(collections.Counter)
    ceil = open(os.environ['REAL_CEIL'], 'w') if os.environ.get('REAL_CEIL') else None   # goal 4 step 1: every near-tied read
    if ceil: ceil.write('sample\tread\ttier\tstatus\tprimary_right\n')
    for q, rs in recs.items():
        tq = T.get(q)
        if not ceil and (not tq or tq['status'] != 'decidable'): continue
        L = loci_with_records(rs); top = max(x['ms'] for x in L); cand = [i for i, x in enumerate(L) if x['ms'] >= top - 10]
        pi = next((i for i, x in enumerate(L) if x['primary']), None)
        if pi is None or len(cand) < 2:
            if ceil: ceil.write(f"{t}\t{q}\tno rival in band\t{tq['status'] if tq else 'not run by the truth'}\tNA\n")
            continue
        ri = max((i for i in cand if i != pi), key=lambda i: L[i]['ms'])
        tr = tier(pair_identity(member(L[pi]), member(L[ri])))
        if ceil:
            st = tq['status'] if tq else 'not run by the truth'
            ok = int(pi in set(map(int, tq['origin_loci'].split(',')))) if st == 'decidable' else 'NA'
            ceil.write(f'{t}\t{q}\t{tr}\t{st}\t{ok}\n')
        if not tq or tq['status'] != 'decidable': continue
        org = set(map(int, tq['origin_loci'].split(',')))
        c = X[tr]; c['decided'] += 1; c['M1 n'] += 1; c['M1 k'] += pi in org
        row = {'read': q, 'tier': tr, 'M1': int(pi in org)}
        g = G.get(q, {})
        for m, col in (('M5', 'lik_pick'), ('M5h', 'lik_pick_h'), ('M8', 'rb_pick'), ('M9', 'rf_pick')):
            v = g.get(col, 'NA')
            if v not in ('NA', 'None', ''):
                c[m + ' n'] += 1; c[m + ' k'] += int(v) in org; row[m] = int(int(v) in org)
                if m in ('M5', 'M5h', 'M8'): c['B3 ' + m] += int(v) not in org; c['B3 M1 ' + m] += pi not in org
        for m, col in (('M6', 'lik_set'), ('M8-set', 'rb_set')):
            v = g.get(col, '')
            if v:
                S = set(map(int, v.split(',')))
                if len(S) < len(cand): c[m + ' n'] += 1; c[m + ' k'] += bool(S & org); row[m] = int(bool(S & org))
        rows.append(row)
    if per_read:
        with open(per_read, 'w') as w:
            w.write('sample\tread\ttier\t' + '\t'.join(METHODS) + '\n')
            w.writelines(f"{t}\t{r['read']}\t{r['tier']}\t" + '\t'.join(str(r.get(m, 'NA')) for m in METHODS) + '\n' for r in rows)
    report(t, X)


METHODS = ['M1', 'M5', 'M6', 'M8', 'M8-set', 'M9', 'M5h']
TIERS = ['identical', '>=0.999', '0.995-0.999', '0.99-0.995', '<0.99', 'no family alignment']


def report(t, X):
    M = METHODS
    print(f'== {t}: real near-tied reads the truth decides, by tier; cells = right/assigned accuracy [Wilson 95 %], reach = assigned / decided')
    print('tier\tdecided\t' + '\t'.join(M))
    for tr in TIERS:
        c = X[tr]
        if c['decided']: print(f"{tr}\t{c['decided']}\t" + '\t'.join(cell(c[m + ' k'], c[m + ' n']) for m in M))
    for tr in TIERS[:4]:
        c = X[tr]
        if c['decided'] < 50: print(f'{tr}: {c["decided"]} decided < 50, no bar'); continue
        for m in ('M5', 'M5h', 'M8'):
            if not c[m + ' n'] and m == 'M5h': continue
            a = c[m + ' n']; acc = c[m + ' k'] / a if a else 0
            print(f"B1 real {tr} {m} accuracy {acc:.3f} (>= 0.95): {'HOLDS' if a and acc >= .95 else 'FAILS' if a else 'NONE ASSIGNED'}")
            print(f"B3 real {tr} {m} wrong {c['B3 ' + m]} v primary wrong {c['B3 M1 ' + m]} on the same reads: {'HOLDS' if c['B3 ' + m] <= c['B3 M1 ' + m] else 'FAILS'}")


def pool(*paths):
    """per-read files of several samples -> the same report, pooled (a read's M1 is always set; other methods when they assigned)"""
    X = collections.defaultdict(collections.Counter)
    for p in paths:
        for r in csv.DictReader(open(p), delimiter='\t'):
            c = X[r['tier']]; c['decided'] += 1
            for m in METHODS:
                if r.get(m) not in (None, 'NA'): c[m + ' n'] += 1; c[m + ' k'] += int(r[m])
            for m in ('M5', 'M5h', 'M8'):
                if r.get(m) not in (None, 'NA'): c['B3 ' + m] += 1 - int(r[m]); c['B3 M1 ' + m] += 1 - int(r['M1'])
    report('pooled ' + ','.join(sorted({l.split('\t')[0] for p in paths for l in list(open(p))[1:2]})), X)


def selftest():
    lo, hi = wilson(19, 20); assert 0.75 < lo < 0.77 and 0.99 < hi <= 1.0, (lo, hi)
    assert cell(0, 0) == '-' and cell(1, 2).startswith('1/2 0.500')
    import tempfile
    d = tempfile.mkdtemp(); h = 'sample\tread\ttier\t' + '\t'.join(METHODS) + '\n'
    open(f'{d}/a.tsv', 'w').write(h + 'x\tr1\t>=0.999\t1\t1\t1\tNA\tNA\tNA\n')
    open(f'{d}/b.tsv', 'w').write(h + 'y\tr2\t>=0.999\t0\t1\tNA\t0\tNA\tNA\n')
    import io, contextlib
    out = io.StringIO()
    with contextlib.redirect_stdout(out): pool(f'{d}/a.tsv', f'{d}/b.tsv')
    line = next(l for l in out.getvalue().splitlines() if l.startswith('>=0.999'))
    assert line.split('\t')[1] == '2' and line.split('\t')[2].startswith('1/2') and line.split('\t')[3].startswith('2/2'), line
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif sys.argv[1] == 'pool': pool(*sys.argv[2:])
    else: main(*sys.argv[1:5])

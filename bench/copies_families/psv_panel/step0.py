#!/usr/bin/env python3
"""row 2444 step 0: step0.py TAG -- tiers of copy-pair identity for row 2440's reads; rules in PREREG.md"""
import collections, csv, re, statistics, sys
import pysam
sys.path.insert(0, '/home/hpc/v138da/v138da13/Rustle/bench/copies_families')
from near_tie_psv import loci_with_records, read_map, distinguishing

t = sys.argv[1]; W = '/anvme/workspace/v138da13-rustle'; A = f'{W}/r2429_family_sites/{t}/g.'; E = f'{W}/r2440_near_tie_psv/{t}'
BIN = 100_000
# members and their locus spans; PAF span names are chrom:start1-end
mem = collections.defaultdict(list); span = {}
for r in csv.DictReader(open(A + 'fam.copies.tsv'), delimiter='\t'):
    c, s, e = r['chrom'], int(r['locus_start']), int(r['locus_end'])
    for b in range(s // BIN, (e - 1) // BIN + 1): mem[c, b].append((s, e, r['gene_id'], r['family_id']))
    span.setdefault(r['gene_id'], set()).update({f'{c}:{s + 1}-{e}', f'{c}:{s}-{e}'})
ident, pair_kb = {}, collections.defaultdict(list)
for l in open(A + 'fam.loci.gated.paf'):
    p = l.split('\t'); al = int(p[10])
    if al < 1: continue
    k = frozenset((p[0], p[5])); i = int(p[9]) / al
    if i > ident.get(k, (-1, 0))[0]: ident[k] = (i, al)
TIERS = ['identical', '>=0.999', '0.995-0.999', '0.99-0.995', '<0.99', 'no family alignment']
def tier(i):
    if i is None: return TIERS[5]
    return TIERS[0] if i >= 1 else TIERS[1] if i >= .999 else TIERS[2] if i >= .995 else TIERS[3] if i >= .99 else TIERS[4]
for k, (i, al) in ident.items(): pair_kb[tier(i)].append((1 - i) * 1000)
matched = 0
def member(L):
    best, ov = None, 0
    for s, e, g, f in mem.get((L['chrom'], L['s'] // BIN), ()):
        o = min(e, L['e']) - max(s, L['s'])
        if o > ov: best, ov = (g, f), o
    return best
def pair_identity(a, b):
    if not a or not b or a[1] != b[1] or a[0] == b[0]: return None
    v = [ident[k] for x in span.get(a[0], ()) for y in span.get(b[0], ()) for k in [frozenset((x, y))] if k in ident]
    return max(v)[0] if v else None
cls = dict(l.rstrip('\n').split('\t') for l in open(E + '/class.tsv'))
T = {r['read']: r for r in csv.DictReader(open(E + '/truth/reads.tsv'), delimiter='\t')}
ASG = {r['read']: r for r in csv.DictReader(open(E + '/assign.tsv'), delimiter='\t')}
recs = collections.defaultdict(list)
for r in pysam.AlignmentFile(E + '/sel.bam', check_sq=False):
    if not r.is_unmapped and not r.is_supplementary: recs[r.query_name].append(r)
X = collections.defaultdict(collections.Counter)
for q, rs in recs.items():
    L = loci_with_records(rs)
    for x in L: x['ms'] = max(r.get_tag('ms') for r in rs if r.reference_name == x['chrom'] and ('-' if r.is_reverse else '+') == x['strand'] and r.reference_start < x['e'] and x['s'] < r.reference_end)
    top = max(x['ms'] for x in L)
    cand = [i for i, x in enumerate(L) if x['ms'] >= top - 10]
    pi = next((i for i, x in enumerate(L) if x['primary']), None)
    if pi is None or len(cand) < 2: continue
    ri = max((i for i in cand if i != pi), key=lambda i: L[i]['ms'])
    a, b = member(L[pi]), member(L[ri]); i = pair_identity(a, b); tr = tier(i); matched += i is not None
    pr = next(r for r in rs if not r.is_secondary)
    n = len(distinguishing([read_map(L[k]['rec'].cigartuples, L[k]['rec'].reference_start, L[k]['rec'].is_reverse, pr.infer_read_length()) for k in (pi, ri)]))
    c = X[cls.get(q, '?'), tr]; c['reads'] += 1; c['psv>=1'] += n >= 1; c['psv>=2'] += n >= 2
    tq = T.get(q)
    if tq and tq['status'] == 'decidable':
        org = set(map(int, tq['origin_loci'].split(','))); c['decidable'] += 1; c['primary right'] += pi in org
        c['decidable psv>=2'] += n >= 2
        g = ASG.get(q)
        for arm, col in (('ref', 'ref_pick'), ('pileup', 'pileup_pick')):
            if g and g[col] not in ('NA', 'None'):
                c[arm + ' assigned'] += 1; c[arm + ' right'] += int(g[col]) in org
print(f'== {t}: PAF pairs by tier (pairs, median PSVs per kb): ' + '; '.join(f'{k} {len(pair_kb[k])}, {statistics.median(pair_kb[k]):.2f}' for k in TIERS[:5] if pair_kb[k]))
print(f'reads with a rival in the ms band: {sum(c["reads"] for c in X.values())}; with a family pair identity: {matched}')
f = lambda a, b: f'{a / b:.3f}' if b else '-'
print('class\ttier\treads\tpsv>=1\tpsv>=2\tdecidable\tdec psv>=2\tprimary acc\tref reach/acc\tpileup reach/acc')
for k in ('near', 'exact'):
    for tr in TIERS:
        c = X[k, tr]
        if not c['reads']: continue
        d = c['decidable']
        print(f"{k}\t{tr}\t{c['reads']}\t{f(c['psv>=1'], c['reads'])}\t{f(c['psv>=2'], c['reads'])}\t{d}\t{c['decidable psv>=2']}\t{f(c['primary right'], d)}"
              f"\t{c['ref assigned']}/{f(c['ref right'], c['ref assigned'])}\t{c['pileup assigned']}/{f(c['pileup right'], c['pileup assigned'])}")

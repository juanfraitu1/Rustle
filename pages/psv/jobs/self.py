#!/usr/bin/env python3
"""self.py reads HAP OUT.fa | score HAP IN.bam OUT.tsv PART PARTS | table : set H's molecules (same reads as the sweep) on the haplotype they were drawn from.
Right = the gene's own exons on that haplotype, same rule as sweep.judge."""
import sys, os, json, pickle, collections, pysam
from sweep import F, draw, REPS, judge, blocks, compact
RATES = {'0': 0, '0.01': .01, '0.05': .05}
def tpl(): return pickle.load(open(os.environ['PSV_RUN'] + '/tpl.pkl', 'rb'))
def truth(h):
    main = {c['gene_id']: c['main'] for f in json.load(open(F + '/fam.json'))['sets']['truth'] for c in f['copies']}; d = {}
    for l in list(open(F + '/counterparts.tsv'))[1:]:
        g, hh, c, st, iso = l.rstrip('\n').split('\t'); iso = json.loads(iso)
        if hh == h and main[g] in iso: d[g] = (c, sorted(map(tuple, iso[main[g]])))
    return d
a = sys.argv[1:]
if a[0] == 'reads':
    with open(a[2], 'w') as w:
        for i, t in enumerate(tpl()):
            if t[0] == 'H' and t[3] == a[1]:
                for k in range(REPS['H']):
                    for n, r in RATES.items(): w.write(f'>{i}.{k}|{n}\n{draw(t[6], r, (2600, i, k))}\n')
elif a[0] == 'score':
    T, X, part, parts = tpl(), truth(a[1]), int(a[4]), int(a[5]); cur, recs = None, []; w = open(a[3], 'w')
    def flush():
        if cur is None: return
        c, ex = X[T[int(cur.split('.')[0])][1]]; j = judge(recs, c, ex); w.write('\t'.join(map(str, [cur] + (j or ['unmapped'] + [0] * 7))) + '\n')
    for r in pysam.AlignmentFile(a[2], check_sq=False):
        if r.is_supplementary or int(r.query_name.split('.')[0]) % parts != part: continue
        if r.query_name != cur: flush(); cur, recs = r.query_name, []
        if not r.is_unmapped: recs.append((not r.is_secondary, r.get_tag(os.environ.get('PSV_TAG', 'ms')), r.reference_name, blocks(r), compact(r.cigartuples, r.reference_start, r.is_reverse, r.infer_read_length()) + (r.is_reverse,)))
    flush(); w.close()
else:
    S = {f[0]: (f[1], f[2], f[4]) for f in (l.split('\t') for l in open('self.tsv'))}
    for n in RATES:
        C = {f[0]: (f[2], f[3], f[5]) for f in (l.split('\t') for l in open(f'../full/splice_hq.{n}.tsv')) if f[1] == 'H'}
        for lab, get in (('CHM13', lambda q: C[q]), ('HG002', lambda q: S[q + '|' + n])):
            V = [get(q) for q in C]; nt = [v for v in V if v[0] not in ('0', 'unmapped')]; ti = [v for v in V if v[0] == '0']; sm = [v for v in nt if v[0] != 'NA' and 1 <= int(v[0]) <= 10]
            pr = lambda x, i: f'{sum(v[i] == "1" for v in x)}/{len(x)}={sum(v[i] == "1" for v in x) / len(x):.4f}'
            print(n, lab, 'reads', len(V), '| not tied', pr(nt, 1), '| gap 1-10', pr(sm, 1), '| tied', len(ti), 'right copy among tied', pr(ti, 2))
        bad = [q for q in C if C[q][0] not in ('0', 'unmapped') and C[q][1] == '0']; k = collections.Counter('tied' if S[q + '|' + n][0] == '0' else 'right' if S[q + '|' + n][1] == '1' else 'wrong' for q in bad)
        print('   wrong and not tied on CHM13:', len(bad), '-> on HG002', dict(k))

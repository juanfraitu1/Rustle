#!/usr/bin/env python3
"""tables.py PHASE_DIR MISSED.tsv TABLES : recall.json and the tier of one_copy.json from the judged runs of 2_phase.sbatch (PHASE_DIR/{dev,hg,kb,pab,ppa,ppy}/{base,sens,cap,both}) and
3_tools.sbatch (dev/judge20). MISSED.tsv from 4_missed.sbatch: a real site without a call is sorted by the reads of its rarer base. Every other field stays as it is in TABLES."""
import collections, csv, json, re, sys
W, MISSED, T = sys.argv[1:]; P = ('PASS', 'PASS other block'); MIN = 5; SHARE = .2   # hap-phase report --min-alt, --share-lo
NM = dict(dev='HG03050 (this page’s sample)', hg='HG002', kb='gorilla', pab='Sumatran orangutan', ppa='bonobo', ppy='Bornean orangutan'); LONG = dict(NM, kb='gorilla KB3781')
def load(p):
    call, f, t = {}, collections.Counter(), 0
    for l in open(p):
        x = l.rstrip('\n').split('\t')
        if x[0] == 'truth': t += 1; f[x[5]] += 1
        elif not x[7].startswith('not_judged'): call[x[1], x[2]] = (x[5], x[7] == 'heterozygous')
    q = [v[1] for v in call.values() if v[0] in P]; return call, sum(f[k] for k in P) / t, sum(q) / len(q), f, t
R = json.load(open(T + '/recall.json')); R.update(rows=[], cap=[], both=[]); base = {s: load(f'{W}/{s}/base/dump.tsv') for s in NM}
for s, n in NM.items():
    b = base[s]
    for k, a in (('rows', 'sens'), ('cap', 'cap'), ('both', 'both')):
        m = load(f'{W}/{s}/{a}/dump.tsv'); add = [v[1] for q, v in m[0].items() if v[0] in P and b[0].get(q, ('',))[0] not in P]
        R[k].append([n, *(round(x, 4) for x in (b[1], m[1], b[2], m[2])), float(len(add)), round(sum(add) / len(add), 3)])
c = collections.Counter()
for r in csv.DictReader(open(MISSED), delimiter='\t'):
    if r['status'] == 'missed': m = min(int(r['alt_reads']), int(r['ref_reads'])); c[1 if m == 0 else 0 if m < MIN else 2 if m < SHARE * int(r['depth']) else 3] += 1
R['missed'] = [[n, round(c[i] / sum(c.values()), 2)] for i, (n, _) in enumerate(R['missed'])]; json.dump(R, open(T + '/recall.json', 'w'), indent=1)
O = json.load(open(T + '/one_copy.json')); d, _, _, f, t = load(W + '/dev/judge20/R.dump.tsv')
two = lambda d, k: [sum(v[1] for v in d.values() if v[0] in k), sum(v[0] in k for v in d.values())]
O['tier'] = {'pass': two(d, P), 'lone': two(d, ('lone',)), 'truth': t, 'found_pass': sum(f[k] for k in P), 'found_lone': f['lone'], 'held': {LONG[s]: dict(lone=two(base[s][0], ('lone',)), **{'pass': two(base[s][0], P)}) for s in NM if s != 'dev'}}
json.dump(O, open(T + '/one_copy.json', 'w'), indent=1); print('missed', R['missed'], sum(c.values()), 'of', base['dev'][4])

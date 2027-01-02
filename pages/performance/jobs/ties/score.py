#!/usr/bin/env python3
"""score.py SET OUT.json: correct spliced transcripts (intron chains) of four assemblies of one library, with and without the rules, with and without
exact ties; simulated libraries also by the share of a transcript's own reads that are exactly tied. `score.py --selftest`"""
import collections, gzip, json, os, re, sys
N = os.environ.get('TIES_RUN') or os.path.dirname(os.path.abspath(__file__))
TID = re.compile(r'transcript_id "([^"]+)"')
def chains(p, keep='-'):
    D = collections.defaultdict(list)
    with (gzip.open if p.endswith('.gz') else open)(p, 'rt') as h:
        for l in h:
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon' and (keep == '-' or f[0].startswith(keep)): D[TID.search(f[8])[1], f[0], f[6]].append((int(f[3]), int(f[4])))
    return {k: (k[1], k[2]) + tuple((a[1], b[0]) for a, b in zip(e, e[1:]) if b[0] > a[1] + 1) for k, e in ((k, sorted(e)) for k, e in D.items()) if len(e) > 1}
def bin_of(tied, n): s = tied / n; return 0 if not tied else 1 if s < .5 else 2 if s < 1 else 3
if sys.argv[1:] == ['--selftest']: assert [bin_of(*x) for x in ((0, 4), (1, 4), (2, 4), (4, 4))] == [0, 1, 2, 3]; print('ok'); sys.exit()
n, out = sys.argv[1:]; _, kind, bam, _, truth, keep, pri, own = next(l.rstrip('\n').split('|') for l in open(f'{N}/sets.txt') if l.startswith(n + '|'))
P = {'raw': f'{N}/run/{n}/L0/x.gtf', 'raw_ties': f'{N}/run/{n}/L0own/x.gtf', 'rules': pri, 'rules_ties': own}
if not os.path.exists(f'{N}/run/{n}/L0.ok'): P['raw'] = pri.replace('/base/x.final.gtf', '/L0/x.gtf') if '/base/' in pri else f'{N}/../pages_runs/rules_run/rules/{n}/L0/x.gtf'   # the same arm of the rules tab, where it exists
P = {a: p for a, p in P.items() if os.path.exists(p) and (a != 'raw_ties' or os.path.exists(f'{N}/run/{n}/L0own.ok'))}   # a run that is not done is left out
Tr = chains(truth, keep); ref = {c for c in Tr.values() if len(c) > 2}
S = {a: {c for c in chains(p, keep).values() if len(c) > 2} for a, p in P.items()}
R = {'set': n, 'kind': kind, 'truth': len(ref), 'arms': {a: [len(s), len(s & ref)] for a, s in S.items()}}
for a, b in (('raw', 'raw_ties'), ('rules', 'rules_ties'), ('raw', 'rules')):
    if a not in S or b not in S: continue
    x, y = S[a], S[b]; R[f'{a}>{b}'] = {'correct_new': len((y - x) & ref), 'correct_lost': len((x - y) & ref), 'wrong_new': len(y - x - ref), 'wrong_gone': len(x - y - ref)}
t = open(f'{N}/run/{n}/reads.txt').read().split() if os.path.exists(f'{N}/run/{n}/reads.txt') else []
if len(t) == 4: R['reads'] = dict(zip(('all', 'tied', 'tied_spliced'), map(int, t[1:])))
if kind == 'sim':
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.dirname(truth) + '/truth.tsv')][1:]; C = {}
    for k, c in Tr.items(): C[k[0]] = c
    tot, td = collections.Counter(), collections.Counter()
    for l in open(bam + '.as_table.tsv'):
        if l[0] != 't': continue
        f = l.split('\t'); i = int(f[0][1:].split('.')[0]); tot[i] += 1; td[i] += int(f[3]) > 1 and f[6] == f[7]
    B = [dict.fromkeys(('all', *P), 0) for _ in range(4)]; miss = 0   # transcripts, then found per arm
    seen = set()
    for i, r in enumerate(rows):
        c = C.get(r[0])
        if c is None: miss += r[2] != 'mono'; continue
        if tot[i] < 2 or c in seen or len(c) < 3: continue
        seen.add(c); b = B[bin_of(td[i], tot[i])]; b['all'] += 1
        for a in P: b[a] += c in S[a]
    R['by_tie'] = B; R['no_chain'] = miss
json.dump(R, open(out, 'w')); print(json.dumps(R))

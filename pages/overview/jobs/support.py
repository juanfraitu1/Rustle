#!/usr/bin/env python3
"""support.py SET OUT.json: isoforms reported at two or more copies (groups of overview/jobs/tied.py): are there enough DIFFERENT reads for every reported copy to have two of its own?
reads of a group = tied reads with the chain at any copy + reads that only one copy has (GTF `reads` minus tied ones there, never below 0), so the count errs towards enough.
`support.py --table OUTDIR` sums OUTDIR/SET.json of all libraries -> ../tables/support.json"""
import collections, json, os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from tied import introns, chains, groups, BEST_CMD, MS
if sys.argv[1:2] == ['--table']:
    import glob; L = [json.load(open(p)) for p in sorted(glob.glob(f'{sys.argv[2]}/*.json'))]; few = lambda g: g['reads'] < 2 * g['copies']; lost = lambda g: g['pri'] < g['copies']
    kind = lambda d: 'sim' if d['set'].startswith('sim_') else 'other' if d['set'] in ('dme', 'mmu', 'dre') else 'real'; real = [g for d in L if kind(d) == 'real' for g in d['groups']]; sim = [g for d in L if kind(d) == 'sim' for g in d['groups']]
    made = lambda f: [sum(a and t >= 1 for g in sim if few(g) == f for a, t in zip(g['added'], g['true'])), sum(a for g in sim if few(g) == f for a in g['added'])]
    R = dict(isoforms=len(real), lost=sum(map(lost, real)), lost_enough=sum(lost(g) and not few(g) for g in real), lost_few=sum(lost(g) and few(g) for g in real), made_enough=made(False), made_few=made(True))
    json.dump(R, open(f'{H}/../tables/support.json', 'w')); print(R); sys.exit()
N = os.environ['TIES_RUN']; n, out = sys.argv[1:3]
_, kind, bam, fa, truth, keep, pri, own = next(l.rstrip('\n').split('|') for l in open(f'{N}/sets.txt') if l.startswith(n + '|'))
def sup(p):
    D = {}
    for l in open(p):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'transcript': D[re.search('transcript_id "([^"]+)"', f[8])[1]] = int(re.search(' reads "(\d+)"', f[8])[1])
    return D
so = sup(own); CO = {}
for t, k in chains(own, keep).items(): CO[k] = max(CO.get(k, 0), so[t])
CP = set(chains(pri, keep).values())
RC = collections.defaultdict(set)     # annotated intron -> transcripts, to tell whole chains from pieces
ref = chains(truth, '-' if kind == 'real' else keep); full = set(ref.values())
for c, s, x in full: RC[c, s, x[0]] |= {x}; [RC[c, s, i].add(x) for i in x]
def cls(k):
    if k in full: return 'whole'
    c, s, x = k; m = len(x)
    return 'piece' if any(x == y[i:i + m] for y in RC.get((c, s, x[0]), ()) for i in range(len(y) - m + 1)) else 'other'
BEST = {}
for l in subprocess.Popen(BEST_CMD + [bam + '.as_table.tsv'], stdout=subprocess.PIPE, text=True).stdout: q, m = l.split('\t'); BEST[q] = int(m)
nf = f'{out}.names'; open(nf, 'w').write('\n'.join(BEST) + '\n'); at = collections.defaultdict(set)
p = subprocess.Popen(['samtools', 'view', '-@', '12', '-F', '0x804', '-N', nf, bam], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
for l in p.stdout:
    f = l.split('\t', 11); m = MS.search('\t' + f[11])
    if m and int(m[1]) == BEST[f[0]]:
        x = introns(int(f[3]) - 1, f[5])
        if x: at[f[0]].add((f[2], '-' if int(f[1]) & 16 else '+', x))
assert p.wait() == 0; os.remove(nf); rd = collections.defaultdict(set)
for q, v in at.items():
    for k in v: rd[k].add(q)
G = [g for g in groups([sorted(k for k in v if k in CO or k in CP) for v in at.values() if sum(k in CO or k in CP for k in v)]) if len(g) > 1]
org = {}
if n.startswith('sim_'):
    want = {q for g in G for k in g for q in rd[k]}
    for l in open(f'{N}/origin/{n[4:]}/origin.tsv'):
        q, c, s, a, b = l.rstrip('\n').split('\t')
        if q in want: org[q] = (c, s, int(a), int(b))
R = dict(set=n, groups=[])
for g in G:
    o = [k for k in g if k in CO]
    if len(o) < 2: continue
    T = set().union(*(rd[k] for k in g)); nr = len(T) + sum(max(0, CO[k] - len(rd[k])) for k in o)
    r = dict(copies=len(o), pri=sum(k in CP for k in g), reads=nr, cls=[cls(k) for k in o], added=[k not in CP for k in o], at=[[k[0], k[2][0][0], k[2][-1][1]] for k in o])
    if org: r['true'] = [sum(1 for q in T if org[q][0] == k[0] and org[q][1] == k[1] and org[q][2] < k[2][-1][1] and org[q][3] > k[2][0][0]) for k in o]
    R['groups'].append(r)
json.dump(R, open(out, 'w'))

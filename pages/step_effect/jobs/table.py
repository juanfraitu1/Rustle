#!/usr/bin/env python3
"""table.py RUN OUT.json : tables/steps.json, what every step of Rustle changes, from chains.json, ledger/, graph/ and runs/ of RUN (HOWTO.txt) and the pair scores of the Family tab.
Stops unless `all` and the same call stopped before the families wrote the same final.gtf."""
import csv, hashlib, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from chains import chains, R as RUNS
O, OUT = sys.argv[1:]; C = json.load(open(f'{O}/chains.json')); AF = json.load(open(os.path.dirname(os.path.abspath(__file__)) + '/../../family/tables/after.json'))
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
def score(p): L = [l.rstrip('\n').split('\t') for l in open(p) if '\t' in l and l[0] != '#']; r = dict(zip(L[0], L[1])); return [int(r['hit']), int(r['false']), float(r['precision']), float(r['recall'])]
REF = {l.split('\t')[0]: os.path.expandvars(l.split('\t')[4]) for l in open(os.path.dirname(os.path.abspath(__file__)) + '/../../comparison/jobs/samples.tsv') if '\t' in l}; S = {}
for n in ('A119b', 'HG002_kinnex.t2t', 'OR6737', 'GGO_KB3781_fib_mm'):
    a, t = (f'{O}/runs/{n}/{x}/x.final.gtf' for x in ('all', 'to')); h = sha(a); assert h == sha(t), (n, 'the family stages changed final.gtf')
    G = [r for r in csv.DictReader(open(f'{O}/ledger/{n}.tsv'), delimiter='\t') if int(r['exons']) > 1]; g = {k: sum(r[v][0] in 'Fc' for r in G) for k, v in (('primary', 'pri'), ('ties', 'off'), ('familywise', 'dna'), ('members', 'on'))}
    w = {l.split('\t')[0]: float(l.split('\t')[1]) for s in ('assemble', 'families', 'copies', 'flag') for l in [s + '\t' + next(x for x in open(f'{O}/runs/{n}/all/x.{s}.time') if x.startswith('wall_s')).split('\t')[1]]}
    x = chains(f'{O}/runs/{n}/all/x.copies.gtf') - chains(f'{O}/runs/{n}/all/x.gtf') - chains(a); ref = chains(REF[n])   # copies.gtf: transcripts that near-tied reads build at other members, a file of its own
    b = AF[n]; fw = b['after']; assert C[n]['familywise'][0] - C[n]['ties'][0] == b['effect']['added']['spliced'], n
    S[n] = dict(sha=h, transcripts=sum('\ttranscript\t' in l for l in open(a)), chains={k: C[n][k] for k in ('primary', 'ties', 'familywise', 'members')}, ties_change=C[n]['ties_change'],
                copies_gtf=[len(x), len(x & ref)], genes=dict(all=len(G), **g), pairs=dict(compared=score(f'{O}/graph/{n}.comp.score'), mcl=score(f'{O}/graph/{n}.mcl.score'), stage=[b['before'][k] for k in ('hit', 'false', 'precision', 'recall')], familywise=[fw[k] for k in ('hit', 'false', 'precision', 'recall')]), wall=w)
T = {k: [sum(C[n][k][i] for n in C) for i in (0, 1)] for k in ('primary', 'ties', 'members')}; assert len(C) == 12
json.dump(dict(libraries=S, twelve=T, one_read=[30363, 31264]), open(OUT, 'w'), indent=0)
print(json.dumps(T)); [print(n, json.dumps(x)) for n, x in S.items()]

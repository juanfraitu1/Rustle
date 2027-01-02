#!/usr/bin/env python3
"""build.py OUT: OUT/overview.html from template.html, ../tables/overview.json and the tables of the other tabs. Runs after performance.html and lrgasp.html are in OUT: their own numbers are read back from them, so the tabs cannot differ.
Stops when a sentence of the page no longer fits its table."""
import collections, json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]; T = lambda p: json.load(open(f'{H}/../../{p}'))
def const(page, mark): s = open(f'{O}/{page}').read(); i = s.index(mark) + len(mark); return json.JSONDecoder().raw_decode(s[i:])[0]
D = T('overview/tables/overview.json'); P = const('performance.html', 'const D='); F = const('lrgasp.html', 'const FIG=')
# is the primary the true place? (simulated reads), and what ties add (reach.json, ties_loci.json, ties.json)
R, L, S = (T(f'performance/tables/{x}.json') for x in ('reach', 'ties_loci', 'ties')); ss = lambda f, X: [sum(x) for x in zip(*map(f, X))]
near = {k: ss(lambda r: [r['reads'][k][x] for x in ('reads', 'primary_right')], [r for r in R if r.get('reads')]) for k in ('tied', 'near', 'far')}
sl = [r for r in L if r['set'].startswith('sim_')]; real = [r for r in L if r['kind'] == 'real']; sm = lambda k: dict(sum((collections.Counter(r[k]) for r in sl), collections.Counter()))
allx = sum((collections.Counter(b) for r in sl for b in r['expressed'].values()), collections.Counter()); ev = sum((collections.Counter(r['expressed']['every']) for r in sl), collections.Counter())
add = ss(lambda r: [r['expressed']['shown'][1], r['expressed']['false'][1]], [r for r in R if r.get('reads')])
bins = [ss(lambda r: [r['by_tie'][b][j] for j in ('all', 'rules', 'rules_ties')], [r for r in S if r['set'].startswith('sim_')]) for b in range(4)]
assert bins[3][0] == D['sim']['transcripts'] and [sum(v for k, v in D['sim']['sets'] if a in k) for a in ('primary', 'ties')] == bins[3][1:], (bins[3], 'the UpSet plot and the table of the Assembly tab differ')
dp = max(abs(r['arms']['rules_ties'][1] / r['arms']['rules_ties'][0] - r['arms']['rules'][1] / r['arms']['rules'][0]) for r in S); dc = [r['arms']['rules_ties'][1] - r['arms']['rules'][1] for r in S]
X = dict(near=near, found=dict(real=[sum(r['also_primary'] for r in real), sum(r['loci_ties'] for r in real), len(real)], sim=[allx['loci'], allx['primary'], allx['ties']], every=[ev['loci'], ev['primary'], ev['ties']], extra=sm('extra')), added=add, bins=bins, dp=dp, dc=[min(dc), max(dc)], n=len(S))
# the assemblers: every library of the Assembly tab on primary alignments, and the transcripts they share (real libraries together)
pr = [[r[1], r[2], [x[0] for x in r[3]]] for r in P['A'] if r[0] == 'p' and r[1] in (0, 2)]; U = [r for r in P['U'] if r[1] == 1]; up = [sum(r[2]['p']['t'][1][m] for r in U) for m in range(15)]
# LRGASP: every measure of that tab that runs from 0 to 1 and is better when higher; first sample of each figure
LR = []
for f, h in (('spikes', 'Spike-ins, WTC11'), ('support', 'All transcripts, WTC11'), ('sim', 'Simulated human reads'), ('manual', 'Checked by hand'), ('qsim', 'Amounts, simulated human reads'), ('qspike', 'Amounts of spike-ins'), ('rep', 'Replicates')):
    i = next(i for i, r in enumerate(F[f]['rows']) if 'n' in r); rows = [[p['t'], [[x and x['v'] for x in v] for v in p['v'][i:i + 4]]] for p in F[f]['panels'] if p['ax'] == [0, 1] and 'lower' not in p['s']]
    assert [r['n'] for r in F[f]['rows'][i:i + 4]] == ['FLAIR', 'IsoQuant', 'Rustle', 'StringTie']; LR.append([h, rows])
cnt = {l.split('\t')[0]: l.split('\t')[1] for l in open(f'{H}/../../pseudocode/steps/counts.tsv') if '\t' in l}; ev_ = T('usage/tables/events.json')['tools']['rustle']
X.update(pr=pr, tools=up, libs=len(U), lrgasp=LR, out={k: cnt[k] for k in ('final', 'families', 'fam_members', 'hap_genes', 'hap_two')}, usage=[ev_['same_direction'], ev_['evaluable']])
g = T('graph/tables/graph.json'); tr = dict(l.split('\t')[:2] for l in open(f'{H}/../../trees/tables/counts.tsv') if '\t' in l)
X['more'] = dict(sites=g['sites'], core=g['junctions']['classes']['core'], models=int(tr['models_six_apes']))
X['support'] = su = T('overview/tables/support.json'); assert (su['isoforms'], su['lost']) == (sum(x[1] for x in D['libraries']), sum(x[2] for x in D['libraries'])) and su['lost_enough'] + su['lost_few'] == su['lost'], 'support.json and overview.json differ'
assert [sum(r[0] == 'tie' for p in P_ for r in p['reads']) for P_ in D['loci']] == [8, 2], 'the sentences above the two pairs of genes'
X['missing'] = sum(not l.startswith('#') for l in open(f'{H}/../../missing/tables/tests.tsv'))
X['assign'] = sum(not l.startswith('#') for l in open(f'{H}/../../assign_reads/tables/tests.tsv'))
reg = {l.split(' |')[0]: l for l in open(f'{H}/../../../docs/NEGATIVE_RESULTS_REGISTER.md') if l.startswith('| ')}
assert all(w in reg['| ' + r] for r, w in (('2020', '100,697'), ('2020', '112,959'), ('2083', '31 get a cluster'), ('2083', '80 copies removed'), ('2476', '9/126'), ('2476', '9/20'), ('2088', '124,828'), ('2085', '125,509'), ('1974', '78.4% retained'), ('1974', 'per copy 14.7%'), ('2615', '0.712 v 0.819'), ('2613', '0.180 OTHER'))), 'assigning reads, or copies the genome lacks'
s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
# sentences of the template
lost = sum(x[2] for x in D['libraries']); tot = sum(x[1] for x in D['libraries']); assert .5 < lost / tot < .6, 'more than half of the isoforms'; assert near['tied'][1] / near['tied'][0] < .45
assert dp < .006 and .98 < X['found']['real'][0] / X['found']['real'][1] < .995 and .65 < X['found']['extra']['made_there'] / X['found']['extra']['loci'] < .72
open(f'{O}/overview.html', 'w').write(s.replace('/*DATA*/', json.dumps({**D, **X}, separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')))
print('overview', {k: X[k] for k in ('near', 'found', 'added', 'bins', 'dp', 'dc', 'out', 'usage')}, 'isoforms', tot, lost)

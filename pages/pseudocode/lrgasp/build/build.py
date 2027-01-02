#!/usr/bin/env python3
"""build.py OUT.html: lrgasp.html (tab "LRGASP benchmark") from template.html + ../tables.
FLAIR, IsoQuant, Rustle and StringTie only (user, 2026-12-24), without and with the annotation; charts in place of tables, each number shown once (user, 2026-12-30).
No number of a chart is typed here or in the template: ../tables/rustle_only.json holds the typed ones of the last section."""
import json, math, os, sys
D = os.path.dirname(os.path.abspath(__file__)); load = lambda n: json.load(open(f'{D}/../tables/{n}.json'))
C = load('results_c1'); res, man, busco, B, P, SP, RO = C['results'], load('manual504'), load('busco'), load('quant.B'), load('quant.pooled'), load('quant.spikes'), load('rustle_only')
TOOLS = ['FLAIR', 'IsoQuant', 'Rustle', 'StringTie']; SAMP = ['WTC11', 'H1-mix', 'H1-hESC', 'H1-DE']
WW = [['without the annotation', 1], ['with the annotation', 0]]   # marks: text, hollow
F = {}
def m(v, tip='', lo=None, hi=None): return None if v is None else dict(v=round(v, 5), t=tip, **({} if lo is None else dict(lo=round(lo, 5), hi=round(hi, 5))))
def rng(x): return m(sum(x) / len(x), ', '.join(f'{s} {v:.3f}' for s, v in zip(SAMP, x)), min(x), max(x))
def tools(id, blocks, panels):   # blocks: (heading, source); panels: (title, note, axis end, format, f(source, name) -> mark)
    rows = [r for h, _ in blocks for r in [dict(h=h)] * bool(h) + [dict(n=t, c=t.lower()) for t in TOOLS]]
    F[id] = dict(marks=WW, rows=rows, panels=[dict(t=t, s=s, ax=[0, hi], f=f, v=[r for h, src in blocks for r in [None] * bool(h) + [[g(src, n), g(src, n + ', guided')] for n in TOOLS]]) for t, s, hi, f, g in panels])
def plain(id, names, panels, w, marks=(['', 0],)): F[id] = dict(marks=list(marks), w=w, rows=[dict(h=n[2:]) if n.startswith('# ') else dict(n=n, c='rustle') for n in names], panels=[dict(t=t, s=s, ax=ax, f=f, v=v, **k) for t, s, ax, f, v, k in panels])
REAL, SIM = [('WTC11 (human)', res['wtc']), ('Mouse ES', res['es'])], [('Human', res['hsim']), ('Mouse', res['msim'])]
def spike(k, x): return lambda s, n: (lambda q: m(q[x], f"{q['TP']} of {q['truth']} found; {q['models']} reported, {q['FP']} match no spike-in"))(s[n]['spikes'][k])
tools('spikes', REAL, [(f'{a}: {b}', '', 1, 'r2', spike(k, x)) for k, a in (('spliced', '69 spliced'), ('long', '15 long, unspliced')) for x, b in (('sensitivity', 'found'), ('precision', 'precision'))])
def cl(k, tip=None): return lambda s, n: (lambda c: m(c[k], tip(c) if tip else ''))(s[n]['classes'])
tools('support', REAL, [
    ('Known, supported', 'both ends', 1, 'pc', cl('SRTM_share', lambda c: f"{c['SRTM']:,} of {c['FSM'] + c['ISM']:,}")), ('New, supported', 'both ends and every junction', 1, 'pc', cl('SNTM_share', lambda c: f"{c['SNTM']:,} of {c['NIC'] + c['NNC']:,}")),
    ('Both ends as annotated', 'of those with all introns of a known one', 1, 'pc', cl('RM_share_fsm', lambda c: f"{c['RM']:,} of {c['FSM']:,}")), ('Known genes', 'with a transcript', 25000, 'n', cl('known_genes')),
    ('Non-canonical junction', 'share of transcripts', .3, 'pc', cl('noncanonical')), ('End at an A-rich stretch', 'may be primed inside the RNA', .3, 'pc', cl('intra_priming'))])
def sim(k, x): return lambda s, n: (lambda q: m(q[k][x], f"{q[k]['TP']:,} of {q[k]['truth']:,}" if x == 'sensitivity' else f"{s[n]['models']:,} reported"))(s[n]['sim'])
tools('sim', SIM, [('Known, found', 'in the annotation the tools got', 1, 'r2', sim('known', 'sensitivity')), ('Hidden, found', 'left out of that annotation', 1, 'r2', sim('novel', 'sensitivity')), ('Precision', '', 1, 'r2', sim('all', 'precision'))])
tools('manual', [('', man)], [(t, f'of {man["Rustle"]["truth_" + k]}', 1, 'r2', lambda s, n, k=k: m(s[n]['sensitivity_' + k], f"{s[n]['found_' + k]} of {s[n]['truth_' + k]}")) for t, k in (('Known, found', 'known'), ('New, found', 'novel'))])
qs = lambda k: lambda s, n: m(s[n][k]); QS = [('Human', B['sim']['human']), ('Mouse', B['sim']['mouse'])]
tools('qsim', QS, [('Correlation, all', 'a missed transcript counts as 0', 1, 'r2', lambda s, n: m(s[n]['all_truth']['SCC'])), ('Correlation, reported ones', '', 1, 'r2', qs('SCC')), ('Median error, reported ones', 'lower is better', .15, 'r3', qs('MRD'))])
MODE = [('Each replicate assembled', (B, SP['each'])), ('One pooled assembly', (P, SP['pooled']))]; rep = lambda k: lambda s, n: rng([s[0]['replicates'][n][x][k] for x in SAMP])
def top(k):   # axis end: the largest value, rounded up to two digits
    x = max(s['replicates'][n][q][k] for s in (B, P) for n in s['replicates'] for q in SAMP); e = 10 ** (math.floor(math.log10(x)) - 1); return math.ceil(x / e) * e
tools('rep', MODE, [('Variation between replicates', 'lower is better', top('IM'), 'r2', rep('IM')), ('Consistently on or off', 'above 1 TPM in all replicates, or in none', 1, 'r2', rep('CM')),
    ('Mix of two samples: correlation', 'measured against expected', 1, 'r2', lambda s, n: m(s[0]['mixing'][n]['a=0.54']['SCC'])), ('Mix of two samples: median error', 'lower is better', 1, 'r2', lambda s, n: m(s[0]['mixing'][n]['a=0.54']['MRD']))])
tools('area', MODE, [('Variation, area under the curve', 'ACVC, lower is better', top('ACVC'), 'r2', rep('ACVC')), ('Consistency, area under the curve', 'ACC', top('ACC'), 'r2', rep('ACC')), ('Resolution entropy', 'RE', top('RE'), 'r4', rep('RE'))])
def sp(k, x=None): return lambda s, n: rng([s[1][n][q][k] / 176 if x is None else s[1][n][q][k][x] for q in SAMP])
nc = [SP[k]['Rustle'][q]['common']['n'] for k in ('each', 'pooled') for q in SAMP]
tools('qspike', MODE, [('Given an amount', 'share of the 176', 1, 'r2', sp('found')), ('Correlation, all 176', 'a missed one counts as 0', 1, 'r2', sp('all', 'SCC')), ('Correlation, shared ones', f'the {min(nc)} to {max(nc)} that all tools give an amount', 1, 'r2', sp('common', 'SCC')), ('Median error, all 176', 'lower is better', .4, 'r2', sp('all', 'MRD'))])
# the authors' own runs (with the annotation) beside the runs here
two = ('FLAIR', 'IsoQuant'); sub = C['submitted']
def pair(f): return [[m(f(res, t + ', guided')), m(f(sub, t))] for t in two]
REC = [('Transcripts, WTC11', 200000, 'n', lambda r, n: r['wtc'][n]['classes']['models'])] + [(f'Spliced spike-ins, {l}: {w}', 1, 'r2', lambda r, n, s=s, k=k: r[s][n]['spikes']['spliced'][k]) for s, l in (('wtc', 'WTC11'), ('es', 'mouse')) for k, w in (('sensitivity', 'found'), ('precision', 'precision'))] + [
    ('Both ends as annotated, WTC11', 1, 'r2', lambda r, n: r['wtc'][n]['classes']['RM_share_fsm']), ('Known, supported, WTC11', 1, 'r2', lambda r, n: r['wtc'][n]['classes']['SRTM_share'])] + [(f'Simulated human: {w}', 1, 'r2', lambda r, n, a=a, b=b: r['hsim'][n]['sim'][a][b]) for a, b, w in (('known', 'sensitivity', 'known, found'), ('novel', 'sensitivity', 'hidden, found'), ('all', 'precision', 'precision'))]
F['recipes'] = dict(marks=[['run here', 0], ["its team's submission", 1]], rows=[dict(n=t, c=t.lower()) for t in two], panels=[dict(t=t, s='', ax=[0, hi], f=f, v=pair(g)) for t, hi, f, g in REC])
# stacked shares
S = {}
def stack(id, parts, rows): S[id] = dict(parts=parts, rows=rows)
CK = ('FSM', 'ISM', 'NIC', 'NNC', 'other')
for s, h in (('wtc', 'cls_wtc'), ('es', 'cls_es')): stack(h, ['Known', 'Part of a known one', 'New mix of known sites', 'New splice site', 'Elsewhere'], [r for g, x in (('Without the annotation', ''), ('With the annotation', ', guided')) for r in [dict(h=g)] + [dict(n=t, v=[res[s][t + x]['classes'][k] for k in CK], e=f"{res[s][t + x]['classes']['models']:,}") for t in TOOLS]])
for s in ('wtc', 'es'):
    for n, x in res[s].items(): assert sum(x['classes'][k] for k in CK) == x['classes']['models'], n
stack('busco', ['Complete, one transcript', 'Complete, several transcripts', 'In pieces', 'Missing'], [dict(n=t, v=[round(b[0] - b[1], 1), *b[1:]], e=f'{b[0]:.1f} % complete') for t, b in ((t, busco[t]) for t in TOOLS)])
stack('starts', ['At both starts', "At Rustle's start only", 'At the annotated start only', 'At neither'], [dict(n=k, v=v, e=f'{sum(v):,}') for k, v in RO['starts']['v'].items()])
# Rustle only
E, J = RO['ends']['v'], RO['junctions']['v']; two_blocks = lambda T, i, a='Human', b='Mouse': [None] + [[m(v[i])] for v in T.values()] + [None] + [[m(v[i + 1])] for v in T.values()]
names = lambda T, a, b: ['# ' + a, *T, '# ' + b, *T]
plain('ends', names(E, 'Human', 'Mouse'), [('Wrong ends', 'simulated reads, lower is better', [0, 500], 'n', two_blocks(E, 0), {}), ('Both ends as annotated', 'WTC11, mouse ES', [0, 1], 'pc', two_blocks(E, 2), {}), ('Start supported', 'WTC11, mouse ES', [0, 1], 'pc', two_blocks(E, 4), {}), ('Spike-in precision', 'WTC11, mouse ES', [0, 1], 'r2', two_blocks(E, 6), {})], 262)
plain('junctions', names(J, 'Human', 'Mouse'), [('Wrong transcripts', 'simulated reads, lower is better', [0, 1600], 'n', two_blocks(J, 0), {}), ('Right transcripts', 'simulated reads', [0, 40000], 'n', two_blocks(J, 2), {}), ('Spike-in precision', 'WTC11, mouse ES', [0, 1], 'r2', two_blocks(J, 4), {})], 292)
L = RO['missed']; assert sum(r[1] for r in L['v']) == L['total']
plain('missed', [r[0] for r in L['v']], [('Transcripts missed', f"{L['total']:,} of {L['of']:,}", [0, 2500], 'n', [[m(r[1])] for r in L['v']], dict(bar=1)), ('True share of what the step removes', 'simulated reads; – = not a filter, or not measured', [0, 1], 'pc', [[m(r[2])] for r in L['v']], dict(bar=1))], 250)
R, K = RO['rules']['v'], RO['rules']['bars']; assert not any(r[1] >= K[0] and r[2] >= K[1] and r[3] <= K[2] for r in R)   # "none passes"
plain('rules', [r[0] for r in R], [('Known found, simulated human', 'must gain 2 points', [-.03, .03], 's1', [[m(r[1])] for r in R], dict(bar=1, ref=K[0], good=1)), ('Precision, mouse ES', 'may lose 0.5 points', [-.04, .04], 's1', [[m(r[2])] for r in R], dict(bar=1, ref=K[1], good=1)), ('Wrong transcripts, human testis', 'may grow by 0.5 %', [-.1, .6], 's1', [[m(r[3])] for r in R], dict(bar=1, ref=K[2], good=-1))], 300)
N = RO['noncanonical']['v']; plain('noncanon', list(N), [('Share that is correct', '', [0, 1], 'r2', [[m(c / a, f'{c} of {a} added are correct'), m(p)] for a, c, p in N.values()], {})], 160, (['added by the rule', 0], ['all others', 1]))
s = open(D + '/template.html').read()
for k, v in (('/*FIG*/', F), ('/*STACK*/', S)): assert s.count(k) == 1, k; s = s.replace(k, json.dumps(v, ensure_ascii=False, separators=(',', ':')).replace('</', '<\\/'))
for k, f in F.items():
    assert f'data-fig="{k}"' in s, k
    assert all(p.get('bar') or p['ax'][0] == 0 for p in f['panels']), k   # the switch draws bars from 0
    for p in f['panels']: assert len(p['v']) == len(f['rows']) and all(p['ax'][0] <= x.get(q, x['v']) <= p['ax'][1] + 1e-9 for r in p['v'] if r for x in r if x for q in ('v', 'lo', 'hi')), (k, p['t'])   # no dot off its axis
for k in S: assert f'data-stack="{k}"' in s, k
for w in ('bambu', 'mandalorion', 'lyric', 'talon', 'isotools', 'spectra', 'iso_ib', 'rnaspades', 'lapa'): assert w not in s.lower(), w   # only the four tools of the thesis
open(sys.argv[1], 'w').write(s); print(sys.argv[1], len(s))

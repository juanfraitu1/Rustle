#!/usr/bin/env python3
"""build.py OUT.html: lrgasp.html of the public artifact (LRGASP benchmark subtab) from template.html + ../tables.
Rustle, StringTie, FLAIR and IsoQuant only (user, 2026-12-24), without and with the annotation. All charts and the tables marked
%NAME% come from the tables; the other text, and the numbers typed in it, are edited by hand in template.html."""
import json, os, sys
D = os.path.dirname(os.path.abspath(__file__)); T = os.path.join(D, '..', 'tables'); load = lambda n: json.load(open(f'{T}/{n}.json'))
C = load('results_c1'); res, man, busco, B, P, SP = C['results'], load('manual504'), load('busco'), load('quant.B'), load('quant.pooled'), load('quant.spikes')
TOOLS = ['FLAIR', 'IsoQuant', 'Rustle', 'StringTie']; GROUPS = [('Without the annotation', TOOLS), ('With the annotation', [t + ', guided' for t in TOOLS])]
SAMP = ['WTC11', 'H1-mix', 'H1-hESC', 'H1-DE']; short = lambda n: n.split(',')[0]; kind = lambda n: 'other'   # no tool is marked (user, 2026-12-24: numbers only, the reader decides)

def rows(src, f):   # chart rows: per group a heading, then the tools in alphabetical order
    out = []
    for g, names in GROUPS:
        r = [{'name': short(n), 'kind': kind(n), 'tag': g.lower(), **f(src[n])} for n in names]
        for x in r: x.pop('sort')
        out += [{'head': g}] + r
    return out
def sp(k): return lambda m: (lambda x: {'v': [x['sensitivity'], x['precision']], 'extra': f"{x['TP']} of {x['truth']} found with correct ends, {x['models']} models reported, {x['FP']} not matching any spike-in", 'sort': x['F1']})(m['spikes'][k])
def sup(m): c = m['classes']; return {'v': [c['SRTM_share'], c['SNTM_share']], 'extra': f"{c['SRTM']:,} of {c['FSM'] + c['ISM']:,} known models, {c['SNTM']:,} of {c['NIC'] + c['NNC']:,} novel models", 'sort': c['SRTM_share']}
def sim(m): q = m['sim']; return {'v': [q['known']['sensitivity'], q['novel']['sensitivity'], q['all']['precision']], 'extra': f"{m['models']:,} models; {q['known']['TP']:,} of {q['known']['truth']:,} known and {q['novel']['TP']:,} of {q['novel']['truth']:,} hidden transcripts found with correct ends", 'sort': q['known']['sensitivity'] + q['novel']['sensitivity'] + q['all']['precision']}
def hand(m): return {'v': [m['sensitivity_known'], m['sensitivity_novel']], 'extra': f"{m['found_known']} of {m['truth_known']} known and {m['found_novel']} of {m['truth_novel']} novel chains; {m['chains_in_loci']} chains reported in the loci", 'sort': m['sensitivity']}
SE, HU, MO = ['Sensitivity', 'Precision'], 'WTC11 (human)', 'Mouse ES'; SU = ['Known models with supported ends', 'Novel models with supported ends and junctions']; SI = ['Sensitivity, known', 'Sensitivity, hidden novel', 'Precision']
charts = {k: {'title': t, 'measures': m, 'rows': rows(s, f)} for k, t, m, s, f in (
    ('sirv-wtc', HU, SE, res['wtc'], sp('spliced')), ('sirv-es', MO, SE, res['es'], sp('spliced')), ('long-wtc', HU, SE, res['wtc'], sp('long')), ('long-es', MO, SE, res['es'], sp('long')),
    ('sup-wtc', HU, SU, res['wtc'], sup), ('sup-es', MO, SU, res['es'], sup), ('sim-h', 'Simulated human reads', SI, res['hsim'], sim), ('sim-m', 'Simulated mouse reads', SI, res['msim'], sim),
    ('manual', 'WTC11, 50 loci annotated by hand', ['Known chains found', 'Novel chains found'], man, hand))}

def table(head, groups):   # head: (text, +1 higher / -1 lower is better / 0); groups: (heading, [(name, [(value to compare, text)])])
    h = '<div class="scroll"><table><thead><tr><th>Tool</th>' + ''.join(f"<th>{x}{ {1: ' ↑', -1: ' ↓', 0: ''}[d] }</th>" for x, d in head) + '</tr></thead><tbody>'
    for g, rs in groups:
        h += f'<tr class="group"><th colspan="{len(head) + 1}">{g}</th></tr>'
        for n, c in rs: h += f'<tr class="{kind(n)}"><th>{short(n)}</th>' + ''.join(f'<td>{t}</td>' for _, t in c) + '</tr>'
    return h + '</tbody></table></div>'
def grouped(f): return [(g, [(n, f(n)) for n in names]) for g, names in GROUPS]
def modes(f):   # the four blocks of the replicate measures
    return [(f'{m}, {g[0].lower()}{g[1:]}', [(n, f(src, n)) for n in names]) for m, src in (('Each replicate assembled', B), ('One pooled assembly', P)) for g, names in GROUPS]
num = lambda v, k=3: (v, f'{v:.{k}f}'); pc = lambda v: (v or 0, '' if v is None else f'{100 * v:.1f} %')
def rng(v, k=2): a, b = f'{min(v):.{k}f}', f'{max(v):.{k}f}'; return (sum(v) / len(v), a if a == b else f'{a}–{b}')
CK = ('models', 'FSM', 'ISM', 'NIC', 'NNC', 'other', 'known_genes')
def class_table(s): return table([(x, 0) for x in ('Models', 'FSM', 'ISM', 'NIC', 'NNC', 'Other', 'Known genes')] + [('Reference match, share of FSM', 1), ('Non-canonical', 0), ('Intra-priming', 0)],
    grouped(lambda n: (lambda c: [(c[k], f'{c[k]:,}') for k in CK] + [pc(c['RM_share_fsm']), pc(c['noncanonical']), pc(c['intra_priming'])])(res[s][n]['classes'])))
rep = lambda key, d, k: table([(f'{s} {key}', d) for s in SAMP], modes(lambda src, n: [num(src['replicates'][n][s][key], k) for s in SAMP]))
M3 = [('SCC', 1), ('MRD', -1), ('NRMSE', -1)]
fill = {'DATA': json.dumps(charts, ensure_ascii=False), 'CLASS_WTC': class_table('wtc'), 'CLASS_ES': class_table('es'),
    'BUSCO': table([('Complete', 1), ('of which duplicated', 0), ('Fragmented', -1), ('Missing', -1)], [(GROUPS[0][0], [(n, [(x, f'{x:.1f} %') for x in busco[n]]) for n in TOOLS])]),
    'Q_simt': table([(f'{sp} {m}', d) for sp in ('Human', 'Mouse') for m, d in M3] + [('Human SCC, all simulated', 1), ('Mouse SCC, all simulated', 1)],
        grouped(lambda n: [num(B['sim'][sp][n][m]) for sp in ('human', 'mouse') for m, _ in M3] + [num(B['sim'][sp][n]['all_truth']['SCC']) for sp in ('human', 'mouse')])),
    'Q_imt': rep('IM', -1, 3), 'Q_cmt': rep('CM', 1, 3), 'Q_act': rep('ACVC', -1, 2), 'Q_acct': rep('ACC', 1, 2), 'Q_re': rep('RE', 1, 4),
    'Q_mixt': table(M3, modes(lambda src, n: [num(src['mixing'][n]['a=0.54'][m]) for m, _ in M3])),
    'Q_pet': table([('69 SIRVs', 1), ('15 long SIRVs', 1), ('92 ERCCs', 1)], modes(lambda src, n: [rng([src['pet'][n][s][k] for s in SAMP]) for k in ('SIRV', 'Long SIRV', 'ERCC')])),
    'Q_spike': table(M3, modes(lambda src, n: [rng([SP['each' if src is B else 'pooled'][n][s]['all'][m] for s in SAMP]) for m, _ in M3])),
    'Q_common': table([('Spike-ins estimated (of 176)', 1), ('SCC, all 176', 1), (f"SCC, the {SP['each']['Rustle']['WTC11']['common']['n']} all estimate", 1), ('MRD, the same', -1)],
        grouped(lambda n: (lambda x: [num(x['found'], 0), num(x['all']['SCC'], 2), num(x['common']['SCC'], 2), num(x['common']['MRD'])])(SP['each'][n]['WTC11'])))}
def recipe(r, n):   # one tool with the annotation: spike-ins, support, simulation
    w, e, h = r['wtc'][n], r['es'][n], r['hsim'][n]; k = [x['spikes']['spliced'] for x in (w, e)]
    return [(w['classes']['models'], f"{w['classes']['models']:,}")] + [(x['TP'], f"{x['TP']} at {x['precision']:.2f}") for x in k] + [num(w['classes']['RM_share_fsm'], 2), num(w['classes']['SRTM_share'], 2)] + [num(h['sim'][a][b], 2) for a, b in (('known', 'sensitivity'), ('novel', 'sensitivity'), ('all', 'precision'))]
fill['RECIPES'] = table([(x, 0) for x in ('Models, WTC11', 'Spliced spike-ins, WTC11 (of 69, at precision)', 'The same, mouse ES', 'Reference match', 'Known models supported', 'Simulation: known', 'Simulation: hidden', 'Simulation: precision')],
    [(t, [('Run here', recipe(res, t + ', guided')), ("Its team's submission", recipe(C['submitted'], t))]) for t in ('FLAIR', 'IsoQuant')])
s = open(D + '/template.html').read()
for k, v in fill.items(): assert s.count(f'%{k}%') == 1, k; s = s.replace(f'%{k}%', v)
for w in ('bambu', 'mandalorion', 'lyric', 'talon', 'isotools', 'spectra', 'iso_ib', 'rnaspades', 'lapa'): assert w not in s.lower(), w   # only the four tools of the thesis
open(sys.argv[1], 'w').write(s); print(sys.argv[1], len(s))

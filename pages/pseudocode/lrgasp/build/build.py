#!/usr/bin/env python3
"""build.py OUT.html [--bambu]: lrgasp.html of the Pseudocode artifact (LRGASP benchmark subtab) from template.html + ../tables.
template.html = the private LRGASP page (slug daee7443, state of 2026-12-22) with its chart data, the two class tables and six
quantification tables taken out; all other text and tables, and the numbers typed in them, are edited by hand there.
Chart data and class tables: results_c1.json + manual504.json (code of the page's first builder, row 2413 build.py).
Quantification tables: quant_tables.json (jobs/build_quant.py). Then the public copy drops Bambu (user, 2026-12-09 and 2026-12-22);
--bambu skips that step and gives the private page."""
import json, os, html, re, sys
D = os.path.dirname(os.path.abspath(__file__)); T = os.path.join(D, '..', 'tables')
R = json.load(open(T + '/results_c1.json')); meta, res = R['meta'], R['results']; man = json.load(open(T + '/manual504.json'))
def kind(n): return 'rustle' if n.startswith('Rustle') else 'c3' if meta.get(n, {}).get('entry') == 'Challenge 3' else 'other'
def tag(n):
    m = meta.get(n, {}); return ('uses the annotation' if m.get('annotation') else 'no annotation') + (', long + short reads' if m.get('data') == 'LS' else '')
def rows(sample, f, names=None):
    out = []
    for n, m in res[sample].items():
        if names and n not in names: continue
        v = f(m)
        if v is not None: out.append({'name': n, 'kind': kind(n), 'tag': tag(n), **v})
    return out
C1 = [n for n, m in meta.items() if m['entry'] != 'Challenge 3']; C3 = [n for n, m in meta.items() if m['entry'] == 'Challenge 3'] + ['Rustle']
sp = lambda k: (lambda m: {'v': [m['spikes'][k]['sensitivity'], m['spikes'][k]['precision']], 'extra': f"{m['spikes'][k]['TP']} of {m['spikes'][k]['truth']} found with correct ends, {m['spikes'][k]['models']} models reported, {m['spikes'][k]['FP']} not matching any spike-in", 'sort': m['spikes'][k]['F1']})
sup = lambda m: {'v': [m['classes']['SRTM_share'], m['classes']['SNTM_share']], 'extra': f"{m['classes']['SRTM']:,} of {m['classes']['FSM'] + m['classes']['ISM']:,} known models, {m['classes']['SNTM']:,} of {m['classes']['NIC'] + m['classes']['NNC']:,} novel models", 'sort': m['classes']['SRTM_share']}
sim = lambda m: {'v': [m['sim']['known']['sensitivity'], m['sim']['novel']['sensitivity'], m['sim']['all']['precision']], 'extra': f"{m['models']:,} models; {m['sim']['known']['TP']:,} of {m['sim']['known']['truth']:,} known and {m['sim']['novel']['TP']:,} of {m['sim']['novel']['truth']:,} hidden transcripts found with correct ends", 'sort': (m['sim']['novel']['sensitivity'] or 0) + (m['sim']['all']['precision'] or 0)}
charts = {
 'sirv-wtc': {'title': 'WTC11 (human)', 'measures': ['Sensitivity', 'Precision'], 'rows': rows('wtc', sp('spliced'), C1)},
 'sirv-es': {'title': 'Mouse ES', 'measures': ['Sensitivity', 'Precision'], 'rows': rows('es', sp('spliced'), C1)},
 'long-wtc': {'title': 'WTC11 (human)', 'measures': ['Sensitivity', 'Precision'], 'rows': rows('wtc', sp('long'), C1)},
 'long-es': {'title': 'Mouse ES', 'measures': ['Sensitivity', 'Precision'], 'rows': rows('es', sp('long'), C1)},
 'sup-wtc': {'title': 'WTC11 (human)', 'measures': ['Known models with supported ends', 'Novel models with supported ends and junctions'], 'rows': rows('wtc', sup, C1)},
 'sup-es': {'title': 'Mouse ES', 'measures': ['Known models with supported ends', 'Novel models with supported ends and junctions'], 'rows': rows('es', sup, C1)},
 'sim-h': {'title': 'Simulated human reads', 'measures': ['Sensitivity, known', 'Sensitivity, hidden novel', 'Precision'], 'rows': rows('hsim', sim)},
 'sim-m': {'title': 'Simulated mouse reads', 'measures': ['Sensitivity, known', 'Sensitivity, hidden novel', 'Precision'], 'rows': rows('msim', sim)},
 'c3': {'title': 'Mouse ES, spliced spike-ins, entries that used no annotation', 'measures': ['Sensitivity', 'Precision'], 'rows': rows('es', sp('spliced'), C3)},
 'manual': {'title': 'WTC11, 50 loci annotated by hand', 'measures': ['Known chains found', 'Novel chains found'], 'rows': [
    {'name': n, 'kind': kind(n), 'tag': tag(n), 'v': [m['sensitivity_known'], m['sensitivity_novel']], 'extra': f"{m['found_known']} of {m['truth_known']} known and {m['found_novel']} of {m['truth_novel']} novel chains; {m['chains_in_loci']} chains reported in the loci", 'sort': m['sensitivity']}
    for n, m in man.items() if not n.startswith('_')]}}
for c in charts.values(): c['rows'].sort(key=lambda r: (-(r['sort'] or 0), r['name']))
def class_table(s):
    h = '<table><thead><tr><th>Pipeline</th><th>Models</th><th>FSM</th><th>ISM</th><th>NIC</th><th>NNC</th><th>Other</th><th>Known genes</th><th>Reference match, share of FSM</th><th>Non-canonical</th><th>Intra-priming</th></tr></thead><tbody>'
    for n in C1:
        if n not in res[s]: continue
        c = res[s][n]['classes']; pc = lambda x: '' if x is None else f'{100 * x:.1f} %'
        h += f"<tr class=\"{kind(n)}\"><th>{html.escape(n)}</th>" + ''.join(f'<td>{c[k]:,}</td>' for k in ('models', 'FSM', 'ISM', 'NIC', 'NNC', 'other', 'known_genes')) + f"<td>{pc(c['RM_share_fsm'])}</td><td>{pc(c['noncanonical'])}</td><td>{pc(c['intra_priming'])}</td></tr>"
    return h + '</tbody></table>'
s = open(D + '/template.html').read()
fill = {'DATA': json.dumps(charts), 'CLASS_WTC': class_table('wtc'), 'CLASS_ES': class_table('es'), **{'Q_' + k: v for k, v in json.load(open(T + '/quant_tables.json')).items() if k != 'pett'}}
for k, v in fill.items():
    assert s.count(f'%{k}%') == 1, k; s = s.replace(f'%{k}%', v)
if '--bambu' not in sys.argv:   # the public copy: pseudocode_lrgasp_tab_2026-12-22/patch.py, second half, unchanged
    def sub(a, b):
        global s
        assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    s, n = re.subn(r'<tr class="[^"]*"><th>Bambu.*?</tr>', '', s, flags=re.S); assert n == 13, n
    i = s.index('const DATA = ') + 13; d, k = json.JSONDecoder().raw_decode(s[i:])
    for c in d.values():
        m = len(c['rows']); c['rows'] = [r for r in c['rows'] if 'Bambu' not in r['name']]; assert len(c['rows']) == m - 1, c['title']
    s = s[:i] + json.dumps(d, ensure_ascii=False) + s[i + k:]
    sub('published results of the eleven cDNA-PacBio pipelines submitted', 'published results of ten cDNA-PacBio pipelines submitted')
    sub('next to the eleven pipelines that used the cDNA-PacBio libraries.', 'next to ten of the eleven pipelines that used the cDNA-PacBio libraries; one is left out here.')
    sub('(Bambu, IsoQuant, FLAIR: 0.96', '(IsoQuant, FLAIR: 0.96')
    sub('0.38 for StringTie2 + IsoQuant and 0.19 for Bambu, and it finds 14 of the 15 long unspliced spike-ins where both find none.', '0.38 for StringTie2 + IsoQuant, and it finds 14 of the 15 long unspliced spike-ins where that entry finds none.')
    sub('IsoQuant and Bambu 98 %', 'IsoQuant 98 %')
    sub('Three entries used the cDNA-PacBio mouse ES reads; the consortium scored them', 'Three entries used the cDNA-PacBio mouse ES reads, two of them shown here; the consortium scored them')
    sub('finds 26 at 0.58, Bambu 13 at 1.00. Supported known models: Rustle 78 %, Bambu 60 %, StringTie2 + IsoQuant 48 %. Supported novel models: 54 %, 48 %, 33 %.', 'finds 26 at 0.58. Supported known models: Rustle 78 %, StringTie2 + IsoQuant 48 %. Supported novel models: 54 % and 33 %.')
    sub('0.83 to 0.86; Bambu 0.48)', '0.83 to 0.86)')
    sub('above IsoTools (0.72) and Bambu. Its', 'above IsoTools (0.72). Its')
    assert 'bambu' not in s.lower()
open(sys.argv[1], 'w').write(s); print(sys.argv[1], len(s))

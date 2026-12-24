#!/usr/bin/env python3
"""Loader of the Multicopy tab data (first part of multicopy_three_sets_2026-12-19/build.py): S, wins, SEX from ../tables/copies.*.tsv, sex.*.tsv, symbols.tsv, random10.txt."""
import json, os, collections
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
VIEWS = {'primary': ['Rustle_primary', 'StringTie', 'FLAIR', 'IsoQuant'],
         'switches': ['Rustle_today', 'StringTie', 'FLAIR_paralogs', 'IsoQuant_secondary']}
TOOL = {'Rustle_primary': 'Rustle', 'Rustle_today': 'Rustle', 'StringTie': 'StringTie', 'FLAIR': 'FLAIR',
        'FLAIR_paralogs': 'FLAIR', 'IsoQuant': 'IsoQuant', 'IsoQuant_secondary': 'IsoQuant'}
sym = collections.defaultdict(list)
for l in open(os.path.join(H, 'symbols.tsv')):
    t, g, n = l.rstrip('\n').split('\t')
    if n not in sym[t]: sym[t].append(n)

def label(t):
    s = sym[t]
    return ', '.join(s[:3]) + (f' +{len(s) - 3}' if len(s) > 3 else '')

def load(name):
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(H, f'copies.{name}.tsv'))]
    hdr = [h.split(':')[0] for h in rows[0]]
    fams, tot = [], None
    for r in rows[1:]:
        arms = {}
        for h, c in zip(hdr[3:], r[3:]):
            m, j, s = [x.strip() for x in c.split('/')]
            arms[h] = {'m': int(m), 'j': float(j), 's': int(s)}
        d = {'id': r[0], 'ann': int(r[1]), 'ex': int(r[2]), 'arms': arms}
        if r[0] == 'ALL': tot = d
        else: d['lab'] = label(r[0]); fams.append(d)
    assert tot and tot['ex'] == sum(f['ex'] for f in fams), name
    return {'fams': fams, 'tot': tot}

S = {'all': load('compara'), 'random': load('random'), 'hand': load('hand')}
picked = [l.strip() for l in open(os.path.join(H, 'random10.txt'))]
assert sorted(f['id'] for f in S['random']['fams']) == sorted(picked), 'random set must be the pre-drawn 10'
# per-family comparison over all Compara families: Rustle v each tool (2-decimal junction precision as printed; ties count as 'at least')
wins = {}
for v, arms in VIEWS.items():
    r, out = arms[0], []
    for o in arms[1:]:
        cop = sum(f['arms'][r]['m'] >= f['arms'][o]['m'] for f in S['all']['fams'])
        both = [f for f in S['all']['fams'] if f['arms'][r]['s'] and f['arms'][o]['s']]
        jp = sum(f['arms'][r]['j'] >= f['arms'][o]['j'] for f in both)
        out.append({'tool': TOOL[o], 'cop': cop, 'n': len(S['all']['fams']), 'jp': jp, 'jn': len(both)})
    wins[v] = out
for s in S.values():
    for f in s['fams']: f.pop('ann')
def sex(name):  # single-exon copies (rustle copy-score mono-copies): ALL row -> expressed + per-arm modeled
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(H, f'sex.{name}.tsv'))]
    a = [r for r in rows if r[0] == 'ALL'][0]
    return {'ann': int(a[1]), 'ex': int(a[2]), 'arms': dict(zip(rows[0][3:], map(int, a[3:])))}
SEX = {'all': sex('compara'), 'random': sex('random'), 'hand': sex('hand')}

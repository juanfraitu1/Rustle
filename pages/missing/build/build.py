#!/usr/bin/env python3
"""build.py OUT.html: the tab "Missing copies" from template.html and ../tables. Stops when a number of tests.tsv is not in its register row, or a typed sentence no longer fits the tables."""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); T = f'{H}/../tables'
E, S = (json.load(open(f'{T}/{f}.json')) for f in ('example', 'same_reads')); tests = [l.rstrip('\n').split('\t') for l in open(f'{T}/tests.tsv') if not l.startswith('#')]
reg = {m.group(1): l for l in open(f'{H}/../../../docs/NEGATIVE_RESULTS_REGISTER.md') if (m := re.match(r'\| (\d+) \|', l))}
for t in tests:
    assert len(t) == 8, t
    for w in t[7].split('|'): assert w in reg[t[0]], f'row {t[0]}: "{w}" is not in the register'
c, r = E['copy'], E['resident']
assert c['n'] == c['at_relative'] == c['contig'] == 1150 and c['mapq'][1] == {'60': 1150} and r['contig'] == 0 and r['n'] == r['erased'] == 1125, 'FCGR2B sentences'
assert [round(x) for x in c['kb']] == [1, 48, 3] and round(r['kb'][1]) == 1
assert all(x['unmapped'] == 0 and x['donor'] > .96 and x['own'] > .98 and abs(x['absent'] / 1000 / x['d'] - 1) < .25 for x in S['sim']), 'simulated copies'
assert all(a > b for _, a, b in S['real'])
s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(dict(e=E, s=S, t=[t[:7] for t in tests]), separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')))

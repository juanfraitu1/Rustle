#!/usr/bin/env python3
"""build.py OUT.html : the gauge of what every step changes, from ../tables/steps.json. Stops when a sentence of the page no longer fits the table."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); D = json.load(open(f'{H}/../tables/steps.json')); S = json.load(open(f'{H}/../../performance/tables/ties.json'))
for n, x in D['libraries'].items(): a = next(r for r in S if r['set'] == n)['arms']; assert [x['chains'][k] for k in ('primary', 'ties')] == [a['rules'], a['rules_ties']], (n, 'differs from the Assembly tab')
assert D['one_read'][1] == D['twelve']['members'][0] - D['twelve']['ties'][0], 'transcripts added by the second form'
s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(D, separators=(',', ':'))))

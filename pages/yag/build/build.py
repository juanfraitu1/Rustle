#!/usr/bin/env python3
"""build.py OUT.html: template.html with /*DATA*/ replaced by tables/yag.json. Stops when a sentence of the page no longer fits the table."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
t = open(f'{H}/../tables/yag.json').read().strip(); D = json.loads(t)
for sp in D['name']: assert D['lib'][sp + '_untargeted']['share'][D['fam'].index('PRY')] == 0   # "PRY is not annotated in these apes"
assert all({'rustle', 'st'} <= set(D['asm'][n]) for sp, k in D['pair'].items() for n in (k, sp + '_untargeted')), 'assembly counts missing'
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', t.replace('</', '<\\/')))

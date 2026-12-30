#!/usr/bin/env python3
"""build.py OUT.html: template.html with /*DATA*/ replaced by tables/loci.json + summary.json."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
d = json.load(open(f'{H}/../tables/summary.json')); d['loci'] = json.load(open(f'{H}/../tables/loci.json')); assert len(d['loci']) == d['called'][0]
of = lambda v: f'{v[0]} of {v[1]}'
for k, v in dict(PEOPLE=d['called'][0], UNTESTED=d['called'][1] - d['called'][0], SAME=of(d['same']), LARGE=of(d['large']), OWN=of(d['own']), UNITS=d['tools'][0][1]).items(): assert s.count(f'@{k}@') == 1, k; s = s.replace(f'@{k}@', str(v))
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(d, separators=(',', ':')).replace('</', '<\\/')))

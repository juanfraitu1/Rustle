#!/usr/bin/env python3
"""build.py OUT.html: template.html with /*DATA*/ replaced by tables/step.json + after.json + loci.json + similarity.json + families.json + thin.tsv + tried.tsv."""
import csv, json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); T = f'{H}/../tables'; s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
tsv = lambda n: [r for r in csv.reader((l for l in open(f'{T}/{n}') if l[0] != '#'), delimiter='\t')]
d = dict(step=json.load(open(f'{T}/step.json')), after=json.load(open(f'{T}/after.json')), loci=json.load(open(f'{T}/loci.json')), similarity=json.load(open(f'{T}/similarity.json')), families=json.load(open(f'{T}/families.json')), thin=tsv('thin.tsv'), tried=tsv('tried.tsv'))
for r in d['thin']: r[2:] = map(int, r[2:]); assert r[2] <= r[3] and r[2] <= r[4], r
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(d, separators=(',', ':')).replace('</', '<\\/')))

#!/usr/bin/env python3
"""build.py OUT.html: template.html with /*DATA*/ replaced by the tables (json) of ../tables. Stops when a sentence of the page no longer fits its table."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); T = lambda n: json.load(open(f'{H}/../tables/{n}.json'))
D = dict(planted=dict(testis=T('planted.testis'), cells=T('planted.cells')), events=T('events'), seq=dict(ont=T('sequins.ont'), lb=T('sequins.lb')), null=T('null'), ex=T('examples'), sp=T('species'), jx=T('junctions'), ch=T('change'), al=T('splice'), sets=T('sets'))
def sets():
    for s in D['planted'].values():
        for d in s.values(): yield from d['tools'].values()
    yield from D['events']['tools'].values()
    for s in D['seq'].values(): yield from s['tools'].values()
# "satuRn and rustle usage give the same calls": one row on the page for both
for t in sets():
    for a, b in (('satuRn', 'rustle usage'), ('satuRn, plain FDR', 'rustle usage, plain FDR')): assert t['tests'][a] == t['tests'][b], (a, t['tests'][a], t['tests'][b])
s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(D, separators=(',', ':')).replace('</', '<\\/')))

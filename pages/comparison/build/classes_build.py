#!/usr/bin/env python3
"""classes_build.py OUT.html: ../tables/classes/counts.json (jobs/lib/agg.py) -> the gffcompare class-code page (build.py runs this)."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__))
SAMPLES = [('A119b', 'human', 'Human A119b (testis)'), ('HG002_kinnex.t2t', 'human', 'Human HG002 (on the CHM13 reference)'), ('OR6737', 'gorilla', 'Gorilla OR6737 (testis)'), ('GGO_KB3781_fib_mm', 'gorilla', 'Gorilla KB3781 (fibroblast)'),
           ('PTR_mm', 'chimp', 'Chimpanzee (testis)'), ('PTR_AG18354_lcl_mm', 'chimp', 'Chimpanzee AG18354 (lymphoblastoid)'), ('PPA_mm', 'bonobo', 'Bonobo (testis)'), ('PPA_PR00251_fib_mm', 'bonobo', 'Bonobo PR00251 (fibroblast)'),
           ('PPY_mm', 'bornean', 'Bornean orangutan (testis)'), ('PPY_AG05252_fib_mm', 'bornean', 'Bornean orangutan AG05252 (fibroblast)'), ('PAB_mm', 'sumatran', 'Sumatran orangutan (testis)'), ('PAB_AG06213_fib_mm', 'sumatran', 'Sumatran orangutan AG06213 (fibroblast)')]
SPN = [["human", "Human"], ["gorilla", "Gorilla"], ["chimp", "Chimpanzee"], ["bonobo", "Bonobo"], ["bornean", "Bornean orangutan"], ["sumatran", "Sumatran orangutan"]]
C = json.load(open(H + '/../tables/classes/counts.json'))
# guide / hidden split of '=' dropped (user 2026-11-23): fold '=g' and '=h' back into '='
for s in C.values():
    for v in s['a'].values():
        for k in [k for k in v if k[:2] in ('=g', '=h')]: v['=' + k[2:]] = v.get('=' + k[2:], 0) + v.pop(k)
nb = lambda x: {k: v for k, v in x.items() if not k.startswith('bambu')}   # bambu off the page (user 2026-12-09)
D = [dict(id=i, sp=sp, name=n, a=nb(C[i]['a']), c=nb(C[i]['c']), cref=C[i]['g']['cat_ref'], ref=C[i]['g']['ref'], guide=C[i]['g']['guide']) for i, sp, n in SAMPLES]
h = open(H + '/src/classes.html').read()
assert h.count('/*DATA*/') == 1
h = h.replace('/*DATA*/', 'const D=%s;const SPN=%s;' % (json.dumps(D, separators=(',', ':')), json.dumps(SPN)))
open(sys.argv[1], 'w').write(h); print(len(h))

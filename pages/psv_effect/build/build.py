#!/usr/bin/env python3
"""build.py OUT.html: template.html with /*DATA*/ replaced by tables/effect.json + outside.json + reads.json."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(dict(json.load(open(f'{H}/../tables/effect.json')), outside=json.load(open(f'{H}/../tables/outside.json')), reads=json.load(open(f'{H}/../tables/reads.json'))), separators=(',', ':'))))

#!/usr/bin/env python3
"""build.py OUT.html: template.html with /*DATA*/ replaced by tables/proof.json."""
import os, sys
H = os.path.dirname(os.path.abspath(__file__)); s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', open(f'{H}/../tables/proof.json').read().strip()))

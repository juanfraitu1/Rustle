#!/usr/bin/env python3
"""table.py RUN_DIR: one file of the scored libraries (score.py, loci.py) -> ../../tables/{ties,ties_loci}.json"""
import glob, json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); n = [l.split('|')[0] for l in open(sys.argv[1] + '/sets.txt')]
R = [json.load(open(f'{sys.argv[1]}/run/{x}.json')) for x in n]
with open(H + '/../../tables/ties.json', 'w') as o: o.write('[' + ',\n'.join(json.dumps(r, separators=(',', ':')) for r in R) + ']\n')
L = [json.load(open(f'{sys.argv[1]}/loci/{x}.json')) for x in n]
with open(H + '/../../tables/ties_loci.json', 'w') as o: o.write('[' + ',\n'.join(json.dumps(r, separators=(',', ':')) for r in L) + ']\n')
L = [json.load(open(f'{sys.argv[1]}/reach/{x}.json')) for x in n]
with open(H + '/../../tables/reach.json', 'w') as o: o.write('[' + ',\n'.join(json.dumps(r, separators=(',', ':')) for r in L) + ']\n')
print(len(R), 'libraries')

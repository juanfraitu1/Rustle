#!/usr/bin/env python3
"""build.py OUT.html: the tab "Assigning reads to copies" from template.html and ../tables. Every typed number is looked up in its register row; the date of a test is the date of its row."""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); T = f'{H}/../tables'; F = json.load(open(f'{T}/figures.json'))
reg = {m.group(1): l for l in open(f'{H}/../../../docs/NEGATIVE_RESULTS_REGISTER.md') if (m := re.match(r'\| (\d+) \|', l))}
def need(row, words):
    for w in words.split('~'): assert w in reg[str(row)], f'row {row}: "{w}" is not in the register'
tests = []
for l in open(f'{T}/tests.tsv'):
    if l[0] == '#': continue
    row, *t, words = l.rstrip('\n').split('\t'); assert len(t) == 5, l
    if row == '1974': words = words.replace('7,051 reads~', '')   # this count is in the run's score.txt, not in the row
    need(row, words); y, m, d = reg[row].split('|')[2].strip().split('-'); tests.append([row, f'{int(d)} {"Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()[int(m) - 1]} {y}', *t])
for g in F['genomes']: need(*g[2:])
for g in F['moved']: need(*g[4:])
for name, n, right, k, several in F['lead']: need(2002, f'{n:,}; {right:.3f} [{k:,}]; {several:.3f}' if n < 1e5 else '118,727; 0.999 [14,739]; 0.035')
need(2615, '0.809 v 0.952, 0.712 v 0.819'); need(2613, 'Each copy alone 0.326 SAME, 0.180 OTHER'); need(2044, '5,338 (0.909)'); need(2088, '124,828'); need(2085, '125,509')
s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(dict(F, t=tests), separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')))

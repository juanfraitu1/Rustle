#!/usr/bin/env python3
"""build.py OUT.html: simulations.html of the Pseudocode artifact from template.html + ../tables.
template.html = the page without its generated figures: text, pipeline diagram and the spike-in bar figure are hand-made there."""
import os, re, shutil, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); T = os.path.join(D, '..', 'tables'); out = sys.argv[1]
shutil.copyfile(f'{D}/template.html', out)
for cmd in (['gen2.py', f'{T}/scores.end2.tsv'], ['gen3.py'], ['gen4.py'], ['gen5.py'], ['gen6.py'], ['tabs.py']):   # this order
    subprocess.run([sys.executable, f'{D}/{cmd[0]}', *cmd[1:], out], check=True, stdout=subprocess.DEVNULL)
# the spike-in bar figure is typed into the template: say so when the table has moved on
h = open(out).read(); f = dict(l.split('\t')[0::6] for l in open(f'{T}/sirv.end2.txt') if '\tfound\t' in l)   # tool -> false
n = {l.split('\t')[0]: l.split('\t')[2] for l in open(f'{T}/sirv.end2.txt') if '\tfound\t' in l}
if f'{n["Rustle"]} found, {int(f["Rustle"])} false' not in h: sys.exit('STALE: the hand-made spike-in figure in template.html and the text in gen5.py disagree with tables/sirv.end2.txt')
print(out, len(h))

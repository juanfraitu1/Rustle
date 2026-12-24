#!/usr/bin/env python3
"""prep.py IN.gtf OUT.gtf: transcript + exon lines of transcripts with a strand and well-formed exons (SQANTI3 input); ids made unique-safe."""
import sys, re, gzip, collections
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
T = collections.OrderedDict(); bad = set()
for l in op(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] != 'exon': continue
    t = re.search(r'transcript_id "([^"]*)"', f[8]).group(1); k = (f[0], t)
    if f[6] not in '+-' or int(f[4]) < int(f[3]): bad.add(k)
    T.setdefault(k, (f[6], []))[1].append((int(f[3]), int(f[4])))
n = 0
with open(sys.argv[2], 'w') as w:
    for (c, t), (s, ex) in T.items():
        if (c, t) in bad: continue
        n += 1; ex.sort(); i = 't%d' % n
        w.write(f'{c}\tprep\ttranscript\t{ex[0][0]}\t{ex[-1][1]}\t.\t{s}\t.\tgene_id "g{n}"; transcript_id "{i}";\n')
        for a, b in ex: w.write(f'{c}\tprep\texon\t{a}\t{b}\t.\t{s}\t.\tgene_id "g{n}"; transcript_id "{i}";\n')
print(sys.argv[1], 'kept', n, 'dropped', len(bad), file=sys.stderr)

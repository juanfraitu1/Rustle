"""longest coding sequence per protein-coding gene of CAT v4 as FASTA (spliced, transcript strand); readthrough genes left out"""
import sys
skip = {l.strip() for l in open(sys.argv[2])}; best = {}
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t'); g = f[18]
    if f[17] != 'protein_coding' or f[19] != 'protein_coding' or g in skip: continue
    s, a, b = int(f[1]), int(f[6]), int(f[7]); bl = []
    for z, o in zip(f[10].strip(',').split(','), f[11].strip(',').split(',')):
        x, y = max(a, s + int(o)), min(b, s + int(o) + int(z))
        if y > x: bl.append((x, y))
    n = sum(y - x for x, y in bl)
    if n and n > best.get(g, (0,))[0]: best[g] = (n, f[0], f[5], bl)
import pysam
fa = pysam.FastaFile(sys.argv[3]); T = str.maketrans('ACGTacgt', 'TGCAtgca')
for g, (n, c, st, bl) in best.items():
    q = ''.join(fa.fetch(c, x, y) for x, y in bl)
    print(f'>{g}\n{q if st == "+" else q.translate(T)[::-1]}')

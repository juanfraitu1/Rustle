"""reads.py LIB: every primary read of one library at a Y ampliconic copy -> tab/LIB.reads.tsv.gz + totals; the gene rule is yag_check.py's.   reads.py genes SP: tab/SP.genes.tsv with the twin distance"""
import sys, gzip, json, subprocess, collections, re, pysam
from lib import *
def do_reads(n):
    y, G = genes(n[:3]); b = pysam.AlignmentFile(BAM[n], threads=4); lo, hi = min(g['s'] for g in G.values()) - 1, max(g['e'] for g in G.values()); k = 0
    with gzip.open(f'{O}/tab/{n}.reads.tsv.gz', 'wt') as o:
        for r in b.fetch(y, lo, hi):
            if r.flag & 0x904: continue
            near = {a: g for a, g in G.items() if g['s'] - 1 < r.reference_end and r.reference_start < g['e']}
            if not near: continue
            e, s = [], r.reference_start; p = s
            for op, l in r.cigartuples:
                if op in (0, 2, 7, 8): p += l
                elif op == 3: e.append((s, p)); p += l; s = p
            e.append((s, p)); g = Y.best(near, '-' if r.is_reverse else '+', e)
            if g: k += 1; print(r.query_name, g, G[g]['group'], r.mapping_quality, r.get_tag('NM'), r.query_length, ','.join(f'{a}-{c}' for a, c in e), sep='\t', file=o)
    f = lambda x: int(subprocess.run(['samtools', 'view', '-@8', '-c', '-F', x, BAM[n]], capture_output=True, text=True).stdout)
    # bases of the primary records, for the depth in bases
    json.dump(dict(reads=f('0x900'), mapped=f('0x904'), yag=k), open(f'{O}/tab/{n}.total.json', 'w')); print(n, open(f'{O}/tab/{n}.total.json').read())
def do_genes(sp):
    y, G = genes(sp); fa = pysam.FastaFile(FA(sp)); comp = str.maketrans('ACGTN', 'TGCAN'); q = f'{O}/tab/{sp}.genes.fa'; L = {}
    with open(q, 'w') as o:
        for n, g in G.items():
            s = ''.join(fa.fetch(y, a, b) for a, b in g['ex']).upper(); s = s[::-1].translate(comp) if g['strand'] == '-' else s; L[n] = len(s); print(f'>{n}\n{s}', file=o)
    best = {}
    for l in subprocess.run(['minimap2', '-cx', 'splice:hq', '-uf', '--eqx', '-N', '200', '-p', '0.1', '-G', '400k', '-t', '32', FA(sp) + '.splice.I8G.mmi', q], capture_output=True, text=True, check=True).stdout.splitlines():
        f = l.split('\t'); g = G[f[0]]; s, e = int(f[7]), int(f[8])
        if f[5] == y and s < g['e'] and g['s'] - 1 < e: continue
        d = L[f[0]] - sum(int(x) for x in re.findall(r'(\d+)=', l.split('cg:Z:')[1])); best[f[0]] = min(best.get(f[0], (9**9,)), (d, f[5], s, e))
    with open(f'{O}/tab/{sp}.genes.tsv', 'w') as o:
        print('gene group biotype chrom start end strand exon_bases twin_distance twin'.replace(' ', '\t'), file=o)
        for n, g in sorted(G.items(), key=lambda k: (k[1]['group'], k[1]['s'])):
            t = best.get(n); print(n, g['group'], g.get('biotype'), y, g['s'], g['e'], g['strand'], L[n], min(t[0], L[n]) if t else L[n], f'{t[1]}:{t[2]}-{t[3]}' if t else '.', sep='\t', file=o)
    print(sp, len(G), 'genes, identical twin', sum(1 for t in best.values() if t[0] == 0))
do_genes(sys.argv[2]) if sys.argv[1] == 'genes' else do_reads(sys.argv[1])

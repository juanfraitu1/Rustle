#!/usr/bin/env python3
"""Description after row 2149: the coding-named copies of the HERV-H families on WTC11 that lose their name under
`aligned`. Per copy: introns shared with the named gene, and per exon (5' to 3') gene-exon bases and HERV-H / LTR7 bases.
    read_copies.py SLIM.gff3.gz RM.bed NAME=PREFIX ...   (run from bench/denovo_eval, env as pairscore)"""
import sys, csv, gzip, collections
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', '..', 'bench', 'denovo_eval')); import famtruth as F
gff, rm, *runs = sys.argv[1:]
G = F.load_genes('human'); idx = F.exon_index(G)
tg, tex = {}, collections.defaultdict(list)
for l in gzip.open(gff, 'rt'):
    f = l.rstrip().split('\t')
    if len(f) < 9: continue
    a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
    if f[2] == 'transcript': tg[a['ID']] = a['Parent']
    elif f[2] == 'exon': tex[a['Parent']].append((int(f[3]) - 1, int(f[4])))
gi = collections.defaultdict(set); ge = collections.defaultdict(list)
for t, ex in tex.items():
    ex.sort(); gi[tg[t]] |= {(ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1)}; ge[tg[t]] += ex
H = collections.defaultdict(list)
for l in open(rm):
    f = l.split('\t')
    if f[3].startswith(('HERVH', 'LTR7')): H[f[0]].append((int(f[1]), int(f[2]), f[3]))
ov = lambda s, e, iv: sum(max(0, min(e, b) - max(s, a)) for a, b in F._union([list(x[:2]) for x in iv if x[0] < e and s < x[1]]))
for run in runs:
    s, pre = run.split('=', 1)
    for r in csv.DictReader(open(pre + '.fam.copies.tsv'), delimiter='\t'):
        if r['family_id'] not in ('MCL0', 'MCL1'): continue
        st = r['strand'] if r['strand'] in '+-' else '+'; b = F.blocks(r['exons']); g = F.map_copy(idx, r['chrom'], st, b)
        if not g or G[g]['biotype'] != 'protein_coding': continue
        ci = {(b[i][1], b[i + 1][0]) for i in range(len(b) - 1)}; order = b if st == '+' else b[::-1]
        ex = ' '.join(f"{e - x}:{ov(x, e, ge[g])}g/{ov(x, e, H[r['chrom']])}h" for x, e in order)
        names = sorted({n for x, e in b for a, c, n in H[r['chrom']] if a < e and x < c})
        gs = min(x for x, _ in ge[g]); gE = max(e for _, e in ge[g])
        print(s, r['family_id'], G[g]['name'], f"{r['chrom']}:{r['start']}-{r['end']}{st}", f"gene {gs}-{gE}{G[g]['strand']}", f"reads {r['n_reads']}", f"introns {len(ci & gi[g])}/{len(ci)} of gene's {len(gi[g])}", ex, ','.join(names), sep='\t')

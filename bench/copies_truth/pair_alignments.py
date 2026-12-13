#!/usr/bin/env python3
"""Row 2145: do gene pairs of a classed table align as spliced annotated sequences?

    pair_alignments.py CLASSED.tsv GENOME.fa OUT.tsv      (env as pairscore.py, run from bench/denovo_eval; minimap2 on PATH)

CLASSED.tsv has columns class, gene_a, gene_b (gene NAMES of the scorer's annotation). Sequence of a gene = its annotated
exons joined, on its strand. All against all, `minimap2 -c -x asm20 -N 500 -p 0.05` (pairscore's setting for non-coding
pairs). A pair HOLDS when one record covers >= 0.50 of the shorter sequence; a name with several ids holds by its best id pair."""
import sys, csv, collections, subprocess, tempfile, os
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F
COMP = str.maketrans('ACGTN', 'TGCAN')

def main(classed, genome, out):
    import pysam
    G = F.load_genes('human'); fa = pysam.FastaFile(genome); byname = collections.defaultdict(list)
    for g, r in G.items(): byname[r['name']].append(g)
    R = list(csv.DictReader(open(classed), delimiter='\t')); need = {g for r in R for n in (r['gene_a'], r['gene_b']) for g in byname[n]}
    L = {}
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'g.fa')
        with open(p, 'w') as w:
            for g in sorted(need):
                s = ''.join(fa.fetch(G[g]['chrom'], a, b) for a, b in sorted(G[g]['exons'])).upper()
                if G[g]['strand'] == '-': s = s.translate(COMP)[::-1]
                L[g] = len(s); w.write(f'>{g}\n{s}\n')
        paf = subprocess.run(['minimap2', '-c', '-x', 'asm20', '-N', '500', '-p', '0.05', '-t', '16', p, p], capture_output=True, text=True, check=True).stdout
    best = {}
    for l in paf.splitlines():
        f = l.split('\t')
        if f[0] == f[5]: continue
        ql, tl = int(f[1]), int(f[6]); cov = ((int(f[3]) - int(f[2])) if ql <= tl else (int(f[8]) - int(f[7]))) / min(ql, tl); k = (min(f[0], f[5]), max(f[0], f[5]))
        if k not in best or cov > best[k][0]: best[k] = (cov, int(f[9]) / int(f[10]))
    tot = collections.Counter(); hold = collections.Counter(); idn = collections.defaultdict(list)
    with open(out, 'w') as w:
        w.write('class\tgene_a\tgene_b\tcoverage_shorter\tidentity\tholds\n')
        for r in R:
            c, i = max((best.get((min(x, y), max(x, y)), (0.0, 0.0)) for x in byname[r['gene_a']] for y in byname[r['gene_b']]), default=(0.0, 0.0))
            h = c >= 0.5; tot[r['class']] += 1; hold[r['class']] += h
            if h: idn[r['class']].append(i)
            w.write(f"{r['class']}\t{r['gene_a']}\t{r['gene_b']}\t{c:.3f}\t{i:.3f}\t{'yes' if h else 'no'}\n")
    for c in sorted(tot): v = sorted(idn[c]); print(f'{hold[c]:3d} of {tot[c]:3d} hold  median identity {v[len(v) // 2] if v else float("nan"):.3f}  {c}')

if __name__ == '__main__': main(*sys.argv[1:])

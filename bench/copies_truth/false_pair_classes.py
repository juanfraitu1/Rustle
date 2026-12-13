#!/usr/bin/env python3
"""Every false pair of the family stage in one named class (goal of 2026-12-05, steps 3 and 4).

    false_pair_classes.py GENOME.fa RM.bed OUT_PREFIX NAME=FAM.copies.tsv ...   (env as pairscore.py, from bench/denovo_eval)

Pairs as pairscore.py: distinct protein-coding gene pairs sharing a family, same-symbol pairs set aside, true = Compara
paralogues at the default level. A false pair gets the FIRST class that applies:
  1 repeat family            its family is set aside by repeat_families.py (row 2144's rule: >= 3 members, >= 1/3 repeat-made)
  2 stranger partner gene    one gene is a partner gene (>= 2 false pairs, no true pair, in a family with true pairs) and
                             none of that gene's false pairs is related
  3 related partner gene     as 2, some of them related
  4 real paralogue outside the truth level   related (Compara at any level / HGNC group) or the annotated spliced
                             sequences align over >= 0.50 of the shorter (row 2145's measure), or one gene on X and Y
  5 shared segment           some alignment between the annotated spliced sequences, under 0.50 of the shorter
  6 unrelated                none of the above
`related` is pairscore's own notion. OUT.pairs.tsv lists every false pair; OUT.table.tsv the counts per sample."""
import sys, os, csv, collections, itertools, subprocess, tempfile
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'denovo_eval')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)))); import famtruth as F, repeat_families as RF
COMP = str.maketrans('ACGTN', 'TGCAN')
CLASSES = ['repeat family', 'stranger partner gene', 'related partner gene', 'real paralogue outside the truth level', 'shared segment', 'unrelated']

def main(genome, rmbed, out, *runs):
    import pysam
    G = F.load_genes('human'); idx = F.exon_index(G)
    truth, universe = F.truth_pairs(G, F.PARALOGS, F.levels('simiiformes')); truth = {tuple(sorted(p)) for p in truth}
    anyp = set()
    for r in csv.reader(F._open(F.PARALOGS), delimiter='\t'):
        if len(r) >= 2 and not r[0].startswith('Gene') and r[0] and r[1]: x, y = r[0].split('.')[0], r[1].split('.')[0]; anyp.add((min(x, y), max(x, y)))
    groups = collections.defaultdict(set)
    for r in csv.DictReader(open(os.environ['DENOVO_HGNC']), delimiter='\t'):
        for k in r['gene_group_id'].split('|'):
            if k and r['ensembl_gene_id']: groups[r['ensembl_gene_id']].add(k)
    ens = lambda g: {e.split('.')[0] for e in G[g]['ens']}
    related = lambda x, y: any((min(p, q), max(p, q)) in anyp or groups[p] & groups[q] for p in ens(x) for q in ens(y))
    S = {}
    for run in runs:
        name, path = run.split('=', 1); pre = f'{out}.{name}'; RF.main(path, rmbed, pre, 0.333, 3)
        kept = {l.split('\t')[0] for l in open(pre + '.copies.tsv')}; fam = collections.defaultdict(set)
        for r in csv.DictReader(open(path), delimiter='\t'):
            g = F.map_copy(idx, r['chrom'], r['strand'] if r['strand'] in '+-' else '+', F.blocks(r['exons']))
            if g and G[g]['biotype'] == 'protein_coding' and g in universe: fam[r['family_id']].add(g)
        S[name] = (fam, kept)
    false = {}                                                    # (sample, x, y) -> [repeat?, partner kind]
    for name, (fam, kept) in S.items():
        seen = set(); T = set()
        for f, gs in fam.items():
            pr = [(x, y) for x, y in itertools.combinations(sorted(gs), 2) if G[x]['name'] != G[y]['name']]
            t = collections.Counter(g for p in pr if p in truth for g in p); fl = collections.defaultdict(list)
            for x, y in pr:
                if (x, y) not in truth: fl[x].append(y); fl[y].append(x)
                else: T.add((x, y))
            partner = {g: ('related' if any(related(g, o) for o in fl[g]) else 'stranger') for g in fl if len(fl[g]) >= 2 and not t[g]} if t else {}
            for x, y in pr:
                if (x, y) in truth: continue
                k = false.setdefault((name, x, y), [False, None]); k[0] |= f not in kept
                for g in (x, y):
                    if g in partner and k[1] != 'stranger': k[1] = partner[g]
        S[name] = (fam, kept, T)
    need = sorted({g for (_, x, y) in false for g in (x, y)}); best = {}
    fa = pysam.FastaFile(genome)
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'g.fa')
        with open(p, 'w') as w:
            for g in need:
                s = ''.join(fa.fetch(G[g]['chrom'], a, b) for a, b in sorted(G[g]['exons'])).upper()
                w.write(f">{g}\n{s.translate(COMP)[::-1] if G[g]['strand'] == '-' else s}\n")
        for l in subprocess.run(['minimap2', '-c', '-x', 'asm20', '-N', '500', '-p', '0.05', '-t', '16', p, p], capture_output=True, text=True, check=True).stdout.splitlines():
            f = l.split('\t')
            if f[0] == f[5]: continue
            ql, tl = int(f[1]), int(f[6]); cov = ((int(f[3]) - int(f[2])) if ql <= tl else (int(f[8]) - int(f[7]))) / min(ql, tl); k = (min(f[0], f[5]), max(f[0], f[5]))
            if cov > best.get(k, 0): best[k] = cov
    tab = collections.defaultdict(collections.Counter); rel = collections.Counter()
    with open(out + '.pairs.tsv', 'w') as w:
        w.write('sample\tclass\tgene_a\tgene_b\trelated\tcoverage_shorter\n')
        for (name, x, y), (rep, part) in sorted(false.items(), key=lambda kv: (kv[0][0], G[kv[0][1]]['name'])):
            r = related(x, y); c = best.get((min(x, y), max(x, y)), 0.0); xy = {G[x]['chrom'], G[y]['chrom']} == {'chrX', 'chrY'}
            k = CLASSES[0] if rep else CLASSES[1] if part == 'stranger' else CLASSES[2] if part == 'related' else CLASSES[3] if (r or c >= 0.5 or xy) else CLASSES[4] if c > 0 else CLASSES[5]
            tab[name][k] += 1; rel[name] += r
            w.write(f"{name}\t{k}\t{G[x]['name']}\t{G[y]['name']}\t{'yes' if r else 'no'}\t{c:.3f}\n")
    names = [r.split('=', 1)[0] for r in runs]
    with open(out + '.table.tsv', 'w') as w:
        w.write('class\t' + '\t'.join(names) + '\n')
        for k in CLASSES: w.write(k + '\t' + '\t'.join(str(tab[n][k]) for n in names) + '\n')
        w.write('false pairs\t' + '\t'.join(str(sum(tab[n].values())) for n in names) + '\n')
        w.write('true pairs\t' + '\t'.join(str(len(S[n][2])) for n in names) + '\n')
        P = lambda t, f: f'{t / (t + f):.3f}'
        w.write('precision, default level\t' + '\t'.join(P(len(S[n][2]), sum(tab[n].values())) for n in names) + '\n')
        w.write('precision, related pairs counted as true\t' + '\t'.join(P(len(S[n][2]) + rel[n], sum(tab[n].values()) - rel[n]) for n in names) + '\n')
        w.write('false pairs left after related\t' + '\t'.join(f"{sum(tab[n].values()) - rel[n]}" for n in names) + '\n')
    print(open(out + '.table.tsv').read())

if __name__ == '__main__': main(*sys.argv[1:])

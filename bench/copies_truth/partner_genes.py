#!/usr/bin/env python3
"""Named list of the partner genes behind the family stage's false pairs (description, 2026-12-05).

    partner_genes.py OUT.tsv NAME=FAM.copies.tsv [NAME=FAM.copies.tsv ...]     (env as pairscore.py, run from bench/denovo_eval)

Pairs = protein-coding gene pairs of one family, same-symbol pairs set aside, true = Compara paralogues at the default
level (as pairscore.py). A PARTNER GENE of a family = a gene in at least MIN_FALSE false pairs and in NO true pair of that
family, while the family has true pairs among its other genes. `related` = false pairs of the gene that are Compara
paralogues at any level or share an HGNC group (older relatives, not strangers)."""
import sys, os, csv, collections, itertools
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F
MIN_FALSE = 2

def main(out, *runs):
    G = F.load_genes('human'); idx = F.exon_index(G)
    truth, universe = F.truth_pairs(G, F.PARALOGS, F.levels('simiiformes')); truth = {tuple(sorted(p)) for p in truth}
    anyp = set()
    for r in csv.reader(F._open(F.PARALOGS), delimiter='\t'):
        if len(r) >= 2 and not r[0].startswith('Gene') and r[0] and r[1]: x, y = r[0].split('.')[0], r[1].split('.')[0]; anyp.add((min(x, y), max(x, y)))
    groups = collections.defaultdict(set)
    if os.environ.get('DENOVO_HGNC'):
        for r in csv.DictReader(open(os.environ['DENOVO_HGNC']), delimiter='\t'):
            for k in r['gene_group_id'].split('|'):
                if k and r['ensembl_gene_id']: groups[r['ensembl_gene_id']].add(k)
    ens = lambda g: {e.split('.')[0] for e in G[g]['ens']}
    related = lambda x, y: any((min(p, q), max(p, q)) in anyp or groups[p] & groups[q] for p in ens(x) for q in ens(y))
    with open(out, 'w') as w:
        w.write('sample\tfamily\tpartner_gene\tfalse_pairs\tof_them_related\tfamily_genes\tfamily_true_pairs\tfamily_false_pairs\tfamily_named_after\n')
        for run in runs:
            name, path = run.split('=', 1); fam = collections.defaultdict(set)
            for r in csv.DictReader(open(path), delimiter='\t'):
                g = F.map_copy(idx, r['chrom'], r['strand'] if r['strand'] in '+-' else '+', F.blocks(r['exons']))
                if g and G[g]['biotype'] == 'protein_coding' and g in universe: fam[r['family_id']].add(g)
            tot = collections.Counter(); rows = []
            for f, gs in fam.items():
                t = collections.Counter(); fl = collections.defaultdict(list); T = Fa = 0
                for x, y in itertools.combinations(sorted(gs), 2):
                    if G[x]['name'] == G[y]['name']: continue
                    if (x, y) in truth: T += 1; t[x] += 1; t[y] += 1
                    else: Fa += 1; fl[x].append(y); fl[y].append(x)
                tot['false'] += Fa; tot['true'] += T
                if not T:
                    tot['false in families without a true pair'] += Fa; tot['of them related'] += sum(related(x, y) for x in fl for y in fl[x] if x < y); continue
                partners = [g for g in fl if len(fl[g]) >= MIN_FALSE and not t[g]]
                tot['false on a partner gene'] += sum(1 for x, y in itertools.combinations(sorted(gs), 2) if G[x]['name'] != G[y]['name'] and (x, y) not in truth and (x in partners or y in partners))
                core = G[max((g for g in gs if t[g]), key=lambda g: (t[g], G[g]['name']))]['name']   # the member in most true pairs
                for g in partners: rows.append((name, f, G[g]['name'], len(fl[g]), sum(related(g, o) for o in fl[g]), len(gs), T, Fa, core))
            for r in sorted(rows, key=lambda r: -r[3]): w.write('\t'.join(map(str, r)) + '\n')
            print(f"{name}: true {tot['true']}, false {tot['false']}; false on a partner gene {tot['false on a partner gene']}; in families without any true pair {tot['false in families without a true pair']} (related {tot['of them related']}); partner genes {len(rows)}: " + ', '.join(f'{r[2]} in {r[8]} ({r[3]}, related {r[4]})' for r in sorted(rows, key=lambda r: -r[3])[:8]))

if __name__ == '__main__': main(*sys.argv[1:])

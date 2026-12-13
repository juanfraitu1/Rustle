#!/usr/bin/env python3
"""Row 2141: do the stage's false pairs sit on members the hierarchy labels as fusion loci?

    fusion_label_pairs.py FAM.copies.tsv HIERARCHY.members.tsv        (env as pairscore.py, run from bench/denovo_eval)

A copy row is matched to a hierarchy member by chrom:(locus_start + 1)-locus_end. A gene is LABELLED when any of its copy
rows in the family is a member with fusion_kind fusion or foreign_only. Pairs = protein-coding gene pairs of one family,
same-symbol pairs set aside, true = Compara paralogues at the default level (as pairscore.py). Also prints N1 of row 2140."""
import sys, csv, collections, itertools
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F

def main(copies, members):
    H = {r['member']: r for r in csv.DictReader(open(members), delimiter='\t')}
    sp = [r for r in H.values() if int(r['n_exons']) >= 2]
    print(f"N1 spliced members with >= 2 duplicons: {sum(len(set(r['duplicon_string'].split(','))) >= 2 for r in sp if r['duplicon_string'] != '-')} of {len(sp)}")
    G = F.load_genes('human'); idx = F.exon_index(G)
    truth, universe = F.truth_pairs(G, F.PARALOGS, F.levels('simiiformes')); truth = {tuple(sorted(p)) for p in truth}
    fam = collections.defaultdict(lambda: collections.defaultdict(set)); nomatch = 0
    for r in csv.DictReader(open(copies), delimiter='\t'):
        g = F.map_copy(idx, r['chrom'], r['strand'] if r['strand'] in '+-' else '+', F.blocks(r['exons']))
        if not g: continue
        m = H.get(f"{r['chrom']}:{int(r['locus_start']) + 1}-{r['locus_end']}")
        if m is None: nomatch += 1
        fam[r['family_id']][g].add(m['fusion_kind'] if m else '-')
    c = collections.Counter(); names = collections.Counter()
    for f, gs in fam.items():
        cod = sorted(g for g in gs if G[g]['biotype'] == 'protein_coding' and g in universe)
        for x, y in itertools.combinations(cod, 2):
            if G[x]['name'] == G[y]['name']: continue
            t = 'true' if (x, y) in truth else 'false'; kinds = (gs[x] | gs[y]) & {'fusion', 'foreign_only'}
            c[t] += 1; c[t, 'labelled'] += bool(kinds)
            for k in kinds: c[t, k] += 1
            if t == 'false':
                for g in (x, y):
                    if gs[g] & {'fusion', 'foreign_only'}: names[G[g]['name']] += 1
    T, Fa = c['true'], c['false']; tl, fl = c['true', 'labelled'], c['false', 'labelled']
    print(f'copy rows of mapped genes without a hierarchy member: {nomatch}')
    print(f'pairs true {T} false {Fa}; precision {T / (T + Fa):.3f}')
    print(f'L1 false pairs with a labelled member: {fl} of {Fa} = {fl / max(1, Fa):.3f}   (fusion {c["false", "fusion"]}, foreign_only {c["false", "foreign_only"]})')
    print(f'L2 true pairs with a labelled member:  {tl} of {T} = {tl / max(1, T):.3f}   (fusion {c["true", "fusion"]}, foreign_only {c["true", "foreign_only"]})')
    p2 = (T - tl) / max(1, T - tl + Fa - fl); print(f'L3 precision without labelled members: {p2:.3f} ({p2 - T / (T + Fa):+.3f}); pairs left {T - tl + Fa - fl}')
    print('labelled genes in most false pairs:', names.most_common(10))
    for n in ('PKD1', 'USP6', 'GCC2', 'NOTCH2', 'MTPAP'):
        ks = [gs[g] for gs in fam.values() for g in gs if G[g]['name'] == n]
        print(f'  {n}:', 'not in a family' if not ks else sorted(set().union(*ks)))

if __name__ == '__main__': main(*sys.argv[1:])

#!/usr/bin/env python3
"""Row 2149: would naming a family copy by the gene under its JOINING ALIGNMENT change the pair score?

    aligned_naming.py OUT.tsv NAME=STAGE_PREFIX ...        (env as pairscore.py, run from bench/denovo_eval)

pairscore names a copy by `famtruth.map_copy`: the gene sharing most exon bases with the copy, a protein-coding gene
first. Variants measured here, the pair rules otherwise as pairscore (coding genes of the truth universe, same-symbol
pairs set aside, default level):
  base        map_copy on the copy's exons                                         (must equal pairscore)
  aligned     map_copy on the copy's exons cut to the part of its locus that aligns to other members of its family
  aligned_max as aligned, but the gene with most shared bases whatever its biotype (no coding-first)
A copy whose locus has no alignment to a family member in the stage's PAF, or under 50 exon bases in it, keeps base."""
import sys, csv, collections, itertools, bisect
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F

def cut(blocks, ivs): return [(max(a, x), min(b, y)) for a, b in blocks for x, y in ivs if x < b and a < y]

def most(idx, chrom, strand, exons):                             # map_copy without the coding-first rule
    if (chrom, strand) not in idx: return None
    v, st, m = idx[(chrom, strand)]; share = collections.Counter()
    for s, e in exons:
        i = bisect.bisect_left(st, s - m)
        while i < len(v) and v[i][0] < e:
            a, b, g = v[i]
            if b > s: share[g] += min(b, e) - max(a, s)
            i += 1
    return max(share, key=lambda g: (share[g], g)) if share else None

def joins(pre, rows):                                            # -> per copy its PAF node; node -> intervals aligned to members of its family
    pafp = next(x.split('\t')[1].strip() for x in open(pre + '.fam.params.tsv') if x.startswith('paf\t')); nodes = collections.defaultdict(set); recs = []
    for l in open(pafp):
        f = l.split('\t', 9); recs.append((f[0], int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8])))
        for n in (f[0], f[5]): nodes[n.split(':')[0]].add((int(n.split(':')[1].split('-')[0]) - 1, int(n.split('-')[1]), n))
    def loc(r):
        a, b = int(r['locus_start']), int(r['locus_end']); c = [(min(b, y) - max(a, x), n) for x, y, n in nodes[r['chrom']] if x < b and a < y]
        return max(c)[1] if c else None
    node = [loc(r) for r in rows]; famof = collections.defaultdict(set)
    for r, n in zip(rows, node): famof[n].add(r['family_id'])
    al = collections.defaultdict(list)
    for q, qs, qe, t, ts, te in recs:
        if famof[q] & famof[t]:
            al[q].append((int(q.split(':')[1].split('-')[0]) - 1 + qs, int(q.split(':')[1].split('-')[0]) - 1 + qe)); al[t].append((int(t.split(':')[1].split('-')[0]) - 1 + ts, int(t.split(':')[1].split('-')[0]) - 1 + te))
    return node, al

def main(out, *runs):
    G = F.load_genes('human'); idx = F.exon_index(G); truth, universe = F.truth_pairs(G, F.PARALOGS, F.levels('simiiformes')); truth = {tuple(sorted(p)) for p in truth}
    with open(out, 'w') as w, open(out[:-4] + '.changes.tsv', 'w') as d:
        d.write('sample\tvariant\tchange\tfamily\tgene_a\tgene_b\trenamed_copies\n')
        w.write('sample\tvariant\ttrue_pairs\tfalse_pairs\tprecision\ttrue_lost\ttrue_gained\tfalse_removed\tfalse_added\tcopies_renamed\n')
        for run in runs:
            s, pre = run.split('=', 1); rows = list(csv.DictReader(open(pre + '.fam.copies.tsv'), delimiter='\t'))
            node, al = joins(pre, rows)
            res = {}
            for var in ('base', 'aligned', 'aligned_max'):
                fam = collections.defaultdict(set); ren = 0; why = collections.defaultdict(list)
                for r, n in zip(rows, node):
                    st = r['strand'] if r['strand'] in '+-' else '+'; b = F.blocks(r['exons']); g0 = F.map_copy(idx, r['chrom'], st, b); g = g0
                    if var != 'base' and n in al:
                        c = cut(b, al[n])
                        if sum(y - x for x, y in set(c)) >= 50: g = (F.map_copy if var == 'aligned' else most)(idx, r['chrom'], st, sorted(set(c)))
                    ren += g != g0
                    if g != g0: why[r['family_id']].append(f"{r['chrom']}:{r['locus_start']}-{r['locus_end']} {G[g0]['name'] if g0 else '-'}>{G[g]['name'] if g else '-'}")
                    if g and G[g]['biotype'] == 'protein_coding' and g in universe: fam[r['family_id']].add(g)
                pf = {(x, y): k for k, gs in fam.items() for x, y in itertools.combinations(sorted(gs), 2) if G[x]['name'] != G[y]['name']}; pr = set(pf); res[var + 'f'] = pf
                res[var] = (pr & truth, pr - truth, ren); T, Fp, _ = res[var]; T0, F0, _ = res['base']
                w.write(f"{s}\t{var}\t{len(T)}\t{len(Fp)}\t{len(T) / max(1, len(T) + len(Fp)):.3f}\t{len(T0 - T)}\t{len(T - T0)}\t{len(F0 - Fp)}\t{len(Fp - F0)}\t{ren}\n")
                for ch, ps, v in (('true_lost', T0 - T, 'base'), ('true_gained', T - T0, var), ('false_removed', F0 - Fp, 'base'), ('false_added', Fp - F0, var)):
                    for x, y in sorted(ps): d.write(f"{s}\t{var}\t{ch}\t{res[v + 'f'][(x, y)]}\t{G[x]['name']}\t{G[y]['name']}\t{'; '.join(why[res[v + 'f'][(x, y)]])}\n")
    print(open(out).read())

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: assert cut([(0, 10), (20, 30)], [(5, 25)]) == [(5, 10), (20, 25)]; print('selftest ok')
    else: main(*sys.argv[1:])

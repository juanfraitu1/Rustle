# description: for each stranger partner gene, the alignments that join its locus to the family (read by hand afterwards)
import sys, os, csv, collections, re
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', '..', 'bench', 'denovo_eval')); import famtruth as F
G = F.load_genes('human'); idx = F.exon_index(G); byname = collections.defaultdict(list)
for g, r in G.items(): byname[r['name']].append(g)
SD = collections.defaultdict(list)
for l in open('/home/hpc/v138da/v138da13/data/chm13/chm13v2.0.fa.sedef.bed'):
    f = l.split('\t')
    if f[1].isdigit(): SD[f[0]].append((int(f[1]), int(f[2]), f[3], int(f[4]), int(f[5])))
part = sys.argv[1]; runs = dict(a.split('=', 1) for a in sys.argv[2:])
want = collections.defaultdict(set)
for r in csv.DictReader(open(part), delimiter='\t'):
    if r['of_them_related'] == '0' and r['sample'] in runs: want[r['sample']].add((r['family'], r['partner_gene']))
for s, pre in runs.items():
    rows = list(csv.DictReader(open(pre + '.fam.copies.tsv'), delimiter='\t')); pafp = next(x.split('\t')[1].strip() for x in open(pre + '.fam.params.tsv') if x.startswith('paf\t'))
    nodes = collections.defaultdict(set)
    for l in open(pafp):
        f = l.split('\t', 6)
        for n in (f[0], f[5]): nodes[n.split(':')[0]].add((int(n.split(':')[1].split('-')[0]) - 1, int(n.split('-')[1]), n))
    def loc(r):                                                   # a copy's locus -> the PAF node it lies in (split loci keep the whole node)
        a, b = int(r['locus_start']), int(r['locus_end']); c = [(min(b, y) - max(a, x), n) for x, y, n in nodes[r['chrom']] if x < b and a < y]
        return max(c)[1] if c else f"{r['chrom']}:{a + 1}-{b}"
    gene = {}; lg = collections.defaultdict(set); fam = collections.defaultdict(set)
    for r in rows:
        g = F.map_copy(idx, r['chrom'], r['strand'] if r['strand'] in '+-' else '+', F.blocks(r['exons'])); n = G[g]['name'] if g else '?'
        lg[loc(r)].add(n); fam[r['family_id']].add(loc(r))
    paf = collections.defaultdict(list); need = {l for f, _ in want[s] for l in fam[f]}
    for l in open(pafp):
        f = l.split('\t', 12)
        if f[0] in need and f[5] in need:
            paf[f[0]].append((f[5], int(f[2]), int(f[3]), int(f[9]), int(f[10]))); paf[f[5]].append((f[0], int(f[7]), int(f[8]), int(f[9]), int(f[10])))
    for f, name in sorted(want[s], key=lambda x: x[1]):
        for L in sorted(l for l in fam[f] if name in lg[l]):
            c, se = L.split(':'); a0, b0 = map(int, se.split('-')); a0 -= 1; g = max((x for x in byname[name] if G[x]['chrom'] == c), key=lambda x: sum(max(0, min(e2, b0) - max(e1, a0)) for e1, e2 in G[x]['exons']))   # the annotated copy under this locus
            ex = sorted(G[g]['exons'], reverse=G[g]['strand'] == '-'); ga, gb = min(a for a, _ in ex), max(b for _, b in ex)
            recs = [(o, a0 + qs, a0 + qe, m, n) for o, qs, qe, m, n in paf[L] if o in fam[f] and name not in lg[o]]   # not another locus of the gene itself
            print(f"\n## {s} {f} {name}  locus {L} ({b0 - a0} bp; other genes in the locus: {', '.join(sorted(lg[L] - {name})) or '-'})  gene {c}:{ga}-{gb} {G[g]['strand']} {len(ex)} exons, biotype {G[g]['biotype']}")
            mem = collections.Counter(n for l in fam[f] for n in lg[l]); print('   family:', len(fam[f]), 'loci;', ', '.join(f'{n} x{k}' if k > 1 else n for n, k in mem.most_common(14)))
            if not recs: print('   NO direct alignment to a family member in the gated PAF'); continue
            cov = sorted({(x, y) for _, x, y, _, _ in recs}); u = []
            for x, y in cov:
                if u and x <= u[-1][1]: u[-1][1] = max(u[-1][1], y)
                else: u.append([x, y])
            hit = [i + 1 for i, (x, y) in enumerate(ex) if any(p < y and x < q for p, q in u)]
            print(f"   joined to {len({o for o, *_ in recs})} members; aligned part of the locus {sum(y - x for x, y in u)} bp in {len(u)} pieces: {', '.join(f'{c}:{x}-{y}' for x, y in u[:4])}; annotated exons of {name} touched: {(str(hit[0]) + '-' + str(hit[-1]) + ' (' + str(len(hit)) + ')') if hit else 'none'} of {len(ex)}")
            b3 = max(recs, key=lambda r: r[3])
            if os.environ.get('WHY_TSV'): open(os.environ['WHY_TSV'], 'a').write('\t'.join([s, name, c, ','.join(f'{x}-{y}' for x, y in u), ','.join(f'{x}-{y}' for x, y in sorted(G[g]['exons'])), ';'.join(sorted(l for l in fam[f] if name not in lg[l])), f'{b3[3] / b3[4]:.3f}']) + '\n')
            for o, x, y, m, n in sorted(recs, key=lambda r: -r[3])[:3]: print(f"     best: {','.join(sorted(lg[o]))} {o}  {y - x} bp at {c}:{x}-{y}  identity {m / n:.3f}")
            sd = [(x, y, c2, p, q) for x, y, c2, p, q in SD[c] if x < b0 and a0 < y]; inf = sum(any(l.split(':')[0] == c2 and int(l.split(':')[1].split('-')[0]) < q and p < int(l.split('-')[1]) for l in fam[f]) for _, _, c2, p, q in sd)
            print(f"   SD records on the locus: {len(sd)}; mates inside a family member: {inf}")
            ps = sorted(G[x]['name'] for n2 in byname for x in byname[n2] if re.fullmatch(re.escape(name) + r'(P\d*|L\d*|P\d+-.*)', n2)); print(f"   annotated look-alike names: {', '.join(sorted(set(ps))) or '-'}; in this family: {', '.join(sorted(set(ps) & set(mem))) or '-'}")

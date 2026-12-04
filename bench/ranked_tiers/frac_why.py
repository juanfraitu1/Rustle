"""Why does a sample tie many genes into one locus? Runs frac_judge.py, then describes the loci and their links."""
import sys, statistics as st
exec(open(__file__.replace('frac_why', 'frac_judge')).read())
print('\n---- why')
plain = lambda g: g is not None and '.fus' not in g
comp = collections.defaultdict(list)
for k in ids: comp[find(k)].append(k)
cg = {r: {T[k]['gene'] for k in m if T[k]['rule'] is None and plain(T[k]['gene'])} for r, m in comp.items()}
multi = [r for r in comp if len(cg[r]) >= 2]
print(f'loci (intron-sharing components): {len(comp)}; holding >= 2 final genes: {len(multi)} = {len(multi)/len(comp):.3f}, with {sum(len(comp[r]) for r in multi)/len(ids):.3f} of all chains')
print('  final genes per such locus:', dict(sorted(collections.Counter(min(len(cg[r]), 10) for r in multi).items())), '(10 = 10 or more)')
X = collections.Counter(find(x[0]) for x in rows if x[2])
tot = sum(X.values()); top = X.most_common()
print(f'cross-gene drops sit in {len(X)} loci; top 1 / 10 / 100 loci hold {top[0][1]/tot:.3f} / {sum(c for _, c in top[:10])/tot:.3f} / {sum(c for _, c in top[:100])/tot:.3f}')
for r, c in top[:6]:
    m = comp[r]; lo = min(T[k]['ex'][0][0] for k in m); hi = max(T[k]['ex'][-1][1] for k in m)
    refg = set().union(*(ref_genes(T[k]) for k in m))
    print(f"  {T[r]['c']}:{lo}-{hi} ({(hi-lo)/1e6:.2f} Mb) chains {len(m)}, final genes {len(cg[r])}, RefSeq genes {len(refg)}, best reads {T[best[r]]['reads']}, cross-gene drops {c}")
# the links: chains whose introns belong to >= 2 plain final genes
def linked(t):
    s = set()
    for i in t['intr']: s.update(g for g in intr_gene.get((t['c'], i), ()) if plain(g))
    return s
L = [k for r in multi for k in comp[r] if len(linked(T[k])) >= 2]
fate = collections.Counter(T[k]['rule'] or ('kept .fus' if '.fus' in T[k]['gene'] else 'kept') for k in L)
print(f'link chains (introns of >= 2 final genes): {len(L)}; fate: {dict(fate.most_common())}')
rd = sorted(T[k]['reads'] for k in L)
if L: print(f'  reads of a link chain: median {st.median(rd)}, 2 reads {sum(x == 2 for x in rd)/len(rd):.2f}, >= 10 reads {sum(x >= 10 for x in rd)/len(rd):.2f}')
mx = lambda k: max(a - d for d, a in T[k]['intr'])
big = lambda S, n: sum(mx(k) >= n for k in S) / max(1, len(S))
print(f'  longest intron >= 100 kb: links {big(L, 1e5):.3f}, all chains {big(ids, 1e5):.3f}; >= 1 Mb: links {big(L, 1e6):.3f}, all chains {big(ids, 1e6):.4f}')
rl = [len(ref_genes(T[k])) for k in L]
if L: print(f'  link chains with introns of 0 / 1 / 2 / 3+ RefSeq genes: {[round(sum((x if x < 3 else 3) == q for x in rl)/len(rl), 3) for q in range(4)]}')
print(f"  link chains whose strand differs from their locus's best chain: {sum(T[k]['s'] != T[best[find(k)]]['s'] for k in L if find(k) in best)/max(1,len(L)):.3f}")
print(f'reads per kept chain: median {st.median(T[k]["reads"] for k in kept)}; total reads on kept chains {sum(T[k]["reads"] for k in kept)}; chains at the polish {len(ids)}')
for r, c in top[:4]:
    names = collections.Counter(g for k in comp[r] for g in ref_genes(T[k]))
    piece = collections.Counter(T[k]['gene'] for k in comp[r] if T[k]['rule'] is None)
    print('  top locus RefSeq genes:', dict(names.most_common(4)), '| kept chains per final gene:', sorted(piece.values(), reverse=True)[:5])

"""Step 0, descriptive: annotated genes split into several final gene ids, and what joins their pieces.
Reuses frac_judge.py (loci before the polish, final genes after the regrouping, RefSeq introns)."""
import sys, itertools
exec(open(__file__.replace('split_genes', 'frac_judge')).read().split("rel = collections.Counter()")[0])
plain = lambda g: '.fus' not in g
# each kept chain -> its one RefSeq gene (chains with introns of 0 or >= 2 genes are left out)
piece_ref = collections.defaultdict(collections.Counter); ref_pieces = collections.defaultdict(set); comp_of = {}
for k in kept:
    t = T[k]
    if not plain(t['gene']): continue
    comp_of.setdefault(t['gene'], find(k))
    rg = ref_genes(t)
    if len(rg) == 1:
        g = next(iter(rg)); piece_ref[t['gene']][g] += 1; ref_pieces[g].add(t['gene'])
label = {p: c.most_common(1)[0][0] for p, c in piece_ref.items() if len(c) == 1}   # final genes holding one RefSeq gene only
split = {g: ps for g, ps in ref_pieces.items() if len(ps) >= 2}
one_locus = sum(len({comp_of[p] for p in ps}) == 1 for ps in split.values())
merged = sum(len(c) >= 2 for c in piece_ref.values())
print(f'RefSeq genes with kept chains: {len(ref_pieces)}; split over >= 2 final genes: {len(split)} = {len(split)/len(ref_pieces):.3f} '
      f'(pieces were ONE locus before the polish: {one_locus}); final genes holding >= 2 RefSeq genes: {merged} of {len(piece_ref)}')
# pairs of final genes inside one pre-polish locus, with the dropped chains that link them directly
gb = collections.Counter()
for k in kept: gb[T[k]['gene']] = max(gb[T[k]['gene']], T[k]['reads'])
pairs = collections.defaultdict(lambda: [0, 0, 0, set()])   # n links, max reads, sum reads, rules
for k in ids:
    t = T[k]
    if t['rule'] is None: continue
    s = sorted({g for i in t['intr'] for g in intr_gene.get((t['c'], i), ()) if plain(g)})
    for a, b in itertools.combinations(s, 2):
        p = pairs[(a, b)]; p[0] += 1; p[1] = max(p[1], t['reads']); p[2] += t['reads']; p[3].add(t['rule'])
kind = lambda a, b: 'same gene' if a in label and b in label and label[a] == label[b] else 'different genes' if a in label and b in label else 'unlabelled'
print(f'pairs of final genes joined directly by a dropped chain: {len(pairs)}:', dict(collections.Counter(kind(a, b) for a, b in pairs)))
print('  rule A = join the pair (undo the split) when ...            same gene   different genes   (wanted: left high, right 0)')
tests = [('any dropped link', lambda p, m: True), ('>= 2 link chains', lambda p, m: p[0] >= 2), ('>= 5 link chains', lambda p, m: p[0] >= 5),
         ('best link >= 5 reads', lambda p, m: p[1] >= 5), ('link reads >= 10% of the weaker gene', lambda p, m: p[2] >= 0.1 * m),
         ('link reads >= 50% of the weaker gene', lambda p, m: p[2] >= 0.5 * m), ('link reads >= the weaker gene', lambda p, m: p[2] >= m),
         ('a link dropped as a sub-chain', lambda p, m: 'ism' in p[3])]
for name, f in tests:
    c = collections.Counter(kind(a, b) for (a, b), p in pairs.items() if f(p, min(gb[a], gb[b])))
    print(f"    {name:40s} {c['same gene']:8d} {c['different genes']:14d}")

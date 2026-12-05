# description: how strictly do the levels of the October hierarchy nest? (docs/hierarchy_results/ours.hierarchy.members.tsv)
import sys, csv, collections, itertools
R = list(csv.DictReader(open(sys.argv[1]), delimiter='\t')); n = len(R)
sp = lambda s: [] if s in ('-', '') else s.split(',')
dup = [list(dict.fromkeys(sp(r['duplicon_string']))) for r in R]; fam = [r['family'] for r in R]; sf = [r['superfamily'] for r in R]
blk = [sp(r['sd_blocks']) for r in R]
print('members', n, 'families', len(set(fam)), 'superfamilies', len(set(sf)))
k = sorted(len(d) for d in dup); print('A duplicons per member: none', k.count(0), 'one', k.count(1), 'two or more', sum(x >= 2 for x in k), 'median', k[n // 2], 'max', k[-1])
df = collections.defaultdict(set); dm = collections.defaultdict(set)
for i, d in enumerate(dup):
    for x in d: df[x].add(fam[i]); dm[x].add(i)
c = collections.Counter(min(len(v), 3) for v in df.values()); print('B duplicons seen in 1 / 2 / >=3 families:', c[1], c[2], c[3], 'of', len(df))
multi = [x for x, v in dm.items() if len(v) >= 2]; print('  duplicons carried by >= 2 members:', len(multi), '; of them inside one family:', sum(len(df[x]) == 1 for x in multi))
fb = collections.defaultdict(set); bf = collections.defaultdict(set)
for i, b in enumerate(blk):
    for x in b: fb[fam[i]].add(x); bf[x].add(fam[i])
c = collections.Counter(min(len(v), 3) for v in fb.values()); print('C families in 1 / 2 / >=3 SD blocks:', c[1], c[2], c[3], '; in none', len(set(fam)) - len(fb))
c = collections.Counter(min(len(v), 3) for v in bf.values()); print('  SD blocks with 1 / 2 / >=3 families:', c[1], c[2], c[3])
# D: members joined when they share a duplicon -> components v family / superfamily
par = list(range(n))
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for v in dm.values():
    v = sorted(v)
    for a in v[1:]: par[find(a)] = find(v[0])
comp = [find(i) for i in range(n)]
def pr(a, b):   # pairs of partition a that are also together in b
    ga = collections.defaultdict(list)
    for i, x in enumerate(a): ga[x].append(i)
    t = h = 0
    for v in ga.values():
        for i, j in itertools.combinations(v, 2): t += 1; h += b[i] == b[j]
    return h, t
sizes = sorted(collections.Counter(comp).values(), reverse=True)
print('D shared-duplicon components: largest', sizes[:4], 'of', n, '; singletons', sizes.count(1))
for name, lab in (('family', fam), ('superfamily', sf)):
    h, t = pr(lab, comp); h2, t2 = pr(comp, lab); print(f'  pairs of one {name} that share a duplicon chain: {h} of {t} = {h / t:.3f}; duplicon-chained pairs inside one {name}: {h2} of {t2} = {h2 / t2:.3f}')
# D2: direct sharing (no chaining)
direct = set()
for v in dm.values():
    for i, j in itertools.combinations(sorted(v), 2): direct.add((i, j))
same = sum(fam[i] == fam[j] for i, j in direct); samesf = sum(sf[i] == sf[j] for i, j in direct)
tot = sum(v * (v - 1) // 2 for v in collections.Counter(fam).values())
print(f'  member pairs that DIRECTLY share a duplicon: {len(direct)}; same family {same} ({same / len(direct):.3f}), same superfamily {samesf} ({samesf / len(direct):.3f}); family pairs covered {same} of {tot} = {same / tot:.3f}')
# E: units = two families found together in >= 3 SD blocks
co = collections.Counter()
for b, fs in bf.items():
    for x, y in itertools.combinations(sorted(fs), 2): co[(x, y)] += 1
u = [p for p, v in co.items() if v >= 3]; print('E family pairs together in >= 2 / >= 3 SD blocks:', sum(v >= 2 for v in co.values()), len(u), '; families in such a recurring pair (>= 3):', len({f for p in u for f in p}))
# F
print('F members in more than one expansion (shared fragment):', sum(len(sp(r['expansions'])) > 1 for r in R), '; fusion', sum(r['fusion_kind'] == 'fusion' for r in R), 'foreign_only', sum(r['fusion_kind'] == 'foreign_only' for r in R))

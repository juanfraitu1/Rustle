"""Is tier 3 of PREFIX.ranked.gtf (one more assembly, rules off) the same chain set as the
dropped-chain tables of the two assemblies already run (default + floor-1)?
Bar stated before looking: tables hold >= 0.99 of tier 3 and add <= 1% extra chains.
usage: tail_from_tables.py RANKED.gtf DEFAULT.polish_reasons.tsv F1.polish_reasons.tsv"""
import sys, re, collections
ranked, r_def, r_f1 = sys.argv[1:4]
OFF = {'frac', 'ism', 'ret', 'spliced_share'}   # the four rules the tail assembly turns off

tier, reads, ex = {}, {}, collections.defaultdict(list)
for l in open(ranked):
    if l[0] == '#': continue
    f = l.split('\t', 9)
    tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
    if f[2] == 'transcript':
        tier[tid] = (f[0], f[6], re.search(r'list_tier "(\d)"', f[8]).group(1))
        reads[tid] = int(re.search(r'reads "(\d+)"', f[8]).group(1))
    elif f[2] == 'exon':
        ex[tid].append((int(f[3]), int(f[4])))
def chain(c, s, e):
    e = sorted(e)
    return (c, s, tuple((e[i][1], e[i + 1][0]) for i in range(len(e) - 1)))
T = {1: {}, 2: {}, 3: {}}
for tid, (c, s, t) in tier.items():
    k = chain(c, s, ex[tid])
    if k[2]: T[int(t)][k] = max(reads[tid], T[int(t)].get(k, 0))
assert T[3], 'no tier 3 in the list'

def table(p):
    d = {}
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'transcript' or ',' not in f[3]: continue
        k = chain(f[1], f[2], [tuple(map(int, x.split('-'))) for x in f[3].split(',')])
        d.setdefault(k, []).append((f[5], int(f[4])))
    return d
D, F = table(r_def), table(r_f1)
early = set(T[1]) | set(T[2])
t3 = set(T[3])
print(f'tier 1 {len(T[1])}  tier 2 {len(T[2])}  tier 3 {len(t3)} multi-exon chains')
for name, keep in (('four rules off in the tail', OFF), ('every rule', None)):
    R = {k for d in (D, F) for k, v in d.items() if keep is None or any(r in keep for r, _ in v)} - early
    both = R & t3
    print(f'\n[{name}] table chains outside tiers 1-2: {len(R)}')
    print(f'  tier 3 found in tables: {len(both)} / {len(t3)} = {len(both)/len(t3):.4f}')
    print(f'  table chains not in tier 3: {len(R - t3)} = {len(R - t3)/len(R):.4f} of the table set')
    src = collections.Counter(('default' if k in D else '') + ('+f1' if k in F else '') for k in both)
    print('  found via:', dict(src))
    miss, extra = t3 - R, R - t3
    b = lambda n: '1' if n == 1 else '2' if n == 2 else '3-9' if n < 10 else '10+'
    print('  tier 3 missing from tables, by reads:', dict(collections.Counter(b(T[3][k]) for k in miss)))
    print('  ... of which in a table under another rule:', sum(k in D or k in F for k in miss))
    print('  extra, by rule:', dict(collections.Counter(r for k in extra for r in {r for d in (D, F) for r, _ in d.get(k, [])}).most_common()))
    print('  extra, by reads:', dict(collections.Counter(b(max(n for d in (D, F) for _, n in d.get(k, [(0, 0)]))) for k in extra)))
    same = sum(T[3][k] == max(n for d in (D, F) for _, n in d.get(k, [(0, 0)])) for k in both)
    print(f'  same read count where both have the chain: {same} / {len(both)}')

# what the differing chains are: annotated share (RefSeq intron chains) and merge tags of the tail assembly
if len(sys.argv) > 4:
    g = collections.defaultdict(list)
    for l in open(sys.argv[4]):
        if l[0] == '#': continue
        f = l.split('\t')
        if f[2] == 'exon':
            g[(f[0], f[6], re.search(r'Parent=([^;\n]+)', f[8]).group(1))].append((int(f[3]), int(f[4])))
    ann = {chain(c, s, e) for (c, s, _), e in g.items()}
    R = {k for d in (D, F) for k in d} - early
    merged = set()
    for l in open(ranked):
        if '\ttranscript\t' in l and 'list_tier "3"' in l and ('snapped_from' in l or 'replaced_from' in l):
            f = l.split('\t', 9); tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            merged.add(chain(f[0], f[6], ex[tid]))
    print()
    for name, s in (('in both', t3 & R), ('tier 3 only', t3 - R), ('tables only', R - t3)):
        print(f'{name:12s} {len(s):7d} chains, annotated {sum(k in ann for k in s):5d} = {sum(k in ann for k in s)/len(s):.4f}'
              + (f', built by a junction snap / replacement in the tail run {len(s & merged)/len(s):.3f}' if name != 'tables only' else ''))

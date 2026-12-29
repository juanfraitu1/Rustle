"""Q8: nearly full-length molecules (amendment 1) -> tab/full.json, FULL.txt"""
import re
from q import *
def annotated(sp):
    y, GG = genes(sp); T = collections.defaultdict(list); st_ = {}
    if sp == 'HSA':
        for f in Y.lines(W + '/r2567_intron_gene_map/chm13.exons.gff3', y): t = re.search('transcript_id=([^;]+)', f[8])[1]; T[t].append((int(f[3]) - 1, int(f[4]))); st_[t] = f[6]
    else:
        for f in Y.lines(f'{A}/ref/{sp}.gtf', y):
            if f[2] == 'exon': t = re.search('transcript_id "([^"]+)"', f[8])[1]; T[t].append((int(f[3]) - 1, int(f[4]))); st_[t] = f[6]
    by = collections.defaultdict(list)
    for t, ex in T.items():
        near = {n: g for n, g in GG.items() if g['s'] - 1 < max(e for _, e in ex) and min(s for s, _ in ex) < g['e']}; g = near and Y.best(near, st_[t], ex)
        if g: by[g].append(sorted(ex))
    out = {}
    for n, g in GG.items():
        v = by.get(n) or [g['ex']]; L = [sum(e - s for s, e in x) for x in v]; out[n] = [(l, x) for l, x in zip(L, v) if l >= max(L) / 2]   # annotated fragments of the same gene left out
    return out
def isfull(r, TX): return any(sum(max(0, min(b, d) - max(a, c)) for a, b in r['b'] for c, d in x) >= .8 * l for l, x in TX[r['g']])
if __name__ == '__main__':
    assert isfull(dict(g='g', b=[(0, 50), (80, 120)]), {'g': [(100, [(0, 50), (70, 120)])]}) and not isfull(dict(g='g', b=[(80, 120)]), {'g': [(100, [(0, 50), (70, 120)])]})
    TX = {s: annotated(s) for s in G}; out = {}; L = {n: load(n) for n in BAM}
    print('library', 'molecules', 'full-length molecules', 'share of reads full', 'copies >=1', '>=3', '>=5 unique full molecules', 'median length', sep='\t')
    for n, R in L.items():
        for r in R: r['f'] = isfull(r, TX[n[:3]]); r['len'] = sum(b - a for a, b in r['b'])
        F = [r for r in R if r['f']]; s = {k: seen(F, k) for k in (1, 3, 5)}
        out[n] = dict(mol=nmol(R), full=nmol(F), copies={k: len(v) for k, v in s.items()}, reads=len(R), readsfull=len(F), seen3=sorted(s[3]),
            fam={f: dict(mol=nmol([r for r in R if r['fam'] == f]), full=nmol([r for r in F if r['fam'] == f]), len=st.median([r['len'] for r in R if r['fam'] == f] or [0]), copies=len({g for g in s[3] if G[n[:3]][g]['group'] == f})) for f in FAM},
            tie=[(lo, len(x), sum(not r['u'] for r in x) / len(x)) for lo, hi in ((0, 300), (300, 600), (600, 1000), (1000, 1500), (1500, 2500), (2500, 10**9)) for x in [[r for r in R if lo <= r['len'] < hi]] if len(x) >= 10],
            hist=[sum(k * 100 <= r['len'] < (k + 1) * 100 for r in R) for k in range(50)])
        print(n, nmol(R), nmol(F), round(len(F) / len(R), 3), *[len(s[k]) for k in (1, 3, 5)], st.median(r['len'] for r in R), sep='\t')
    print('\nsame animal, copies with >= 3 unique full-length molecules: untargeted, targeted, both, only untargeted')
    for sp, n in PAIR.items():
        a, b = set(out[sp + '_untargeted']['seen3']), set(out[n]['seen3']); print(n, len(a), len(b), len(a & b), sorted((x, G[sp][x]['group']) for x in a - b))
        print('   ', {f: tuple(out[k]['fam'][f][m] for k in (sp + '_untargeted', n) for m in ('full', 'copies')) for f in FAM})
    print('\ntied share by aligned length (from, reads, share)'); [print(n, *[f'{a}+: {b} {c:.2f}' for a, b, c in out[n]['tie']], sep='  ') for n in BAM]
    print('\nsame, TSPY and RBMY only, <600 b v >=1000 b')
    for n, R in L.items():
        for f in ('TSPY', 'RBMY'): x = [[r for r in R if r['fam'] == f and lo <= r['len'] < hi] for lo, hi in ((0, 600), (1000, 10**9))]; print(n, f, *[f'{len(v)} {sum(not r["u"] for r in v) / max(1, len(v)):.2f}' for v in x], sep='  ')
    json.dump(out, open(f'{O}/tab/full.json', 'w'))

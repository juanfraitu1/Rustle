from q import *
from full import annotated
import pysam, re
L = {n: load(n) for n in BAM}; FAs = {s: pysam.FastaFile(FA(s)) for s in G}; Yc = {s: next(iter(G[s].values()))['chrom'] for s in G}
one = lambda R: list({r['m']: r for r in R}.values())
print('A. DAZ: repeat exons in the genome per annotated copy (annotated transcript with most 72-base exons)')
for s in G:
    TX = annotated(s); print(s, {g: max(sum(abs(b - a - 72) <= 1 for a, b in x) for _, x in TX[g]) for g in G[s] if G[s][g]['group'] == 'DAZ'})
print('\nA2. repeats counted in the read itself: query bases / 72 between the first and last base of the repeat exons (insertions included), reads whose exon before the first repeat is covered (>= 3 exons upstream)')
for n in ('HSA_A119c', 'HSA_A014a', 'HSA_untargeted', 'PTR_9423-1', 'PTR_8720-2', 'PTR_untargeted', 'PPA_5013', 'PPA_untargeted', 'GGO_2006-91', 'GGO_untargeted'):
    s = n[:3]; want = {}
    for r in one([r for r in L[n] if r['fam'] == 'DAZ' and r['u']]):
        x = [b - a for a, b in r['b']]; m = G[s][r['g']]['strand'] == '-'; k = [i for i, e in enumerate(x) if abs(e - 72) <= 1]
        if len(k) < 3: continue
        up = len(x) - 1 - k[-1] if m else k[0]   # exons 5' of the repeats
        if up >= 3: want[r['q']] = (r['g'], r['b'][k[0]][0], r['b'][k[-1]][1], len(k), k[-1] - k[0] + 1)
    C = collections.defaultdict(collections.Counter); D = collections.defaultdict(collections.Counter); seqs = {}
    for r in pysam.AlignmentFile(BAM[n]).fetch(Yc[s]):
        if r.flag & 0x900 or r.query_name not in want: continue
        g, a, b, k, span = want[r.query_name]; q = r.query_alignment_start; p = r.reference_start; bases = 0
        for op, l in r.cigartuples:
            if op in (0, 7, 8): bases += max(0, min(p + l, b) - max(p, a)); p += l
            elif op in (2, 3): p += l
            elif op == 1 and a <= p <= b: bases += l
        C[g][k] += 1; D[g][round(bases / 72, 1)] += 1
    print(n); [print('   ', g, 'aligned 72-b exons', sorted(C[g].items()), '| read bases / 72', D[g].most_common(5)) for g in sorted(C, key=lambda g: -sum(C[g].values()))]
print('\nB. pseudogene and coding copies seen with SPLICED molecules only; unspliced molecules that end at a genomic A-run (>= 12 A in the 20 bases after the end)')
for n, R in L.items():
    s = n[:3]; p = lambda g: 'pseudo' in (G[s][g]['biotype'] or ''); S = [r for r in R if r['c']]; a = seen(S); b = seen(R)
    def arun(r):
        w = FAs[s].fetch(Yc[s], r['e'], r['e'] + 20).upper() if G[s][r['g']]['strand'] == '+' else FAs[s].fetch(Yc[s], r['s'] - 20, r['s']).upper(); return w.count('A' if G[s][r['g']]['strand'] == '+' else 'T') >= 12
    u = one([r for r in R if r['u']]); f = lambda t, c: [arun(r) for r in u if p(r['g']) == t and bool(r['c']) == c]
    print(n.ljust(16), 'all coding/pseudo', sum(not p(g) for g in b), sum(map(p, b)), '| spliced only', sum(not p(g) for g in a), sum(map(p, a)), '| A-run: ' + '; '.join(f'{"pseudo" if t else "coding"} {"spliced" if c else "unspliced"} {sum(f(t, c))}/{len(f(t, c))}' for t in (0, 1) for c in (1, 0)))
print('\nsame animal, spliced molecules only, copies seen: untargeted, targeted, only untargeted')
for sp, n in PAIR.items(): a, b = (seen([r for r in L[k] if r['c']]) for k in (sp + '_untargeted', n)); print(n, len(a), len(b), sorted(a - b))

#!/usr/bin/env python3
"""Link label per family pair and per family, + the random-pair control (PREREG Amendment 2, C).
usage: famlabel.py TAG   (reads fam_TAG.pairs.tsv, fam_TAG.nomask.pairs.tsv, fam_TAG_rand*.pairs.tsv, fam_TAG/pair_family.tsv)"""
import sys, os, csv, collections
t = sys.argv[1]
def rd(p):
    v = list(csv.DictReader(open(p), delimiter='\t')) if os.path.exists(p) else []
    for r in v:
        if r['cls'] == 'skip_timeout' and r['a'] in sat and r['b'] in sat: r['cls'] = 'satellite'   # fill-in only: where the alignment gave no answer
    return v
lab = lambda c: 'tandem_array' if c == 'satellite' else 'sd_borne' if c == 'long' else 'no_unique_match' if c in ('none', 'skip_te') else 'skip' if c in ('skip_overlap', 'skip_timeout') else 'own_diagonal'
L = ['sd_borne', 'own_diagonal', 'no_unique_match']
# fourth kind: both loci inside a tandem array (15-mer share >= SAT_T) AND nucmer timed out (PREREG Amendments 5-7: fill-in rule)
SAT_T = float(os.environ.get('SAT_T', 0.23)); sat = set()
if os.path.exists(f'fam_{t}.satfix.tsv') and not os.environ.get('NO_SAT'):      # fixed 12 kb window shares (tatest.py), kept by Amendment 7
    sat = {r['locus'] for r in csv.DictReader(open(f'fam_{t}.satfix.tsv'), delimiter='\t') if float(r['share']) >= SAT_T}
    L = ['tandem_array'] + L
m, u, rm, ru = (rd(f'fam_{t}{x}.pairs.tsv') for x in ('', '.nomask', '_rand', '_rand.nomask'))
sh = lambda v: ' '.join(f"{k} {sum(lab(r['cls']) == k for r in v) / len(v):.3f}" for k in L)
print(f'{t}: within-family pairs {len(m)}: {sh(m)}')
print(f'C2 random pairs, masked ({len(rm)}): {sh(rm)}')
key = lambda r: (r['a'], r['b'])
num = {key(r) for r in m if lab(r['cls']) == 'no_unique_match'}
uu = [r for r in u if key(r) in num]
al = lambda v: sum(r['cls'] not in ('none', 'skip_te', 'skip_overlap', 'satellite') for r in v) / max(1, len(v))
med = lambda v, k: sorted(float(r[k] or 0) for r in v)[len(v) // 2] if v else float('nan')
hit = lambda v: [r for r in v if r['cls'] not in ('none', 'skip_te', 'skip_overlap', 'satellite')]
if u and ru: print(f'C1 repeats left in: within-family no_unique_match pairs aligned {al(uu):.3f} (n={len(uu)}) v random pairs {al(ru):.3f} (n={len(ru)}); difference {al(uu) - al(ru):+.3f}')
if u and ru: print(f'   aligned ones: median exon cover {med(hit(uu), "exon"):.2f} v {med(hit(ru), "exon"):.2f}; median identity {med(hit(uu), "idy"):.1f} v {med(hit(ru), "idy"):.1f}; median diagonal {med(hit(uu), "diag"):.0f} v {med(hit(ru), "diag"):.0f}')
fam = {}
for l in open(f'fam_{t}/pair_family.tsv'):
    a, b, k, n = l.split(); fam[a, b] = fam[b, a] = (k, n)
by = collections.defaultdict(list)
for r in m: by[fam[key(r)]].append(lab(r['cls']))
tot = collections.Counter()
with open(f'fam_{t}.labels.tsv', 'w') as fh:
    print('family', 'members', 'pairs', *L, 'label', sep='\t', file=fh)
    for (k, n), v in sorted(by.items(), key=lambda x: -int(x[0][1])):
        v = [x for x in v if x != 'skip']
        if not v: continue
        c = collections.Counter(v); top = c.most_common(1)[0]; label = top[0] if top[1] / len(v) >= 0.5 else 'mixed'
        tot[label] += 1
        print(k, n, len(v), *(f'{c[x] / len(v):.2f}' for x in L), label, sep='\t', file=fh)
print('families by label:', dict(tot), f'-> fam_{t}.labels.tsv')

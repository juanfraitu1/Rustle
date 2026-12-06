#!/usr/bin/env python3
"""Row 2164: family tables of the protein tier in the format pairscore.py reads.

usage: protein_tier.py PROT.gtf PROT_FAMILIES.all.tsv STAGE.copies.tsv OUT_PREFIX      (--selftest)
PROT.gtf = OUT.gtf of tools/transcript_proteins.py; PROT_FAMILIES.all.tsv = protein_families.py (unit, protein_family,
transcript, ...; a unit named MCLn|... lies on a locus of stage family MCLn).
Writes OUT.protein.copies.tsv (family = protein family), OUT.union.copies.tsv (loci joined by a protein family or a
stage family, components), OUT.both.copies.tsv (units of one stage family AND one protein family), OUT.veto.copies.tsv (row 2168).
"""
import sys, os, collections

def comps(keys):                                           # rows -> component id; keys[i] = the group keys of row i
    p = {}
    def f(x):
        p.setdefault(x, x)
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for i, ks in enumerate(keys):
        for k in ks: p[f(('r', i))] = f(k)
    return [f(('r', i)) for i in range(len(keys))]

def main(a):
    ex = collections.defaultdict(list); pos = {}
    for l in open(a[0]):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = f[8].split('transcript_id "')[1].split('"')[0]; ex[t].append((int(f[3]) - 1, int(f[4]))); pos[t] = (f[0], f[6])
    U = [l.rstrip('\n').split('\t') for l in list(open(a[1]))[1:]]; U = [u for u in U if u[2] in ex]
    row = lambda fam, t: '\t'.join([fam, pos[t][0], pos[t][1], ','.join(f'{s}-{e}' for s, e in sorted(ex[t]))]) + '\n'
    hd = 'family_id\tchrom\tstrand\texons\n'; mcl = lambda u: u[0].split('|')[0] if u[0].startswith('MCL') else None
    n = collections.Counter(u[1] for u in U)
    with open(a[3] + '.protein.copies.tsv', 'w') as o:
        o.write(hd); o.writelines(row('P' + u[1], u[2]) for u in U if n[u[1]] > 1)
    with open(a[3] + '.both.copies.tsv', 'w') as o:
        o.write(hd); o.writelines(row(f'{mcl(u)}&{u[1]}', u[2]) for u in U if mcl(u))
    L = list(open(a[2])); h = {k: i for i, k in enumerate(L[0].rstrip('\n').split('\t'))}; S = [l.rstrip('\n').split('\t') for l in L[1:]]
    keys = [[('P', u[1])] + ([('S', mcl(u))] if mcl(u) else []) for u in U] + [[('S', s[h['family_id']])] for s in S]
    c = comps(keys); ids = {}
    with open(a[3] + '.union.copies.tsv', 'w') as o:
        o.write(hd)
        for i, u in enumerate(U): o.write(row('U%d' % ids.setdefault(c[i], len(ids)), u[2]))
        for j, s in enumerate(S): o.write('\t'.join(['U%d' % ids.setdefault(c[len(U) + j], len(ids)), s[h['chrom']], s[h['strand']], s[h['exons']]]) + '\n')
    # row 2168, veto: a locus whose protein is in another protein family than most of its stage family's leaves it
    vs = os.environ.get('PT_VETO_SOURCE')   # row 2169: only proteins of this frame source take part in the veto
    pf = {u[0]: u[1] for u in U if mcl(u) and (not vs or u[4] == vs)}; key = lambda s: f"{s[h['family_id']]}|{s[h['chrom']]}:{int(s[h['locus_start']]) + 1}-{s[h['locus_end']]}"
    own = {}; left = 0
    for s in S:
        if key(s) in pf: own.setdefault(s[h['family_id']], collections.Counter())[pf[key(s)]] += 1
    with open(a[3] + '.veto.copies.tsv', 'w') as o:
        o.write(L[0])
        for s in S:
            f = s[h['family_id']]; c = own.get(f); k = pf.get(key(s))
            if c and sum(c.values()) > 1 and k and k != c.most_common(1)[0][0]: s = list(s); s[h['family_id']] = f + '&' + k; left += 1
            o.write('\t'.join(s) + '\n')
    print(f'veto: stage loci {len(S)}, with a protein {sum(1 for s in S if key(s) in pf)}, leaving their family {left}')
    big = n.most_common(1)[0][1] if n else 0
    print(f'units with a protein and exons {len(U)}; protein families of two or more {sum(v > 1 for v in n.values())} (largest {big}); units on a stage locus {sum(1 for u in U if mcl(u))}; union families {len(ids)}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        c = comps([[('P', 1)], [('P', 1), ('S', 'a')], [('S', 'a')], [('S', 'b')]]); assert c[0] == c[1] == c[2] != c[3]; print('protein_tier selftest ok')
    elif len(sys.argv) == 5: main(sys.argv[1:])
    else: sys.exit(__doc__)

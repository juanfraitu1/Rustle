#!/usr/bin/env python3
"""Row 2326: unrelated pairs of the gene-family table split by a shared protein domain (docs/PREREG_superfamily_pairs_2026-12-10.md).
A measure on stored tables; nothing of the pipeline is touched.

    superfamily_pairs.py genes ANNOTATION(.gff3|.gtf) PROTEINS.faa OUT.faa      longest annotated protein per gene NAME
    superfamily_pairs.py table PFAM.tblout CLANS.tsv GENES.faa SAMPLE=ISO.false.tsv,CAND.false.tsv,ISO.hits.tsv ...
    superfamily_pairs.py verdict TABLE.tsv [TABLE.tsv ...]                      claims U1-U3 over the per-species tables
    superfamily_pairs.py --selftest

A gene's domains: Pfam families found in its longest annotated protein (hmmsearch --cut_ga), each replaced by its clan
when it has one. A pair of genes is a `superfamily` pair when the two share a domain, `no shared domain` when both have
domains and share none, `not judgeable` when a gene has no annotated protein or no domain."""
import sys, re, random, collections
SUPER, NOSHARE, NOJUDGE = 'superfamily', 'no shared domain', 'not judgeable'

def klass(D, a, b):
    if not D.get(a) or not D.get(b): return NOJUDGE
    return SUPER if D[a] & D[b] else NOSHARE

def claims(R, ctl):          # R: {sample: (new, new superfamily, strict iso, strict cand)}; ctl: {species: (truth share, random share)}
    ok = lambda b: 'HOLDS' if b else 'FAILS'; t = R.get('testis'); u1 = bool(t) and t[0] > 0 and t[1] / t[0] >= 0.80
    over = [s for s, r in sorted(R.items()) if r[3] > 1.10 * r[2]]; u2 = not over
    bad = [k for k, (p, n) in sorted(ctl.items()) if p < 0.90 or n > 0.05]; u3 = bool(ctl) and not bad
    return dict(U1=u1, U2=u2, U3=u3), [
        'U1 mouse testis: ' + (f'{t[1]} of {t[0]} new unrelated pairs share a domain ({t[1] / max(1, t[0]):.3f}; 0.80 needed)' if t else 'not run') + f': {ok(u1)}',
        f'U2 unrelated pairs without superfamily pairs, candidate at most 1.10 x open frames on every sample (over on: {", ".join(over) or "none"}): {ok(u2)}',
        f'U3 controls, truth pairs share a domain >= 0.90 and random pairs <= 0.05 in every species (failing: {", ".join(bad) or "none"}): {ok(u3)}']

def fasta(path):
    S = {}; n = None
    for l in open(path):
        if l[0] == '>': n = l[1:].split()[0]; S[n] = []
        else: S[n].append(l.strip())
    return {k: ''.join(v).rstrip('*.') for k, v in S.items()}

def genes(annot, faa, out):
    tg = {}; gtf = annot.endswith('.gtf')
    for l in open(annot):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'CDS': continue
        if gtf: t = re.search(r'transcript_id "([^"]+)"', f[8]); g = re.search(r'gene_name "([^"]+)"', f[8])
        else: t = re.search(r'Parent=([^;]+)', f[8]); g = re.search(r'(?:^|;)gene=([^;]+)', f[8])
        if t and g: tg[t.group(1)] = g.group(1)
    best = {}
    for t, s in fasta(faa).items():
        g = tg.get(t)
        if g and '.' not in s and '*' not in s and len(s) > len(best.get(g, '')): best[g] = s
    with open(out, 'w') as o:
        for g, s in sorted(best.items()): o.write(f'>{g}\n{s}\n')
    print(f'{out}: genes with an annotated protein {len(best)} (transcripts with coding lines {len(tg)})', file=sys.stderr)

def domains(tbl, clans):
    clan = {}; name = {}
    for l in open(clans):
        f = l.rstrip('\n').split('\t'); clan[f[0]] = f[1] or f[0]; name[f[1] or f[0]] = f[2] if f[1] else f[3]
    D = collections.defaultdict(set); F = collections.defaultdict(set)
    for l in open(tbl):
        if l[0] == '#': continue
        f = l.split(); acc = f[3].split('.')[0]; D[f[0]].add(clan.get(acc, acc)); F[f[0]].add(acc)
    return D, F, name

def table(tbl, clans, gfa, specs):
    D, F, name = domains(tbl, clans); G = sorted(fasta(gfa)); rnd = random.Random(1); wd = [g for g in G if D.get(g)]
    rp = [rnd.sample(wd, 2) for _ in range(1000)]; print(f'#genes {len(G)}, with a domain {len(wd)}; random pairs sharing a domain {sum(klass(D, a, b) == SUPER for a, b in rp) / 1000:.3f} (families only {sum(klass(F, a, b) == SUPER for a, b in rp) / 1000:.3f})')
    for sp in specs:
        s, files = sp.split('='); iso, cand, hits = files.split(',')
        U = lambda p: {tuple(sorted(l.rstrip('\n').split('\t')[2:4])) for l in open(p) if l.strip() and l.rstrip('\n').split('\t')[4] == '0'}
        A, B = U(iso), U(cand); new = B - A; c = lambda S, X=D: collections.Counter(klass(X, *p) for p in S); n = c(new); a = c(A); b = c(B)
        T = [tuple(l.rstrip('\n').split('\t')[2:4]) for l in open(hits) if l.strip()]; tj = [p for p in T if klass(D, *p) != NOJUDGE]
        ts = sum(klass(D, *p) == SUPER for p in tj) / max(1, len(tj))
        top = collections.Counter(name.get(k, k) for p in new if klass(D, *p) == SUPER for k in D[p[0]] & D[p[1]]).most_common(6)
        print('\t'.join(map(str, (s, len(A), len(B), len(new), n[SUPER], n[NOSHARE], n[NOJUDGE], len(A) - a[SUPER], len(B) - b[SUPER], c(new, F)[SUPER], len(tj), f'{ts:.3f}', '; '.join(f'{k} {v}' for k, v in top)))))

def verdict(paths):
    R = {}; ctl = {}
    for p in paths:
        sp = p.split('/')[-1].split('.')[0]; tr = []
        for l in open(p):
            f = l.rstrip('\n').split('\t')
            if l[0] == '#': rs = float(re.search(r'sharing a domain ([0-9.]+)', l).group(1)); continue
            R[f[0]] = (int(f[3]), int(f[4]), int(f[7]), int(f[8])); tr.append((int(f[10]), float(f[11])))
        ctl[sp] = (sum(n * x for n, x in tr) / max(1, sum(n for n, _ in tr)), rs)
    print('sample\tnew unrelated pairs\tsuperfamily\tunrelated without superfamily pairs, open frames > candidate')
    for s, r in sorted(R.items()): print(f'{s}\t{r[0]}\t{r[1]} ({r[1] / max(1, r[0]):.3f})\t{r[2]} > {r[3]} ({r[3] / max(1, r[2]):.3f} x)')
    for k, (p, n) in sorted(ctl.items()): print(f'control {k}: truth pairs sharing a domain {p:.3f}, random pairs {n:.3f}')
    print('\n'.join(claims(R, ctl)[1]))

def selftest():
    D = {'a': {'CL1'}, 'b': {'CL1', 'PF2'}, 'c': {'PF3'}, 'd': set()}
    assert klass(D, 'a', 'b') == SUPER and klass(D, 'a', 'c') == NOSHARE and klass(D, 'a', 'd') == NOJUDGE and klass(D, 'a', 'x') == NOJUDGE
    R = {'testis': (100, 85, 1000, 1050), 'heart': (10, 2, 500, 540)}; C = {'mouse': (0.95, 0.02)}
    assert claims(R, C)[0] == dict(U1=True, U2=True, U3=True)
    R['testis'] = (100, 70, 1000, 1200); C['human'] = (0.85, 0.02); assert claims(R, C)[0] == dict(U1=False, U2=False, U3=False)
    assert claims({'heart': (1, 1, 1, 1)}, {})[0] == dict(U1=False, U2=True, U3=False)
    print('superfamily_pairs selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[:1] == ['genes'] and len(a) == 4: genes(*a[1:])
    elif a[:1] == ['table'] and len(a) >= 5: table(a[1], a[2], a[3], a[4:])
    elif a[:1] == ['verdict'] and len(a) >= 2: verdict(a[1:])
    else: sys.exit(__doc__)

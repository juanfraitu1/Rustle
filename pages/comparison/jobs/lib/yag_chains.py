#!/usr/bin/env python3
"""yag_chains.py REF.gtf GENES.tsv name=gtf ... : per family and tool, RefSeq multi-exon intron chains of the listed genes found exactly,
and gene copies with at least one such chain. Columns per tool: chains found / copies with a full chain."""
import sys, re, gzip, collections
def chains(p):
    ex = collections.defaultdict(list); gene = {}
    for l in (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)):
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); ex[t].append((int(f[3]), int(f[4])))
        m = re.search(r'gene_id "([^"]+)"', f[8]); gene[t] = (f[0], m.group(1) if m else '')
    out = collections.defaultdict(set)   # intron chain -> gene ids (strand left out: FLAIR / IsoQuant write '.' for some models)
    for t, e in ex.items():
        e.sort()
        if len(e) > 1: out[(gene[t][0],) + tuple((a[1], b[0]) for a, b in zip(e, e[1:]))].add(gene[t][1])
    return out
fam = dict(l.split()[::-1] for l in open(sys.argv[2])); ref = chains(sys.argv[1])
truth = {c: next(g for g in gs if g in fam) for c, gs in ref.items() if any(g in fam for g in gs)}
tools = [a.split('=', 1) for a in sys.argv[3:]]; got = {n: set(chains(p)) & set(truth) for n, p in tools}
fams = sorted(set(fam.values())); print('family\tgenes\tgenes with a multi-exon RefSeq chain\tRefSeq chains\t' + '\t'.join(n + ': chains / copies' for n, _ in tools))
for F in fams + ['ALL']:
    tc = {c: g for c, g in truth.items() if F == 'ALL' or fam[g] == F}
    print(F, sum(F == 'ALL' or v == F for v in fam.values()), len(set(tc.values())), len(tc), *(f"{len(got[n] & set(tc))} / {len({tc[c] for c in got[n] & set(tc)})}" for n, _ in tools), sep='\t')

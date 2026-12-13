#!/usr/bin/env python3
"""Wrong models at multi-copy family genes, per assembler (register 2383).

  family_errors.py genes REF.gtf TX_ALL_VS_ALL.paf > FAMILIES.tsv      gene, family, tandem (1 = partner within 200 kb)
  family_errors.py classify REF.gtf FAMILIES.tsv [--all] [--tx OUT.tsv] NAME=GTF ... > COUNTS.tsv
  family_errors.py --selftest

`genes`: PAF of the longest transcript per protein-coding gene (NM_ / XM_) against all others (minimap2 -c); a pair =
identity >= 0.90 over >= 50% of the shorter and gene spans that do not overlap; family = connected component.
`classify`: every distinct intron chain (single-exon: distinct interval) of each GTF gets one class against REF:
  exact              the chain of an annotated transcript
  merged_copies      introns of >= 2 genes that no single annotated gene holds, two of them in one family
  merged_other       the same, no two of them in one family
  merged_by_exon     a novel intron, and exons on a second gene whose span is separate from the genes it shares introns with
  incomplete         a contiguous part of an annotated chain
  novel_combination  annotated introns of one gene in an unannotated order
  novel_intron       an unannotated intron, one gene
  no_shared_intron   exons on a gene, no annotated intron (`elsewhere` when on no gene at all)
  mono / mono_merged single-exon; merged = covers exons of two genes with separate spans
Scope: family (a gene it touches is in FAMILIES.tsv), tandem (subset), other. --all = every transcript is `family` (planted sets).
Output: tool, scope, class, chains; and per tool the family genes with an exact model / with models but none exact / in a merged model."""
import sys, re, gzip, collections

MERGED = ('merged_copies', 'merged_other', 'merged_by_exon', 'mono_merged')

def load(path):
    ex = collections.defaultdict(list); gene = {}
    for l in (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        k = (f[0], f[6], re.search(r'transcript_id "([^"]+)"', f[8]).group(1))
        ex[k].append((int(f[3]), int(f[4])))
        if k not in gene:
            m = re.search(r'gene_id "([^"]+)"', f[8]); gene[k] = m.group(1) if m else k[2]
    return [(k[0], k[1], sorted(e), gene[k], k[2]) for k, e in ex.items()]

def chain(e): return tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))

BIN = 20000
class Ref:
    def __init__(self, txs):
        self.i2g = collections.defaultdict(set); self.gi = collections.defaultdict(set); self.chains = collections.defaultdict(set)
        self.exact = set(); self.bins = collections.defaultdict(set); self.span = {}
        for c, s, e, g, _ in txs:
            ch = chain(e)
            if ch: self.exact.add((c, s, ch)); self.chains[g].add(ch)
            for i in ch: self.i2g[(c, s, i)].add(g); self.gi[g].add(i)
            for a, b in e:
                for x in range(a // BIN, b // BIN + 1): self.bins[(c, s, x)].add((a, b, g))
            o = self.span.get(g); self.span[g] = (c, min(a for a, _ in e), max(b for _, b in e)) if not o else (c, min(o[1], e[0][0]), max(o[2], e[-1][1]))
    def on_exons(self, c, s, e):
        return {g for a, b in e for x in range(a // BIN, b // BIN + 1) for p, q, g in self.bins.get((c, s, x), ()) if p <= b and a <= q}
    def apart(self, g, h):
        a, b = self.span[g], self.span[h]; return a[0] != b[0] or a[2] < b[1] or b[2] < a[1]
    def classify(self, c, s, e, fam):
        """-> (class, genes touched)"""
        ch = chain(e)
        if not ch:
            G = self.on_exons(c, s, e)
            return ('elsewhere' if not G else 'mono_merged' if any(self.apart(g, h) for g in G for h in G) else 'mono'), G
        per = [self.i2g.get((c, s, i), ()) for i in ch]; H = set().union(*per)
        if not H:
            G = self.on_exons(c, s, e); return ('no_shared_intron' if G else 'elsewhere'), G
        if (c, s, ch) in self.exact: return 'exact', H
        known = {i for i, p in zip(ch, per) if p}
        if not any(known <= self.gi[g] for g in H):
            same = any(g != h and fam.get(g) and fam.get(g) == fam.get(h) for g in H for h in H)
            return ('merged_copies' if same else 'merged_other'), H
        if len(known) < len(ch):
            G = self.on_exons(c, s, e) - H
            far = {g for g in G if all(self.apart(g, h) for h in H)}
            return ('merged_by_exon', H | far) if far else ('novel_intron', H)
        n = len(ch)
        for g in H:
            for r in self.chains[g]:
                if any(r[j:j + n] == ch for j in range(len(r) - n + 1)): return 'incomplete', H
        return 'novel_combination', H

def families(ref_gtf, paf):
    txs = load(ref_gtf); R = Ref(txs); tg = {t: g for _, _, _, g, t in txs}; strand = {g: s for _, s, _, g, _ in txs}
    par = {}
    def find(x):
        while par.setdefault(x, x) != x: par[x] = par[par[x]]; x = par[x]
        return x
    tandem = set()
    for l in open(paf):
        f = l.split('\t'); a, b = tg.get(f[0]), tg.get(f[5])
        if not a or not b or a == b or not R.apart(a, b): continue
        if int(f[9]) / int(f[10]) < 0.90 or int(f[10]) < 0.5 * min(int(f[1]), int(f[6])): continue
        par[find(a)] = find(b)
        sa, sb = R.span[a], R.span[b]
        if sa[0] == sb[0] and max(sa[1], sb[1]) - min(sa[2], sb[2]) <= 200000: tandem |= {a, b}
    for g in sorted(par): print(g, find(g), int(g in tandem), sep='\t')

def classify(ref_gtf, fam_tsv, arms, everything=False, tx_out=None):
    R = Ref(load(ref_gtf)); fam = {}; tandem = set()
    for l in open(fam_tsv):
        g, f, t = l.rstrip('\n').split('\t')[:3]; fam[g] = f
        if t == '1': tandem.add(g)
    out = open(tx_out, 'w') if tx_out else None
    print('tool', 'scope', 'class', 'chains', sep='\t')
    for arm in arms:
        name, path = arm.split('=', 1); n = collections.Counter(); seen = set(); gcls = collections.defaultdict(set)
        for c, s, e, _, tid in load(path):
            k = (c, s, chain(e) or tuple(e))
            if k in seen: continue
            seen.add(k); cls, G = R.classify(c, s, e, fam); F = {g for g in G if g in fam}
            scopes = ['family'] if everything or F else ['other']
            if F & tandem: scopes.append('tandem')
            for sc in scopes: n[(sc, cls)] += 1
            for g in (G if everything else F): gcls[g].add(cls)
            if out and scopes[0] == 'family': print(name, cls, c, s, e[0][0], e[-1][1], len(e), tid, ','.join(sorted(G)), sep='\t', file=out)
        for (sc, cls), v in sorted(n.items()): print(name, sc, cls, v, sep='\t')
        print(name, 'family_genes', 'with_exact', sum('exact' in v for v in gcls.values()), sep='\t')
        print(name, 'family_genes', 'models_none_exact', sum('exact' not in v and 'mono' not in v for v in gcls.values()), sep='\t')
        print(name, 'family_genes', 'in_merged_model', sum(any(m in v for m in MERGED) for v in gcls.values()), sep='\t')

def selftest():
    ex = lambda *p: [tuple(x) for x in p]
    ref = [('c', '+', ex((1, 10), (21, 30), (41, 50)), 'A', 'a1'), ('c', '+', ex((101, 110), (121, 130), (141, 150)), 'B', 'b1'),
           ('c', '+', ex((201, 210), (221, 230)), 'C', 'c1'), ('c', '+', ex((301, 400)), 'D', 'd1'), ('c', '+', ex((501, 600)), 'E', 'e1'),
           ('c', '+', ex((1, 10), (41, 50)), 'A', 'a2')]
    R = Ref(ref); fam = {'A': 'f', 'B': 'f', 'D': 'g', 'E': 'g'}
    t = lambda *p: R.classify('c', '+', ex(*p), fam)[0]
    assert t((1, 10), (21, 30), (41, 50)) == 'exact'
    assert t((5, 10), (21, 30)) == 'incomplete'
    assert t((1, 10), (21, 30), (41, 50), (101, 110)) == 'merged_by_exon'                    # A's introns, a novel intron onto B's exon
    assert t((1, 10), (21, 30), (41, 50), (101, 110), (121, 130)) == 'merged_copies'
    assert t((1, 10), (21, 30), (41, 110), (121, 130)) == 'merged_copies'                  # introns of A and of B, no gene holds both
    assert t((101, 110), (121, 130), (141, 210), (221, 230)) == 'merged_other'
    assert t((1, 10), (21, 30), (41, 45)) == 'exact' and t((1, 10), (25, 30), (41, 50)) == 'novel_intron'
    assert t((1, 5), (8, 10)) == 'no_shared_intron' and t((700, 800), (900, 950)) == 'elsewhere'
    assert t((310, 390)) == 'mono' and t((310, 590)) == 'mono_merged' and t((700, 800)) == 'elsewhere'
    r2 = Ref(ref + [('c', '+', ex((1, 10), (21, 30), (41, 50), (61, 70)), 'A', 'a3')])
    assert r2.classify('c', '+', ex((1, 10), (41, 50), (61, 70)), fam)[0] == 'novel_combination'
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['--selftest']: selftest()
    elif a[:1] == ['genes'] and len(a) == 3: families(a[1], a[2])
    elif a[:1] == ['classify'] and len(a) >= 4:
        rest = a[3:]; ev = '--all' in rest; rest = [x for x in rest if x != '--all']; txo = None
        if '--tx' in rest: i = rest.index('--tx'); txo = rest[i + 1]; del rest[i:i + 2]
        classify(a[1], a[2], rest, ev, txo)
    else: sys.exit(__doc__)

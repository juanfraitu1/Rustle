#!/usr/bin/env python3
"""7_families.py BAM final.gtf fam.copies.tsv OUT.json : tables/families.json, every locus of a few families side by side (human testis A119b, CHM13; user, 28 Dec 2026:
reads and exons mean something only next to the other loci of the family). PICK = one annotated gene per family, chosen as examples. The files hold spliced transcripts only (5_spliced.sbatch).
Locus = one row of fam.copies.tsv: its transcript (when that is not in the final GTF, the one there with most reads that shares an exon), the annotated genes that share two exons or half of the bases,
added = a candidate member. Left out and counted (left): loci without a transcript in the final GTF or without a primary read (user: things without reads are no part of the summary).
Reads: primary = primary alignments on its strand that touch an exon; mq0 = of these, mapping quality 0; exact = exactly its introns."""
import csv, json, re, sys
from collections import defaultdict
import pysam, famtruth
BAM, GTF, COP, OUT = sys.argv[1:]; B = pysam.AlignmentFile(BAM); GENES = famtruth.load_cat()
PICK = [('AMY', 'AMY1C'), ('FAM86', 'FAM86B1'), ('TSPY', 'TSPY2'), ('POTE', 'POTEE'), ('AQP7', 'AQP7'), ('LGALS9', 'LGALS9'), ('ZNF679', 'ZNF679')]
size = lambda e: sum(b - a for a, b in e); share = lambda p, q: sum(max(0, min(b, d) - max(a, c)) for a, b in p for c, d in q); intr = lambda e: tuple((x[1], y[0]) for x, y in zip(e, e[1:]))
def blocks(x):
    p = s = x.reference_start; e = []
    for o, k in x.cigartuples:
        if o == 3: e.append((s, p)); s = p + k
        if o in (0, 2, 3, 7, 8): p += k
    return e + [(s, p)]
rst = lambda x: '-' if x.is_reverse ^ (x.has_tag('ts') and x.get_tag('ts') == '-') else '+'
ex, at, new, nr = defaultdict(list), {}, set(), {}
for l in open(GTF):
    f = l.split('\t'); t = re.search(r'transcript_id "([^"]+)"', l)
    if len(f) < 9: continue
    if f[2] == 'exon': ex[t[1]].append((int(f[3]) - 1, int(f[4]))); at[t[1]] = f[0], f[6]
    elif f[2] == 'transcript':
        nr[t[1]] = int(re.search(r'reads "(\d+)"', f[8])[1])
        if 'rescued "family"' in f[8]: new.add(t[1])
T = defaultdict(list)
for t, e in ex.items(): T[at[t]].append((sorted(e), t))
CHAIN = {(*k, intr(e)) for k, v in T.items() for e, _ in v}
def told(t, c, st, e):
    if (c, st, intr(e)) in CHAIN: return t, c, st, e
    v = [(nr[q], q, x) for x, q in T[c, st] if x[0][0] < e[-1][1] and x[-1][1] > e[0][0] and share(e, x)]
    if v: _, q, x = max(v); return q, c, st, x
AN = defaultdict(list)
for g in GENES.values(): AN[g['chrom'], g['strand']].append((g['name'], famtruth._union(g['exons'])))
F = defaultdict(list)
for r in csv.DictReader(open(COP), delimiter='\t'): F[r['family_id']].append((r['tid'], r['chrom'], r['strand'], sorted(tuple(map(int, e.split('-'))) for e in r['exons'].split(','))))
def names(c, st, e): return [n for _, n in sorted((u[0][0], n) for n, u in AN[c, st] if u[0][0] < e[-1][1] and u[-1][1] > e[0][0] and (sum(share([x], u) > 0 for x in e) > 1 or 2 * share(e, u) >= min(size(e), size(u))))]
def locus(t, c, st, e):
    p = z = x = 0
    for r in B.fetch(c, e[0][0], e[-1][1]):
        if r.is_secondary or r.is_supplementary or rst(r) != st: continue
        b = blocks(r)
        if share(b, e): p += 1; z += r.mapping_quality == 0; x += intr(b) == intr(e)
    return dict(genes=names(c, st, e), chrom=c, start=e[0][0] + 1, end=e[-1][1], strand=st, exons=[b - a for a, b in (e if st == '+' else e[::-1])], primary=p, mq0=z, exact=x, added=int(t in new))
key = lambda d: (int(re.sub(r'\D', '', d['chrom']) or 99), d['chrom'], d['start']); D = []
for lab, g in PICK:
    f = max((f for f, v in F.items() if any(g in names(*m[1:]) for m in v)), key=lambda f: len(F[f])); v = {(m[1], m[2], m[3][0][0], m[3][-1][1]): m for m in map(lambda m: told(*m), F[f]) if m}
    L = [d for d in (locus(*m) for m in v.values()) if d['primary']]; D.append(dict(name=lab, id=f, left=len(F[f]) - len(L), loci=sorted(L, key=key)))
    print(lab, f, 'left out', D[-1]['left'], 'of', len(F[f]))
    for d in D[-1]['loci']: print(lab, f, '/'.join(d['genes']) or '-', f"{d['chrom']}:{d['start']}-{d['end']}{d['strand']}", len(d['exons']), 'reads', d['primary'], d['mq0'], d['exact'], 'ADDED' if d['added'] else '')
json.dump(D, open(OUT, 'w'), separators=(',', ':'))

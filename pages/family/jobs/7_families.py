#!/usr/bin/env python3
"""7_families.py BAM final.gtf fam.copies.tsv OUT.json : tables/families.json, every locus of a few families side by side (human testis A119b, CHM13; user, 28 Dec 2026:
reads and exons mean something only next to the other loci of the family). PICK = one annotated gene per family, chosen as examples. The files hold spliced transcripts only (5_spliced.sbatch).
Locus = one row of fam.copies.tsv: its transcript (when that is not in the final GTF, the one there with most reads that shares an exon), the annotated genes that share two exons or half of the bases,
added = a candidate member. Left out and counted (left): loci without a transcript in the final GTF or without any read (user: things without reads are no part of the summary; a
locus whose reads have their primary alignment at an equal copy stays: that choice is arbitrary).
through = the transcript has two exons or more in each of two genes that do not overlap (a read-through); there only reads with bases in both count. nth / of: the annotation gives one name to several loci.
tied = every read fits another place equally well or better (ties.py). Reads: secondary = secondary alignments, primary = primary alignments on its strand that touch an exon; mq0 = of these, mapping quality 0; exact = exactly its introns."""
import csv, json, re, sys
from collections import defaultdict
import pysam, famtruth
from ties import tied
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
def on(c, st, e): return [(n, u) for _, n, u in sorted((u[0][0], n, u) for n, u in AN[c, st] if u[0][0] < e[-1][1] and u[-1][1] > e[0][0] and (sum(share([x], u) > 0 for x in e) > 1 or 2 * share(e, u) >= min(size(e), size(u))))]
names = lambda *m: [n for n, _ in on(*m)]
def locus(t, c, st, e):
    p = z = x = n2 = 0; g = on(c, st, e); two = [(a, b) for a in g for b in g if a[1][-1][1] <= b[1][0][0] and all(sum(share([y], u[1]) > 0 for y in e) > 1 for u in (a, b))]
    both = [u for _, u in two[0]] if two else [e]
    for r in B.fetch(c, e[0][0], e[-1][1]):
        if r.is_supplementary or rst(r) != st: continue
        b = blocks(r)
        if share(b, e) and all(share(b, u) for u in both):
            if r.is_secondary: n2 += 1; continue
            p += 1; z += r.mapping_quality == 0; x += intr(b) == intr(e)
    return dict(genes=[n for n, _ in (two[0] if st == '+' else two[0][::-1])] if two else [n for n, _ in g], through=int(bool(two)), chrom=c, start=e[0][0] + 1, end=e[-1][1], strand=st, exons=[b - a for a, b in (e if st == '+' else e[::-1])], primary=p, secondary=n2, mq0=z, exact=x, added=int(t in new))
key = lambda d: (int(re.sub(r'\D', '', d['chrom']) or 99), d['chrom'], d['start']); D = []
for lab, g in PICK:
    f = max((f for f, v in F.items() if any(g in names(*m[1:]) for m in v)), key=lambda f: len(F[f])); v = {(m[1], m[2], m[3][0][0], m[3][-1][1]): m for m in map(lambda m: told(*m), F[f]) if m}
    L = [{**d, 'model': m[1:]} for m, d in ((m, locus(*m)) for m in v.values()) if d['primary'] + d['secondary']]; D.append(dict(name=lab, id=f, left=len(F[f]) - len(L), loci=sorted(L, key=key)))
    for d in D[-1]['loci']:
        q = [x for x in D[-1]['loci'] if x['genes'] == d['genes'] != []]; d.update(nth=q.index(d) + 1, of=len(q)) if len(q) > 1 else None
    print(lab, f, 'left out', D[-1]['left'], 'of', len(F[f]))
    for d in D[-1]['loci']: print(lab, f, '/'.join(d['genes']) or '-', 'THROUGH' if d['through'] else '', d.get('nth', ''), d.get('of', ''), f"{d['chrom']}:{d['start']}-{d['end']}{d['strand']}", len(d['exons']), 'reads', d['primary'], d['secondary'], d['mq0'], d['exact'], 'ADDED' if d['added'] else '')
A = [d for f in D for d in f['loci']]
for d, t in zip(A, tied(BAM, [d.pop('model') for d in A])): d['tied'] = t
print('tied', [(f['name'], sum(d['tied'] for d in f['loci']), sum(not d['primary'] for d in f['loci'])) for f in D])
json.dump(D, open(OUT, 'w'), separators=(',', ':'))

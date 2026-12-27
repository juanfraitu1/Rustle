#!/usr/bin/env python3
"""3_loci.py LEDGER.tsv BAM dna.final.gtf default.final.gtf FLAIR.gtf ISOQUANT.gtf STRINGTIE.gtf OUT.json : tables/loci.json, the read tracks of the tab (human testis A119b, CHM13).
view   = the loci of the browser: the gene, its reads, the transcripts of every tool, and for an added transcript the relative that Rustle names
pairs  = the same reads at two copies: filled where the alignment is primary, outlined where it is secondary with the same ms score
added = by family-wise assembly after MCL (dna.final.gtf, RUSTLE_FAMILY_MEMBERS=dna); default = added by the default step (default.final.gtf)
random = 12 of the transcripts in added, the first 12 by md5 of their id (no choice by hand)
Reads are primary alignments, exon blocks only (deletions closed). At most MAXR are kept for drawing: first those with all introns of a transcript shown
(flag 2), then evenly spaced by position; coverage is of all."""
import csv, hashlib, json, re, sys
from collections import defaultdict
import pysam, famtruth
LED, BAM, *GT, OUT = sys.argv[1:]; MAXR = 40; B = pysam.AlignmentFile(BAM); NB = 240
VIEW = [('Transcript added', ['FAM86B1', 'ZNF679', 'SPANXA2', 'KRT6C', 'TSPY2']), ('Added by the default step only', ['KRT31', 'TBC1D3I', 'FAM86B2']), ('Same with and without', ['SPDYE4', 'RHCE']), ('No transcript with either', ['CEACAM7', 'BTNL3', 'KRT37'])]
PAIRS = [('RHOXF2', 'RHOXF2B'), ('PRY', 'PRY2')]
def gtf(p):
    ex, at = defaultdict(list), {}
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('exon', 'transcript'): continue
        t = re.search(r'transcript_id "([^"]+)"', f[8])[1]
        if f[2] == 'exon': ex[t].append((int(f[3]) - 1, int(f[4]))); at.setdefault(t, (f[0], f[6], ''))
        else: at[t] = (f[0], f[6], f[8])
    return {t: (at[t][0], at[t][1], sorted(e), at[t][2]) for t, e in ex.items()}
T, DF, FL, IQ, ST = map(gtf, GT); GENES = famtruth.load_cat(); led = {}
for r in csv.DictReader(open(LED), delimiter='\t'): led.setdefault(r['name'], r)
tag = lambda X: {t for t, v in X.items() if 'rescued "family"' in v[3]}
fam = tag(T); dft = {'default ' + t: DF[t] for t in tag(DF)}; R = {**T, **dft}; new = fam | set(dft)   # the same transcript can be in both
ov = lambda e, a, b: any(s < b and x > a for s, x in e)
def inwin(T, c, st, a, b, core=None):   # transcripts on the strand with an exon in the gene (core) or, without one, in the window
    p, q = core or (a, b); v = [(t, x[2]) for t, x in T.items() if x[0] == c and x[1] == st and ov(x[2], p, q)]
    return [[[s - a, e - a] for s, e in x] for t, x in sorted(v, key=lambda z: (z[1][0][0], z[1][-1][1]))]
def blocks(x):
    p = s = x.reference_start; e = []
    for o, k in x.cigartuples:
        if o == 3: e.append((s, p)); s = p + k
        if o in (0, 2, 3, 7, 8): p += k
    return e + [(s, p)]
rst = lambda x: '-' if x.is_reverse ^ (x.has_tag('ts') and x.get_tag('ts') == '-') else '+'
intr = lambda e: {(x[1], y[0]) for x, y in zip(e, e[1:])}
def carries(e, st, models):   # the read has every intron of a transcript; a single-exon one: an unspliced read over half of it
    return any(st == ms and (intr(m) <= intr(e) if len(m) > 1 else len(e) == 1 and 2 * (min(e[0][1], m[0][1]) - max(e[0][0], m[0][0])) >= m[0][1] - m[0][0]) for ms, m in models)
def track(c, a, b, models):
    v = [(blocks(x), rst(x), x.mapping_quality) for x in B.fetch(c, a, b) if not (x.is_secondary or x.is_supplementary)]
    v = [z for z in v if ov(z[0], a, b)]; w = (b - a) / NB; cov = [0] * NB
    for e, _, _ in v:
        for i in range(NB):
            m = a + (i + .5) * w; cov[i] += any(s <= m < q for s, q in e)
    n = len(v); v = sorted(((*z, carries(z[0], z[1], models)) for z in v), key=lambda z: (z[0][0][0], z[0][-1][1])); k = sum(z[3] for z in v)
    if n > MAXR:
        even = lambda q, m: [q[i * len(q) // m] for i in range(m)] if len(q) > m else q
        y = even([z for z in v if z[3]], MAXR * 3 // 4); v = sorted(y + even([z for z in v if not z[3]], MAXR - len(y)), key=lambda z: (z[0][0][0], z[0][-1][1]))
    return dict(n=n, carry=k, cov=cov, reads=[[[[s - a, e - a] for s, e in x], st, int(q == 0), int(k2)] for x, st, q, k2 in v])
def annot(c, a, b, only=None):   # genes in the window, both strands
    return [[g['name'], g['strand'], [[s - a, e - a] for s, e in famtruth._union(g['exons'])]] for g in GENES.values() if g['chrom'] == c and ov(g['exons'], a, b)]
def window(c, st, core, models):   # the gene plus the models on it, 4 % on each side
    a, b = core
    for e in models: a, b = min(a, e[0][0]), max(b, e[-1][1])
    if b - a > 4 * (core[1] - core[0]) + 20000: a, b = core[0] - 2000, core[1] + 2000   # a long read-through model is cut at the window
    m = int(.04 * (b - a)); return a - m, b + m
def locus(name, c, st, core, relof=None, show=None):
    here = {t: v[2] for t, v in R.items() if v[0] == c and v[1] == st and ov(v[2], *core)}
    a, b = window(c, st, core, [e for t, e in here.items() if t in new]); d = dict(name=name, chrom=c, strand=st, start=a, end=b, **track(c, a, b, [(st, e) for e in (show or here.values())]), genes=annot(c, a, b))
    off = {t: v for t, v in R.items() if t not in new}; add = {t: R[t] for t in fam}
    d.update(off=inwin(off, c, st, a, b, core), added=inwin(add, c, st, a, b, core), default=inwin(dft, c, st, a, b, core), FLAIR=inwin(FL, c, st, a, b, core), IsoQuant=inwin(IQ, c, st, a, b, core), StringTie=inwin(ST, c, st, a, b, core))
    if relof is None:
        k = [t for t in here if t in fam] or [t for t in here if t in dft]
        if k:
            r = re.search(r'family_like "([^"]+)"', R[k[0]][3])[1]; q = [t for t, v in R.items() if t == r or f'"{r}"' in v[3].split('family_like')[0]]
            if q:
                v = R[q[0]]; g = max(GENES.values(), key=lambda g: g['chrom'] == v[0] and g['strand'] == v[1] and sum(max(0, min(y, z) - max(x, w)) for x, y in v[2] for w, z in g['exons']))
                hit = g['chrom'] == v[0] and g['strand'] == v[1] and ov(g['exons'], v[2][0][0], v[2][-1][1])
                d['relative'] = locus(g['name'] if hit else 'relative', v[0], v[1], (v[2][0][0], v[2][-1][1]), True, [v[2]]); d['relative']['model'] = [[s - d['relative']['start'], e - d['relative']['start']] for s, e in v[2]]
    return d
def place(n):
    m = re.fullmatch(r'(\S+):(\d+)-(\d+)([+-])', led[n]['locus']); return m[1], m[4], (int(m[2]) - 1, int(m[3]))
D = dict(view=[[g, [locus(n, *place(n)) for n in v]] for g, v in VIEW], pairs=[], random=[])
for p in PAIRS:
    w = []
    for n in p:
        c, st, core = place(n); m = int(.05 * (core[1] - core[0])); a, b = core[0] - m, core[1] + m; q = {}
        for x in B.fetch(c, *core):
            if x.is_supplementary or rst(x) != st: continue
            q.setdefault(x.query_name, (blocks(x), x.get_tag('ms'), x.is_secondary))
        w.append((n, c, st, a, b, q))
    s, t = w[0][5], w[1][5]; names = [n for n in s if n in t and s[n][1] == t[n][1] and s[n][2] != t[n][2]]; prim = lambda q: sum(not v[2] for v in q.values())
    names.sort(key=lambda n: (s[n][2], s[n][0][0][0]))
    D['pairs'].append(dict(shared=len(names), copies=[dict(name=n, chrom=c, strand=st, start=a, end=b, primaries=prim(q), exons=[[x - a, y - a] for x, y in famtruth._union([g for g in GENES.values() if g['name'] == n and g['chrom'] == c][0]['exons'])],
        reads=[[[[x - a, y - a] for x, y in q[r][0]], int(q[r][2])] for r in names[:MAXR]]) for n, c, st, a, b, q in w]))
for t in sorted(fam, key=lambda t: hashlib.md5(t.encode()).hexdigest())[:12]:
    c, st, e, _ = R[t]; d = locus('', c, st, (e[0][0], e[-1][1]), True, [e])
    for k in ('FLAIR', 'IsoQuant', 'StringTie', 'off', 'default'): d.pop(k)
    d['added'] = [[[s - d['start'], x - d['start']] for s, x in e]]; D['random'].append(d)
D['n_added'] = len(fam); json.dump(D, open(OUT, 'w'), separators=(',', ':'))
for g, v in D['view']:
    for d in v: print(g, d['name'], d['end'] - d['start'], 'reads', d['n'], 'carry', d['carry'], {k: len(d[k]) for k in ('off', 'added', 'default', 'FLAIR', 'IsoQuant', 'StringTie')}, 'rel', d.get('relative', {}).get('name'), d.get('relative', {}).get('n'))
for p in D['pairs']: print(p['shared'], [(c['name'], c['primaries']) for c in p['copies']])
for d in D['random']: print(d['chrom'], d['start'], d['strand'], d['end'] - d['start'], 'reads', d['n'], 'carry', d['carry'], 'ex', len(d['added'][0]), [(g[0], g[1]) for g in d['genes']])

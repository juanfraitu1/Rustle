#!/usr/bin/env python3
"""3_loci.py LEDGER.tsv BAM dna.final.gtf default.final.gtf FLAIR.gtf ISOQUANT.gtf STRINGTIE.gtf dna.fam.copies.tsv GENOME.fa OUT.json : tables/loci.json, the read tracks of the tab (human testis A119b, CHM13).
view   = the loci of the browser: the gene, its reads, the transcripts of every tool
         family = the other loci: members of the same family in dna.fam.copies.tsv (default step: the relative Rustle names), at most NREL, loci of the
         assembly before added ones, then by matching bases (minimap2 asm20, transcript v transcript); links, match, aligned, shared = exon against exon (exons.py)
pairs  = the same reads at two copies, those that touch an annotated exon of the gene: filled where the alignment is primary, outlined where it is secondary with the same ms score
added = by family-wise assembly after MCL (dna.final.gtf, RUSTLE_FAMILY_MEMBERS=dna); default = added by the default step (default.final.gtf)
other = in "family": at most three other transcripts of the assembly on the same exons, most reads first (user's question, 27 Dec 2026: "should we also have emitted ..."); more = how many there are
primed = places in `default` of the transcripts with the label primed "1"; after = the 20 genome bases behind the 3' end of the first of them
random = 12 of the transcripts in added that share two or more exons with another locus of their family (n_shared of n_added), the first 12 by md5 of their id
The GTFs and dna.fam.copies.tsv hold spliced transcripts only (5_spliced.sbatch); another locus is drawn only when two or more exons are shared (user, 27 Dec 2026).
Reads are primary alignments, exon blocks only (deletions closed). At most MAXR are kept for drawing: first those with all introns of a transcript shown
(flag 1; 2 = these introns and no other, at most half of the drawing), then evenly spaced by position; coverage is of all.
Only reads and annotated genes on the strand of the locus (strand of a read: ts for spliced reads, else its alignment; reads whose splice signals lie on the other strand are left out too)."""
import csv, hashlib, json, os, re, subprocess, sys, tempfile
from collections import defaultdict
import pysam, famtruth
from exons import match
from ties import tied
LED, BAM, *GT, COP, FA, OUT = sys.argv[1:]; MAXR = 40; NREL = 4; FX = pysam.FastaFile(FA); B = pysam.AlignmentFile(BAM); NB = 240
VIEW = [('Candidate member', ['FAM86B1', 'ZNF679', 'KRT6C', 'TSPY2']), ('Candidate member in Rustle’s default run only', ['KRT31', 'TBC1D3I']), ('In the main assembly', ['SPDYE4', 'RHCE'])]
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
def exact(e, st, models): return len(e) > 1 and any(st == ms and intr(m) == intr(e) for ms, m in models)   # the introns of a transcript and no other
def against(c, e, st):   # more introns with GT-AG / GC-AG on the other strand than on st
    n = [0, 0]
    for p, q in intr(e):
        m = (FX.fetch(c, p, p + 2) + FX.fetch(c, q - 2, q)).upper(); n[0] += m in ('GTAG', 'GCAG'); n[1] += m in ('CTAC', 'CTGC')
    return n[st == '+'] > n[st == '-']
def track(c, st, a, b, models, MAXR=MAXR):   # sec 1 = no primary alignment here: the secondary ones are drawn (user's comment, 28 Dec 2026: 'how can there be transcripts with 0 reads')
    get = lambda sec: [z for z in ((blocks(x), rst(x), x.mapping_quality) for x in B.fetch(c, a, b) if x.is_secondary == sec and not x.is_supplementary) if z[1] == st and ov(z[0], a, b) and not against(c, z[0], st)]
    v = get(False); sec = 0 if v else 1; v = v or get(True); w = (b - a) / NB; cov = [0] * NB
    for e, _, _ in v:
        for i in range(NB):
            m = a + (i + .5) * w; cov[i] += any(s <= m < q for s, q in e)
    n = len(v); v = sorted(((*z, carries(z[0], z[1], models) + exact(z[0], z[1], models)) for z in v), key=lambda z: (z[0][0][0], z[0][-1][1])); k = sum(z[3] > 0 for z in v)
    if n > MAXR:
        even = lambda q, m: [q[i * len(q) // m] for i in range(m)] if len(q) > m else q
        y = even([z for z in v if z[3] == 2], MAXR // 2); y += even([z for z in v if z[3] == 1], MAXR * 3 // 4 - len(y)); v = sorted(y + even([z for z in v if not z[3]], MAXR - len(y)), key=lambda z: (z[0][0][0], z[0][-1][1]))
    return dict(n=n, sec=int(sec and n > 0), carry=k, cov=cov, reads=[[[[s - a, e - a] for s, e in x], rs, int(q == 0), int(k2)] for x, rs, q, k2 in v])
def annot(c, st, a, b):   # genes in the window on the strand of the locus
    return [[g['name'], g['strand'], [[s - a, e - a] for s, e in famtruth._union(g['exons'])]] for g in GENES.values() if g['chrom'] == c and g['strand'] == st and ov(g['exons'], a, b)]
def window(c, st, core, models):   # the gene plus the models on it, 4 % on each side
    a, b = core
    for e in models: a, b = min(a, e[0][0]), max(b, e[-1][1])
    if b - a > 4 * (core[1] - core[0]) + 20000: a, b = core[0] - 2000, core[1] + 2000   # a long read-through model is cut at the window
    m = int(.04 * (b - a)); return a - m, b + m
MEM = defaultdict(list)   # family -> (transcript, contig, strand, exons)
for r in csv.DictReader(open(COP), delimiter='\t'): MEM[r['family_id']].append((r['tid'], r['chrom'], r['strand'], sorted((int(x), int(y)) for x, y in (e.split('-') for e in r['exons'].split(',')))))
meet = lambda x, y: x[1] == y[1] and x[3][0][0] < y[3][-1][1] and y[3][0][0] < x[3][-1][1]
def exons(m):   # sequences and places of the exons, 5' to 3'
    d = -1 if m[2] == '-' else 1; v = [FX.fetch(m[1], s, e).upper() for s, e in m[3]]
    return [q[::-1].translate(str.maketrans('ACGT', 'TGCA')) if d < 0 else q for q in v][::d], m[3][::d]
seq = lambda m: ''.join(exons(m)[0])   # spliced, in transcript direction
def near(t, ms):   # member -> matching bases of the best alignment, same strand only
    out = {}
    with tempfile.TemporaryDirectory() as d:
        for n, v in (('t', [t]), ('m', ms)): open(f'{d}/{n}.fa', 'w').write(''.join(f'>{i}\n{seq(m)}\n' for i, m in enumerate(v)))
        paf = subprocess.run(['minimap2', '-cx', 'asm20', '--eqx', '-N', '500', '-p', '0', f'{d}/m.fa', f'{d}/t.fa'], capture_output=True, text=True, check=True).stdout
    for f in (l.split('\t') for l in paf.splitlines()):
        if f[4] == '+': out[int(f[5])] = max(out.get(int(f[5]), 0), int(f[9]))
    return out
def links(t, m):   # matching bases, aligned bases, [exons of t shared, exons of t], stretches [a, b, member a, member b] on the chromosome
    (x, ex), (y, ey) = exons(t), exons(m); hit, there, B = match(x, y); G = []; B = [b for b in B if hit[b[0]] or there[b[3]]]   # no stray hits inside exons that do not match
    for i, (s, e) in enumerate(ex):   # a gap under 60 bases is no intron: its two sides count as one exon
        if i and min(abs(s - ex[i - 1][1]), abs(ex[i - 1][0] - e)) < 60: G[-1].append(i)
        else: G.append([i])
    n = sum(2 * sum(len(x[i]) for i in g if hit[i]) >= sum(len(x[i]) for i in g) for g in G)
    on = lambda e, st, a, b: [e[1] - b, e[1] - a] if st == '-' else [e[0] + a, e[0] + b]
    return sum(b[6] for b in B), sum(b[7] for b in B), [n, len(G)], [on(ex[b[0]], t[2], b[1], b[2]) + on(ey[b[3]], m[2], b[4], b[5]) for b in B]
def gene(c, st, e):   # annotated gene that shares most exon bases, if they are half of the transcript or half of the gene
    v = [(sum(max(0, min(y, z) - max(x, w)) for x, y in e for w, z in famtruth._union(g['exons'])), g['name'], g) for g in GENES.values() if g['chrom'] == c and g['strand'] == st]
    n, name, g = max(v, key=lambda z: z[:2]); size = lambda q: sum(y - x for x, y in q)
    return name if 2 * n >= min(size(e), size(famtruth._union(g['exons']))) else ''
def others(c, st, e, a, not_=()):   # the other spliced transcripts of the assembly that overlap an exon of e, most reads first
    v = [(-int(re.search(r'reads "(\d+)"', x[3])[1]), t, x[2]) for t, x in T.items() if t not in not_ and x[0] == c and x[1] == st and any(ov(x[2], *y) for y in e) and x[2] != e]
    return dict(more=len(v), other=[[[s - a, z - a] for s, z in x] for _, _, x in sorted(v)[:3]])
SAME = {(c, st, tuple(sorted(intr(e)))) for c, st, e, _ in T.values()}
def told(t, m):   # the family table can name a model that the assembly does not report (TSPY9P): then the reported one there that shares most exons with t, then most reads
    if (m[1], m[2], tuple(sorted(intr(m[3])))) in SAME: return m, 1
    v = [(q, x[0], x[1], x[2]) for q, x in T.items() if x[0] == m[1] and x[1] == m[2] and any(ov(x[2], *y) for y in m[3])]
    v = max(v, key=lambda z: (links(t, z)[2][0], int(re.search(r'reads "(\d+)"', T[z[0]][3])[1]), z[0]), default=None)
    return (v, 1) if v and links(t, v)[2][0] > 1 else (m, 0)
def family(tid, d, k=NREL):   # the other loci of the family of transcript tid, drawn beside it
    c, st, e, at = R[tid]; t = (tid, c, st, e); f = re.search(r'family_id "([^"]+)"', at)
    if f: f = f[1]; ms = [m for m in MEM[f] if not meet(t, m)]
    else:   # default step: the relative that Rustle names
        x = re.search(r'family_like "([^"]+)"', at)[1]; ms = [(q, v[0], v[1], v[2]) for q, v in R.items() if q == x or f'"{x}"' in v[3].split('family_like')[0]][:1]
    ms = [m for m in ms if len(m[3]) > 1]
    if not ms: return
    L = near(t, ms); o = sorted(range(len(ms)), key=lambda i: (i not in L, ms[i][0] in fam, -L.get(i, 0), ms[i][0])); pick = []; rep = {}
    for i in o:
        if len(pick) < k and i in L and not any(meet(ms[i], ms[j]) for j in pick) and links(t, ms[i])[2][0] > 1: ms[i], rep[i] = told(t, ms[i]); pick.append(i)
    if not pick: return
    d['family'] = dict(id=f or '', n=len(ms), model=[[s - d['start'], x - d['start']] for s, x in e], **others(c, st, e, d['start'], {tid.removeprefix('default ')}), loci=[])
    for i in pick:
        q, c2, s2, e2 = ms[i]; a, b = e2[0][0], e2[-1][1]; m = int(.04 * (b - a)); a, b = a - m, b + m; nm, al, sh, lk = links(t, ms[i])
        d['family']['loci'].append(dict(name=gene(c2, s2, e2), chrom=c2, strand=s2, start=a, end=b, added=int(q in fam), reported=rep[i], match=nm, aligned=al, shared=sh, **others(c2, s2, e2, a, {q}), model=[[s - a, x - a] for s, x in e2],
            links=[[p - d['start'], r - d['start'], s - a, x - a] for p, r, s, x in lk], **track(c2, s2, a, b, [(s2, e2)], 14)))
def locus(name, c, st, core, relof=None, show=None):
    here = {t: v[2] for t, v in R.items() if v[0] == c and v[1] == st and ov(v[2], *core)}
    a, b = window(c, st, core, [e for t, e in here.items() if t in new]); d = dict(name=name, chrom=c, strand=st, start=a, end=b, **track(c, st, a, b, [(st, e) for e in (show or here.values())]), genes=annot(c, st, a, b))
    off = {t: v for t, v in R.items() if t not in new}; add = {t: R[t] for t in fam}
    pr = [[[s - a, x - a] for s, x in R[t][2]] for t in here if t in dft and 'primed "1"' in R[t][3]]
    if pr: p = pr[0][-1][1] + a if st == '+' else pr[0][0][0] + a; s = FX.fetch(c, p, p + 20) if st == '+' else FX.fetch(c, p - 20, p)[::-1].translate(str.maketrans('ACGTacgt', 'TGCAtgca')); d['after'] = s.upper()
    d.update(off=inwin(off, c, st, a, b, core), added=inwin(add, c, st, a, b, core), default=inwin(dft, c, st, a, b, core), FLAIR=inwin(FL, c, st, a, b, core), IsoQuant=inwin(IQ, c, st, a, b, core), StringTie=inwin(ST, c, st, a, b, core))
    if pr: d['primed'] = [i for i, e in enumerate(d['default']) if e in pr]
    if relof is None:
        for t in sorted(t for t in here if t in fam) or sorted(t for t in here if t in dft):   # the first whose family or relative is in the assembly
            if 'family' not in d: family(t, d)
    return d
def place(n):
    m = re.fullmatch(r'(\S+):(\d+)-(\d+)([+-])', led[n]['locus']); return m[1], m[4], (int(m[2]) - 1, int(m[3]))
D = dict(view=[[g, [locus(n, *place(n)) for n in v]] for g, v in VIEW], pairs=[], random=[])
for p in PAIRS:
    w = []
    for n in p:
        c, st, core = place(n); m = int(.05 * (core[1] - core[0])); a, b = core[0] - m, core[1] + m; q = {}
        ex = famtruth._union([g for g in GENES.values() if g['name'] == n and g['chrom'] == c][0]['exons'])
        for x in B.fetch(c, *core):
            if x.is_supplementary or rst(x) != st: continue
            e = blocks(x)   # not a read that lies wholly in an intron: PRY has 24, 20 of them internally primed at one run of A in the genome
            if any(ov(e, *y) for y in ex): q.setdefault(x.query_name, (e, x.get_tag('ms'), x.is_secondary))
        w.append((n, c, st, a, b, q, ex))
    s, t = w[0][5], w[1][5]; names = [n for n in s if n in t and s[n][1] == t[n][1] and s[n][2] != t[n][2]]; prim = lambda q: sum(not v[2] for v in q.values())
    names.sort(key=lambda n: (s[n][2], s[n][0][0][0]))
    D['pairs'].append(dict(shared=len(names), copies=[dict(name=n, chrom=c, strand=st, start=a, end=b, primaries=prim(q), exons=[[x - a, y - a] for x, y in ex],
        reads=[[[[x - a, y - a] for x, y in q[r][0]], int(q[r][2])] for r in names[:MAXR]]) for n, c, st, a, b, q, ex in w]))
D['n_shared'] = 0
for t in sorted(fam, key=lambda t: hashlib.md5(t.encode()).hexdigest()):
    c, st, e, _ = R[t]
    d = dict(start=0); family(t, d, 1); D['n_shared'] += 'family' in d
    if 'family' not in d or len(D['random']) == 12: continue
    d = locus('', c, st, (e[0][0], e[-1][1]), True, [e]); family(t, d, 1)
    for k in ('FLAIR', 'IsoQuant', 'StringTie', 'off', 'default', 'primed', 'after'): d.pop(k, None)
    d['added'] = [[[s - d['start'], x - d['start']] for s, x in e]]; D['random'].append(d)
V = [d for _, v in D['view'] for d in v if 'family' in d] + D['random']; K = []   # tied = all reads of the drawn transcript fit another place as well (ties.py)
for d in V: K += [(d, d, d['family']['model'])] + [(q, q, q['model']) for q in d['family']['loci']]
for (d, _, _), t in zip(K, tied(BAM, [(q['chrom'], q['strand'], [(s + q['start'], x + q['start']) for s, x in m]) for _, q, m in K])): d['tied'] = t
D['n_added'] = len(fam); json.dump(D, open(OUT, 'w'), separators=(',', ':'))
for g, v in D['view']:
    for d in v: print(g, d['name'], d['end'] - d['start'], 'reads', d['n'], 'carry', d['carry'], {k: len(d[k]) for k in ('off', 'added', 'default', 'FLAIR', 'IsoQuant', 'StringTie')}, 'family', d.get('family', {}).get('id'), d.get('family', {}).get('n'), [(x['name'], x['n'], x['carry'], x['added'], x['match'], x['aligned'], x['shared']) for x in d.get('family', {}).get('loci', [])])
for p in D['pairs']: print(p['shared'], [(c['name'], c['primaries']) for c in p['copies']])
for d in D['random']: print(d['chrom'], d['start'], d['strand'], d['end'] - d['start'], 'reads', d['n'], 'carry', d['carry'], 'ex', len(d['added'][0]), [(g[0], g[1]) for g in d['genes']], [(x['name'], x['n'], x['added'], x['match'], x['aligned']) for x in d.get('family', {}).get('loci', [])])

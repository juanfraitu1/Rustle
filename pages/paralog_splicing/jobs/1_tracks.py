#!/usr/bin/env python3
"""1_tracks.py SNAP RUN_DIR REPLICATE.calls.tsv BAM GENOME.fa GENES.gff.gz FAI_NAMES OUT.json : the loci of the tab (human testis A119b, CHM13).
SNAP = the frozen scripts of register rows 1802-1804 (tools/, bench/crosscopy/); RUN_DIR = r1802_crosscopy_sites/run/A119b.
Drawn: EVERY call of class LARGE that could be tested in two or more other people (row 2209), none left out.
u / s = the paralog that uses the junction more / less. Reads = primary alignments with an intron at the shared splice site; at most MAXR, taken evenly
after sorting by the intron used, so the drawing keeps the proportions. Coordinates run 5' to 3', introns are cut to GAP units (key x).
Site strengths and the search within 6 bases when no read carries the junction at one paralog: as in site_cause.py; checked against x.sites.tsv."""
import collections, csv, gzip, json, math, os, re, sys
SNAP, RUN, REP, BAM, FA, GFF, NAMES, OUT = sys.argv[1:]
sys.path[:0] = [f'{SNAP}/bench/crosscopy', f'{SNAP}/tools', f'{SNAP}/bench/famwise_eval']
import pysam, calls as K, sites as S, site_cause as Q
from psi_family import load_introns, site_index, site_of, load_pair_records
MAXR, GAP, FLANK, SLIP = 30, 70, 220, 6
x = f'{RUN}/x'; tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t')); key = lambda r: (r['family'], r['anchor'], r['col_anchor'], r['col_other'])
rep = {key(r): r for r in tsv(REP) if r['cls'] == 'LARGE'}; site = {key(r): r for r in tsv(f'{x}.sites.tsv')}
C = [c for c in K.load_calls(f'{x}.fam.psi.tsv') if c[:4] in rep]; assert len(C) == len(rep)
dump = load_introns(f'{x}.psi.introns.tsv'); idx = site_index(dump); cp = K.copies(f'{x}.fam.psi.tsv')
rec = load_pair_records(f'{x}.fam.loci.gated.paf', {m: i[1] for c in C for m, i in ((c.u, c.u_intron), (c.s, c.s_intron))})
fa = pysam.FastaFile(FA); pw = S.sample_pwms(f'{x}.gtf', FA); B = pysam.AlignmentFile(BAM)
nm = dict(l.split()[:2] for l in open(NAMES)); G = collections.defaultdict(list); par = {}   # contig names NC_ -> chr
for l in gzip.open(GFF, 'rt'):
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[0] not in nm: continue
    a = dict(z.split('=', 1) for z in f[8].split(';') if '=' in z)
    if f[2] == 'exon' and a.get('gene'): G[(nm[f[0]], f[6])].append((int(f[3]), int(f[4]), a['gene']))
def gene(c, st, a, b):   # the annotated gene with most exon bases inside the paralog's locus, same strand
    n = collections.Counter(); seen = set()
    for p, q, g in G[(c, st)]:
        if q > a and p < b and (p, q, g) not in seen: seen.add((p, q, g)); n[g] += min(q, b) - max(p, a)
    return n.most_common(1)[0][0] if n else ''
def blocks(r):
    p = s = r.reference_start; e = []
    for o, k in r.cigartuples:
        if o == 3: e.append((s, p)); s = p + k
        if o in (0, 2, 3, 7, 8): p += k
    return e + [(s, p)]
def end_site(i, anchor, search):   # strength, shift, sequence of the end the intron does not share
    first = (anchor == 'donor') == (i[1] == '-'); o = []
    for d in (sorted(range(-SLIP, SLIP + 1), key=abs) if search else [0]):
        q = S.other_end(fa, (i[0], i[1], i[2] + d, i[3]) if first else (i[0], i[1], i[2], i[3] + d), anchor)
        if q: o.append((S.score(pw[1] if anchor == 'donor' else pw[0], q), S.canonical(q, anchor), -abs(d), q))
    m = max(o); return round(m[0], 2), m[3]
def side(c, mem, key_i, kset, anchor):
    ch, st, *_ = key_i; an = site_of(key_i, anchor); pos = an[3]; inn = idx[an]; tot = sum(dump[i][2] for i in inn) or 1; R = []
    for r in B.fetch(ch, pos - 2, pos + 1):
        if r.is_secondary or r.is_supplementary: continue
        e = blocks(r)
        for (_, p), (q, _) in zip(e, e[1:]):
            i = (ch, st, p + 1, q)
            if site_of(i, anchor)[3] == pos and (r.is_reverse ^ (r.has_tag('ts') and r.get_tag('ts') == '-')) == (st == '-'): R.append((i, e, int(r.mapping_quality == 0))); break
    n = len(R); big = [i for i in inn if dump[i][2] >= max(3, .03 * tot)] + [key_i]; lo, hi = min(i[2] for i in big) - 1 - FLANK, max(i[3] for i in big) + FLANK
    R.sort(key=lambda z: (z[0] not in kset, z[0][2:], z[1])); R = [R[k * n // MAXR] for k in range(MAXR)] if n > MAXR else R
    cut = lambda e: [(max(a, lo), min(b, hi)) for a, b in e if b > lo and a < hi]
    keep = []   # stretches drawn to scale: exons of the drawn reads and 25 bases on each side of every drawn junction
    for a, b in sorted([t for _, e, _ in R for t in cut(e)] + [(t - 25, t + 25) for i in big for t in (i[2] - 1, i[3])]):
        if keep and a <= keep[-1][1] + GAP: keep[-1][1] = max(b, keep[-1][1])
        else: keep.append([a, b])
    def X(p):
        o = 0
        for k, (a, b) in enumerate(keep):
            if p < a: return o - GAP + GAP * (p - keep[k - 1][1]) / (a - keep[k - 1][1]) if k else 0
            if p <= b: return o + p - a
            o += b - a + GAP
        return o - GAP
    W = X(keep[-1][1]); f = (lambda p: round(W - X(p), 1)) if st == '-' else (lambda p: round(X(p), 1)); seg = lambda a, b: sorted((f(a), f(b)))
    genes = collections.defaultdict(set); a0, b0 = map(int, mem.rsplit(':', 1)[1].split('-'))
    for p, q, g in G[(ch, st)]:
        if q > lo and p < hi: genes[g].update([(max(p - 1, lo), min(q, hi))])
    def union(v):
        o = []
        for a, b in sorted(v):
            if o and a <= o[-1][1]: o[-1][1] = max(b, o[-1][1])
            else: o.append([a, b])
        return [seg(*t) for t in o]
    z = cp[tuple(c[:4])][mem]
    return dict(gene=gene(ch, st, a0, b0), chrom=ch, strand=st, locus=[a0, b0], intron=[key_i[2], key_i[3]], key=seg(key_i[2] - 1, key_i[3]), anchor=f(pos - 1 if pos == key_i[2] else pos), w=round(W, 1),
                n=n, psi=z.point, lo=z.lo, hi=z.hi, certain=z.reads, genes=[[g, union(v)] for g, v in sorted(genes.items())],
                reads=[[[seg(*t) for t in cut(e)], int(i in kset), q0] for i, e, q0 in R],
                introns=[[seg(i[2] - 1, i[3]), int(i in kset), dump[i][2]] for i in sorted(big[:-1], key=lambda i: -dump[i][2])])
out = []
for c in sorted(C, key=lambda c: (-c.gap, c[:4])):
    s, r = site[c[:4]], rep[c[:4]]; U, V = side(c, c.u, c.u_intron, c.u_set, c.anchor), side(c, c.s, c.s_intron, c.s_set, c.anchor); un = lambda i: not dump.get(i, (0, 0, 0, 0))[3]
    pairs, _, _ = Q.compared(c, dump, idx, rec); rows = []
    for k, p in enumerate([(c.u_intron, c.s_intron)] + sorted(pairs, key=lambda p: -sum(dump.get(i, (0,) * 4)[2] for i in p))):
        a, b = (end_site(i, c.anchor, un(p[0]) or un(p[1])) for i in p); rows.append([a, b, [dump.get(i, (0,) * 4)[2] for i in p]])
    if rows and s['dA'] != 'nan':   # the drawing must carry the scored numbers
        ad = lambda j: rows[0][j][0] - (max(q[j][0] for q in rows[1:]) if rows[1:] else 0); assert abs(ad(0) - ad(1) - float(s['dA'])) < .05, (c[:4], ad(0) - ad(1), s['dA'])
    ppl = [[n, *v] for n, *v in zip(r['replicates'].split(','), *(map(int, r[k].split(',')) for k in ('inc_u', 'skip_u', 'inc_s', 'skip_s')))]
    out.append(dict(id=':'.join(c[:4]), other='acceptor' if c.anchor == 'donor' else 'donor', gap=round(c.gap, 3), identity=float(s['pair_identity']), verdict=s['verdict_1'], dA=None if s['dA'] == 'nan' else float(s['dA']), sites=rows[:3], n_sites=len(rows), people=ppl, fdr=float(r['fdr']), u=U, s=V))
json.dump(out, open(OUT, 'w'), separators=(',', ':'))
for d in out: print(d['id'], d['u']['gene'], d['s']['gene'], d['u']['n'], d['s']['n'], d['u']['psi'], d['s']['psi'], d['verdict'], d['u']['w'], d['s']['w'], sep='\t')

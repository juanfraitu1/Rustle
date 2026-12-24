#!/usr/bin/env python3
"""Row 2619 tests T1-T5 (PREREG.md). analyze.py OUTDIR ; reads the products of run.sbatch."""
import csv, os, re, sys, zipfile, json, bisect, statistics as st, collections as C
import xml.etree.ElementTree as ET
H = os.path.expanduser('~/'); O = sys.argv[1]; os.makedirs(O, exist_ok=True); R = {}
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def say(k, v): R[k] = v; print(k, '=', v)
def comps(nodes, edges):
    p = {n: n for n in nodes}
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for a, b in edges:
        if a in p and b in p: p[f(a)] = f(b)
    g = C.defaultdict(set)
    for n in nodes: g[f(n)].add(n)
    return list(g.values())
def med(v): return round(st.median(v), 2), round(st.mean(v), 2)

# ---- T1 the published table
N = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'; z = zipfile.ZipFile(H + 'ThesisVault/Papers/Soto_supps/Soto_supplement.xlsx')
ss = [''.join(t.text or '' for t in si.iter(N + 't')) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
def col(r):
    n = 0
    for ch in re.match('[A-Z]+', r)[0]: n = n * 26 + ord(ch) - 64
    return n - 1
def sheet(k):
    for row in ET.fromstring(z.read(f'xl/worksheets/sheet{k}.xml')).iter(N + 'row'):
        d = {}
        for c in row:
            v = c.find(N + 'v')
            if v is not None: d[col(c.get('r'))] = ss[int(v.text)] if c.get('t') == 's' else v.text
        yield [d.get(i, '') for i in range(19)]
def norm(v):
    try: return f'{float(v):.6g}'
    except ValueError: return v.strip()
S = tsv(H + 'Rustle/bench/soto/soto_famCN_S1C.tsv'); hdr = list(S[0])
x = [r for r in sheet(4)]; assert x[1] == hdr
a, b = C.Counter(tuple(map(norm, r)) for r in x[2:] if r[2]), C.Counter(tuple(norm(r[h] or '') for h in hdr) for r in S)
say('T1 rows in table / in our copy / differing', (sum(a.values()), sum(b.values()), sum((a - b).values()) + sum((b - a).values())))
E = {r['Gene ID']: r for r in S if r['In Table S1 (SD98 gene set)'] == 'Yes'}
FAM = C.defaultdict(set)
for r in S:
    if r['In Table S1 (SD98 gene set)'] == 'Yes': FAM[r['Family ID']].add(r['Gene ID'])
say('T1 eligible genes', len(E)); say('T1 rows with several families among eligible', sum(1 for v in C.Counter(r['Gene ID'] for r in S if r['Gene ID'] in E).values() if v > 1))
say('T1 ids ID_ / Unassigned_', (sum(k.startswith('ID_') for k in FAM), sum(k.startswith('Unassigned') for k in FAM)))
allfam = C.Counter(r['Family ID'] for r in S if r['Family ID'].startswith('ID_')); say('T1 table: families, of 2-3 rows', (len(allfam), sum(v in (2, 3) for v in allfam.values())))
F = {k: v for k, v in FAM.items() if len(v) >= 2 and k.startswith('ID_')}; of = {g: k for k, v in F.items() for g in v}
sz = C.Counter(len(v) for v in F.values()); say('families with >= 2 eligible members, members', (len(F), len(of))); say('families of 2-3 eligible', sz[2] + sz[3]); say('eligible members in ID_ families', sum(len(v) for k, v in FAM.items() if k.startswith('ID_')))
bt = {g: r['Biotype'] for g, r in E.items()}; cod = {g for g in E if bt[g] == 'protein_coding'}; name = {r['Gene ID']: r['Gene Name'] for r in S}; ensg = {r['Gene ID']: r['ENSEMBL'].split('.')[0] for r in S}
comp = C.Counter(min(2, len(v & cod)) for v in F.values()); say('families by number of coding members 0 / 1 / 2+', (comp[0], comp[1], comp[2])); say('members coding / pseudogene', (len(cod & of.keys()), len(of.keys() - cod)))

# ---- genes of CAT v4
I = H + 'ws/soto_inputs/'; ex = C.defaultdict(list); chrom = {}; strand = {}; gb = {}; gen = {}; ens = {}
for l in open(I + 'cat_v4.bed'):
    f = l.rstrip('\n').split('\t'); g = f[18]; s = int(f[1]); chrom[g] = f[0]; strand[g] = f[5]; gb[g] = f[19]; gen[g] = f[12]; ens[g] = f[20].split('.')[0]
    ex[g] += [(s + int(o), s + int(o) + int(q)) for q, o in zip(f[10].strip(',').split(','), f[11].strip(',').split(','))]
def merge(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
ex = {g: merge(v) for g, v in ex.items()}; span = {g: (v[0][0], v[-1][1]) for g, v in ex.items()}
rt = {l.strip() for l in open(H + 'data/denovo_eval/chm13_readthrough.ids')}
UN = {'unprocessed_pseudogene', 'transcribed_unprocessed_pseudogene', 'translated_unprocessed_pseudogene'}
auto = lambda g: chrom[g] not in ('chrX', 'chrY', 'chrM')
elig = {g for g in ex if (gb[g] == 'protein_coding' or gb[g] in UN) and auto(g) and g not in rt} | set(E)

# ---- T2 one condition relaxed at a time. Compara family = component of within-species paralogues (gene tree without the super-tree links)
par = C.defaultdict(dict)
with open(H + 'data/denovo_eval/paralogs.tsv') as fh:
    next(fh)
    for l in fh:
        a, b, t, age = l.rstrip('\n').split('\t')
        if b and t in ('within_species_paralog', 'gene_split'): par[a][b] = par.setdefault(b, {})[a] = age
v4c = {ens[g] for g in ex if gb[g] == 'protein_coding' and g not in rt}
def compara(ages=None): return comps(v4c, ((a, b) for a in par if a in v4c for b, t in par[a].items() if b in v4c and (ages is None or t in ages)))
copies = C.defaultdict(set)
for g in ex:
    if gb[g] == 'protein_coding' and g not in rt: copies[ens[g]].add(g)      # CAT copies of one Ensembl gene are one tree leaf
PT = [set().union(*(copies[e] for e in c)) for c in compara()]; ptof = {g: p for p in PT for g in p}
probe = sorted(g for g in cod & of.keys() if g in ptof); say('T2 probe genes: coding members of a family, in Ensembl', len(probe))
def edges(p): return [tuple(l.split()[:2]) for l in list(open(p))[1:]]
rung = {'published': {g: F[of[g]] for g in of}}
rec = C.defaultdict(set)
for r in tsv(H + 'ws/soto_rust/runA/a.soto.families.tsv'):
    if r['gene_id'] in E: rec[r['family_id']].add(r['gene_id'])
rung['recipe rebuilt'] = {g: v for v in rec.values() for g in v}
deg = {}
for lab, f, ok in (('no copy number', 'sd98', set(E)), ('SD 90 %', 'sd90', elig), ('no SD condition', 'all', elig)):
    ed = [(a, b) for a, b in edges(f + '.edges.tsv') if a in ok and b in ok]; c = comps(ok, ed); rung[lab] = {g: v for v in c for g in v}
    d = C.defaultdict(set); [(d[a].add(b), d[b].add(a)) for a, b in ed]; deg[lab] = d; say(f'T2 {lab}: largest component', max(map(len, c)))
rung['protein family'] = ptof
lad = []
for k, m in rung.items():
    v = [len(m.get(g, {g})) for g in probe]; row = [k, *med(v), sum(q <= 3 for q in v)]
    if k in deg: row += list(med([1 + len(deg[k][g]) for g in probe]))
    lad.append(row); print('T2', row)
R['ladder'] = lad
say('T2 coding only: median, mean of coding members in the Soto family', med([len(F[of[g]] & cod) for g in probe]))
exact = lambda m, ok=None: sum(1 for v in F.values() if (m.get(next(iter(v)), set()) & set(E)) == v)
say('exact families rebuilt', exact(rung['recipe rebuilt'])); say('exact families, no copy number', exact(rung['no copy number']))

# ---- what the recipe can see of a gene: exons lying whole inside SD98
sd = C.defaultdict(list)
for l in open('sd98.bed'): c, s, e = l.split()[:3]; sd[c].append((int(s), int(e)))
def whole(c, s, e):
    v = sd[c]; i = bisect.bisect_right(v, (s, 1 << 60)) - 1
    return i >= 0 and v[i][0] <= s and e <= v[i][1]
seen = {g: (sum(whole(chrom[g], s, e) for s, e in ex[g]), len(ex[g]), sum(e - s for s, e in ex[g] if whole(chrom[g], s, e)) / sum(e - s for s, e in ex[g])) for g in of}
say('members with every exon inside SD98 / part / one exon only (of multi-exon)', (sum(a == b for a, b, _ in seen.values()), sum(a < b for a, b, _ in seen.values()), sum(a == 1 and b > 1 for a, b, _ in seen.values())))
say('  same, coding members: whole, part', (sum(seen[g][0] == seen[g][1] for g in cod & of.keys()), sum(seen[g][0] < seen[g][1] for g in cod & of.keys())))
say('families with a member only partly inside SD98', sum(any(seen[g][0] < seen[g][1] for g in v) for v in F.values()))

# ---- T3 pieces
bych = C.defaultdict(list)
for g in of: bych[chrom[g]].append(g)
hits = C.defaultdict(lambda: C.defaultdict(list)); ql = {}
for l in open('cds.paf'):
    f = l.rstrip('\n').split('\t'); q, c = f[0], f[5]; ql[q] = int(f[1])
    if c not in bych: continue
    s, e = int(f[7]), int(f[8]); ts = [g for g in bych[c] if strand[g] == f[4] and span[g][0] < e and s < span[g][1]]
    if not ts: continue
    qs, qe = int(f[2]), int(f[3]); m = mm = 0; blocks = []; qp = qs if f[4] == '+' else int(f[1]) - qe; tp = s; cg = next(t[5:] for t in f[12:] if t.startswith('cg:Z:')); qb = []
    nm = int(next(t[5:] for t in f[12:] if t.startswith('NM:i:'))); al = 0; gaps = 0
    for n, op in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if op in 'M=X': blocks.append((tp, tp + n)); qb.append((qp, qp + n)); tp += n; qp += n; al += n
        elif op == 'I': qp += n; gaps += n
        else:
            tp += n
            if op == 'D': gaps += n
    if 1 - (nm - gaps) / al < 0.90: continue
    if f[4] == '-': qb = [(int(f[1]) - b, int(f[1]) - a) for a, b in qb]
    for g in ts:
        if q == g or (chrom.get(q) == c and strand.get(q) == f[4] and span[q][0] < span[g][1] and span[g][0] < span[q][1]): continue
        ov = sum(max(0, min(b, y) - max(a, x)) for a, b in blocks for x, y in ex[g])
        if ov >= 30: hits[g][q].append((ov, qb))
piece = {}
for g in of:
    c = []
    for q, v in hits[g].items():
        if v: c.append((max(o for o, _ in v), q, sum(b - a for a, b in merge([i for _, qb in v for i in qb])) / ql[q]))
    if c:
        t = max(o for o, _, _ in c); o, q, cv = max((k for k in c if k[0] >= .9 * t), key=lambda k: ql[k[1]]); piece[g] = (q, min(1, cv), [[round(a / ql[q], 3), round(min(1, b / ql[q] - .005), 3)] for a, b in merge([(a, b + ql[q] // 200) for _, qb in hits[g][q] for a, b in qb])])
cl = lambda v: 'whole' if v >= .9 else 'part' if v >= .5 else 'half or less'
def table(gs): c = C.Counter(cl(piece[g][1]) if g in piece else 'none' for g in gs); return {k: c[k] for k in ('whole', 'part', 'half or less', 'none')}
say('T3 all members', table(of)); say('T3 coding members', table(cod & of.keys())); say('T3 pseudogene members', table(of.keys() - cod))
wr = [g for g in of if g in piece]; say('T3 pieces, share of members with a coding relative', round(sum(piece[g][1] < .9 for g in wr) / len(wr), 3)); say('T3 half or less, share', round(sum(piece[g][1] < .5 for g in wr) / len(wr), 3))
say('T3 families with at least one piece / with a relative', (sum(any(g in piece and piece[g][1] < .9 for g in v) for v in F.values()), sum(any(g in piece for g in v) for v in F.values())))
say('T3 families where every member with a relative is a piece', sum(any(g in piece for g in v) and all(piece[g][1] < .9 for g in v if g in piece) for v in F.values()))
say('T3 parent gene of the pieces: same Soto family / other Soto family / not in a Soto family', tuple(C.Counter('same' if of.get(piece[g][0]) == of[g] else 'other' if piece[g][0] in of else 'out' for g in wr if piece[g][1] < .9)[k] for k in ('same', 'other', 'out')))
rf = lambda g: ql.get(g, 0); ctl = [(rf(g) / max(map(rf, f & cod))) for f in F.values() for g in f & cod if len(f & cod) > 1 and rf(g)]
sdg = set(E); cc = [rf(g) / max(map(rf, p)) for p in PT if len(p) > 1 and not p & sdg for g in p if rf(g)]
f5 = lambda v: (len(v), round(st.median(v), 2), round(sum(q < .5 for q in v) / len(v), 3))
say('T3 control, CDS / longest CDS of the family (n, median, share under half): Soto coding', f5(ctl)); say('T3 control: Compara families without an SD98 gene', f5(cc))
for n in 'SRGAP2C SRGAP2B SRGAP2 FRMPD2B ARHGAP11B NOTCH2NLA NOTCH2 GTF2IRD2B CROCCP2 TBC1D3 PMS2CL HYDIN2 CHRFAM7A FAM72B'.split():
    for g in of:
        if name[g] == n: print('  ex', n, of[g], seen[g][:2], round(seen[g][2], 2), (gen.get(piece[g][0]) or piece[g][0], name.get(piece[g][0]), round(piece[g][1], 2)) if g in piece else None)

# ---- T5 one origin
two = [v for v in F.values() if len({ensg[g] for g in v if g in cod and g in ptof}) >= 2]; say('T5 families with 2+ coding genes in Ensembl', len(two)); say('T5 of these inside one Compara family', sum(len({id(ptof[g]) for g in v if g in cod and g in ptof}) == 1 for v in two))
ORD = ['Homo sapiens', 'Homininae', 'Hominidae', 'Hominoidea', 'Catarrhini', 'Simiiformes', 'Haplorrhini', 'Primates', 'Euarchontoglires', 'Boreoeutheria', 'Eutheria', 'Theria', 'Mammalia', 'Amniota', 'Tetrapoda', 'Sarcopterygii', 'Euteleostomi', 'Gnathostomata', 'Vertebrata', 'Chordata', 'Bilateria', 'Opisthokonta']
eg = C.defaultdict(set); [eg[ensg[g]].add(of.get(g, g)) for g in cod]
ageall, agein, agejoin = C.Counter(), C.Counter(), C.Counter()
for a in par:
    if a in eg or a in v4c:
        for b, t in par[a].items():
            if a in eg and b in v4c: ageall[t] += .5 if b in eg else 1
            if a < b and a in eg and b in eg: agein[t] += 1; agejoin[t] += bool(eg[a] & eg[b])
R['age'] = [(t, ageall[t], agein[t], agejoin[t]) for t in ORD if ageall[t]]; [print('T5 age', r) for r in R['age']]

# ---- T4 which evidence recovers a family complete and alone
def recover(groups, vis):
    idx = C.defaultdict(list)
    for q in groups:
        q = frozenset(q & E.keys())
        for g in q: idx[g].append(q)
    strict = sum(any(q == v for q in idx[next(iter(v))]) for v in F.values()); len_f = [v & vis for v in F.values() if len(v & vis) >= 2]
    return strict, sum(any(q & vis == v for q in idx[next(iter(v))]) for v in len_f), len(len_f)
T4 = {}
best = None
for i in range(1, len(ORD) + 1):
    p = [set().union(*(copies[e] for e in c)) for c in compara(set(ORD[:i]))]; r = recover(p, cod); best = max(best or (r, ''), (r, ORD[i - 1]), key=lambda k: (k[0][1], k[0][0]))
T4['protein, whole tree'] = recover(PT, cod); T4[f'protein, best age cut ({best[1]})'] = best[0]
# Rustle's RNA families: locus -> gene by exon overlap on the strand, CHM13 v2.0
A = H + 'ws/page_refresh_2026-12-22/steps/all/'; v2 = C.defaultdict(list)
for r in tsv(H + 'work/jfim/rustle_data/annotation/chm13v2.0_CAT_Liftoff.genes.tsv'):
    if r['gene_id'] in E: v2[r['chrom'], r['strand']].append((r['gene_id'], [tuple(map(int, k.split('-'))) for k in r['exon_blocks'].split(',')]))
def gene(c, sd_, bl):
    o = [(sum(max(0, min(b, y) - max(a, x)) for a, b in bl for x, y in e), g) for g, e in v2[c, sd_] if e[0][0] < bl[-1][1] and bl[0][0] < e[-1][1]]
    o = [k for k in o if k[0] > 0]; return max(o)[1] if o else None
rf_ = C.defaultdict(set); nl = 0
for r in tsv(A + 'g.fam.copies.tsv'):
    g = gene(r['chrom'], r['strand'], sorted(tuple(map(int, k.split('-'))) for k in r['exons'].split(','))); rf_[r['family_id']].add(g or r['tid'])
rust = list(rf_.values()); vis = set(open(H + 'Rustle/pages/soto/tables/a1.s1c').read().split()) & E.keys()
say('T4 members with a Rustle model in testis', len(vis & of.keys())); say('T4 families with 0 / 1 / 2+ members modelled', tuple(C.Counter(min(2, len(v & vis)) for v in F.values())[k] for k in (0, 1, 2)))
inr = {g: q for q in rust for g in q}
say('T4 members in a Rustle family', len(inr.keys() & of.keys())); say('T4 Soto families with 2+ members in Rustle families; of these in ONE Rustle family', (sum(len(v & inr.keys()) >= 2 for v in F.values()), sum(len(v & inr.keys()) >= 2 and len({id(inr[g]) for g in v if g in inr}) == 1 for v in F.values())))
say('T4 size of the Rustle family holding a Soto member (median, mean) / Soto family of the same genes', (med([len(inr[g]) for g in of if g in inr]), med([len(F[of[g]]) for g in of if g in inr])))
T4['RNA, Rustle testis families'] = recover(rust + [{g} for g in vis - inr.keys()], vis)
T4['genome sequence, no copy number'] = recover(list({id(v): v for v in rung['no copy number'].values()}.values()), set(E))
T4['full recipe'] = recover(list(rec.values()), set(E))
for k, v in T4.items(): print('T4', k, 'strict', v[0], 'of', len(F), round(v[0] / len(F), 3), '| lenient', v[1], 'of', v[2], round(v[1] / max(1, v[2]), 3))
R['T4'] = T4
# ---- shared domain
if os.path.exists('pfam/pfam.tsv') and os.path.getsize('pfam/pfam.tsv') > 1e5:
    pf = C.defaultdict(set)
    for l in open('pfam/pfam.tsv'):
        k = l.rstrip('\n').split('\t')
        if len(k) > 1 and k[1]: pf[k[0]].add(k[1])
    import random; random.seed(1)
    def dom(fams): return [bool(pf[a] & pf[b]) for v in fams for w in [sorted({ens[g] for g in v if g in ens} & pf.keys())] if len(w) > 1 for a, b in [random.sample(w, 2)]]
    allp = sorted(pf.keys() & v4c); d1 = dom(PT); d2 = [bool(pf[a] & pf[b]) for a, b in (random.sample(allp, 2) for _ in range(5000))]
    say('domain: one random pair per Compara family sharing a Pfam domain (n, share)', (len(d1), round(st.mean(d1), 3))); say('domain: random gene pairs', round(st.mean(d2), 4))
    say('domain: members of Soto families with any Pfam domain annotated', (sum(ensg[g] in pf and g in cod for g in of), len(of))); say('domain: Soto families with 2+ members with a domain', sum(sum(ensg[g] in pf and g in cod for g in v) >= 2 for v in F.values()))
# ---- added after the first results (post hoc)
fw = [(k, len({ensg[g] for g in v & cod if g in ptof}), v) for k, v in F.items()]; fw = [(k, n, v) for k, n, v in fw if n]
pe = {g: {ens[x] for x in ptof[g]} for g in ptof}
sup = C.defaultdict(set)
with open(H + 'data/denovo_eval/paralogs.tsv') as fh:
    next(fh)
    for l in fh:
        a, b, t, _ = l.rstrip('\n').split('\t')
        if b and a in v4c and b in v4c: sup[a].add(b)
rows = []
for k, n, v in fw:
    c = [g for g in v & cod if g in ptof]; rows.append((k, len(v), n, max(len(pe[g]) for g in c), max(1 + len(sup[ensg[g]]) for g in c)))
say('PH per family with a coding member: n; Soto eligible; Soto genes coding; protein family genes; all paralogues (median, mean)', (len(rows), *[med([r[i] for r in rows]) for i in (1, 2, 3, 4)]))
say('PH protein family v Soto coding genes: larger / equal / smaller', (sum(r[3] > r[2] for r in rows), sum(r[3] == r[2] for r in rows), sum(r[3] < r[2] for r in rows)))
say('PH same with all paralogues', (sum(r[4] > r[2] for r in rows), sum(r[4] == r[2] for r in rows), sum(r[4] < r[2] for r in rows)))
R['fam_sizes'] = rows
pc = [g for g in wr if piece[g][1] < .9]; psd = [g for g in of if g not in cod and g in piece]
say('PH pieces: all exons inside SD98 / part', (sum(seen[g][0] == seen[g][1] for g in pc), sum(seen[g][0] < seen[g][1] for g in pc)))
out = [g for g in pc if piece[g][0] not in of]; say('PH parents outside: on X/Y, in S1C as singleton or lone, not in S1C', (sum(not auto(piece[g][0]) for g in out), sum(auto(piece[g][0]) and piece[g][0] in E for g in out), sum(auto(piece[g][0]) and piece[g][0] not in E for g in out)))
say('PH distinct parent genes outside', len({piece[g][0] for g in out})); say('PH coding / pseudogene among pieces', (sum(g in cod for g in pc), sum(g not in cod for g in pc)))
say('PH pseudogene members: piece share, half-or-less share', (round(sum(piece[g][1] < .9 for g in psd) / len(psd), 3), round(sum(piece[g][1] < .5 for g in psd) / len(psd), 3)))
say('PH ceilings: families with every member coding / every member with a Rustle model', (sum(v <= cod for v in F.values()), sum(v <= vis for v in F.values())))
say('PH pieces if whole >= 0.8', round(sum(piece[g][1] < .8 for g in wr) / len(wr), 3))
alt = {}
for g in of:
    c = [(max(o for o, _ in v), q, sum(b - a for a, b in merge([i for _, qb in v for i in qb])) / ql[q]) for q, v in hits[g].items() if v]
    if c: alt[g] = max(c)[2]
say('PH parent = best hit, not longest: piece share all / pseudogenes / coding', tuple(round(sum(alt[g] < .9 for g in z) / len(z), 3) for z in ([*alt], [g for g in alt if g not in cod], [g for g in alt if g in cod])))
say('PH family-weighted: mean share of pieces per family', round(st.mean(sum(piece[g][1] < .9 for g in v if g in piece) / sum(g in piece for g in v) for v in F.values() if any(g in piece for g in v)), 3))
ncbi = C.defaultdict(set)
for r in tsv(H + 'ws/annot_related/chm13.related.relations.tsv'):
    if r['relation'] == 'pseudogene_of': ncbi[r['gene_a']].add(r['name_b']); ncbi[r['gene_b']].add(r['name_a'])
chk = [g for g in psd if ncbi[g]]; say('PH NCBI parent = ours / checked', (sum(gen.get(piece[g][0]) in ncbi[g] for g in chk), len(chk)))
nn = [v for v in F.values() if (rung['no copy number'][next(iter(v))] & set(E)) != v]; say('PH families only right with copy number', len([v for v in F.values() if (rung['no copy number'][next(iter(v))] & set(E)) != v and (rung['recipe rebuilt'].get(next(iter(v)), set()) & set(E)) == v]))
inS = {r['Gene ID'] for r in S}; anyx = lambda q: any(whole(chrom[q], a, b) for a, b in ex[q])
say('PH parents outside every family: absent from the whole published table; of those with no exon in SD98', (sum(piece[g][0] not in inS for g in out), sum(piece[g][0] not in inS and not anyx(piece[g][0]) for g in out)))
pf_ = {k: [piece[g] for g in v if g in piece] for k, v in F.items()}
allp_ = [k for k, v in F.items() if all(g in piece and piece[g][1] < .9 and of.get(piece[g][0]) != k for g in v)]
say('PH families made only of pieces, whole gene outside the family; members', (len(allp_), sum(len(F[k]) for k in allp_))); say('  of these, parent not in any Soto family for every member', sum(all(piece[g][0] not in of for g in F[k]) for k in allp_)); say('  of these with one single parent gene', sum(len({piece[g][0] for g in F[k]}) == 1 for k in allp_))
say('  coding members among them', sum(g in cod for k in allp_ for g in F[k]))
spl = C.defaultdict(set); [spl[gen[piece[g][0]]].add(of[g]) for g in pc]; say('PH genes whose pieces sit in 2+ Soto families', (sum(len(v) > 1 for v in spl.values()), len(spl)))
P = {}
for q in {piece[g][0] for g in pc}:
    rel = sorted({gen[x] for x in ptof.get(q, ()) if x != q and gen[x] != gen[q]})
    m = [[of[g], name[g], bt[g] == 'protein_coding', round(piece[g][1], 3), piece[g][2]] for g in of if g in piece and piece[g][0] == q and piece[g][1] < .9]
    P.setdefault(gen[q], {'aa': ql[q] // 3 - 1, 'fam': of.get(q, ''), 'rel': rel[:8], 'nrel': len(rel), 'm': []})['m'] += m
for v in P.values(): v['m'].sort(key=lambda r: (int(r[0][3:]), -r[3], r[1]))
R['pieces'] = P
# ---- Amendment 1: length of the members, and the families of the whole genes
tl = C.defaultdict(int)
for l in open(I + 'cat_v4.bed'):
    f = l.split('\t'); tl[f[18]] = max(tl[f[18]], sum(int(q) for q in f[10].strip(',').split(',')))
rat = lambda gs: [tl[g] / tl[piece[g][0]] for g in gs]; q3 = lambda v: (len(v), round(st.median(v), 3), round(sum(x < .5 for x in v) / len(v), 3), round(sum(x < 1 for x in v) / len(v), 3))
say('L1 length / whole gene (n, median, under half, shorter): all with a relative', q3(rat(wr))); say('L1 pieces', q3(rat(pc))); say('L1 pseudogene members', q3(rat(psd))); say('L1 coding members', q3(rat([g for g in wr if g in cod])))
say('L1 bp, median: pieces, their whole genes', (st.median([tl[g] for g in pc]), st.median([tl[piece[g][0]] for g in pc])))
say('L1 coding sequence carried, aa median: pieces, whole', (round(st.median([piece[g][1] * ql[piece[g][0]] / 3 for g in pc])), round(st.median([ql[piece[g][0]] / 3 for g in pc]))))
R['len_hist'] = {k: [sum(b / 10 <= min(x, 1.0999) < (b + 1) / 10 for x in rat(v)) for b in range(11)] for k, v in (('pseudo', psd), ('coding', [g for g in wr if g in cod]))}; print(R['len_hist'])
hg = {}
for r in tsv(H + 'data/denovo_eval/hgnc_complete_set.txt'):
    if r['ensembl_gene_id']: hg[r['ensembl_gene_id']] = r['gene_group'].strip('"')
par1 = {ens[piece[g][0]] for g in pc}; tests = {'any paralogue': lambda e: bool(sup[e]), 'close paralogue': lambda e: any(b in v4c for b in par.get(e, {})), 'HGNC gene group': lambda e: bool(hg.get(e))}
for k, t in tests.items(): say(f'L2 {k}: whole genes of pieces (n, with, share), all coding genes', (len(par1), sum(map(t, par1)), round(sum(map(t, par1)) / len(par1), 3), round(sum(map(t, v4c)) / len(v4c), 3)))
F2 = lambda e: tests['any paralogue'](e) or tests['HGNC gene group'](e)
say('L2 either: whole genes, all coding', (sum(map(F2, par1)), round(sum(map(F2, par1)) / len(par1), 3), round(sum(map(F2, v4c)) / len(v4c), 3)))
say('L2 pieces whose whole gene has any paralogue / of', (sum(bool(sup[ens[piece[g][0]]]) for g in pc), len(pc)))
# paralogues that are not themselves copies in Soto's families
say('L2 whole genes with a paralogue outside Soto families', sum(any(all(x not in of for x in copies[b]) for b in sup[e]) for e in par1))
say('L2 the 78 piece-only families: whole gene(s) with a paralogue', sum(any(sup[ens[piece[g][0]]] for g in F[k]) for k in allp_))
e2n = {}
for g in gen: e2n.setdefault(ens[g], gen[g])
aa = C.defaultdict(int)
for g in ql: aa[gen[g]] = max(aa[gen[g]], ql[g] // 3 - 1)
agep = C.defaultdict(dict)
with open(H + 'data/denovo_eval/paralogs.tsv') as fh:
    next(fh)
    for l in fh:
        x, y, t, age = l.rstrip('\n').split('\t')
        if y and age in ORD: agep[x][y] = ORD.index(age)
for q in P:
    e = next(ens[piece[g][0]] for g in pc if gen[piece[g][0]] == q); inP = {m[1] for m in P[q]['m']}
    r = sorted({(agep[e].get(b, 99), e2n[b]) for b in sup[e] if e2n[b] != q and e2n[b] not in inP and aa[e2n[b]]}); P[q].pop('rel'); P[q].pop('nrel')
    P[q].update(par=[[n, aa[n]] for _, n in r[:5]], npar=len(r))
print({q: (P[q]['npar'], P[q]['par']) for q in 'BMS1 PMS2 SMG1 HERC2 SRGAP2 KMT2C NOS2 CHEK2 NF1 FRMPD2 ARHGAP11A PLA2G10 MAST2'.split()})
json.dump(R, open(O + '/result.json', 'w'), indent=1, default=str)
with open(O + '/members.tsv', 'w') as o:
    print('family', 'gene_id', 'name', 'biotype', 'famCN', 'exons', 'exons_in_SD98', 'share_in_SD98', 'parent', 'parent_family', 'share_of_parent_cds', 'rustle_model', 'compara_size', 'nocn_size', sep='\t', file=o)
    for k in F:
        for g in sorted(F[k]): p = piece.get(g); print(k, g, name[g], bt[g], E[g]['Median famCN'], seen[g][1], seen[g][0], round(seen[g][2], 3), gen.get(p[0]) if p else '', of.get(p[0], '') if p else '', round(p[1], 3) if p else '', int(g in vis), len(ptof[g]) if g in ptof else '', len(rung['no copy number'][g]), sep='\t', file=o)

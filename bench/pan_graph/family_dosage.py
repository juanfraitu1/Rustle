#!/usr/bin/env python3
"""Does a family's total expression follow its copy number across species (register 2315).

    family_dosage.py controls OUT.tsv TAG=GFF ...            genes named once in every annotation (protein coding, not LOC*)
    family_dosage.py count TAG BAM OUT.tsv --controls C.tsv --rows FAMILY=rows.tsv ...
    family_dosage.py score TAG=COUNTS.tsv ... [--min-species N]   gate, slope, spread (N = 4 unless given)
    family_dosage.py --selftest

Copies = rows of kind `member` in a copy table (`blocks_units.py famrows`). Reads of a family = distinct read names
with a primary alignment on any member row, so a read tied between copies is counted once whichever copy took it.
Counts are scaled by the median ratio over the control genes (DESeq's size factor)."""
import sys, csv, gzip, re, hashlib, math, collections, statistics as st

N_CONTROLS, GATE, MIN_SPECIES, MIN_READS, MIN_FOLD, MIN_FAMILIES, SEED = 2000, 0.80, 4, 20, 1.5, 15, 2315

def gff_genes(path):
    """-> {symbol: [(contig, start, end)]} of protein-coding gene lines"""
    out = collections.defaultdict(list)
    for l in (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)):
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'gene' or 'gene_biotype=protein_coding' not in f[8]: continue
        m = re.search(r'(?:^|;)gene=([^;\n]+)', f[8])
        if m: out[m.group(1)].append((f[0], int(f[3]), int(f[4])))
    return out

def controls(out, pairs):
    tags = [p.split('=', 1)[0] for p in pairs]; g = [gff_genes(p.split('=', 1)[1]) for p in pairs]
    ok = [n for n in g[0] if not n.startswith('LOC') and all(len(x.get(n, ())) == 1 for x in g)]
    ok = sorted(ok, key=lambda n: hashlib.md5(n.encode()).hexdigest())[:N_CONTROLS]
    with open(out, 'w') as w:
        w.write('gene\t' + '\t'.join(tags) + '\n')
        for n in ok: w.write(n + '\t' + '\t'.join('%s:%d-%d' % x[n][0] for x in g) + '\n')
    print(f'controls: {len(ok)} genes named once in all of {",".join(tags)}')

def names_on(bam, places):
    s = set()
    for c, a, b in places:
        if c not in bam.references: continue
        for r in bam.fetch(c, max(0, a - 1), b):
            if not (r.is_secondary or r.is_supplementary or r.is_unmapped): s.add(r.query_name)
    return s

def count(tag, bam_path, out, ctl, rows):
    import pysam
    bam = pysam.AlignmentFile(bam_path)
    with open(out, 'w') as w:
        w.write('unit\tkind\tcopies\treads\tper_copy\n')
        for r in csv.DictReader(open(ctl), delimiter='\t'):
            c, se = r[tag].rsplit(':', 1); a, b = map(int, se.split('-'))
            w.write(f"{r['gene']}\tcontrol\t1\t{len(names_on(bam, [(c, a, b)]))}\t.\n")
        for p in rows:
            fam, path = p.split('=', 1)
            pl = [(r['contig'], int(r['start']), int(r['end'])) for r in csv.DictReader(open(path), delimiter='\t') if r['species'] == tag and r['kind'] == 'member']
            per = [len(names_on(bam, [x])) for x in pl]
            w.write(f"{fam}\tfamily\t{len(pl)}\t{len(names_on(bam, pl))}\t{','.join(map(str, per)) or '.'}\n")

def spearman(x, y):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
            for k in range(i, j + 1): r[o[k]] = (i + j) / 2
            i = j + 1
        return r
    a, b = rk(x), rk(y); ma, mb = st.mean(a), st.mean(b)
    return sum((p - ma) * (q - mb) for p, q in zip(a, b)) / math.sqrt(sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b))

def size_factors(ctl, tags):
    full = [g for g in ctl if all(ctl[g][t] > 0 for t in tags)]
    return {t: st.median(ctl[g][t] / math.exp(st.mean(math.log(ctl[g][u]) for u in tags)) for g in full) for t in tags}

def slope(fams):
    """pooled within-family slope of log2 expression on log2 copies; fams = [[(x, y), ...], ...] already centred"""
    sxx = sum(x * x for f in fams for x, _ in f)
    return sum(x * y for f in fams for x, y in f) / sxx if sxx else float('nan')

def score(pairs, prnt=print):
    import random
    tags = [p.split('=', 1)[0] for p in pairs]; ctl = collections.defaultdict(dict); fam = collections.defaultdict(dict)
    for p in pairs:
        t = p.split('=', 1)[0]
        for r in csv.DictReader(open(p.split('=', 1)[1]), delimiter='\t'):
            if r['kind'] == 'control': ctl[r['unit']][t] = int(r['reads'])
            else: fam[r['unit']][t] = (int(r['copies']), int(r['reads']))
    lg = lambda v, sf: math.log2(v / sf + 0.5)
    sf = size_factors(ctl, tags); genes = sorted(ctl)
    rho = {(a, b): spearman([lg(ctl[g][a], sf[a]) for g in genes], [lg(ctl[g][b], sf[b]) for g in genes]) for a in tags for b in tags if a < b}
    med = {t: st.median(v for k, v in rho.items() if t in k) for t in tags}
    prnt('G0 control genes, Spearman per pair: ' + ', '.join(f'{a}-{b} {v:.3f}' for (a, b), v in sorted(rho.items())))
    keep = [t for t in tags if med[t] >= GATE]
    prnt(f'G0 species kept (median correlation >= {GATE}): {",".join(keep)}; dropped: {",".join(t for t in tags if t not in keep) or "none"}')
    if len(keep) < MIN_SPECIES: prnt(f'NOT JUDGED: fewer than {MIN_SPECIES} species pass the gate'); return None
    sf = size_factors(ctl, keep); prnt('size factors: ' + ', '.join(f'{t} {sf[t]:.3f}' for t in keep))
    csd = sorted((st.mean(lg(ctl[g][t], sf[t]) for t in keep), st.pstdev([lg(ctl[g][t], sf[t]) for t in keep])) for g in genes)
    tested, flat, rows = [], [], []
    for name, d in sorted(fam.items()):
        sp = [t for t in keep if d.get(t, (0, 0))[0] >= 1]
        if len(sp) < MIN_SPECIES or sum(d[t][1] >= MIN_READS for t in sp) < MIN_SPECIES: continue
        cn = [d[t][0] for t in sp]; y = [lg(d[t][1], sf[t]) for t in sp]; x = [math.log2(c) for c in cn]
        mx, my = st.mean(x), st.mean(y); sd = st.pstdev(y)
        near = sorted(csd, key=lambda c: abs(c[0] - my))[:20]; csdm = st.median(c[1] for c in near)
        rec = (name, [(a - mx, b - my) for a, b in zip(x, y)], sd, csdm)
        (tested if max(cn) / min(cn) >= MIN_FOLD else flat).append(rec)
        rows.append((name, len(sp), min(cn), max(cn), sd, csdm, 'varying' if max(cn) / min(cn) >= MIN_FOLD else 'constant'))
    prnt('family\tspecies\tmin_copies\tmax_copies\tsd_log2\tsd_matched_controls\tcopies')
    for r in rows: prnt('%s\t%d\t%d\t%d\t%.3f\t%.3f\t%s' % r)
    if len(tested) < MIN_FAMILIES: prnt(f'NOT JUDGED: {len(tested)} families with varying copy number (need {MIN_FAMILIES})'); return None
    b = slope([f[1] for f in tested]); rnd = random.Random(SEED)
    bs = sorted(slope([rnd.choice(tested)[1] for _ in tested]) for _ in range(2000)); lo, hi = bs[49], bs[1949]
    verdict = 'total conserved' if hi < 0.5 else 'total scales with copies' if lo > 0.5 else 'undetermined'
    prnt(f'T1 slope of log2 total on log2 copies, {len(tested)} families: {b:.3f} [{lo:.3f}, {hi:.3f}] -> {verdict}')
    ratio = st.median(f[2] for f in tested) / st.median(f[3] for f in tested)
    prnt(f'T2 median SD across species: families {st.median(f[2] for f in tested):.3f}, matched controls {st.median(f[3] for f in tested):.3f}, ratio {ratio:.2f} -> {"HOLDS" if ratio <= 1.5 else "FAILS"} (bar 1.5)')
    if flat: prnt(f'read: {len(flat)} families with constant copy number, median SD {st.median(f[2] for f in flat):.3f} (matched controls {st.median(f[3] for f in flat):.3f})')
    return b, lo, hi, ratio

def selftest():
    import tempfile, os, random
    rnd = random.Random(1); d = tempfile.mkdtemp(); tags = ['A', 'B', 'C', 'D', 'E']; depth = dict(zip(tags, (1, 2, 0.5, 1, 3)))
    cn = {f'F{i}': [rnd.choice((1, 2, 4, 8)) for _ in tags] for i in range(40)}
    for k in cn.values(): k[0], k[1] = 1, 8
    for mode, want in (('scale', 1.0), ('flat', 0.0)):
        ps = []
        for j, t in enumerate(tags):
            p = os.path.join(d, f'{mode}.{t}.tsv'); ps.append(f'{t}={p}')
            with open(p, 'w') as w:
                w.write('unit\tkind\tcopies\treads\tper_copy\n')
                for g in range(300): w.write(f'g{g}\tcontrol\t1\t{int((50 + 7 * g) * depth[t] * rnd.uniform(0.9, 1.1))}\t.\n')
                for f, k in cn.items(): w.write(f'{f}\tfamily\t{k[j]}\t{int(200 * depth[t] * (k[j] if mode == "scale" else 1) * rnd.uniform(0.9, 1.1))}\t.\n')
        b, lo, hi, ratio = score(ps, prnt=lambda *a: None)
        assert abs(b - want) < 0.1 and lo < want < hi + 0.1, (mode, b, lo, hi)
        assert (ratio > 1.5) == (mode == 'scale'), (mode, ratio)
    assert abs(spearman([1, 2, 3, 4], [10, 20, 30, 40]) - 1) < 1e-9 and abs(spearman([1, 2, 3], [3, 2, 1]) + 1) < 1e-9
    g = os.path.join(d, 'a.gff'); open(g, 'w').write('c1\tx\tgene\t5\t9\t.\t+\t.\tID=g1;gene=ABC;gene_biotype=protein_coding\nc1\tx\tgene\t50\t90\t.\t+\t.\tID=g2;gene=XYZ;gene_biotype=lncRNA\n')
    assert dict(gff_genes(g)) == {'ABC': [('c1', 5, 9)]}
    print('family_dosage selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] == 'controls': controls(a[1], a[2:])
    elif a and a[0] == 'count':
        i, j = a.index('--controls'), a.index('--rows'); count(a[1], a[2], a[3], a[i + 1], a[j + 1:])
    elif a and a[0] == 'score':
        if '--min-species' in a: MIN_SPECIES = int(a.pop(a.index('--min-species') + 1)); a.remove('--min-species')   # row 2320
        score(a[1:])
    else: sys.exit(__doc__)

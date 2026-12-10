#!/usr/bin/env python3
"""Row 2213: two haplotypes per gene from linked substitutions across isoforms; isoform use and junction use by haplotype.
    hap_phase.py collect GENES.gtf BAM CHROM OUT.tsv      OUT: locus, read, hap (0 | 1 | .), start, end, introns
    hap_phase.py judge PHASE.tsv MAT.tsv PAT.tsv          MAT / PAT = read <TAB> differences on that haplotype
    hap_phase.py report GENES.gtf BAM PREFIX THREADS [FAM_LOCI.tsv]      the pipeline's stage `haplotypes` (default of `all`)
report: genes overlapping a family locus of FAM_LOCI.tsv are left out. PREFIX.hap.reads.tsv.gz (gene, read, haplotype 0 | 1;
the numbers are per gene and say nothing across genes), PREFIX.hap.genes.tsv (reads per haplotype, phased sites, isoform use
by haplotype: chi-square, call at Bonferroni 0.05), PREFIX.hap.junctions.tsv (per intron, reads using it of those spanning
it, by haplotype: Fisher exact, Benjamini-Hochberg, call at q < 0.05 and a difference >= 0.3). Needs = / X in the CIGARs.
    hap_phase.py --selftest
Rules: docs/PREREG_haplotype_phase_2026-12-08.md."""
import sys, os, re, bisect, collections, hashlib
MIN_ALT, MIN_DEPTH, LO, HI, LINK, CAP, MAPQ = 5, 12, 0.2, 0.8, 3, 2000, 20
# a site joins only with a link score >= HAP_LINK that is >= HAP_LINK_SHARE of its linking reads. DEFAULT 0.8 (user 2026-12-08,
# row 2215: sites wrong by the parents' assemblies 348 + 421 -> 3 + 5, no reads lost); HAP_LINK_SHARE=0 = the rule before
LINK, LINK_SHARE = int(os.environ.get('HAP_LINK', LINK)), float(os.environ.get('HAP_LINK_SHARE', 0.8))


def phase(reads):
    """reads {name: ({pos: base}, [(start, end)] sorted blocks)} -> ({name: 0 | 1}, phased sites {pos: +1 | -1}, {pos: changed base});
    +1 = the changed base is on haplotype 0"""
    cnt = collections.Counter((p, b) for subs, _ in reads.values() for p, b in subs.items())
    cand = {}
    for (p, b), n in cnt.items():
        if n >= MIN_ALT and n > cnt.get((p, cand.get(p)), 0): cand[p] = b
    pos = sorted(cand); al = {}; depth = collections.Counter()          # al[name] = {pos: +1 changed | -1 reference}
    for q, (subs, bl) in reads.items():
        st = [a for a, _ in bl]; d = {}
        for p in pos[bisect.bisect_left(pos, bl[0][0]):bisect.bisect_left(pos, bl[-1][1])]:
            i = bisect.bisect_right(st, p) - 1
            if i < 0 or p >= bl[i][1]: continue
            depth[p] += 1
            if p not in subs: d[p] = -1
            elif subs[p] == cand[p]: d[p] = 1
        al[q] = d
    sites = {p for p in pos if depth[p] >= MIN_DEPTH and LO <= cnt[(p, cand[p])] / depth[p] <= HI}
    if not sites: return {}, {}, {}
    w = collections.defaultdict(lambda: collections.Counter()); wn = collections.defaultdict(lambda: collections.Counter())          # wn = reads covering both
    for d in al.values():
        k = [p for p in d if p in sites]
        for i in k:
            for j in k:
                if i != j: w[i][j] += d[i] * d[j]; wn[i][j] += 1
    ph = {max(sites, key=lambda p: (depth[p], -p)): 1}; score = collections.Counter(); tot = collections.Counter()
    last = next(iter(ph))
    while True:
        for j, v in w[last].items():
            if j not in ph: score[j] += ph[last] * v; tot[j] += wn[last][j]
        rest = [(abs(v), -j) for j, v in score.items() if j not in ph and abs(v) >= LINK and abs(v) >= LINK_SHARE * tot[j]]
        if not rest: break
        last = -max(rest)[1]; ph[last] = 1 if score[last] > 0 else -1
    hap = {}
    for q, d in al.items():
        s = sum(ph[p] * a for p, a in d.items() if p in ph)
        if s: hap[q] = 0 if s > 0 else 1
    return hap, ph, {p: cand[p] for p in ph}


def record(r):
    """pysam record with = / X -> (substitutions {pos: base}, blocks, introns)"""
    seq = r.query_sequence; ref = r.reference_start; q = 0; subs = {}; bl = []; intr = []; a = ref
    for op, n in r.cigartuples:
        if op in (0, 7): ref += n; q += n
        elif op == 8:
            for k in range(n): subs[ref + k] = seq[q + k]
            ref += n; q += n
        elif op in (1, 4): q += n
        elif op in (2, 3):
            if ref > a: bl.append((a, ref))
            if op == 3: intr.append((ref, ref + n))
            ref += n; a = ref
    if ref > a: bl.append((a, ref))
    return subs, bl, tuple(intr)


def family_spans(path):
    fam = collections.defaultdict(list)
    for l in (l for f in path.split(',') for l in open(f)) if path else ():          # several tables: A.tsv,B.tsv
        for x in l.split():
            m = re.fullmatch(r'(.+):(\d+)-(\d+)', x)
            if m: fam[m.group(1)].append((int(m.group(2)), int(m.group(3))))
    return fam


def collect(gtf, bam, chrom, out, fam=None):
    import pysam
    span = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[0] == chrom and f[2] == 'transcript':
            g = re.search(r'gene_id "([^"]*)"', f[8]).group(1); s = span.get(g, (10**12, 0)); span[g] = (min(s[0], int(f[3]) - 1), max(s[1], int(f[4])))
    G = sorted((a, b, g) for g, (a, b) in span.items() if not any(x <= b and a < y for x, y in (fam or {}).get(chrom, ()))); B = pysam.AlignmentFile(bam)
    dump = open(out + '.alleles', 'w') if os.environ.get('HAP_DUMP') else None
    with open(out + '.tmp', 'w') as w, open(out + '.sites', 'w') as sites:
        for i, (a, b, g) in enumerate(G):
            n = B.count(chrom, a, b); keep = CAP / max(1, n); reads = {}; meta = {}
            for r in B.fetch(chrom, a, b):
                if r.is_secondary or r.is_supplementary or r.mapping_quality < MAPQ or r.cigartuples is None: continue
                if any(x < r.reference_end and r.reference_start < y for x, y, h in G[max(0, i - 50):i + 50] if h != g): continue          # overlaps another gene
                if keep < 1 and int(hashlib.md5(r.query_name.encode()).hexdigest()[:8], 16) / 16**8 >= keep: continue
                subs, bl, intr = record(r); reads[r.query_name] = (subs, bl); meta[r.query_name] = (r.reference_start, r.reference_end, intr)
            if len(reads) < 20: continue
            hap, ph, alt = phase(reads); sites.writelines(f'{g}\t{chrom}\t{p + 1}\t{alt[p]}\t{0 if v > 0 else 1}\n' for p, v in sorted(ph.items()))
            if dump:          # per read its vote at each phased site: + = haplotype 0
                for q, (subs, bl) in reads.items():
                    v = [f'{p}:{ph[p] if subs.get(p) == alt[p] else -ph[p]}' for p in ph if (p not in subs or subs[p] == alt[p]) and any(x <= p < y for x, y in bl)]
                    if v: dump.write(f"{g}\t{q}\t{','.join(v)}\n")
            for q, (s, e, intr) in meta.items(): w.write(f"{g}\t{q}\t{hap.get(q, '.')}\t{s}\t{e}\t{';'.join(f'{x}-{y}' for x, y in intr) or '.'}\t{len(ph)}\n")
    os.replace(out + '.tmp', out)


def sitecheck(alleles, mat, pat):
    """row 2215: phased sites against the parents' assemblies, and the reads a wrongly phased site moves. ALLELES = collect with HAP_DUMP=1"""
    import statistics
    d = [dict(l.rstrip('\n').split('\t') for l in open(p)) for p in (mat, pat)]
    lab = lambda q: None if q not in d[0] or q not in d[1] or d[0][q] == d[1][q] else (0 if int(d[0][q]) < int(d[1][q]) else 1)
    per = collections.defaultdict(list); n = collections.Counter(); per_site = []
    for l in open(alleles):
        g, q, v = l.rstrip('\n').split('\t'); per[g].append((lab(q), {int(a): int(b) for a, b in (x.split(':') for x in v.split(','))}))
    side = lambda s: None if s == 0 else 0 if s > 0 else 1
    for g, rows in per.items():
        cnt = [collections.Counter(), collections.Counter()]
        for t, v in rows:
            h = side(sum(v.values()))
            if h is not None and t is not None: cnt[h][t] += 1
        if not sum(cnt[0].values()) or not sum(cnt[1].values()): n['genes not judged'] += 1; continue
        mj = [0 if c[0] >= c[1] else 1 for c in cnt]
        if mj[0] == mj[1]: n['genes not judged'] += 1; continue
        n['genes judged'] += 1; ok = collections.Counter(); bad = collections.Counter()
        for t, v in rows:
            if t is None: continue
            for p, x in v.items(): (ok if mj[side(x)] == t else bad)[p] += 1
        judged = [p for p in set(ok) | set(bad) if ok[p] + bad[p] >= 5]; W = {p for p in judged if bad[p] > ok[p]}
        n['sites judged'] += len(judged); n['sites wrong'] += len(W); n['reads assigned'] += sum(side(sum(v.values())) is not None for _, v in rows)
        if not W: continue
        n['genes with a wrong site'] += 1; m = 0
        for t, v in rows:
            a, b = side(sum(v.values())), side(sum(x for p, x in v.items() if p not in W))
            if a == b: continue
            m += 1; n['reads moved'] += 1
            if t is not None: n['moved reads with truth'] += 1; n['  right today'] += a is not None and mj[a] == t; n['  right without the wrong sites'] += b is not None and mj[b] == t
        per_site.append(m / len(W))
    for k in sorted(n): print(k, n[k])
    print(f"wrong sites {n['sites wrong']} of {n['sites judged']} = {n['sites wrong'] / max(1, n['sites judged']):.4f}; reads a wrong site moves: median {statistics.median(per_site) if per_site else 'NA'}, mean {sum(per_site) / max(1, len(per_site)):.1f} per site; moved {n['reads moved']} of {n['reads assigned']} assigned = {n['reads moved'] / max(1, n['reads assigned']):.5f}")


def table_p(tab):
    from scipy.stats import chi2_contingency
    isos = [i for i in set().union(*tab) if sum(t[i] for t in tab) >= 5]; m = [[t[i] for i in isos] for t in tab]
    if len(isos) < 2 or any(sum(r) < 5 for r in m): return None
    return chi2_contingency(m)[1]


def judge(phase_tsv, mat, pat):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'asj_o2')); import asj_o2 as A
    d = [dict(l.rstrip('\n').split('\t') for l in open(p)) for p in (mat, pat)]
    lab = lambda q: None if q not in d[0] or q not in d[1] or d[0][q] == d[1][q] else (0 if int(d[0][q]) < int(d[1][q]) else 1)          # 0 maternal, 1 paternal
    per = collections.defaultdict(list)
    for l in open(phase_tsv):
        g, q, h, s, e, intr, ns = l.rstrip('\n').split('\t')
        per[g].append((q, None if h == '.' else int(h), int(s), int(e), tuple(tuple(map(int, x.split('-'))) for x in intr.split(';')) if intr != '.' else (), int(ns)))
    n = collections.Counter(); maj = tot = 0; iso_c = []; iso_t = []; jc = []; jt = []
    for g, rows in per.items():
        n['genes'] += 1; n['reads'] += len(rows); n['reads assigned'] += sum(r[1] is not None for r in rows); n['genes with no phased site'] += rows[0][5] == 0
        T = {r[0]: lab(r[0]) for r in rows}; tc = collections.Counter(T.values()); both = tc[0] >= 5 and tc[1] >= 5; n['truth shows both parents'] += both
        hc = collections.Counter(r[1] for r in rows); two = hc[0] >= 5 and hc[1] >= 5; n['two haplotypes'] += two; n['truth both and two haplotypes'] += both and two
        if both:
            p = table_p([collections.Counter(r[4] for r in rows if T[r[0]] == h) for h in (0, 1)])
            if p is not None: iso_t.append(p)
            jt += [t['p'] for t in A.junction_tests([(T[r[0]], r[4], (r[2], r[3])) for r in rows])]
        if not two: continue
        cnt = [collections.Counter(T[r[0]] for r in rows if r[1] == h) for h in (0, 1)]
        if any(c[0] + c[1] == 0 for c in cnt): n['two haplotypes, one without a decided read'] += 1; continue
        mj = [0 if c[0] >= c[1] else 1 for c in cnt]; n['judged'] += 1; maj += sum(c[m] for c, m in zip(cnt, mj)); tot += sum(c[0] + c[1] for c in cnt); n['opposite majorities'] += mj[0] != mj[1]
        p = table_p([collections.Counter(r[4] for r in rows if r[1] == h) for h in (0, 1)])
        if p is not None: iso_c.append((p, table_p([collections.Counter(r[4] for r in rows if T[r[0]] == h) for h in (0, 1)]) if both else None, g))
        flip = -1 if mj[0] == 1 else 1          # cluster 0 = paternal: the truth's difference has the other sign
        tr = {t['intron']: t for t in A.junction_tests([(T[r[0]], r[4], (r[2], r[3])) for r in rows])} if mj[0] != mj[1] else {}
        jc += [(t, tr.get(t['intron']), flip, g) for t in A.junction_tests([(r[1], r[4], (r[2], r[3])) for r in rows])]
    for k in sorted(n): print(k, n[k])
    r = lambda a, b: f'{n[a]} of {n[b]} = {n[a] / max(1, n[b]):.3f}'
    print(f'H1 purity {maj} of {tot} = {maj / max(1, tot):.3f}; opposite majorities', r('opposite majorities', 'judged'))
    print('H2 recall', r('truth both and two haplotypes', 'truth shows both parents'))
    bar = 0.05 / max(1, len(iso_c)); sig = [t for t in iso_c if t[0] < bar]; ok = sum(t[1] is not None and t[1] < 0.01 for t in sig)
    print(f'H3 isoform use: tested {len(iso_c)} significant {len(sig)}; confirmed by the truth {ok} = {ok / max(1, len(sig)):.3f} | truth alone: tested {len(iso_t)} significant {sum(p < 0.05 / max(1, len(iso_t)) for p in iso_t)}')
    qs = A.bh([t[0]['p'] for t in jc]); calls = [(t, tt, f, g) for (t, tt, f, g), q in zip(jc, qs) if q < A.Q_MAX and abs(t['dpsi']) >= A.DPSI_MIN]
    okj = sum(tt is not None and tt['p'] < 0.05 and f * tt['dpsi'] * t['dpsi'] > 0 and abs(tt['dpsi']) >= 0.15 for t, tt, f, g in calls)
    qt = A.bh(jt) if jt else []
    print(f'H4 junctions: tested {len(jc)} calls {len(calls)} in {len({c[3] for c in calls})} genes; confirmed by the truth {okj} = {okj / max(1, len(calls)):.3f} | truth alone: tested {len(jt)} with q < 0.05 {sum(q < 0.05 for q in qt)}')
    for t, tt, f, g in sorted(calls, key=lambda c: c[0]['p'])[:int(os.environ.get('HAP_SHOW', 12))]: print('  ', g, t['intron'], f"used {t['u0']}/{t['s0']} v {t['u1']}/{t['s1']} p {t['p']:.2g}", 'truth', None if tt is None else f"{tt['u0']}/{tt['s0']} v {tt['u1']}/{tt['s1']} p {tt['p']:.2g}")


def usage(rows, min_reads=3):
    """rows of one gene (read, hap, start, end, introns, _) -> [(intron, used, spanning, used0, spanning0, used1, spanning1)] for introns on >= min_reads reads"""
    import numpy as np
    car = collections.Counter(j for r in rows for j in set(r[4])); keep = sorted(j for j, n in car.items() if n >= min_reads)
    if not keep: return []
    st = np.array([r[2] for r in rows]); en = np.array([r[3] for r in rows]); grp = np.array([-1 if r[1] is None else r[1] for r in rows]); out = []
    for j in keep:
        sp = (st <= j[0]) & (en >= j[1]); us = np.array([j in r[4] for r in rows])
        out.append((j, int(us.sum()), int(sp.sum()), int((us & (grp == 0)).sum()), int((sp & (grp == 0)).sum()), int((us & (grp == 1)).sum()), int((sp & (grp == 1)).sum())))
    return out


def report(gtf, bam, prefix, threads, fam_path=None, extra=None):
    """extra (`--extra`, passed by the pipeline since 2026-12-08): also PREFIX.hap.sites.tsv and PREFIX.hap.usage.tsv, the inputs of hap_compare.py"""
    if fam_path == '--extra': fam_path, extra = None, '--extra'
    import pysam, gzip, multiprocessing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'asj_o2')); import asj_o2 as A
    B = pysam.AlignmentFile(bam); n = 0
    for r in B.fetch(until_eof=True):          # the sites are the X operations: a BAM written without --eqx has none
        if r.cigartuples and not r.is_secondary:
            if any(op == 0 for op, _ in r.cigartuples): sys.exit(f'hap_phase: {bam} has M in its CIGARs; map with --eqx (= / X)')
            n += 1
            if n >= 200: break
    chroms = sorted({l.split('\t', 1)[0] for l in open(gtf) if not l.startswith('#')} & set(B.references), key=lambda c: -B.get_reference_length(c)); B.close()
    fam = family_spans(fam_path); d = prefix + '.hap.d'; os.makedirs(d, exist_ok=True)
    with multiprocessing.get_context('fork').Pool(max(1, min(int(threads), len(chroms) or 1))) as pool:
        pool.starmap(collect, [(gtf, bam, c, f'{d}/{i}.tsv', fam) for i, c in enumerate(chroms)], chunksize=1)
    genes = []; jun = []; nr = na = 0; ux = open(prefix + '.hap.usage.tsv', 'w') if extra else None
    if ux: ux.write('gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\n')
    with gzip.open(prefix + '.hap.reads.tsv.gz.tmp', 'wt') as w:
        w.write('gene\tread\thaplotype\n')
        for i, c in enumerate(chroms):
            per = collections.defaultdict(list)
            for l in open(f'{d}/{i}.tsv'):
                g, q, h, s, e, intr, ns = l.rstrip('\n').split('\t')
                per[g].append((q, None if h == '.' else int(h), int(s), int(e), tuple(tuple(map(int, x.split('-'))) for x in intr.split(';')) if intr != '.' else (), int(ns)))
            for g, rows in per.items():
                hc = collections.Counter(r[1] for r in rows); nr += len(rows); na += hc[0] + hc[1]
                w.writelines(f'{g}\t{r[0]}\t{r[1]}\n' for r in rows if r[1] is not None)
                two = hc[0] >= 5 and hc[1] >= 5
                genes.append([g, c, len(rows), hc[0], hc[1], rows[0][5], table_p([collections.Counter(r[4] for r in rows if r[1] == h) for h in (0, 1)]) if two else None])
                if two: jun += [(g, c, t) for t in A.junction_tests([(r[1], r[4], (r[2], r[3])) for r in rows])]
                if ux: ux.writelines(f"{g}\t{c}\t{j[0] + 1}\t{j[1]}\t" + '\t'.join(map(str, v)) + '\n' for j, *v in usage(rows))
            os.remove(f'{d}/{i}.tsv')
    if ux:
        ux.close()
        with open(prefix + '.hap.sites.tsv', 'w') as w:
            w.write('gene\tchrom\tposition\tchanged_base\thaplotype_of_changed_base\n')
            for i in range(len(chroms)): w.write(open(f'{d}/{i}.tsv.sites').read())
    for i in range(len(chroms)): os.remove(f'{d}/{i}.tsv.sites')
    os.rmdir(d); os.replace(prefix + '.hap.reads.tsv.gz.tmp', prefix + '.hap.reads.tsv.gz')
    nt = sum(x[6] is not None for x in genes); f = lambda v: 'NA' if v is None else format(v, '.3g'); ni = nj = 0
    with open(prefix + '.hap.genes.tsv.tmp', 'w') as w:
        w.write('gene\tchrom\treads\thaplotype0_reads\thaplotype1_reads\tphased_sites\tisoform_use_p\tisoform_use_call\n')
        for g, c, n_, h0, h1, ns, p in genes:
            call = p is not None and p < 0.05 / nt; ni += call; w.write(f"{g}\t{c}\t{n_}\t{h0}\t{h1}\t{ns}\t{f(p)}\t{'NA' if p is None else int(call)}\n")
    qs = A.bh([t['p'] for _, _, t in jun])
    with open(prefix + '.hap.junctions.tsv.tmp', 'w') as w:
        w.write('gene\tchrom\tintron_start\tintron_end\tused0\tspanning0\tused1\tspanning1\tp\tq\tdifference\tcall\n')
        for (g, c, t), q in zip(jun, qs):
            call = q < A.Q_MAX and abs(t['dpsi']) >= A.DPSI_MIN; nj += call
            w.write(f"{g}\t{c}\t{t['intron'][0] + 1}\t{t['intron'][1]}\t{t['u0']}\t{t['s0']}\t{t['u1']}\t{t['s1']}\t{t['p']:.3g}\t{q:.3g}\t{t['dpsi']:.3f}\t{int(call)}\n")
    os.replace(prefix + '.hap.junctions.tsv.tmp', prefix + '.hap.junctions.tsv'); os.replace(prefix + '.hap.genes.tsv.tmp', prefix + '.hap.genes.tsv')
    print(f"{len(genes)} genes with >= 20 reads, two haplotypes in {sum(x[3] >= 5 and x[4] >= 5 for x in genes)}, {na} of {nr} reads assigned; isoform use differs in {ni} of {nt} genes; {nj} allele-specific junctions of {len(jun)} tested")


def main():
    if sys.argv[1:] == ['--selftest']:
        import random; rnd = random.Random(1); reads = {}
        for i in range(60):          # two haplotypes: A carries 100 and 300, B carries 200; reads cover two of three sites; one error site
            h = i % 2; lo = rnd.choice((50, 150)); subs = {p: 'T' for p in ((100, 300) if h == 0 else (200,)) if lo <= p < lo + 200}
            if i == 7: subs[160] = 'G'
            reads[f'{"AB"[h]}{i}'] = (subs, [(lo, lo + 200)])
        hap, ph, alt = phase(reads); assert alt == {100: 'T', 200: 'T', 300: 'T'} and set(ph) == {100, 200, 300} and ph[100] == ph[300] == -ph[200], ph
        assert len({hap[q] for q in hap if q[0] == 'A'}) == 1 and len({hap[q] for q in hap if q[0] == 'B'}) == 1 and hap['A0'] != hap['B1'] and len(hap) == 60
        assert phase({f'r{i}': ({}, [(0, 100)]) for i in range(30)}) == ({}, {}, {})
        import tempfile, io, contextlib
        with tempfile.TemporaryDirectory() as d:          # site 3 puts the changed base on the wrong side; it moves the two reads that only it covers
            rows = [(f'm{i}', '1:1,2:1,3:-1', 0, 5) for i in range(6)] + [(f'p{i}', '1:-1,2:-1,3:1', 5, 0) for i in range(6)] + [('x', '3:-1', 0, 5), ('y', '3:1', 5, 0)]
            open(d + '/a', 'w').writelines(f'G\t{q}\t{v}\n' for q, v, _, _ in rows); open(d + '/m', 'w').writelines(f'{q}\t{m}\n' for q, _, m, _ in rows); open(d + '/p', 'w').writelines(f'{q}\t{p_}\n' for q, _, _, p_ in rows)
            b = io.StringIO()
            with contextlib.redirect_stdout(b): sitecheck(d + '/a', d + '/m', d + '/p')
            assert 'wrong sites 1 of 3' in b.getvalue() and 'moved 2 of 14' in b.getvalue(), b.getvalue()
        assert usage([('a', 0, 0, 100, ((10, 20),), 1), ('b', 0, 0, 100, ((10, 20),), 1), ('c', 1, 0, 100, ((10, 20),), 1), ('d', 1, 0, 100, (), 1), ('e', None, 15, 100, (), 1)]) == [((10, 20), 3, 4, 2, 2, 1, 2)]
        class R: query_sequence = 'ACGTACGTAC'; reference_start = 10; cigartuples = [(4, 1), (7, 3), (8, 1), (3, 100), (7, 2), (2, 1), (7, 3)]
        assert record(R) == ({13: 'A'}, [(10, 14), (114, 116), (117, 120)], ((14, 114),))
        import tempfile
        with tempfile.NamedTemporaryFile('w') as t: t.write('annotation\trepresentative\nc1:5-9\tc2:100-200\n'); t.flush(); assert family_spans(t.name) == {'c1': [(5, 9)], 'c2': [(100, 200)]}
        print('hap_phase selftest ok'); return
    if sys.argv[1] == 'sitecheck': return sitecheck(*sys.argv[2:5])
    if sys.argv[1] == 'report': report(*sys.argv[2:8])
    elif sys.argv[1] == 'collect': collect(*sys.argv[2:6])
    else: judge(*sys.argv[2:5])


if __name__ == '__main__': main()

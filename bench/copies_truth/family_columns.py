#!/usr/bin/env python3
"""Register 2039: the family pileup. KB3781's non-reference sequences (row 1928's sequence test), classed as in row 1930,
each variant site read against every homologous column of the animal's own haplotypes.

    family_columns.py prep OUTDIR          classes.tsv + exons.fa (exons of the locus each sequence was read at)
    family_columns.py score OUTDIR         reads OUTDIR/{mat,pat}.paf (minimap2 -c --cs of exons.fa), prints the table
    family_columns.py selftest
"""
import sys, os, re, csv, collections
W = '/anvme/workspace/v138da13-rustle'; K = W + '/r1928_real_haplotypes/kb'; L = W + '/r1930_lower_hits'
CLASSES = ('in the DNA at the best hit', 'NOT at the best hit, explained by ONE lower-scoring place',
           'NOT at the best hit, partly explained (0.2-0.8 of reads)', 'NOT at the best hit, explained nowhere')
COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def exons():
    ex = collections.defaultdict(list); loc = {}
    for l in open(K + '/g.multicopy.gtf'):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); ex[g].append((int(f[3]), int(f[4]))); loc[g] = f[0]
    return ex, loc


def sites_of(r):
    """[(1-based reference position, alternative base)] of the substitutions of a sequence"""
    return [(int(m.group(1)), m.group(2)) for x in r['alleles'].split(',') for m in [re.match(r'(\d+)S([ACGT])$', x)] if m]


def classify():
    """row 1930's rule (r1930_lower_hits/explain.py), per sequence: [(row, class)]"""
    import pysam
    def hits(sam):
        out = collections.defaultdict(list)
        for l in open(sam):
            if l[0] == '@': continue
            f = l.split('\t'); fl = int(f[1])
            if fl & 4 or fl & 2048: continue
            ops = re.findall(r'(\d+)([MIDNSHP=X])', f[5]); nm = int(re.search(r'\tNM:i:(\d+)', l).group(1))
            c = nm + sum(int(n) for n, o in ops if o in 'SH'); Lq = sum(int(n) for n, o in ops if o in 'SHI=XM'); st = {}; qp = 0
            for n, o in ops:
                n = int(n)
                if o in '=X':
                    for i in range(n): q = qp + i; st[Lq - 1 - q if fl & 16 else q] = (o == '=')
                    qp += n
                elif o in 'SHI': qp += n
            out[f[0]].append((c, st))
        return out
    H = hits(L + '/mat.sam')
    for q, v in hits(L + '/pat.sam').items(): H[q] += v
    ex, loc = exons()
    rows = [r for r in csv.DictReader(open(K + '/g.copies.sequences.tsv'), delimiter='\t') if int(r['reads']) >= 3 and r['alleles'] != 'reference']
    B = pysam.AlignmentFile(W + '/reads/GGO/GGO_KB3781_fib_mm.bam'); out = []
    for r in rows:
        L1 = r['read_at']
        if L1 not in ex: continue
        sites = {p - 1 for p, _ in sites_of(r)}
        if not sites: continue
        want = set(r['read_names'].split(',')); c = loc[L1]; a = min(x for x, _ in ex[L1]); b = max(y for _, y in ex[L1]); vp = {}
        for rec in B.fetch(c, a - 1, b):
            q = rec.query_name
            if q not in want or rec.is_supplementary or q in vp: continue
            Lr = rec.infer_read_length(); vp[q] = [Lr - 1 - qp if rec.is_reverse else qp for qp, rp in rec.get_aligned_pairs(matches_only=True) if rp in sites]
        best_ok = one_ok = n = 0
        for q, pos in vp.items():
            if not pos or q not in H: continue
            n += 1; hs = H[q]; bc = min(h[0] for h in hs)
            share = lambda h: sum(1 for p in pos if h[1].get(p) is True) / len(pos)
            if max(share(h) for h in hs if h[0] == bc) >= 0.8: best_ok += 1
            if any(share(h) >= 0.8 for h in hs): one_ok += 1
        if not n: continue
        k = CLASSES[0] if best_ok >= 0.8 * n else CLASSES[1] if one_ok >= 0.8 * n else CLASSES[2] if one_ok >= 0.2 * n else CLASSES[3]
        out.append((r, k))
    return out


def prep(od):
    import pysam
    cl = classify(); n = collections.Counter(k for _, k in cl)
    assert [n[k] for k in CLASSES] == [47, 5, 8, 47], ('row 1930 not reproduced', n)
    ex, loc = exons(); fa = pysam.FastaFile(W + '/genomes/GGO/GGO.fa'); done = set()
    with open(od + '/classes.tsv', 'w') as o, open(od + '/exons.fa', 'w') as e:
        o.write('seq\tread_at\tclass\tsites\n')
        for i, (r, k) in enumerate(cl):
            L1 = r['read_at']; o.write(f"{i}\t{L1}\t{k}\t{','.join(f'{p}{a}' for p, a in sites_of(r))}\n")
            if L1 in done: continue
            done.add(L1)
            for s, t in sorted(set(ex[L1])):
                e.write(f'>{L1}|{loc[L1]}|{s}|{t}\n{fa.fetch(loc[L1], s - 1, t).upper()}\n')
    print('classes', dict(n), 'loci', len(done))


def columns(paf_line):
    """one PAF line with cs -> (query name, {query offset: member base in the query's orientation})"""
    f = paf_line.rstrip('\n').split('\t'); qs, qe, strand = int(f[2]), int(f[3]), f[4]
    cs = next(x[5:] for x in f[12:] if x.startswith('cs:Z:')); col = {}
    q = qs if strand == '+' else qe - 1; step = 1 if strand == '+' else -1
    put = lambda b: col.__setitem__(q, b.upper() if strand == '+' else b.upper().translate(COMP))
    for op, val in re.findall(r'([:*+\-~])([0-9a-z]+)', cs):
        if op == ':':
            for _ in range(int(val)): col[q] = None; q += step   # match: member = the query's own base
        elif op == '*': put(val[0]); q += step                   # val = target base, query base
        elif op == '+': q += step * len(val)                     # bases only in the query
    return f[0], col


def score(od):
    import pysam
    seqof = {}
    for l in open(od + '/exons.fa'):
        if l[0] == '>': name = l[1:].strip()
        else: seqof[name] = l.strip()
    cols = collections.defaultdict(list)            # exon -> [(hit id, {offset: base})]
    nh = collections.Counter()
    for h in ('mat', 'pat'):
        for i, l in enumerate(open(f'{od}/{h}.paf')):
            qn, c = columns(l); s = seqof[qn]
            cols[qn].append((f'{h}{i}', {o: (s[o] if b is None else b) for o, b in c.items()})); nh[qn] += 1
    exonsof = collections.defaultdict(list)
    for qn in seqof:
        L1, ch, s, t = qn.split('|'); exonsof[L1].append((int(s), int(t), qn))
    rows = list(csv.DictReader(open(od + '/classes.tsv'), delimiter='\t'))
    stat = collections.defaultdict(collections.Counter); per = []
    for r in rows:
        k = r['class']; car = dec = n = psv = 0; carriers = collections.defaultdict(set)
        for x in r['sites'].split(','):
            p, alt = int(x[:-1]), x[-1]
            hit = [(s, qn) for s, t, qn in exonsof[r['read_at']] if s <= p <= t]
            if not hit: stat[k]['sites outside the exons'] += 1; continue
            s, qn = hit[0]; o = p - s; ref = seqof[qn][o]
            if ref == alt: stat[k]['sites whose alternative is the reference base'] += 1; continue
            bases = {hid: c[o] for hid, c in cols[qn] if o in c}
            n += 1; got = set(bases.values())
            car += alt in got; psv += any(b != ref for b in got)
            dec += sum(d in got for d in 'ACGT' if d not in (ref, alt)) / 2
            for hid, b in bases.items():
                if b == alt: carriers[hid].add(p)
            stat[k]['columns with a member'] += bool(bases)
        if not n: stat[k]['sequences without a scorable site'] += 1; continue
        need = 0; left = {p for v in carriers.values() for p in v}
        while left:                                      # greedy: hits needed to carry the carried sites
            best = max(carriers, key=lambda h: len(carriers[h] & left)); left -= carriers[best]; need += 1
        pw = car >= 0.8 * n
        stat[k]['sequences'] += 1; stat[k]['patchworks'] += pw; stat[k]['sites'] += n; stat[k]['carried'] += car
        stat[k]['decoy'] += dec; stat[k]['at a PSV column'] += psv
        if pw: stat[k]['hits needed, patchworks (sum)'] += need; stat[k]['patchworks carried by one hit'] += need <= 1
        per.append((r['seq'], r['read_at'], k, n, car, round(dec, 1), psv, need, pw))
    with open(od + '/sequences.tsv', 'w') as o:
        o.write('seq\tread_at\tclass\tsites\tcarried\tdecoy\tpsv_columns\thits_needed\tpatchwork\n')
        for x in per: o.write('\t'.join(map(str, x)) + '\n')
    print('hits per exon: median', sorted(nh.values())[len(nh) // 2] if nh else 0, 'max', max(nh.values(), default=0),
          'exons without a hit', sum(1 for q in seqof if not nh[q]), 'of', len(seqof))
    for k in CLASSES:
        print(f'\n## {k}'); s = stat[k]
        for x, v in s.items(): print(f'{x}\t{v:g}')
        if s['sites']:
            print(f"carried rate {s['carried'] / s['sites']:.3f}, decoy rate {s['decoy'] / s['sites']:.3f}, PSV-column share {s['at a PSV column'] / s['sites']:.3f}")
    a, z = stat[CLASSES[0]], stat[CLASSES[3]]
    c0 = a['patchworks'] / a['sequences'] if a['sequences'] else 0
    c1 = z['patchworks'] / z['sequences'] if z['sequences'] else 0
    ratio = z['carried'] / z['decoy'] if z['decoy'] else float('inf')
    print(f"\nC0 in the DNA, patchworks {a['patchworks']} of {a['sequences']} ({c0:.3f}), bar 0.90: {'HOLDS' if c0 >= 0.9 else 'FAILS (no verdict)'}")
    print(f"C1 explained nowhere, patchworks {z['patchworks']} of {z['sequences']} ({c1:.3f}), bar 0.50: {'HOLDS' if c1 >= 0.5 else 'FAILS'}")
    print(f"C2 carried / decoy {ratio:.2f}, bar 3: {'HOLDS' if ratio >= 3 else 'FAILS'}")


def selftest():
    # query ACGTACGTAC (10), + strand, a substitution at offset 3 (target g, query t), a deletion, an insertion of 'a'
    q, c = columns('x\t10\t0\t10\t+\tt\t100\t0\t10\t9\t10\t60\tcs:Z::3*gt:2-cc:1+a:2')
    assert c[3] == 'G' and c[0] is None and 7 not in c and c[8] is None and len(c) == 9, c
    # - strand: the walk goes down the query; target base a at query offset 9 = T in the query's orientation
    q, c = columns('x\t10\t0\t10\t-\tt\t100\t0\t10\t9\t10\t60\tcs:Z:*ag:9')
    assert c[9] == 'T' and c[0] is None and len(c) == 10, c
    print('selftest ok')


if __name__ == '__main__':
    {'prep': lambda: prep(sys.argv[2]), 'score': lambda: score(sys.argv[2]), 'selftest': selftest}[sys.argv[1]]()

#!/usr/bin/env python3
"""Places that only secondary alignments cover, by ms gap: are they annotated genes, transcribed elsewhere (register 2528).

    secondary_places.py run BAM SCORE_TABLE OUT_PREFIX --annot gorilla|human [--other BAM] [--gff REFSEQ.gff] [--threads N] [--dump K]
    secondary_places.py report OUT_PREFIX

Place = cluster (span overlap) of secondary alignments with < 50 aligned bases on primary-covered bases, >= 2 distinct reads.
Gap of a record = the read's best ms (score table column 7) - the record's ms; of a place = median over reads of the read's
smallest gap. Writes OUT_PREFIX.places.tsv and OUT_PREFIX.genes.tsv (annotated genes without primaries here)."""
import sys, os, collections, multiprocessing, statistics, hashlib
G = {}
BANDS = ((3, '0-3'), (10, '4-10'), (50, '11-50'), (200, '51-200'), (1 << 60, '>200'))

def band(g): return next(n for m, n in BANDS if g <= m)

def clusters(spans):
    out = []; end = -1
    for i, s in enumerate(spans):
        if s[0] < end: out[-1].append(i); end = max(end, s[1])
        else: out.append([i]); end = s[1]
    return out

def merged(bl):
    m = []
    for x, y in sorted(bl):
        if m and x <= m[-1][1]: m[-1][1] = max(m[-1][1], y)
        else: m.append([x, y])
    return m

def walk(pos, cig):
    """blocks (deletions kept inside), introns, share of the read aligned; from the CIGAR (secondaries carry no sequence)."""
    bl = []; intr = []; s = pos; al = cl = 0
    for op, n in cig:
        if op in (0, 7, 8): pos += n; al += n
        elif op == 2: pos += n
        elif op == 1: al += n
        elif op in (4, 5): cl += n
        elif op == 3: bl.append((s, pos)); intr.append((pos, pos + n)); pos += n; s = pos
    bl.append((s, pos))
    return bl, intr, al / max(1, al + cl)

def rank(b): return 3 if b == 'protein_coding' else 2 if 'pseudo' in b else 1
def klass(b): return ('none', 'other_gene', 'pseudogene', 'protein_coding')[b and rank(b) or 0]

def n_primaries(O, c, bl, pa, pid, cap=3):
    """primaries (MAPQ >= 1) of the other BAM with >= 50 bases on the painted blocks; stops at cap."""
    n = 0
    for r in O.fetch(c, bl[0][0], bl[-1][1]):
        if r.flag & 0x904 or r.mapping_quality < 1: continue
        if sum(int((pa[a:b] == pid).sum()) for a, b in r.get_blocks()) >= 50:
            n += 1
            if n >= cap: break
    return n

def work(c):
    import pysam, numpy as np
    B = pysam.AlignmentFile(G['bam']); O = pysam.AlignmentFile(G['other']) if G['other'] else None
    L = B.get_reference_length(c); cov = np.zeros(L, np.uint8)
    for r in B.fetch(c):
        if not r.flag & 0x904:
            for a, b in r.get_blocks(): cov[a:b] = 1
    recs = []; tot = collections.Counter(); off = collections.Counter(); best = G['best']; ann = G['introns'].get(c)
    for r in B.fetch(c):
        if r.flag & 0x904 != 0x100: continue
        bl, intr, qc = walk(r.reference_start, r.cigartuples)
        bm = best.get(r.query_name)
        if bm is None: continue
        tot[band(bm - r.get_tag('ms'))] += 1
        if sum(int(cov[a:b].sum()) for a, b in bl) >= 50: continue
        off[band(bm - r.get_tag('ms'))] += 1
        ok = -1 if not intr else 1 if ann is not None and all(i in ann for i in intr) else 0
        recs.append((bl[0][0], bl[-1][1], r.query_name, max(0, bm - r.get_tag('ms')), qc, bl, ok, '-' if r.is_reverse else '+', r.get_tag('de') if r.has_tag('de') else -1))
    recs.sort(key=lambda x: x[:2])
    genes = G['genes'].get(c, []); ga = np.zeros(L, np.int32)
    for k in sorted(range(len(genes)), key=lambda k: rank(genes[k][1])):
        for x, y in genes[k][2]: ga[x:y] = k + 1
    pa = np.zeros(L, np.int32); places = []; dump = []
    for idx in clusters(recs):
        rs = [recs[i] for i in idx]; per = {}
        for x in rs: per[x[2]] = min(per.get(x[2], 1 << 60), x[3])
        if len(per) < 2: continue
        bl = merged([b for x in rs for b in x[5]]); pid = len(places) + 1
        if G['dump']:   # up to K reads per place (sha1 order of the name), each read's lowest-gap record (register 2534)
            low = {}
            for x in rs:
                if x[2] not in low or x[3] < low[x[2]][3]: low[x[2]] = x
            for q in sorted(low, key=lambda q: hashlib.sha1(q.encode()).hexdigest())[:G['dump']]:
                x = low[q]; dump.append((f'{c}:{bl[0][0]}-{bl[-1][1]}', q, x[7], ','.join(f'{a}-{b}' for a, b in x[5]), x[3], x[8], round(x[4], 3)))
        for a, b in bl: pa[a:b] = pid
        u, n = np.unique(np.concatenate([ga[a:b] for a, b in bl]), return_counts=True)
        hit = [(rank(genes[k - 1][1]), int(m), k - 1) for k, m in zip(u, n) if k and m >= 50]
        g = genes[max(hit)[2]] if hit else None
        places.append([c, bl[0][0], bl[-1][1], len(per), statistics.median(per.values()), min(per.values()),
                       round(statistics.median(x[4] for x in rs), 3), sum(x[6] >= 0 for x in rs), sum(x[6] == 1 for x in rs) if ann is not None else 'NA',
                       klass(g and g[1]), g[0] if g else '.', int(g is not None and len(g[2]) > 1),
                       n_primaries(O, c, bl, pa, pid) if O else 'NA'])
    silent = []
    for k, (gid, bio, ex) in enumerate(genes):
        if sum(int(cov[x:y].sum()) for x, y in ex) >= 50: continue
        u, n = np.unique(np.concatenate([pa[x:y] for x, y in ex]), return_counts=True)
        gaps = [places[p - 1][4] for p, m in zip(u, n) if p and m >= 50]
        if O:
            for x, y in ex: ga[x:y] = -1 - k          # repaint so the gene's own exons are countable
            o = n_primaries(O, c, ex, ga, -1 - k)
        else: o = 'NA'
        silent.append([gid, klass(bio), c, ex[0][0], ex[-1][1], o, band(min(gaps)) if gaps else 'none'])
    return places, silent, len(genes), tot, off, dump

def run(argv):
    import pysam
    bam, tab, out = argv[:3]; a = argv[3:]; opt = {}
    while a: k = a.pop(0); opt[k[2:]] = a.pop(0)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F
    A = F.load_ggo(F.load_cat()) if opt['annot'] == 'gorilla' else F.load_cat()
    genes = collections.defaultdict(list)
    for gid, d in A.items(): genes[d['chrom']].append((gid, d['biotype'], merged(d['exons'])))
    introns = {}
    if 'gff' in opt:
        ex = collections.defaultdict(list)
        for l in open(opt['gff']):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon': ex[(f[0], f[8].split('Parent=')[1].split(';')[0])].append((int(f[3]) - 1, int(f[4])))
        for (c, _), e in ex.items():
            e.sort(); introns.setdefault(c, set()).update((e[i][1], e[i + 1][0]) for i in range(len(e) - 1))
    best = {}
    for l in open(tab):
        f = l.split('\t', 8)
        if l[0] != '#' and f[3] != '1': best[f[0]] = int(f[6])
    B = pysam.AlignmentFile(bam); G.update(bam=bam, other=opt.get('other'), best=best, genes=genes, introns=introns, dump=int(opt.get('dump', 0)))
    cs = sorted(B.references, key=lambda c: -B.get_reference_length(c))
    with multiprocessing.get_context('fork').Pool(int(opt.get('threads', 24))) as pool, open(out + '.places.tsv.tmp', 'w') as fp, open(out + '.genes.tsv.tmp', 'w') as fg:
        fp.write('chrom\tstart\tend\treads\tgap_median\tgap_min\tread_share\tspliced\tspliced_annotated\tclass\tgene\tmulti_exon\tother_primaries\n')
        fg.write('gene\tclass\tchrom\tstart\tend\tother_primaries\treached_band\n'); n = 0; T = collections.Counter(); F_ = collections.Counter(); D = []
        for places, silent, ng, tot, off, dump in pool.imap_unordered(work, cs, chunksize=1):
            n += ng; T += tot; F_ += off; D += dump
            for p in places: fp.write('\t'.join(map(str, p)) + '\n')
            for s in silent: fg.write('\t'.join(map(str, s)) + '\n')
        fg.write(f'#annotated_genes\t{n}\n')
    with open(out + '.records.tsv', 'w') as f: f.write('band\tsecondary_records\toff_primary\n' + ''.join(f'{b}\t{T[b]}\t{F_[b]}\n' for _, b in BANDS))
    if G['dump']:
        with open(out + '.sample.tsv', 'w') as f: f.write('place\tread\tstrand\tblocks\tgap\tde\tread_share\n' + ''.join('\t'.join(map(str, d)) + '\n' for d in D))
    os.replace(out + '.places.tsv.tmp', out + '.places.tsv'); os.replace(out + '.genes.tsv.tmp', out + '.genes.tsv'); report([out])

def report(argv):
    out = argv[0]; sh = lambda a, b: f'{a / b:.3f}' if b else 'NA'
    P = [l.rstrip('\n').split('\t') for l in open(out + '.places.tsv')][1:]; by = collections.defaultdict(list)
    for p in P: by[band(float(p[4]))].append(p)
    names = [n for _, n in BANDS]; by['>50'] = by['51-200'] + by['>200']
    print(f'## {out}: {len(P)} places covered only by secondary alignments (>= 2 reads)')
    print('band\tplaces\tannotated\tprotein_coding\tpseudogene\tother_gene\tnone\ttranscribed_other_tissue\tmedian_reads\tmedian_read_share\tspliced_records_on_multi_exon_genes\tall_introns_annotated')
    for b in names + ['>50']:
        v = by[b]; k = collections.Counter(p[9] for p in v); m = [p for p in v if p[11] == '1' and int(p[7])]
        sp = sum(int(p[7]) for p in m); ok = sum(int(p[8]) for p in m) if m and m[0][8] != 'NA' else None
        ot = sum(int(p[12]) >= 3 for p in v) if v and v[0][12] != 'NA' else None
        print('\t'.join([b, str(len(v)), sh(len(v) - k['none'], len(v))] + [sh(k[x], len(v)) for x in ('protein_coding', 'pseudogene', 'other_gene', 'none')]
                        + ['NA' if ot is None else sh(ot, len(v)), str(statistics.median([int(p[3]) for p in v]) if v else 'NA'),
                           str(statistics.median([float(p[6]) for p in v]) if v else 'NA'), str(sp), 'NA' if ok is None else sh(ok, sp)]))
    if os.path.exists(out + '.records.tsv'): print('secondary records by band, all and those not on primary-covered bases:'); print(open(out + '.records.tsv').read(), end='')
    S = [l.rstrip('\n').split('\t') for l in open(out + '.genes.tsv')][1:]; tot = [s for s in S if s[0] == '#annotated_genes']; S = [s for s in S if s[0][0] != '#']
    print(f'annotated genes {tot[0][1] if tot else "NA"}, without primaries here {len(S)}')
    print('silent set\tgenes\treached_any\t' + '\t'.join('reached_' + n for n in names))
    sets = [('pseudogenes without primaries', [s for s in S if s[1] == 'pseudogene']), ('protein-coding without primaries', [s for s in S if s[1] == 'protein_coding'])]
    if S and S[0][5] != 'NA': sets.insert(0, ('transcribed in the other tissue (>= 3 primaries)', [s for s in S if int(s[5]) >= 3]))
    for lab, v in sets:
        k = collections.Counter(s[6] for s in v); r = len(v) - k['none']
        print('\t'.join([lab, str(len(v)), f'{r} ({sh(r, len(v))})'] + [f'{k[n]} ({sh(k[n], r)} of reached)' for n in names]))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert clusters([(0, 10), (5, 20), (20, 30), (25, 26)]) == [[0, 1], [2, 3]] and band(3) == '0-3' and band(4) == '4-10' and band(999) == '>200'
        assert walk(100, [(4, 10), (7, 20), (2, 5), (3, 100), (8, 10), (1, 2)]) == ([(100, 125), (225, 235)], [(125, 225)], 32 / 42)
        assert merged([(5, 8), (0, 6), (10, 12)]) == [[0, 8], [10, 12]] and klass('lncRNA') == 'other_gene' and klass(None) == 'none'
        print('secondary_places selftest ok')
    elif sys.argv[1] == 'report': report(sys.argv[2:])
    else: run(sys.argv[2:])

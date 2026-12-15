#!/usr/bin/env python3
"""Row 2436 (PREREG_minilift_psv_2026-12-15.md): checks of the PSV table of `minilift psv` (src/minilift.rs).

  psv_eval.py panel ANNOTATION.gff3.gz FAMILIES.tsv OUT_DIR [N=50]
        panel genes = chr17 genes named TBC1D3*, LRRC37A*, NSF*, LGALS9*, U2 (group named) + the first N source genes of
        the families table in md5 order of the gene id, not in group named (group hashed); writes panel.gff3, panel.txt
  psv_eval.py pairs OUT.gff3 PSV.tsv TARGET.fa PANEL.txt WORK_DIR [THREADS]                                     bar a
        truth = substitutions of a direct alignment of every two copies of a family (minimap2 -cx asm20 --eqx -X, the
        best-scoring record per pair) at bases inside both copies' lifted exons; calls = pairs of copies with different
        bases in a PSV / DIAGNOSTIC row, same exon restriction; precision and recall over (family, copy pair, positions)
  psv_eval.py reads PSV.tsv PANEL.gff3 BAM [THREADS]                                                            bar b
        at every diagnostic copy base (target-forward orientation), primary reads' bases; share carrying the copy's base
  psv_eval.py haps CHM_ALL.tsv MAT_ALL.tsv PAT_ALL.tsv PANEL.gff3 CHAIN VCF BED                                   bar c
        tables written with --all-columns; each haplotype copy is matched to the CHM13 copy with the fewest differences
        at CHM13 PSV columns (unique minimum only); PSV columns on both haplotypes / either; allelic sites = a CHM13 copy
        with exactly one matched copy per haplotype whose two bases differ; allele-only = such a column that is a PSV on
        neither haplotype; allelic sites carried to GRCh38 against GIAB v4.2.1 heterozygous SNVs in confident regions
  psv_eval.py selftest
Chain / lift / inside helpers copied from bench/pan_graph/hap_graph.py (row 2304; file removed 2026-12-14, tag python-2026-12-14).
"""
import bisect, collections, gzip, hashlib, os, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor

COMP = str.maketrans('ACGTN', 'TGCAN')
NAMED = re.compile(r'^(TBC1D3[A-Z]?|LRRC37A[0-9A-Z]*|NSF|NSFP1|LGALS9[BC]?|U2)$')


def attrs(s):
    return dict(kv.split('=', 1) for kv in s.strip().split(';') if '=' in kv)


def gff_lines(path):
    op = gzip.open if path.endswith('.gz') else open
    for l in op(path, 'rt'):
        if l.startswith('#') or not l.strip(): continue
        yield l.rstrip('\n').split('\t')


# ---------- panel ----------
def panel(gff, fams, out, n=50):
    lines = list(gff_lines(gff))
    genes = {attrs(f[8]).get('ID'): f for f in lines if f[2] == 'gene'}
    named = sorted(g for g, f in genes.items() if f[0] == 'chr17' and NAMED.match(attrs(f[8]).get('gene_name', '')))
    src = []
    for l in list(open(fams))[1:]:
        g = l.rstrip('\n').split('\t')[6]
        if g in genes and g not in named and g not in src: src.append(g)
    hashed = sorted(src, key=lambda g: hashlib.md5(g.encode()).hexdigest())[:int(n)]
    keep = set(named) | set(hashed)
    changed = True
    while changed:  # close over Parent
        changed = False
        for f in lines:
            a = attrs(f[8])
            if a.get('ID') not in keep and a.get('Parent', '').split(',')[0] in keep:
                keep.add(a['ID']); changed = True
    os.makedirs(out, exist_ok=True)
    with open(f'{out}/panel.gff3', 'w') as o:
        o.write('##gff-version 3\n')
        for f in lines:
            if attrs(f[8]).get('ID') in keep: o.write('\t'.join(f) + '\n')
    with open(f'{out}/panel.txt', 'w') as o:
        for g in named: o.write(f'{g}\tnamed\t{attrs(genes[g][8]).get("gene_name", "")}\n')
        for g in hashed: o.write(f'{g}\thashed\t{attrs(genes[g][8]).get("gene_name", "")}\n')
    print(f'panel: {len(named)} named chr17 genes ({", ".join(sorted({attrs(genes[g][8]).get("gene_name") for g in named}))}), {len(hashed)} hashed')


# ---------- lifted copies ----------
def copies_of(out_gff):
    """-> {(family, copy): (contig, start, end, strand, merged exon intervals 1-based)}"""
    gene_of, info, ex = {}, {}, collections.defaultdict(list)
    rows = list(gff_lines(out_gff))
    for f in rows:
        a = attrs(f[8])
        if f[2] == 'gene' and 'copy_num_ID' in a:
            fam, n = a['copy_num_ID'].rsplit('_', 1)
            gene_of[a['ID']] = (fam, int(n)); info[(fam, int(n))] = (f[0], int(f[3]), int(f[4]), f[6])
    for f in rows:  # transcripts, then exons, by Parent
        a = attrs(f[8])
        p = a.get('Parent', '').split(',')[0]
        if f[2] != 'exon' and p in gene_of and a.get('ID'): gene_of[a['ID']] = gene_of[p]
    for f in rows:
        a = attrs(f[8])
        p = a.get('Parent', '').split(',')[0]
        if f[2] == 'exon' and p in gene_of: ex[gene_of[p]].append((int(f[3]), int(f[4])))
    out = {}
    for k, (c, s, e, st) in info.items():
        iv = sorted(ex.get(k, []))
        m = []
        for a, b in iv:
            if m and a <= m[-1][1] + 1: m[-1][1] = max(m[-1][1], b)
            else: m.append([a, b])
        out[k] = (c, s, e, st, m)
    return out


def in_iv(iv, p):
    i = bisect.bisect_right(iv, [p, float('inf')]) - 1
    return i >= 0 and iv[i][0] <= p <= iv[i][1]


def psv_table(path):
    """-> [(family, source_pos, label, {copy: (contig, pos, strand, base)})]"""
    out = []
    for l in list(open(path))[1:]:
        f = l.rstrip('\n').split('\t')
        cp = {}
        for x in f[5].split(','):
            n, c, p, st, b = x.split(':')
            cp[int(n)] = (c, int(p) if p != '-' else None, st, b)
        out.append((f[0], f[1], f[3], cp))
    return out


def cg_x(cg, qs, qe, qlen, rev, ts):
    """X positions of a PAF record: [(query position 0-based on the query's forward strand, target position 0-based)]"""
    q, t, out = (qe - 1 if rev else qs), ts, []
    step = -1 if rev else 1
    for ln, op in re.findall(r'(\d+)([=XID])', cg):
        ln = int(ln)
        if op in '=X':
            if op == 'X': out += [(q + step * i, t + i) for i in range(ln)]
            q += step * ln; t += ln
        elif op == 'I': q += step * ln
        else: t += ln
    return out


def pairs(out_gff, psv, tgt, panel_txt, work, threads=8):
    group = {l.split('\t')[0]: l.split('\t')[1] for l in open(panel_txt)}
    C = copies_of(out_gff)
    fams = collections.defaultdict(list)
    for (fam, n) in C: fams[fam].append(n)
    fams = {f: sorted(v) for f, v in fams.items() if len(v) >= 2}
    os.makedirs(work, exist_ok=True)
    with open(f'{work}/copies.regions', 'w') as o:
        for f in sorted(fams):
            for n in fams[f]:
                c, s, e = C[(f, n)][:3]; o.write(f'{c}:{s}-{e}\n')
    seqs = subprocess.run(['samtools', 'faidx', '-r', f'{work}/copies.regions', tgt], capture_output=True, text=True, check=True).stdout.split('>')[1:]
    with open(f'{work}/copies.fa', 'w') as o:
        i = 0
        for f in sorted(fams):
            for n in fams[f]:
                o.write(f'>{f}|{n}\n' + seqs[i].split('\n', 1)[1]); i += 1
    subprocess.run(['minimap2', '-cx', 'asm20', '--eqx', '-X', '-t', str(threads), '-o', f'{work}/pairs.paf', f'{work}/copies.fa', f'{work}/copies.fa'], check=True, stderr=subprocess.DEVNULL)
    best = {}
    for l in open(f'{work}/pairs.paf'):
        f = l.rstrip('\n').split('\t')
        (qf, qn), (tf, tn) = f[0].split('|'), f[5].split('|')
        if qf != tf: continue
        AS = int(next(x[5:] for x in f[12:] if x.startswith('AS:i:')))
        key = (qf, *sorted((int(qn), int(tn))))
        if key not in best or AS > best[key][0]: best[key] = (AS, f)
    truth = set()
    for (fam, _, _), (_, f) in best.items():
        qn, tn = int(f[0].split('|')[1]), int(f[5].split('|')[1])
        qc, tc = C[(fam, qn)], C[(fam, tn)]
        cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))
        for qp, tp in cg_x(cg, int(f[2]), int(f[3]), int(f[1]), f[4] == '-', int(f[7])):
            pq, pt = qc[1] + qp, tc[1] + tp  # 1-based genomic
            if in_iv(qc[4], pq) and in_iv(tc[4], pt):
                truth.add((fam, qn, pq, tn, pt) if qn < tn else (fam, tn, pt, qn, pq))
    calls = set()
    for fam, _, lab, cp in psv_table(psv):
        if lab not in ('PSV', 'DIAGNOSTIC') or fam not in fams: continue
        for i in cp:
            for j in cp:
                if i < j and cp[i][3] != cp[j][3] and (fam, i) in C and (fam, j) in C:
                    if in_iv(C[(fam, i)][4], cp[i][1]) and in_iv(C[(fam, j)][4], cp[j][1]):
                        calls.add((fam, i, cp[i][1], j, cp[j][1]))
    pairs_aligned = len(best); pairs_all = sum(len(v) * (len(v) - 1) // 2 for v in fams.values())
    print(f'families with >= 2 copies: {len(fams)}; copy pairs {pairs_all}, aligned directly {pairs_aligned}')
    for name, keep in (('all', lambda f: True), ('named', lambda f: group.get(f) == 'named'), ('hashed', lambda f: group.get(f) == 'hashed')):
        T = {x for x in truth if keep(x[0])}; M = {x for x in calls if keep(x[0])}; tp = len(T & M)
        print(f'{name:7s} truth {len(T)}  calls {len(M)}  both {tp}  PRECISION {tp / max(1, len(M)):.4f}  RECALL {tp / max(1, len(T)):.4f}')
    # misses restricted to aligned pairs (a pair with no direct alignment has no truth)
    with open(f'{work}/misses.tsv', 'w') as o:
        for x in sorted(truth - calls): o.write('missed\t' + '\t'.join(map(str, x)) + '\n')
        for x in sorted(calls - truth): o.write('extra\t' + '\t'.join(map(str, x)) + '\n')


# ---------- bar b ----------
def gene_strands(panel_gff):
    return {attrs(f[8])['ID']: f[6] for f in gff_lines(panel_gff) if f[2] == 'gene'}


def diag_sites(psv, panel_gff):
    st = gene_strands(panel_gff)
    sites = set()
    for fam, _, lab, cp in psv_table(psv):
        if lab not in ('PSV', 'DIAGNOSTIC'): continue
        bases = [v[3] for v in cp.values()]
        for n, (c, p, s, b) in cp.items():
            if bases.count(b) == 1:
                sites.add((c, p, b if s == st[fam] else b.translate(COMP)))
    return sorted(sites)


def _pile(job):
    import pysam
    bam, chunk = job
    B = pysam.AlignmentFile(bam)
    keep = lambda r: not (r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate or r.is_qcfail)
    out = []
    for c, p, b in chunk:
        cov = B.count_coverage(c, p - 1, p, quality_threshold=0, read_callback=keep)
        n = {x: int(cov[i][0]) for i, x in enumerate('ACGT')}
        out.append((c, p, b, n[b], sum(n.values())))
    return out


def reads(psv, panel_gff, bam, threads=8):
    S = diag_sites(psv, panel_gff)
    chunks = [S[i::int(threads) * 4] for i in range(int(threads) * 4)]
    res = []
    with ProcessPoolExecutor(int(threads)) as ex:
        for r in ex.map(_pile, [(bam, ch) for ch in chunks if ch]): res += r
    own = sum(r[3] for r in res); tot = sum(r[4] for r in res); judged = [r for r in res if r[4] > 0]
    maj = sum(r[3] * 2 > r[4] for r in judged)
    print(f'diagnostic copy bases {len(S)}; with >= 1 primary read {len(judged)}; reads {tot}')
    print(f'SHARE of reads carrying the copy\'s own base: {own} of {tot} = {own / max(1, tot):.4f}')
    print(f'sites where the own base is the majority: {maj} of {len(judged)} = {maj / max(1, len(judged)):.4f}')


# ---------- bar c ----------
def chains(path, contigs):
    B = collections.defaultdict(list); cur = None
    for l in gzip.open(path, 'rt') if path.endswith('.gz') else open(path):
        f = l.split()
        if not f: continue
        if f[0] == 'chain':
            cur = None
            if f[2] in contigs: t, q, cur = int(f[5]), int(f[10]), (f[2], f[7], f[9], int(f[8]))
        elif cur:
            n = int(f[0]); B[cur[0]].append((t, t + n, cur[1], q, cur[2], cur[3]))
            if len(f) == 3: t += n + int(f[1]); q += n + int(f[2])
    for v in B.values(): v.sort()
    return B


def lift(B, c, a, b):
    out = []; v = B.get(c, []); i = max(0, bisect.bisect_right(v, (a, float('inf'))) - 1)
    for s, e, qc, qs, st, qn in v[i:]:
        if s >= b: break
        x, y = max(a, s), min(b, e)
        if x < y: out.append((qc, qs + x - s, qs + y - s, '+') if st == '+' else (qc, qn - (qs + y - s), qn - (qs + x - s), '-'))
    return out


def inside(iv, c, p):
    v = iv.get(c, ()); i = bisect.bisect_right(v, (p, float('inf'))) - 1
    return i >= 0 and v[i][0] <= p < v[i][1]


def columns(path):
    """-> {family: {source_pos: (label, {copy: base})}} plus {(family, copy, source_pos): (contig, pos, strand)}"""
    T, P = collections.defaultdict(dict), {}
    for fam, sp, lab, cp in psv_table(path):
        T[fam][sp] = (lab, {n: v[3] for n, v in cp.items()})
        for n, v in cp.items(): P[(fam, n, sp)] = v[:3]
    return T, P


def match(chm, hap):
    """hap copy -> CHM13 copy with the fewest differences at CHM13 PSV columns (unique minimum), per family"""
    out = {}
    for fam in chm.keys() & hap.keys():
        cols = [sp for sp, (lab, _) in chm[fam].items() if lab in ('PSV', 'DIAGNOSTIC') and sp in hap[fam]]
        if not cols: continue
        kc = sorted({n for sp in cols for n in chm[fam][sp][1]}); kh = sorted({n for sp in cols for n in hap[fam][sp][1]})
        for h in kh:
            d = sorted((sum(chm[fam][sp][1].get(k) != hap[fam][sp][1].get(h) for sp in cols), k) for k in kc)
            if len(d) == 1 or d[0][0] < d[1][0]: out[(fam, h)] = d[0][1]
    return out


def haps(chm_p, mat_p, pat_p, panel_gff, chain, vcf, bed):
    st = gene_strands(panel_gff)
    (chm, chmpos), (mat, _), (pat, _) = columns(chm_p), columns(mat_p), columns(pat_p)
    fams = sorted(chm.keys() & mat.keys() & pat.keys())
    is_psv = lambda T, f, sp: sp in T[f] and T[f][sp][0] in ('PSV', 'DIAGNOSTIC')
    pm = {(f, sp) for f in fams for sp in mat[f] if is_psv(mat, f, sp)}
    pp = {(f, sp) for f in fams for sp in pat[f] if is_psv(pat, f, sp)}
    pc = {(f, sp) for f in fams for sp in chm[f] if is_psv(chm, f, sp)}
    print(f'families with >= 2 copies on CHM13 and on both HG002 haplotypes: {len(fams)}')
    print(f'PSV columns: maternal {len(pm)}, paternal {len(pp)}, both {len(pm & pp)}, either {len(pm | pp)}: SHARE ON BOTH {len(pm & pp) / max(1, len(pm | pp)):.4f}; '
          f'also a CHM13 PSV {len((pm & pp) & pc)} of the both')
    mm, mp = match(chm, mat), match(chm, pat)
    allelic = []
    for f in fams:
        km = collections.defaultdict(list); kp = collections.defaultdict(list)
        for (ff, h), k in mm.items():
            if ff == f: km[k].append(h)
        for (ff, h), k in mp.items():
            if ff == f: kp[k].append(h)
        for k in km.keys() & kp.keys():
            if len(km[k]) != 1 or len(kp[k]) != 1: continue
            h1, h2 = km[k][0], kp[k][0]
            for sp in mat[f].keys() & pat[f].keys() & chm[f].keys():
                (l1, b1), (l2, b2) = mat[f][sp], pat[f][sp]
                x, y = b1.get(h1), b2.get(h2)
                if l1 in ('INDEL', 'N') or l2 in ('INDEL', 'N') or not x or not y or x == y: continue
                allelic.append((f, k, sp, x, y, not is_psv(mat, f, sp) and not is_psv(pat, f, sp)))
    cols = {(a[0], a[2]) for a in allelic}; only = {(a[0], a[2]) for a in allelic if a[5]}
    var = pm | pp | cols
    print(f'copies matched to a CHM13 copy: maternal {len(mm)}, paternal {len(mp)}')
    print(f'allelic sites (one matched copy per haplotype, bases differ): {len(allelic)} at {len(cols)} columns; '
          f'columns that are a PSV on neither haplotype (ALLELE ONLY) {len(only)}; variable columns in all {len(var)}: '
          f'SHARE ALLELE ONLY {len(only) / max(1, len(var)):.4f}, SHARE PSV ON BOTH {len(pm & pp) / max(1, len(var)):.4f}')
    # GIAB: allelic sites at the matched CHM13 copy's base, carried to GRCh38
    B = chains(chain, {chmpos[(a[0], a[1], a[2])][0] for a in allelic if (a[0], a[1], a[2]) in chmpos})
    het = {}
    for f, k, sp, x, y, _ in allelic:
        if (f, k, sp) not in chmpos: continue
        c, p, s = chmpos[(f, k, sp)]
        if p is None: continue
        fw = lambda b: b if s == st[f] else b.translate(COMP)
        L = lift(B, c, p - 1, p)
        if len(L) == 1:
            al = frozenset(fw(b).translate(COMP) if L[0][3] == '-' else fw(b) for b in (x, y))
            het[(L[0][0], L[0][1])] = al
    conf = collections.defaultdict(list)
    for l in open(bed):
        f = l.split('\t')
        if f[0] in {k[0] for k in het}: conf[f[0]].append((int(f[1]), int(f[2])))
    for c in conf: conf[c].sort()
    judged = [k for k in het if inside(conf, *k)]
    pub = {}
    want = set(judged)
    for l in gzip.open(vcf, 'rt'):
        if l[0] == '#': continue
        f = l.split('\t', 10); key = (f[0], int(f[1]) - 1)
        if key not in want: continue
        al = [f[3]] + f[4].split(','); gt = [int(x) for x in re.split('[/|]', f[9].split(':')[0]) if x.isdigit()]
        if len(gt) == 2 and gt[0] != gt[1] and all(len(al[i]) == 1 for i in gt): pub[key] = frozenset(al[i] for i in gt)
    tp = sum(pub.get(k) == het[k] for k in judged)
    print(f'allelic sites carried to GRCh38 {len(het)}, inside GIAB confident regions {len(judged)}; '
          f'GIAB PRECISION (a published heterozygous SNV with the same two bases) {tp} of {len(judged)} = {tp / max(1, len(judged)):.4f} (row 2304: 0.998)')


def selftest():
    # forward: 3= 1X 2I 2= 1D 1X  -> X at query 3 / target 3, query 8 / target 7
    assert cg_x('3=1X2I2=1D1X', 0, 9, 9, False, 0) == [(3, 3), (8, 7)], cg_x('3=1X2I2=1D1X', 0, 9, 9, False, 0)
    # reverse: the query is walked from its end
    assert cg_x('2=1X', 0, 3, 3, True, 10) == [(0, 12)]
    assert in_iv([[1, 5], [10, 12]], 11) and not in_iv([[1, 5], [10, 12]], 7)
    chm = {'F': {'s:1': ('DIAGNOSTIC', {0: 'A', 1: 'C'}), 's:2': ('PSV', {0: 'G', 1: 'T'})}}
    hap = {'F': {'s:1': ('PSV', {0: 'C', 1: 'A'}), 's:2': ('PSV', {0: 'T', 1: 'G'})}}
    assert match(chm, hap) == {('F', 0): 1, ('F', 1): 0}
    print('psv_eval selftest: OK')


if __name__ == '__main__':
    a = sys.argv[1:]
    cmds = dict(panel=panel, pairs=pairs, reads=reads, haps=haps, selftest=selftest)
    if not a or a[0] not in cmds: sys.exit(__doc__)
    cmds[a[0]](*a[1:])

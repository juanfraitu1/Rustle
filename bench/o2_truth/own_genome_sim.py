#!/usr/bin/env python3
"""PREREG r2078 (docs/PREREG_own_genome_sim_2026-12-03.md): reads simulated from an individual's own haplotype (known copy
of origin), mapped to that haplotype (the ideal) and to other references; the distance of a close assembly from the ideal.

  cdna GENES.tsv REF.fa OUT.fa                    spliced sequence of each gene model (row 1972's genes.tsv), on its strand
  copies CDNA_ON_GENOME.paf GENES.tsv TAG OUT     copies on a genome: hits covering >= COV of the cDNA at >= IDN identity that
                                                  keep >= half of the model's introns; hits sharing >= 50 exon bases on one
                                                  strand = one copy (most matching bases kept) -> OUT.gtf, OUT.copies.tsv
  flanks S.copies.tsv S.fa OUT.fa                 FLANK bases on each side of every copy (names copy|L, copy|R)
  counterpart S.copies.tsv FLANKS_ON_R.paf R.copies.tsv OUT.tsv
                                                  the place both flanks agree on (MAPQ >= 20) and the family copy of R there:
                                                  right copy / ABSENT (no family copy there) / UNDEFINED (flanks not placed,
                                                  or several family copies between them)
  score TRUTH.tsv BAM R.copies.tsv R.gtf COUNTERPART.tsv|self|self:COUNTERPART.tsv S.copies.tsv [UNITS.tsv]
                                                  (self:X = the ideal scored at the level X allows per copy, same copies)
  h3 CHM_SCORE_TABLE R2077_RESULT IN_COPIES.tsv GENES.tsv
  real MAT.bam PAT.bam CHM.bam MAT.gtf PAT.gtf CHM.copies.tsv CHM.gtf MAT_TO_CHM.counterpart PAT_TO_CHM.counterpart MAT.copies.tsv PAT.copies.tsv
                                                  (row 2079) real reads: origin = the haplotype copy with fewer differences, right = its place
  h3b SIM_TABLE REAL_TABLE                        (row 2079) K1-K3
                                                  per read: RIGHT / WRONG COPY / ABSENT / UNDEFINED; per family and overall
  gates S.copies.tsv SELF.bam S.gtf CHM.counterpart.tsv IN_COPIES.tsv R2058_RESULT GENES.tsv
  own_genome_sim.py --selftest"""
import sys, re, collections, bisect
COV, IDN, FLANK, MAPQ, SHARE = 0.90, 0.90, 50_000, 20, 50
ARRAY, AFLANK = 2_000_000, 100_000   # arrays: a family's copies on one contig chained at gaps <= ARRAY (row 2066)
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def read_genes(p):
    """-> {gene: (family, number of exons)}"""
    G = {}
    for l in list(open(p))[1:]:
        f = l.rstrip('\n').split('\t'); G[f[0]] = (f[2], len(f[7].split(',')))
    return G

def cdna(genes, fa, out):
    import pysam
    F = pysam.FastaFile(fa)
    with open(out, 'w') as w:
        for l in list(open(genes))[1:]:
            g, _, _, c, _, _, st, ex = l.rstrip('\n').split('\t')
            s = ''.join(F.fetch(c, *map(int, x.split('-'))) for x in ex.split(','))
            w.write(f'>{g}\n{s.translate(COMP)[::-1] if st == "-" else s}\n')

def parse_hit(f):
    """PAF fields (with cg:Z, --eqx) -> (query cover, identity, matches, target exon blocks [(s, e)])"""
    cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:')); t = int(f[7]); m = col = 0; blocks = []; bs = t
    for n, o in re.findall(r'(\d+)([=XIDNM])', cg):
        n = int(n)
        if o == 'N': blocks.append((bs, t)); t += n; bs = t; continue
        if o == '=': m += n
        if o in '=XM': t += n; col += n
        elif o == 'D': t += n; col += n
        else: col += n
    blocks.append((bs, t))
    return (int(f[3]) - int(f[2])) / int(f[1]), m / max(1, col), m, blocks

def ov(a, b):
    """bases shared by two sorted block lists"""
    n = i = j = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo: n += hi - lo
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return n

def cluster(hits):
    """hits [(contig, strand, matches, blocks, gene, identity)] -> one best hit per group of hits sharing >= SHARE exon bases"""
    by = collections.defaultdict(list)
    for h in hits: by[(h[0], h[1])].append(h)
    out = []
    for k in sorted(by):
        v = sorted(by[k], key=lambda h: h[3][0][0]); par = list(range(len(v)))
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for i in range(len(v)):
            end = v[i][3][-1][1]
            for j in range(i + 1, len(v)):
                if v[j][3][0][0] >= end: break
                if ov(v[i][3], v[j][3]) >= SHARE: par[find(j)] = find(i)
        g = collections.defaultdict(list)
        for i in range(len(v)): g[find(i)].append(v[i])
        out += [max(x, key=lambda h: (h[2], h[4])) for x in g.values()]
    return sorted(out, key=lambda h: (h[0], h[3][0][0]))

def copies(paf, genes, tag, out):
    G = read_genes(genes); H = []
    for l in open(paf):
        f = l.rstrip('\n').split('\t')
        if f[0] not in G or not any(x.startswith('cg:Z:') for x in f[12:]): continue
        cov, idn, m, bl = parse_hit(f)
        if cov >= COV and idn >= IDN and len(bl) - 1 >= G[f[0]][1] // 2:   # >= half of the model's introns (n - 1 introns)
            H.append((f[5], f[4], m, bl, f[0], idn))
    C = cluster(H)
    with open(out + '.gtf', 'w') as g, open(out + '.copies.tsv', 'w') as t:
        t.write('family_id\tgene_id\tchrom\tstart\tend\tstrand\tsource\tidentity\n')
        for i, (c, st, m, bl, src, idn) in enumerate(C):
            cid = f'{tag}{i:05d}'; a = f'gene_id "{cid}"; transcript_id "{cid}.t1"; family "{G[src][0]}"; source "{src}";'
            g.write(f'{c}\tsim\ttranscript\t{bl[0][0] + 1}\t{bl[-1][1]}\t.\t{st}\t.\t{a}\n')
            for s, e in bl: g.write(f'{c}\tsim\texon\t{s + 1}\t{e}\t.\t{st}\t.\t{a}\n')
            t.write(f'{G[src][0]}\t{cid}\t{c}\t{bl[0][0]}\t{bl[-1][1]}\t{st}\t{src}\t{idn:.4f}\n')
    n = collections.Counter(G[h[4]][0] for h in C)
    print(f'# {tag}: hits kept {len(H)}, copies {len(C)}, families {len(n)} ({sum(1 for v in n.values() if v >= 2)} with >= 2 copies)')

def read_copies(p):
    """-> {copy: (family, chrom, start, end, strand, source)}"""
    return {f[1]: (f[0], f[2], int(f[3]), int(f[4]), f[5], f[6]) for f in (l.rstrip('\n').split('\t') for l in list(open(p))[1:])}

def arrays(S):
    """copies {id: (family, chrom, start, end, ...)} -> {copy: (array id, chrom, lo, hi)}; array = a family's copies on one
    contig chained at gaps <= ARRAY (a lone copy is an array of one)"""
    by = collections.defaultdict(list)
    for cid, v in S.items(): by[(v[0], v[1])].append((v[2], v[3], cid))
    out = {}; n = 0
    for (fam, c), v in sorted(by.items()):
        v.sort(); grp = [[v[0]]]
        for x in v[1:]:
            if x[0] - max(y[1] for y in grp[-1]) <= ARRAY: grp[-1].append(x)
            else: grp.append([x])
        for g in grp:
            n += 1; lo, hi = min(x[0] for x in g), max(x[1] for x in g)
            for x in g: out[x[2]] = (f'A{n:05d}', c, lo, hi)
    return out

def flanks(cop, fa, out):
    import pysam
    F = pysam.FastaFile(fa); S = read_copies(cop); done = set()
    with open(out, 'w') as w:
        for cid, (_, c, s, e, _, _) in S.items():
            for side, a, b in (('L', max(0, s - FLANK), s), ('R', e, min(F.get_reference_length(c), e + FLANK))):
                if b - a >= 1000: w.write(f'>{cid}|{side}\n{F.fetch(c, a, b)}\n')
        for aid, c, lo, hi in arrays(S).values():     # the outer flanks of each array
            if aid in done: continue
            done.add(aid)
            for side, a, b in (('L', max(0, lo - AFLANK), lo), ('R', hi, min(F.get_reference_length(c), hi + AFLANK))):
                if b - a >= 1000: w.write(f'>{aid}|{side}\n{F.fetch(c, a, b)}\n')

def place(L, R, span, slack=100_000):
    """L, R = (contig, start, end) of the two flank hits or None -> (contig, lo, hi) of the place between them, or None"""
    if not L or not R or L[0] != R[0]: return None
    a, b = sorted((L, R), key=lambda x: x[1]); lo, hi = a[2], b[1]
    if hi - lo < -1000 or hi - lo > max(3 * span, span + slack): return None
    return a[0], min(lo, hi), max(lo, hi)

def counterpart(scop, paf, rcop, out):
    S = read_copies(scop); R = read_copies(rcop); best = {}
    for l in open(paf):
        f = l.rstrip('\n').split('\t')
        if int(f[11]) < MAPQ or 'tp:A:P' not in f[12:] or int(f[3]) - int(f[2]) < 0.5 * int(f[1]): continue
        if f[0] not in best or int(f[9]) > best[f[0]][3]: best[f[0]] = (f[5], int(f[7]), int(f[8]), int(f[9]))
    byc = collections.defaultdict(list)
    for rid, (fam, c, s, e, _, _) in R.items(): byc[c].append((s, e, rid, fam))
    AR = arrays(S); rchr = {c.split('_')[0] for c in byc} | {v[0].split('_')[0] for v in best.values()}
    n = collections.Counter()
    with open(out, 'w') as w:
        w.write('copy\tfamily\tstatus\tright_copy\tplace\tlevel\town_array\n')
        for cid, (fam, c, s, e, _, _) in S.items():
            aid, ac, alo, ahi = AR[cid]; lvl = 'copy'
            p = place(best.get(cid + '|L'), best.get(cid + '|R'), e - s)
            if p is None: st, rc, pl = 'UNDEFINED', '.', '.'
            else:
                got = [rid for a, b, rid, f2 in byc.get(p[0], ()) if f2 == fam and a < p[2] + 1000 and b > p[1] - 1000]
                st, rc = ('RIGHT', got[0]) if len(got) == 1 else ('ABSENT', '.') if not got else ('UNDEFINED', '.')
                pl = f'{p[0]}:{p[1]}-{p[2]}'
            if st == 'UNDEFINED':                      # option 1 (user, 2026-12-03): the array's place, from its outer flanks
                if c.split('_')[0] not in rchr: st, pl, lvl = 'ABSENT', 'no such chromosome', 'chromosome'
                else:
                    p = place(best.get(aid + '|L'), best.get(aid + '|R'), ahi - alo, 1_000_000)
                    if p is not None:
                        got = [rid for a, b, rid, f2 in byc.get(p[0], ()) if f2 == fam and a < p[2] + 1000 and b > p[1] - 1000]
                        st, pl, lvl = ('ARRAY' if got else 'ABSENT'), f'{p[0]}:{p[1]}-{p[2]}', 'array'
            n[(st, lvl)] += 1; w.write(f'{cid}\t{fam}\t{st}\t{rc}\t{pl}\t{lvl}\t{ac}:{alo}-{ahi}\n')
    print(f'# counterpart: copies {len(S)}: ' + ', '.join(f'{k[0]} ({k[1]} level) {v}' for k, v in sorted(n.items())))

def gtf_blocks(gtf):
    """-> {contig: sorted [(start, end, copy, blocks)]}"""
    ex = collections.defaultdict(list); loc = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); ex[g].append((int(f[3]) - 1, int(f[4]))); loc[g] = f[0]
    by = collections.defaultdict(list)
    for g, b in ex.items(): b.sort(); by[loc[g]].append((b[0][0], b[-1][1], g, b))
    for v in by.values(): v.sort()
    return by

def copy_at(by, c, blocks):
    """the copy sharing the most exon bases (>= SHARE) with the aligned blocks"""
    best = (SHARE - 1, None)
    for s, e, g, b in by.get(c, ()):
        if s >= blocks[-1][1]: break
        if e > blocks[0][0]:
            n = ov(blocks, b)
            if n > best[0]: best = (n, g)
    return best[1]

def placements(bam, by):
    """-> {read: (primary copy, set of copies of records whose ms equals the best ms, tied?)}"""
    import pysam
    R = collections.defaultdict(list)
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        ms = r.get_tag('ms') if r.has_tag('ms') else r.get_tag('AS')
        R[r.query_name].append((not r.is_secondary, ms, copy_at(by, r.reference_name, [tuple(b) for b in r.get_blocks()])))
    out = {}
    for q, v in R.items():
        pr = [x for x in v if x[0]]
        if not pr: continue
        top = max(x[1] for x in v)
        out[q] = (pr[0][2], {x[2] for x in v if x[1] == top}, sum(1 for x in v if x[1] >= top - 10) > 1)
    return out

def classify(origin, got, cp, R=None):
    """cp = counterpart row (status, right copy) of the origin copy -> RIGHT / WRONG / ABSENT / UNDEFINED / UNMAPPED"""
    st, rc = cp[:2]
    if st == 'UNDEFINED': return 'UNDEFINED'
    if st == 'ABSENT': return 'ABSENT'
    if got is None: return 'UNMAPPED'
    if st == 'ARRAY':        # right = a copy of the family inside the array's place; cp = ('ARRAY', (family, contig, lo, hi)), R = copies of the reference
        fam, c, lo, hi = rc; g = R[got]
        return 'RIGHT' if g[0] == fam and g[1] == c and g[2] < hi + 1000 and g[3] > lo - 1000 else 'WRONG'
    return 'RIGHT' if got == rc else 'WRONG'

def score(truth, bam, rcop, rgtf, cpart, scop, units=None):
    S = read_copies(scop); R = read_copies(rcop); P = placements(bam, gtf_blocks(rgtf))
    reg = lambda x: (x.rsplit(':', 1)[0], *map(int, x.rsplit(':', 1)[1].split('-')))
    self_ = cpart.startswith('self'); rows = [l.rstrip('\n').split('\t') for l in list(open(cpart.split(':', 1)[1] if ':' in cpart else cpart))[1:]] if cpart != 'self' else []
    CP = {c: ('RIGHT', c) for c in S} if cpart == 'self' else {}
    for f in rows:   # self:LEVELS = the ideal scored at the level (copy / array) the other reference allows, on the same copies
        if f[2] == 'ARRAY': CP[f[0]] = ('ARRAY', (f[1], *reg(f[6] if self_ else f[4])))
        elif self_: CP[f[0]] = ('UNDEFINED', '.') if f[2] == 'UNDEFINED' else ('RIGHT', f[0])
        else: CP[f[0]] = (f[2], f[3])
    LV = {f[0]: f[5] for f in rows}
    U = {f[1]: f[3] for f in (l.rstrip('\n').split('\t') for l in list(open(units))[1:])} if units else {}
    T = collections.defaultdict(collections.Counter); A = collections.Counter(); tied = collections.Counter(); unit_ok = n = 0
    LA = collections.defaultdict(collections.Counter)
    for l in open(truth):
        q, origin = l.rstrip('\n').split('\t')[:2]
        if origin not in S: continue   # also skips a header line
        got = P.get(q); k = classify(origin, got[0] if got else None, CP.get(origin, ('UNDEFINED', '.')), R)
        T[S[origin][0]][k] += 1; A[k] += 1; n += 1; LA[LV.get(origin, 'copy')][k] += 1
        if got and got[2]: tied[k] += 1
        if U and got and got[0] and U.get(got[0], got[0]) == U.get(origin, origin): unit_ok += 1
    den = A['RIGHT'] + A['WRONG'] + A['ABSENT'] + A['UNMAPPED']
    print('family\treads\tright\twrong\tabsent\tunmapped\tundefined\taccuracy')
    for f, c in sorted(T.items()):
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        print(f, sum(c.values()), c['RIGHT'], c['WRONG'], c['ABSENT'], c['UNMAPPED'], c['UNDEFINED'], f'{c["RIGHT"] / d:.3f}' if d else '-', sep='\t')
    print(f'# reads {n}: RIGHT {A["RIGHT"]}, WRONG {A["WRONG"]}, ABSENT {A["ABSENT"]}, UNMAPPED {A["UNMAPPED"]}, UNDEFINED {A["UNDEFINED"]} (left out)')
    print(f'# accuracy {A["RIGHT"] / max(1, den):.4f} of {den}; tied primaries among RIGHT {tied["RIGHT"]}, WRONG {tied["WRONG"]}')
    for lv, c in sorted(LA.items()):
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        print(f'# level {lv}: accuracy {c["RIGHT"] / max(1, d):.4f} of {d} (RIGHT {c["RIGHT"]}, WRONG {c["WRONG"]}, ABSENT {c["ABSENT"]}, UNMAPPED {c["UNMAPPED"]}; UNDEFINED {c["UNDEFINED"]} left out)')
    if U: print(f'# by unit (identical copies as one): {unit_ok / max(1, n):.4f} of {n}')

def gates(scop, selfbam, sgtf, chm_cp, in_copies, r58, genes):
    S = read_copies(scop); P = placements(selfbam, gtf_blocks(sgtf))
    ok = sum(1 for c in P if c in S and (P[c][0] == c or c in P[c][1])); n = sum(1 for c in P if c in S)   # planted copies = those mapped here
    print(f'# G0 error-free transcript maps back to its own copy (primary or exact tie): {ok} of {n} = {ok / max(1, n):.3f} (bar >= 0.95) -> ' + ('HOLDS' if ok >= 0.95 * n else 'FAILS'))
    st = collections.Counter(l.split('\t')[2] for l in list(open(chm_cp))[1:]); d = sum(st.values()) - st['UNDEFINED']
    print(f'# G1 counterpart defined on CHM13: {d} of {sum(st.values())} = {d / max(1, sum(st.values())):.3f} (bar >= 0.70) -> ' + ('HOLDS' if d >= 0.7 * sum(st.values()) else 'FAILS') + f' (RIGHT {st["RIGHT"]}, ARRAY {st["ARRAY"]}, ABSENT {st["ABSENT"]})')
    g58 = {f[2]: f[0] for f in (l.split('\t') for l in list(open(in_copies))[1:])}
    mat = {}
    for l in open(r58):
        f = l.rstrip('\n').split('\t')
        if not f[0].startswith(('#', 'family')) and len(f) >= 6: mat[f[0]] = int(f[3])
    mine = collections.Counter(g58[v[5]] for v in S.values() if v[5] in g58)
    both = [f for f in mat if f in mine]; agree = sum(1 for f in both if mine[f] == mat[f] or (mat[f] >= 10 and abs(mine[f] - mat[f]) <= 1))
    print(f'# G2 copies per family equal row 2058 maternal loci (or within 1 at >= 10 loci): {agree} of {len(both)} = {agree / max(1, len(both)):.3f} (bar >= 0.80) -> ' + ('HOLDS' if agree >= 0.8 * len(both) else 'FAILS'))
    for f in sorted(both, key=lambda f: -abs(mine[f] - mat[f]))[:10]: print(f'#   {f}: here {mine[f]}, row 2058 {mat[f]}')

LEAD, MINLEN = 3, 1000

def load_cp(path):
    """counterpart table -> {copy: ('RIGHT', right copy) | ('ARRAY', (family, contig, lo, hi)) | ('ABSENT' | 'UNDEFINED', '.')}"""
    reg = lambda x: (x.rsplit(':', 1)[0], *map(int, x.rsplit(':', 1)[1].split('-'))); CP = {}
    for f in (l.rstrip('\n').split('\t') for l in list(open(path))[1:]):
        CP[f[0]] = ('ARRAY', (f[1], *reg(f[4]))) if f[2] == 'ARRAY' else (f[2], f[3])
    return CP

def hap_primaries(bam, by):
    """-> {read: (copy under the primary, differences = NM + read bases outside the alignment)}; reads >= MINLEN"""
    import pysam
    d = {}
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        L = r.infer_read_length() or 0
        if L < MINLEN: continue
        d[r.query_name] = (copy_at(by, r.reference_name, [tuple(b) for b in r.get_blocks()]), r.get_tag('NM') + L - r.query_alignment_length)
    return d

def choose(m, p, cm, cp_):
    """m, p = (copy, differences) on each haplotype or None; cm, cp_ = their counterparts on the reference ->
    ('mat' | 'pat', copy, counterpart) | None (ambiguous: the haplotypes differ by < LEAD and point to different places)"""
    m = m if m and m[0] else None; p = p if p and p[0] else None
    if not m and not p: return None
    if not p: return 'mat', m[0], cm
    if not m: return 'pat', p[0], cp_
    if abs(m[1] - p[1]) >= LEAD: return ('mat', m[0], cm) if m[1] < p[1] else ('pat', p[0], cp_)
    return ('mat', m[0], cm) if cm == cp_ and cm[0] != 'UNDEFINED' else None

def real(mat_bam, pat_bam, chm_bam, mat_gtf, pat_gtf, chm_cop, chm_gtf, mat_cp, pat_cp, mat_cop, pat_cop):
    """row 2079: real reads scored like the simulated ones. Origin = the haplotype copy the read fits with fewer differences
    (not alignment score); right on the reference = the copy at that copy's PLACE (counterpart), not its name."""
    M = hap_primaries(mat_bam, gtf_blocks(mat_gtf)); Pp = hap_primaries(pat_bam, gtf_blocks(pat_gtf))
    CM, CPt = load_cp(mat_cp), load_cp(pat_cp); R = read_copies(chm_cop); C = placements(chm_bam, gtf_blocks(chm_gtf))
    fam = {**{c: v[0] for c, v in read_copies(mat_cop).items()}, **{c: v[0] for c, v in read_copies(pat_cop).items()}}
    LA = collections.defaultdict(collections.Counter)
    T = collections.defaultdict(collections.Counter); A = collections.Counter(); amb = 0; n = 0
    for q in set(M) | set(Pp):
        m, p = M.get(q), Pp.get(q)
        if not ((m and m[0]) or (p and p[0])): continue
        n += 1; ch = choose(m, p, CM.get(m[0], ('UNDEFINED', '.')) if m and m[0] else None, CPt.get(p[0], ('UNDEFINED', '.')) if p and p[0] else None)
        if ch is None: amb += 1; continue
        got = C.get(q); k = classify(ch[1], got[0] if got else None, ch[2], R)
        T[fam[ch[1]]][k] += 1; A[k] += 1; LA[(ch[0], 'array' if ch[2][0] == 'ARRAY' else 'copy')][k] += 1
    den = A['RIGHT'] + A['WRONG'] + A['ABSENT'] + A['UNMAPPED']
    print('family\treads\tright\twrong\tabsent\tunmapped\tundefined\taccuracy')
    for f, c in sorted(T.items()):
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        print(f, sum(c.values()), c['RIGHT'], c['WRONG'], c['ABSENT'], c['UNMAPPED'], c['UNDEFINED'], f'{c["RIGHT"] / d:.3f}' if d else '-', sep='\t')
    for lv, c in sorted(LA.items()):   # reported (added after the first run of row 2079)
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        if d: print(f'# reported, origin {lv[0]}, {lv[1]} level: {c["RIGHT"] / d:.4f} of {d} (WRONG {c["WRONG"]}, ABSENT {c["ABSENT"]})')
    print(f'# reads with a haplotype primary on a family copy {n}: ambiguous {amb}, UNDEFINED {A["UNDEFINED"]}, scored {den}')
    ok = den >= 0.8 * n
    print(f'# V0 scored share {den / max(1, n):.3f} (bar >= 0.80) -> ' + ('HOLDS' if ok else 'FAILS'))
    print(f'# RIGHT {A["RIGHT"]}, WRONG {A["WRONG"]}, ABSENT {A["ABSENT"]}, UNMAPPED {A["UNMAPPED"]}')
    print(f'# real reads right on CHM13 by place: {A["RIGHT"] / max(1, den):.4f} of {den}')

def h3b(sim_table, real_table, fam_a='F157'):
    """row 2079: K1-K3 from the two per-family tables (same family ids)"""
    from scipy.stats import spearmanr
    def tab(p, mn):
        d = {}; tot = None
        for l in open(p):
            f = l.rstrip('\n').split('\t')
            if l.startswith('# real reads right'): tot = float(l.split(':')[1].split()[0])
            if l[0] != '#' and f[0] != 'family' and f[7] != '-' and int(f[1]) - int(f[6]) >= mn: d[f[0]] = float(f[7])
        return d, tot
    S, _ = tab(sim_table, 40); Rl, tot = tab(real_table, 50)
    a = Rl.get(fam_a); print(f'# K1 EIF2S3 family ({fam_a}) real accuracy by place: {a} (bar >= 0.95) -> ' + ('not scored' if a is None else 'HOLDS' if a >= 0.95 else 'FAILS'))
    print(f'# K2 real reads right on CHM13: {tot} against 0.941 of row 2077 (bar: >= 0.951) -> ' + ('HOLDS' if tot is not None and tot >= 0.951 else 'FAILS'))
    both = sorted(set(S) & set(Rl))
    if len(both) < 20: print(f'# K3: {len(both)} families in both -> too few (< 20)'); return
    r = spearmanr([S[f] for f in both], [Rl[f] for f in both])[0]
    print(f'# K3 simulated v real accuracy on CHM13, {len(both)} families: Spearman {r:.3f} (bar >= 0.5) -> ' + ('HOLDS' if r >= 0.5 else 'FAILS'))
    print('# largest gaps (family, simulated, real): ' + '; '.join(f'{f} {S[f]:.2f} {Rl[f]:.2f}' for f in sorted(both, key=lambda f: -abs(S[f] - Rl[f]))[:12]))

def h3(sim_table, r77, in_copies, genes):
    """Spearman, across families, of the simulated accuracy on CHM13 and the real reads' agreement (row 2077)"""
    from scipy.stats import spearmanr
    gf = {g: v[0] for g, v in read_genes(genes).items()}; m = collections.defaultdict(collections.Counter)
    for f in (l.split('\t') for l in list(open(in_copies))[1:]):
        if f[2] in gf: m[f[0]][gf[f[2]]] += 1
    sim = {}
    for l in open(sim_table):
        f = l.rstrip('\n').split('\t')
        if l[0] != '#' and f[0] != 'family' and f[7] != '-' and int(f[1]) - int(f[6]) >= 50: sim[f[0]] = float(f[7])
    x, y = [], []
    for l in open(r77):
        f = l.rstrip('\n').split('\t')
        if l[0] == '#' or f[0] == 'family' or int(f[5]) < 50 or f[0] not in m: continue
        a = m[f[0]].most_common(1)[0][0]
        if a in sim: x.append(sim[a]); y.append(float(f[6]))
    if len(x) < 20: print(f'# H3: {len(x)} families in both -> too few (< 20)'); return
    r = spearmanr(x, y)[0]
    print(f'# H3 simulated accuracy on CHM13 v real agreement (row 2077), {len(x)} families: Spearman {r:.3f} (bar >= 0.5) -> ' + ('HOLDS' if r >= 0.5 else 'FAILS'))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        f = 'g\t1000\t0\t950\t+\tc\t9\t100\t1300\t0\t0\t60\tcg:Z:400=1X99=200N450='.split('\t')
        cov, idn, m, bl = parse_hit(f); assert cov == 0.95 and m == 949 and abs(idn - 949 / 950) < 1e-9 and bl == [(100, 600), (800, 1250)], (cov, idn, m, bl)
        h = lambda c, s, m, g: (c, '+', m, [(s, s + 300)], g, 0.99)
        C = cluster([h('c', 0, 290, 'a'), h('c', 100, 299, 'b'), h('c', 280, 200, 'x'), h('c', 5000, 300, 'a')])
        assert [(x[4], x[3][0][0]) for x in C] == [('b', 100), ('a', 5000)], C     # chained by shared exon bases, best kept
        assert place(('c', 0, 100), ('c', 600, 700), 500) == ('c', 100, 600) and place(('c', 0, 100), ('d', 600, 700), 500) is None
        assert place(('c', 0, 100), ('c', 900_000, 900_100), 500) is None and place(None, ('c', 1, 2), 5) is None
        assert classify('A', 'B', ('RIGHT', 'B')) == 'RIGHT' and classify('A', 'C', ('RIGHT', 'B')) == 'WRONG'
        assert classify('A', 'C', ('ABSENT', '.')) == 'ABSENT' and classify('A', None, ('RIGHT', 'B')) == 'UNMAPPED' and classify('A', 'C', ('UNDEFINED', '.')) == 'UNDEFINED'
        by = {'c': [(0, 1000, 'A', [(0, 100), (900, 1000)]), (2000, 2100, 'B', [(2000, 2100)])]}
        assert copy_at(by, 'c', [(10, 90), (900, 950)]) == 'A' and copy_at(by, 'c', [(150, 850)]) is None and copy_at(by, 'c', [(2040, 2100)]) == 'B'
        S = {'a': ('F', 'c', 0, 10, '+', 'g'), 'b': ('F', 'c', 1_000_000, 1_000_010, '+', 'g'), 'd': ('F', 'c', 9_000_000, 9_000_010, '+', 'g'), 'e': ('G', 'c', 5, 15, '+', 'h')}
        A = arrays(S); assert A['a'][0] == A['b'][0] != A['d'][0] and A['a'][2:] == (0, 1_000_010) and A['e'][0] != A['a'][0], A
        Rr = {'x': ('F', 'k', 500, 600, '+', 'g'), 'y': ('F', 'k', 90_000, 90_100, '+', 'g'), 'z': ('G', 'k', 550, 650, '+', 'h')}
        cp = ('ARRAY', ('F', 'k', 0, 1000))
        assert classify('a', 'x', cp, Rr) == 'RIGHT' and classify('a', 'y', cp, Rr) == 'WRONG' and classify('a', 'z', cp, Rr) == 'WRONG'
        cA, cB = ('RIGHT', 'x'), ('RIGHT', 'y')
        assert choose(('a', 4), ('b', 80), cA, cB) == ('mat', 'a', cA) and choose(('a', 9), ('b', 2), cA, cB) == ('pat', 'b', cB)   # fewer differences wins
        assert choose(('a', 4), ('b', 5), cA, cB) is None and choose(('a', 4), ('b', 5), cA, cA) == ('mat', 'a', cA)   # close: only if one place
        assert choose(None, ('b', 5), None, cB) == ('pat', 'b', cB) and choose((None, 3), (None, 2), None, None) is None
        print('selftest ok')
    else: {'cdna': cdna, 'copies': copies, 'flanks': flanks, 'counterpart': counterpart, 'score': score, 'gates': gates, 'h3': h3, 'real': real, 'h3b': h3b}[a[0]](*a[1:])

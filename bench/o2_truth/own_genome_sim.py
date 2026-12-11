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
  select BAM GTF OUT.fa                           (row 2081) reads whose primary is on a family copy
  otherhap A.bam B.bam A.gtf B.gtf A.copies.tsv B.copies.tsv A_TO_B.counterpart B_TO_A.counterpart [NAME]
                                                  (row 2081) the other haplotype of the individual as the close assembly
                                                  per read: RIGHT / WRONG COPY / ABSENT / UNDEFINED; per family and overall
  gates S.copies.tsv SELF.bam S.gtf CHM.counterpart.tsv IN_COPIES.tsv R2058_RESULT GENES.tsv
  own_genome_sim.py --selftest"""
import sys, os, re, collections, bisect
COV, IDN, FLANK, MAPQ, SHARE = 0.90, 0.90, 50_000, 20, 50
ARRAY, AFLANK = 2_000_000, 100_000   # arrays: a family's copies on one contig chained at gaps <= ARRAY (row 2066)
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
V2 = os.environ.get('OGS_RULES', '1') == '2'   # row 2085: rules changed after the hand check of row 2084 (see PREREG_one_rule)

def read_genes(p):
    """-> {gene: (family, number of exons)}"""
    G = {}
    for l in list(open(p))[1:]:
        f = l.rstrip('\n').split('\t'); G[f[0]] = (f[2], len(f[7].split(',')), int(f[5]) - int(f[4]))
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
        if V2 and bl[-1][1] - bl[0][0] > 2 * G[f[0]][2] + 20_000: continue   # a hit chained across neighbouring genes (row 2084)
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
            if st == 'UNDEFINED' or (V2 and st == 'ABSENT'):   # the array's place, from its outer flanks (user, 2026-12-03); rules 2: also asked before a copy is called ABSENT
                if os.environ.get('OGS_CHROM_BY_NAME', '1') == '1' and c.split('_')[0] not in rchr: st, pl, lvl = 'ABSENT', 'no such chromosome', 'chromosome'   # 0: contigs not named by chromosome (gorilla haplotypes)
                else:
                    was = st; p = place(best.get(aid + '|L'), best.get(aid + '|R'), ahi - alo, 1_000_000)
                    if p is None and was == 'ABSENT': st, rc, pl = 'UNDEFINED', '.', '.'   # rules 2: no array place to confirm the absence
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

def select(bam, gtf, out):
    """row 2081: the reads (>= MINLEN) whose primary shares >= SHARE exon bases with a family copy -> fasta, original orientation"""
    import pysam
    by = gtf_blocks(gtf); B = pysam.AlignmentFile(bam); seen = set()
    with open(out, 'w') as w:
        for c, v in by.items():
            if c not in B.references: continue
            for s, e, g, b in v:
                for r in B.fetch(c, s, e):
                    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_name in seen or r.query_sequence is None: continue
                    if len(r.query_sequence) < MINLEN or ov([tuple(x) for x in r.get_blocks()], b) < SHARE: continue
                    seen.add(r.query_name); q = r.query_sequence
                    w.write(f'>{r.query_name}\n{q.translate(COMP)[::-1] if r.is_reverse else q}\n')
    print(f'# selected reads {len(seen)}')

def otherhap(a_bam, b_bam, a_gtf, b_gtf, a_cop, b_cop, a2b, b2a, name='sample'):
    """row 2081: the other haplotype of the same individual as the close assembly. Origin = the haplotype copy with fewer
    differences (equal: haplotype A); right = the primary on the OTHER haplotype is at the origin copy's place there."""
    P = {'A': hap_primaries(a_bam, gtf_blocks(a_gtf)), 'B': hap_primaries(b_bam, gtf_blocks(b_gtf))}
    CP = {'A': load_cp(a2b), 'B': load_cp(b2a)}; COP = {'A': read_copies(a_cop), 'B': read_copies(b_cop)}
    LV = {h: {f[0]: f[5] for f in (l.rstrip('\n').split('\t') for l in list(open(p))[1:])} for h, p in (('A', a2b), ('B', b2a))}
    T = collections.defaultdict(collections.Counter); A = collections.Counter(); L = collections.defaultdict(collections.Counter); n = sex = 0
    for q in set(P['A']) | set(P['B']):
        a, b = P['A'].get(q), P['B'].get(q); a = a if a and a[0] else None; b = b if b and b[0] else None
        if not a and not b: continue
        n += 1
        if a and b: o = 'A' if a[1] <= b[1] else 'B'; lead = abs(a[1] - b[1]); lc = '0' if lead == 0 else '1-2' if lead < LEAD else '>= 3'
        else: o = 'A' if a else 'B'; lc = 'one haplotype only'
        oc = (a if o == 'A' else b)[0]; other = 'B' if o == 'A' else 'A'; g = P[other].get(q)
        if LV[o].get(oc) == 'chromosome': sex += 1; continue     # the other haplotype has no such chromosome: reported apart
        k = classify(oc, g[0] if g else None, CP[o].get(oc, ('UNDEFINED', '.')), COP[other])
        T[COP[o][oc][0]][k] += 1; A[k] += 1; L[lc][k] += 1
    den = A['RIGHT'] + A['WRONG'] + A['ABSENT'] + A['UNMAPPED']
    print('family\treads\tright\twrong\tabsent\tunmapped\tundefined\taccuracy')
    for f, c in sorted(T.items()):
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        print(f, sum(c.values()), c['RIGHT'], c['WRONG'], c['ABSENT'], c['UNMAPPED'], c['UNDEFINED'], f'{c["RIGHT"] / d:.3f}' if d else '-', sep='\t')
    for lc, c in sorted(L.items()):
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        print(f'# {name}, lead {lc}: {c["RIGHT"] / max(1, d):.4f} of {d} (WRONG {c["WRONG"]}, ABSENT {c["ABSENT"]}, UNMAPPED {c["UNMAPPED"]}; UNDEFINED {c["UNDEFINED"]} left out)')
    print(f'# {name}: reads on a family copy {n}; on a chromosome the other haplotype lacks {sex} (apart); UNDEFINED {A["UNDEFINED"]}; scored {den}')
    sh = den / max(1, n - sex)
    print(f'# {name} gate: scored share {sh:.3f} (bar >= 0.80) -> ' + ('HOLDS' if sh >= 0.8 else 'FAILS'))
    print(f'# {name}: RIGHT {A["RIGHT"]}, WRONG {A["WRONG"]}, ABSENT {A["ABSENT"]}, UNMAPPED {A["UNMAPPED"]}')
    acc = A['RIGHT'] / max(1, den)
    print(f'# {name}: right on the other haplotype {acc:.4f} of {den} (bar >= 0.98) -> ' + ('HOLDS' if acc >= 0.98 else 'FAILS'))
    bad = sorted(((c['RIGHT'] / d, f, d) for f, c in T.items() for d in [c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']] if d >= 50))[:8]
    print(f'# {name}: lowest families (>= 50 reads): ' + '; '.join(f'{f} {a:.2f} ({d})' for a, f, d in bad))

def where(pos, cp, expected_span, pad=5000):
    """row 2084: is the other haplotype's primary AT the expected place? pos = (contig, start, end) or None;
    cp = counterpart entry of the origin copy with its place (contig, lo, hi) or None; expected_span = span of the right copy"""
    if pos is None: return 'no primary'
    c, s, e = pos
    for x in (cp, expected_span):
        if x and x[0] == c and s < x[2] + pad and e > x[1] - pad: return 'at the expected place'
    return 'elsewhere'

def handcheck(a_bam, b_bam, a_gtf, b_gtf, a_cop, b_cop, a2b, b2a, fams, out):
    """row 2084: per family of FAMS (comma list), every read that is not RIGHT on the other haplotype: where its primary
    there is, against the place the origin copy's counterpart names. Verdict per family by the registered rule."""
    import pysam
    fams = set(fams.split(',')); BY = {'A': gtf_blocks(a_gtf), 'B': gtf_blocks(b_gtf)}; COP = {'A': read_copies(a_cop), 'B': read_copies(b_cop)}
    P = {}
    for h, bam in (('A', a_bam), ('B', b_bam)):
        P[h] = {}
        for r in pysam.AlignmentFile(bam, check_sq=False):
            if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
            L = r.infer_read_length() or 0
            if L < MINLEN: continue
            P[h][r.query_name] = (copy_at(BY[h], r.reference_name, [tuple(b) for b in r.get_blocks()]), r.get_tag('NM') + L - r.query_alignment_length, (r.reference_name, r.reference_start, r.reference_end))
    reg = lambda x: (x.rsplit(':', 1)[0], *map(int, x.rsplit(':', 1)[1].split('-'))) if ':' in x and x != 'no such chromosome' else None
    CP = {}; PL = {}
    for h, p in (('A', a2b), ('B', b2a)):
        CP[h] = load_cp(p); PL[h] = {f[0]: reg(f[4]) for f in (l.rstrip('\n').split('\t') for l in list(open(p))[1:])}
    K = collections.defaultdict(collections.Counter); D = collections.defaultdict(collections.Counter); nfam = collections.Counter()
    with open(out, 'w') as w:
        w.write('read\tfamily\torigin_hap\torigin_copy\tdiff_origin\tdiff_other\tclass\texpected\tgot_copy\tgot_position\twhere\n')
        for q in set(P['A']) | set(P['B']):
            a, b = P['A'].get(q), P['B'].get(q); a = a if a and a[0] else None; b = b if b and b[0] else None
            if not a and not b: continue
            o = ('A' if a[1] <= b[1] else 'B') if a and b else ('A' if a else 'B'); other = 'B' if o == 'A' else 'A'
            oc = (a if o == 'A' else b)[0]; fam = COP[o][oc][0]
            if fam not in fams: continue
            g = P[other].get(q); cp = CP[o].get(oc, ('UNDEFINED', '.')); k = classify(oc, g[0] if g else None, cp, COP[other]); nfam[fam] += 1
            if k in ('RIGHT', 'UNDEFINED'): K[fam][k] += 1; continue
            exp = COP[other][cp[1]][1:4] if cp[0] == 'RIGHT' else None
            wh = where(g[2] if g else None, PL[o].get(oc), exp); K[fam][f'{k}: {wh}'] += 1
            D[fam][(oc, cp[1] if cp[0] == 'RIGHT' else cp[0], g[0] if g else None, wh)] += 1
            w.write(f'{q}\t{fam}\t{o}\t{oc}\t{(a if o == "A" else b)[1]}\t{g[1] if g else "."}\t{k}\t{cp[1] if cp[0] == "RIGHT" else cp[0]}\t{g[0] if g else "."}\t{"%s:%d-%d" % g[2] if g else "."}\t{wh}\n')
    for fam in sorted(fams):
        c = K[fam]; bad = sum(v for x, v in c.items() if x not in ('RIGHT', 'UNDEFINED')); at = sum(v for x, v in c.items() if x.endswith('at the expected place'))
        v = 'no failing reads' if not bad else 'CONSTRUCTION' if at >= 2 * bad / 3 else 'REAL' if at <= bad / 3 else 'MIXED'
        print(f'## {fam}: reads {nfam[fam]}, right {c["RIGHT"]}, undefined {c["UNDEFINED"]}, failing {bad}: at the expected place {at} ({at / max(1, bad):.3f}) -> {v}')
        print('#   copies: A ' + ', '.join(f'{cid} {x[1]}:{x[2]}-{x[3]} ({x[5]})' for cid, x in COP['A'].items() if x[0] == fam)[:400])
        print('#   copies: B ' + ', '.join(f'{cid} {x[1]}:{x[2]}-{x[3]} ({x[5]})' for cid, x in COP['B'].items() if x[0] == fam)[:400])
        for x, n in sorted(c.items(), key=lambda t: -t[1]): print(f'#   {x}\t{n}')
        for (oc, ex, got, wh), n in D[fam].most_common(8): print(f'#     origin {oc} -> expected {ex}, got {got}, {wh}: {n}')

def candidates(a, b):
    """rules 2: a, b = (copy, differences) on the two haplotypes or None -> ([('A' | 'B', copy)], lead class). Both copies are
    possible origins when they fit within LEAD - 1 differences; else the better one."""
    a = a if a and a[0] else None; b = b if b and b[0] else None
    if not a and not b: return [], None
    if not b: return [('A', a[0])], 'one haplotype only'
    if not a: return [('B', b[0])], 'one haplotype only'
    d = abs(a[1] - b[1])
    if d >= LEAD: return [('A', a[0]) if a[1] < b[1] else ('B', b[0])], 'clear'
    return [('A', a[0]), ('B', b[0])], 'equal fit'

def best_class(ks):
    for k in ('RIGHT', 'WRONG', 'UNMAPPED', 'ABSENT', 'UNDEFINED'):
        if k in ks: return k

def third(a_bam, b_bam, ref_bam, a_gtf, b_gtf, ref_cop, ref_gtf, a_cp, b_cp, a_cop, b_cop, name='sample'):
    """rules 2 (row 2085): real reads on a third genome (CHM13). Right = the reference primary is at the place of any possible
    origin copy."""
    P = {'A': hap_primaries(a_bam, gtf_blocks(a_gtf)), 'B': hap_primaries(b_bam, gtf_blocks(b_gtf))}
    CP = {'A': load_cp(a_cp), 'B': load_cp(b_cp)}; R = read_copies(ref_cop); C = placements(ref_bam, gtf_blocks(ref_gtf))
    COP = {'A': read_copies(a_cop), 'B': read_copies(b_cop)}
    T = collections.defaultdict(collections.Counter); L = collections.defaultdict(collections.Counter); n = 0
    for q in set(P['A']) | set(P['B']):
        cand, lc = candidates(P['A'].get(q), P['B'].get(q))
        if not cand: continue
        n += 1; got = C.get(q); g = got[0] if got else None
        k = best_class({classify(c, g, CP[h].get(c, ('UNDEFINED', '.')), R) for h, c in cand})
        T[COP[cand[0][0]][cand[0][1]][0]][k] += 1; L[lc][k] += 1
    report2(T, L, n, name, ('clear', 'equal fit', 'one haplotype only'))

def report2(T, L, n, name, rate_classes):
    A = collections.Counter()
    for lc in rate_classes: A.update(L[lc])
    den = A['RIGHT'] + A['WRONG'] + A['ABSENT'] + A['UNMAPPED']; tot = sum(A.values())
    print('family\treads\tright\twrong\tabsent\tunmapped\tundefined\taccuracy')
    for f, c in sorted(T.items()):
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        print(f, sum(c.values()), c['RIGHT'], c['WRONG'], c['ABSENT'], c['UNMAPPED'], c['UNDEFINED'], f'{c["RIGHT"] / d:.3f}' if d else '-', sep='\t')
    for lc, c in sorted(L.items()):
        d = c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']
        print(f'# {name}, {lc}: {c["RIGHT"] / max(1, d):.4f} of {d} (WRONG {c["WRONG"]}, ABSENT {c["ABSENT"]}, off a copy {c["UNMAPPED"]}; UNDEFINED {c["UNDEFINED"]} left out)')
    print(f'# {name}: reads on a family copy {n}; in the rate classes {tot}; UNDEFINED {A["UNDEFINED"]}; scored {den}')
    sh = den / max(1, tot)
    print(f'# {name} gate: scored share {sh:.3f} (bar >= 0.80) -> ' + ('HOLDS' if sh >= 0.8 else 'FAILS'))
    acc = A['RIGHT'] / max(1, den)
    print(f'# {name}: right {acc:.4f} of {den} (RIGHT {A["RIGHT"]}, WRONG {A["WRONG"]}, ABSENT {A["ABSENT"]}, off a copy {A["UNMAPPED"]}) (bar >= 0.98) -> ' + ('HOLDS' if acc >= 0.98 else 'FAILS'))
    Th = {f: c for f, c in T.items() if f != 'F259'}
    r = sum(c['RIGHT'] for c in Th.values()); d = sum(c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED'] for c in Th.values())
    print(f'# {name}, without HLA class I (pre-specified second reading; per-family table, every class): {r / max(1, d):.4f} of {d}')
    fam = [(c['RIGHT'] / d, f, d) for f, c in T.items() for d in [c['RIGHT'] + c['WRONG'] + c['ABSENT'] + c['UNMAPPED']] if d >= 50]
    print(f'# {name}: families with >= 50 reads {len(fam)}; at >= 0.98: {sum(a >= 0.98 for a, _, _ in fam)}; lowest: ' + '; '.join(f'{f} {a:.2f} ({d})' for a, f, d in sorted(fam)[:8]))

def otherhap2(a_bam, b_bam, a_gtf, b_gtf, a_cop, b_cop, a2b, b2a, name='sample'):
    """rules 2 (row 2085): the other haplotype as the close assembly, on the reads with a CLEAR origin (lead >= LEAD, or a family
    copy on one haplotype only). A read that fits both haplotypes equally has its own genome on either: counted, not rated."""
    P = {'A': hap_primaries(a_bam, gtf_blocks(a_gtf)), 'B': hap_primaries(b_bam, gtf_blocks(b_gtf))}
    CP = {'A': load_cp(a2b), 'B': load_cp(b2a)}; COP = {'A': read_copies(a_cop), 'B': read_copies(b_cop)}
    T = collections.defaultdict(collections.Counter); L = collections.defaultdict(collections.Counter); n = sex = 0; ONE = collections.Counter()
    LV = {h: {f[0]: f[5] for f in (l.rstrip('\n').split('\t') for l in list(open(p))[1:])} for h, p in (('A', a2b), ('B', b2a))}
    for q in set(P['A']) | set(P['B']):
        cand, lc = candidates(P['A'].get(q), P['B'].get(q))
        if not cand: continue
        n += 1
        if lc == 'equal fit': L[lc]['RIGHT'] += 0; L[lc]['n'] += 1; continue
        o, oc = cand[0]; other = 'B' if o == 'A' else 'A'; g = P[other].get(q)
        if LV[o].get(oc) == 'chromosome': sex += 1; continue     # as row 2081: the other haplotype has no such chromosome, counted apart
        k = classify(oc, g[0] if g else None, CP[o].get(oc, ('UNDEFINED', '.')), COP[other])
        T[COP[o][oc][0]][k] += 1; L[lc][k] += 1
        if lc == 'one haplotype only' and k != 'UNDEFINED':   # reported: does the read fit the other genome as well somewhere?
            d0 = P[o][q][1]
            ONE['no primary on the other haplotype' if not g else 'fits as well there, on no copy model (within 2 differences)' if g[1] - d0 < LEAD else 'fits worse there (>= 3 more differences)'] += 1
    print(f'# {name}: reads on a chromosome the other haplotype lacks (apart): {sex}')
    print(f'# {name}, reported: reads whose copy has no partner copy on the other haplotype: ' + ', '.join(f'{k} {v}' for k, v in ONE.most_common()))
    print(f'# {name}: reads that fit both haplotypes equally (not rated): {L["equal fit"]["n"]} of {n}')
    del L['equal fit']
    report2(T, L, n, name, ('clear', 'one haplotype only'))

def counts(scop, in_copies, r58):
    """gate G2 of row 2078 alone: copies per family against row 2058's maternal loci"""
    S = read_copies(scop); g58 = {f[2]: f[0] for f in (l.split('\t') for l in list(open(in_copies))[1:])}; mat = {}
    for l in open(r58):
        f = l.rstrip('\n').split('\t')
        if not f[0].startswith(('#', 'family')) and len(f) >= 6: mat[f[0]] = int(f[3])
    mine = collections.Counter(g58[v[5]] for v in S.values() if v[5] in g58)
    both = [f for f in mat if f in mine]; agree = sum(1 for f in both if mine[f] == mat[f] or (mat[f] >= 10 and abs(mine[f] - mat[f]) <= 1))
    print(f'# G2 copies per family equal row 2058 maternal loci (or within 1 at >= 10 loci): {agree} of {len(both)} = {agree / max(1, len(both)):.3f} (bar >= 0.80) -> ' + ('HOLDS' if agree >= 0.8 * len(both) else 'FAILS'))

def across(*tables):
    """row 2086: NAME=TABLE ... (per-family tables of `third`) -> B1, B2 and the families that fail on every reference"""
    T = {}; acc = {}
    for x in tables:
        n, p = x.split('=', 1); T[n] = {}; ok = True
        for l in open(p):
            f = l.rstrip('\n').split('\t')
            if ' gate: ' in l and 'FAILS' in l: ok = False
            if l.startswith('# ') and ': right ' in l and '(bar' in l: acc[n] = float(l.split(': right ')[1].split()[0])
            if l[0] != '#' and f[0] != 'family' and f[7] != '-' and int(f[1]) - int(f[6]) >= 50: T[n][f[0]] = float(f[7])
        if not ok: del T[n]; print(f'# {n}: a gate fails -> not read')
    print('# right per reference: ' + ', '.join(f'{n} {acc[n]:.4f}' for n in sorted(T)))
    refs = sorted(n for n in T if not n.startswith('CHM13'))   # CHM13 is shown beside the eight, not counted in the bars
    good = sum(acc[n] >= 0.98 for n in refs)
    print(f'# B1 right >= 0.98 on {good} of {len(refs)} references (bar >= 6) -> ' + ('not read (fewer than 6 pass the gates)' if len(refs) < 6 else 'HOLDS' if good >= 6 else 'FAILS'))
    fails = collections.Counter(f for n in refs for f, a in T[n].items() if a < 0.98); seen = collections.Counter(f for n in refs for f in T[n])
    often = [f for f, k in fails.items() if k >= len(refs) / 2]
    print(f'# B2 families under 0.98 somewhere: {len(fails)}; under 0.98 on at least half of the references: {len(often)} (bar >= half) -> ' + ('HOLDS' if fails and len(often) >= len(fails) / 2 else 'FAILS'))
    every = sorted(f for f, k in fails.items() if k == len(refs))
    print(f'# families under 0.98 on every reference ({len(every)}): ' + ', '.join(f'{f} {min(T[n][f] for n in refs):.2f}-{max(T[n][f] for n in refs):.2f}' for f in every))
    print(f'# families with >= 50 reads on every reference: {sum(1 for f, k in seen.items() if k == len(refs))}; never under 0.98: {sum(1 for f, k in seen.items() if k == len(refs) and f not in fails)}')

def gap_class(ms_primary, ms_alt):
    """row 2088: how an alternative alignment stands against the primary on the `ms` score"""
    if ms_alt is None: return 'no alignment at that place'
    d = ms_primary - ms_alt
    return 'ties or beats the primary' if d <= 0 else 'within 10 of the primary' if d <= 10 else 'more than 10 below'

def ceiling(a_bam, b_bam, ref_bam, a_gtf, b_gtf, ref_cop, ref_gtf, a_cp, b_cp, a_cop, b_cop, name='sample'):
    """row 2088: the ceiling of any method that re-ranks a read's alignments on the reference. For reads whose primary is at
    the WRONG place (rules 2, as `third`): is an alignment at the right place among the read's records, and how far below
    the primary? For reads whose primary is RIGHT: is there a wrong-place family alignment that ties it (what a re-ranker
    can break)?"""
    import pysam
    P = {'A': hap_primaries(a_bam, gtf_blocks(a_gtf)), 'B': hap_primaries(b_bam, gtf_blocks(b_gtf))}
    CP = {'A': load_cp(a_cp), 'B': load_cp(b_cp)}; R = read_copies(ref_cop); by = gtf_blocks(ref_gtf)
    REC = collections.defaultdict(list)
    for r in pysam.AlignmentFile(ref_bam, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        ms = r.get_tag('ms') if r.has_tag('ms') else r.get_tag('AS')
        REC[r.query_name].append((not r.is_secondary, ms, copy_at(by, r.reference_name, [tuple(b) for b in r.get_blocks()])))
    W = collections.Counter(); B = collections.Counter(); nrec = collections.Counter(); n = collections.Counter()
    for q in set(P['A']) | set(P['B']):
        cand, lc = candidates(P['A'].get(q), P['B'].get(q))
        if not cand: continue
        recs = REC.get(q, []); pr = [x for x in recs if x[0]]
        if not pr: continue
        cls = lambda g: best_class({classify(c, g, CP[h].get(c, ('UNDEFINED', '.')), R) for h, c in cand})
        k = cls(pr[0][2]); n[k] += 1
        alts = [(ms, cls(c)) for p, ms, c in recs if not p and c]
        if k == 'WRONG':
            right = [ms for ms, x in alts if x == 'RIGHT']; W[gap_class(pr[0][1], max(right) if right else None)] += 1
            nrec['wrong reads with any secondary on a family copy'] += bool(alts)
        elif k == 'RIGHT':
            wrong = [ms for ms, x in alts if x == 'WRONG']; B[gap_class(pr[0][1], max(wrong) if wrong else None)] += 1
    nw = n['WRONG']; nr = n['RIGHT']
    print(f'# {name}: primaries RIGHT {nr}, WRONG {nw}, other classes {sum(v for k, v in n.items() if k not in ("RIGHT", "WRONG"))}')
    print(f'# S0 reproduces row 2085 D1 (RIGHT 124828, WRONG 597): {nr} / {nw} -> ' + ('HOLDS' if (nr, nw) == (124828, 597) else 'FAILS'))
    for k in ('ties or beats the primary', 'within 10 of the primary', 'more than 10 below', 'no alignment at that place'):
        print(f'# WRONG primaries, best alignment at the RIGHT place: {k}\t{W[k]}\t{W[k] / max(1, nw):.3f}')
    reach = W['ties or beats the primary'] + W['within 10 of the primary']
    print(f'# Z1 ceiling of re-ranking within 10: {reach} of {nw} = {reach / max(1, nw):.3f} (bar >= 0.50) -> ' + ('HOLDS: something to gain' if reach >= 0.5 * nw else 'FAILS: closed'))
    print(f'# as a share of all scored reads: {reach / max(1, nr + nw):.5f}')
    for k in ('ties or beats the primary', 'within 10 of the primary'):
        print(f'# RIGHT primaries with a WRONG-place family alignment that {k}\t{B[k]}\t{B[k] / max(1, nr):.4f}')
    risk = B['ties or beats the primary'] + B['within 10 of the primary']
    print(f'# Z2 reads a re-ranker within 10 can break for each it can fix: {risk} / {reach} = {risk / max(1, reach):.1f}')

BANDS = (0, 10, 20, 50, None)   # row 2094: `ms` below the read's best alignment that still enters the set; None = every record minimap2 reported

def records(bam, by):
    """-> {read: [(primary?, ms, place key, copy)]}; place key = the copy under the record, or (contig, start) off every copy"""
    import pysam
    REC = collections.defaultdict(list)
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        c = copy_at(by, r.reference_name, [tuple(b) for b in r.get_blocks()])
        REC[r.query_name].append((not r.is_secondary, r.get_tag('ms') if r.has_tag('ms') else r.get_tag('AS'), c or (r.reference_name, r.reference_start), c))
    return REC

def set_stats(recs, cls):
    """row 2094: recs of one read, cls(copy) -> class. -> (class of the primary, {band: (the set holds a RIGHT place, places in the set)}).
    The set of a band = the primary and every record within `band` ms of the read's best record."""
    pr = [x for x in recs if x[0]]
    if not pr: return cls(None), {b: (False, 0) for b in BANDS}
    k = cls(pr[0][3]); top = max(x[1] for x in recs); out = {}
    for b in BANDS:
        mem = [x for x in recs if x[0] or b is None or x[1] >= top - b]
        out[b] = (k == 'RIGHT' or any(cls(x[3]) == 'RIGHT' for x in mem if x[3]), len({x[2] for x in mem}))
    return k, out

def set_report(N, S, name, s0=None):
    """N = Counter of primary classes; S[band] = Counter(right, fixed, multi, places). Bars of row 2094 on the band of 10."""
    den = N['RIGHT'] + N['WRONG'] + N['ABSENT'] + N['UNMAPPED']; nw = N['WRONG']
    print(f'# {name}: scored {den}; primary RIGHT {N["RIGHT"]} ({N["RIGHT"] / max(1, den):.4f}), WRONG {nw}, ABSENT {N["ABSENT"]}, off a copy {N["UNMAPPED"]}; UNDEFINED {N["UNDEFINED"]} left out')
    if s0: print(f'# {name} S0 reproduces RIGHT {s0[0]}, WRONG {s0[1]}: ' + ('HOLDS' if (N['RIGHT'], nw) == tuple(s0) else 'FAILS'))
    print('band\tright place in the set\tshare\twrong primaries repaired\tshare of wrong\treads with one place\tshare\tmean places of the others\trepaired per read given a set')
    for b in BANDS:
        c = S[b]; m = c['multi']
        print('all records' if b is None else b, c['right'], f'{c["right"] / max(1, den):.4f}', c['fixed'], f'{c["fixed"] / max(1, nw):.3f}', den - m, f'{(den - m) / max(1, den):.4f}', f'{c["places"] / max(1, m):.2f}', f'{c["fixed"] / max(1, m):.3f}', sep='\t')
    c, a = S[10], S[None]; fx = c['fixed'] / max(1, nw); one = (den - c['multi']) / max(1, den); e10 = c['fixed'] / max(1, c['multi']); eall = a['fixed'] / max(1, a['multi'])
    print(f'# {name} C1 wrong primaries with the right place in the set (band 10): {c["fixed"]} of {nw} = {fx:.3f} (bar >= 0.333) -> ' + ('HOLDS' if fx >= 1 / 3 else 'FAILS'))
    print(f'# {name} C2 reads given one place (band 10): {one:.4f} (bar >= 0.98) -> ' + ('HOLDS' if one >= 0.98 else 'FAILS'))
    print(f'# {name} C3 repaired per read given a set, band 10 against all records: {e10:.3f} / {eall:.3f} (bar >= 2 x) -> ' + ('HOLDS' if e10 >= 2 * eall and c['fixed'] else 'FAILS'))

def set_add(N, S, k, st):
    N[k] += 1
    if k not in ('RIGHT', 'WRONG', 'ABSENT', 'UNMAPPED'): return
    for b, (ok, n) in st.items():
        ok = ok and k in ('RIGHT', 'WRONG'); S[b]['right'] += ok; S[b]['fixed'] += ok and k == 'WRONG'
        if n > 1: S[b]['multi'] += 1; S[b]['places'] += n

FEATS = ('gap_pri', 'gap_best', 'dAS', 'dNM', 'dde', 'lcm', 'ls1', 'dalen', 'same_shape', 'dintrons', 'mapq', 'near', 'rlen_kb')
FBAND = 50; FEAT_OUT = os.environ.get('OGS_FEAT_OUT'); FROWS = []; ONE_PLACE = 0.985   # row 2095

def feat_records(bam, by):
    """row 2095: `records` plus what minimap2 wrote on the record: AS, NM, de (divergence), cm (minimizers on the chain), s1
    (chaining score), aligned read bases, the shape of row 2090, introns, MAPQ, read length. The first four fields are those of `records`."""
    import pysam
    REC = collections.defaultdict(list)
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        t = dict(r.get_tags()); c = copy_at(by, r.reference_name, [tuple(b) for b in r.get_blocks()])
        REC[r.query_name].append((not r.is_secondary, t['ms'] if 'ms' in t else t['AS'], c or f'{r.reference_name}:{r.reference_start}', c, t.get('AS', 0), t.get('NM', 0), t.get('de', 0.0), t.get('cm', 0), t.get('s1', 0),
                                  r.query_alignment_length, hash(shape(r)), sum(op == 3 for op, _ in r.cigartuples), r.mapping_quality, r.infer_read_length() or 0))
    return REC

def feat_rows(recs, cls):
    """row 2095 -> [(place key, the record is at a RIGHT place, features against the primary)] for the records within FBAND `ms` of
    the read's best that lie at another place than the primary"""
    import math
    pr = [x for x in recs if x[0]]
    if not pr: return []
    p = pr[0]; top = max(x[1] for x in recs); near = sum(x[1] >= top - 10 for x in recs); rows = []
    for x in recs:
        if x[0] or x[2] == p[2] or x[1] < top - FBAND: continue
        rows.append((x[2], bool(x[3]) and cls(x[3]) == 'RIGHT', (p[1] - x[1], top - x[1], p[4] - x[4], x[5] - p[5], x[6] - p[6], math.log((x[7] + 1) / (p[7] + 1)),
                     math.log((max(x[8], 0) + 1) / (max(p[8], 0) + 1)), p[9] - x[9], int(x[10] == p[10]), x[11] - p[11], p[12], near, p[13] / 1000)))
    return rows

def feat_add(q, k, recs, cls):
    if FEAT_OUT and k in ('RIGHT', 'WRONG', 'ABSENT', 'UNMAPPED'):
        FROWS.extend((q, k, key, int(ok), *f) for key, ok, f in feat_rows(recs, cls))

def feat_write(N, name):
    if not FEAT_OUT: return
    with open(FEAT_OUT, 'w') as o:
        print(f'#{name}', N['RIGHT'] + N['WRONG'] + N['ABSENT'] + N['UNMAPPED'], N['RIGHT'], N['WRONG'], sep='\t', file=o)
        print('read', 'primary_class', 'place', 'right', *FEATS, sep='\t', file=o)
        for r in FROWS: print(*r, sep='\t', file=o)

def feat_load(p):
    import numpy as np
    with open(p) as f:
        h = f.readline().rstrip('\n').split('\t'); f.readline(); rows = [l.rstrip('\n').split('\t') for l in f]
    X = np.array([[float(v) for v in r[4:]] for r in rows]).reshape(len(rows), len(FEATS))
    return h[0][1:], int(h[1]), int(h[2]), int(h[3]), rows, X

def feat_p(M, X):
    import numpy as np
    return 1 / (1 + np.exp(-np.clip(((X - M['mean']) / M['sd']) @ np.array(M['w'][1:]) + M['w'][0], -30, 30)))

def arm_counts(rows, take):
    """rows of one reference, take[i] = the record enters the set -> (reads given a set, places in those sets, wrong primaries repaired)"""
    keys = collections.defaultdict(set); fixed = set()
    for r, t in zip(rows, take):
        if t:
            keys[r[0]].add(r[2])
            if r[1] == 'WRONG' and r[3] == '1': fixed.add(r[0])
    return len(keys), sum(len(v) + 1 for v in keys.values()), len(fixed)

def setmodel(what, model, *tables):
    """row 2095. train: a logistic model of 'this record is at the right place and the primary is not' on the tables, and the
    cut that leaves ONE_PLACE of their reads with one place. apply NAME=table ...: arm A (exact `ms` ties) and arm B (the model)."""
    import numpy as np, json
    if what == 'train':
        D = [feat_load(p) for p in tables]; X = np.vstack([d[5] for d in D]); rows = [r for d in D for r in d[4]]
        y = np.array([r[1] == 'WRONG' and r[3] == '1' for r in rows], float); M = {'mean': X.mean(0).tolist(), 'sd': (X.std(0) + 1e-9).tolist()}
        Z = np.hstack([np.ones((len(X), 1)), (X - M['mean']) / M['sd']]); w = np.zeros(Z.shape[1])
        for _ in range(50):                                   # Newton steps of a ridge logistic regression
            p = 1 / (1 + np.exp(-np.clip(Z @ w, -30, 30))); H = (Z * (p * (1 - p))[:, None]).T @ Z + 1e-3 * np.eye(len(w))
            step = np.linalg.solve(H, Z.T @ (p - y) + 1e-3 * w); w -= step
            if np.abs(step).max() < 1e-8: break
        M['w'] = w.tolist(); p = feat_p(M, X); best = collections.defaultdict(float)
        for i, (d, r) in enumerate((d, r) for d in D for r in d[4]): best[(d[0], r[0])] = max(best[(d[0], r[0])], p[i])
        den = sum(d[1] for d in D); room = int((1 - ONE_PLACE) * den); v = sorted(best.values(), reverse=True)
        M['cut'] = float(v[room - 1]) if 0 < room <= len(v) else 0.0
        M['features'] = FEATS; json.dump(M, open(model, 'w'), indent=1)
        print(f'# model on {len(tables)} references, {len(X)} records ({int(y.sum())} repairs), {den} reads; cut {M["cut"]:.4f} leaves {ONE_PLACE} of the reads with one place')
        for f, c in sorted(zip(('intercept',) + FEATS, w), key=lambda t: -abs(t[1])): print(f'# weight (standardised)\t{f}\t{c:+.3f}')
        return
    M = json.load(open(model))
    print('reference\tarm\tprimary right\tright place in the set\twrong primaries repaired\tshare of wrong\treads with one place\tmean places of the others')
    for a in tables:
        name, p = a.split('=', 1); _, den, nr, nw, rows, X = feat_load(p); gb = X[:, FEATS.index('gap_best')]; res = {}
        for arm, take in (('A exact ties', gb == 0), ('B model', feat_p(M, X) >= M['cut']), ('band 10', gb <= 10)):
            m, pl, fx = arm_counts(rows, take); res[arm] = (fx / max(1, nw), (den - m) / max(1, den))
            print(name, arm, f'{nr / den:.4f}', f'{(nr + fx) / den:.4f}', f'{fx} of {nw}', f'{fx / max(1, nw):.3f}', f'{(den - m) / den:.4f}', f'{pl / max(1, m):.2f}', sep='\t')
        A, B = res['A exact ties'], res['B model']
        print(f'# {name}\tA1 one place >= 0.98: {"HOLDS" if A[1] >= 0.98 else "FAILS"}\tA2 repaired >= 0.10: {"HOLDS" if A[0] >= 0.10 else "FAILS"}\tB1 one place >= 0.98: {"HOLDS" if B[1] >= 0.98 else "FAILS"}\tB2 repaired >= A + 0.10: {"HOLDS" if B[0] >= A[0] + 0.10 else "FAILS"}')

def place_fn(R, CPs):
    """rows 2096-2099: the truth's own unit. -> (place of a reference copy or of an off-copy key, place of a counterpart row).
    A copy inside an array of the counterpart tables is the (merged) array; any other copy, or a record on no copy, is itself."""
    arr = collections.defaultdict(list)
    for CP in CPs:
        for v in CP.values():
            if v[0] == 'ARRAY': arr[(v[1][0], v[1][1])].append((v[1][2] - 1000, v[1][3] + 1000))
    for k, v in arr.items():
        m = []
        for lo, hi in sorted(v):
            if m and lo <= m[-1][1]: m[-1][1] = max(m[-1][1], hi)
            else: m.append([lo, hi])
        arr[k] = m
    def span(f, c, s, e):
        for lo, hi in arr.get((f, c), ()):
            if s < hi and e > lo: return f'{f}@{c}:{lo}-{hi}'
    def of(g):
        return (span(*R[g][:4]) or g) if g in R else g
    def truth(cp):
        return of(cp[1]) if cp[0] == 'RIGHT' else span(cp[1][0], cp[1][1], cp[1][2], cp[1][3]) if cp[0] == 'ARRAY' else None
    return of, truth

def readtab(out, a_bam, b_bam, ref_bam, a_gtf, b_gtf, ref_cop, ref_gtf, a_cp, b_cp, a_cop, b_cop):
    """rows 2096-2099: one line per read of `setthird` (reads, truth and classes unchanged) with what the four rows count:
    the true place when there is one, the primary's MAPQ and `de`, the `ms` lead of the primary over the best record at
    another copy, and the places of the records within 10 `ms` of the read's best (the primary's place first)."""
    P = {'A': hap_primaries(a_bam, gtf_blocks(a_gtf)), 'B': hap_primaries(b_bam, gtf_blocks(b_gtf))}
    CP = {'A': load_cp(a_cp), 'B': load_cp(b_cp)}; R = read_copies(ref_cop); REC = feat_records(ref_bam, gtf_blocks(ref_gtf))
    COP = {'A': read_copies(a_cop), 'B': read_copies(b_cop)}; of, truth = place_fn(R, (CP['A'], CP['B']))
    with open(out, 'w') as o:
        print('read', 'family', 'class', 'true_place', 'mapq', 'de', 'lead', 'copies_tied', 'copies_within10', 'places', 'primary_copy', sep='\t', file=o)
        for q in sorted(set(P['A']) | set(P['B'])):
            cand, lc = candidates(P['A'].get(q), P['B'].get(q)); recs = REC.get(q, ())
            pr = [x for x in recs if x[0]]
            if not cand or not pr: continue
            p = pr[0]; cps = [CP[h].get(c, ('UNDEFINED', '.')) for h, c in cand]
            k = best_class({classify(c, p[3], x, R) for (h, c), x in zip(cand, cps)})
            tp = {truth(x) for x in cps if x[0] in ('RIGHT', 'ARRAY')} - {None}
            top = max(x[1] for x in recs); other = [x[1] for x in recs if x[2] != p[2]]
            mem = {}                                                     # place -> smallest gap to the read's best; the primary first
            for x in [p] + [x for x in recs if not x[0] and x[1] >= top - 10]:
                pl = of(x[3]) if x[3] else x[2]; mem[pl] = min(mem.get(pl, 99), top - x[1])
            print(q, COP[cand[0][0]][cand[0][1]][0], k, tp.pop() if len(tp) == 1 else '.', p[12], p[6], p[1] - max(other) if other else 999,
                  len({x[2] for x in recs if x[0] or x[1] >= top}), len({x[2] for x in recs if x[0] or x[1] >= top - 10}), ','.join(f'{a}|{g}' for a, g in mem.items()), p[3] or '.', sep='\t', file=o)

def auc(score, bad):
    """probability that a rightly placed read has a higher score than a wrongly placed one (ties count half)"""
    import numpy as np
    s = np.asarray(score, float); b = np.asarray(bad, bool); u, inv, cnt = np.unique(s, return_inverse=True, return_counts=True)
    rank = (np.cumsum(cnt) - (cnt - 1) / 2)[inv]; ng, nb = (~b).sum(), b.sum()
    return float((rank[~b].sum() - ng * (ng + 1) / 2) / max(1, ng * nb))

def errors_at(score, bad, keep):
    """wrong reads among the `keep` reads of highest score, reads of one score taken in proportion (a fair draw among ties)"""
    import numpy as np
    s = np.asarray(score, float); b = np.asarray(bad, bool); got = err = 0.0
    for v in np.unique(s)[::-1]:
        m = s == v; n = int(m.sum()); take = min(n, keep - got)
        err += b[m].sum() * take / n; got += take
        if got >= keep: break
    return float(err)

def spearman(x, y):
    import numpy as np
    r = lambda v: np.unique(np.asarray(v, float), return_inverse=True)[1].astype(float)   # dense ranks: ties share a rank
    a, b = r(x), r(y)
    return float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else 0.0

def readstat(*tables):
    """rows 2096-2099 from the read tables. Arguments GROUP:NAME=table (GROUP dev or new). Bars are counted on the `new` references,
    row 2096's on all."""
    import numpy as np, math, statistics
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import eq_classes as E
    DEN = ('RIGHT', 'WRONG', 'ABSENT', 'UNMAPPED'); REF = {}; FAM = collections.defaultdict(dict); V = collections.defaultdict(list)
    for a in tables:
        grp, rest = a.split(':', 1); name, path = rest.split('=', 1)
        rows = [l.rstrip('\n').split('\t') for l in list(open(path))[1:]]; rows = [r for r in rows if r[2] in DEN]; n = len(rows)
        bad = np.array([r[2] != 'RIGHT' for r in rows]); mapq = np.array([int(r[4]) for r in rows]); de = np.array([float(r[5]) for r in rows]); lead = np.array([int(r[6]) for r in rows])
        mem = [[(x.rsplit('|', 1)[0], int(x.rsplit('|', 1)[1])) for x in r[9].split(',')] for r in rows]
        acc = 1 - bad.mean()
        # row 2096: what the BAM alone says about the reference
        REF[name] = (grp, acc, de.mean(), (lead <= 10).mean(), mapq.mean())
        byf = collections.defaultdict(list)
        for r, b, d in zip(rows, bad, de): byf[r[1]].append((b, d))
        for f, v in byf.items():
            if len(v) >= 50: FAM[f][name] = (1 - sum(b for b, _ in v) / len(v), sum(d for _, d in v) / len(v))
        # row 2097: the lead in ms against MAPQ as a confidence
        clear = lead > 10; keep = int(clear.sum()); e_ours = int(bad[clear].sum()); e_mapq = errors_at(mapq, bad, keep); a_l, a_m = auc(lead, bad), auc(mapq, bad)
        # row 2098: reads per place
        T = collections.Counter(); EST = {k: collections.Counter() for k in ('primary', 'split ties', 'split 10', 'EM')}; cl = collections.Counter(); placed = collections.Counter(); nt = 0
        for r, m in zip(rows, mem):
            if r[3] == '.': continue
            nt += 1; T[r[3]] += 1; EST['primary'][m[0][0]] += 1
            t0 = [m[0]] + [x for x in m[1:] if x[1] == 0]
            for pl, _ in t0: EST['split ties'][pl] += 1 / len(t0)
            for pl, _ in m: EST['split 10'][pl] += 1 / len(m)
            if len(m) == 1: placed[m[0][0]] += 1
            else: cl[frozenset((pl, math.exp(-g)) for pl, g in m)] += 1
        EST['EM'] = collections.Counter(placed); EST['EM'].update({k: v - placed.get(k, 0) for k, v in E.em_weighted(cl, placed).items()})
        mis = {k: 0.5 * sum(abs(v.get(pl, 0) - T.get(pl, 0)) for pl in set(v) | set(T)) / max(1, nt) for k, v in EST.items()}
        agree = sum((m[0][0] == r[3]) == (r[2] == 'RIGHT') for r, m in zip(rows, mem) if r[3] != '.') / max(1, nt)
        # row 2099: one place, at the truth's level and at copy level
        one = {'ties, places': np.mean([len({m[0][0]} | {pl for pl, g in m if g == 0}) == 1 for m in mem]), '10, places': np.mean([len(m) == 1 for m in mem]),
               'ties, copies': np.mean([int(r[7]) == 1 for r in rows]), '10, copies': np.mean([int(r[8]) == 1 for r in rows])}
        V['M1'].append((grp, a_l >= a_m + 0.02)); V['M2'].append((grp, e_ours <= 0.9 * e_mapq)); V['Q1'].append((grp, mis['EM'] <= 0.9 * mis['primary'])); V['Q2'].append((grp, mis['split 10'] <= 0.9 * mis['primary']))
        V['P1'].append((grp, one['10, places'] >= 0.98)); V['P2'].append((grp, one['ties, places'] >= 0.98))
        print(f'{grp}\t{name}\treads {n}\tprimary right {acc:.4f}')
        print(f'  2096\tmean de {de.mean():.5f}\tshare with a rival within 10 {(lead <= 10).mean():.4f}\tmean MAPQ {mapq.mean():.2f}')
        print(f'  2097\tAUC lead {a_l:.4f}\tAUC MAPQ {a_m:.4f}\tclear reads {keep} ({keep / n:.4f})\twrong among them {e_ours} ({e_ours / max(1, keep):.5f})\twrong among as many reads by MAPQ {e_mapq:.1f} ({e_mapq / max(1, keep):.5f})')
        print(f'  2098\treads with one true place {nt}\tclass and place agree {agree:.4f}\tmisallocated: ' + '\t'.join(f'{k} {v:.4f}' for k, v in mis.items()) + f'\t{E.em_note()}')
        print('  2099\tone place: ' + '\t'.join(f'{k} {v:.4f}' for k, v in one.items()))
    names = list(REF); rho = lambda i: spearman([REF[x][i] for x in names], [REF[x][1] for x in names])
    print(f'# 2096 R1 over {len(names)} references, Spearman of primary-right with: mean de {rho(2):+.3f} (bar <= -0.60 -> ' + ('HOLDS' if rho(2) <= -0.6 else 'FAILS') + f'); reported: share with a rival within 10 {rho(3):+.3f}, mean MAPQ {rho(4):+.3f}')
    best = min(names, key=lambda x: REF[x][2]); order = sorted(names, key=lambda x: -REF[x][1])
    print(f'# 2096 reported: lowest mean de = {best}, rank {order.index(best) + 1} of {len(names)} by primary-right; best by truth = {order[0]}')
    fr = [spearman([v[x][1] for x in names], [v[x][0] for x in names]) for f, v in FAM.items() if len(v) == len(names) and max(a for a, _ in v.values()) - min(a for a, _ in v.values()) >= 0.05]
    med = statistics.median(fr) if fr else 0.0
    print(f'# 2096 R2 families with >= 50 reads on every reference and a spread of >= 0.05: {len(fr)}; median Spearman of family mean de with family primary-right {med:+.3f} (bar <= -0.50, >= 10 families -> ' + ('HOLDS' if len(fr) >= 10 and med <= -0.5 else 'FAILS') + ')')
    for b, row, txt in (('M1', 2097, 'AUC of the lead >= AUC of MAPQ + 0.02'), ('M2', 2097, 'wrong among clear reads <= 0.9 x MAPQ at the same number of reads'), ('Q1', 2098, 'EM misallocation <= 0.9 x primary'),
                        ('Q2', 2098, 'equal split within 10 <= 0.9 x primary'), ('P1', 2099, 'one place (truth level) >= 0.98, band 10'), ('P2', 2099, 'one place (truth level) >= 0.98, exact ties')):
        new = [ok for g, ok in V[b] if g == 'new']; dev = [ok for g, ok in V[b] if g == 'dev']
        print(f'# {row} {b} {txt}: new {sum(new)} of {len(new)} (bar >= 6 of 8) -> ' + ('HOLDS' if sum(new) >= 6 else 'FAILS') + f'; development {sum(dev)} of {len(dev)}')

def panel_counts(cls, target):
    """row 2100: cls = {reference: {read: class}} -> Counter for one target. A read counts when at least half of the other
    references score it (RIGHT / WRONG / ABSENT / off a copy); `most` = more than half of those that do."""
    others = [r for r in cls if r != target]; C = collections.Counter()
    for q, k in cls[target].items():
        ks = [cls[r][q] for r in others if q in cls[r]]
        if 2 * len(ks) < len(others): C[k, 'too few references'] += 1; continue
        right = sum(x == 'RIGHT' for x in ks); wrong = sum(x == 'WRONG' for x in ks)
        C[k, 'right on most others' if 2 * right > len(ks) else 'wrong on most others' if 2 * wrong > len(ks) else 'mixed'] += 1
    return C

def panelceil(*tables):
    """row 2100: the ceiling of a vote across separately mapped references, from the read tables of rows 2096-2099.
    Arguments GROUP:NAME=table; bars on the `new` targets, the panel is every other reference."""
    DEN = ('RIGHT', 'WRONG', 'ABSENT', 'UNMAPPED'); cls = {}; grp = {}
    for a in tables:
        g, rest = a.split(':', 1); name, path = rest.split('=', 1); grp[name] = g
        cls[name] = {f[0]: f[2] for f in (l.rstrip('\n').split('\t') for l in list(open(path))[1:]) if f[2] in DEN}
    print('group\ttarget\treads\tprimary right\twrong primaries\tof them right on most others\tshare\tright primaries wrong on most others\tat risk per recoverable\tright place if every recoverable read were moved and every read at risk lost\tabsent or off a copy\tof them right on most others')
    V = collections.defaultdict(list)
    for t in cls:
        C = panel_counts(cls, t); n = len(cls[t]); nr = sum(v for (k, _), v in C.items() if k == 'RIGHT'); nw = sum(v for (k, _), v in C.items() if k == 'WRONG')
        rec = C['WRONG', 'right on most others']; risk = C['RIGHT', 'wrong on most others']; na = n - nr - nw; arec = C['ABSENT', 'right on most others'] + C['UNMAPPED', 'right on most others']
        V['V1'].append((grp[t], 3 * rec >= nw)); V['V2'].append((grp[t], 2 * risk <= rec and rec > 0))
        print(grp[t], t, n, f'{nr / n:.4f}', nw, rec, f'{rec / max(1, nw):.3f}', risk, f'{risk / max(1, rec):.2f}', f'{(nr + rec - risk) / n:.4f}', na, arec, sep='\t')
    for b, txt in (('V1', '>= 1/3 of the wrong primaries are right on most other references'), ('V2', 'right primaries that are wrong on most others <= half of the recoverable ones')):
        new = [ok for g, ok in V[b] if g == 'new']; dev = [ok for g, ok in V[b] if g == 'dev']
        print(f'# 2100 {b} {txt}: new {sum(new)} of {len(new)} (bar >= 6 of 8) -> ' + ('HOLDS' if sum(new) >= 6 else 'FAILS') + f'; development {sum(dev)} of {len(dev)}')

def vote_one(votes, npanel, frac):
    """row 2101: the places the panel's references carry over for one read -> the place to move to, or None. At least half
    of the panel must vote, and one place must hold more than `frac` of the votes."""
    if not votes or 2 * len(votes) < npanel: return None
    k, n = collections.Counter(votes).most_common(1)[0]
    return k if n > frac * len(votes) else None

def panelvote(name, t_cop, t_tab, a_cp, b_cp, *panel):
    """row 2101: a vote across separately mapped references. panel = NAME=read table,counterpart table of NAME's copies on the
    target. A read's primary copy on each panel reference is carried to the target's place by that table; the read moves
    when the vote names another place than the target's primary. Scored against the read's true place (a_cp, b_cp: the
    individual's tables on the target, used for the truth's units only)."""
    R = read_copies(t_cop); ofT, _ = place_fn(R, (load_cp(a_cp), load_cp(b_cp)))
    P = [(a.split('=', 1)[0], *a.split('=', 1)[1].split(',')) for a in panel]; CPS = [load_cp(cp) for _, _, cp in P]
    ofP, trP = place_fn(R, CPS); members = collections.defaultdict(set)
    for g in R: members[ofP(g)].add(ofT(g))
    L = []                                               # per panel reference: read -> place on the target, or ABSENT
    for (nm, tab, _), CP in zip(P, CPS):
        d = {}
        for f in (l.rstrip('\n').split('\t') for l in list(open(tab))[1:]):
            row = CP.get(f[10])
            if row is None or row[0] == 'UNDEFINED': continue
            d[f[0]] = 'ABSENT' if row[0] == 'ABSENT' else trP(row)
        L.append(d)
    n = len(P); N = collections.Counter(); A = {fr: collections.Counter() for fr in ('2/3', '1/2')}; FL = collections.Counter(); voters = 0
    for f in (l.rstrip('\n').split('\t') for l in list(open(t_tab))[1:]):
        q, k, tp, pc = f[0], f[2], f[3], f[10]
        if k not in ('RIGHT', 'WRONG', 'ABSENT', 'UNMAPPED'): continue
        N[k] += 1; got = [d[q] for d in L if q in d]; votes = [x for x in got if x and x != 'ABSENT']; voters += 2 * len(votes) >= n
        cur = ofP(pc) if pc != '.' else None
        for fr, x in (('2/3', 2 / 3), ('1/2', 1 / 2)):
            mv = vote_one(votes, n, x)
            if mv is None or mv == cur: continue
            ok = tp != '.' and tp in members[mv]; A[fr]['moved'] += 1
            A[fr]['fixed'] += ok and k != 'RIGHT'; A[fr]['broken'] += k == 'RIGHT' and not ok; A[fr]['fixed wrong-class'] += ok and k == 'WRONG'
        if 2 * len(got) >= n and 2 * sum(x == 'ABSENT' for x in got) > len(got): FL[k] += 1
    den = sum(N.values()); nw = N['WRONG']
    print(f'# {name}: panel {n}; reads {den}; primary RIGHT {N["RIGHT"]} ({N["RIGHT"] / den:.4f}), WRONG {nw}, absent or off a copy {den - N["RIGHT"] - nw}; reads with at least half the panel voting {voters} ({voters / den:.3f})')
    for fr, c in A.items():
        after = (N['RIGHT'] + c['fixed'] - c['broken']) / den
        print(f'# {name} vote > {fr}: moved {c["moved"]}, fixed {c["fixed"]} ({c["fixed wrong-class"]} of the {nw} wrong primaries = {c["fixed wrong-class"] / max(1, nw):.3f}), broken {c["broken"]}; right after {after:.4f} ({after - N["RIGHT"] / den:+.4f})')
    c = A['2/3']; after = (N['RIGHT'] + c['fixed'] - c['broken']) / den
    w1 = c['fixed'] >= 2 * c['broken'] and c['fixed wrong-class'] >= 0.2 * nw; w2 = after - N['RIGHT'] / den >= 0.001
    print(f'# {name} W1 fixed >= 2 x broken and >= 0.20 of the wrong primaries: ' + ('HOLDS' if w1 else 'FAILS') + '; W2 right share +0.001 or more: ' + ('HOLDS' if w2 else 'FAILS'))
    fl = sum(FL.values())
    print(f'# {name} reported, flag "most of the panel says the target lacks the copy": {fl} reads; ' + ', '.join(f'{k} {v}' for k, v in FL.most_common()))

def setthird(a_bam, b_bam, ref_bam, a_gtf, b_gtf, ref_cop, ref_gtf, a_cp, b_cp, a_cop, b_cop, name='sample', s0=''):
    """row 2094: the set of places of a read on a third genome (reads, truth and classes of `third`)"""
    P = {'A': hap_primaries(a_bam, gtf_blocks(a_gtf)), 'B': hap_primaries(b_bam, gtf_blocks(b_gtf))}
    CP = {'A': load_cp(a_cp), 'B': load_cp(b_cp)}; R = read_copies(ref_cop); REC = (feat_records if FEAT_OUT else records)(ref_bam, gtf_blocks(ref_gtf))
    N = collections.Counter(); S = collections.defaultdict(collections.Counter)
    for q in set(P['A']) | set(P['B']):
        cand, lc = candidates(P['A'].get(q), P['B'].get(q))
        if not cand or not any(x[0] for x in REC.get(q, ())): continue     # as `ceiling`: reads with a primary on the reference
        cls = lambda g: best_class({classify(c, g, CP[h].get(c, ('UNDEFINED', '.')), R) for h, c in cand})
        k, st = set_stats(REC[q], cls); set_add(N, S, k, st); feat_add(q, k, REC[q], cls)
    set_report(N, S, name, [int(x) for x in s0.split(',')] if s0 else None); feat_write(N, name)

def setother(a_bam, b_bam, a_gtf, b_gtf, a_cop, b_cop, a2b, b2a, name='sample', s0=''):
    """row 2094: the set of places on the other haplotype, reads with a clear origin (reads, truth and classes of `otherhap2`)"""
    by = {'A': gtf_blocks(a_gtf), 'B': gtf_blocks(b_gtf)}; P = {'A': hap_primaries(a_bam, by['A']), 'B': hap_primaries(b_bam, by['B'])}
    REC = {'A': (feat_records if FEAT_OUT else records)(a_bam, by['A']), 'B': (feat_records if FEAT_OUT else records)(b_bam, by['B'])}
    CP = {'A': load_cp(a2b), 'B': load_cp(b2a)}; COP = {'A': read_copies(a_cop), 'B': read_copies(b_cop)}
    LV = {h: {f[0]: f[5] for f in (l.rstrip('\n').split('\t') for l in list(open(p))[1:])} for h, p in (('A', a2b), ('B', b2a))}
    N = collections.Counter(); S = collections.defaultdict(collections.Counter)
    for q in set(P['A']) | set(P['B']):
        cand, lc = candidates(P['A'].get(q), P['B'].get(q))
        if lc != 'clear': continue
        o, oc = cand[0]; other = 'B' if o == 'A' else 'A'
        if LV[o].get(oc) == 'chromosome': continue
        recs = REC[other].get(q, []) if q in P[other] else []          # a primary under MINLEN on the other haplotype is no primary, as in `otherhap2`
        cls = lambda g: classify(oc, g, CP[o].get(oc, ('UNDEFINED', '.')), COP[other])
        k, st = set_stats(recs, cls); set_add(N, S, k, st); feat_add(q, k, recs, cls)
    set_report(N, S, name, [int(x) for x in s0.split(',')] if s0 else None); feat_write(N, name)

OWN_MIN, OWN_SHARE = 3, 0.2   # an individual's own allele at a copy: the base in >= 3 and >= 0.2 of the reads placed there without a rival (row 1783's thresholds)

def record_diffs(r):
    """-> (X positions [(ref pos, read base)], other differences = indel events + clipped bases, blocks)"""
    seq = r.query_sequence; xs = []; other = 0; q = 0; p = r.reference_start
    for op, n in r.cigartuples:
        if op == 8:
            if seq is not None: xs += [(p + i, seq[q + i]) for i in range(n)]
            else: xs += [(p + i, '?') for i in range(n)]
            q += n; p += n
        elif op in (7, 0): q += n; p += n
        elif op == 1: other += 1; q += n
        elif op == 2: other += 1; p += n
        elif op == 3: p += n
        elif op == 4: other += n; q += n
        elif op == 5: other += n
    return xs, other, [tuple(b) for b in r.get_blocks()]

def shape(r):
    """row 2090: the alignment as the read sees it: the CIGAR in the read's own orientation, intron lengths dropped. Two
    alignments of one read with the same shape differ in no nucleotide, indel or intron position."""
    c = [(op, 0 if op == 3 else n) for op, n in r.cigartuples]
    return tuple(reversed(c)) if r.is_reverse else tuple(c)

def pick(cands, own=None):
    """cands [(is_primary, ms, copy, contig, xs, other)] -> the chosen candidate: the one with the fewest differences when it
    has at least one fewer than the primary (equal: the higher ms), else the primary. own = set of (contig, pos, base) that
    are the individual's alleles at that place: a mismatch equal to one does not count."""
    d = lambda c: c[5] + sum(1 for x in c[4] if own is None or (c[3], x[0], x[1]) not in own)
    pr = next(c for c in cands if c[0]); best = min(cands, key=lambda c: (d(c), -c[1]))
    return best if d(best) < d(pr) else pr

def familywise(a_bam, b_bam, ref_bam, a_gtf, b_gtf, ref_cop, ref_gtf, a_cp, b_cp, a_cop, b_cop, name='sample', split=False):
    """row 2089: among a read's alignments within 10 `ms` of the primary, choose by (N) fewest differences from the reference,
    (F) fewest differences once the individual's own alleles at each copy are not counted. Truth by place (rules 2)."""
    import pysam
    import repick_primary as RP; RPI = RP.Index(); RPP = RP.Index()      # row 2329: arms A and J; RPP = carrying reads (amendment 4)
    P = {'A': hap_primaries(a_bam, gtf_blocks(a_gtf)), 'B': hap_primaries(b_bam, gtf_blocks(b_gtf))}
    CP = {'A': load_cp(a_cp), 'B': load_cp(b_cp)}; R = read_copies(ref_cop); by = gtf_blocks(ref_gtf)
    REC = collections.defaultdict(list); allms = collections.defaultdict(list)
    for r in pysam.AlignmentFile(ref_bam, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        ms = r.get_tag('ms') if r.has_tag('ms') else r.get_tag('AS'); allms[r.query_name].append(ms)
        xs, other, bl = record_diffs(r); c = copy_at(by, r.reference_name, bl)
        if c or not r.is_secondary: REC[r.query_name].append((not r.is_secondary, ms, c, r.reference_name, xs, other, bl, shape(r), RP.parts(r), RP.psv(r)))
    # own alleles from the reads placed without a rival (one alignment within 10 ms of the best)
    cnt = collections.Counter(); clear = []
    for q, recs in REC.items():
        pr = [x for x in recs if x[0]]
        if pr and pr[0][2] and sum(1 for m in allms[q] if m >= max(allms[q]) - RP.CLEAR) <= 1: RPI.add(pr[0][3], *pr[0][8])      # row 2329: clear reads
        band = [x for x in recs if x[1] >= max(allms[q]) - 10]      # amendment 4 of row 2329: the read carries one of its places
        i = RP.carried([x[9] for x in band]) if len(band) > 1 else None
        if i is not None and band[i][2]: RPP.add(band[i][3], *band[i][8])
        if not pr or not pr[0][2] or sum(1 for m in allms[q] if m >= max(allms[q]) - 10) > 1: continue
        clear.append((pr[0][3], pr[0][6]))
        for pos, b in pr[0][4]: cnt[(pr[0][3], pos, b)] += 1
    cand_pos = collections.defaultdict(set)
    for (c, pos, b), n in cnt.items():
        if n >= OWN_MIN: cand_pos[c].add(pos)
    srt = {c: sorted(v) for c, v in cand_pos.items()}; cov = collections.Counter()
    for c, bl in clear:
        v = srt.get(c)
        if not v: continue
        for s0, e0 in bl:
            for i in range(bisect.bisect_left(v, s0), bisect.bisect_left(v, e0)): cov[(c, v[i])] += 1
    own = {k for k, n in cnt.items() if n >= OWN_MIN and n >= OWN_SHARE * max(1, cov[(k[0], k[1])])}
    print(f'# {name}: reads placed without a rival on a family copy {len(clear)}; own alleles {len(own)}')
    A = {x: collections.Counter() for x in ('P', 'N', 'F') + RP.ARMS}; pool = collections.Counter(); moved = collections.Counter(); HB = collections.Counter()
    SP = collections.Counter(); SH = collections.Counter()   # row 2090
    for q, recs in REC.items():
        cand, lc = candidates(P['A'].get(q), P['B'].get(q)); pr = [x for x in recs if x[0]]
        if not cand or not pr: continue
        cls = lambda g: best_class({classify(c, g, CP[h].get(c, ('UNDEFINED', '.')), R) for h, c in cand})
        k = cls(pr[0][2])
        cs = [pr[0]] + [x for x in recs if not x[0] and x[2] and x[1] >= pr[0][1] - 10]
        ks = {id(x): cls(x[2]) for x in cs}
        inpool = (k == 'WRONG' and any(ks[id(x)] == 'RIGHT' for x in cs[1:])) or (k == 'RIGHT' and any(ks[id(x)] == 'WRONG' for x in cs[1:]))
        c3 = [x for x in cs if x[1] >= pr[0][1] - RP.WINDOW]      # row 2329: the candidates inside the seeding window
        rp = {arm: c3[RP.choose([(x[0], x[1], RPI.count(x[3], *x[8], arm == 'J')) for x in c3])] if pr[0][2] and len(c3) > 1 else pr[0] for arm in 'AJ'}
        for arm in 'AJ': rp[arm + '0'] = pr[0] if max(allms[q]) > pr[0][1] else rp[arm]      # amendment 1 of row 2329
        rp['L'] = rp['A0'] if pr[0][2] and len(c3) > 1 and RP.info([RPI.count(x[3], *x[8]) for x in c3]) == 'clear reads at another place only' else pr[0]      # amendment 3
        for arm in ('V', 'LV'):      # amendment 4 (registered as P / LP; P is the primary here)
            n = [RPP.count(x[3], *x[8]) + (RPI.count(x[3], *x[8]) if arm == 'LV' else 0) for x in c3]
            rp[arm] = c3[RP.pick_psv([x[1] for x in c3], [x[9] for x in c3], n, max(allms[q]) > pr[0][1])] if pr[0][2] and len(c3) > 1 else pr[0]
        if pr[0][2] and len(c3) > 1:      # description of arm A (added after the first run): by lead and by what the clear reads say
            ld = pr[0][1] - max(x[1] for x in c3[1:]); kA = ks[id(rp['A'])]
            for key in ('lead ' + ('< 0' if ld < 0 else '0' if ld == 0 else '1-3'), RP.info([RPI.count(x[3], *x[8]) for x in c3])):
                HB[(key, 'reads')] += 1; HB[(key, 'moved')] += rp['A'] is not pr[0]; HB[(key, 'fixed')] += k == 'WRONG' and kA == 'RIGHT'; HB[(key, 'broken')] += k == 'RIGHT' and kA != 'RIGHT'
                HB[(key, 'judged')] += k in ('RIGHT', 'WRONG'); HB[(key, 'primary right')] += k == 'RIGHT'
        for arm, o in (('P', None), ('N', None), ('F', own)) + tuple((x, None) for x in RP.ARMS):
            ch = pr[0] if arm == 'P' else rp[arm] if arm in rp else pick(cs, o) if pr[0][2] else pr[0]; kk = ks[id(ch)]
            if arm != 'P' and ch is not pr[0]: moved[arm] += 1
            if k == 'WRONG' and kk == 'RIGHT': A[arm]['fixed'] += 1
            if k == 'RIGHT' and kk != 'RIGHT': A[arm]['broken'] += 1
            if inpool: A[arm]['pool right'] += kk == 'RIGHT'
        pool['n'] += inpool; pool['primary right'] += inpool and k == 'RIGHT'
        if split:   # every scored read, also those whose primary is on no family copy (they have no accepted alternative)
            same = [x for x in cs[1:] if x[7] == pr[0][7]] if pr[0][2] else []          # places the read fits with no difference at all
            if k in ('RIGHT', 'WRONG', 'ABSENT', 'UNMAPPED'):
                SH['scored'] += 1; SH['shared'] += bool(same); SH['right, primary alone'] += k == 'RIGHT'
                SH['right, every identical place accepted'] += k == 'RIGHT' or any(ks[id(x)] == 'RIGHT' for x in same)
            if inpool:
                opp = [x for x in cs[1:] if ks[id(x)] == ('RIGHT' if k == 'WRONG' else 'WRONG')]
                cl = 'no difference' if any(x[7] == pr[0][7] for x in opp) else 'something to go on'
                SP[(cl, 'n')] += 1; SP[(cl, 'P')] += k == 'RIGHT'
                for arm, o in (('N', None), ('F', own)): SP[(cl, arm)] += ks[id(pick(cs, o))] == 'RIGHT'
    if split:
        print(f'# S0 scored reads as row 2085 D1 (125,509; right 124,828): {SH["scored"]}, {SH["right, primary alone"]} -> ' + ('HOLDS' if (SH['scored'], SH['right, primary alone']) == (125509, 124828) else 'FAILS'))
        print(f'# reads with another place of no difference at all (shared): {SH["shared"]} of {SH["scored"]} = {SH["shared"] / max(1, SH["scored"]):.4f}')
        print(f'# right with every identical place accepted: {SH["right, every identical place accepted"]} of {SH["scored"]} = {SH["right, every identical place accepted"] / max(1, SH["scored"]):.4f} (primary alone {SH["right, primary alone"] / max(1, SH["scored"]):.4f})')
        for cl in ('no difference', 'something to go on'):
            m = SP[(cl, 'n')]
            print(f'# contested pool, {cl}: {m} reads; primary right {SP[(cl, "P")]} = {SP[(cl, "P")] / max(1, m):.3f}; fewest differences {SP[(cl, "N")] / max(1, m):.3f}; family-wise {SP[(cl, "F")] / max(1, m):.3f}')
        m = SP[('something to go on', 'n')]; f = SP[('something to go on', 'F')] / max(1, m); p0 = SP[('something to go on', 'P')] / max(1, m)
        print(f'# T1 on the reads with something to go on, family-wise {f:.3f} against the primary {p0:.3f} (bar: +0.05) -> ' + ('HOLDS' if f >= p0 + 0.05 else 'FAILS'))
        return
    n = pool['n']
    print(f'# S0 the contested pool of row 2088 (1,155 reads, primary right 796): {n}, {pool["primary right"]} -> ' + ('HOLDS' if (n, pool['primary right']) == (1155, 796) else 'FAILS'))
    for arm, lab in (('P', 'primary (minimap2)'), ('N', 'fewest differences from the reference'), ('F', 'fewest differences, own alleles not counted (family-wise)')):
        print(f'# arm {arm} {lab}: right on the pool {A[arm]["pool right"]} of {n} = {A[arm]["pool right"] / max(1, n):.3f}; moved off the primary {moved[arm]}; fixed {A[arm]["fixed"]}, broken {A[arm]["broken"]}')
    f = A['F']['pool right'] / max(1, n); nn = A['N']['pool right'] / max(1, n); p0 = A['P']['pool right'] / max(1, n)
    print(f'# F1 family-wise right on the pool {f:.3f} against the primary {p0:.3f} (bar: +0.05) -> ' + ('HOLDS' if f >= p0 + 0.05 else 'FAILS'))
    print(f'# F2 family-wise fixed {A["F"]["fixed"]} against broken {A["F"]["broken"]} (bar: fixed >= 2 x broken, and >= 20 fixed) -> ' + ('HOLDS' if A['F']['fixed'] >= 20 and A['F']['fixed'] >= 2 * A['F']['broken'] else 'FAILS'))
    print(f'# F3 family-wise against plain difference counting {f:.3f} v {nn:.3f} (bar: +0.02) -> ' + ('HOLDS' if f >= nn + 0.02 else 'FAILS'))
    print(f'# pool on this reference: {n} reads, primary right {pool["primary right"]} = {p0:.3f}')
    for arm, lab in (('A', 'clear reads at the place'), ('J', 'clear reads at the place that carry the introns'), ('A0', 'A, primary kept under a higher ms tag'), ('J0', 'J, primary kept under a higher ms tag'), ('L', 'A0, only off a place without clear reads'), ('V', 'reads that carry the place at distinguishing bases'), ('LV', 'V + the clear reads of L')):      # row 2329
        x = A[arm]; r = x['pool right'] / max(1, n)
        print(f'# arm {arm} re-picked by {lab}: right on the pool {x["pool right"]} of {n} = {r:.3f}; moved off the primary {moved[arm]}; fixed {x["fixed"]}, broken {x["broken"]}; '
              f'R1 (bar {p0 + 0.05:.3f}) -> ' + ('HOLDS' if r >= p0 + 0.05 else 'FAILS') + '; R2 (fixed >= 2 x broken, >= 20) -> ' + ('HOLDS' if x['fixed'] >= 20 and x['fixed'] >= 2 * x['broken'] else 'FAILS'))
    for key in sorted({k[0] for k in HB}):
        print(f'# arm A, every read with a family-copy candidate within 3 ms, {key}: ' + ', '.join(f'{w} {HB[(key, w)]}' for w in ('reads', 'judged', 'primary right', 'moved', 'fixed', 'broken')))

def relation(cm, cp_, R):
    """the two haplotype copies' places on the reference: 'undefined' (a counterpart is missing), 'compatible' (one names a
    copy that lies inside the other's array place), 'same array' (two different copies inside one array place... i.e. both
    array level, overlapping places), 'different places'"""
    if cm[0] in ('UNDEFINED', 'ABSENT') or cp_[0] in ('UNDEFINED', 'ABSENT'): return 'undefined or absent'
    inside = lambda copy, a: R[copy][0] == a[0] and R[copy][1] == a[1] and R[copy][2] < a[3] + 1000 and R[copy][3] > a[2] - 1000
    if cm[0] == 'RIGHT' and cp_[0] == 'RIGHT':
        return 'same copy' if cm[1] == cp_[1] else 'two copies of one family' if R[cm[1]][0] == R[cp_[1]][0] else 'two families'
    if cm[0] == 'ARRAY' and cp_[0] == 'ARRAY':
        a, b = cm[1], cp_[1]
        return 'same array' if a[0] == b[0] and a[1] == b[1] and a[2] < b[3] and b[2] < a[3] else 'two arrays' if a[0] == b[0] else 'two families'
    c, a = (cm[1], cp_[1]) if cm[0] == 'RIGHT' else (cp_[1], cm[1])
    return 'compatible (copy inside the other array place)' if inside(c, a) else 'two places' if R[c][0] == a[0] else 'two families'

def ambiguous(mat_bam, pat_bam, chm_bam, mat_gtf, pat_gtf, chm_cop, chm_gtf, mat_cp, pat_cp, mat_cop, pat_cop):
    """row 2080 (description): what the reads are that row 2079 left out as ambiguous"""
    M = hap_primaries(mat_bam, gtf_blocks(mat_gtf)); Pp = hap_primaries(pat_bam, gtf_blocks(pat_gtf))
    CM, CPt = load_cp(mat_cp), load_cp(pat_cp); R = read_copies(chm_cop); C = placements(chm_bam, gtf_blocks(chm_gtf))
    fam = {**{c: v[0] for c, v in read_copies(mat_cop).items()}, **{c: v[0] for c, v in read_copies(pat_cop).items()}}
    K = collections.Counter(); F = collections.Counter(); LD = collections.Counter(); W = collections.Counter(); n = 0
    for q in set(M) & set(Pp):
        m, p = M[q], Pp[q]
        if not (m[0] and p[0]): continue
        cm, cp_ = CM.get(m[0], ('UNDEFINED', '.')), CPt.get(p[0], ('UNDEFINED', '.'))
        if choose(m, p, cm, cp_) is not None: continue
        n += 1; k = relation(cm, cp_, R); K[k] += 1; F[fam[m[0]]] += 1; LD[abs(m[1] - p[1])] += 1
        got = C.get(q); g = got[0] if got else None
        if g is None: w = 'no family copy'
        else:
            a = classify(m[0], g, cm, R) == 'RIGHT' if cm[0] not in ('UNDEFINED', 'ABSENT') else False
            b = classify(p[0], g, cp_, R) == 'RIGHT' if cp_[0] not in ('UNDEFINED', 'ABSENT') else False
            w = 'both places' if a and b else 'the maternal copy place' if a else 'the paternal copy place' if b else 'neither place'
        W[(k, w)] += 1
    print(f'# ambiguous reads {n}')
    for k, v in K.most_common(): print(f'# relation: {k}\t{v}\t{v / max(1, n):.3f}\t| CHM13 primary at: ' + ', '.join(f'{w} {c}' for (kk, w), c in sorted(W.items(), key=lambda x: -x[1]) if kk == k))
    print('# difference lead between the haplotypes: ' + ', '.join(f'{d}: {LD[d]}' for d in sorted(LD)))
    top = F.most_common(10); print(f'# top 10 families hold {sum(v for _, v in top)} of {n} ({sum(v for _, v in top) / max(1, n):.3f}): ' + ', '.join(f'{f} {v}' for f, v in top))
    real_amb = sum(v for k, v in K.items() if k in ('two copies of one family', 'two arrays', 'two places', 'two families'))
    soft = K['compatible (copy inside the other array place)'] + K['same array'] + K['same copy']
    print(f'# D1 not really ambiguous by place (compatible / same array / same copy): {soft} = {soft / max(1, n):.3f} (predicted >= 0.50)')
    print(f'# D2 two different places: {real_amb} = {real_amb / max(1, n):.3f} (predicted <= 0.30); counterpart undefined or absent: {K["undefined or absent"]}')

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
        pr_ = (True, 100, 'A', 'c', [(10, 'T'), (20, 'G')], 0); al_ = (False, 95, 'B', 'c', [(500, 'C')], 0)
        assert pick([pr_, al_]) is al_                                   # the alternative has fewer differences
        assert pick([pr_, al_], {('c', 10, 'T'), ('c', 20, 'G')}) is pr_   # both of the primary's mismatches are the individual's own alleles there
        assert pick([pr_, (False, 99, 'B', 'c', [(500, 'C'), (501, 'A')], 0)]) is pr_   # equal differences: the primary stays
        assert gap_class(100, 100) == 'ties or beats the primary' and gap_class(100, 93) == 'within 10 of the primary' and gap_class(100, 80) == 'more than 10 below' and gap_class(5, None) == 'no alignment at that place'
        assert candidates(('a', 4), ('b', 80)) == ([('A', 'a')], 'clear') and candidates(('a', 4), ('b', 5)) == ([('A', 'a'), ('B', 'b')], 'equal fit')
        assert candidates(None, ('b', 5)) == ([('B', 'b')], 'one haplotype only') and candidates((None, 1), None) == ([], None)
        assert best_class({'UNDEFINED', 'WRONG'}) == 'WRONG' and best_class({'ABSENT', 'RIGHT'}) == 'RIGHT' and best_class({'UNDEFINED'}) == 'UNDEFINED'
        assert where(('k', 100, 200), ('k', 150, 400), None) == 'at the expected place' and where(('k', 100, 200), ('k', 50_000, 60_000), ('k', 0, 300)) == 'at the expected place'
        assert where(('k', 100, 200), ('j', 150, 400), None) == 'elsewhere' and where(None, ('k', 1, 2), None) == 'no primary'
        Rq = {'x': ('F', 'k', 500, 600, '+', 'g'), 'y': ('F', 'k', 90_000, 90_100, '+', 'g')}
        assert relation(('RIGHT', 'x'), ('ARRAY', ('F', 'k', 0, 1000)), Rq).startswith('compatible') and relation(('RIGHT', 'y'), ('ARRAY', ('F', 'k', 0, 1000)), Rq) == 'two places'
        assert relation(('RIGHT', 'x'), ('RIGHT', 'y'), Rq) == 'two copies of one family' and relation(('UNDEFINED', '.'), ('RIGHT', 'y'), Rq) == 'undefined or absent'
        assert relation(('ARRAY', ('F', 'k', 0, 10)), ('ARRAY', ('F', 'k', 5, 20)), Rq) == 'same array'
        cl_ = lambda g: {'a': 'RIGHT', 'b': 'WRONG', None: 'UNMAPPED'}[g]      # row 2094: sets
        k_, st_ = set_stats([(True, 100, 'b', 'b'), (False, 100, 'b2', 'b'), (False, 93, 'a', 'a'), (False, 60, ('c', 5), None)], cl_)
        assert k_ == 'WRONG' and st_[0] == (False, 2) and st_[10] == (True, 3) and st_[None] == (True, 4), st_
        k_, st_ = set_stats([(True, 90, 'a', 'a'), (False, 100, 'b', 'b')], cl_); assert k_ == 'RIGHT' and st_[0] == (True, 2)   # the primary is always a member; the band hangs from the best record
        assert set_stats([(False, 5, 'a', 'a')], cl_) == ('UNMAPPED', {b: (False, 0) for b in BANDS})
        N_ = collections.Counter(); S_ = collections.defaultdict(collections.Counter); set_add(N_, S_, 'WRONG', {10: (True, 3)}); set_add(N_, S_, 'ABSENT', {10: (True, 2)}); set_add(N_, S_, 'UNDEFINED', {10: (True, 2)})
        assert S_[10] == collections.Counter(right=1, fixed=1, multi=2, places=5) and N_['UNDEFINED'] == 1, S_
        fr_ = feat_rows([(True, 100, 'b', 'b', 100, 5, .01, 50, 90, 900, 1, 2, 0, 1000), (False, 100, 'a', 'a', 99, 4, .008, 60, 95, 900, 1, 2, 0, 1000),
                         (False, 100, 'b', 'b', 99, 4, .008, 60, 95, 900, 1, 2, 0, 1000), (False, 40, 'c', 'c', 40, 9, .1, 5, 9, 500, 2, 2, 0, 1000)], lambda g: 'RIGHT' if g == 'a' else 'WRONG')
        assert len(fr_) == 1 and fr_[0][:2] == ('a', True) and fr_[0][2][:4] == (0, 0, 1, -1) and fr_[0][2][8] == 1 and len(fr_[0][2]) == len(FEATS), fr_   # same place as the primary and beyond the band: no row
        rw_ = [('q1', 'WRONG', 'a', '1'), ('q1', 'WRONG', 'c', '0'), ('q2', 'RIGHT', 'a', '0'), ('q3', 'ABSENT', 'a', '1')]
        assert arm_counts(rw_, [1, 1, 0, 1]) == (2, 5, 1) and arm_counts(rw_, [0, 0, 0, 0]) == (0, 0, 0)   # an ABSENT read is given a set but cannot be repaired
        Rp_ = {'x': ('F', 'k', 500, 600, '+', 'g'), 'y': ('F', 'k', 5000, 5100, '+', 'g'), 'z': ('G', 'k', 550, 650, '+', 'g')}     # rows 2096-2099
        of_, tr_ = place_fn(Rp_, ({'a': ('ARRAY', ('F', 'k', 0, 1000)), 'b': ('ARRAY', ('F', 'k', 900, 2000)), 'c': ('RIGHT', 'y')},))
        assert of_('x') == 'F@k:-1000-3000' and of_('y') == 'y' and of_('z') == 'z' and of_('k:77') == 'k:77'     # overlapping arrays merge; another family at the same spot is itself
        assert tr_(('ARRAY', ('F', 'k', 0, 1000))) == of_('x') and tr_(('RIGHT', 'y')) == 'y' and tr_(('ABSENT', '.')) is None
        assert auc([3, 2, 1, 0], [0, 0, 1, 1]) == 1.0 and auc([1, 1, 1, 1], [0, 1, 0, 1]) == 0.5 and abs(spearman([1, 2, 3], [9, 5, 1]) + 1) < 1e-9
        assert errors_at([60, 60, 0, 0], [0, 1, 1, 1], 2) == 1.0 and errors_at([60, 60, 0, 0], [0, 1, 1, 0], 3) == 1.5 and errors_at([5, 4, 3], [1, 0, 0], 1) == 1.0
        pc_ = panel_counts({'T': {'a': 'WRONG', 'b': 'RIGHT', 'c': 'WRONG', 'd': 'RIGHT'}, 'x': {'a': 'RIGHT', 'b': 'WRONG', 'c': 'RIGHT'}, 'y': {'a': 'RIGHT', 'b': 'WRONG', 'c': 'WRONG'}, 'z': {'a': 'ABSENT', 'b': 'WRONG'}}, 'T')   # row 2100
        assert pc_ == collections.Counter({('WRONG', 'right on most others'): 1, ('RIGHT', 'wrong on most others'): 1, ('WRONG', 'mixed'): 1, ('RIGHT', 'too few references'): 1}), pc_
        assert vote_one(['a'] * 7 + ['b'] * 3, 16, 2 / 3) == 'a' and vote_one(['a'] * 6 + ['b'] * 4, 16, 2 / 3) is None and vote_one(['a'] * 6 + ['b'] * 4, 16, 1 / 2) == 'a'   # row 2101
        assert vote_one(['a'] * 7, 16, 1 / 2) is None and vote_one([], 16, 1 / 2) is None      # fewer than half of the panel vote
        print('selftest ok')
    else: {'cdna': cdna, 'copies': copies, 'flanks': flanks, 'counterpart': counterpart, 'score': score, 'gates': gates, 'h3': h3, 'real': real, 'h3b': h3b, 'ambiguous': ambiguous, 'select': select, 'otherhap': otherhap, 'handcheck': handcheck, 'third': third, 'otherhap2': otherhap2, 'counts': counts, 'across': across, 'ceiling': ceiling, 'setthird': setthird, 'setother': setother, 'readtab': readtab, 'readstat': readstat, 'panelceil': panelceil, 'panelvote': panelvote, 'setmodel': setmodel, 'familywise': familywise, 'tiedsplit': lambda *a: familywise(*a, split=True)}[a[0]](*a[1:])

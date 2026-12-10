#!/usr/bin/env python3
"""Row 2223: the protein family graph expanded with substitution matrices and a position-specific matrix.

    matrix_graph.py expand  PF.all.tsv PF.faa OUT_DIR [--min 2] [--max 80]
    matrix_graph.py recruit PF.all.tsv PF.faa PF.sw.tsv OUT_PREFIX JOBS [--min 2] [--max 80]
    matrix_graph.py pairs   PF.all.tsv PF.faa OUT.pairs.tsv [--min 2] [--max 80]
    matrix_graph.py age     OUT.pairs.tsv PROT.gtf --gtf RUN.families.gtf [pairscore's species flags]     (env as pairscore.py)
    matrix_graph.py cut     OUT.pairs.tsv PF.all.tsv MEASURE VALUE OUT.all.tsv
    matrix_graph.py coding  CODON.tsv [CODON.tsv ...]           (row 2225; tables of codon_graph.py, a member once)
    matrix_graph.py --selftest                                   (python with pyabpoa, parasail, numpy)

PF.* = bench/pan_graph/protein_families.py. The graph is the one of protein_graph.py: the members' proteins aligned by
partial order alignment, a node = one residue in one alignment column, a member = a path.
expand: each column kept as a profile column (weighted non-gap share >= 0.5) gets four score rows over the 20 residues:
  pssm   2 * log2(Q / p): Q = member frequencies (Henikoff position weights) mixed with BLOSUM62 pseudocounts
         ((nc - 1) * f + 10 * g) / (nc - 1 + 10), nc = residue kinds in the column, p = background
  b62 / pam   the members' weighted mean BLOSUM62 / PAM250 score against the residue
  gra    the same with 4 - Grantham / 20 (my scaling: identity 4, distance 80 = 0)
Writes OUT_DIR/FAMILY.gfa (S residue, tags CL:i column; L; P), FAMILY.pssm.tsv (column, arm, 20 scores) and
FAMILY.bubbles.tsv (column, residue a, residue b, members a, members b, BLOSUM62, PAM250, Grantham).
recruit: an outside protein with an exact alignment to a member (a row of PF.sw.tsv) is aligned to the family's
profile by exact local alignment (gap 11 / 1; PAM250 14 / 2), once per arm, and once REVERSED as its decoy. It joins
when its score is >= the score 1 in 1,000 decoys reach (per arm) and the alignment spans >= 0.35 of the longer of the
protein and the profile (MG_DECOY = that quantile, 0.999; MG_RATIO = k: the floor is k times the protein's own decoy score instead; MG_TAG = a suffix for the tables of another floor; the alignments of OUT_PREFIX.recruit.tsv are reused when present). Writes OUT_PREFIX.ARM.all.tsv (PF.all.tsv with joined families) and OUT_PREFIX.recruit.tsv.
pairs: per pair of members of one graph, over the columns both occupy (>= 30): identity, mean BLOSUM62, mean PAM250,
mean Grantham distance, share of radical changes (Grantham > 100) among the differing columns.
age: can a measure tell a recent pair (dated to the apes) from an older one? Area under the curve per measure.
cut: members joined inside their graph when MEASURE passes VALUE (identity, b62, pam: >=; grantham, radical: <=).
coding (row 2225): the missense changes of a member against its nearest coding relative, read on the DNA family graph by
codon_graph.py, weighted by a matrix. Per member with >= 0.5 of the reference coding bases reached: count = missense /
(synonymous + 1); grantham = sum of Grantham distances / (synonymous + 1); radical = changes with Grantham > 100 /
(synonymous + 1); b62 / pam = sum of max(0, -score) / (synonymous + 1); mean_grantham = per missense change (members
with >= 3). Area under the curve, pseudogene above coding, all members and those the frame call says are intact.
Grantham's distance is computed from his three properties and formula (1974); the printed table differs by <= 1."""
import sys, os, math, collections, itertools

AA = 'ARNDCQEGHILKMFPSTWYV'
BG = dict(zip(AA, [.078, .051, .045, .054, .019, .043, .063, .074, .022, .051, .09, .057, .022, .039, .052, .071, .059, .013, .032, .064]))   # Robinson & Robinson
PROP = dict(S=(1.42, 9.2, 32), R=(.65, 10.5, 124), L=(0, 4.9, 111), P=(.39, 8.0, 32.5), T=(.71, 8.6, 61), A=(0, 8.1, 31), V=(0, 5.9, 84), G=(.74, 9.0, 3),
            I=(0, 5.2, 111), F=(0, 5.2, 132), Y=(.2, 6.2, 136), C=(2.75, 5.5, 55), H=(.58, 10.4, 96), Q=(.89, 10.5, 85), N=(1.33, 11.6, 56), K=(.33, 11.3, 119),
            D=(1.38, 13.0, 54), E=(.92, 12.3, 83), M=(0, 5.7, 105), W=(.13, 5.4, 170))
ARMS = ('pssm', 'b62', 'pam', 'gra'); GAP = dict(pssm=(11, 1), b62=(11, 1), pam=(14, 2), gra=(11, 1))


def grantham(a, b):
    (c, p, v), (d, q, w) = PROP[a], PROP[b]
    return 50.723 * math.sqrt(1.833 * (c - d) ** 2 + 0.1018 * (p - q) ** 2 + 0.000399 * (v - w) ** 2)


def matrices():
    import numpy as np, parasail
    def tab(m): return np.array([[m.matrix[m.mapper[ord(a)], m.mapper[ord(b)]] for b in AA] for a in AA], float)
    G = np.array([[grantham(a, b) for b in AA] for a in AA])
    return dict(b62=tab(parasail.blosum62), pam=tab(parasail.pam250), gra=4 - G / 20, G=G)


def msa(seqs):
    import pyabpoa
    return pyabpoa.msa_aligner(is_aa=True).msa(seqs, out_cons=False, out_msa=True).msa_seq


def profile(rows, M):
    """aligned rows -> kept columns [index], {arm: array (kept columns x 20)}"""
    import numpy as np
    n, L = len(rows), len(rows[0]); ix = {a: i for i, a in enumerate(AA)}
    R = np.array([[ix.get(c, -1) for c in r] for r in rows]); w = np.zeros(n)
    for j in range(L):                                          # Henikoff: a member is worth 1 / (kinds in the column * members with its residue)
        col = R[:, j]; k = collections.Counter(c for c in col if c >= 0)
        for m in range(n):
            if col[m] >= 0: w[m] += 1 / (len(k) * k[col[m]])
    w = w / w.sum() if w.sum() else np.full(n, 1 / n)
    p = np.array([BG[a] for a in AA]); T = p[:, None] * p[None, :] * 2 ** (M['b62'] / 2); keep = []; out = {a: [] for a in ARMS}
    for j in range(L):
        col = R[:, j]; ok = col >= 0
        if w[ok].sum() < 0.5: continue
        f = np.bincount(col[ok], weights=w[ok], minlength=20) / w[ok].sum(); nc = int((f > 0).sum())
        g = (f / p) @ T; g /= g.sum(); Q = ((nc - 1) * f + 10 * g) / (nc - 1 + 10)
        keep.append(j); out['pssm'].append(2 * np.log2(Q / p))
        for a in ('b62', 'pam', 'gra'): out[a].append(f @ M[a])
    return keep, {a: np.array(v).reshape(-1, 20) for a, v in out.items()}


def local(P, s, o, e):
    """exact local alignment of a profile (columns x 20) with a sequence (residue indices, -1 = unknown: scores 0) -> score, end column, end residue"""
    import numpy as np
    n = len(s); S = np.where(s[None, :] >= 0, P[:, np.clip(s, 0, 19)], 0.0); idx = np.arange(n) * e
    H = np.zeros(n); E = np.full(n, -1e9); best = (0.0, -1, -1)
    for i in range(len(P)):
        E = np.maximum(H - o, E - e)                           # a profile column against a gap
        D = np.concatenate(([0.0], H[:-1])) + S[i]
        Ht = np.maximum(0, np.maximum(D, E))
        A = np.maximum.accumulate(Ht + idx); F = np.concatenate(([-1e9], A[:-1])) - o - (idx - e)      # residues against a gap
        H = np.maximum(Ht, F); j = int(H.argmax())
        if H[j] > best[0]: best = (float(H[j]), i, j)
    return best


def span(P, s, o, e):
    """score and the profile columns the best local alignment covers (the start found on the reversed prefixes)"""
    sc, i, j = local(P, s, o, e)
    if i < 0: return 0.0, 0
    _, i2, _ = local(P[i::-1], s[j::-1], o, e)
    return sc, i2 + 1


def read(tab, faa, lo, hi):
    L = list(open(tab)); T = [l.rstrip('\n').split('\t') for l in L[1:]]; fam = collections.defaultdict(list); of = {}
    for u, f, t, *_ in T: fam[f].append(t); of[t] = f
    seq, k = collections.defaultdict(str), None
    for l in open(faa):
        if l[0] == '>': k = l[1:].strip()
        else: seq[k] += l.strip().replace('.', 'X').replace('*', 'X')
    return L[0], T, {f: v for f, v in fam.items() if lo <= len(v) <= hi}, of, seq


def opts(a, k): o = dict(zip(a[k::2], a[k + 1::2])); return int(o.get('--min', 2)), int(o.get('--max', 80))


def safe(f): return f.replace('|', '_').replace(':', '_')


def expand(a):
    _, _, fam, _, seq = read(a[0], a[1], *opts(a, 3)); M = matrices(); os.makedirs(a[2], exist_ok=True); nb = 0
    for f, names in sorted(fam.items()):
        rows = msa([seq[t] for t in names]); keep, P = profile(rows, M); nodes, paths = {}, {}
        for n, r in zip(names, rows): paths[n] = [nodes.setdefault((i, c), len(nodes) + 1) for i, c in enumerate(r) if c != '-']
        p = os.path.join(a[2], safe(f))
        with open(p + '.gfa', 'w') as o:
            o.write('H\tVN:Z:1.0\n'); o.writelines(f'S\t{i}\t{c}\tCL:i:{j}\n' for (j, c), i in nodes.items())
            o.writelines(f'L\t{x}\t+\t{y}\t+\t0M\n' for x, y in sorted({e for q in paths.values() for e in zip(q, q[1:])}))
            o.writelines(f"P\t{n}\t{','.join(f'{x}+' for x in q)}\t*\n" for n, q in paths.items())
        with open(p + '.pssm.tsv', 'w') as o:
            o.write('column\tarm\t' + '\t'.join(AA) + '\n')
            o.writelines(f'{j}\t{arm}\t' + '\t'.join(f'{x:.2f}' for x in P[arm][k]) + '\n' for k, j in enumerate(keep) for arm in ARMS)
        with open(p + '.bubbles.tsv', 'w') as o:
            o.write('column\ta\tb\tmembers_a\tmembers_b\tblosum62\tpam250\tgrantham\n')
            for j in range(len(rows[0])):
                k = collections.Counter(r[j] for r in rows if r[j] in BG)
                for x, y in itertools.combinations(sorted(k), 2):
                    o.write(f"{j}\t{x}\t{y}\t{k[x]}\t{k[y]}\t{M['b62'][AA.index(x), AA.index(y)]:.0f}\t{M['pam'][AA.index(x), AA.index(y)]:.0f}\t{M['G'][AA.index(x), AA.index(y)]:.0f}\n"); nb += 1
    print(f'expand: graphs {len(fam)}, bubble residue pairs {nb}')


_W = {}
def _fam(job):
    import numpy as np
    f, names, cands = job; M, seq = _W['M'], _W['seq']; keep, P = profile(msa([seq[t] for t in names]), M); out = []
    for c in cands:
        s = np.array([AA.find(x) for x in seq[c]]); r = [f, c, len(s), len(keep)]
        for arm in ARMS:
            sc, cols = span(P[arm], s, *GAP[arm]); r += [round(sc, 1), cols, round(local(P[arm], s[::-1].copy(), *GAP[arm])[0], 1)]
        out.append(r)
    return out


def recruit(a):
    import multiprocessing, numpy as np
    head, T, fam, of, seq = read(a[0], a[1], *opts(a, 5)); cand = collections.defaultdict(set)
    for l in open(a[2]):
        q, s2 = l.split('\t')[:2]
        if q in of and s2 in of and of[q] != of[s2] and of[q] in fam: cand[of[q]].add(s2)
    _W.update(M=matrices(), seq=seq); jobs = sorted(((f, fam[f], sorted(c)) for f, c in cand.items()), key=lambda j: -len(j[2]))
    num = lambda r: r[:2] + [float(x) if '.' in x else int(x) for x in r[2:]]
    if os.path.exists(a[3] + '.recruit.tsv'): R = [num(l.rstrip('\n').split('\t')) for l in list(open(a[3] + '.recruit.tsv'))[1:]]     # the alignments are kept: another floor reads them
    else:
        with multiprocessing.Pool(int(a[4])) as pool: R = [r for rs in pool.imap_unordered(_fam, jobs) for r in rs]
    R.sort(); floor = {arm: float(np.quantile([r[6 + 3 * k] for r in R], float(os.environ.get('MG_DECOY', '0.999')))) if R else 0.0 for k, arm in enumerate(ARMS)}
    with open(a[3] + '.recruit.tsv.tmp', 'w') as o:
        o.write('family\tprotein\tprotein_aa\tprofile_columns\t' + '\t'.join(f'{x}_{y}' for x in ARMS for y in ('score', 'columns', 'decoy')) + '\n')
        o.writelines('\t'.join(map(str, r)) + '\n' for r in R)
    os.replace(a[3] + '.recruit.tsv.tmp', a[3] + '.recruit.tsv')
    tag = os.environ.get('MG_TAG', '')
    ratio = float(os.environ.get('MG_RATIO', '0'))             # Amendment 1 (post hoc): the floor = this multiple of the protein's OWN decoy score
    for k, arm in enumerate(ARMS):
        par = {x[1]: x[1] for x in T}
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        j = 0
        for r in R:
            if r[4 + 3 * k] >= (ratio * max(r[6 + 3 * k], 1.0) if ratio else floor[arm]) and r[5 + 3 * k] >= 0.35 * max(r[2], r[3]): par[find(of[r[1]])] = find(r[0]); j += 1
        with open(f'{a[3]}.{arm}{tag}.all.tsv.tmp', 'w') as o: o.write(head); o.writelines('\t'.join([x[0], find(x[1])] + x[2:]) + '\n' for x in T)
        os.replace(f'{a[3]}.{arm}{tag}.all.tsv.tmp', f'{a[3]}.{arm}{tag}.all.tsv'); n = collections.Counter(find(x[1]) for x in T)
        print(f'recruit {arm}: read against a profile {len(R)}, decoy floor {floor[arm]:.1f}, joined {j}; families of two or more {sum(v > 1 for v in n.values())} (largest {max(n.values())})')


def pair_rows(names, rows, M):
    import numpy as np
    ix = {a: i for i, a in enumerate(AA)}; R = np.array([[ix.get(c, -1) for c in r] for r in rows])
    for x, y in itertools.combinations(range(len(names)), 2):
        ok = (R[x] >= 0) & (R[y] >= 0); n = int(ok.sum())
        if n < 30: continue
        p, q = R[x][ok], R[y][ok]; d = p != q; g = M['G'][p, q]
        yield names[x], names[y], n, round(1 - d.mean(), 4), round(M['b62'][p, q].mean(), 3), round(M['pam'][p, q].mean(), 3), round(g.mean(), 2), round(float((g[d] > 100).mean()) if d.any() else 0.0, 4)


HEAD = ['member_a', 'member_b', 'columns', 'identity', 'b62', 'pam', 'grantham', 'radical']
def pairs(a):
    _, _, fam, _, seq = read(a[0], a[1], *opts(a, 3)); M = matrices(); n = 0
    with open(a[2] + '.tmp', 'w') as o:
        o.write('family\t' + '\t'.join(HEAD) + '\n')
        for f, names in sorted(fam.items()):
            for r in pair_rows(names, msa([seq[t] for t in names]), M): o.write(f + '\t' + '\t'.join(map(str, r)) + '\n'); n += 1
    os.replace(a[2] + '.tmp', a[2]); print(f'pairs: graphs {len(fam)}, member pairs {n}')


def auc(pos, neg):                                              # P(a recent pair scores above an older one), ties half
    v = sorted([(x, 1) for x in pos] + [(x, 0) for x in neg]); r = 0.0; i = 0
    while i < len(v):
        j = i
        while j < len(v) and v[j][0] == v[i][0]: j += 1
        r += sum(k for _, k in v[i:j]) * ((i + j + 1) / 2); i = j
    return (r - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)) if pos and neg else float('nan')


SIGN = dict(identity=1, b62=1, pam=1, grantham=-1, radical=-1)
def age(a):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'denovo_eval')); import famtruth as F
    species = a[a.index('--species') + 1] if '--species' in a else 'human'; gtf = a[a.index('--gtf') + 1]
    tab, pg = [x for i, x in enumerate(a) if not x.startswith('--') and a[i - 1] not in F.SPECIES_FLAGS + ('--gtf',)]
    G = F.genes_from_argv(a, species); idx = F.exon_index(G); expressed = F.expressed_from_gtf(gtf, idx); P = F.need(F.PARALOGS, 'DENOVO_PARALOGS')
    tp = lambda lv: {tuple(sorted(p)) for p in F.truth_pairs(G, P, lv.split(','))[0] if p[0] in expressed and p[1] in expressed}
    young = tp('Homo sapiens,Homininae,Hominidae,Hominoidea'); old = tp('Simiiformes,Haplorrhini,Primates,Euarchontoglires,Boreoeutheria,Eutheria') - young
    rows = [dict(zip(['family'] + HEAD, l.rstrip('\n').split('\t'))) for l in list(open(tab))[1:]]; want = {r[k] for r in rows for k in ('member_a', 'member_b')}
    ex = collections.defaultdict(list); pos = {}
    for l in open(pg):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = f[8].split('transcript_id "')[1].split('"')[0]
            if t in want: ex[t].append((int(f[3]) - 1, int(f[4]))); pos[t] = (f[0], f[6])
    gene = {t: F.map_copy(idx, pos[t][0], pos[t][1], ex[t]) for t in pos}; best = {}
    for r in rows:                                              # a gene pair = its member pair of highest identity
        k = tuple(sorted((gene.get(r['member_a']) or '', gene.get(r['member_b']) or '')))
        if k[0] and k[0] != k[1] and (k not in best or float(r['identity']) > float(best[k]['identity'])): best[k] = r
    y = [r for k, r in best.items() if k in young]; o = [r for k, r in best.items() if k in old]
    print(f'truth pairs inside one graph: recent {len(y)} of {len(young)}, older {len(o)} of {len(old)}')
    for m in SIGN:
        A = auc([SIGN[m] * float(r[m]) for r in y], [SIGN[m] * float(r[m]) for r in o]); c = sorted({SIGN[m] * float(r[m]) for r in y + o})
        yj = max(c, key=lambda t: sum(SIGN[m] * float(r[m]) >= t for r in y) / max(1, len(y)) - sum(SIGN[m] * float(r[m]) >= t for r in o) / max(1, len(o))) if c else 0
        print(f"{m}\tauc {A:.3f}\tbest cut {SIGN[m] * yj:g}\trecent kept {sum(SIGN[m] * float(r[m]) >= yj for r in y)} of {len(y)}\tolder kept {sum(SIGN[m] * float(r[m]) >= yj for r in o)} of {len(o)}")


def cut(a):
    tab, alltsv, m, v, out = a; v = float(v); L = list(open(alltsv)); T = [l.rstrip('\n').split('\t') for l in L[1:]]; par = {x[2]: x[2] for x in T}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for l in list(open(tab))[1:]:
        r = dict(zip(['family'] + HEAD, l.rstrip('\n').split('\t')))
        if SIGN[m] * float(r[m]) >= SIGN[m] * v: par[find(r['member_a'])] = find(r['member_b'])
    with open(out + '.tmp', 'w') as o: o.write(L[0]); o.writelines('\t'.join([x[0], 'CUT|' + find(x[2])] + x[2:]) + '\n' for x in T)
    os.replace(out + '.tmp', out); n = collections.Counter(find(x[2]) for x in T); print(f'cut {m} {v:g}: families of two or more {sum(k > 1 for k in n.values())} (largest {max(n.values())})')


def coding(files):
    M = matrices(); ix = {a: i for i, a in enumerate(AA)}; seen = set(); R = []
    for f in files:
        for l in open(f):
            c = l.rstrip('\n').split('\t')
            if l[0] == '#' or c[0] == 'member' or c[0] in seen or len(c) < 16: continue
            seen.add(c[0]); kind = 'coding' if c[1] == 'protein_coding' else 'pseudogene' if c[1].endswith('pseudogene') else None
            if kind is None or float(c[6]) < 0.5: continue
            ch = [(ix[x[0]], ix[x[1]]) for x in c[15].split(',') if len(x) == 2 and x[0] in ix and x[1] in ix]; d = int(c[8]) + 1; g = [M['G'][x] for x in ch]
            R.append(dict(member=c[0], kind=kind, call=c[2], n=len(ch), count=int(c[9]) / d, grantham=sum(g) / d, radical=sum(x > 100 for x in g) / d,
                          b62=sum(max(0, -M['b62'][x]) for x in ch) / d, pam=sum(max(0, -M['pam'][x]) for x in ch) / d, mean_grantham=sum(g) / len(g) if len(g) >= 3 else None))
    out = {}
    for name, sel in (('all', R), ('frame intact', [r for r in R if r['call'] == 'intact'])):
        for m in ('count', 'grantham', 'radical', 'b62', 'pam', 'mean_grantham'):
            p = [r[m] for r in sel if r['kind'] == 'pseudogene' and r[m] is not None]; c = [r[m] for r in sel if r['kind'] == 'coding' and r[m] is not None]
            out[name, m] = (auc(p, c), len(p), len(c)); print(f'{name}\t{m}\tauc {out[name, m][0]:.3f}\tpseudogenes {len(p)}\tcoding {len(c)}')
    return out


def selftest():
    import numpy as np, parasail, tempfile, random
    assert round(grantham('L', 'I')) == 5 and round(grantham('D', 'E')) == 45 and 214 <= round(grantham('C', 'W')) <= 215 and 109 <= round(grantham('S', 'R')) <= 110
    M = matrices(); assert M['b62'][AA.index('W'), AA.index('W')] == 11 and M['pam'][AA.index('W'), AA.index('W')] == 17 and M['gra'][0, 0] == 4
    rnd = random.Random(1); a = ''.join(rnd.choice(AA) for _ in range(120)); b = a[10:60] + 'GGGG' + ''.join(rnd.choice(AA) if rnd.random() < .3 else c for c in a[60:110])
    keep, P = profile([a], M); s = np.array([AA.find(x) for x in b])           # one member: the b62 profile is the plain matrix -> parasail's score
    for x, y in ((a, b), (b, a)):
        P1 = profile([x], M)[1]['b62']; s1 = np.array([AA.find(c) for c in y])
        assert local(P1, s1, 11, 1)[0] == parasail.sw_striped_sat(y, x, 11, 1, parasail.blosum62).score, 'local alignment differs from parasail'
    sc, cols = span(P['b62'], s, 11, 1); assert 95 <= cols <= 100, cols
    fam = [a, a[:50] + 'K' + a[51:], a[:50] + 'R' + a[51:]]; keep, P = profile(fam, M); col = P['pssm'][50]
    assert col[AA.index(a[50])] > 0 and col[AA.index('K')] > col[AA.index('W')] and len(keep) == 120          # seen residues score above an unseen one
    assert P['pssm'][0][AA.index(a[0])] > P['pssm'][0][AA.index('W' if a[0] != 'W' else 'A')]
    assert auc([3, 4], [1, 2]) == 1 and auc([1, 2], [1, 2]) == 0.5
    rows = list(pair_rows(['x', 'y'], [a, a[:50] + ('W' if a[50] != 'W' else 'G') + a[51:]], M)); assert rows[0][2] == 120 and abs(rows[0][3] - 119 / 120) < 1e-3
    with tempfile.TemporaryDirectory() as d:
        far = ''.join(rnd.choice(AA) if rnd.random() < .45 else c for c in a); junk = [''.join(rnd.choice(AA) for _ in range(120)) for _ in range(6)]
        S = dict(m1=fam[0], m2=fam[1], m3=fam[2], far=far, **{f'j{i}': j for i, j in enumerate(junk)})
        open(d + '/p.faa', 'w').writelines(f'>{k}\n{v}\n' for k, v in S.items())
        open(d + '/p.all.tsv', 'w').write('unit\tprotein_family\ttranscript\tprotein_aa\tframe_source\n' + ''.join(f"u{k}\t{'F1' if k[0] == 'm' else 'F_' + k}\t{k}\t120\topen_frame\n" for k in S))
        open(d + '/p.sw.tsv', 'w').writelines(f'm1\t{k}\t40\t100\t120\t120\n' for k in S if k[0] != 'm')
        expand([d + '/p.all.tsv', d + '/p.faa', d + '/g']); assert sum(1 for _ in open(d + '/g/F1.bubbles.tsv')) == 4      # header + K/R/own residue pairs
        recruit([d + '/p.all.tsv', d + '/p.faa', d + '/p.sw.tsv', d + '/r', '2'])
        os.environ.update(MG_DECOY='1', MG_TAG='.s'); recruit([d + '/p.all.tsv', d + '/p.faa', d + '/p.sw.tsv', d + '/r', '2']); os.environ.update(MG_DECOY='0.999', MG_TAG='')
        assert open(d + '/r.pssm.s.all.tsv').read().count('F1') >= 3
        os.environ.update(MG_RATIO='3', MG_TAG='.k'); recruit([d + '/p.all.tsv', d + '/p.faa', d + '/p.sw.tsv', d + '/r', '2']); os.environ.update(MG_RATIO='0', MG_TAG='')
        assert open(d + '/r.pssm.k.all.tsv').read().count('F1') == 4, 'own-decoy floor: the relative joins, random proteins do not'
        R = {l.split('\t')[1]: l.rstrip('\n').split('\t') for l in list(open(d + '/r.recruit.tsv'))[1:]}
        assert float(R['far'][4]) > 3 * max(float(R[f'j{i}'][4]) for i in range(6)), 'the diverged relative must outscore random proteins'
        pairs([d + '/p.all.tsv', d + '/p.faa', d + '/p.pairs.tsv']); cut([d + '/p.pairs.tsv', d + '/p.all.tsv', 'identity', '0.995', d + '/c.all.tsv'])
        assert sum(1 for _ in open(d + '/p.pairs.tsv')) == 4 and len({l.split('\t')[1] for l in list(open(d + '/c.all.tsv'))[1:] if l.split('\t')[2][0] == 'm'}) == 3
    with tempfile.TemporaryDirectory() as d:                    # row 2225: two coding copies with a conservative change, two pseudogenes with a radical one
        rows = [('c1', 'protein_coding', 'LI'), ('c2', 'protein_coding', 'DE'), ('p1', 'pseudogene', 'CW'), ('p2', 'transcribed_pseudogene', 'GW')]
        open(d + '/t.tsv', 'w').writelines(f'{m}\t{b}\tintact\tr\t0\t1\t1.0\t1.0\t1\t1\t0\t0\t0\t0\t0\t{x}\n' for m, b, x in rows)
        o = coding([d + '/t.tsv']); assert o['all', 'count'][0] == 0.5 and o['all', 'grantham'][0] == 1 and o['all', 'radical'][0] == 1 and o['frame intact', 'b62'][0] == 1, o
    print('matrix_graph selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] == 'coding': coding(a[1:])
    elif a and a[0] in ('expand', 'recruit', 'pairs', 'age', 'cut'): globals()[a[0]](a[1:])
    else: sys.exit(__doc__)

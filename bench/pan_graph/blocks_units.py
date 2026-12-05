#!/usr/bin/env python3
"""Row 2107: duplicated blocks, duplication units and block age from the `families` stage's own all-against-all.

    blocks_units.py labels PREFIX > PREFIX.fam.blocks.tsv           (PREFIX.fam.loci.gated.paf, PREFIX.fam.copies.tsv)
    blocks_units.py sd     BLOCKS.tsv SEDEF.bed                     part 1, B1
    blocks_units.py units  PREFIX AGE TAG OUT.tsv [SHUFFLES]        part 2, U1 + U2 (AGE = copy_age.py output)
    blocks_units.py outsiders FOUND.tsv AGE                         part 2, U3 (FOUND.tsv = graph_places.py score)
    blocks_units.py unit   SPECIES.tsv AGE[,AGE2] OUT_DIR [ANCHOR PARTNER[,PARTNER]]   one graph per unit + per-copy table (graph env, minimap2, samtools)
    blocks_units.py unitrows SPECIES.tsv AGE[,AGE2] OUT_DIR ANCHOR[@own|@median] PARTNER[,PARTNER]|- [YOO.tsv|- [TAG:CONTIG:START-END|- [TAG=GFF,...]]]   rows 2110, 2112: rows from the genome
    blocks_units.py famrows SPECIES.tsv AGE[,AGE2] OUT_DIR FAMILY[@plain[@clean][@units][@own][@host][@mutual]][@core|@corelong][@nogrow|@growcap|@growtwo|@auto][@support] [TAG=GFF,... [NAME_REGEX]]   DEFAULT since 2026-12-05 (user, row 2155): clean + units + own + host + mutual; @plain switches the five off, then each can be named; copies per genome are printed as all / with a protein-coding gene   row 2114: rows from every annotated member of every genome; @core: row 2116; @corelong: row 2118 (core test, order of row 2114); keeping rule: a longer candidate takes the place of the one row it overlaps (row 2121; default since 2026-12-04, joins tight tandem units such as USP17L and CT47A); @nogrow: the rule of row 2114; @growcap, @growtwo: row 2122; @clean: fusion partners flagged out of the members, column `kind` used for the copy count; @auto: keeping rule by member spacing (row 2124)
    blocks_units.py surplus SPECIES.tsv AGE GENCODE.gff FAMILY=ROWS.tsv=NAME_REGEX ...   row 2115: what the rows without a member are
    blocks_units.py yoo YOO.tsv[@blank] SPECIES.tsv FAMILY=ROWS.tsv ...   row 2124: Yoo's per-copy gene rows against member-query tables
    blocks_units.py famgraph SPECIES.tsv AGE[,AGE2] ROWS.tsv OUT_DIR FAMILY   one variation graph from the counted rows of a copy table (graph env)
    blocks_units.py annunits AGE[,AGE2] FAM+FAM[+FAM]:TAG+TAG ...    row 2108: units on annotated members, expected calls
    blocks_units.py age    AGE TAG=BLOCKS.tsv[,TAG=...]             part 4, A1
    blocks_units.py --selftest
Definitions: docs/PREREG_blocks_units_2026-12-04.md."""
import sys, os, re, json, bisect, pickle, random, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_places import Index, gene_index, fasta_names, merged, HALF
IDENT, MINALN, NEAR, TANDEM, UNITGAP, MINPAIR = 0.90, 1000, 50000, 200000, 200000, 5000

def members(prefix):                                            # -> [(family, contig, start, end, locus name)], families of >= 2
    rows = [l.rstrip('\n').split('\t') for l in open(prefix + '.fam.copies.tsv')][1:]
    n = collections.Counter(r[0] for r in rows)
    return [(r[0], r[3], int(r[18]), int(r[19]), f'{r[3]}:{int(r[18]) + 1}-{r[19]}') for r in rows if n[r[0]] >= 2]

def labels(prefix):
    M = members(prefix); want = {m[4] for m in M}; best = {}; cnt = collections.Counter()
    for l in open(prefix + '.fam.loci.gated.paf'):
        c = l.split('\t', 12)
        if c[0] == c[5] or not (c[0] in want or c[5] in want): continue
        n = int(c[10]); idt = 1 - float(l[l.index('de:f:') + 5:].split('\t', 1)[0])
        if n < MINALN or idt < IDENT: continue
        for me, other, a, b, ln in ((c[0], c[5], int(c[2]), int(c[3]), int(c[1])), (c[5], c[0], int(c[7]), int(c[8]), int(c[6]))):
            if me in want:
                cnt[me] += 1
                if me not in best or idt > best[me][0]: best[me] = (idt, other, (b - a) / ln)
    print('family\tcontig\tstart\tend\tlocus\tin_block\tpartners\tnearest\tidentity\tlocus_aligned')
    for f, c, s, e, n in M:
        b = best.get(n); print('\t'.join(map(str, [f, c, s, e, n, int(b is not None), cnt[n]] + ([b[1], f'{b[0]:.4f}', f'{b[2]:.2f}'] if b else ['.', '.', '.']))))

def read_blocks(path): return [dict(zip(('family', 'contig', 'start', 'end', 'locus', 'in_block', 'partners', 'nearest', 'identity', 'locus_aligned'), l.rstrip('\n').split('\t'))) for l in list(open(path))[1:]]

def sd(blocks, bed):
    ix = Index([(c[0], int(c[1]), int(c[2]), 1) for c in (l.split('\t', 3) for l in open(bed)) if c[0][0] != '#' and c[1].isdigit()])
    def covered(c, s, e):                                       # bases of the locus under any duplication (intervals overlap: merge)
        v = ix.d.get(c, []); iv = []; i = bisect.bisect_left(ix.st[c], s - ix.mx[c]) if v else 0
        while i < len(v) and v[i][0] < e:
            if v[i][1] > s: iv.append((max(s, v[i][0]), min(e, v[i][1])))
            i += 1
        t, end = 0, s
        for a, b in iv: t += max(0, b - max(a, end)); end = max(end, b)
        return t
    C = collections.Counter((int(r['in_block']), int(covered(r['contig'], int(r['start']), int(r['end'])) >= MINALN)) for r in read_blocks(blocks))
    n = sum(C.values()); print(f'B1 member loci {n}: block and SD {C[1, 1]}, neither {C[0, 0]}, block only {C[1, 0]}, SD only {C[0, 1]}; agreement {(C[1, 1] + C[0, 0]) / n:.3f} (bar 0.85)')

def unit_pairs(M, pairs, fam):                                  # fam: label per locus index -> set of unit (A, B) with A < B
    by = collections.defaultdict(lambda: (set(), set()))
    for i, j in pairs:
        a, b = fam[i], fam[j]
        if a == b: continue
        if a > b: a, b, i, j = b, a, j, i
        by[a, b][0].add(i); by[a, b][1].add(j)
    def spread(ix): return len({M[i][1] for i in ix}) > 1 or max(M[i][2] for i in ix) - min(M[i][2] for i in ix) > TANDEM
    return {k for k, (x, y) in by.items() if len(x) >= 2 and len(y) >= 2 and spread(x)}

def near_pairs(M):
    order = sorted(range(len(M)), key=lambda i: (M[i][1], M[i][2])); out = []
    for k, i in enumerate(order):
        for j in order[k + 1:]:
            if M[j][1] != M[i][1] or M[j][2] - M[i][3] > NEAR: break
            out.append((i, j))
    return out

def units(prefix, age, tag, out, shuffles=100):
    M = members(prefix); pairs = near_pairs(M); fam = [m[0] for m in M]; U = unit_pairs(M, pairs, fam)
    random.seed(2107); sh = []
    for _ in range(shuffles): f2 = fam[:]; random.shuffle(f2); sh.append(len(unit_pairs(M, pairs, f2)))
    mean = sum(sh) / len(sh); print(f'{tag} U2: families {len(set(fam))}, member loci {len(M)}, units {len(U)}, shuffled mean {mean:.1f} (max {max(sh)}); ratio {len(U) / max(mean, 0.2):.1f} (bar 5)')
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb'))[tag]; _, _, span = gene_index(A); F = {}
    for name in ('MAPKBP1', 'SPTBN5'):
        g = [n.split('|')[1] for n in fasta_names(os.path.join(age, name, 'members.fa')) if n.startswith(tag + '|')]
        ix = Index([(span[x][0], span[x][1], span[x][2], x) for x in g]); F[name] = collections.Counter(m[0] for m in M if ix.cover(m[1], [(m[2], m[3])]))
    hit = [(a, b) for a in F['MAPKBP1'] for b in F['SPTBN5'] if a != b and (min(a, b), max(a, b)) in U]
    ok = sum(v >= 1 for v in F['MAPKBP1'].values()) and sum(F['MAPKBP1'].values()) >= 2 and sum(F['SPTBN5'].values()) >= 2
    print(f'{tag} U1: stage families on MAPKBP1 members {dict(F["MAPKBP1"])}, on SPTBN5 members {dict(F["SPTBN5"])}; shared families {sorted(set(F["MAPKBP1"]) & set(F["SPTBN5"]))}; unit called {bool(hit)} {hit[:3]}; judged {bool(ok)}')
    with open(out, 'w') as w:
        w.write('family_a\tfamily_b\n' + ''.join(f'{a}\t{b}\n' for a, b in sorted(U)))

def outsiders(found, age):
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb')); span = {t: gene_index(A[t])[2] for t in A}
    R = [l.rstrip('\n').split('\t') for l in list(open(found))[1:]]                # arm, family, species, gene, kind
    I = {(r[1], r[2], r[3]) for r in R if r[0] == 'I'}; mem = collections.defaultdict(list)
    for r in R:
        if r[4] == 'member_all': mem[r[1], r[2]].append(span[r[2]][r[3]])
    n = k = 0; ex = collections.Counter()
    for r in R:
        if r[0] == 'L' and r[4] == 'outsider' and not r[1].startswith('ctl_') and (r[1], r[2], r[3]) not in I:
            c, s, e = span[r[2]][r[3]]; near = any(c == c2 and s < e2 + NEAR and s2 < e + NEAR for c2, s2, e2 in mem[r[1], r[2]]); n += 1; k += near
            ex[(r[1], near, A[r[2]][r[3]]['symbol'] if not A[r[2]][r[3]]['symbol'].startswith('LOC') else A[r[2]][r[3]]['desc'])] += 1
    print(f'U3 locus-arm outsiders the isoform arm does not find {n}: within 50 kb of a member {k} ({k / max(1, n):.3f}, bar 0.70)'); print('  most frequent:', ex.most_common(14))

def orf(s):
    best = 0
    for m in re.finditer('ATG', s):
        i = j = m.start()
        while j + 3 <= len(s) and s[j:j + 3] not in ('TAA', 'TAG', 'TGA'): j += 3
        if j + 3 <= len(s): best = max(best, j - i)
    return best // 3

def age_dir(ages, fam): return next(os.path.join(a, fam) for a in ages if os.path.exists(os.path.join(a, fam, 'copies.tsv')))

def annunits(ages, expected):                                   # units on annotated members of every family of the AGE dirs
    A = pickle.load(open(os.path.join(ages[0], 'genes.pkl'), 'rb')); span = {t: gene_index(A[t])[2] for t in A}
    fams = sorted({d for a in ages for d in os.listdir(a) if os.path.exists(os.path.join(a, d, 'members.fa')) and not d.startswith('ctl_')})
    exp = {(min(a, b), max(a, b), t) for x in expected for t in x.split(':')[1].split('+') for a in x.split(':')[0].split('+') for b in x.split(':')[0].split('+') if a < b}
    called, n_other, both = set(), 0, 0
    for t in A:
        M = [(f, *span[t][n.split('|')[1]], n) for f in fams for n in fasta_names(os.path.join(age_dir(ages, f), 'members.fa')) if n.startswith(t + '|')]
        U = unit_pairs(M, [(i, j) for i, j in near_pairs(M) if M[i][4] != M[j][4]], [m[0] for m in M]); called |= {(a, b, t) for a, b in U}; size = collections.Counter(m[0] for m in M)
        print(f'{t}: members {len(M)}, units {sorted(U)}')
        both += sum(1 for i, a in enumerate(fams) for b in fams[i + 1:] if size[a] >= 2 and size[b] >= 2 and (a, b, t) not in exp)
    aside = {x for x in called if {x[0], x[1]} == {'GOLGA8', 'GOLGA6L'}}; other = called - exp - aside
    tot = len(fams) * (len(fams) - 1) // 2 * len(A) - len(exp) - len(A)
    print(f'V1 expected calls made {len(called & exp)} of {len(exp)} (bar 10); missed {sorted(exp - called)}')
    print(f'V2 other calls {len(other)} of {tot} combinations ({len(other) / tot:.3f}, bar 0.05; of {both} where both families have >= 2 members: {len(other) / max(1, both):.3f}): {sorted(other)}; GOLGA8 with GOLGA6L called in {sorted(x[2] for x in aside)}')

def unit(sp, ages, out, anchor='MAPKBP1', partners=('SPTBN5',)):
    import pysam, gene_graph
    A = pickle.load(open(os.path.join(ages[0], 'genes.pkl'), 'rb')); G = {x[0]: x[1] for x in sp}; comp = str.maketrans('ACGTN', 'TGCAN'); fams = [anchor] + list(partners)
    def frame(t, g):
        F = pysam.FastaFile(G[t]); v = A[t][g]; b = 0
        for ex in v['tx'].values():
            s = ''.join(F.fetch(v['contig'], a, e) for a, e in sorted(ex)).upper(); b = max(b, orf(s if v['strand'] != '-' else s.translate(comp)[::-1]))
        return b
    mem = {f: collections.defaultdict(list) for f in fams}; info = {}
    for f in fams:
        for l in list(open(os.path.join(age_dir(ages, f), 'copies.tsv')))[1:]:
            c = l.rstrip('\n').split('\t'); mem[f][c[1]].append(c[2]); info[c[1], c[2]] = (c[8], int(c[-1]) if c[-1].isdigit() else 0)
    loci, U = {}, []                                             # U: (tag, anchor gene, {family: [genes]}, gap per family)
    for t in G:
        sp_ = {g: gene_index({g: A[t][g]})[2][g] for f in fams for g in mem[f][t]}; used = set()
        for g in sorted(mem[anchor][t], key=lambda g: sp_[g]):
            c, s, e = sp_[g]; got, gap = {}, {}
            for f in partners:
                cand = [(max(sp_[h][1] - e, s - sp_[h][2], 0), h) for h in mem[f][t] if sp_[h][0] == c and h not in used and h != g]
                inside = [h for d, h in cand if d <= 5000]; near = min(cand, default=(None, None))
                got[f] = inside or ([near[1]] if near[1] is not None and near[0] <= UNITGAP else []); gap[f] = min((d for d, h in cand if h in got[f]), default='.')
                used |= set(got[f])
                if got[f]: s, e = min([s] + [sp_[h][1] for h in got[f]]), max([e] + [sp_[h][2] for h in got[f]])
            ex = [(c, A[t][g]['strand'], a, b, f'{x}|{tx}') for x in [g] + [h for f in partners for h in got[f]] for tx, v in A[t][x]['tx'].items() for a, b in v]
            loci[f'{t}.{g}'] = gene_graph.locus(G[t], ex); U.append((t, g, got, gap, c, s, e))
    hum = next(u for u in U if u[0] == 'HSA'); ref = {anchor: frame('HSA', hum[1])}
    for f in partners: ref[f] = max([frame('HSA', h) for h in (hum[2][f] or mem[f]['HSA'])] or [1])
    s = gene_graph.build(out, loci)
    with open(os.path.join(out, 'units.tsv'), 'w') as w:
        w.write('unit\tcontig\tstart\tend\tlocus_bp\tclass\t' + anchor + '_frame\t' + anchor + '_asm_tx' + ''.join(f'\t{f}_genes\t{f}_frame\t{f}_asm_tx\t{f}_gap_bp' for f in partners) + '\n')
        for t, g, got, gap, c, a, b in U:
            r = [f'{t}.{g}', c, a, b, len(loci[f'{t}.{g}'][0]), info[t, g][0], f'{frame(t, g) / ref[anchor]:.2f}', info[t, g][1]]
            for f in partners: r += [','.join(got[f]) or '.', f'{max(frame(t, h) for h in got[f]) / ref[f]:.2f}' if got[f] else '.', sum(info[t, h][1] for h in got[f]) if got[f] else '.', gap[f]]
            w.write('\t'.join(map(str, r)) + '\n')
    full = sum(all(u[2][f] for f in partners) for u in U)
    print(f'{anchor} + {",".join(partners)}: units {len(U)} (with every partner {full}); graph {s["graph_bp"]} bp, longest unit {s["longest_locus"]} bp, ratio {s["graph_bp"] / s["longest_locus"]:.2f} (bar 1.5); junctions {s["junctions"]}; human frames (aa) {ref}')

def rows_of(paf):                                               # alignments of one query -> [(contig, strand, [(ts, te, qs, qe, matches, columns)])]; floor relative to the query since row 2160 (a gene under MINALN could never give a row)
    H = collections.defaultdict(list)
    for l in (open(paf) if isinstance(paf, str) else paf):
        c = l.split('\t')
        if int(c[10]) >= min(MINALN, 0.8 * int(c[1])): H[c[5], c[4]].append((int(c[7]), int(c[8]), int(c[2]), int(c[3]), int(c[9]), int(c[10])))
    out = []
    for (ctg, st), v in sorted(H.items()):
        row = None
        for h in sorted(v):
            cov = sum(max(0, min(h[3], b) - max(h[2], a)) for a, b in merged((x[2], x[3]) for x in row)) if row else 0
            if row is None or h[0] - max(x[1] for x in row) > NEAR or 2 * cov > h[3] - h[2]: row = []; out.append((ctg, st, row))
            row.append(h)
    return out

def cell(hits, st, ex):                                         # exons in query coordinates -> (share of exon bases in the row, place on the target)
    q = merged((h[2], h[3]) for h in hits); covb = sum(max(0, min(b, d) - max(a, c)) for a, b in ex for c, d in q); gs, ge = ex[0][0], ex[-1][1]; pts = []
    for ts, te, qs, qe, _, _ in hits:
        a, b = max(gs, qs), min(ge, qe)
        if a < b: k = (te - ts) / (qe - qs); pts += [ts + (a - qs) * k, ts + (b - qs) * k] if st == '+' else [te - (a - qs) * k, te - (b - qs) * k]
    return covb / sum(b - a for a, b in ex), (int(min(pts)), int(max(pts))) if pts else None

def half_in(a, b):                                              # overlap >= half of the shorter interval
    return min(a[1], b[1]) - max(a[0], b[0]) >= HALF * min(a[1] - a[0], b[1] - b[0])

def mm(args, o):                                                # minimap2 -c, once per output file
    import subprocess
    if not os.path.exists(o): subprocess.run(['minimap2', '-c', '-t', str(os.cpu_count() or 4)] + args, stdout=open(o + '.tmp', 'w'), stderr=subprocess.DEVNULL, check=True); os.replace(o + '.tmp', o)

def row_identity(genome, rows, pre):                            # rows aligned to each other -> identity(i, j) or None
    import pysam
    F = pysam.FastaFile(genome); fa = pre + '.rows.fa'; open(fa, 'w').write(''.join(f'>{i}\n{F.fetch(r["contig"], r["lo"], r["hi"])}\n' for i, r in enumerate(rows)))
    P = collections.defaultdict(lambda: [0, 0])
    if os.path.exists(pre + '.rows.paf'): os.remove(pre + '.rows.paf')   # never reuse: the rows change with the rule
    if len(rows) > 1:
        mm(['-x', 'asm20', '-N', '50', '-p', '0.1', fa, fa], pre + '.rows.paf')
        for l in open(pre + '.rows.paf'):
            x = l.split('\t')
            if x[0] != x[5] and int(x[10]) >= MINALN: P[int(x[0]), int(x[5])][0] += (1 - float(l[l.index('de:f:') + 5:].split('\t', 1)[0])) * int(x[10]); P[int(x[0]), int(x[5])][1] += int(x[10])   # gap-compressed identity (row 2112; row 2110 used matches / columns)
    return lambda i, j: max([m / n for m, n in (P[i, j], P[j, i]) if n >= MINPAIR], default=None)

CAPX, TIGHT = 1.5, 10000
def partners(d):                                                # row 2124 (amended twice, see the doc): fusion partners among the members -> {'TAG|gene'}
    import numpy as np                                          # flagged when BOTH hold: (a) under half of its aligned seed bases, over all seeds, are core (shared by half of the other seeds) though one of those seeds has >= 500 core bases, (b) on the seed it aligns to most, under half of the members covering its part extend >= 500 bases beyond it
    from copy_age import MINALN as TXALN
    S = {l[1:].strip() for l in open(os.path.join(d, 'seeds.fa')) if l[0] == '>'}; on = collections.defaultdict(lambda: collections.defaultdict(list)); L = {}; out = set()
    if len(S) < 3: return out
    for c in (l.split('\t') for l in open(os.path.join(d, 'pairs.paf'))):   # every pair of members once; hits.paf drops most hits beside a seed's self hit
        L[c[0]] = int(c[1]); L[c[5]] = int(c[6])
        if c[0] == c[5]: continue
        if c[5] in S: on[c[5]][c[0]].append((int(c[7]), int(c[8])))
        if c[0] in S: on[c[0]][c[5]].append((int(c[2]), int(c[3])))
    on = {s_: {m: merged(v) for m, v in M.items()} for s_, M in on.items()}; nb = lambda v: sum(b - a for a, b in v); ov = lambda v, w: sum(max(0, min(b, y) - max(a, x)) for a, b in v for x, y in w); core = {}
    for s_ in on:
        d_ = np.zeros(L[s_] + 1, int)
        for o in S & set(on[s_]):
            for a, b in on[s_][o]: d_[a] += 1; d_[b] -= 1
        core[s_] = np.cumsum(d_)[:-1] >= HALF * (len(S) - 1)
    for m in {m for M in on.values() for m in M} - S:
        s_ = max((x for x in on if m in on[x]), key=lambda x: (nb(on[x][m]), x)); I = on[s_][m]
        mine = [x for x in on if m in on[x]]
        if max(core[x].sum() for x in mine) < TXALN or sum(int(core[x][a:b].sum()) for x in mine for a, b in on[x][m]) >= HALF * sum(nb(on[x][m]) for x in mine): continue   # (a), over every seed it aligns to
        if L[s_] - nb(I) < TXALN: continue                      # it covers that seed (all but under 500 bases): not a part
        X = [w for o, w in on[s_].items() if o != m and ov(w, I) >= HALF * nb(I)]
        if X and 2 * sum(nb(w) - ov(w, I) >= TXALN for w in X) < len(X): out.add(m)                         # (b)
    return out

def multiunit(paf):                                             # row 2132: queries that are a gene model over several units -> {query}
    P = collections.defaultdict(list); n = collections.Counter()  # such a query holds, twice and side by side, at least half of the other members that align to it by half of their length
    for c in (l.split('\t') for l in open(paf)):
        if c[0] != c[5] and int(c[3]) - int(c[2]) >= HALF * int(c[1]): P[c[5], c[0]].append((int(c[7]), int(c[8])))
    for (q, m), v in P.items():
        k, last = 0, -1
        for a, b in sorted(v):
            if a >= last: k += 1; last = b
        n[q] += k >= 2
    al = collections.Counter(q for q, _ in P)
    return {q for q in n if n[q] and 2 * n[q] >= al[q]}

def own_rows(own):                                              # row 2133 / 2135: a genome's own members keep their own places -> (rows kept first, gene models over several copies)
    out = []
    for c in own:                                               # but not a gene model that holds two or more other members side by side
        ins = sorted(o[2:4] for o in own if o is not c and o[1] == c[1] and o[3] - o[2] < c[3] - c[2] and min(o[3], c[3]) - max(o[2], c[2]) >= HALF * (o[3] - o[2])); k, last = 0, -1
        for a, b in ins:
            if a >= last: k += 1; last = b
        if k < 2: out.append(c)
    return pick(out), {c[7] for c in own} - {c[7] for c in out}

def tight(A, mem):                                              # row 2124: at least half of the members have another member starting within TIGHT on the contig
    n = k = 0
    for t, gs in mem.items():
        span = gene_index({g: A[t][g] for g in gs})[2]; by = collections.defaultdict(list)
        for g in gs: by[span[g][0]].append(span[g][1])
        for v in by.values():
            v.sort()
            for i, x in enumerate(v): n += 1; k += (i > 0 and x - v[i - 1] <= TIGHT) or (i + 1 < len(v) and v[i + 1] - x <= TIGHT)
    return 2 * k >= n
def pick(C, grow=False, span=None, first=()):                             # candidates (explained exon bases, contig, lo, hi, ..., query at [7]) -> rows: best explained first, overlapping ones dropped
    K = list(first); nf = len(K); hit = lambda c, R: [i for i, k in enumerate(R) if k[1] == c[1] and half_in(c[2:4], k[2:4])]; base = pick(C) if grow == 'two' else None
    for c in sorted(C, key=lambda c: (-c[0],) + tuple(c[1:4])):
        O = hit(c, K)
        if not O: K.append(c)
        elif grow and len(O) == 1 and O[0] >= nf and c[3] - c[2] > K[O[0]][3] - K[O[0]][2]:   # row 2121: longer than the ONE row it overlaps -> takes its place; over two it would join copies
            if grow == 'cap' and c[3] - c[2] > CAPX * span[c[7]]: continue    # row 2122 cap: not past 1.5 x the query's own gene span
            if grow == 'two' and len(hit(c, base)) > 1: continue              # row 2122 two-pass: not over two rows the old rule kept apart
            K[O[0]] = c
    return K

def core_exons(EX, paf):                                        # row 2116: {member: exons} + members aligned to each other -> exons shared with >= half of the subfamily
    import numpy as np
    cov = collections.defaultdict(list)
    for l in open(paf):
        c = l.split('\t')
        if c[0] != c[5] and int(c[10]) >= MINALN: cov[c[0], c[5]].append((int(c[2]), int(c[3]))); cov[c[5], c[0]].append((int(c[7]), int(c[8])))
    cov = {k: merged(v) for k, v in cov.items()}; nex = {q: sum(b - a for a, b in v) for q, v in EX.items()}; par = {q: q for q in EX}
    shared = lambda a, b: sum(max(0, min(y, e) - max(x, s)) for s, e in EX[a] for x, y in cov.get((a, b), ()))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in {tuple(sorted(k)) for k in cov}:
        if max(shared(a, b), shared(b, a)) >= HALF * min(nex[a], nex[b]): par[find(a)] = find(b)
    grp = collections.defaultdict(list); out = {}
    for q in EX: grp[find(q)].append(q)
    for q in EX:
        mates = [m for m in grp[find(q)] if m != q]; L = EX[q][-1][1]; d = np.zeros(L + 1, int); iv = []
        for m in mates:
            for x, y in cov.get((q, m), ()): d[min(x, L)] += 1; d[min(y, L)] -= 1
        n = np.cumsum(d)
        for s_, e_ in EX[q] if mates else ():
            edges = np.flatnonzero(np.diff(np.concatenate(([0], (n[s_:e_] >= HALF * len(mates)).astype(int), [0])))); iv += [(s_ + int(a), s_ + int(b)) for a, b in zip(edges[::2], edges[1::2])]
        out[q] = iv or EX[q]
    return out, len(grp)

def unsupported(d, A, names):                                   # row 2153 (user ruling 2026-12-05: a member needs support from the literature or from similarity / coverage)
    rx = re.compile(names, re.I); S = {l[1:].split()[0] for l in open(os.path.join(d, 'seeds.fa')) if l[0] == '>'}; M = {l[1:].split()[0] for l in open(os.path.join(d, 'members.fa')) if l[0] == '>'}
    Q = collections.defaultdict(list); T = collections.defaultdict(list); L = {}   # supported = a seed, OR the family name in its own annotation, OR its transcript and a seed's cover half of each other in the same direction
    for c in (l.split('\t') for l in open(os.path.join(d, 'hits.paf'))):
        if c[4] == '+' and c[0] != c[5]: Q[c[0], c[5]].append((int(c[2]), int(c[3]))); T[c[0], c[5]].append((int(c[7]), int(c[8]))); L[c[0], c[5]] = (int(c[1]), int(c[6]))
    cov = lambda v: sum(b - a for a, b in merged(v)); rec = {k[0] for k in Q if cov(Q[k]) >= HALF * L[k][0] and cov(T[k]) >= HALF * L[k][1]}
    def named(m):
        t, g = m.split('|', 1); v = A[t].get(g)
        return bool(v and rx.search(v['symbol'] + ' ' + (v.get('desc') or '')))
    return {m for m in M if m not in S and m not in rec and not named(m)}


def nomutual(paf, A, seeds):                                    # row 2155 (user ruling 2026-12-05): a member not named in the literature needs a like copy:
    Q = collections.defaultdict(list); T = collections.defaultdict(list); L = {}   # its gene span and another member's span cover half of each other, in the same direction of the two genes
    sd = lambda m: A[m.split('|', 1)[0]][m.split('|', 1)[1]]['strand'] != '-'
    for c in (l.split('\t') for l in open(paf)):
        q, t = c[0], c[5]; L[q] = int(c[1]); L[t] = int(c[6])
        if q != t and (c[4] == '+') == (sd(q) == sd(t)): Q[q, t].append((int(c[2]), int(c[3]))); T[q, t].append((int(c[7]), int(c[8])))
    cov = lambda v: sum(b - a for a, b in merged(v)); ok = set()
    for k in Q:
        if cov(Q[k]) >= HALF * L[k[0]] and cov(T[k]) >= HALF * L[k[1]]: ok |= set(k)
    return set(L) - ok - set(seeds)


def coding_genes(sp, cache):                     # user 2026-12-05: genes the genome's own annotation calls protein_coding, for the like-for-like copy count (row 2158)
    if os.path.exists(cache): return pickle.load(open(cache, 'rb'))
    import gzip; s = set()
    for x in sp:
        for g in (gzip.open(x[2], 'rt') if x[2].endswith('.gz') else open(x[2])):
            if '\tgene\t' in g and 'gene_biotype=protein_coding' in g: m = re.search(r'ID=([^;]+)', g); s |= {(x[0], m.group(1)), (x[0], m.group(1)[5:])}
    pickle.dump(s, open(cache + '.tmp', 'wb')); os.replace(cache + '.tmp', cache); return s

def famrows(sp, ages, out, fam, second=None, core=False, grow=True, clean=False, units=False, own=False, names=None, host=False, support=False, mutual=False):   # grow: default since 2026-12-04 (user: reach first; rows 2121, 2122); clean: row 2124       # row 2114: queries = every annotated member of every genome; core: row 2116
    import pysam
    os.makedirs(out, exist_ok=True); A = pickle.load(open(os.path.join(ages[0], 'genes.pkl'), 'rb')); G = {x[0]: x[1] for x in sp}; mem = collections.defaultdict(list); cls = {}
    for l in list(open(os.path.join(age_dir(ages, fam), 'copies.tsv')))[1:]:
        c = l.rstrip('\n').split('\t'); mem[c[1]].append(c[2]); cls[c[1], c[2]] = c[8]
    part = partners(age_dir(ages, fam)) if clean else set(); uns = unsupported(age_dir(ages, fam), A, names) - part if support else set(); part |= uns; pg = {tuple(q.split('|', 1)) for q in part}
    if support: print(f'{fam} members without support (no family name, no mutual half cover with a seed; set aside like partners): {len(uns)}; e.g. {sorted({A[q.split("|", 1)[0]][q.split("|", 1)[1]]["symbol"] for q in uns if q.split("|", 1)[1] in A[q.split("|", 1)[0]]})[:8]}')
    if clean or support:
        for t in list(mem): mem[t] = [g for g in mem[t] if (t, g) not in pg]
        print(f'{fam} members flagged as fusion partners (not queries, not counted): {len(part)}; left {sum(map(len, mem.values()))}; e.g. {sorted({A[t][g]["symbol"] for t, g in pg})[:8]}')
    if grow == 'auto': grow = not tight(A, mem); print(f'{fam} keeping rule chosen by member spacing: {"longer row takes the place" if grow else "tight tandem units, rule of row 2114"}')
    SP = {t: gene_index(A[t]) for t in G}; EX = {}; qspan = {}; qfa = os.path.join(out, 'q.fa')
    with open(qfa, 'w') as w:
        for t in G:
            F = pysam.FastaFile(G[t])
            for g in mem[t]:
                c, s, e = SP[t][2][g]; qspan[f'{t}|{g}'] = e - s; EX[f'{t}|{g}'] = merged((a - s, b - s) for tx in A[t][g]['tx'].values() for a, b in tx); w.write(f'>{t}|{g}\n{F.fetch(c, s, e)}\n')
    if units:                                                   # row 2132: a gene model over several units stays a member but is not a query
        mm(['-x', 'asm20', '-N', '500', '-p', '0.1', qfa, qfa], os.path.join(out, 'q.self.paf')); mu = multiunit(os.path.join(out, 'q.self.paf')) & set(EX); EX = {q: v for q, v in EX.items() if q not in mu}
        print(f'{fam} members over several units (members, not queries): {len(mu)}; e.g. {sorted(mu)[:4]}')
    if mutual:                                                  # needs q.self.paf, so only with @units
        nm = nomutual(os.path.join(out, 'q.self.paf'), A, {l[1:].split()[0] for l in open(os.path.join(age_dir(ages, fam), 'seeds.fa')) if l[0] == '>'}) & set(EX); uns |= nm; pg |= {tuple(q.split('|', 1)) for q in nm}; EX = {q: v for q, v in EX.items() if q not in nm}
        for t in list(mem): mem[t] = [g for g in mem[t] if (t, g) not in pg]
        print(f'{fam} members without a like copy (not a seed, no mutual half cover with another member; set aside like partners): {len(nm)}; e.g. {sorted(A[q.split("|", 1)[0]][q.split("|", 1)[1]]["symbol"] for q in nm)[:8]}')
    KX = EX
    if core:
        mm(['-x', 'asm20', '-N', '500', '-p', '0.1', qfa, qfa], os.path.join(out, 'q.self.paf')); KX, ng = core_exons(EX, os.path.join(out, 'q.self.paf')); tb = lambda X: sum(b - a for v in X.values() for a, b in v)
        print(f'{fam} core exons: subfamilies {ng}; members with a core smaller than their exons {sum(KX[q] != EX[q] for q in EX)} of {len(EX)}; core exon bases {tb(KX)} of {tb(EX)}')
    inrow = lambda t, g, R: any(r[1] == SP[t][2][g][0] and min(SP[t][2][g][2], r[3]) - max(SP[t][2][g][1], r[2]) >= HALF * (SP[t][2][g][2] - SP[t][2][g][1]) for r in R)
    nrx = re.compile(names, re.I) if names else None; N2 = collections.defaultdict(list)   # row 2147: a whole row is counted only when a gene with the family name lies on it (own annotation on the row's strand, or a second annotation); otherwise it is a candidate
    for x in (second.split(',') if second and names else []):
        t2, gff = x.split('=')
        for f in (l.split('\t') for l in open(gff) if l[0] != '#'):
            if len(f) > 8 and f[2] == 'gene': N2[t2, f[0]].append((int(f[3]) - 1, int(f[4]), ' '.join(m.group(1) for m in re.finditer(r'(?:gene_name|Name|description)=([^;\n]+)', f[8]))))
    T = []; N = k = hosts = 0; miss = []; looq = []; models = set(mu) if units else set()   # gene models over several copies: members for reach, not copies
    for t in G:
        paf = os.path.join(out, t + '.paf'); mm(['-x', 'asm20', '-N', '500', '-p', '0.1', G[t], qfa], paf); L = collections.defaultdict(list); cand = []
        for l in open(paf): L[l.split('\t', 1)[0]].append(l)
        for q, ls in L.items():
            if q not in EX: continue                              # a stored alignment file may hold flagged partners
            qt, qg = q.split('|', 1); nex = sum(b - a for a, b in KX[q]); nall = sum(b - a for a, b in EX[q])
            for ctg, st, hits in rows_of(ls):
                share, iv = cell(hits, st, KX[q]); full = cell(hits, st, EX[q]); iv = full[1] or iv   # kept on the core exons, genes looked up on the place of all exons
                if share >= HALF: cand.append((full[0] * nall if core == 'long' else share * nex, ctg, min(h[0] for h in hits), max(h[1] for h in hits), '+' if (st == '+') == (A[qt][qg]['strand'] != '-') else '-', share, iv, q, sum(h[4] for h in hits) / sum(h[5] for h in hits)))   # [8]: identity of the query at the place (matches / columns)
        loo = pick([c for c in cand if not c[7].startswith(t + '|')], grow, qspan)  # L1: rows from the other genomes' members only
        for g in mem[t]:
            ok = inrow(t, g, loo); N += 1; k += ok; looq += [max(r[8] for r in loo if inrow(t, g, [r]))] if ok else []
            if not ok: miss.append(f'{t}.{g}')
        hs = set()                                              # host gene models: a member the other genomes' rows touch (>= 1,000 bases) without reaching it holds a family piece, it is not a copy
        if host: hs = {g for g in mem[t] if not inrow(t, g, loo) and sum(b - a for a, b in merged((max(SP[t][2][g][1], r[2]), min(SP[t][2][g][2], r[3])) for r in loo if r[1] == SP[t][2][g][0] and min(SP[t][2][g][2], r[3]) > max(SP[t][2][g][1], r[2]))) >= 1000}; models |= {f'{t}|{g}' for g in hs}; hosts += len(hs)
        memk = [g for g in mem[t] if g not in hs]
        ix, tot, _ = SP[t]; X = collections.defaultdict(list); mine = []
        ow = own_rows([(sum(b - a for a, b in EX[f'{t}|{g}']),) + SP[t][2][g] + ('-' if A[t][g]['strand'] == '-' else '+', 1.0, SP[t][2][g][1:3], f'{t}|{g}', 1.0) for g in memk if f'{t}|{g}' in EX]) if own else ((), set()); models |= ow[1]   # row 2135: from the annotated spans themselves, so a member shorter than the alignment floor has its row too
        for l in open([x for x in sp if x[0] == t][0][3]):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon': X[f[0], re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
        tspan = {x: (min(a for a, _ in v), max(b for _, b in v)) for x, v in X.items()}; tix = Index([(x[0], a, b, x) for x, (a, b) in tspan.items()])
        for _, ctg, lo, hi, st, share, iv, q, qid in pick(cand, grow, qspan, ow[0]):
            o = ix.cover(ctg, [iv]); gs = [g for g, n in o.items() if n >= HALF * tot[g]]; ms = [g for g in gs if g in memk]
            kind = 'member' if ms else 'partner' if any((t, g) in pg for g in gs) else 'piece' if any(g in memk for g in o) else 'whole' if share >= 0.9 else 'fragment'   # copy count = member + whole
            if nrx and kind == 'whole' and not (any(nrx.search(A[t][g]['symbol'] + ' ' + (A[t][g].get('desc') or '')) for g in gs if (A[t][g]['strand'] != '-') == (st == '+')) or any(nrx.search(n) for a_, b_, n in N2[t, ctg] if min(b_, iv[1]) > max(a_, iv[0]))): kind = 'candidate'
            mine.append(dict(qid=qid, kind=kind, tag=t, contig=ctg, lo=lo, hi=hi, strand=st, share=share, iv=iv, query=q, genes=gs, members=ms, cls=cls[t, ms[0]] if ms else '.',
                             tx=sum(1 for x, n in tix.cover(ctg, [iv]).items() if n >= HALF * (tspan[x][1] - tspan[x][0]))))
        idt = row_identity(G[t], mine, os.path.join(out, t))
        for i, r in enumerate(mine): r['id_near'] = max([x for x in (idt(i, j) for j in range(len(mine)) if j != i) if x is not None], default=None)
        T += mine
    with open(os.path.join(out, 'rows.tsv'), 'w') as w:
        w.write('species\tcontig\tstart\tend\tstrand\tclass\tid_nearest\tquery\tshare\tplace\tgenes\tasm_tx\tkind\tquery_identity\n')
        for r in T: w.write('\t'.join([r['tag'], r['contig'], str(r['lo']), str(r['hi']), r['strand'], r['cls'], '.' if r['id_near'] is None else f'{r["id_near"]:.4f}', r['query'], f'{r["share"]:.2f}', f'{r["iv"][0]}-{r["iv"][1]}', ','.join(r['genes']) or '.', str(r['tx']), r['kind'], f'{r["qid"]:.4f}']) + '\n')
    if host: print(f'{fam} host gene models (members for reach, no own row, not in the graph member set): {hosts}')
    kc = collections.Counter(r['kind'] for r in T); print(f'{fam} rows by kind: {dict(kc)}; copy count (member + whole) {kc["member"] + kc["whole"]} of {len(T)} rows')
    pc = coding_genes(sp, os.path.join(ages[0], 'coding.pkl')); counts = {t: [sum(r['kind'] in ('member', 'whole') for r in T if r['tag'] == t), sum(r['kind'] in ('member', 'whole') and any((t, g) in pc for g in r['genes']) for r in T if r['tag'] == t)] for t in G}
    print(f'{fam} copies per genome (all, with a protein-coding gene): ' + ', '.join(f'{t} {a_} / {b_}' for t, (a_, b_) in counts.items()))
    for t in G:
        R = [r for r in T if r['tag'] == t]; U = [r for r in R if not r['genes']]
        print(f'  {t}: members {len(mem[t])}, rows {len(R)}, with a member {sum(bool(r["members"]) for r in R)}, with another gene only {sum(bool(r["genes"]) and not r["members"] for r in R)}, no annotated gene {len(U)} (with transcripts {sum(r["tx"] > 0 for r in U)}, share >= 0.9 {sum(r["share"] >= 0.9 for r in U)})')
    print(f'L1 {fam} members in a row built without their own genome {k} of {N} ({k / max(1, N):.3f}, bar 0.90); not: {miss[:12]}')
    apart = lambda t, gs: any(SP[t][2][x][2] <= SP[t][2][y][1] for x in gs for y in gs); fused = sum(apart(r['tag'], r['members']) for r in T)
    print(f'L2 {fam} rows holding two members that do not overlap each other {fused} of {len(T)} ({fused / max(1, len(T)):.3f}, bar 0.10)')
    for x in (second.split(',') if second else []):
        t, gff = x.split('='); ix2 = Index([(f[0], int(f[3]) - 1, int(f[4]), 1) for f in (l.split('\t') for l in open(gff) if l[0] != '#') if len(f) > 8 and f[2] in ('exon', 'gene')])
        U = [r for r in T if r['tag'] == t and not r['genes']]
        print(f'L3 {fam} {t}: rows with no annotated gene {len(U)}; second annotation has a gene there in {sum(bool(ix2.cover(r["contig"], [r["iv"]])) for r in U)}')
    V = {c: [r['id_near'] for r in T if r['cls'] == c and r['id_near'] is not None] for c in ('specific', 'shared')}
    print(f'L4 {fam} identity to the nearest row: specific n {len(V["specific"])}, shared n {len(V["shared"])}, AUC {auc(V["specific"], V["shared"]):.3f} (bar 0.70)')
    bar = sorted(looq)[len(looq) // 20] if looq else 1.0; wh = [r for r in T if r['kind'] == 'whole']; shown = sum(r['qid'] >= bar for r in wh)   # row 2135: a whole row is shown by sequence when its query fits it as well as other genomes' queries fit annotated members (their 5th percentile)
    print(f'{fam} whole rows shown by sequence {shown} of {len(wh)} (query identity >= {bar:.4f}, the 5th percentile over {len(looq)} members reached from another genome); fragments at that identity {sum(r["qid"] >= bar for r in T if r["kind"] == "fragment")} of {kc["fragment"]}')
    json.dump(dict(shown=[shown, len(wh)], qbar=bar, L1=[k, N], L2=[fused, len(T)], spec=V['specific'], shar=V['shared'], kinds=dict(kc), grow=grow, partners=len(part), hosts=hosts, unsupported=sorted(uns), models=sorted(models), counts=counts), open(os.path.join(out, 'claims.json'), 'w'))

def surplus(sp, ages, gencode, specs):                          # row 2115: specs = [(family, rows.tsv, name regex)]
    A = pickle.load(open(os.path.join(ages[0], 'genes.pkl'), 'rb')); mem = set(); bio = {}; taken = collections.defaultdict(list); C = collections.Counter()
    for f, _, _ in specs: mem |= {(c[1], c[2]) for c in (l.split('\t') for l in list(open(os.path.join(age_dir(ages, f), 'copies.tsv')))[1:])}
    for t, _, gff, _ in sp:
        import gzip
        for l in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
            x = l.split('\t')
            if len(x) > 8 and x[2] in ('gene', 'pseudogene'): bio[t, re.search(r'ID=([^;]+)', x[8]).group(1)] = (re.search(r'gene_biotype=([^;\n]+)', x[8]) or [0, '?'])[1]
    gc = collections.defaultdict(list)
    for l in open(gencode):
        x = l.split('\t')
        if len(x) > 8 and x[2] == 'gene': gc[x[0]].append((int(x[3]) - 1, int(x[4]), (re.search(r'gene_name=([^;\n]+)', x[8]) or re.search(r'Name=([^;\n]+)', x[8]) or [0, '?'])[1]))
    for f, path, rx in specs:
        rx = re.compile(rx, re.I)
        for l in list(open(path))[1:]:
            t, ctg, lo, hi, rst, _, _, _, share, place, genes, tx, *kd = l.rstrip('\n').split('\t'); iv = (int(lo), int(hi)); gs = [g for g in genes.split(',') if g != '.']
            if any(half_in(iv, o) for o in taken[t, ctg]): continue
            taken[t, ctg].append(iv); sh = 'whole' if float(share) >= 0.9 else 'part'; C[f, 'rows'] += 1
            if kd and kd[0] != 'member':                        # row 2124: the table's own kinds; a whole row is confirmed by a family name where an annotation can speak
                C[f, 'k', kd[0]] += 1
                if kd[0] == 'whole':
                    a_, b_ = map(int, place.split('-')); nm = [n for s_, e_, n in gc[ctg] if min(b_, e_) > max(a_, s_)] if t == 'HSA' and not gs else []
                    ok = any(rx.search(A[t][g]['symbol'] + ' ' + (A[t][g].get('desc') or '')) for g in gs) or any(rx.search(n) for n in nm)
                    C[f, 'k', 'speak'] += bool(gs) or t == 'HSA'; C[f, 'k', 'conf'] += ok
                    ss = [g for g in gs if (A[t][g]['strand'] != '-') == (rst == '+')]   # row 2132: a gene on the other strand (a small RNA in an intron, an antisense RNA) cannot speak for the row
                    C[f, 'k', 'speak_s'] += bool(ss) or (t == 'HSA' and not gs); C[f, 'k', 'conf_s'] += any(rx.search(A[t][g]['symbol'] + ' ' + (A[t][g].get('desc') or '')) for g in ss) or (not gs and any(rx.search(n) for n in nm))
            if any((t, g) in mem for g in gs): C[f, 'member'] += 1; continue
            named = any(rx.search(A[t][g]['symbol'] + ' ' + (A[t][g].get('desc') or '')) for g in gs)
            if gs:
                C[f, 'other'] += 1; C[f, 'other', 'named'] += named; C[f, 'other', sh] += 1; C[f, 'other', 'tx'] += tx != '0'; C[f, 'other', 'named' if named else 'unnamed', sh] += 1
                for b in {bio.get((t, g), '?') for g in gs}: C[f, 'bio', 'named' if named else 'unnamed', b] += 1
                if not named: C[f, 'ex', ','.join(A[t][g]['symbol'] for g in gs[:2])] += 1
            else:
                C[f, 'none', t] += 1; C[f, 'none', t, sh] += 1; C[f, 'none', t, 'tx'] += tx != '0'
                if t == 'HSA':
                    a, b = map(int, place.split('-')); nm = [n for s_, e_, n in gc[ctg] if min(b, e_) > max(a, s_)]; C[f, 'S2'] += 1; C[f, 'S2', 'gene'] += bool(nm); C[f, 'S2', 'named'] += any(rx.search(n) for n in nm)
                    if nm and not any(rx.search(n) for n in nm): C[f, 'gx', nm[0]] += 1
    tot = collections.Counter()
    for f, _, _ in specs:
        tot.update({k: C[f, *k] for k in (('other',), ('other', 'named'), ('S2',), ('S2', 'gene'), ('S2', 'named'))})
        print(f'{f}: rows {C[f, "rows"]}, with a member {C[f, "member"]}; other gene {C[f, "other"]}: family name {C[f, "other", "named"]}, whole {C[f, "other", "whole"]}, with transcripts {C[f, "other", "tx"]}; named whole / part {C[f, "other", "named", "whole"]} / {C[f, "other", "named", "part"]}, unnamed whole / part {C[f, "other", "unnamed", "whole"]} / {C[f, "other", "unnamed", "part"]}')
        print('   biotypes named: ' + str({k[3]: v for k, v in C.items() if k[:3] == (f, 'bio', 'named')}) + '; unnamed: ' + str({k[3]: v for k, v in C.items() if k[:3] == (f, 'bio', 'unnamed')}) + '; unnamed examples: ' + str([k[2] for k, _ in collections.Counter({k: v for k, v in C.items() if k[:2] == (f, 'ex')}).most_common(8)]))
        print('   no gene (rows / whole / with transcripts): ' + ', '.join(f'{t} {C[f, "none", t]} / {C[f, "none", t, "whole"]} / {C[f, "none", t, "tx"]}' for t, *_ in sp) + f'; human: GENCODE gene {C[f, "S2", "gene"]}, family name {C[f, "S2", "named"]} of {C[f, "S2"]}; other names {[k[2] for k in C if k[:2] == (f, "gx")][:8]}')
    if any(len(k) == 3 and k[1] == 'k' for k in C):
        K = collections.Counter()
        for f, _, _ in specs:
            v = {x: C[f, 'k', x] for x in ('piece', 'fragment', 'partner', 'whole', 'speak', 'conf', 'speak_s', 'conf_s')}; K.update(v)
            print(f'{f} rows without a member by kind: piece {v["piece"]}, fragment {v["fragment"]}, partner {v["partner"]}, whole {v["whole"]} (an annotation can speak for {v["speak"]}, family name on {v["conf"]})')
        rem = K['piece'] + K['fragment'] + K['partner']
        print(f'G2 whole rows without a member, where an annotation can speak, with the family name {K["conf"]} of {K["speak"]} ({K["conf"] / max(1, K["speak"]):.3f}, bar 0.80)')
        print(f'G2s the same with genes on the row\'s strand only {K["conf_s"]} of {K["speak_s"]} ({K["conf_s"] / max(1, K["speak_s"]):.3f}, bar 0.80)')
        print(f'G2b rows without a member set aside (piece, fragment, partner) or confirmed {rem + K["conf"]} of {rem + K["whole"]} ({(rem + K["conf"]) / max(1, rem + K["whole"]):.3f}, bar 0.80)')
    print(f'S1 other-gene rows with the family name {tot["other", "named"]} of {tot["other",]} ({tot["other", "named"] / max(1, tot["other",]):.3f}, bar 0.50)')
    print(f'S2 human no-gene rows with a GENCODE gene of the family name {tot["S2", "named"]} of {tot["S2",]} ({tot["S2", "named"] / max(1, tot["S2",]):.3f}, bar 0.50); any GENCODE gene {tot["S2", "gene"]}')

def famgraph(sp, ages, rows, out, fam):                         # goal step 5: one variation graph from the counted rows (member + whole) of a copy table
    import pysam, gene_graph
    A = pickle.load(open(os.path.join(ages[0], 'genes.pkl'), 'rb')); G = {x[0]: pysam.FastaFile(x[1]) for x in sp}; comp = str.maketrans('ACGTN', 'TGCAN'); pg = {tuple(q.split('|', 1)) for q in partners(age_dir(ages, fam))}
    mem = {(c[1], c[2]) for c in (l.rstrip('\n').split('\t') for l in list(open(os.path.join(age_dir(ages, fam), 'copies.tsv')))[1:])} - pg
    cj = os.path.join(os.path.dirname(rows), 'claims.json'); md = {tuple(q.split('|', 1)) for q in ((lambda c: c.get('models', []) + c.get('unsupported', []))(json.load(open(cj))) if os.path.exists(cj) else [])}; mem -= md   # row 2134: a gene model over several copies is not one copy; its transcripts cannot lie in one row
    R = [c for c in (l.rstrip('\n').split('\t') for l in list(open(rows))[1:]) if c[12] in ('member', 'whole')]; loci = {}; got = set()
    for i, c in enumerate(R):
        t, ctg, st = c[0], c[1], c[4]; a, b = map(int, c[9].split('-')); gs = [g for g in c[10].split(',') if (t, g) in mem]; span = gene_index({g: A[t][g] for g in gs})[2]
        a, b = min([a] + [span[g][1] for g in gs]), max([b] + [span[g][2] for g in gs]); seq = G[t].fetch(ctg, a, b).upper(); got |= {(t, g) for g in gs}   # widened to the members' spans, so their transcripts lie inside
        loci[f'{t}.{i}'] = (seq if st == '+' else seq.translate(comp)[::-1], {f'{g}|{tx}': sorted((x - a, y - a) if st == '+' else (b - y, b - x) for x, y in ex) for g in gs for tx, ex in A[t][g]['tx'].items()})
    s = gene_graph.build(out, loci); want = sum(len(A[t][g]['tx']) for t, g in mem); s['transcripts'] = len({(c[0].split('.')[0],) + tuple(c[0].split('|')[1:]) for c in ([l.split('\t')[2]] for l in list(open(os.path.join(out, 'tx.info.tsv')))[1:])})   # distinct: a member in two rows is one member
    kc = collections.Counter(c[12] for c in R); Ln = {}; Pn = {}; par = {}   # row 2135: size per connected part of the graph (an old single-copy relative is its own part)
    def find(x):
        while par.setdefault(x, x) != x: par[x] = par[par[x]]; x = par[x]
        return x
    for l in open(os.path.join(out, 'spliced.gfa')):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': Ln[c[1]] = len(c[2])
        elif c[0] == 'P' and c[1] in loci:
            Pn[c[1]] = {x[:-1] for x in c[2].split(',')}
            for x in Pn[c[1]]: par[find(x)] = find(c[1])
    parts = collections.defaultdict(list)
    for tg in Pn: parts[find(tg)].append(tg)
    comp = sorted(([len(v), sum(Ln[x] for x in set().union(*(Pn[tg] for tg in v))), max(len(loci[tg][0]) for tg in v)] for v in parts.values()), reverse=True)
    print(f'{fam} graph parts (rows, bp, longest row, ratio): ' + '; '.join(f'{n}, {b}, {m}, {b / m:.2f}' for n, b, m in comp[:8]) + f'; parts with >= 3 rows within 1.5: {sum(b <= 1.5 * m for n, b, m in comp if n >= 3)} of {sum(n >= 3 for n, b, m in comp)}')
    print(f'{fam} graph from rows: counted rows {len(R)} (member {kc["member"]}, whole {kc["whole"]}); members with a row {len(got & mem)} of {len(mem)} (gene models over several copies left out: {len(md)}); member transcripts in the graph {s["transcripts"]} of {want} ({s["transcripts"] / max(1, want):.3f}, bar 0.99); '
          f'graph {s["graph_bp"]} bp, longest row {s["longest_locus"]} bp, ratio {s["graph_bp"] / s["longest_locus"]:.2f} (bar 1.5 for a recent expansion); junctions {s["junctions"]}')
    json.dump(dict(rows=len(R), members=[len(got), len(mem)], tx=[s['transcripts'], want], graph_bp=s['graph_bp'], longest=s['longest_locus'], parts=comp), open(os.path.join(out, 'graph.json'), 'w'))

def yoo_(yoo, sp, specs, blank=False):                                       # row 2124: Yoo's per-copy gene rows against member-query tables; specs = [(family, rows.tsv)]
    Y = [l.rstrip('\n').split('\t') + [''] * 30 for l in open(yoo)]; tags = {'panTro': 'PTR', 'panPan': 'PPA', 'gorGor': 'GGO'}; G = {x[0]: x[1] for x in sp}; T = {}
    for f, path in specs: T[f] = [dict(t=c[0], ctg=c[1], iv=tuple(map(int, c[9].split('-'))), kind=c[12]) for c in (l.rstrip('\n').split('\t') for l in list(open(path))[1:])]
    n = k = ka = 0; by = collections.Counter(); seen = set(); scope = set(); miss = []
    for j, h in enumerate(Y[1]):
        if not h: continue
        t = tags[h.split()[-1]]; cm = {'chr' + m.group(1): l[1:].split()[0] for l in open(G[t]) if l[0] == '>' for m in [re.search(r'chromosome (\w+),', l)] if m}
        for y in Y[3:]:
            if not y[j].startswith('chr') or not y[j + 1] or (not y[j + 3] and not blank): continue
            fs = [f for f in T if y[j + 3].startswith(f) or y[j + 3] in f.split('-')][:1] if y[j + 3] else [f for f in T if f in h]   # blank gene cell (three bonobo rows): a copy of one of the block's genes
            if not fs: by['gene with no table', y[j + 3]] += 1; continue
            iv = (int(float(y[j + 1])) - 1, int(float(y[j + 2]))); hit = [(f, i, r) for f in fs for i, r in enumerate(T[f]) if r['t'] == t and r['ctg'] == cm[y[j]] and half_in(iv, r['iv'])]; cnt = [x for x in hit if x[2]['kind'] in ('member', 'whole')]
            n += 1; k += bool(cnt); ka += bool(hit); by[fs[0], t, bool(cnt)] += 1; seen |= {(f, i) for f, i, _ in hit}; scope |= {(f, t) for f in fs} if y[j + 3] else set()
            if not cnt: miss.append(f'{t}.{y[j + 3]}:{[r["kind"] for *_, r in hit] or "no row"}')
    ours = [(f, i) for f, t in scope for i, r in enumerate(T[f]) if r['t'] == t and r['kind'] in ('member', 'whole')]; extra = [x for x in ours if x not in seen]
    print(f'Y1 Yoo gene rows matched by a counted row {k} of {n} ({k / max(1, n):.3f}, bar 0.90); by a row of any kind {ka}; not matched: {miss[:12]}')
    print(f'Y2 our counted rows in the genomes and genes Yoo lists with no Yoo row {len(extra)} of {len(ours)} ({len(extra) / max(1, len(ours)):.3f}, bar 0.20); by family: {dict(collections.Counter(f for f, _ in extra))}')
    print('   per gene and genome (matched, not):', {f'{f} {t}': (by[f, t, True], by[f, t, False]) for f, t in sorted(scope)}, '; Yoo genes without a table:', {k_[1]: v for k_, v in by.items() if k_[0] == 'gene with no table'})

def unitrows(sp, ages, out, anchor, partners, yoo=None, place=None, second=None, own=False):   # own: query = each genome's own most complete copy
    import pysam, subprocess
    os.makedirs(out, exist_ok=True); A = pickle.load(open(os.path.join(ages[0], 'genes.pkl'), 'rb')); G = {x[0]: x[1] for x in sp}; fams = [anchor] + list(partners)
    comp = str.maketrans('ACGTN', 'TGCAN')
    def frame(t, g):
        F = pysam.FastaFile(G[t]); v = A[t][g]; b = 0
        for ex in v['tx'].values():
            s = ''.join(F.fetch(v['contig'], a, e) for a, e in sorted(ex)).upper(); b = max(b, orf(s if v['strand'] != '-' else s.translate(comp)[::-1]))
        return b
    mem = {f: collections.defaultdict(list) for f in fams}; cls = {}
    for f in fams:
        for l in list(open(os.path.join(age_dir(ages, f), 'copies.tsv')))[1:]:
            c = l.rstrip('\n').split('\t'); mem[f][c[1]].append(c[2]); cls[c[1], c[2]] = c[8]
    assert not (own and partners), 'own-copy queries: one gene only'
    def query(tq):                                              # the unit of genome tq, as `unit` builds it -> exons in query coordinates, frames, fasta
        _, tH, sH = gene_index(A[tq]); g0 = sorted(mem[anchor][tq], key=lambda g: (tH[g], g))[len(mem[anchor][tq]) // 2] if own == 'median' else max(mem[anchor][tq], key=lambda g: (frame(tq, g), g)) if own else next((g for g in mem[anchor][tq] if A[tq][g]['symbol'] == anchor), mem[anchor][tq][0]); c, s, e = sH[g0]; hg = {anchor: [g0]}
        for f in partners:
            cand = [(max(sH[h][1] - e, s - sH[h][2], 0), h) for h in mem[f][tq] if sH[h][0] == c and h != g0]; near = min(cand, default=(None, None))
            hg[f] = [h for d, h in cand if d <= 5000] or ([near[1]] if near[1] is not None and near[0] <= UNITGAP else [])
            if hg[f]: s, e = min([s] + [sH[h][1] for h in hg[f]]), max([e] + [sH[h][2] for h in hg[f]])
        EX = {f: merged((a - s, b - s) for h in hg[f] for tx in A[tq][h]['tx'].values() for a, b in tx) for f in fams if hg[f]}; ref = {f: max(frame(tq, h) for h in hg[f]) for f in EX}
        fa = os.path.join(out, (tq + '.' if own else '') + 'q.fa'); open(fa, 'w').write(f'>{anchor}\n{pysam.FastaFile(G[tq]).fetch(c, s, e)}\n')
        print(f'{anchor} query: {tq} {c}:{s}-{e} ({e - s} bp), genes {hg}, frames (aa) {ref}'); return EX, ref, fa
    Q = {} if own else {'HSA': query('HSA')}
    T = []                                                      # one dict per row
    for t in G:
        EX, ref, qfa = Q.get('HSA') or query(t); mm(['-x', 'asm20', '-N', '500', '-p', '0.1', G[t], qfa], os.path.join(out, t + '.paf'))
        ix, tot, span = gene_index(A[t]); X = collections.defaultdict(list)
        for l in open([x for x in sp if x[0] == t][0][3]):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon': X[f[0], re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
        tspan = {k: (min(a for a, _ in v), max(b for _, b in v)) for k, v in X.items()}; tix = Index([(k[0], a, b, k) for k, (a, b) in tspan.items()]); mine = []
        for ctg, st, hits in rows_of(os.path.join(out, t + '.paf')):
            C = {f: cell(hits, st, EX[f]) for f in EX}
            if max(v[0] for v in C.values()) < HALF: continue
            r = dict(tag=t, contig=ctg, lo=min(h[0] for h in hits), hi=max(h[1] for h in hits), strand=st, id_human=sum(h[4] for h in hits) / sum(h[5] for h in hits), cells={}, cls='.', anc=False); mine.append(r)
            for f, (share, iv) in C.items():
                gs = [g for g, n in ix.cover(ctg, [iv]).items() if n >= HALF * tot[g]] if iv else []
                ntx = sum(1 for k, n in tix.cover(ctg, [iv]).items() if n >= HALF * (tspan[k][1] - tspan[k][0])) if iv else 0
                r['cells'][f] = dict(share=share, iv=iv, genes=gs, frame=max(frame(t, g) for g in gs) / ref[f] if gs else None, tx=ntx)
                r['anc'] |= any(A[t][g]['symbol'] == anchor for g in gs)
                k = [cls[t, g] for g in gs if (t, g) in cls and g in mem[anchor][t]]
                if k: r['cls'] = k[0]
        idt = row_identity(G[t], mine, os.path.join(out, t)); a = [i for i, r in enumerate(mine) if r['anc']]
        for i, r in enumerate(mine):
            r['id_anc'] = None if not a or i in a else idt(i, a[0]); r['id_near'] = max([x for x in (idt(i, j) for j in range(len(mine)) if j != i) if x is not None], default=None)
        T += mine
    fm = lambda x: '.' if x is None else f'{x:.4f}' if isinstance(x, float) else str(x)
    with open(os.path.join(out, 'rows.tsv'), 'w') as w:
        w.write('species\tcontig\tstart\tend\tstrand\tancestral\tclass\tid_human\tid_ancestral\tid_nearest' + ''.join(f'\t{f}_share\t{f}_place\t{f}_genes\t{f}_frame\t{f}_asm_tx' for f in EX) + '\n')
        for r in T:
            w.write('\t'.join([r['tag'], r['contig'], str(r['lo']), str(r['hi']), r['strand'], str(int(r['anc'])), r['cls'], fm(r['id_human']), fm(r['id_anc']), fm(r['id_near'])] +
                              [x for f in EX for v in [r['cells'][f]] for x in (f'{v["share"]:.2f}', f'{v["iv"][0]}-{v["iv"][1]}' if v['iv'] else '.', ','.join(v['genes']) or '.', '.' if v['frame'] is None else f'{v["frame"]:.2f}', str(v['tx']))]) + '\n')
    for t in G:                                                 # description per species
        R = [r for r in T if r['tag'] == t]; n = lambda f, k: sum(1 for r in R if k(r['cells'][f]))
        print(f'  {t}: rows {len(R)} (no annotated gene of the unit {sum(1 for r in R if not any(v["genes"] for v in r["cells"].values()))}); ' + '; '.join(f'{f} share>=0.5 {n(f, lambda v: v["share"] >= HALF)}, annotated {n(f, lambda v: v["genes"])}, frame>=0.7 {n(f, lambda v: (v["frame"] or 0) >= 0.7)}, transcripts {n(f, lambda v: v["tx"])}' for f in EX))
    N = k = 0; miss = []
    for t in G:
        _, _, span = gene_index(A[t])
        for g in mem[anchor][t]:
            ctg, a, b = span[g]; ok = any(r['tag'] == t and r['contig'] == ctg and min(b, r['hi']) - max(a, r['lo']) >= HALF * (b - a) for r in T); N += 1; k += ok
            if not ok: miss.append(f'{t}.{g}')
    print(f'R1 annotated {anchor} members in a row {k} of {N} ({k / N:.3f}, bar 0.95); not: {miss[:12]}')
    sp_ = {t: gene_index(A[t])[2] for t in G}; apart = lambda t, gs: any(sp_[t][x][2] <= sp_[t][y][1] for x in gs for y in gs); R = [r for r in T if anchor in r['cells']]
    fused = [r for r in R if apart(r['tag'], [g for g in r['cells'][anchor]['genes'] if g in mem[anchor][r['tag']]])]
    print(f'rows holding two annotated {anchor} members that do not overlap each other: {len(fused)} of {len(R)} ({len(fused) / max(1, len(R)):.3f}, bar 0.10)')
    for x in (second.split(',') if second else []):
        t, gff = x.split('='); ix2 = Index([(f[0], int(f[3]) - 1, int(f[4]), 1) for f in (l.split('\t') for l in open(gff) if l[0] != '#') if len(f) > 8 and f[2] in ('exon', 'gene')])
        U = [r for r in R if r['tag'] == t and not r['cells'][anchor]['genes'] and r['cells'][anchor]['iv']]
        print(f'  {t}: rows with no annotated gene on the {anchor} place {len(U)}; second annotation has a gene there in {sum(bool(ix2.cover(r["contig"], [r["cells"][anchor]["iv"]])) for r in U)}; with transcripts {sum(r["cells"][anchor]["tx"] > 0 for r in U)}; exon share >= 0.9 in {sum(r["cells"][anchor]["share"] >= 0.9 for r in U)}')
    Vn = {c: [r['id_near'] for r in T if r['cls'] == c and r['id_near'] is not None] for c in ('specific', 'shared')}
    print(f'identity to the nearest row: specific n {len(Vn["specific"])}, shared n {len(Vn["shared"])}, AUC {auc(Vn["specific"], Vn["shared"]):.3f}')
    if place and place != '-':
        t, ctg, iv = place.split(':'); a, b = map(int, iv.split('-')); hit = [r for r in T if r['tag'] == t and r['contig'] == ctg and min(b, r['hi']) - max(a, r['lo']) >= HALF * (b - a)]
        print(f'R2 place {place} in a row: {bool(hit)}' + ''.join(f' [{r["contig"]}:{r["lo"]}-{r["hi"]} id_human {fm(r["id_human"])} id_nearest {fm(r["id_near"])} ' + ' '.join(f'{f} {v["share"]:.2f}/{",".join(v["genes"]) or "unannotated"}/tx {v["tx"]}' for f, v in r['cells'].items()) + ']' for r in hit))
    if yoo and yoo != '-':
        Y = [l.rstrip('\n').split('\t') + [''] * 30 for l in open(yoo)]; tags = {'panTro': 'PTR', 'panPan': 'PPA', 'gorGor': 'GGO'}; n = k = 0; seen = set(); by = collections.Counter(); marks = []
        for j, h in enumerate(Y[1]):
            if not h or (anchor in h) != True: continue
            t = tags[h.split()[-1]]; cm = {'chr' + m.group(1): l[1:].split()[0] for l in open(G[t]) if l[0] == '>' for m in [re.search(r'chromosome (\w+),', l)] if m}
            for y in Y[3:]:
                if not y[j].startswith('chr') or not y[j + 1]: continue
                ctg, iv, nm = cm[y[j]], (int(float(y[j + 1])) - 1, int(float(y[j + 2]))), y[j + 3]; f = next((f for f in EX if nm.startswith(f) or nm in f.split('-')), None) if nm else None
                hit = [(i, r) for i, r in enumerate(T) if r['tag'] == t and r['contig'] == ctg and (half_in(iv, r['cells'][f]['iv']) if f and r['cells'][f]['iv'] else not f and half_in(iv, (r['lo'], r['hi'])))]
                n += 1; k += bool(hit); by[t, bool(hit)] += 1; seen |= {i for i, _ in hit}
                if hit and f: marks.append((y[j + 4].strip() == '***', hit[0][1]['cells'][f]['share']))
        extra = collections.Counter(r['tag'] for i, r in enumerate(T) if r['tag'] in tags.values() and i not in seen)
        print(f'R3 Yoo gene rows matched {k} of {n} ({k / max(1, n):.3f}, bar 0.90); by species (matched, not): ' + ', '.join(f'{t} {by[t, True]} / {by[t, False]}' for t in tags.values()) + f'; our rows with no Yoo row: {dict(extra)}')
        med = lambda v: sorted(v)[len(v) // 2] if v else float('nan'); print(f'   exon share of matched cells: Yoo *** (n {sum(m for m, _ in marks)}) median {med([x for m, x in marks if m]):.2f}, unmarked (n {sum(not m for m, _ in marks)}) median {med([x for m, x in marks if not m]):.2f}')
    V = {c: [r['id_anc'] for r in T if r['cls'] == c and r['id_anc'] is not None] for c in ('specific', 'shared')}
    print(f'R4 ({anchor} alone) identity to the ancestral row: specific n {len(V["specific"])}, shared n {len(V["shared"])}, AUC {auc(V["specific"], V["shared"]):.3f}')

def auc(pos, neg):
    return sum((p > q) + 0.5 * (p == q) for p in pos for q in neg) / (len(pos) * len(neg)) if pos and neg else float('nan')

def age_(age, tables):
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb')); V = collections.defaultdict(list); cov = collections.Counter()
    fams = [d for d in sorted(os.listdir(age)) if os.path.exists(os.path.join(age, d, 'copies.tsv')) and not d.startswith('ctl_')]
    for tag, path in tables:
        B = read_blocks(path); ix = Index([(r['contig'], int(r['start']), int(r['end']), k) for k, r in enumerate(B)])
        for f in fams:
            for l in list(open(os.path.join(age, f, 'copies.tsv')))[1:]:
                c = l.rstrip('\n').split('\t')
                if c[1] != tag or c[8] not in ('specific', 'shared'): continue
                ctg, s, e = gene_index({c[2]: A[tag][c[2]]})[2][c[2]]; o = ix.cover(ctg, [(s, e)]); cov[c[8], bool(o)] += 1
                if o: r = B[max(o, key=o.get)]; V[c[8]].append(float(r['identity']) if r['in_block'] == '1' else 0.0); V[c[8], f].append(V[c[8]][-1])
    print(f'A1 copies with a stage member locus: specific {cov["specific", True]} of {cov["specific", True] + cov["specific", False]}, shared {cov["shared", True]} of {cov["shared", True] + cov["shared", False]}; AUC {auc(V["specific"], V["shared"]):.3f} (bar 0.70; a copy with no partner counts as identity 0)')
    med = lambda v: sorted(v)[len(v) // 2] if v else float('nan')
    print(f'   median identity specific {med(V["specific"]):.4f}, shared {med(V["shared"]):.4f}; per family (n specific / shared, AUC): ' + ', '.join(f'{f} {len(V["specific", f])} / {len(V["shared", f])} {auc(V["specific", f], V["shared", f]):.2f}' for f in fams if V['specific', f] and V['shared', f]))

def selftest():
    M = [('A', 'c', 0, 10, 'a1'), ('B', 'c', 20, 30, 'b1'), ('A', 'c', 900000, 900010, 'a2'), ('B', 'c', 900020, 900030, 'b2'), ('C', 'c', 40, 50, 'c1'), ('C', 'd', 0, 10, 'c2')]
    p = near_pairs(M); assert (0, 1) in p and (2, 3) in p and (0, 2) not in p
    assert unit_pairs(M, p, [m[0] for m in M]) == {('A', 'B')}        # A and B meet at two places; C meets them at one
    import tempfile
    with tempfile.NamedTemporaryFile('w', suffix='.paf') as f:           # two tandem copies, a far third, a short hit
        L = lambda ts, te, qs, qe, st='+': '\t'.join(map(str, ['q', 9000, qs, qe, st, 'c', 10**7, ts, te, qe - qs - 10, qe - qs, 60])) + '\n'
        f.write(L(100, 5100, 0, 5000) + L(5200, 9200, 5000, 9000) + L(20000, 25000, 0, 5000) + L(26000, 30000, 5000, 9000) + L(900000, 904000, 5000, 9000) + L(40000, 40500, 0, 500)); f.flush()
        R = rows_of(f.name); assert [(len(h), h[0][0]) for _, _, h in R] == [(2, 100), (2, 20000), (1, 900000)], R
    P_ = lambda n: ['\t'.join(map(str, ['s', 640, 0, n, '+', 'c', 10**7, 0, n, n, n, 60])) + '\n']; assert len(rows_of(P_(600))) == 1 and not rows_of(P_(400))   # row 2160: short query
    sh, iv = cell(R[0][2], '+', [(1000, 2000), (6000, 7000)]); assert sh == 1 and iv == (1100, 7200), (sh, iv)
    assert cell(R[2][2], '+', [(1000, 2000), (6000, 7000)])[0] == 0.5 and half_in((0, 10), (5, 100)) and not half_in((0, 10), (6, 100))
    assert [c[2] for c in pick([(900, 'c', 0, 10000), (800, 'c', 6000, 9000), (700, 'c', 9000, 20000), (950, 'd', 0, 100)])] == [0, 0, 9000]   # the short one inside the first is dropped
    with tempfile.NamedTemporaryFile('w', suffix='.paf') as f:           # a carries a second exon that b and c lack
        f.write(''.join('\t'.join(map(str, [x, 9000, 0, 1500, '+', y, 9000, 0, 1500, 1490, 1500, 60])) + '\n' for x, y in (('a', 'b'), ('a', 'c'), ('b', 'c')))); f.flush()
        K, ng = core_exons({'a': [(0, 1000), (5000, 6000)], 'b': [(0, 1000)], 'c': [(200, 1000)], 'd': [(0, 500)]}, f.name); assert ng == 2 and K == {'a': [(0, 1000)], 'b': [(0, 1000)], 'c': [(200, 1000)], 'd': [(0, 500)]}, K
    G = [(900, 'c', 0, 3000), (800, 'c', 0, 10000), (700, 'c', 20000, 23000), (600, 'c', 0, 30000)]; assert [c[2:4] for c in pick(G, True)] == [(0, 10000), (20000, 23000)] and [c[2:4] for c in pick(G)] == [(0, 3000), (20000, 23000)]   # the longer takes one row's place, not two
    G = [(900, 'c', 0, 3000, 0, 0, 0, 'a'), (850, 'c', 0, 6000, 0, 0, 0, 'd'), (800, 'c', 3000, 6000, 0, 0, 0, 'b')]   # a two-copy candidate between two single copies
    assert [c[2:4] for c in pick(G, True)] == [(0, 6000)] and [c[2:4] for c in pick(G, 'two')] == [(0, 3000), (3000, 6000)] and len(pick(G, 'cap', {'a': 3000, 'd': 3000, 'b': 3000})) == 2 and len(pick(G, 'cap', {'a': 3000, 'd': 6000, 'b': 3000})) == 1
    with tempfile.TemporaryDirectory() as d:                             # seeds s1 = family part (0-2000) + partner part (2000-3000), s2 and s3 = family part; p1-p3 cover only the partner part
        open(d + '/seeds.fa', 'w').write('>s1\nA\n>s2\nA\n>s3\nA\n')
        P = lambda q, ql, qs, qe, t, tl, ts, te: '\t'.join(map(str, [q, ql, qs, qe, '+', t, tl, ts, te, te - ts, te - ts, 60])) + '\n'
        open(d + '/pairs.paf', 'w').write(P('s2', 2000, 0, 2000, 's1', 3000, 0, 2000) + P('s3', 2000, 0, 2000, 's1', 3000, 0, 2000) + P('s2', 2000, 0, 2000, 's3', 2000, 0, 2000) + ''.join(P(f'T|p{i}', 900, 0, 900, 's1', 3000, 2050, 2950) for i in (1, 2, 3))
                                        + P('T|m', 1900, 0, 1900, 's1', 3000, 50, 1950) + P('T|f', 3000, 0, 3000, 's1', 3000, 0, 3000) + P('T|frag', 700, 0, 700, 's1', 3000, 100, 800))
        assert partners(d) == {'T|p1', 'T|p2', 'T|p3'}, partners(d)   # m and the fragment lie on core bases; f covers the seed
    with tempfile.TemporaryDirectory() as d:                             # long holds a and b twice side by side; a and b hold nothing twice
        P = lambda q, ql, qs, qe, t, tl, ts, te: '\t'.join(map(str, [q, ql, qs, qe, '+', t, tl, ts, te, te - ts, te - ts, 60])) + '\n'
        open(d + '/s.paf', 'w').write(''.join(P(m, 1000, 0, 900, 'long', 5000, o, o + 900) for m in 'ab' for o in (0, 2000)) + P('a', 1000, 0, 900, 'b', 1000, 0, 900) + P('long', 5000, 0, 900, 'a', 1000, 0, 900))
        assert multiunit(d + '/s.paf') == {'long'}, multiunit(d + '/s.paf')
    c_ = lambda sc, lo, hi, q: (sc, 'c', lo, hi, '+', 1.0, (lo, hi), q, 1.0)
    C_ = [c_(9, 0, 300, 'T|long'), c_(5, 0, 100, 'T|a'), c_(5, 200, 300, 'T|b'), c_(7, 0, 320, 'U|far'), c_(3, 900, 950, 'T|x'), c_(4, 880, 990, 'U|y'), c_(2, 2000, 2100, 'U|z')]
    O_ = own_rows([c for c in C_ if c[7][0] == 'T']); assert sorted(r[7] for r in O_[0]) == ['T|a', 'T|b', 'T|x'] and O_[1] == {'T|long'} and sorted(r[7] for r in pick(C_, True, None, O_[0])) == ['T|a', 'T|b', 'T|x', 'U|z']   # long model and the other genome's long queries do not join a and b; own x is not replaced by the longer y
    assert tight({'T': {'a': dict(contig='c', tx={'t': [(0, 100)]}), 'b': dict(contig='c', tx={'t': [(5000, 5100)]}), 'c': dict(contig='c', tx={'t': [(900000, 900100)]})}}, {'T': ['a', 'b', 'c']}) and not tight({'T': {'a': dict(contig='c', tx={'t': [(0, 100)]}), 'b': dict(contig='c', tx={'t': [(50000, 50100)]})}}, {'T': ['a', 'b']})
    assert auc([3, 2], [1, 2]) == 0.875 and orf('CCATGAAATTTTAGATGTAA') == 3
    print('blocks_units selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[0] == 'labels': labels(a[1])
    elif a[0] == 'sd': sd(a[1], a[2])
    elif a[0] == 'units': units(a[1], a[2], a[3], a[4], *(int(x) for x in a[5:6]))
    elif a[0] == 'outsiders': outsiders(a[1], a[2])
    elif a[0] == 'unit': unit([(l.rstrip('\n').split('\t') + [''])[:4] for l in open(a[1]) if l.strip() and not l.startswith('#')], a[2].split(','), a[3], *((a[4], a[5].split(',')) if len(a) > 5 else ()))
    elif a[0] == 'unitrows': unitrows([(l.rstrip('\n').split('\t') + [''])[:4] for l in open(a[1]) if l.strip() and not l.startswith('#')], a[2].split(','), a[3], a[4].split('@')[0], [x for x in a[5].split(',') if x != '-'], *a[6:9], own='median' if a[4].endswith('@median') else a[4].endswith('@own'))
    elif a[0] == 'famrows': famrows([(l.rstrip('\n').split('\t') + [''])[:4] for l in open(a[1]) if l.strip() and not l.startswith('#')], a[2].split(','), a[3], a[4].split('@')[0], *(a[5:6] or [None]), core='long' if '@corelong' in a[4] else '@core' in a[4], grow='cap' if '@growcap' in a[4] else 'two' if '@growtwo' in a[4] else 'auto' if '@auto' in a[4] else '@nogrow' not in a[4], **{k: '@plain' not in a[4] or '@' + k in a[4] for k in ('clean', 'units', 'own', 'host', 'mutual')}, support='@support' in a[4], names=a[6] if len(a) > 6 else None)
    elif a[0] == 'surplus': surplus([(l.rstrip('\n').split('\t') + [''])[:4] for l in open(a[1]) if l.strip() and not l.startswith('#')], a[2].split(','), a[3], [x.split('=', 2) for x in a[4:]])
    elif a[0] == 'yoo': yoo_(a[1].split('@')[0], [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(a[2]) if l.strip() and not l.startswith('#')], [x.split('=', 1) for x in a[3:]], blank='@blank' in a[1])
    elif a[0] == 'famgraph': famgraph([(l.rstrip('\n').split('\t') + [''])[:4] for l in open(a[1]) if l.strip() and not l.startswith('#')], a[2].split(','), a[3], a[4], a[5])
    elif a[0] == 'annunits': annunits(a[1].split(','), a[2:])
    elif a[0] == 'age': age_(a[1], [x.split('=', 1) for x in a[2].split(',')])

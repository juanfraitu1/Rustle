#!/usr/bin/env python3
"""Row 2107: duplicated blocks, duplication units and block age from the `families` stage's own all-against-all.

    blocks_units.py labels PREFIX > PREFIX.fam.blocks.tsv           (PREFIX.fam.loci.gated.paf, PREFIX.fam.copies.tsv)
    blocks_units.py sd     BLOCKS.tsv SEDEF.bed                     part 1, B1
    blocks_units.py units  PREFIX AGE TAG OUT.tsv [SHUFFLES]        part 2, U1 + U2 (AGE = copy_age.py output)
    blocks_units.py outsiders FOUND.tsv AGE                         part 2, U3 (FOUND.tsv = graph_places.py score)
    blocks_units.py unit   SPECIES.tsv AGE[,AGE2] OUT_DIR [ANCHOR PARTNER[,PARTNER]]   one graph per unit + per-copy table (graph env, minimap2, samtools)
    blocks_units.py annunits AGE[,AGE2] FAM+FAM[+FAM]:TAG+TAG ...    row 2108: units on annotated members, expected calls
    blocks_units.py age    AGE TAG=BLOCKS.tsv[,TAG=...]             part 4, A1
    blocks_units.py --selftest
Definitions: docs/PREREG_blocks_units_2026-12-04.md."""
import sys, os, re, bisect, pickle, random, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_places import Index, gene_index, fasta_names
IDENT, MINALN, NEAR, TANDEM, UNITGAP = 0.90, 1000, 50000, 200000, 200000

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
    elif a[0] == 'annunits': annunits(a[1].split(','), a[2:])
    elif a[0] == 'age': age_(a[1], [x.split('=', 1) for x in a[2].split(',')])

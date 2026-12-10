#!/usr/bin/env python3
"""Row 2310: annotated reading frames under today's link rule on samples rows 2301 / 2302 did not use
(docs/PREREG_frames_confirm_2026-12-10.md). A measure; the pipeline is run as it is, nothing is edited.

    frames_confirm.py why PROTEINS.gtf BASE.hits.tsv CAND.hits.tsv BASE_PF CAND_PF [scorer flags: --species ... --annotation ... --ids ...]
    frames_confirm.py verdict TABLE.tsv CANDIDATE [BASE=iso]     (TABLE.tsv: sample arm truth hit unrelated largest short_units)
    frames_confirm.py --selftest

why: every truth pair gained by the candidate gets a cause, every lost pair the place where it breaks (rules below)."""
import sys, os, csv, collections
IDENT, COVER, SHORT = 50.0, 0.35, 100

def gained_cause(a, b):                                         # a, b: per gene (base proteins, candidate proteins), each a set of (transcript, amino acids)
    for base, cand in (a, b):
        if not base: return f'protein under {SHORT} amino acids' if cand and max(n for _, n in cand) < SHORT else 'no protein before, annotated protein of 100 or more'
    if a[0] != a[1] or b[0] != b[1]: return "another frame than the open frame (includes a neighbour's)"
    return 'other: same proteins'

def lost_where(a, b, passes):                                   # passes: does any pair of the candidate's proteins of the two genes pass the link rule
    if not a[1] or not b[1]: return 'frame: a gene has no protein in the candidate'
    if passes or (a[0] == a[1] and b[0] == b[1]): return 'clustering: linked or same proteins, apart after MCL'
    return "link: the candidate's proteins do not pass the link rule"

def bars(R, cand, base='iso'):                                  # R: {sample: {arm: (truth, hit, unrelated, largest, short units)}}
    up = low = p2 = p3 = 0; lines = ['sample\trecall open frames > candidate\tunrelated\tlargest family\tprotein units under 100 amino acids']
    for s in sorted(R):
        u, c = R[s][base], R[s][cand]; d = c[1] / c[0] - u[1] / u[0]; up += d >= 0.010 - 1e-9; low += d < -1e-9; p2 += c[2] > 1.10 * u[2]; p3 += c[3] > 1.10 * u[3]
        lines.append(f'{s}\t{u[1] / u[0]:.3f} > {c[1] / c[0]:.3f}\t{u[2]} > {c[2]}\t{u[3]} > {c[3]}\t{u[4]} > {c[4]}')
    n = len(R); res = dict(P1=n >= 4 and 3 * up >= 2 * n and not low, P2=not p2, P3=not p3); ok = lambda k: 'HOLDS' if res[k] else 'FAILS'
    return res, lines + [f'P1 recall +0.010 on {up} of {n} samples (two thirds needed), lower on {low}: {ok("P1")}' + (' (fewer than four samples: not measurable)' if n < 4 else ''),
                         f'P2 unrelated false pairs above 1.10 x on {p2}: {ok("P2")}', f'P3 largest family above 1.10 x on {p3}: {ok("P3")}']

def verdict(path, cand, base='iso'):
    R = collections.defaultdict(dict)
    for f in csv.reader(open(path), delimiter='\t'): R[f[0]][f[1]] = tuple(int(x) for x in f[2:7])
    print('\n'.join(bars({s: v for s, v in R.items() if base in v and cand in v}, cand, base)[1]))

def why(gtf, bh, ch, bpf, cpf, flags):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ceiling as C, famtruth as F
    opt = lambda k, d=None: flags[flags.index(k) + 1] if k in flags else d
    G = F.genes_from_argv(flags, opt('--species', 'human')); idx = F.exon_index(G); T = C.read_gtf(gtf)
    tg = {t: F.map_copy(idx, c, s if s in '+-' else '+', sorted((a - 1, b) for a, b in ex)) for t, (c, s, ex, _) in T.items()}
    hits = lambda p: {tuple(sorted(l.split('\t')[:2])): '-'.join(l.rstrip('\n').split('\t')[2:4]) for l in open(p) if l.strip()}
    B, A = hits(bh), hits(ch)
    def arm(pf):
        unit = dict(l.rstrip('\n').split('\t')[:2] for l in open(pf + '.units.tsv')); rep = {}
        for r in csv.DictReader(open(pf + '.all.tsv'), delimiter='\t'): rep[r['unit']] = (r['transcript'], int(r['protein_aa']))
        gp = collections.defaultdict(set)
        for t, g in tg.items():
            if g and unit.get(t) in rep: gp[g].add(rep[unit[t]])
        return gp
    gb, gc = arm(bpf), arm(cpf); lost = [k for k in B if k not in A]; new = [k for k in A if k not in B]
    need = {t for k in lost for g in k for t, _ in gc[g]}; ok = set()
    for l in open(cpf + '.sw.tsv'):
        f = l.split('\t')
        if f[0] in need and f[1] in need and float(f[2]) >= IDENT and int(f[3]) >= COVER * max(int(f[4]), int(f[5])): ok.add((f[0], f[1]))
    pas = lambda k: any((x, y) in ok or (y, x) in ok for x, _ in gc[k[0]] for y, _ in gc[k[1]])
    cg = collections.Counter(gained_cause(*((gb[g], gc[g]) for g in k)) for k in new); cl = collections.Counter(); ex = collections.defaultdict(list)
    for k in lost: w = lost_where(*((gb[g], gc[g]) for g in k), pas(k)); cl[w] += 1; ex[w].append(B[k])
    print(f'truth pairs found {len(B)} > {len(A)}; gained {len(new)}, lost {len(lost)}')
    for k, v in cg.most_common(): print(f'gained\t{v}\t{k}')
    for k, v in cl.most_common(): print(f'lost\t{v}\t{k}\t' + ', '.join(ex[k][:6]))

def selftest():
    P = lambda *x: set(x)
    assert gained_cause((P(), P(('t', 80))), (P(('u', 300)), P(('u', 300)))) == 'protein under 100 amino acids'
    assert gained_cause((P(), P(('t', 180))), (P(('u', 300)), P(('u', 300)))).startswith('no protein before')
    assert gained_cause((P(('t', 120)), P(('t', 310))), (P(('u', 300)), P(('u', 300)))).startswith('another frame')
    assert gained_cause((P(('t', 120)), P(('t', 120))), (P(('u', 300)), P(('u', 300)))) == 'other: same proteins'
    assert lost_where((P(('t', 120)), P()), (P(('u', 3)), P(('u', 3))), False).startswith('frame')
    assert lost_where((P(('t', 120)), P(('t', 90))), (P(('u', 3)), P(('u', 3))), False).startswith('link')
    assert lost_where((P(('t', 120)), P(('t', 90))), (P(('u', 3)), P(('u', 3))), True).startswith('clustering')
    assert lost_where((P(('t', 120)), P(('t', 120))), (P(('u', 3)), P(('u', 3))), False).startswith('clustering')
    R = {s: {'iso': (100, 80, 1000, 50, 0), 'c': (100, 82, 1050, 52, 9)} for s in 'abcdef'}; R['f']['c'] = (100, 80, 1000, 50, 9)
    assert bars(R, 'c')[0] == dict(P1=True, P2=True, P3=True)                 # 5 of 6 up, none lower
    R['e']['c'] = (100, 80, 1200, 60, 9); R['f']['c'] = (100, 79, 1000, 50, 9); assert bars(R, 'c')[0] == dict(P1=False, P2=False, P3=False)
    assert bars({s: R[s] for s in 'abc'}, 'c')[0]['P1'] is False              # fewer than four samples
    print('frames_confirm selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[:1] == ['why'] and len(a) >= 6: why(*a[1:6], a[6:])
    elif a[:1] == ['verdict'] and len(a) in (3, 4): verdict(*a[1:])
    else: sys.exit(__doc__)

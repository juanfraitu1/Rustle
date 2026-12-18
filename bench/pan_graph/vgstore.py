#!/usr/bin/env python3
"""vgstore: one variation graph per question that every module reads, with the provenance of every base.

Every sequence added to the store is a path named `GROUP#NAME` (PanSN-like). GROUP says where the sequence comes from:
REF (the reference genome), HAP1 / HAP2 (haplotypes), INJ (a sequence injected to test a call), TX (transcripts), J
(junction ties, see below; never counted as provenance). The store keeps, per node, the set of paths through it
(DIR/nodes.tsv), so any module can ask: which bases of a read are carried by REF, by one injected path only, by one
haplotype only? Errors are never in the graph: they stay in the read alignments.

    vgstore.py build DIR GROUP=FASTA [GROUP=FASTA ...] [--junctions TSV] [--threads N]  -> DIR/graph.gfa, DIR/nodes.tsv
    vgstore.py align DIR READS.fa [--threads N]                                         -> DIR/reads.gaf (GraphAligner)
    vgstore.py private DIR [GAF]                                                        -> per read: aligned bp, bp only INJ / only REF carry
    vgstore.py --selftest

--junctions TSV (path name, intron start0, intron end, per line): every intron becomes an edge of the graph through a
short path `J#name:k` (20 bases before + 20 after it, tied exactly), as psv_colors.write_whole does (row 2266), so a
spliced read can be aligned with GraphAligner, which does not splice.
Graph = minimap2 -x asm20 all against all, best record per ordered pair, seqwish (psv_colors.build)."""
import sys, os, re, collections, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psv_colors

JF = 20

def read_fa(p):
    out, n = {}, None
    for l in open(p):
        if l[0] == '>': n = l[1:].split()[0]; out[n] = []
        else: out[n].append(l.strip())
    return {k: ''.join(v).upper() for k, v in out.items()}

def build(d, groups, junctions=None, threads='8'):
    """groups [(GROUP, FASTA)] -> DIR/graph.gfa + DIR/nodes.tsv; a sequence keeps its name behind `GROUP#`"""
    os.makedirs(d, exist_ok=True); seqs = {}
    for g, fa in groups:
        for n, s in read_fa(fa).items(): seqs[f'{g}#{n}'] = s
    with open(f'{d}/seqs.fa', 'w') as w: w.write(''.join(f'>{n}\n{s}\n' for n, s in seqs.items()))
    ties, extra = [], {}
    if junctions:
        k = collections.Counter()
        for l in open(junctions):
            p, x, y = l.split('\t')[:3]; x, y = int(x), int(y); s = seqs.get(p)
            if s is None or not 0 < x < y < len(s): continue
            lf, rt = s[max(0, x - JF):x], s[y:y + JF]; n = f'J#{p.split("#", 1)[1]}:{k[p]}'; k[p] += 1; T = len(lf) + len(rt); extra[n] = lf + rt
            ties.append(f'{n}\t{T}\t0\t{len(lf)}\t+\t{p}\t{len(s)}\t{x - len(lf)}\t{x}\t{len(lf)}\t{len(lf)}\t60\tcg:Z:{len(lf)}=')
            ties.append(f'{n}\t{T}\t{len(lf)}\t{T}\t+\t{p}\t{len(s)}\t{y}\t{y + len(rt)}\t{len(rt)}\t{len(rt)}\t60\tcg:Z:{len(rt)}=')
    with open(f'{d}/all.fa', 'w') as w: w.write(''.join(f'>{n}\n{s}\n' for n, s in list(seqs.items()) + list(extra.items())))
    g = psv_colors.build(f'{d}/seqs.fa', d, threads, tie=(f'{d}/all.fa', ties))
    seq, P = psv_colors.gfa(g); on = collections.defaultdict(set)
    for p, w in P.items():
        if not p.startswith('J#'):
            for n, _ in w: on[n].add(p)
    with open(f'{d}/nodes.tsv', 'w') as w:
        for n in seq: w.write(f'{n}\t{len(seq[n])}\t{",".join(sorted(on[n]))}\n')
    return g

def nodes(d):                                                   # -> {node: (length, frozenset of paths)}
    return {f[0]: (int(f[1]), frozenset(f[2].split(',')) if f[2] else frozenset()) for f in (l.rstrip('\n').split('\t') for l in open(f'{d}/nodes.tsv'))}

def align(d, reads, threads='8'):
    return psv_colors.align(f'{d}/graph.gfa', reads, f'{d}/reads.gaf', threads)

def best_records(gaf):                                          # -> {read: (path string, path length, path start, path end, read length)} by most matches
    best = {}
    for l in open(gaf):
        f = l.split('\t')
        if l[0] == '@' or f[5] == '*': continue
        if f[0] not in best or int(f[9]) > best[f[0]][0]: best[f[0]] = (int(f[9]), f[5], int(f[6]), int(f[7]), int(f[8]), int(f[1]))
    return {q: v[1:] for q, v in best.items()}

def covered(path, pstart, pend, N):
    """-> [(node, bases of it inside the alignment)] walking the GAF path; shortcut: counts node bases between the path
    start and end, not matched bases (a deletion in the read counts as covered); fine for provenance, not for identity"""
    out, t = [], 0
    for o, n in re.findall(r'([<>])([^<>]+)', path):
        L = N[n][0]; a, b = max(t, pstart), min(t + L, pend)
        if b > a: out.append((n, b - a))
        t += L
    return out

def provenance(d, gaf=None):
    """-> {read: {'aligned': bp, 'ref': bp on nodes a REF path carries, 'inj': {INJ path: bp only INJ paths carry, by the
    one INJ path with most of them}, 'inj_only': bp on nodes no REF path carries}}"""
    N = nodes(d); out = {}
    for q, (path, plen, ps, pe, qlen) in best_records(gaf or f'{d}/reads.gaf').items():
        c = covered(path, ps, pe, N); r = {'aligned': sum(b for _, b in c), 'ref': 0, 'inj_only': 0, 'inj': collections.Counter(), 'qlen': qlen}
        for n, b in c:
            ps_ = N[n][1]
            if any(p.startswith('REF#') for p in ps_): r['ref'] += b
            elif ps_ and all(p.startswith('INJ#') for p in ps_):
                r['inj_only'] += b
                for p in ps_: r['inj'][p] += b
        out[q] = r
    return out

def path_private_mask(d, path):
    """-> list of booleans along PATH: True where the base sits on a node no REF path carries (the injected sequence's own
    part); lets a linear alignment to the same sequence use the graph's provenance"""
    N = nodes(d); _, P = psv_colors.gfa(f'{d}/graph.gfa'); m = []
    w = P[path]
    for n, _ in w: m.extend([not any(p.startswith('REF#') for p in N[n][1])] * N[n][0])
    return m

def selftest():
    import random
    random.seed(7); R = ''.join(random.choice('ACGT') for _ in range(3000)); ins = ''.join(random.choice('ACGT') for _ in range(150))
    I = R[:1500] + ins + R[1500:2500] + R[2500:2600].replace('A', 'C') + R[2600:]
    with tempfile.TemporaryDirectory() as t:
        open(f'{t}/r.fa', 'w').write(f'>c1\n{R}\n'); open(f'{t}/i.fa', 'w').write(f'>u1\n{I}\n')
        build(f'{t}/g', [('REF', f'{t}/r.fa'), ('INJ', f'{t}/i.fa')], threads='2')
        N = nodes(f'{t}/g'); priv = sum(L for L, ps in N.values() if ps == {'INJ#u1'}); shared = sum(L for L, ps in N.values() if ps == {'INJ#u1', 'REF#c1'})
        seq, P = psv_colors.gfa(f'{t}/g/graph.gfa')
        spell = lambda w: ''.join(seq[n] if o == '+' else seq[n].translate(psv_colors.COMP)[::-1] for n, o in w)
        assert spell(P['REF#c1']) == R and spell(P['INJ#u1']) == I, 'paths must spell their input'
        m = path_private_mask(f'{t}/g', 'INJ#u1'); assert len(m) == len(I) and sum(m) == priv
        assert 150 <= priv <= 150 + 30, priv                     # the insertion + the A->C changes of the 100 bases
        assert shared >= len(R) - 200, shared
    print(f'vgstore selftest ok (private {priv}, shared {shared})')

def main(a):
    if not a or a[0] == '--selftest': return selftest()
    th = '8'
    if '--threads' in a: i = a.index('--threads'); th = a[i + 1]; del a[i:i + 2]
    if a[0] == 'build':
        j = None
        if '--junctions' in a: i = a.index('--junctions'); j = a[i + 1]; del a[i:i + 2]
        build(a[1], [tuple(x.split('=', 1)) for x in a[2:]], j, th)
    elif a[0] == 'align': align(a[1], a[2], th)
    elif a[0] == 'private':
        for q, r in provenance(a[1], a[2] if len(a) > 2 else None).items():
            top = r['inj'].most_common(1)
            print(f"{q}\t{r['qlen']}\t{r['aligned']}\t{r['ref']}\t{r['inj_only']}\t{top[0][0] if top else '.'}\t{top[0][1] if top else 0}")
    else: sys.exit(__doc__)

if __name__ == '__main__':
    main(sys.argv[1:])

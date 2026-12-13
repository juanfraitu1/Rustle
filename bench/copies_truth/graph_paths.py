#!/usr/bin/env python3
"""Would a splice-graph path builder, or clipped read ends, give the annotated chains the assembly lacks? (register 2006)

    graph_paths.py ANNOTATION.gtf BAM ASSEMBLY.gtf MISSED.tsv GENOME.fa [--threads N]

MISSED.tsv = the table of missed_evidence.py (register 2005). Primary alignments only; a read has no strand here.
Arm G: nodes = introns, edge i -> j when >= E reads have j directly after i; a path runs from an intron that is first in
>= E reads to one that is last in >= E reads; T = every three consecutive introns of a path are in one read. NEW = paths
that are no read's whole chain and not in the assembly. At most CAP paths per start (a start above it gives none).
Arm C: `part` chains whose missing introns are at an end: reads ending within 2 bp of the splice site next to the first
missing intron with a soft clip >= 8 whose bases match the annotated neighbouring exon (<= 1 mismatch in up to 20)."""
import sys, os, collections, multiprocessing
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import thin_isoforms as T
CAP = 500; ARMS = [(e, t) for e in (1, 2, 5) for t in (0, 1)]
G = {}

def paths(starts, succ, ends, tc, triple, cap=CAP):
    out = []; exploded = 0
    for s in starts:
        got = []; stack = [(s,)]; ok = True
        while stack:
            p = stack.pop()
            if p[-1] in ends: got.append(p)
            if len(got) > cap or len(stack) > 20 * cap: ok = False; break
            for j in succ.get(p[-1], ()):
                if not triple or len(p) < 2 or (p[-2], p[-1], j) in tc: stack.append(p + (j,))
        if ok: out += got
        else: exploded += 1
    return out, exploded

def scan(contig):
    import pysam
    ann = G['ann'].get(contig, set()); asm = G['asm'].get(contig, set()); cls = G['cls'].get(contig, {})
    rc = collections.Counter(); pc = collections.Counter(); tc = set(); first = collections.Counter(); last = collections.Counter(); ip = collections.Counter()
    clipped = []  # (pos, side, clip bases next to the junction); side L = the read starts here
    for r in pysam.AlignmentFile(G['bam']).fetch(contig):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or 'N' not in r.cigarstring: continue
        ch = []; p = r.reference_start; ct = r.cigartuples
        for o, k in ct:
            if o == 3: ch.append((p, p + k))
            if o in (0, 2, 3, 7, 8): p += k
        ch = tuple(ch); rc[ch] += 1; first[ch[0]] += 1; last[ch[-1]] += 1
        for i in ch: ip[i] += 1
        for a, b in zip(ch, ch[1:]): pc[(a, b)] += 1
        for t in zip(ch, ch[1:], ch[2:]): tc.add(t)
        q = r.query_sequence
        if q and ct[0][0] == 4 and ct[0][1] >= 8: clipped.append((r.reference_start, 'L', q[max(0, ct[0][1] - 20):ct[0][1]]))
        if q and ct[-1][0] == 4 and ct[-1][1] >= 8: clipped.append((p, 'R', q[len(q) - ct[-1][1]:][:20]))
    out = collections.Counter()
    for n in (1, 2):
        s = [c for c, v in rc.items() if v == n]; out[('reads', n, 'chains')] = len(s); out[('reads', n, 'annotated')] = sum(c in ann for c in s)
    for e, t in ARMS:
        succ = collections.defaultdict(list)
        for (a, b), v in pc.items():
            if v >= e: succ[a].append(b)
        ps, ex = paths([i for i, v in first.items() if v >= e], succ, {i for i, v in last.items() if v >= e}, tc, t)
        new = {p for p in ps if p not in rc and p not in asm}; out[(e, t, 'exploded')] = ex; out[(e, t, 'new')] = len(new)
        for p in new:
            if p in ann: out[(e, t, 'annotated')] += 1; out[(e, t, 'class', cls.get(p, 'other'))] += 1
    # arm C
    fa = pysam.FastaFile(G['fa']); need = collections.defaultdict(list)  # (pos, side) -> [(chain, expected bases)]
    def ok(a, b): return len(a) >= 8 and sum(x != y for x, y in zip(a, b)) <= 1
    ends = {}
    for ch, k in cls.items():
        if k != 'part': continue
        sup = [ip[i] > 0 for i in ch]
        if not any(sup): continue
        a = sup.index(True); b = len(sup) - 1 - sup[::-1].index(True)
        if not all(sup[a:b + 1]) or (a == 0 and b == len(sup) - 1): continue  # internal gap, or missing only in secondaries
        ends[ch] = 'L' * (a > 0) + 'R' * (b < len(sup) - 1)
        if a > 0: need[(ch[a - 1][1], 'L')].append((ch, ch[a - 1][0]))
        if b < len(sup) - 1: need[(ch[b + 1][0], 'R')].append((ch, ch[b + 1][1]))
    hit = collections.Counter()
    for pos, side, clip in clipped:
        for d in range(-2, 3):
            for ch, far in need.get((pos + d, side), ()):
                exp = fa.fetch(contig, max(0, far - len(clip)), far) if side == 'L' else fa.fetch(contig, far, far + len(clip))
                if len(exp) == len(clip) and ok(clip.upper(), exp.upper()): hit[(ch, side)] += 1
    for ch, sides in ends.items():
        out[('clip', 'chains')] += 1; m = min(hit[(ch, x)] for x in sides)
        if m >= 1: out[('clip', 'ge1')] += 1
        if m >= 2: out[('clip', 'ge2')] += 1
    return out

def main(argv):
    thr = 24
    if '--threads' in argv: k = argv.index('--threads'); thr = int(argv[k + 1]); del argv[k:k + 2]
    gtf, bam, asm_p, missed, fa = argv[:5]
    import pysam
    ann = collections.defaultdict(set); asm = collections.defaultdict(set); cls = collections.defaultdict(dict); tot = collections.Counter()
    for c, s, ch in T.chains_gtf(gtf): ann[c].add(ch)
    for c, s, ch in T.chains_gtf(asm_p): asm[c].add(ch)
    for l in list(open(missed))[1:]:
        f = l.rstrip('\n').split('\t'); cls[f[0]][tuple(tuple(map(int, x.split('-'))) for x in f[-1].split(','))] = f[4]; tot[f[4]] += 1
    G.update(ann=ann, asm=asm, cls=cls, bam=bam, fa=fa)
    with multiprocessing.get_context('fork').Pool(thr) as pool: res = pool.map(scan, list(pysam.AlignmentFile(bam).references), chunksize=1)
    C = collections.Counter()
    for r in res: C.update(r)
    for n in (1, 2): print(f'read chains with exactly {n} primary read(s): {C[("reads", n, "chains")]}, annotated {C[("reads", n, "annotated")] / max(1, C[("reads", n, "chains")]):.3f}')
    K = ['recombine', 'stitch_intron', 'stitch_exon', 'exact', 'near', 'part', 'none', 'other']
    print('E\tT\tnew paths\tannotated\tprecision\tstarts over the cap\t' + '\t'.join(f'{k} ({tot[k]})' for k in K))
    for e, t in ARMS: print(e, t, C[(e, t, 'new')], C[(e, t, 'annotated')], f'{C[(e, t, "annotated")] / max(1, C[(e, t, "new")]):.3f}', C[(e, t, 'exploded')], *[C[(e, t, 'class', k)] for k in K], sep='\t')
    n = C[('clip', 'chains')]; print(f'arm C: part chains missing introns only at an end {n}; a matching clipped read at every missing end: >= 1 read {C[("clip", "ge1")]} ({C[("clip", "ge1")] / max(1, n):.3f}), >= 2 reads {C[("clip", "ge2")]} ({C[("clip", "ge2")] / max(1, n):.3f})')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        a, b, c, d = (1, 2), (3, 4), (5, 6), (7, 8); succ = {a: [b], b: [c, d]}
        assert sorted(paths([a], succ, {c, d}, set(), 0)[0]) == [(a, b, c), (a, b, d)] and paths([a], succ, {c, d}, {(a, b, c)}, 1)[0] == [(a, b, c)]
        assert paths([a], succ, {c, d}, set(), 0, cap=1) == ([], 1); print('graph_paths selftest ok')
    else: main(sys.argv[1:])

#!/usr/bin/env python3
"""sim.py BAM FASTA REF.gtf[.gz] N OUTDIR [PROCS] [CONTIG_PREFIX] | --selftest     see PREREG.md
OUTDIR/reads.fq (names tROW.K = K-th read of row ROW of truth.tsv, nCLASS.K = noise), truth.tsv (columns of row 2607 + kind), truth.gtf (planted transcripts), ref.gtf (annotation + novel), counts.tsv, classes.tsv"""
import sys, os, re, gzip, bisect, collections, subprocess, multiprocessing as mp
import numpy as np
CIG = re.compile(r'(\d+)([MIDNSHP=X])'); TS = re.compile(r'\tts:A:([+-])'); COMP = str.maketrans('ACGTN', 'TGCAN'); CANON = {'GTAG', 'GCAG', 'ATAC'}; SEED = 2628; NEAR = 10

def gtf(path):
    T = {}
    for l in (gzip.open if path.endswith('.gz') else open)(path, 'rt'):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]+)"', f[8])[1]; g = re.search(r'gene_id "([^"]+)"', f[8]); T.setdefault(t, [f[0], f[6], g[1] if g else t, []])[3].append((int(f[3]) - 1, int(f[4])))
    for v in T.values(): v[3].sort()
    return T
def chain(ex): return tuple((a[1], b[0]) for a, b in zip(ex, ex[1:]) if b[0] > a[1])
def key(c, s, ch): return f'{c}{s}' + ','.join(f'{a}-{b}' for a, b in ch)
def errors(q, rate, split, r):
    """substitutions, insertions, deletions of one base at `rate` per base; an indel falls in a homopolymer run of length L with weight L (up to 5)"""
    a = np.frombuffer(q.encode(), np.uint8); n = len(a); same = np.zeros(n); run = 1
    for i in range(1, n):
        run = run + 1 if a[i] == a[i - 1] else 1; same[i] = min(run, 5) - 1
    x, ins, dl = split; w = 1 + same; w = w / w.mean(); u = r.random(n); ps = rate * x; pi = rate * ins * w; pd = rate * dl * w; o = []; p = 0
    for i in np.flatnonzero(u < ps + pi + pd):
        o.append(q[p:i]); p = i + 1
        if u[i] < ps: o.append([y for y in 'ACGT' if y != q[i]][r.integers(3)])
        elif u[i] < ps + pi[i]: o.append(q[i] + (q[i] if same[i] else 'ACGT'[r.integers(4)]))
    return ''.join(o) + q[p:]

def scan(a):
    """one contig -> planted molecules [(label, blocks, strand, rate)], transcripts used"""
    c, bam, fa, ref, p_keep, per_m, seed = a; r = np.random.default_rng(seed); cnt = collections.Counter(); S = []; iv = collections.Counter(); ev = [0, 0, 0]
    p = subprocess.Popen(['samtools', 'view', '-F', '0x904', bam, c], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for l in p.stdout:
        f = l.split('\t', 6); fl, pos = int(f[1]), int(f[3]) - 1; q = s = pos; ch = []; e = [0, 0, 0]; al = 0
        for n, o in CIG.findall(f[5]):
            n = int(n)
            if o == 'N': ch.append((q, q + n)); q += n
            elif o in 'M=X': q += n; al += n; e[0] += n * (o == 'X')
            elif o == 'D': q += n; e[2] += 1
            elif o == 'I': e[1] += 1
        t = TS.search(l); st = '-' if bool(fl & 16) != bool(t and t[1] == '-') else '+'; ch = tuple(ch); keep = r.random() < p_keep
        if ch: cnt[st, ch] += 1; iv.update((st, x) for x in ch)
        if keep: S.append((st, pos, q, ch, min(.15, sum(e) / max(al, 1)))); ev = [x + y for x, y in zip(ev, e)]
    if p.wait(): raise SystemExit(f'samtools view failed on {c}')
    seq = subprocess.run(['samtools', 'faidx', fa, c], capture_output=True, text=True, check=True).stdout.split('\n', 1)[1].replace('\n', '').upper()
    known, by, mono, genes = {}, collections.defaultdict(set), {}, collections.defaultdict(list)
    for t, v in ref.items(): genes[v[2]].append(t)
    for t, v in sorted(ref.items(), key=lambda x: (-sum(b - a for a, b in x[1][3]), x[0])):
        ch = chain(v[3])
        if ch: known.setdefault((v[1], ch), t)
        elif all(not chain(ref[u][3]) for u in genes[v[2]]): mono.setdefault(v[2], t)
    ki = {(s, x) for s, ch in known for x in ch}; left = {s: sorted(x for t, x in ki if t == s) for s in '+-'}
    def snap(st, x):
        if (st, x) in ki: return x
        L = left[st]; i = bisect.bisect_left(L, (x[0] - NEAR, 0)); best = None
        while i < len(L) and L[i][0] <= x[0] + NEAR:
            y = L[i]; i += 1
            if abs(y[1] - x[1]) <= NEAR and iv[st, y] >= 10 * iv[st, x] and (best is None or iv[st, y] > iv[st, best]): best = y
        return best or x
    memo = {}
    def fixed(st, ch):
        k = (st, ch)
        if k not in memo: memo[k] = tuple(snap(st, x) for x in ch)
        return memo[k]
    full = collections.Counter()
    for (st, ch), n in cnt.items(): full[st, fixed(st, ch)] += n
    def canon(st, ch):
        for a0, b0 in ch:
            m = seq[a0:a0 + 2] + seq[b0 - 2:b0]
            if (m if st == '+' else m.translate(COMP)[::-1]) not in CANON: return False
        return True
    novel = {k: f'novel.{c}.{i}' for i, k in enumerate(sorted(k for k, n in full.items() if n >= max(5, per_m) and k not in known and canon(*k)))}
    TX = {**known, **novel}
    # a novel chain that is a run of an annotated one is a cut read, not an isoform
    for k, t in TX.items():
        for x in k[1]: by[k[0], x].add(k)
    def holders(st, ch):
        h = set.intersection(*(by.get((st, x), set()) for x in ch)); o = []
        for k in h:
            j = k[1].index(ch[0])
            if len(k[1]) > len(ch) and k[1][j:j + len(ch)] == ch: o.append(k)
        return o
    for k in [k for k in novel if any(h in known for h in holders(*k))]:
        for x in k[1]: by[k[0], x].discard(k)
        del TX[k], novel[k]
    ends = collections.defaultdict(list)
    for st, a0, b0, ch, _ in S:
        if ch and (st, fixed(st, ch)) in novel: ends[st, fixed(st, ch)].append((a0, b0))
    P = {t: ref[t][1:3] + [ref[t][3]] for t in [*known.values(), *mono.values()]}
    for (st, ch), t in novel.items():
        if (st, ch) not in ends: continue
        E = ends[st, ch]; a0, b0 = min(x[0] for x in E), max(x[1] for x in E); g = next((ref[known[h]][2] for x in ch for h in by[st, x] if h in known), f'novelgene.{c}.{t.rsplit(".", 1)[1]}')
        b = [a0, *(y for x in ch for y in x), b0]; P[t] = [st, g, list(zip(b[::2], b[1::2]))]
    M = sorted((ref[t][3][0][0], ref[t][3][-1][1], t) for t in mono.values()); MS = [m[0] for m in M]
    X = sorted((a0, b0, k) for k, t in TX.items() if t in P for a0, b0 in P[t][2]); XS = [x[0] for x in X]; wide = max((x[1] - x[0] for x in X), default=0)
    def draw(H):
        w = np.array([full.get(k, 0) for k in H], float)
        return H[int(r.choice(len(H), p=w / w.sum()))] if w.sum() else min(H, key=lambda k: (-len(k[1]), TX[k]))      # no isoform has a whole read: always the same one
    out = []; rare2 = set()
    for st, a0, b0, ch, rate in S:
        ch = fixed(st, ch)
        b = [a0, *(y for x in ch for y in x), b0]; bl = list(zip(b[::2], b[1::2]))
        if any(y <= x for x, y in bl): continue                                            # a snapped junction swallowed a short end
        if ch:
            k = (st, ch)
            if k in TX: lab = TX[k]
            else:
                H = sorted(holders(st, ch)); H = [h for h in H if TX[h] in P]
                lab = TX[draw(H)] if H else 'nrare' if canon(st, ch) else 'nnoncanonical'
                if lab == 'nrare' and full[k] >= 2: rare2.add(key(c, st, ch))
        else:
            i = bisect.bisect_right(MS, b0); L = b0 - a0; best = None
            for x, y, t in M[max(0, i - 40):i]:
                o = min(y, b0) - max(x, a0)
                if (o >= .8 * L and o >= .5 * (y - x) or o >= .8 * (y - x) and o >= .5 * L) and (best is None or o > best[0]): best = (o, t)
            if best: lab = best[1]; st = ref[lab][1]
            else:
                H = sorted({x[2] for x in X[bisect.bisect_left(XS, a0 - wide):bisect.bisect_right(XS, b0)] if min(x[1], b0) - max(x[0], a0) >= .9 * L})
                if H: k = draw(H); lab = TX[k]; st = k[0]
                else: lab = 'nunspliced'
        s = ''.join(seq[x:y] for x, y in bl); s = re.sub('[^ACGT]', 'A', s); out.append((lab, s[::-1].translate(COMP) if st == '-' else s, rate))
    return c, out, {t: P[t] for t in {o[0] for o in out} if t in P}, {t: P[t] for t in novel.values() if t in P}, ev, rare2

def write(a):
    out, split, i, tmp = a; r = np.random.default_rng((SEED, i)); 
    with open(tmp, 'w') as w:
        for name, s, rate in out:
            x = errors(s, rate, split, r)
            if len(x) >= 50: w.write(f'@{name}\n{x}\n+\n{"I" * len(x)}\n')
def exons(o, t, c, st, g, ex): o.write(''.join(f'{c}\tsim\texon\t{x + 1}\t{y}\t.\t{st}\t.\tgene_id "{g}"; transcript_id "{t}";\n' for x, y in ex))

def main(bam, fa, rf, N, d, procs, pre):
    os.makedirs(d, exist_ok=True); T = gtf(rf); R = collections.defaultdict(dict); [R[v[0]].__setitem__(t, v) for t, v in T.items()]
    cs = [l.split('\t') for l in subprocess.run(['samtools', 'idxstats', bam], capture_output=True, text=True, check=True).stdout.splitlines()]; cs = [c for c, _, m, _ in sorted(cs, key=lambda x: -int(x[2])) if int(m) and c.startswith(pre)]
    tot = sum(int(x) for x in subprocess.run(['samtools', 'view', '-c', '-F', '0x904', '-@', '16', bam], capture_output=True, text=True, check=True).stdout.split())
    with mp.Pool(procs, maxtasksperchild=1) as P: got = list(P.imap_unordered(scan, [(c, bam, fa, R.get(c, {}), min(1, N / tot), tot / 1e6, (SEED, i)) for i, c in enumerate(cs)], 1))
    got.sort(key=lambda g: g[0]); ev = np.array([g[4] for g in got], float).sum(0); split = ev / ev.sum(); n = collections.Counter(o[0] for g in got for o in g[1]); info = {}; [info.update({t: (g[0], *v) for t, v in g[2].items()}) for g in got]
    order = sorted(info); row = {t: i for i, t in enumerate(order)}; k = collections.Counter(); J = []
    for g in got:
        L = []
        for lab, s, rate in g[1]: L.append((f't{row[lab]}.{k[lab]}' if lab in row else f'{lab}.{k[lab]}', s, rate)); k[lab] += 1
        J += [L[i:i + 20000] for i in range(0, len(L), 20000)]
    with mp.Pool(procs) as P: P.map(write, [(L, split, i, f'{d}/part.{i}') for i, L in enumerate(J)], 1)
    with open(d + '/reads.fq', 'wb') as w:
        for i in range(len(J)): w.write(open(f'{d}/part.{i}', 'rb').read()); os.remove(f'{d}/part.{i}')
    with open(d + '/truth.tsv', 'w') as o, open(d + '/counts.tsv', 'w') as q, open(d + '/truth.gtf', 'w') as z:
        o.write('transcript\tgene\tkey\treads\tlength\texons\tkind\n')
        for t in order:
            c, st, g, ex = info[t]; ch = chain(ex); exons(z, t, c, st, g, ex); q.write(f'{t}\t{n[t]}\n')
            o.write(f'{t}\t{g}\t{key(c, st, ch) if ch else "mono"}\t{n[t]}\t{sum(y - x for x, y in ex)}\t{",".join(f"{x}-{y}" for x, y in ex)}\t{"novel" if t.startswith("novel.") else "annotated"}\n')
    with open(d + '/ref.gtf', 'w') as o:
        for t, (c, st, g, ex) in T.items(): exons(o, t, c, st, g, ex)
        for g in got: [exons(o, t, g[0], *v) for t, v in g[3].items()]
    with open(d + '/rare2.txt', 'w') as o: o.writelines(k + '\n' for g in got for k in sorted(g[5]))      # noise chains with 2+ reads in the full library: the threshold check
    C = collections.Counter()
    for t, m in n.items(): C['novel transcripts' if t.startswith('novel.') else 'annotated transcripts' if t in row else t] += m
    with open(d + '/classes.tsv', 'w') as o: o.writelines(f'{a}\t{b}\t{b / sum(n.values()):.4f}\n' for a, b in C.most_common())
    print(open(d + '/classes.tsv').read(), 'transcripts', len(order), 'novel', sum(t.startswith('novel.') for t in order), 'library', tot, 'split X I D', split.round(3))
if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        r = np.random.default_rng(1); q = 'ACGT' * 500 + 'A' * 50; assert errors(q, 0, (1, 0, 0), r) == q; x = errors(q, .1, (1, 0, 0), r); assert len(x) == len(q) and 120 < sum(a != b for a, b in zip(q, x)) < 290
        assert len(errors(q, .1, (0, 1, 0), r)) > len(q) > len(errors(q, .1, (0, 0, 1), r)); print('ok')
    else: a = sys.argv[1:]; main(a[0], a[1], a[2], int(a[3]), a[4], int(a[5]) if len(a) > 5 else 40, a[6] if len(a) > 6 else '')

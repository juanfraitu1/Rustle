#!/usr/bin/env python3
"""Row 2249: compare the splice graphs of a family's copies (graph to graph) and write one copy's junctions and
transcripts in another copy's own coordinates (graph to sequence), on any directory made by gene_graph.build.

    graph_compare.py g2g DIR [--node-pairs | --near-ends | --by-column]      -> DIR/g2g.tsv
    graph_compare.py g2s DIR [--truth T.gtf] [--direct] [--node-pairs | --near-ends | --by-column]   -> DIR/g2s.tsv, DIR/g2s.gtf
    graph_compare.py stage PREFIX.fam GENOME.fa ASSEMBLY.gtf OUT_DIR [--extra LOCI.tsv] [--retro PREFIX.fam.unspliced.tsv] [--only FAM,...] [--max-copies N] [--node-pairs | --near-ends | --by-column]
    graph_compare.py junctions DIR OUT.tsv [--node-pairs | --near-ends | --by-column]   -> the table of gene_graph.py's junctions.tsv, by position
    graph_compare.py --selftest

`stage` runs both on every family of a `families` stage output (PREFIX.fam.copies.tsv; needs minimap2, seqwish, vg,
samtools on PATH): per family one graph of its copies' loci with the transcripts of ASSEMBLY.gtf inside them, then
g2g and g2s; OUT_DIR/FAMILY/g2s.genome.gtf = the carried chains in genome coordinates; OUT_DIR/summary.tsv, one line
per family. --extra adds loci without transcripts (family, name, contig, start, end, strand; 1-based), e.g. copies
found in the genome, so their models are carried from the family's spliced copies. Families above --max-copies
(default 200; the pair alignments grow with the square) are listed as skipped.

DIR holds spliced.gfa, tx.info.tsv, loci.fa, tx.gtf (gene_graph.py). A JUNCTION is an edge a transcript path uses
that its own locus path does not. It is CARRIED to copy B when both its nodes lie once, in order, on B's path: the
intron in B's coordinates is then (end of the first node, start of the second). No aligner runs; the graph is the
coordinate system. The NEAREST copy of B is the spliced copy sharing the largest share of graph bases with it
(shared node bases / shorter locus).
g2g.tsv, per ordered pair of spliced copies A, B: A's junctions, those carried to B, those B uses; the same for whole
intron chains (a chain is carried when every junction is).
g2s.tsv, per copy B: junctions and chains carried from its nearest spliced copy (`near_`) and junctions used by at
least half of the spliced copies that carry them to B (`maj_`), how many have a GT/GC..AG motif in B's sequence, and
how many are B's own assembled junctions (`own`) or junctions of T.gtf (`truth`; exons in locus coordinates, seqname =
copy, e.g. the hidden annotation). --direct adds the junctions of `minimap2 -x splice` of the nearest copy's
transcripts on B's locus (minimap2 on PATH). g2s.gtf: the carried chains as transcripts in B's locus coordinates.
shortcut: a junction with a node that occurs twice on a locus path is not carried (counted in `repeat`); handle
tandem repeats inside a gene before using this on such loci.
--by-position (register 2261, opt-in; answers row 2260: where a copy passes one graph base more than once, node pairs
merge or lose 1 intron in 23): a copy's junctions are the introns of its transcripts in tx.gtf, at their positions on
the copy's own path, so no two introns of a copy become one and none is lost. Two copies share a junction when the last
exon base and the first base of the next exon lie on the same two graph bases, same direction. It is carried to copy B
at the positions where B's path passes those two bases: once each = one intron; n times each, alternating donor,
acceptor, donor, acceptor = n introns (tandem units inside B); anything else is not carried. A chain is carried when
every junction is carried to exactly one intron.
DEFAULT since 2026-12-09 (user; registers 2264 / 2265: holds on 36 unseen families, every junction of a copy kept,
silent-copy recall 0.464 v 0.446 at precision 0.737 v 0.744). --node-pairs = the node rule of register 2249 (a junction =
an edge of the spliced graph), the default before. A variant of the next rule without joining through a third copy
(--near-direct, register 2265) was no better and is removed.
--near-ends (register 2263, opt-in, implies junctions by position; row 2260's addendum: 1 shared junction in 10 is missed
because the copies differ at the one base where an exon ends): an intron end is held by two graph bases, the exon's end
base and the next base into the exon. Two ends are the same end when they share either one (ends joined through a
third copy included), and an end is carried to copy B where B passes one of its end bases, or, when B passes none,
where B passes one of its next bases (at the matching position).
--by-column (register 2272, opt-in, implies junctions by position; rows 2270 / 2271: seqwish joins only IDENTICAL aligned
bases, so two copies that differ at the base where an exon ends share no junction there, more often the older the
copies, e.g. HBB / HBD): an intron end is also the same end as the position it is ALIGNED to in another copy, match or
substitution, in a plus-strand record of DIR/loci.paf (the alignments the graph was built from). Ends joined through a
third copy are one end, as with --near-ends. A junction is carried to copy B at the positions its ends are aligned to
or that lie on its graph bases."""
import sys, os, re, subprocess, collections, bisect

def fasta(p):
    S, n = {}, None
    for l in open(p):
        if l[0] == '>': n = l[1:].split()[0]; S[n] = []
        else: S[n].append(l.strip())
    return {k: ''.join(v) for k, v in S.items()}

def gtf_tx(p):                                                  # seqname -> {transcript: sorted exons (start0, end)}
    T = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) > 8 and f[2] == 'exon': T[f[0]][re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
    return {c: {t: sorted(e) for t, e in d.items()} for c, d in T.items()}

def introns(T):                                                 # {transcript: exons} -> (set of introns, set of chains)
    ch = {tuple((a[1], b[0]) for a, b in zip(e, e[1:])) for e in T.values()} - {()}
    return {i for c in ch for i in c}, ch

class Graph:
    def __init__(self, d, by_position=True, near=False, column=False):
        by_position = by_position or near or column; self.d, L, P, self.by_position = d, {}, {}, by_position
        for l in open(os.path.join(d, 'spliced.gfa')):
            c = l.rstrip('\n').split('\t')
            if c[0] == 'S': L[c[1]] = len(c[2])
            elif c[0] == 'P': P[c[1]] = c[2].split(',')
        self.seq = fasta(os.path.join(d, 'loci.fa')); self.copies = [t for t in self.seq if t in P]
        own = {r[0]: r[3] for r in (l.rstrip('\n').split('\t') for l in list(open(os.path.join(d, 'tx.info.tsv')))[1:])}
        self.pos, self.bp, edges, self.repeat = {}, {}, {}, 0
        for t in self.copies:
            n = collections.Counter(s[:-1] for s in P[t]); o, m = 0, {}
            for s in P[t]:
                if n[s[:-1]] == 1: m[s] = (o, o + L[s[:-1]])
                o += L[s[:-1]]
            self.pos[t], edges[t] = m, set(zip(P[t], P[t][1:])); self.bp[t] = {s[:-1]: L[s[:-1]] for s in P[t]}
        self.chains = {t: set() for t in self.copies}           # copy -> intron chains as tuples of edges
        for name, steps in P.items():
            if name in self.seq or name not in own: continue   # a store path (vgstore HAP1#tag / xlift famgraphs HAP1:tag): not a transcript
            ch = tuple(e for e in zip(steps, steps[1:]) if e not in edges[own[name]])
            if ch: self.chains[own[name]].add(ch)
        if by_position:
            self.L, self.steps, self.starts, self.occ = L, {}, {}, {}
            for t in self.copies:
                o, st, oc = 0, [], collections.defaultdict(list)
                for s in P[t]: st.append(o); oc[s[:-1]].append((o, s[-1])); o += L[s[:-1]]
                self.steps[t], self.starts[t], self.occ[t] = P[t], st, oc
            T = gtf_tx(os.path.join(d, 'tx.gtf')); self.chains = {t: set() for t in self.copies}; self.own = {t: set() for t in self.copies}
            up = {}                                             # near ends: union-find over (kind, graph base); kind = donor / acceptor x end base / next base
            def find(x):
                while up.setdefault(x, x) != x: up[x] = up[up[x]]; x = up[x]
                return x
            def end(t, p, k, step):                             # the end at position p of copy t; step = towards the inside of the exon
                b = (k, self.base(t, p))
                if near and 0 <= p + step < len(self.seq[t]): up[find((k + 'n', self.base(t, p + step)))] = find(b)
                return b
            raw = {t: [[(end(t, a[1] - 1, 'd', -1), end(t, b[0], 'a', 1), (a[1], b[0])) for a, b in zip(ex, ex[1:]) if b[0] > a[1]]
                       for ex in T.get(t, {}).values()] for t in self.copies}
            if column:                                          # an end and the position it is aligned to are one end
                E = {t: {'d': sorted({i[0] - 1 for ins in raw[t] for _, _, i in ins}), 'a': sorted({i[1] for ins in raw[t] for _, _, i in ins})} for t in self.copies}
                for l in open(os.path.join(d, 'loci.paf')):
                    c = l.rstrip('\n').split('\t'); q, t = c[0], c[5]
                    if c[4] == '-' or q == t or q not in E or t not in E: continue
                    qi, ti = int(c[2]), int(c[7])
                    for n, op in re.findall(r'(\d+)([MIDNX=])', next(x[5:] for x in c[12:] if x.startswith('cg:Z:'))):
                        n = int(n)
                        if op in 'M=X':
                            for k in 'da':
                                for p in E[q][k][bisect.bisect_left(E[q][k], qi):bisect.bisect_left(E[q][k], qi + n)]: up[find((k, self.base(t, ti + p - qi)))] = find((k, self.base(q, p)))
                                for p in E[t][k][bisect.bisect_left(E[t][k], ti):bisect.bisect_left(E[t][k], ti + n)]: up[find((k, self.base(q, qi + p - ti)))] = find((k, self.base(t, p)))
                        if op in 'M=XI': qi += n
                        if op in 'M=XDN': ti += n
            near = near or column
            self.cls = collections.defaultdict(lambda: ([], []))   # end -> (its end bases, its next bases)
            self.key = {(t, i): (find(x), find(y)) if near else (x[1], y[1]) for t in self.copies for ins in raw[t] for x, y, i in ins}   # (copy, intron) -> junction
            for x in list(up): self.cls[find(x)][len(x[0]) - 1].append(x[1])
            for t in self.copies:
                for ins in raw[t]:
                    self.own[t].update(i for _, _, i in ins)
                    if ins: self.chains[t].add(tuple(self.key[(t, i)] for _, _, i in ins))
            self.near = near
        self.junc = {t: {e for c in self.chains[t] for e in c} for t in self.copies}
        self.spliced = [t for t in self.copies if self.junc[t]]

    def base(self, t, p):                                       # position on copy t -> graph base (node, offset on the node's forward strand, direction)
        i = bisect.bisect_right(self.starts[t], p) - 1; s = self.steps[t][i]; o = p - self.starts[t][i]
        return (s[:-1], o if s[-1] == '+' else self.L[s[:-1]] - 1 - o, s[-1])

    def where(self, t, b):                                      # graph base -> positions on copy t, in path order
        n, o, sg = b
        return [st + (o if sg == '+' else self.L[n] - 1 - o) for st, x in self.occ[t].get(n, ()) if x == sg]

    def where_end(self, t, k, shift):                           # an end -> its positions on copy t (shift: from the next base back to the end base)
        b, n = self.cls[k]
        return sorted({x for g in b for x in self.where(t, g)}) or sorted({x + shift for g in n for x in self.where(t, g)})   # the end bases first: beside an insertion the next base points one off

    def carry_all(self, e, t):                                  # junction -> its introns (start0, end) on copy t
        if not self.by_position: c = self.carry(e, t); return [c] if c else []
        D, A = (self.where_end(t, e[0], 1), self.where_end(t, e[1], -1)) if self.near else (self.where(t, e[0]), self.where(t, e[1]))
        if not D or len(D) != len(A) or any(x + 1 >= y for x, y in zip(D, A)) or any(y >= x for y, x in zip(A, D[1:])): return []
        return [(x + 1, y) for x, y in zip(D, A)]

    def own_introns(self, t):
        return self.own[t] if self.by_position else {self.carry(e, t) for e in self.junc[t]} - {None}

    def carry(self, e, t):                                      # junction edge -> intron (start0, end) on copy t, or None
        if self.by_position: r = self.carry_all(e, t); return r[0] if len(r) == 1 else None
        a, b = self.pos[t].get(e[0]), self.pos[t].get(e[1])
        return (a[1], b[0]) if a and b and a[1] < b[0] else None

    def carry_chain(self, c, t):
        r = tuple(self.carry(e, t) for e in c)
        return None if None in r else r

    def share(self, a, b):                                      # shared node bases / shorter locus
        x, y = self.bp[a], self.bp[b]
        return sum(v for n, v in x.items() if n in y) / min(sum(x.values()), sum(y.values()))

    def nearest(self, t):
        pool = [o for o in self.spliced if o != t]
        return max(pool, key=lambda o: (self.share(t, o), o)) if pool else None

    def canonical(self, t, i):
        s = self.seq[t]; return s[i[0]:i[0] + 2] in ('GT', 'GC') and s[i[1] - 2:i[1]] == 'AG'

def g2g(G):
    rows = []
    for a in G.spliced:
        for b in G.spliced:
            if a == b: continue
            jc = [e for e in G.junc[a] if G.carry_all(e, b)]; cc = [c for c in G.chains[a] if G.carry_chain(c, b)]
            rows.append((a, b, f'{G.share(a, b):.4f}', len(G.junc[a]), len(jc), sum(e in G.junc[b] for e in jc),
                         len(G.chains[a]), len(cc), sum(c in G.chains[b] for c in cc)))
    return rows

def direct(G, src, t, txg):                                     # introns of src's transcripts spliced-aligned to t's locus
    q = os.path.join(G.d, f'.direct.{os.getpid()}.fa'); ref = os.path.join(G.d, f'.direct.{os.getpid()}.ref.fa')
    with open(q, 'w') as f:
        for n, ex in txg.get(src, {}).items(): f.write(f'>{n}\n' + ''.join(G.seq[src][s:e] for s, e in ex) + '\n')
    open(ref, 'w').write(f'>{t}\n{G.seq[t]}\n')
    r = subprocess.run(['minimap2', '-c', '-x', 'splice', '--secondary=no', ref, q], capture_output=True, text=True)
    os.remove(q); os.remove(ref)
    if r.returncode: sys.exit('minimap2 failed: ' + r.stderr[-300:])
    out = set()
    for l in r.stdout.splitlines():
        f = l.split('\t')
        if f[4] != '+': continue
        p = int(f[7])
        for n, op in re.findall(r'(\d+)([MIDN=X])', next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))):
            if op == 'N': out.add((p, p + int(n)))
            if op in 'MDN=X': p += int(n)
    return out

def g2s(G, truth=None, use_direct=False):
    txg = gtf_tx(os.path.join(G.d, 'tx.gtf')) if use_direct else {}
    rows, models = [], []
    for t in G.copies:
        src = G.nearest(t)
        if not src: continue
        own = G.own_introns(t); G.repeat += 0 if G.by_position else len(G.junc[t]) - len(own)
        tj, tc = introns(truth.get(t, {})) if truth is not None else (None, None)
        near = {i for e in G.junc[src] for i in G.carry_all(e, t)}
        nch = {G.carry_chain(c, t) for c in G.chains[src]} - {None}
        users = collections.Counter(e for o in G.spliced if o != t for e in G.junc[o] if G.carry_all(e, t))
        have = {e: sum(1 for o in G.spliced if o != t and (e in G.junc[o] or G.carry_all(e, o))) for e in users}
        maj = {i for e in users if 2 * users[e] >= have[e] for i in G.carry_all(e, t)}
        dj = direct(G, src, t, txg) if use_direct else None
        hit = lambda s, ref: '' if ref is None or s is None else len(s & ref)
        rows.append((t, int(bool(G.junc[t])), src, f'{G.share(t, src):.4f}', len(G.junc[src]), len(near), sum(G.canonical(t, i) for i in near),
                     len(nch), len(maj), '' if dj is None else len(dj), len(own), hit(near, own), hit(maj, own), hit(dj, own),
                     '' if tj is None else len(tj), hit(near, tj), hit(maj, tj), hit(dj, tj), '' if tc is None else len(tc), hit(nch, tc)))
        for k, c in enumerate(sorted(nch)):
            ex = [(max(0, c[0][0] - 50), c[0][0])] + [(a[1], b[0]) for a, b in zip(c, c[1:])] + [(c[-1][1], min(len(G.seq[t]), c[-1][1] + 50))]
            models.append((t, f'{t}|carried.{k + 1}', src, all(G.canonical(t, i) for i in c), ex))
    return rows, models

def junction_table(d, out, near=False):                         # junctions.tsv of gene_graph.py with junctions by position: used / site / absent per copy
    G = Graph(d, True, near); rows = []
    for k in sorted({e for t in G.copies for e in G.junc[t]}, key=str):
        st = ['used' if k in G.junc[t] else 'site' if G.carry_all(k, t) else 'absent' for t in G.copies]
        rows.append((k[0], k[1], st.count('used')) + tuple(st))
    write(out, 'from\tto\tspecies_using\t' + '\t'.join(G.copies), rows); return rows

G2G = 'copy\tother\tshared_bases\tjunctions\tcarried\tother_uses\tchains\tchains_carried\tother_has_chain'
G2S = ('copy\tspliced\tnearest\tshared_bases\tnearest_junctions\tnear_carried\tnear_canonical\tnear_chains\tmaj_carried\tdirect_junctions\t'
       'own_junctions\tnear_own\tmaj_own\tdirect_own\ttruth_junctions\tnear_truth\tmaj_truth\tdirect_truth\ttruth_chains\tnear_chains_truth')

def write(p, head, rows):
    with open(p + '.tmp', 'w') as f:
        f.write(head + '\n'); f.writelines('\t'.join(map(str, r)) + '\n' for r in rows)
    os.replace(p + '.tmp', p)

def to_genome(o, ex):                                           # o = (contig, strand, start0, end) of the locus; local exons -> genome exons
    return [(o[2] + s, o[2] + e) for s, e in ex] if o[1] == '+' else sorted((o[3] - e, o[3] - s) for s, e in ex)

def by_rust(exe, d, flags):                                      # g2g + g2s by the Rust binary -> what `stage` reads of them (counts, rows, carried models)
    def run(cmd):
        r = subprocess.run([exe, cmd, d] + flags, capture_output=True, text=True)
        if r.returncode: sys.exit(f'{exe} {cmd} failed: ' + r.stderr[-300:])
        return r.stdout
    num = lambda r: [int(x) if x.isdigit() else x for x in r]
    table = lambda n: [num(l.rstrip('\n').split('\t')) for l in list(open(os.path.join(d, n)))[1:]]
    c, s = map(int, re.search(r': (\d+) copies, (\d+) spliced', run('g2g')).groups()); run('g2s'); M = {}
    for l in open(os.path.join(d, 'g2s.gtf')):
        f = l.split('\t'); n, src, can = re.search(r'transcript_id "([^"]+)"; carried_from "([^"]+)"; canonical "(\d)"', f[8]).groups()
        M.setdefault(n, (f[0], n, src, can == '1', []))[4].append((int(f[3]) - 1, int(f[4])))
    return collections.namedtuple('Counts', 'copies spliced')(range(c), range(s)), table('g2g.tsv'), table('g2s.tsv'), list(M.values())

def retro_links(loci, parent, members):
    """PAF lines for seqwish: each unspliced member against the JOINED EXONS of the parent transcript it spans most junctions of
    (minimap2 asm20), written exon by exon in the parent locus's coordinates, so the member's path follows the parent's junctions."""
    import tempfile, gene_graph   # on sys.path once stage() has set it
    seq, T = loci[parent]; lines = []; T = {t: ex for t, ex in T.items() if len(ex) > 1}
    if not T or not members: return ''
    with tempfile.TemporaryDirectory() as d:
        open(d + '/t.fa', 'w').writelines(f'>{t}\n' + ''.join(seq[a:b] for a, b in ex) + '\n' for t, ex in T.items())
        open(d + '/q.fa', 'w').writelines(f'>{m}\n{loci[m][0]}\n' for m in members)
        paf = gene_graph.sh(['minimap2', '-c', '-x', 'asm20', '-N', '50', d + '/t.fa', d + '/q.fa'])   # a failure = SystemExit = the family's `failed:` row
    best = {}
    for l in paf.splitlines():
        f = l.split('\t'); ts, te = int(f[7]), int(f[8]); x, J = 0, []
        for a, b in T[f[5]][:-1]: x += b - a; J.append(x)
        key = (sum(1 for j in J if ts <= j - 15 and te >= j + 15), int(f[9]))
        if f[0] not in best or key > best[f[0]][0]: best[f[0]] = (key, f)
    for m, (_, f) in best.items():
        qlen, qs, qe, minus, t, q = int(f[1]), int(f[2]), int(f[3]), f[4] == '-', int(f[7]), 0   # q = offset in the aligned query, in alignment order
        bounds = []; x = 0
        for a, b in T[f[5]]: bounds.append((x, x + b - a, a)); x += b - a
        pieces = collections.defaultdict(list)                  # exon -> [(op, n, offset in the joined exons, q offset)]
        for n, op in re.findall(r'(\d+)([MID=X])', next(c for c in f if c.startswith('cg:Z:'))[5:]):
            n = int(n)
            while n:
                i = next((k for k, (a, b, _) in enumerate(bounds) if a <= t < b), len(bounds) - 1)
                step = n if op == 'I' else min(n, bounds[i][1] - t)
                pieces[i].append((op, step, t, q)); n -= step
                if op != 'I': t += step
                if op != 'D': q += step
        for i, ops in sorted(pieces.items()):
            while ops and ops[0][0] in 'ID': ops.pop(0)
            while ops and ops[-1][0] in 'ID': ops.pop()
            nm = sum(n for op, n, _, _ in ops if op in 'M=')
            if nm < 20: continue
            t0, t1, q0, q1 = ops[0][2], ops[-1][2] + ops[-1][1], ops[0][3], ops[-1][3] + ops[-1][1]
            a, b = (qs + q0, qs + q1) if not minus else (qe - q1, qe - q0); lt = bounds[i][2] + t0 - bounds[i][0]
            lines.append('\t'.join(map(str, (m, qlen, a, b, f[4], parent, len(seq), lt, lt + t1 - t0, nm, sum(n for _, n, _, _ in ops), 60, 'cg:Z:' + ''.join(f'{n}{op}' for op, n, _, _ in ops)))) + '\n')
    return ''.join(lines)

def retro_followed(d, parent, members):
    """Per member: parent junction edges (edges of a parent transcript path that the parent's own path lacks) on the member's path."""
    P = {}
    for l in open(os.path.join(d, 'spliced.gfa')):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'P': P[c[1]] = c[2].split(',')
    flip = lambda e: (e[1][:-1] + '+-'[e[1][-1] == '+'], e[0][:-1] + '+-'[e[0][-1] == '+'])
    own = set(zip(P[parent], P[parent][1:])); J = {t: set(zip(st, st[1:])) - own for t, st in P.items() if t.startswith(parent + '|')}
    rows = []
    for m in members:
        E = set(zip(P[m], P[m][1:])); E |= {flip(e) for e in E}
        n = {t: len(j & E) for t, j in J.items() if j}; top = max(n.values(), default=0)
        bt = sorted(t.split('|', 1)[1] for t, k in n.items() if k == top) if top else []
        rows.append((m, parent, top, max((len(J[parent + '|' + t]) for t in bt), default=0), ','.join(bt[:5]) or '.', len(bt)))
    return rows

def placed_by_copy(prefix, F):
    """stage `placed` output PREFIX.placed -> {copy name: [(PLACED#PLACED_i, sequence)]}; a sequence's copy is the family copy
    holding >= half of the span of the locus it was cut from (PREFIX.placed.d/contigs.bed)"""
    span = {l.split('\t')[3].strip(): (l.split('\t')[0], int(l.split('\t')[1]), int(l.split('\t')[2])) for l in open(prefix + '.d/contigs.bed')}
    seq = fasta(prefix + '.fa'); out = collections.defaultdict(list)
    for l in open(prefix + '.d/contigs.tsv'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'contig' or f[2] not in span or f[0] not in seq: continue
        best = copy_at(F, *span[f[2]])
        if best: out[best].append((f'PLACED#{f[0]}', seq[f[0]].upper()))
    return out

def copy_at(F, c, a, b):
    """-> the family copy holding >= half of span c:a-b; of nested copies the one fitting it best (overlap / union), as graph_aggregate.Copies.at"""
    best, bj = None, 0
    for fam in F.values():
        for n, (cc, _, s, e) in fam.items():
            o = min(b, e) - max(a, s)
            if cc == c and o >= 0.5 * (b - a) and o > 0 and (o / (max(b, e) - min(a, s)), n) > (bj, best or ''): best, bj = n, o / (max(b, e) - min(a, s))
    return best

def panel_by_copy(pdir, F):
    """products of tools/panel_graph.py in DIR (X.panel.tsv + X.fa) -> ({copy: [(PANEL#X#Pi, sequence)]}, {path: (copy, haplotype sequences)});
    a sequence's copy is the family copy holding the span of the reference copy it aligned to best; sequences identical to a
    reference copy have no path of their own and count on the copy's path"""
    import glob
    out, W = collections.defaultdict(list), {}
    for t in sorted(glob.glob(os.path.join(pdir, '*.panel.tsv'))):
        x = os.path.basename(t)[:-len('.panel.tsv')]; seq = None
        for l in open(t):
            f = l.rstrip('\n').split('\t')
            if f[0] == 'name' or not f[4].isdigit(): continue
            n = copy_at(F, f[3], int(f[4]), int(f[5]))
            if not n: continue
            if f[0] == f[2]:                                    # a reference copy: the haplotypes identical to it
                if int(f[1]) > 1: W[n] = (n, W.get(n, (n, 0))[1] + int(f[1]) - 1)
                continue
            seq = seq or fasta(t[:-len('.panel.tsv')] + '.fa')
            out[n].append((f'PANEL#{x}#{f[0]}', seq[f[0]].upper())); W[f'PANEL#{x}#{f[0]}'] = (n, int(f[1]))
    return out, W

def panel_ties(qs, n, target):
    """-> {name: best minimap2 -c --eqx asm20 record on copy n's locus sequence} for [(name, sequence)], one minimap2 run"""
    import tempfile, gene_graph
    with tempfile.NamedTemporaryFile('w', suffix='.fa') as t:
        t.write(f'>{n}\n{target}\n'); t.flush(); best = {}
        for l in gene_graph.sh(['minimap2', '-c', '--eqx', '-x', 'asm20', '--secondary=no', t.name, '-'], inp=''.join(f'>{a}\n{q}\n' for a, q in qs)).splitlines():
            r = l.split('\t')
            if r[0] not in best or int(r[9]) > int(best[r[0]].split('\t')[9]): best[r[0]] = l
    return best

def panel_sites(d, rows, W):
    """family.panel_sites.tsv: per ALLELE / MIXED site of the sample (vgstore.sites rows) the panel haplotypes tied to its copy,
    those on the copy's own node and those carrying the sample's base there. seqwish joins identical aligned bases only, so the
    sample's base and a panel sequence's equal base are two one-base nodes between the same two flanking nodes: counted by base.
    shortcut: a site next to another difference of the panel sequence has other flanks and is not counted; read the tie alignments if that matters"""
    import psv_colors
    seq, P = psv_colors.gfa(os.path.join(d, 'graph.gfa')); on, tot, cache = collections.Counter(), collections.Counter(), {}
    flip = lambda st: (st[0], '-' if st[1] == '+' else '+'); base = lambda st: seq[st[0]] if st[1] == '+' else seq[st[0]].translate(psv_colors.COMP)[::-1]
    def step_at(p):                                             # path -> per base the index of its step
        if p not in cache: cache[p] = [k for k, (x, _) in enumerate(P[p]) for _ in range(len(seq[x]))]
        return cache[p]
    sites, want = [], collections.defaultdict(set)              # want: (flank, flank) -> sample bases asked there
    for a, b, k, _, het in rows:
        if k == 'PSV': continue
        c, i = het[0], int(b[0]); key = None; hb = set()
        for h in (f'HAP1#{c}', f'HAP2#{c}'):
            if h not in P or i >= len(step_at(h)): continue
            w, j = P[h], step_at(h)[i]
            if w[j][0] != a[0] and len(seq[w[j][0]]) == 1 and 0 < j < len(w) - 1: key = (w[j - 1], w[j + 1]); hb.add(base(w[j]))
        sites.append((k, c, i, a[0], key, hb))
        if key: want[key] |= hb
    alt = collections.Counter()                                 # (flank, flank, base) -> panel haplotypes
    for p, (c, k) in W.items():
        if p not in P: continue
        tot[c] += k
        for x in {x for x, _ in P[p]}: on[x] += k
        w = P[p]; got = set()
        for j in range(1, len(w) - 1):
            if len(seq[w[j][0]]) != 1: continue
            for key, bb in (((w[j - 1], w[j + 1]), base(w[j])), ((flip(w[j + 1]), flip(w[j - 1])), base(flip(w[j])))):
                if bb in want.get(key, ()): got.add((key, bb))
        for g in got: alt[g] += k
    out = [(k, c, i, tot[c], on[x], max((alt[(key, bb)] for bb in hb), default=0)) for k, c, i, x, key, hb in sites]
    write(os.path.join(d, 'family.panel_sites.tsv'), 'class\tcopy\toffset\tpanel_haplotypes\ton_copy_allele\ton_sample_allele', out)

def placed_tie(name, q, n, target):
    """-> the best minimap2 -c --eqx asm20 record of sequence q on copy n's locus sequence, named for the store, or None"""
    import tempfile, gene_graph
    with tempfile.NamedTemporaryFile('w', suffix='.fa') as t:
        t.write(f'>{n}\n{target}\n'); t.flush()
        recs = [l.split('\t') for l in gene_graph.sh(['minimap2', '-c', '--eqx', '-x', 'asm20', '--secondary=no', t.name, '-'], inp=f'>{name}\n{q}\n').splitlines()]
    if not recs: return None
    r = max(recs, key=lambda x: int(x[9])); return '\t'.join(r)

_ONE = None
def _one(f):                                                    # worker side of stage's pool: the family closure, inherited by fork
    try: return _ONE(f)
    except SystemExit as x: return x

def stage(fam, genome, gtf, out, extra=None, only=None, cap=200, by_position=True, near=False, column=False, retro=None):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'pan_graph'))
    import csv, shutil, gene_graph
    miss = [x for x in ('minimap2', 'seqwish', 'vg', 'samtools') if not shutil.which(x)]
    if miss: sys.exit('graph_compare stage needs on PATH: ' + ', '.join(miss) + ' (pixi environment `graph`)')
    F = collections.defaultdict(dict)                           # family -> {copy name: (contig, strand, start0, end)}
    for r in csv.DictReader(open(fam + '.copies.tsv'), delimiter='\t'):
        F[r['family_id']][f"{r['family_id']}.{r['copy_idx']}"] = (r['chrom'], r['strand'], int(r.get('locus_start') or r['start']) - 1, int(r.get('locus_end') or r['end']))
    for l in open(extra) if extra else ():
        f, n, c, s, e, st = l.rstrip('\n').split('\t')[:6]
        if f in F: F[f][n] = (c, st, int(s) - 1, int(e))
    # --retro (opt-in, workspace r_annotfam_2026-12-16 lever V): the unspliced members of PREFIX.fam.unspliced.tsv join their parent's
    # graph through exon-by-exon links instead of the DNA alignment to the parent's genome (which runs past each exon end into the intron)
    R, name_of = collections.defaultdict(list), {}
    if retro:
        for r in csv.DictReader(open(fam + '.copies.tsv'), delimiter='\t'): name_of[r['gene_id']] = (r['family_id'], f"{r['family_id']}.{r['copy_idx']}")
        for g in sorted(name_of):   # a locus split into GENE.pK pieces keeps no row of its own: its first piece names its family
            name_of.setdefault(re.sub(r'\.p\d+$', '', g), name_of[g])
        span = {}
        for l in open(gtf):
            c = l.split('\t')
            if len(c) > 8 and c[2] == 'exon':
                g = re.search(r'gene_id "([^"]+)"', c[8]).group(1); o = span.get(g); s, e = int(c[3]) - 1, int(c[4])
                span[g] = (c[0], c[6], min(s, o[2]), max(e, o[3])) if o else (c[0], c[6], s, e)
        for r in csv.DictReader(open(retro), delimiter='\t'):
            u, s = r['unspliced_locus'], r['spliced_locus']
            if u not in span or s not in span: continue
            f, pn = name_of.get(s, ('UM_' + s, s))
            F[f].setdefault(pn, span[s]); un = name_of[u][1] if name_of.get(u, ('',))[0] == f else u
            F[f].setdefault(un, span[u]); R[f].append((un, pn))
    asm = gene_graph.assembled(gtf); os.makedirs(out, exist_ok=True); rows = []
    # RUSTLE_GRAPHCMP_VCF=PREFIX.hap.vcf (opt-in, register 2497 follow-up): each copy's two haplotypes (phased substitutions of the
    # haplotypes stage) ride on the same graph as paths HAP1#copy / HAP2#copy, and FAMILY/sites.tsv labels every site PSV / ALLELE /
    # MIXED (bench/pan_graph/vgstore.py). g2g / g2s / summary / g2s.genome.gtf stay byte-identical (store paths are skipped by name);
    # junctions.tsv keeps every call but its node ids and offsets move where a haplotype base splits a node.
    hv = os.environ.get('RUSTLE_GRAPHCMP_VCF')
    if hv: import vgstore; V = vgstore.vcf_index(hv)
    # RUSTLE_GRAPHCMP_PLACED=PREFIX.placed (opt-in, register 2569): each sequence of stage `placed` (PLACED_i = the genome around a
    # family locus with a read cluster's differences written in) rides on its family's graph as path PLACED#PLACED_i, tied to the
    # copy holding >= half of its locus by a minimap2 --eqx alignment, so its own differences are bubbles of that copy.
    pl = os.environ.get('RUSTLE_GRAPHCMP_PLACED'); PL = placed_by_copy(pl, F) if pl else {}
    # RUSTLE_GRAPHCMP_PANEL=DIR (opt-in, register 2583): the distinct sequences of a haplotype panel (tools/panel_graph.py products
    # X.panel.tsv + X.fa, reference = this run's genome) ride on the graph as paths PANEL#X#Pi, tied to the copy holding their
    # reference copy's span; with RUSTLE_GRAPHCMP_VCF, FAMILY/family.panel_sites.tsv counts the panel haplotypes on each allele.
    pnl = os.environ.get('RUSTLE_GRAPHCMP_PANEL'); PN, PW = panel_by_copy(pnl, F) if pnl else ({}, {})
    # the comparing half in Rust when its binary is at hand (src/graph_compare.rs, register 2359: the same tables byte for byte, about 5 x faster);
    # RUSTLE_GRAPH_COMPARE_PYTHON=1 = this script's own code
    rust = None if os.environ.get('RUSTLE_GRAPH_COMPARE_PYTHON') == '1' else os.environ.get('RUSTLE_GRAPH_COMPARE_BIN') or shutil.which('graph_compare')
    def one(f):                                                 # one family's graph and tables -> its summary row
        d = os.path.join(out, f); loci, O = {}, {}
        for n, (c, st, s, e) in F[f].items():
            ex = [(c, st, s, e, n)]; O[n] = gene_graph.frame(genome, ex); loci[n] = gene_graph.locus(genome, ex, asm)
        store = None
        if hv:
            store = ({}, [])
            for n in loci:
                e, t, _ = vgstore.hap_locus(n, *O[n], loci[n][0], V); store[0].update(e); store[1].extend(t)
        for n in loci:
            for name, q in PL.get(n, ()):
                tie = placed_tie(name, q, n, loci[n][0])
                if tie: store = store or ({}, []); store[0][name] = q; store[1].append(tie)
            if PN.get(n):
                ties = panel_ties(PN[n], n, loci[n][0]); store = store or ({}, [])
                for name, q in PN[n]:
                    if name in ties: store[0][name] = q; store[1].append(ties[name])
        try:
            if R.get(f):
                kids = collections.defaultdict(list)
                for un, pn in R[f]: kids[pn].append(un)
                links = ''.join(retro_links(loci, pn, v) for pn, v in sorted(kids.items()))
                # only pairs whose links were written lose their DNA alignment (a member minimap2 cannot place keeps it)
                gene_graph.build(d, loci, links, {frozenset(l.split('\t')[i] for i in (0, 5)) for l in links.splitlines()}, store)
                write(os.path.join(d, 'retro.tsv'), 'member\tparent\tjunctions_followed\tjunctions_of_that_transcript\tbest_transcripts\tn_best', [x for pn, v in sorted(kids.items()) for x in retro_followed(d, pn, v)])
            else: gene_graph.build(d, loci, store=store)
            if hv: sr = vgstore.sites(d, os.path.join(d, 'graph.gfa'), set(loci))   # vg rna -r keeps only copies + transcripts: HAP paths live in graph.gfa (same bases, node ids of graph.gfa)
            if hv and pnl: panel_sites(d, sr, {p: w for p, w in PW.items() if w[0] in loci})
        except SystemExit as x: return (f, len(loci), f'failed: {str(x)[:80]}')
        if rust: G, gg, gs, models = by_rust(rust, d, [x for x, on in (('--node-pairs', not by_position), ('--near-ends', near), ('--by-column', column)) if on])
        else: G = Graph(d, by_position, near, column); gg = g2g(G); write(os.path.join(d, 'g2g.tsv'), G2G, gg); gs, models = g2s(G); write(os.path.join(d, 'g2s.tsv'), G2S, gs)
        with open(os.path.join(d, 'g2s.genome.gtf'), 'w') as h:
            for t, n, src, can, ex in models:
                for s, e in to_genome(O[t], ex): h.write(f'{O[t][0]}\tgraph_compare\texon\t{s + 1}\t{e}\t.\t{O[t][1]}\t.\ttranscript_id "{n}"; family "{f}"; carried_from "{src}"; canonical "{int(can)}";\n')
        # `best`: before 2026-12-21 this was `near`, which overwrote the --near-ends switch, so every family after the first
        # with a g2g row ran with --near-ends (register 2263, opt-in) on
        best = {}
        for r in gg:
            if r[0] not in best or (float(r[2]), r[1]) > (float(best[r[0]][2]), best[r[0]][1]): best[r[0]] = r
        silent = [r for r in gs if not r[1]]
        return (f, len(G.copies), 'ok', len(G.spliced), sum(r[4] for r in best.values()), sum(r[5] for r in best.values()),
                len(silent), sum(1 for r in silent if r[5]), sum(r[5] for r in silent))
    todo = [f for f in sorted(F, key=lambda x: (len(x), x)) if not (only and f not in only) and len(F[f]) >= 2]
    got = {f: (f, len(F[f]), 'skipped: above --max-copies') for f in todo if len(F[f]) > cap}
    run = sorted((f for f in todo if f not in got), key=lambda f: -len(F[f]))   # largest first: they are the tail
    # families side by side (2026-12-21): RUSTLE_GRAPH_JOBS (unset = a quarter of the CPUs) forked workers; 1 = in this process
    jobs = int(os.environ.get('RUSTLE_GRAPH_JOBS') or max(1, len(os.sched_getaffinity(0)) // 4))
    if jobs > 1 and len(run) > 1:
        global _ONE; _ONE = one
        import multiprocessing; from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(min(jobs, len(run)), mp_context=multiprocessing.get_context('fork')) as pool:
            for f, r in zip(run, pool.map(_one, run)):
                if isinstance(r, SystemExit): raise r              # a worker's sys.exit (e.g. the Rust tables failed) stops the stage, as in one process
                got[f] = r
    else: got.update((f, one(f)) for f in run)
    rows = [got[f] for f in todo]
    write(os.path.join(out, 'summary.tsv'), 'family\tcopies\tstatus\tspliced\tjunctions_carried_to_nearest\tnearest_uses\tsilent\tsilent_with_carried\tjunctions_carried_to_silent', rows)
    ok = [r for r in rows if r[2] == 'ok']; a, b = sum(r[4] for r in ok), sum(r[5] for r in ok)
    print(f"{len(ok)} family graphs ({len(rows) - len(ok)} skipped or failed); nearest spliced copy uses {b} of {a} carried junctions"
          + (f' ({b / a:.3f})' if a else '') + f"; {sum(r[7] for r in ok)} of {sum(r[6] for r in ok)} silent copies receive junctions -> {os.path.join(out, 'summary.tsv')}")

def selftest():
    import tempfile
    assert to_genome(('c', '+', 100, 200), [(0, 10), (24, 34)]) == [(100, 110), (124, 134)]
    assert to_genome(('c', '-', 100, 200), [(0, 10), (24, 34)]) == [(166, 176), (190, 200)]
    d = tempfile.mkdtemp()
    # copy A = nodes 1 2 3 4 5 (exon 1, intron 2-3-4, exon 5), copy B = 1 6 3 4 5 (one differing node), copy C = 1 5 (intron deleted)
    S = {'1': 'ACGTACGTAC', '2': 'GTAAG', '3': 'CCCC', '4': 'TTTAG', '5': 'GGGGGGGGGG', '6': 'GCAAG'}
    P = {'A': '1+,2+,3+,4+,5+', 'B': '1+,6+,3+,4+,5+', 'C': '1+,5+', 'A|t_R1': '1+,5+'}
    with open(os.path.join(d, 'spliced.gfa'), 'w') as f:
        f.write('H\tVN:Z:1.0\n' + ''.join(f'S\t{k}\t{v}\n' for k, v in S.items()) + ''.join(f'P\t{k}\t{v}\t*\n' for k, v in P.items()))
    seq = lambda p: ''.join(S[x[:-1]] for x in P[p].split(','))
    open(os.path.join(d, 'loci.fa'), 'w').write(''.join(f'>{c}\n{seq(c)}\n' for c in 'ABC'))
    open(os.path.join(d, 'tx.info.tsv'), 'w').write('Name\tLength\tTranscripts\tHaplotypes\nA|t_R1\t20\tA|t\tA\n')
    open(os.path.join(d, 'tx.gtf'), 'w').write('A\tpan\texon\t1\t10\t.\t+\t.\ttranscript_id "A|t";\nA\tpan\texon\t25\t34\t.\t+\t.\ttranscript_id "A|t";\n')
    G = Graph(d, False); e = ('1+', '5+')
    assert G.spliced == ['A'] and G.junc['A'] == {e}
    assert G.carry(e, 'A') == (10, 24) and G.carry(e, 'B') == (10, 24) and G.carry(e, 'C') is None   # C: the edge is C's own path, no intron left
    assert G.canonical('A', (10, 24)) and G.canonical('B', (10, 24)) and G.nearest('B') == 'A' and G.nearest('A') is None
    truth = {'B': {'x': [(0, 10), (24, 34)]}, 'C': {'y': [(0, 20)]}}
    rows, models = g2s(G, truth); r = {x[0]: x for x in rows}
    assert r['B'][5] == 1 and r['B'][6] == 1 and r['B'][14] == 1 and r['B'][15] == 1 and r['B'][19] == 1, r['B']
    assert r['C'][5] == 0 and r['C'][14] == 0 and models[0][4] == [(0, 10), (24, 34)], (r['C'], models)
    # by position: copy D = two tandem units of A; the junction of A lands in both units, node pairs carry it to neither
    P['D'] = '1+,2+,3+,4+,5+,1+,2+,3+,4+,5+'
    with open(os.path.join(d, 'spliced.gfa'), 'w') as f:
        f.write('H\tVN:Z:1.0\n' + ''.join(f'S\t{k}\t{v}\n' for k, v in S.items()) + ''.join(f'P\t{k}\t{v}\t*\n' for k, v in P.items()))
    open(os.path.join(d, 'loci.fa'), 'w').write(''.join(f'>{c}\n{seq(c)}\n' for c in 'ABCD'))
    open(os.path.join(d, 'tx.gtf'), 'a').write(''.join(f'D\tpan\texon\t{a}\t{b}\t.\t+\t.\ttranscript_id "D|u";\n' for a, b in ((1, 10), (25, 44), (59, 68))))
    assert Graph(d, False).carry(e, 'D') is None
    H = Graph(d, True); k = (('1', 9, '+'), ('5', 0, '+'))
    assert H.junc['A'] == {k} and H.junc['D'] == {k} and H.own['D'] == {(10, 24), (44, 58)} and H.spliced == ['A', 'D']
    assert H.carry_all(k, 'D') == [(10, 24), (44, 58)] and H.carry(k, 'D') is None and H.carry(k, 'B') == (10, 24) and H.carry_all(k, 'C') == []
    rows, _ = g2s(H, truth); r = {x[0]: x for x in rows}; assert r['B'][5] == 1 and r['B'][15] == 1 and r['D'][10] == 2 and r['D'][11] == 2, r
    # near ends: copy E = A with another last base in exon 1 (node 1 split into 1a + 7); E has the same intron, B gets it from E too
    S.update({'1a': 'ACGTACGTA', '1c': 'C', '7': 'G'}); P.update({'A': '1a+,1c+,2+,3+,4+,5+', 'B': '1a+,1c+,6+,3+,4+,5+', 'C': '1a+,1c+,5+', 'D': '1a+,1c+,2+,3+,4+,5+,1a+,1c+,2+,3+,4+,5+', 'E': '1a+,7+,2+,3+,4+,5+'})
    del P['A|t_R1']
    with open(os.path.join(d, 'spliced.gfa'), 'w') as f:
        f.write('H\tVN:Z:1.0\n' + ''.join(f'S\t{k}\t{v}\n' for k, v in S.items()) + ''.join(f'P\t{k}\t{v}\t*\n' for k, v in P.items()))
    open(os.path.join(d, 'loci.fa'), 'w').write(''.join(f'>{c}\n{seq(c)}\n' for c in 'ABCDE'))
    open(os.path.join(d, 'tx.gtf'), 'a').write(''.join(f'E\tpan\texon\t{a}\t{b}\t.\t+\t.\ttranscript_id "E|v";\n' for a, b in ((1, 10), (25, 34))))
    H = Graph(d, True); assert H.junc['A'] != H.junc['E'] and all(H.carry_all(e, 'A') == [] for e in H.junc['E'])
    N = Graph(d, near=True); (k,) = N.junc['E']
    assert N.junc['A'] == N.junc['E'] == N.junc['D'] and N.carry_all(k, 'A') == [(10, 24)] and N.carry_all(k, 'E') == [(10, 24)]
    assert N.carry_all(k, 'D') == [(10, 24), (44, 58)] and N.carry_all(k, 'B') == [(10, 24)] and N.carry_all(k, 'C') == []
    # by column: copy F = A with a substitution at the last base of exon 1 AND the base before it; an alignment lays F on A
    S.update({'1q': 'ACGTACGT', '8': 'TT'}); P['F'] = '1q+,8+,2+,3+,4+,5+'
    with open(os.path.join(d, 'spliced.gfa'), 'w') as f:
        f.write('H\tVN:Z:1.0\n' + ''.join(f'S\t{k}\t{v}\n' for k, v in S.items()) + ''.join(f'P\t{k}\t{v}\t*\n' for k, v in P.items()))
    open(os.path.join(d, 'loci.fa'), 'w').write(''.join(f'>{c}\n{seq(c)}\n' for c in 'ABCDEF'))
    open(os.path.join(d, 'tx.gtf'), 'a').write(''.join(f'F\tpan\texon\t{a}\t{b}\t.\t+\t.\ttranscript_id "F|w";\n' for a, b in ((1, 10), (25, 34))))
    n = len(seq('F')); open(os.path.join(d, 'loci.paf'), 'w').write(f'F\t{n}\t0\t{n}\t+\tA\t{n}\t0\t{n}\t{n - 2}\t{n}\t60\tcg:Z:{n}M\n')
    for kw in ({}, {'near': True}): X = Graph(d, **kw); assert X.junc['F'] != X.junc['A'] and not any(X.carry_all(e, 'A') for e in X.junc['F'])
    X = Graph(d, column=True); assert X.junc['F'] == X.junc['A'] and len(X.junc['F']) == 1
    (k,) = X.junc['F']; assert X.carry_all(k, 'A') == [(10, 24)] and X.carry_all(k, 'F') == [(10, 24)] and X.carry_all(k, 'D') == [(10, 24), (44, 58)] and X.carry_all(k, 'C') == []
    del P['F']; os.remove(os.path.join(d, 'loci.paf'))
    with open(os.path.join(d, 'spliced.gfa'), 'w') as f:
        f.write('H\tVN:Z:1.0\n' + ''.join(f'S\t{k}\t{v}\n' for k, v in S.items()) + ''.join(f'P\t{k}\t{v}\t*\n' for k, v in P.items()))
    open(os.path.join(d, 'loci.fa'), 'w').write(''.join(f'>{c}\n{seq(c)}\n' for c in 'ABCDE'))
    rows = junction_table(d, os.path.join(d, 'j.tsv'), True); assert len(rows) == 1 and rows[0][2:] == (3, 'used', 'site', 'absent', 'used', 'used'), rows
    assert g2g(G) == [] and introns({'x': [(0, 10), (24, 34)]}) == ({(10, 24)}, {((10, 24),)})
    # RUSTLE_GRAPHCMP_PLACED: a placed sequence goes to the copy holding its locus and is tied to it by an exact-base record
    import random, shutil
    if shutil.which('minimap2'):
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'pan_graph'))
        random.seed(3); ref = ''.join(random.choice('ACGT') for _ in range(3000)); q = ref[200:1500] + ref[1500:2800]
        q = q[:600] + ('C' if q[600] != 'C' else 'G') + q[601:]
        os.makedirs(os.path.join(d, 'pl.d'))
        open(os.path.join(d, 'pl.d', 'contigs.bed'), 'w').write('c\t100\t400\tL1\nz\t0\t10\tL2\n')
        open(os.path.join(d, 'pl.d', 'contigs.tsv'), 'w').write('contig\tgroup\tlocus\tread\tlength\nPLACED_0\tL1\tL1\t.\t2600\nPLACED_1\tL2\tL2\t.\t5\n')
        open(os.path.join(d, 'pl.fa'), 'w').write(f'>PLACED_0\n{q}\n>PLACED_1\nACGTA\n')
        PB = placed_by_copy(os.path.join(d, 'pl'), {'F': {'F.0': ('c', '+', 0, 3000), 'F.1': ('c', '+', 390, 3000)}, 'G': {'G.0': ('c', '+', 50, 450)}})
        assert list(PB) == ['G.0'] and PB['G.0'][0] == ('PLACED#PLACED_0', q), PB      # nested: G.0 fits locus 100-400 best
        tie = placed_tie('PLACED#PLACED_0', q, 'F.0', ref).split('\t')
        assert tie[0] == 'PLACED#PLACED_0' and tie[5] == 'F.0' and tie[7] == '200' and 'X' in tie[-1] and 'M' not in tie[-1].split(':')[-1], tie
        # RUSTLE_GRAPHCMP_PANEL: panel sequences go to the copy of their reference copy's span; sites count haplotypes per allele
        os.makedirs(os.path.join(d, 'pn'))
        open(os.path.join(d, 'pn', 'x.panel.tsv'), 'w').write('name\tn_sequences\tref_copy\tcontig\tstart\tend\tsequences\nR_c:1-3000\t4\tR_c:1-3000\tc\t1\t3000\t.\nP1\t5\tR_c:1-3000\tc\t1\t3000\t.\nP2\t1\t.\t.\t.\t.\t.\n')
        open(os.path.join(d, 'pn', 'x.fa'), 'w').write(f'>R_c:1-3000\n{ref}\n>P1\n{q}\n>P2\nACGT\n')
        PN, PW = panel_by_copy(os.path.join(d, 'pn'), {'F': {'F.0': ('c', '+', 0, 3000)}})
        assert PN == {'F.0': [('PANEL#x#P1', q)]} and PW == {'F.0': ('F.0', 3), 'PANEL#x#P1': ('F.0', 5)}, (PN, PW)
        assert list(panel_ties(PN['F.0'], 'F.0', ref)) == ['PANEL#x#P1']
        os.makedirs(os.path.join(d, 'ps'))                      # copy 1-2-3, sample allele node 4 (5 panel haplotypes), 3 on the copy's own
        open(os.path.join(d, 'ps', 'graph.gfa'), 'w').write('S\t1\tAC\nS\t2\tG\nS\t3\tTT\nS\t4\tA\nS\t5\tT\nP\tF.0\t1+,2+,3+\t*\nP\tHAP1#F.0\t1+,4+,3+\t*\nP\tPANEL#x#P1\t3-,5+,1-\t*\n')   # the panel's A on its own node, walked in reverse
        panel_sites(os.path.join(d, 'ps'), [(('2', '+'), ('2', '+'), 'ALLELE', 1, ['F.0'])], PW)
        assert open(os.path.join(d, 'ps', 'family.panel_sites.tsv')).read().splitlines()[1] == 'ALLELE\tF.0\t2\t8\t3\t5'
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) >= 2 and a[0] == 'g2g':
        G = Graph(a[1], '--node-pairs' not in a, '--near-ends' in a, '--by-column' in a); write(os.path.join(a[1], 'g2g.tsv'), G2G, g2g(G)); print(f'{a[1]}: {len(G.copies)} copies, {len(G.spliced)} spliced')
    elif len(a) >= 2 and a[0] == 'g2s':
        G = Graph(a[1], '--node-pairs' not in a, '--near-ends' in a, '--by-column' in a); truth = gtf_tx(a[a.index('--truth') + 1]) if '--truth' in a else None
        rows, models = g2s(G, truth, '--direct' in a); write(os.path.join(a[1], 'g2s.tsv'), G2S, rows)
        with open(os.path.join(a[1], 'g2s.gtf.tmp'), 'w') as f:
            for t, n, src, can, ex in models:
                for s, e in ex: f.write(f'{t}\tgraph_compare\texon\t{s + 1}\t{e}\t.\t+\t.\ttranscript_id "{n}"; carried_from "{src}"; canonical "{int(can)}";\n')
        os.replace(os.path.join(a[1], 'g2s.gtf.tmp'), os.path.join(a[1], 'g2s.gtf'))
        print(f'{a[1]}: {len(rows)} copies, {len(models)} carried chains, {G.repeat} own junctions on repeated nodes')
    elif len(a) >= 3 and a[0] == 'junctions': print(f"{a[1]}: {len(junction_table(a[1], a[2], '--near-ends' in a))} junctions -> {a[2]}")
    elif len(a) >= 5 and a[0] == 'stage':
        opt = lambda k, d=None: a[a.index(k) + 1] if k in a else d
        stage(a[1], a[2], a[3], a[4], opt('--extra'), set(opt('--only').split(',')) if opt('--only') else None, int(opt('--max-copies', 200)), '--node-pairs' not in a, '--near-ends' in a, '--by-column' in a, opt('--retro'))
    else: sys.exit(__doc__)

#!/usr/bin/env python3
"""PSVs of a family as bubbles of its variation graph, coloured by copy; reads assigned by the colours they carry (row 2133).

  psv_colors.py sites GRAPH.gfa [PLACES.tsv]              -> one line per fixed bubble: flank nodes, allele sequence = places
  psv_colors.py calls GRAPH.gfa READS.gaf [PLACES.tsv]    -> read, called place, places it beats
  psv_colors.py --selftest
  (the test of row 2133 runs through bench/copies_truth/fixed_sites.py with FS_GRAPH=1; seqwish, minimap2, GraphAligner on PATH)

GRAPH.gfa: one path per copy (seqwish output, the graphs of gene_graph.py / family_splicing.py / blocks_units.py famgraph).
PLACES.tsv: path <tab> place; several paths of one place are its haplotypes. Without it every path is its own place.
A SITE is a substitution bubble: flank nodes a, b with single nodes x between them on the paths (a, x, b), all x of one
length. A path going from a to b directly or through several nodes carries no allele there: insertions and deletions
are never read (row 2111: a read lacking an exon looks like the copy whose model lacks it).
Two filters are on by default (row 2133 amendment V: 1.59 x the reads of the anchor form at the same number of wrong calls on
133 unseen families; without them three times the wrong calls): a site must be an ultrabubble of `vg snarls` (vg on PATH;
PSV_VG=0 turns it off) and a site on a node that one path visits twice, a folded repeat, is not read (PSV_UNFOLDED=0).
A place is known at a site with >= PSV_MINHAP paths there (default 1) and constant when they agree; a site is FIXED when
two constant places differ. The call rule is fixed_sites.call(): the one place that wins against every place it shares a
fixed site with, on >= 2 sites.
shortcut: two neighbouring substitutions give one bubble per neighbour allele, so site counts run high; chop the graph
to 1 bp nodes and key by position if counts are ever quoted against a column method.
shortcut: a read base that matches no allele goes to the allele GraphAligner chose; read the base from the GAF cs tag
if error-tolerant calls on noisy reads are wanted.

Row 2251, bases that NO copy carries (the graph form of rows 1983 / 2010: sequences a reference lacks, errors apart):
  psv_colors.py novel DET.tsv LOCI.gtf GENOME.fa READS.bam OUT_DIR [--threads N] [--min-primaries 10] [--whole FLANK [--junctions MIN_READS]]
  psv_colors.py branches CALLS.tsv OUT_DIR       (CALLS.tsv of linked_divergence.py --calls) -> the calls as graph branches
--whole FLANK (row 2259): the graph also holds each WHOLE locus (introns, FLANK bases each side) as a path, the joined
exons tied to it base for base; a read's place is the whole locus. Without it the graph is row 2251's.
--junctions MIN_READS (with --whole): an edge for every intron of the GTF's transcripts and every intron that at least
MIN_READS primaries of the group show in READS.bam (annotated or not), inside a locus.
DET.tsv = locus_sequences.py --names (group, loci, primary_names). Per group: each locus = its exons merged and joined
(one path, N left out) -> build() -> the group's primaries on the graph by GraphAligner (every piece of a read that does
not overlap a better one). A read base that differs from its node is compared with the other alleles of the node's
bubble: equal to one = another copy's base, not reported; else UNMATCHED (off a bubble every mismatch is). Unmatched
bases, short indels and the covered stretches go, in graph coordinates (the alleles of a bubble share one), to IsoCon's
test (recurrence_test.decide) per place (the path a read covers most) and exon chain; the sequences it keeps are written
as OUT_DIR/dump.tsv in the format of locus_sequences.py --dump (locus = the group, so linked_divergence.py merges and
judges them over the whole graph; span = median aligned length of the sequence's reads), dump.bubbles.tsv (the same
sequences, only the unmatched bases at PSV bubbles) and cands.tsv (every candidate before the test, kept or not).
shortcut: an insertion or deletion is keyed where the walk meets it, so the two strands of a node key it one base apart;
reads of a group walk their locus one way. Turn the key to the node's strand if both ways are ever mixed.
shortcut: deletions of >= 20 bases (a skipped exon of the joined path) are left uncovered, never a variant."""
import sys, os, re, subprocess, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'copies_truth'))
FLIP = {'+': '-', '-': '+', '>': '<', '<': '>'}

def gfa(path):                                                  # -> {node: sequence}, {path: [(node, '+' or '-')]}
    seq, P = {}, {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'S': seq[f[1]] = f[2]
        elif f[0] == 'P': P[f[1]] = [(x[:-1], x[-1]) for x in f[2].split(',')]
    return seq, P

def triples(walk):
    """(a, x, b) of a walk, each turned to one orientation of its flank pair so both strands give the same site"""
    for a, x, b in zip(walk, walk[1:], walk[2:]):
        r = ((b[0], FLIP[b[1]]), (x[0], FLIP[x[1]]), (a[0], FLIP[a[1]]))
        yield (a, x, b) if (a, b) <= (r[0], r[2]) else r

def ultrabubbles(g):
    """the flank pairs of vg's own ultrabubbles (`vg snarls`; row 2133 amendment V); PSV_VG=0: None = no such filter"""
    if os.environ.get('PSV_VG') == '0': return None
    import json
    sn = subprocess.run(['vg', 'snarls', g], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True).stdout
    out = set(); side = lambda v: (str(v['node_id']), '-' if v.get('backward') else '+')
    for l in subprocess.run(['vg', 'view', '-Rj', '-'], input=sn, stdout=subprocess.PIPE, check=True).stdout.decode().splitlines():
        j = json.loads(l)
        if j.get('type') == 1:
            a, b = side(j['start']), side(j['end']); r = ((b[0], FLIP[b[1]]), (a[0], FLIP[a[1]])); out.add((a, b) if (a, b) <= r else r)
    return out

def site_colors(seq, paths, place=None, unfolded=os.environ.get('PSV_UNFOLDED') != '0', snarls=None):
    """-> {(a, b): {place: Counter(allele node)}}, equal-length alleles only. unfolded (row 2133 amendment): no site on a
    node that one path visits twice: there the graph has folded a repeat and a bubble mixes its units"""
    col = collections.defaultdict(lambda: collections.defaultdict(collections.Counter)); twice = set()
    for n, w in paths.items():
        if unfolded: twice |= {x for x, k in collections.Counter(x for x, _ in w).items() if k > 1}
        for a, x, b in triples(w): col[(a, b)][(place or {}).get(n, n)][x] += 1
    return {k: pb for k, pb in col.items() if len({len(seq[x[0]]) for v in pb.values() for x in v}) == 1 and (snarls is None or k in snarls)
            and not ({k[0][0], k[1][0]} | {x[0] for v in pb.values() for x in v}) & twice}

def read_alleles(gaf, sites):                                   # -> {read: {site: allele node}}, the alignment with the most matches per read
    best = {}
    for l in open(gaf):
        f = l.split('\t')
        if l[0] == '@' or f[5] == '*': continue                    # vg giraffe: header lines, unaligned reads
        if f[0] not in best or int(f[9]) > best[f[0]][0]: best[f[0]] = (int(f[9]), f[5])
    R = {}
    for q, (_, p) in best.items():
        w = [(n, '+' if o == '>' else '-') for o, n in re.findall(r'([<>])([^<>]+)', p)]
        R[q] = {(a, b): x for a, x, b in triples(w) if (a, b) in sites}
    return R

def build(fa, d, threads=str(os.cpu_count() or 4), tie=None):   # all against all, the best record per ordered pair -> D/graph.gfa; tie = (FASTA of every sequence, exact PAF lines) adds sequences tied to those of fa
    raw = subprocess.run(['minimap2', '-cx', 'asm20', '-X', '-N', '100000', '-p', '0.1', '-t', threads, fa, fa], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True, text=True).stdout
    best = {}
    for l in raw.splitlines():
        f = l.split('\t')
        if (f[0], f[5]) not in best or int(f[9]) > int(best[(f[0], f[5])].split('\t')[9]): best[(f[0], f[5])] = l
    open(f'{d}/graph.paf', 'w').write(''.join(l + '\n' for l in list(best.values()) + (tie[1] if tie else [])))
    subprocess.run(['seqwish', '-t', threads, '-s', os.path.abspath(tie[0] if tie else fa), '-p', 'graph.paf', '-g', 'graph.gfa'], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)   # its temporary files go to the working directory
    return f'{d}/graph.gfa'

def align(g, reads, gaf, threads=str(os.cpu_count() or 4)):
    """reads onto the graph -> GAF in the graph file's node names. PSV_ALIGNER=giraffe (row 2133 amendment W): vg giraffe's
    long-read mode (one alignment per read) in place of GraphAligner"""
    if os.environ.get('PSV_ALIGNER') == 'giraffe':
        x = gaf + '.idx'
        subprocess.run(['vg', 'autoindex', '--workflow', 'lr-giraffe', '-g', g, '-p', x, '-t', threads], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        with open(gaf, 'w') as o: subprocess.run(['vg', 'giraffe', '-b', 'hifi', '--named-coordinates', '-Z', x + '.giraffe.gbz', '-f', reads, '-o', 'gaf', '-t', threads], stdout=o, stderr=subprocess.DEVNULL, check=True)
        return gaf
    subprocess.run(['GraphAligner', '-g', g, '-f', reads, '-a', gaf, '-x', 'vg', '-t', threads], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    return gaf

COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
BIGDEL = 20

def flat_loci(gtf):                                             # -> {locus: (contig, strand, merged exons [(start0, end)])}
    ex = collections.defaultdict(list); meta = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        g = f[8].split('gene_id "')[1].split('"')[0]; ex[g].append((int(f[3]) - 1, int(f[4]))); meta[g] = (f[0], f[6])
    out = {}
    for g, v in ex.items():
        m = []
        for a, b in sorted(v):
            if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
            else: m.append([a, b])
        out[g] = (*meta[g], m)
    return out

def write_loci(F, loci, names, fa):
    """the joined exons of each locus in transcript order -> FASTA; {locus: [exon lengths]} (N left out, empty loci too)"""
    ex = {}
    with open(fa, 'w') as w:
        for g in names:
            if g not in loci: continue
            c, s, m = loci[g]; parts = [F.fetch(c, a, b).upper().replace('N', '') for a, b in m]
            if s == '-': parts = [x.translate(COMP)[::-1] for x in reversed(parts)]
            parts = [x for x in parts if x]
            if sum(map(len, parts)) >= 50: w.write(f">{g}\n{''.join(parts)}\n"); ex[g] = [len(x) for x in parts]
    return ex

def gtf_junctions(gtf):                                         # -> {locus: {(intron start0, intron end)}} of every transcript
    ex = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'exon' or 'transcript_id "' not in f[8]: continue
        ex[(f[8].split('gene_id "')[1].split('"')[0], f[8].split('transcript_id "')[1].split('"')[0])].append((int(f[3]) - 1, int(f[4])))
    out = collections.defaultdict(set)
    for (g, _), v in ex.items():
        v.sort(); out[g] |= {(a[1], b[0]) for a, b in zip(v, v[1:]) if b[0] > a[1]}
    return out

def write_whole(F, loci, names, fa, allfa, flank, junc=None, seen=()):
    """row 2259: the joined exons of each locus as `x:LOCUS` -> FASTA fa (for the all-against-all, as write_loci); those
    plus the WHOLE locus (first exon - flank to last exon + flank, N left out) -> allfa; {locus: [exon (start, end) on its
    whole path]} and the exact PAF lines tying every joined exon to its place in the whole locus. junc {locus: introns} and
    seen [(contig, intron start0, end)] (--junctions): every such intron inside the locus becomes an edge, through a short
    path `j:LOCUS:N` = 20 bases before + 20 after it, tied exactly"""
    ex = {}; paf = []; JF = 20
    with open(fa, 'w') as w, open(allfa, 'w') as wa:
        for g in names:
            if g not in loci: continue
            c, s, m = loci[g]; S = max(0, m[0][0] - flank); raw = F.fetch(c, S, m[-1][1] + flank).upper(); whole = raw.replace('N', ''); L = len(whole)
            off = lambda p: p - S - raw.count('N', 0, p - S)
            iv = [(off(a), off(b)) for a, b in m]; iv = [(a, b) for a, b in iv if b > a]
            if s == '-': whole = whole.translate(COMP)[::-1]; iv = [(L - b, L - a) for a, b in reversed(iv)]
            J = sum(b - a for a, b in iv)
            if J < 50: continue
            w.write(f">x:{g}\n{''.join(whole[a:b] for a, b in iv)}\n"); wa.write(f">{g}\n{whole}\n>x:{g}\n{''.join(whole[a:b] for a, b in iv)}\n"); ex[g] = iv; q = 0
            for a, b in iv: paf.append(f'x:{g}\t{J}\t{q}\t{q + b - a}\t+\t{g}\t{L}\t{a}\t{b}\t{b - a}\t{b - a}\t60\tcg:Z:{b - a}='); q += b - a
            if junc is None: continue
            E = m[-1][1] + flank; have = {(a[1], b[0]) for a, b in zip(m, m[1:])}
            for k, (d, a) in enumerate(sorted((set(junc.get(g, ())) | {(x, y) for cc, x, y in seen if cc == c and S <= x < y <= E}) - have)):
                if not S <= d < a <= E: continue
                x, y = (off(d), off(a)) if s != '-' else (L - off(a), L - off(d)); lf = whole[max(0, x - JF):x]; rt = whole[y:y + JF]
                if not lf or not rt or y <= x: continue
                n = f'j:{g}:{k}'; wa.write(f'>{n}\n{lf}{rt}\n'); T = len(lf) + len(rt)
                paf.append(f'{n}\t{T}\t0\t{len(lf)}\t+\t{g}\t{L}\t{x - len(lf)}\t{x}\t{len(lf)}\t{len(lf)}\t60\tcg:Z:{len(lf)}='); paf.append(f'{n}\t{T}\t{len(lf)}\t{T}\t+\t{g}\t{L}\t{y}\t{y + len(rt)}\t{len(rt)}\t{len(rt)}\t60\tcg:Z:{len(rt)}=')
    return ex, paf

def coords(seq, sites):
    """-> lin {node: start in one line of all nodes}, canon {allele node: (node its bubble is keyed on, turned)},
    alts {allele node: [(other allele node, turned against it)]}"""
    lin = {}; t = 0
    for n in sorted(seq, key=lambda x: (len(x), x)): lin[n] = t; t += len(seq[n]) + 1
    canon, alts = {}, {}
    for pb in sites.values():
        al = sorted({x for v in pb.values() for x in v})
        if len(al) < 2 or any(x[0] in canon for x in al): continue
        for x in al: canon[x[0]] = (al[0][0], x[1] != al[0][1]); alts[x[0]] = [(y[0], y[1] != x[1]) for y in al if y != x]
    return lin, canon, alts

def gaf_records(gaf):                                           # read -> its alignments, best first, none overlapping a better one on the read
    by = collections.defaultdict(list)
    for l in open(gaf):
        f = l.rstrip('\n').split('\t')
        if l[0] == '@' or f[5] == '*' or f[4] != '+': continue
        cg = next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), None)
        if cg: by[f[0]].append((int(f[9]), int(f[2]), int(f[3]), f[5], int(f[7]), cg))
    for q, v in by.items():
        keep = []
        for r in sorted(v, reverse=True):
            if all(min(r[2], k[2]) - max(r[1], k[1]) <= 0.1 * (r[2] - r[1]) for k in keep): keep.append(r)
        yield q, keep

def observe(rec, rs, seq, lin, canon, alts):
    """one alignment of a read (sequence rs) -> variants {(position, kind, alt)}, covered [(node, from, to)] on the nodes'
    own strand, {substitution: read offset}, the variants at a PSV bubble, {indel: length of the run it sits in}"""
    import bisect
    _, qp, _, path, pp, cg = rec
    w = [(n, o) for o, n in re.findall(r'([<>])([^<>]+)', path)]; cum = [0]
    for n, _ in w: cum.append(cum[-1] + len(seq[n]))
    ps = ''.join(seq[n] if o == '>' else seq[n].translate(COMP)[::-1] for n, o in w)
    def at(p):                                                  # path offset -> node, offset on its strand, walked backwards
        k = min(bisect.bisect_right(cum, p) - 1, len(w) - 1); n, o = w[k]; off = p - cum[k]
        return (n, len(seq[n]) - 1 - off, True) if o == '<' else (n, off, False)
    def key(n, off, rev):                                       # the same place on the node the bubble is keyed on
        if n in canon:
            c, fl = canon[n]
            if fl: off, rev = len(seq[n]) - 1 - off, not rev
            n = c
        return lin[n] + off, rev
    def run(p):
        b = ps[p] if p < len(ps) else 'N'; i = j = p
        while i > 0 and ps[i - 1] == b: i -= 1
        while j + 1 < len(ps) and ps[j + 1] == b: j += 1
        return j - i + 1
    V = set(); cov = []; vq = {}; bub = set(); mult = {}
    def cover(p, n):
        k = min(bisect.bisect_right(cum, p) - 1, len(w) - 1)
        while n > 0:
            m = min(n, cum[k + 1] - p); nd, o = w[k]; off = p - cum[k]; L = len(seq[nd])
            cov.append((nd, off, off + m) if o == '>' else (nd, L - off - m, L - off)); p += m; n -= m; k += 1
    for n, op in ((int(x), o) for x, o in re.findall(r'(\d+)([=XIDM])', cg)):
        if op in '=M': cover(pp, n); pp += n; qp += n
        elif op == 'X':
            cover(pp, n)
            for i in range(n):
                nd, off, rev = at(pp + i); b = rs[qp + i]; fb = b.translate(COMP) if rev else b
                if any(seq[y][len(seq[y]) - 1 - off if fl else off].translate(COMP if fl else {}) == fb for y, fl in alts.get(nd, ())): continue   # another copy's base
                p, r2 = key(nd, off, rev); k = (p, 'S', b.translate(COMP) if r2 else b); V.add(k); vq[k] = qp + i
                if nd in canon: bub.add(k)
            pp += n; qp += n
        elif op == 'I':
            nd, off, rev = at(min(pp, cum[-1] - 1)); k = (key(nd, off, rev)[0], 'I', rs[qp:qp + n]); V.add(k); mult[k] = run(min(pp, len(ps) - 1)); qp += n
        elif op == 'D':
            if n < BIGDEL: nd, off, rev = at(pp); k = (key(nd, off, rev)[0], 'D', n); V.add(k); mult[k] = run(pp)
            pp += n
    return V, cov, vq, bub, mult

_N = {}
def _one(item): return _N['one'](item)

def novel(g, gaf, reads, exons, group, sites=None, threads=1):
    """one group's graph and its reads' alignments -> dump lines, the same with bubble sites only, candidate lines, tested
    and skipped cells. exons {path: [exon lengths] or [exon (start, end) on the path]} gives the exon chain of a read on its
    place; only the paths named there are places (row 2259: the whole loci, not their joined exons)"""
    import bisect, statistics
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'copies_families')); import recurrence_test as R
    seq, paths = gfa(g)
    if sites is None: sites = site_colors(seq, paths, snarls=ultrabubbles(g))
    lin, canon, alts = coords(seq, sites); on = collections.defaultdict(dict)
    exons = {p: v if not v or isinstance(v[0], tuple) else [(sum(v[:i]), sum(v[:i + 1])) for i in range(len(v))] for p, v in exons.items()}
    for p, w in paths.items():
        if exons and p not in exons: continue
        t = 0
        for n, o in w: on[n].setdefault(p, (t, o)); t += len(seq[n])
    RS = {}
    for l in open(reads):
        if l[0] == '>': q = l[1:].split()[0]
        else: RS[q] = l.strip()
    obs = {}; cell = collections.defaultdict(dict)
    def one(item):
        q, recs = item
        V, cov, vq, bub, mult = set(), [], {}, set(), {}
        for r in recs:
            a = observe(r, RS[q], seq, lin, canon, alts); V |= a[0]; cov += a[1]; vq.update(a[2]); bub |= a[3]; mult.update(a[4])
        share = collections.Counter()
        for n, a, b in cov:
            for p in on[n]: share[p] += b - a
        if not share: return None
        place = min(share, key=lambda p: (-share[p], p)); ex = exons.get(place, []); ends = [e for _, e in ex]; touch = collections.Counter()
        for n, a, b in cov:
            if place not in on[n]: continue
            t, o = on[n][place]; lo = t + (a if o == '+' else len(seq[n]) - b); hi = lo + b - a
            e = bisect.bisect_right(ends, lo)
            while e < len(ex) and ex[e][0] < hi: touch[e] += min(hi, ex[e][1]) - max(lo, ex[e][0]); e += 1
        es = sorted(e for e, k in touch.items() if k >= 10)
        blocks = sorted((key[0], key[0] + b - a) for n, a, b in cov for key in [(lin[canon[n][0]] + (len(seq[n]) - b if canon[n][1] else a),) if n in canon else (lin[n] + a,)])
        return q, (V, blocks, vq, bub, mult, sum(b - a for n, a, b in cov)), place, tuple(zip(es, es[1:]))
    _N['one'] = one
    if threads > 1:          # a deep group: its reads on every thread (row 2266: 42 minutes on one)
        import multiprocessing
        with multiprocessing.get_context('fork').Pool(threads) as pool: out = pool.map(_one, gaf_records(gaf), chunksize=200)
    else: out = map(one, gaf_records(gaf))
    for x in out:
        if x: obs[x[0]] = x[1]; cell[x[2]][x[0]] = x[3]
    tok = lambda y: f'{y[0] + 1}{y[1]}{y[2]}'; dump, dumpb, cands = [], [], []; tested = skipped = 0
    for place in sorted(cell):
        iso, _ = R.by_isoform(cell[place])
        for ci, ch in enumerate(sorted(iso), 1):
            sub = {q: obs[q][:2] for q in iso[ch]}; mult = {}; bub = set()
            for q in iso[ch]: mult.update(obs[q][4]); bub |= obs[q][3]
            sup = collections.Counter(x for v, _ in sub.values() for x in v)
            if len({frozenset(x for x in v if sup[x] >= 2) for v, _ in sub.values()}) > 1000: skipped += 1; continue          # reads that differ in their recurring variants differ in pattern: decide() would skip this cell, after a table of every read x site (480,000 reads took 250 GB)
            cs, _, _ = R.decide(sub, mult, 0.01, 5, 1000)
            if cs is None: skipped += 1; continue
            tested += 1; kept = {frozenset(x['pat'].items()) for x in cs}
            for x in cs:
                if len(x['reads']) < 3: continue
                span = int(statistics.median(obs[q][5] for q in x['reads'])); head = f"{group}\t{place}:{ci}\t{len(sub)}\t{len(x['reads'])}\t"
                tail = f"\t{','.join(tok(y) for y in sorted(x['pat'])) or '.'}\t{'NA' if x['p'] is None else format(x['p'], '.3g')}\t{','.join(sorted(x['reads']))}\t{span}\n"
                on_ = [y for y in sorted(x['pat']) if x['pat'][y]]
                dump.append(head + (','.join(map(tok, on_)) or 'reference') + tail); dumpb.append(head + (','.join(tok(y) for y in on_ if y in bub) or 'reference') + tail)
            pre, _, _ = R.decide(sub, mult, 2.0, 5, 1000)          # alpha above 1: no candidate is folded, every one is listed with its p
            for i, x in enumerate(pre or ()):
                S = [y for y in sorted(x['pat']) if x['pat'][y] and y[1] == 'S']
                if len(x['reads']) < 3 or not S: continue
                reps = sorted(x['reads'], key=lambda q: (-obs[q][5], q))[:5]
                cands.append(f"{group}\t{place}:{ci}:{i}\t{len(x['reads'])}\t{int(frozenset(x['pat'].items()) in kept)}\t{'NA' if x['p'] is None else format(x['p'], '.3g')}\t{','.join(tok(y) + ('b' if y in bub else '') for y in S)}\t"
                             + ';'.join(q + ':' + '|'.join(str(obs[q][2].get(y, -1)) for y in S) for q in reps) + '\n')
    return dump, dumpb, cands, tested, skipped, len(RS), len(obs), sum(len(RS[q]) for q in obs), sum(o[5] for o in obs.values())

def _group(job):
    """one group in its own folder: loci.fa, graph.gfa, reads.gaf -> novel(); a group whose graph cannot be built gives nothing"""
    import pysam
    d, name, loci, threads = job; fa = f'{d}/loci.fa'
    try:
        W = _J.get('whole'); tie = None
        if W is None: ex = write_loci(pysam.FastaFile(_J['fasta']), _J['loci'], loci, fa)
        else:
            mj = _J.get('junc'); seen = [(c, int(x), int(y)) for c, x, y, k in (l.split('\t') for l in open(f'{d}/junctions.tsv')) if int(k) >= mj] if mj is not None else ()
            ex, paf = write_whole(pysam.FastaFile(_J['fasta']), _J['loci'], loci, fa, f'{d}/all.fa', W, _J.get('gj') if mj is not None else None, seen); tie = (f'{d}/all.fa', paf)
        if not ex or not os.path.exists(f'{d}/reads.fa'): return name, None, 'no locus sequence' if not ex else 'no reads'
        if not os.path.exists(f'{d}/graph.gfa'):
            if len(ex) > 1 or tie: build(fa, d, threads, tie)
            if not tie and (len(ex) == 1 or not os.path.getsize(f'{d}/graph.gfa')):          # one locus: its own path
                with open(f'{d}/graph.gfa', 'w') as w: [w.write(f'S\t{i}\t{s}\n') for i, s in enumerate((l.strip() for l in open(fa) if l[0] != '>'), 1)]; [w.write(f'P\t{g}\t{i}+\t*\n') for i, g in enumerate(ex, 1)]
        if not os.path.exists(f'{d}/reads.gaf'): align(f'{d}/graph.gfa', f'{d}/reads.fa', f'{d}/reads.tmp.gaf', threads); os.replace(f'{d}/reads.tmp.gaf', f'{d}/reads.gaf')
        return name, novel(f'{d}/graph.gfa', f'{d}/reads.gaf', f'{d}/reads.fa', ex, name, threads=int(threads)), ''
    except Exception as e: return name, None, f'{type(e).__name__}: {e}'[:300]

_J = {}
def novel_run(det, gtf, fasta, bam, out, threads=8, min_primaries=10, big=20000, whole=None, junc=None):
    import pysam, csv, multiprocessing, hashlib
    csv.field_size_limit(1 << 40); os.makedirs(out, exist_ok=True); of = {}; jobs = []
    for r in csv.DictReader(open(det), delimiter='\t'):
        ns = r['primary_names'].split(',') if r['primary_names'] else []
        if len(ns) < min_primaries: continue
        d = f"{out}/g/{hashlib.md5(r['group'].encode()).hexdigest()[:2]}/{r['group']}"; os.makedirs(d, exist_ok=True); jobs.append((d, r['group'], r['loci'].split(','), len(ns)))
        if not os.path.exists(d + '/reads.fa') or (junc is not None and not os.path.exists(d + '/junctions.tsv')):
            for q in ns: of[q] = d
    buf = collections.defaultdict(list); seen = set(); jn = collections.defaultdict(collections.Counter)
    def flush(d): open(d + '/reads.fa.part', 'a').write(''.join(buf.pop(d)))
    if of:
        for r in pysam.AlignmentFile(bam, threads=4):
            if r.is_secondary or r.is_supplementary or r.query_name not in of or r.query_name in seen or not r.query_sequence: continue
            seen.add(r.query_name); d = of[r.query_name]; x = r.query_sequence.upper(); buf[d].append(f'>{r.query_name}\n{x.translate(COMP)[::-1] if r.is_reverse else x}\n')          # as sequenced, like samtools fasta
            if len(buf[d]) >= 2000: flush(d)
            if junc is not None:
                p = r.reference_start
                for o, n in r.cigartuples:
                    if o == 3: jn[d][(r.reference_name, p, p + n)] += 1
                    if o in (0, 2, 3, 7, 8): p += n
        for d in list(buf): flush(d)
        for d in set(of.values()):
            if os.path.exists(d + '/reads.fa.part'): os.replace(d + '/reads.fa.part', d + '/reads.fa')
            if junc is not None: open(d + '/junctions.tsv', 'w').write(''.join(f'{c}\t{x}\t{y}\t{k}\n' for (c, x, y), k in sorted(jn[d].items())))
    _J.update(fasta=fasta, loci=flat_loci(gtf), whole=whole, junc=junc, gj=gtf_junctions(gtf) if junc is not None else None); jobs.sort(key=lambda j: -j[3]); res = []
    res += [_group((d, n, l, str(threads))) for d, n, l, k in jobs if k >= big]          # deep groups one at a time on every thread
    with multiprocessing.get_context('fork').Pool(threads) as pool: res += pool.map(_group, [(d, n, l, '1') for d, n, l, k in jobs if k < big], chunksize=1)
    head = 'locus\tisoform\tisoform_reads\treads\talleles\tsites_covered\tp\tread_names\tspan\n'; T = S = 0
    with open(out + '/dump.tsv', 'w') as a, open(out + '/dump.bubbles.tsv', 'w') as b, open(out + '/cands.tsv', 'w') as c, open(out + '/groups.tsv', 'w') as gq:
        a.write(head); b.write(head); c.write('group\tcandidate\treads\tkept\tp\tsubstitutions\tread:offsets\n'); gq.write('group\tcells_tested\tcells_skipped\treads\treads_aligned\tbases_of_aligned_reads\tbases_aligned\tnote\n')
        for n, r, note in sorted(res, key=lambda x: x[0]):
            if r: a.writelines(r[0]); b.writelines(r[1]); c.writelines(r[2]); T += r[3]; S += r[4]
            gq.write(n + '\t' + '\t'.join(map(str, r[3:] if r else [0] * 6)) + f'\t{note}\n')
    print(f'novel: {len(jobs)} groups, {sum(r is None for _, r, _ in res)} without a graph or reads, cells tested {T}, skipped (over 1000 patterns) {S} -> {out}/dump.tsv')

def branches(calls, out):
    """the calling clusters of linked_divergence.py --calls -> group, reads, node:offset:kind:alt of every linked site"""
    import csv, bisect, hashlib
    csv.field_size_limit(1 << 40)
    for r in csv.DictReader(open(calls), delimiter='\t'):
        seq, _ = gfa(f"{out}/g/{hashlib.md5(r['group'].encode()).hexdigest()[:2]}/{r['group']}/graph.gfa"); lin, _, _ = coords(seq, {})
        st = sorted((v, n) for n, v in lin.items()); br = []
        for t in filter(None, r['sites'].split(',')):
            m = re.match(r'(\d+)([SID])(.*)', t); v, n = st[bisect.bisect_right(st, (int(m.group(1)) - 1, '~' * 99)) - 1]; br.append(f'{n}:{int(m.group(1)) - 1 - v}:{m.group(2)}:{m.group(3)}')
        print(r['group'], r['kind'], r['reads'], ','.join(br), r['read_names'], sep='\t')

def main(cmd, g, *rest):
    import fixed_sites as FS
    seq, paths = gfa(g); pl = rest[-1] if rest and (cmd == 'sites' or len(rest) == 2) else None
    place = dict(l.rstrip('\n').split('\t')[:2] for l in open(pl)) if pl else None
    fixed = FS.fixed_of(site_colors(seq, paths, place, snarls=ultrabubbles(g)), int(os.environ.get('PSV_MINHAP', 1)))[0]
    if cmd == 'sites':
        for (a, b), pb in sorted(fixed.items()):
            by = collections.defaultdict(list)
            for p, x in pb.items(): by[x].append(p)
            print(a[0] + a[1], b[0] + b[1], *(f"{seq[x[0]]}{'' if x[1] == '+' else '(rc)'}={','.join(sorted(v))}" for x, v in sorted(by.items())), sep='\t')
    elif cmd == 'calls':
        for q, cols in read_alleles(rest[0], fixed).items():
            p, beat = FS.call(cols, fixed)
            if p is not None: print(q, p, ','.join(beat), sep='\t')
    else: sys.exit(__doc__)

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        import tempfile, fixed_sites as FS
        with tempfile.TemporaryDirectory() as d:
            # c1 ACGTA / c2 ACCTA / c3 AC-TA (deletion) ; second site T/G further on ; c4 walks the graph backwards
            open(d + '/g.gfa', 'w').write('S\t1\tAC\nS\t2\tG\nS\t3\tC\nS\t4\tTA\nS\t5\tT\nS\t6\tG\nS\t7\tCC\n'
                'P\tc1\t1+,2+,4+,5+,7+\t*\nP\tc2\t1+,3+,4+,6+,7+\t*\nP\tc3\t1+,4+,5+,7+\t*\nP\tc4\t7-,6-,4-,3-,1-\t*\n')
            open(d + '/r.gaf', 'w').write('r1\t9\t0\t9\t+\t>1>2>4>5>7\t9\t0\t9\t9\t9\t60\nr2\t9\t0\t9\t+\t<7<6<4<3<1\t9\t0\t9\t9\t9\t60\n'
                'r2\t9\t0\t5\t+\t>1>2>4\t9\t0\t5\t5\t5\t60\nr3\t8\t0\t8\t+\t>1>4>5>7\t8\t0\t8\t8\t8\t60\n')
            seq, paths = gfa(d + '/g.gfa'); col = site_colors(seq, paths); fixed = FS.fixed_of(col, 1)[0]
            s1, s2 = (('1', '+'), ('4', '+')), (('4', '+'), ('7', '+'))
            assert set(fixed) == {s1, s2}, fixed
            assert fixed[s1] == {'c1': ('2', '+'), 'c2': ('3', '+'), 'c4': ('3', '+')} and 'c3' not in fixed[s1]       # the deletion is not an allele; the reverse path is read
            assert fixed[s2] == {'c1': ('5', '+'), 'c3': ('5', '+'), 'c2': ('6', '+'), 'c4': ('6', '+')}
            R = read_alleles(d + '/r.gaf', fixed)
            assert R['r1'] == {s1: ('2', '+'), s2: ('5', '+')} and R['r2'] == {s1: ('3', '+'), s2: ('6', '+')} and R['r3'] == {s2: ('5', '+')}
            assert FS.call(R['r1'], fixed) == ('c1', ('c2', 'c4'))                       # c1 alone carries G then T; c3 never differs from it at a site
            assert FS.call(R['r3'], fixed) == (None, ())                                # one site: under the support bar
            hap = site_colors(seq, paths, {'c1': 'X', 'c3': 'X', 'c2': 'Y', 'c4': 'Y'})
            assert set(FS.fixed_of(hap, 2)[0]) == {s2}                                  # site 1: place X is seen on one haplotype only
            fold = dict(paths, c5=[('4', '+'), ('5', '+'), ('7', '+'), ('4', '+'), ('6', '+'), ('7', '+')])   # c5 walks the second bubble twice: a folded repeat
            assert s2 in site_colors(seq, fold, unfolded=False) and not site_colors(seq, fold, unfolded=True)   # node 4 flanks both sites
            assert set(site_colors(seq, paths, snarls={s2})) == {s2}
            seq['3'] = 'CC'; assert set(site_colors(seq, paths)) >= {s2} and s1 not in site_colors(seq, paths)   # unequal alleles: not a site
            # row 2251: a base no copy carries. Alleles GA / CT between AC..(40) and (40)..; x reads carry GT at the bubble
            # (T = the other allele's base: not reported), y reads carry TA (T matches no allele) and a second base off the bubble
            L, Rr = 'ACGTTGCAAGGCTTAACCGGATATCGCGTTAACCGGTTAA', 'TTGGCCAATCGATCGGCTAGCTAGGATCCTTAAGGCCTTAG'
            open(d + '/n.gfa', 'w').write(f'S\t1\t{L}\nS\t2\tGA\nS\t3\tCT\nS\t4\t{Rr}\nP\tc1\t1+,2+,4+\t*\nP\tc2\t1+,3+,4+\t*\n')
            seq, paths = gfa(d + '/n.gfa'); st = site_colors(seq, paths); lin, canon, alts = coords(seq, st)
            assert canon == {'2': ('2', False), '3': ('2', False)} and alts['2'] == [('3', False)]
            V, cov, vq, bub, _ = observe((0, 0, 83, '>1>2>4', 0, '41=1X41='), L + 'GT' + Rr, seq, lin, canon, alts); assert not V and sum(b - a for _, a, b in cov) == 83
            y = L + 'TA' + Rr[:9] + 'C' + Rr[10:]; V, cov, vq, bub, _ = observe((0, 0, 83, '>1>2>4', 0, '40=1X10=1X31='), y, seq, lin, canon, alts)
            assert V == {(lin['2'], 'S', 'T'), (lin['4'] + 9, 'S', 'C')} and bub == {(lin['2'], 'S', 'T')} and vq[(lin['4'] + 9, 'S', 'C')] == 51
            yr = y.translate(COMP)[::-1]; V2 = observe((0, 0, 83, '<4<3<1', 0, '31=1X9=2X40='), yr, seq, lin, canon, alts)[0]
            assert V2 == V, V2          # walked backwards through the other allele: the same keys; the A beside the T is c1's base, not reported
            with open(d + '/r.fa', 'w') as w, open(d + '/n.gaf', 'w') as o:
                for i in range(12):
                    w.write(f'>y{i}\n{y}\n>x{i}\n{L}GA{Rr}\n'); o.write(f'y{i}\t83\t0\t83\t+\t>1>2>4\t83\t0\t83\t81\t83\t60\tcg:Z:40=1X10=1X31=\nx{i}\t83\t0\t83\t+\t>1>2>4\t83\t0\t83\t83\t83\t60\tcg:Z:83=\n')
            dump, dumpb, cands, tested, skipped, *_ = novel(d + '/n.gfa', d + '/n.gaf', d + '/r.fa', {'c1': [42, 41], 'c2': [42, 41]}, 'G', sites=st)
            f = [l.split('\t') for l in dump]; assert tested == 1 and sorted(x[4] for x in f) == sorted(['reference', f"{lin['2'] + 1}ST,{lin['4'] + 10}SC"]), f
            assert [x[4] for x in (l.split('\t') for l in dumpb) if x[4] != 'reference'] == [f"{lin['2'] + 1}ST"] and all(x[0] == 'G' and x[8].strip() == '83' for x in f)
            assert len(cands) == 1 and cands[0].split('\t')[3] == '1' and cands[0].split('\t')[5] == f"{lin['2'] + 1}STb,{lin['4'] + 10}SC" and 'y0:40|51' in cands[0], cands
        class _F:                                                   # row 2259: whole loci, exons tied to their places
            g = 'A' * 5 + 'CCCCCCCCCC' * 3 + 'NN' + 'GATTACAGAT' * 3 + 'T' * 40
            def fetch(self, c, x, y): return self.g[x:y]
        with tempfile.TemporaryDirectory() as d:
            lo = {'p': ('c', '+', [[5, 35], [37, 67]]), 'm': ('c', '-', [[5, 35], [37, 67]])}
            ex, paf = write_whole(_F(), lo, ['p', 'm', 'absent'], d + '/j.fa', d + '/a.fa', 3); A = dict(zip(*[iter(l.strip().lstrip('>') for l in open(d + '/a.fa'))] * 2))
            assert ex == {'p': [(3, 33), (33, 63)], 'm': [(3, 33), (33, 63)]} and len(A['p']) == 66 and A['m'] == A['p'].translate(COMP)[::-1], ex
            assert A['x:p'] == 'C' * 30 + 'GATTACAGAT' * 3 == ''.join(A['p'][a:b] for a, b in ex['p']) and A['x:m'] == A['x:p'].translate(COMP)[::-1] and len(paf) == 4
            assert paf[1].split('\t')[:9] == ['x:p', '60', '30', '60', '+', 'p', '66', '33', '63'] and paf[1].endswith('cg:Z:30=')
            ex, paf = write_whole(_F(), lo, ['p', 'm'], d + '/j.fa', d + '/a.fa', 3, {'p': {(15, 47), (35, 37)}}, [('c', 25, 57), ('z', 25, 57), ('c', 0, 57)]); A = dict(zip(*[iter(l.strip().lstrip('>') for l in open(d + '/a.fa'))] * 2))
            jp = [l.split('\t') for l in paf if l.startswith('j:p')]; jm = [l.split('\t') for l in paf if l.startswith('j:m')]
            assert A['j:p:0'] == A['p'][0:13] + A['p'][43:63] and [x[7:9] for x in jp] == [['0', '13'], ['43', '63'], ['3', '23'], ['53', '66']] and A['j:p:1'] == A['p'][3:23] + A['p'][53:66], (jp, A)   # the GTF's intron, the reads' intron; (35, 37) is already an edge; N shifts by 2
            assert len(jm) == 2 and A['j:m:0'] == A['m'][0:13] + A['m'][43:63] == (A['p'][3:23] + A['p'][53:66]).translate(COMP)[::-1], jm
        print('selftest ok')
    elif a[0] == 'novel':
        import argparse
        ap = argparse.ArgumentParser(prog='psv_colors.py novel'); [ap.add_argument(x) for x in ('det', 'gtf', 'fasta', 'bam', 'out')]; ap.add_argument('--threads', type=int, default=8); ap.add_argument('--min-primaries', type=int, default=10); ap.add_argument('--whole', type=int, default=None, metavar='FLANK'); ap.add_argument('--junctions', type=int, default=None, metavar='MIN_READS')
        n = ap.parse_args(a[1:])
        if n.junctions is not None and n.whole is None: sys.exit('--junctions needs --whole')
        novel_run(n.det, n.gtf, n.fasta, n.bam, n.out, n.threads, n.min_primaries, whole=n.whole, junc=n.junctions)
    elif a[0] == 'branches' and len(a) == 3: branches(a[1], a[2])
    elif len(a) >= 2: main(*a)
    else: sys.exit(__doc__)

#!/usr/bin/env python3
"""PSVs from many people's alleles: is a read's primary on the copy whose KNOWN ALLELES fit it best? (register 2604)

    panel_psv.py table GENES.tsv GENOME.fa OUT.panel_psv.tsv ALLELES.fa [...]   GENES.tsv and ALLELES.fa as `annot_expression.py genes / alleles` write them
    panel_psv.py label TABLE.tsv IN.bam OUT.tsv [--bam OUT.bam] [--threads N]   IN.bam sorted + indexed, minimap2 --eqx, with ms tags and secondaries
    panel_psv.py --selftest

One reference carries one person's version of every copy; another person's read of copy A can look more like the reference's copy B.
The table holds, per gene, the alleles seen AT THAT GENE'S POSITION in a panel of haplotypes (never assigned by similarity), as
substitutions and missing stretches against the reference exons. Per read: candidates = the primary and every place with
ms >= primary - 50 on another gene of the table. Primary v candidate, on the read bases both records align:
log-likelihood of a copy = log of the mean over its alleles (the reference is one) of exp(-L x mismatches), L = ln((1-e)/(e/3)), e = 0.005.
  moved      a candidate beats the primary by >= ln 99: the best one is the read's place
  supported  the primary beats every candidate by >= ln 99
  uncertain  neither (exact ties without a panel difference stay here)
A gene that fewer than a quarter of the panel's haplotypes carry an allele of is not judged (its own versions are not known: on the
development reads two thirds of the wrong moves left such genes): no move off it or onto it; verdict `no table`.
OUT.tsv: one row per read whose primary and at least one other place lie on genes of the table: read, verdict, gene / place / ms of the
primary, gene / place / ms of the best candidate, log ratio (candidate over primary). `supported` is among the table's genes only.
--bam: a copy of IN.bam, sorted and indexed, in which a moved read has its primary at the new place: flags, mapping quality, SEQ and
QUAL change sides, and its ms becomes the old primary's + 1 (else the old place, still the best ms, would seed again); the ms minimap2
gave is kept in the tag om. A record with hard clips (no -Y) has no full SEQ to carry and is not moved.
Register 2604: four people outside the panel, reads not tied: 412 wrong primaries fixed, 15 right ones broken, of 1,967 wrong; real HG002
reads 149 fixed / 3 broken, 136 of them at CCZ1B. It repairs a part; exact ties without a panel difference stay ties.
Substitutions and missing stretches only; bases a person has and the reference lacks are not evidence."""
import sys, os, re, math, bisect, collections, subprocess, tempfile
import numpy as np
E, NEAR, CUT, SHARE = 0.005, 50, math.log(99), 0.25; L = math.log((1 - E) / (E / 3)); RC = str.maketrans('ACGTN', 'TGCAN'); CODE = np.full(256, 9, np.uint8)
for _i, _b in enumerate(b'ACGT'): CODE[_b] = _i

def fasta(p):
    n, s = None, []
    for l in open(p):
        if l[0] == '>':
            if n: yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if n: yield n, ''.join(s)

def diffs(f, n):
    """PAF line with cs -> (substitutions [(target position, base)], missing stretches [(start, end)]) on the target of length n, forward strand of the target"""
    t = int(f[7]); sub, gap = [], []
    if t: gap.append((0, t))
    for o in re.findall(r'(:\d+|\*[a-z][a-z]|[+-][a-z]+)', next(x[5:] for x in f[12:] if x.startswith('cs:Z:'))):
        if o[0] == ':': t += int(o[1:])
        elif o[0] == '*': sub.append((t, o[2].upper())); t += 1
        elif o[0] == '-': gap.append((t, t + len(o) - 1)); t += len(o) - 1
    if t < n: gap.append((t, n))
    return sub, gap

def table(genes, genome, out, *alleles):
    import pysam
    G = pysam.FastaFile(genome); R = [l.rstrip('\n').split('\t') for l in list(open(genes))[1:]]; ref, D = {}, collections.defaultdict(collections.Counter)
    for r in R:
        s = ''.join(G.fetch(r[3], *map(int, x.split('-'))) for x in r[5].split(',')).upper(); ref[r[0]] = s
    st = {r[0]: r[4] for r in R}
    for p in alleles:
        for n, s in fasta(p):
            g = n.rsplit('|', 1)[0]
            if g in ref: D[g][s.translate(RC)[::-1] if st[g] == '-' else s] += 1        # on the genome's forward strand, like ref
    got = collections.defaultdict(list); names = {}
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as d:
        with open(d + '/r.fa', 'w') as w: w.writelines(f'>{g}\n{s}\n' for g, s in ref.items())
        with open(d + '/q.fa', 'w') as w:
            for i, (g, s) in enumerate((g, s) for g in D for s in D[g] if s != ref[g]): names[str(i)] = (g, D[g][s]); w.write(f'>{i}\n{s}\n')
        # every allele against every gene; only the record on its OWN gene is read
        p = subprocess.run([os.environ.get('RUSTLE_MINIMAP2', 'minimap2'), '-cx', 'asm10', '--cs', '-N', '200', '-p', '0.1', '-t', str(os.cpu_count()), d + '/r.fa', d + '/q.fa'], capture_output=True, text=True, check=True).stdout
    best = {}
    for l in p.splitlines():
        f = l.split('\t')
        if f[5] == names[f[0]][0] and f[4] == '+' and int(f[8]) - int(f[7]) >= 0.8 * int(f[6]) and int(f[9]) > best.get(f[0], (0,))[0]: best[f[0]] = (int(f[9]), f)
    for i, (_, f) in best.items(): got[f[5]].append((names[i][1],) + diffs(f, int(f[6])))
    with open(out + '.tmp', 'w') as w:
        w.write('gene\tname\tchrom\tstrand\texons\tn\tsubstitutions\tmissing\n')
        for r in R:
            g = r[0]; w.write('\t'.join([g, r[2], r[3], r[4], r[5], str(1 + D[g][ref[g]]), '', '']) + '\n')
            m = collections.Counter()
            for n, sub, gap in got[g]: m[','.join(f'{a}{b}' for a, b in sub), ','.join(f'{a}-{b}' for a, b in gap)] += n
            for (s, k), n in m.items(): w.write('\t'.join([g, r[2], r[3], r[4], r[5], str(n), s, k]) + '\n')
    os.replace(out + '.tmp', out); print(f'panel_psv: {len(R)} genes, {sum(map(len, D.values()))} distinct alleles of {sum(sum(c.values()) for c in D.values())}, {len(names) - len(best)} not aligned to their own gene')

class Table:
    def __init__(s, path):
        s.g = {}; s.ix = collections.defaultdict(list)
        for l in list(open(path))[1:]:
            g, name, c, st, ex, n, sub, gap = l.rstrip('\n').split('\t')
            if g not in s.g:
                ex = [tuple(map(int, x.split('-'))) for x in ex.split(',')]; off = np.cumsum([0] + [b - a for a, b in ex]); s.g[g] = dict(name=name, chrom=c, ex=ex, off=off, n=[], sub=[], gap=[])
                s.ix[c].append((ex[0][0], ex[-1][1], g))
            d = s.g[g]; d['n'].append(int(n)); d['sub'].append([(int(x[:-1]), 'ACGTN'.index(x[-1])) for x in sub.split(',') if x]); d['gap'].append([tuple(map(int, x.split('-'))) for x in gap.split(',') if x])
        full = max((sum(d['n']) for d in s.g.values()), default=0); s.thin = {g for g, d in s.g.items() if sum(d['n']) < SHARE * full}
        for d in s.g.values():         # long form: allele index, position, base
            d['S'] = np.array([(i, p, b) for i, v in enumerate(d['sub']) for p, b in v], np.int64).reshape(-1, 3); d['K'] = [(i, a, b) for i, v in enumerate(d['gap']) for a, b in v]; d['w'] = np.log(np.array(d['n']) / sum(d['n']))
    def gene(s, c, bl):
        """the gene that holds most of the record's aligned bases (>= half), or None"""
        best, tot = (0, None), sum(b - a for a, b in bl)
        for a, z, g in s.ix.get(c, ()):
            if a < bl[-1][1] and bl[0][0] < z:
                o = sum(max(0, min(b, y) - max(x, u)) for x, b in bl for u, y in s.g[g]['ex'])
                if o > best[0]: best = (o, g)
        return best[1] if 2 * best[0] >= tot else None

def columns(cig, start, rev, n, d):
    """read position (as sequenced) -> position in the gene's exons, -1 where the record aligns no base of them"""
    q, p = 0, start; out = np.full(n, -1, np.int64)
    for op, k in cig:
        if op in (0, 7, 8):
            for (a, b), o in zip(d['ex'], d['off']):
                x, y = max(p, a), min(p + k, b)
                if x < y: out[q + x - p:q + y - p] = np.arange(x - a, y - a) + o
            q += k; p += k
        elif op in (1, 4, 5): q += k
        elif op in (2, 3): p += k
    return out[::-1] if rev else out

def loglik(d, pos, base, ref):
    """pos = gene positions of the shared read bases, base = the read's bases there on the genome's forward strand, ref = the reference's"""
    m = np.full(len(d['n']), int((base != ref).sum()), np.int64); at = np.full(d['off'][-1], -1, np.int64); at[pos] = np.arange(len(pos))
    if len(d['S']):
        j = at[d['S'][:, 1]]; k = j >= 0; i, j, b = d['S'][k, 0], j[k], d['S'][k, 2]
        np.add.at(m, i, (base[j] != b).astype(int) - (base[j] != ref[j]).astype(int))
    for i, a, b in d['K']:
        j = at[a:b]; j = j[j >= 0]
        if len(j): m[i] += 1 - int((base[j] != ref[j]).sum())
    v = d['w'] - L * m; x = v.max(); return x + math.log(np.exp(v - x).sum())

def place(T, recs, seq):
    """recs [(primary, ms, chrom, start, reverse, cigar tuples, blocks)] of one read, seq as sequenced -> (verdict, index of the primary, index of the best candidate or None, log ratio)"""
    pi = next(i for i, r in enumerate(recs) if r[0]); P = recs[pi]; g = T.gene(P[2], P[6])
    if g is None or g in T.thin: return None
    s = CODE[np.frombuffer(seq.encode(), np.uint8)]; comp = lambda x: np.where(x < 4, 3 - x, x).astype(np.uint8); cols = {}
    def view(i, h):
        r, d = recs[i], T.g[h]; c = columns(r[5], r[3], r[4], len(s), d); b = comp(s) if r[4] else s; f = b.copy(); q = 0        # reference base = the read's where '=', unknown (8) where X
        for op, k in r[5]:
            if op == 8: f[(len(s) - q - k if r[4] else q):(len(s) - q if r[4] else q + k)] = 8
            if op in (0, 1, 4, 5, 7, 8): q += k
        return d, c, b, f
    A = view(pi, g); best, worst = (None, -math.inf), -math.inf; seen = {g}
    for i in sorted(range(len(recs)), key=lambda i: -recs[i][1]):
        r = recs[i]
        if i == pi or r[1] < P[1] - NEAR: continue
        h = T.gene(r[2], r[6])
        if h is None or h in T.thin:
            if r[1] >= P[1]: worst = math.inf          # an equal place without alleles: the primary cannot be called supported
            continue
        if h in seen: continue
        seen.add(h); B = view(i, h); k = (A[1] >= 0) & (B[1] >= 0)
        if not k.any(): continue
        x = loglik(B[0], B[1][k], B[2][k], B[3][k]) - loglik(A[0], A[1][k], A[2][k], A[3][k])
        if x > best[1]: best = (i, x)
    x = max(best[1], worst)
    if best[1] >= CUT: return 'moved', pi, best[0], best[1]
    return ('supported' if x <= -CUT else 'uncertain'), pi, best[0], best[1]

def _part(a):
    """records of one stretch of the genome: the secondaries (names None), or the primaries of the reads in names, with SEQ"""
    import pysam
    bam, c, x, y = a; o = []
    for r in pysam.AlignmentFile(bam).fetch(c, x, y):
        if r.is_supplementary : continue
        if _names is None:
            if r.is_secondary: o.append((r.query_name, rec(r)))
        elif not r.is_secondary and r.query_name in _names: o.append((r.query_name, rec(r), seq_of(r), None if r.query_qualities is None else r.get_forward_qualities()))
    return o

_names = _job = None
def _judge(q):
    T, reads, sec, seq = _job; P = reads[q]; R = [P] + sorted((r for r in sec[q].values() if r[1] is not None), key=lambda r: (-r[1], r[2], r[3]))
    v = place(T, R, seq[q][0]) if P[1] is not None and seq[q][0] else None
    return None if v is None or v[2] is None else (P, R, v)

def label(tab, bam, out, obam=None, threads=4):
    import pysam
    from multiprocessing import get_context
    global _names, _job
    T = Table(tab); B = pysam.AlignmentFile(bam); reg = []
    if not B.has_index(): sys.exit(f'panel_psv: {bam} has no index')
    if not any(c in T.ix for c in B.references): sys.exit(f'panel_psv: no contig of {tab} is in {bam}: the table belongs to another genome')
    for c in B.references:
        m = []
        for a, z, _ in sorted(T.ix.get(c, ())):
            if m and a <= m[-1][1]: m[-1][1] = max(z, m[-1][1])
            else: m.append([a, z])
        reg += [(bam, c, a, z) for a, z in m]
    # a record may begin before the stretch it reaches: records are read per stretch and kept once by name, place and CIGAR
    reads = {}
    def run(names):
        global _names
        _names = names
        with get_context('fork').Pool(threads) as p: yield from p.imap_unordered(_part, reg, chunksize=4)
    sec = collections.defaultdict(dict)
    for v in run(None):
        for q, r in v: sec[q][r[2], r[3], r[4], tuple(r[5])] = r
    seq = {}
    for v in run(sec.keys()):
        for q, r, s, u in v: reads[q] = r; seq[q] = (s, u)
    n = collections.Counter(); move = {}; loc = lambda r: f'{r[2]}:{r[3] + 1}'
    with open(out + '.tmp', 'w') as w:
        w.write('read\tverdict\tgene\tplace\tms\tother_gene\tother_place\tother_ms\tlog_ratio\n')
        _job = (T, reads, sec, seq); Q = sorted(reads)
        with get_context('fork').Pool(threads) as p: X = p.map(_judge, Q, chunksize=64)      # map keeps the order of Q
        for q, x in zip(Q, X):
            if x is None: continue
            P, R, v = x
            o = R[v[2]]; verdict = v[0]
            if verdict == 'moved' and any(op == 5 for op, _ in o[5]): verdict = 'uncertain'; n['hard-clipped, not moved'] += 1
            n[verdict] += 1; w.write('\t'.join([q, verdict, T.g[T.gene(P[2], P[6])]['name'], loc(P), str(P[1]), T.g[T.gene(o[2], o[6])]['name'], loc(o), str(o[1]), f'{v[3]:.1f}']) + '\n')
            if verdict == 'moved': move[q] = (P, o)
    os.replace(out + '.tmp', out); print('panel_psv: ' + ', '.join(f'{n[k]} {k}' for k in ('moved', 'supported', 'uncertain', 'hard-clipped, not moved')) + f' -> {out}')
    if not obam: return
    done = 0; at = lambda r: (r.reference_name, r.reference_start, r.is_reverse, tuple(r.cigartuples))
    with pysam.AlignmentFile(bam, threads=max(1, threads // 2)) as I, pysam.AlignmentFile(obam + '.tmp', 'wb', template=I, threads=max(1, threads // 2)) as O:
        for r in I.fetch(until_eof=True):
            m = move.get(r.query_name) if move else None
            if m and not r.is_supplementary and not r.is_unmapped:
                P, o = m; k = at(r)
                if not r.is_secondary: r.is_secondary = True; r.mapping_quality = 0
                elif k == (o[2], o[3], o[4], tuple(o[5])):
                    s, u = seq[r.query_name]; r.is_secondary = False; r.query_sequence = s.translate(RC)[::-1] if r.is_reverse else s
                    r.query_qualities = None if u is None else (u[::-1] if r.is_reverse else u); r.mapping_quality = 1
                    r.set_tag('om', r.get_tag('ms'), 'i'); r.set_tag('ms', max(P[1] + 1, o[1]), 'i'); done += 1
            O.write(r)
    if done != len(move): os.remove(obam + '.tmp'); sys.exit(f'panel_psv: {len(move)} reads to move but {done} records rewritten')
    os.replace(obam + '.tmp', obam); pysam.index('-@', str(threads), obam); print(f'panel_psv: {done} primaries moved -> {obam}')

def blocks(cig, p):
    o = []
    for op, n in cig:
        if op in (0, 7, 8): o.append((p, p + n))
        if op in (0, 2, 3, 7, 8): p += n
    return o
def rec(r): return (not r.is_secondary, r.get_tag('ms') if r.has_tag('ms') else None, r.reference_name, r.reference_start, r.is_reverse, r.cigartuples, blocks(r.cigartuples, r.reference_start))
def seq_of(r): return r.get_forward_sequence()

def selftest():
    # copies A and B differ at exon positions 10 and 30; the reference's A lacks base G at 10 that the panel's A allele has (= B's reference base)
    import random
    rnd = random.Random(3); a = ''.join(rnd.choice('ACGT') for _ in range(60)); o = lambda x: 'ACGT'[('ACGT'.index(x) + 1) % 4]
    b = a[:10] + o(a[10]) + a[11:30] + o(a[30]) + a[31:]; read = b[:30] + a[30:]           # the read: the panel allele of A (B's base at 10, A's at 30)
    with tempfile.TemporaryDirectory() as d:
        head = 'gene\tname\tchrom\tstrand\texons\tn\tsubstitutions\tmissing\n'
        rows = ['A\tA\tc\t+\t0-20,100-140\t1\t\t', 'B\tB\tc\t+\t1000-1060\t9\t\t']; pan = f'A\tA\tc\t+\t0-20,100-140\t9\t10{b[10]}\t'
        open(d + '/0', 'w').write(head + '\n'.join(rows) + '\n'); open(d + '/1', 'w').write(head + '\n'.join(rows + [pan]) + '\n'); T0, T1 = Table(d + '/0'), Table(d + '/1')
    cB = [(7, 30), (8, 1), (7, 29)]; cA = [(7, 10), (8, 1), (7, 9), (3, 80), (7, 40)]
    R = [(True, 55, 'c', 1000, False, cB, blocks(cB, 1000)), (False, 55, 'c', 0, False, cA, blocks(cA, 0))]
    assert place(T0, R, read)[0] == 'uncertain'; v = place(T1, R, read); assert v[0] == 'moved' and v[2] == 1, v
    assert place(T1, [(not r[0],) + r[1:] for r in R], read)[0] == 'supported'
    rr = [r[:4] + (True, r[5], r[6]) for r in R]; assert place(T1, rr, read.translate(RC)[::-1])[0] == 'moved'       # the same read sequenced on the other strand
    assert place(T1, [(True, 9, 'x', 0, False, cB, [(0, 60)])], read) is None
    assert diffs('q 60 0 60 + t 70 5 65 58 60 60 cs:Z::10*ag:5-ac:42'.split(), 70) == ([(15, 'G')], [(0, 5), (21, 23), (65, 70)])
    # the whole command on a two-gene BAM: the panel's read moves, the reference's read stays
    try: import pysam
    except ImportError: print('panel_psv selftest ok (no pysam: the BAM part was not run)'); return
    with tempfile.TemporaryDirectory() as d:
        open(d + '/t', 'w').write(head + '\n'.join(rows + [pan]) + '\n'); H = pysam.AlignmentHeader.from_dict({'HD': {'SO': 'coordinate'}, 'SQ': [{'SN': 'c', 'LN': 5000}]})
        def al(q, st, cig, sec, ms, sq):
            r = pysam.AlignedSegment(H); r.query_name = q; r.flag = 256 if sec else 0; r.reference_id = 0; r.reference_start = st; r.mapping_quality = 0 if sec else 7; r.cigartuples = cig
            if not sec: r.query_sequence = sq; r.query_qualities = pysam.qualitystring_to_array('I' * 60) if q == 'p' else None      # r: aligned from FASTA, no qualities
            r.set_tag('ms', ms, 'i'); return r
        with pysam.AlignmentFile(d + '/i.bam', 'wb', header=H) as w:
            w.write(al('p', 0, cA, True, 50, None)); w.write(al('r', 0, [(7, 20), (3, 80), (7, 40)], False, 60, a)); w.write(al('p', 1000, cB, False, 55, read)); w.write(al('r', 1000, [(7, 10), (8, 1), (7, 19), (8, 1), (7, 29)], True, 50, None))
        pysam.index(d + '/i.bam'); label(d + '/t', d + '/i.bam', d + '/o.tsv', d + '/o.bam', 2)
        V = {l.split('\t')[0]: l.split('\t')[1] for l in list(open(d + '/o.tsv'))[1:]}; assert V == {'p': 'moved', 'r': 'supported'}, V
        O = {(r.query_name, r.reference_start): r for r in pysam.AlignmentFile(d + '/o.bam')}; m = O['p', 0]
        assert len(O) == 4 and not m.is_secondary and m.query_sequence == read and m.get_tag('ms') == 56 and m.get_tag('om') == 50 and O['p', 1000].is_secondary and not O['r', 0].is_secondary
    print('panel_psv selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] == 'table' and len(a) > 4: table(*a[1:])
    elif a and a[0] == 'label':
        import argparse
        p = argparse.ArgumentParser(prog='panel_psv.py label'); [p.add_argument(x) for x in ('table', 'bam', 'out')]; p.add_argument('--bam', dest='obam'); p.add_argument('--threads', type=int, default=4)
        o = p.parse_args(a[1:]); label(o.table, o.bam, o.out, o.obam, o.threads)
    else: sys.exit(__doc__)

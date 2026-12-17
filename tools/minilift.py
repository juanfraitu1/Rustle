#!/usr/bin/env python3
"""minilift: a readable re-implementation of Liftoff's core (Shumate & Salzberg 2021; logic read from liftoff 1.6.3).

  minilift.py lift SOURCE.fa ANNOTATION.gff3 TARGET.fa OUT.gff3 [--threads N] [-a 0.5] [-s 0.5] [--index T.mmi]
                                            --index: minimap2 index of TARGET, built there once when missing
  minilift.py transmap ANNOTATION.gff3 GENOME.paf OUT.gff3 [-a 0.5] [-s 0.5]
                                            CAT's transMap idea: genes follow a whole-genome alignment of the source
                                            genome to the target (minimap2 -cx asm10 --eqx TARGET.fa SOURCE.fa; primary
                                            records only, standing in for CAT's Cactus chains + globalNearBest filter)
  minilift.py compare A.gff3 B.gff3          per-gene agreement of two lifted annotations (e.g. minilift v Liftoff)
  minilift.py selftest

Steps, as in Liftoff with default settings:
 1. each gene's span (flank 0) is cut from SOURCE.fa and aligned to TARGET.fa with
    minimap2 -c --eqx --end-bonus 5 -N 50 -p 0.5 (Liftoff's -a output, read here as PAF);
 2. every alignment is split at indels into gap-free blocks; blocks are nodes of a DAG (consecutive blocks of one alignment,
    plus chaining from any block to the first block of another colinear alignment on the same contig and strand, target
    span <= 2 x query span); cost = 2 per exon mismatch + 1 per unaligned exon base + 2 per gap; the cheapest path wins
    (ties: same contig as the previous lifted gene, then the position the previous gene predicts);
 3. each leaf feature (exon, CDS...) is moved through the path; an end in an unaligned stretch snaps to the nearest aligned
    base inside the feature; parents span their lifted children; coverage / sequence_ID as Liftoff computes them;
 4. genes below coverage 0.5 or identity 0.5 are unmapped; lifted genes on one strand that overlap by > 10 % of the
    shorter (and did not overlap in the source) are resolved: lower identity (then the longer) is re-lifted on the alignments
    that touch no placed gene, up to 10 rounds per conflicting gene.
Not ported: --copies, polishing, CDS frame checks, -chroms / -unplaced, flanks.
shortcut: the out-of-order neighbour test of Liftoff's overlap tie-break is skipped (identity, then length decide);
upgrade if compare shows the two tools disagree mostly on overlapping genes.
"""
import bisect, collections, os, re, shutil, subprocess, sys, tempfile

MISMATCH, GAP_OPEN, GAP_EXTEND, DIST, MAX_OVERLAP = 2, 2, 1, 2.0, 0.1
MM2 = ['-c', '--eqx', '--end-bonus', '5', '-N', '50', '-p', '0.5']


# ---------- GFF3 ----------
def read_gff3(path):
    feats, kids = [], collections.defaultdict(list)
    for line in open(path):
        if line.startswith('#') or not line.strip(): continue
        f = line.rstrip('\n').split('\t')
        a = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        ft = dict(i=len(feats), chrom=f[0], src=f[1], type=f[2], start=int(f[3]), end=int(f[4]), strand=f[6], phase=f[7],
                  attrs=f[8], id=a.get('ID'), parent=a.get('Parent', '').split(',')[0] or None)
        feats.append(ft)
    byid = {f['id']: f for f in feats if f['id']}
    for f in feats:
        if f['parent']: kids[f['parent']].append(f)
    genes = [f for f in feats if f['parent'] is None and f['id']]
    for g in genes:  # leaves of the gene's tree = what Liftoff lifts ("children")
        leaves, stack = [], [g]
        while stack:
            x = stack.pop()
            ch = kids.get(x['id'], []) if x['id'] else []
            if ch: stack += ch
            elif x is not g: leaves.append(x)
        g['leaves'] = leaves or [g]
    return genes, kids


def merged(leaves):
    iv = sorted([l['start'], l['end']] for l in leaves)
    out = [iv[0]]
    for s, e in iv[1:]:
        if s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def rel(g, coord, rev):  # Liftoff get_relative_child_coord: query position in the alignment's orientation
    return g['end'] - coord if rev else coord - g['start']


# ---------- alignments -> blocks ----------
class Block:
    __slots__ = ('aln', 'chrom', 'rev', 'qs', 'qe', 'ts', 'te', 'mm')

    def __init__(s, aln, chrom, rev, qs, qe, ts, te, mm):
        s.aln, s.chrom, s.rev, s.qs, s.qe, s.ts, s.te, s.mm = aln, chrom, rev, qs, qe, ts, te, mm


def paf_blocks(paf, primary_only=False):
    """{query name: [Block]}; query coords 0-based in alignment orientation, inclusive, like Liftoff's aligned_seg."""
    out, n = collections.defaultdict(list), 0
    for line in open(paf):
        f = line.rstrip('\n').split('\t')
        if primary_only and 'tp:A:P' not in f[12:]: continue
        cg = next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), None)
        if cg is None: continue
        if re.search(r'\dM', cg): sys.exit(f'minilift: {paf} has M in its CIGAR: align with --eqx so mismatches are known')
        n += 1
        L, qs, qe, rev, t = int(f[1]), int(f[2]), int(f[3]), f[4] == '-', int(f[7])
        q = L - qe if rev else qs
        bq, bt, mm = q, t, []
        for ln, op in re.findall(r'(\d+)([=XIDM])', cg):
            ln = int(ln)
            if op in '=XM':
                if op == 'X': mm += range(q, q + ln)
                q += ln; t += ln
            else:
                if q > bq: out[f[0]].append(Block(n, f[5], rev, bq, q - 1, bt, t - 1, mm))
                if op == 'I': q += ln
                else: t += ln
                bq, bt, mm = q, t, []
        if q > bq: out[f[0]].append(Block(n, f[5], rev, bq, q - 1, bt, t - 1, mm))
    return out


def transmap_blocks(genes, paf):
    """transMap-like: cut the source genome's whole-genome alignment (primary records only) down to each gene's span and
    express it in the gene's own query coordinates, so the same path / lift code applies."""
    qlen = {}
    for line in open(paf):
        f = line.split('\t', 2); qlen[f[0]] = int(f[1])
    raw, idx = paf_blocks(paf, primary_only=True), {}
    for c, bl in raw.items():  # index by forward-strand start for each source contig
        L = qlen[c]
        fw = sorted((((L - 1 - b.qe if b.rev else b.qs), (L - 1 - b.qs if b.rev else b.qe), b) for b in bl), key=lambda x: x[:2])
        idx[c] = ([x[0] for x in fw], fw, max((x[1] - x[0] for x in fw), default=0))
    out = {}
    for g in genes:
        if g['chrom'] not in idx: continue
        starts, fw, mx = idx[g['chrom']]
        gs, ge, glen, L = g['start'] - 1, g['end'] - 1, g['end'] - g['start'] + 1, qlen[g['chrom']]
        got = []
        for k in range(bisect.bisect_left(starts, gs - mx), bisect.bisect_right(starts, ge)):
            fs, fe, b = fw[k]
            if fe < gs: continue
            off = L - g['end'] if b.rev else gs  # rel = oriented query coord - off (see rel())
            qs, qe = max(b.qs - off, 0), min(b.qe - off, glen - 1)
            if qs > qe: continue
            ts = b.ts + qs - (b.qs - off)
            got.append(Block(b.aln, b.chrom, b.rev, qs, qe, ts, ts + qe - qs, [m - off for m in b.mm if qs <= m - off <= qe]))
        out[g['id']] = got
    return out


# ---------- best path (Liftoff find_best_mapping) ----------
def ex_rel(g, exons, rev):
    return [tuple(sorted((rel(g, s, rev), rel(g, e, rev)))) for s, e in exons]


def node_w(b, exr):
    return sum(1 for m in b.mm for s, e in exr if s <= m <= e) * MISMATCH


def edge_w(a, b, exr):  # a may be None (start), b may be None (end)
    ov = max(0, a.qe - b.qs + 1) if a and b else 0
    lo, hi = (a.qe + 1 if a else 0), (b.qs + ov - 1 if b else QLEN[0] - 1)
    cost = 0
    for s, e in exr:
        o = min(e, max(lo, hi)) - max(s, min(lo, hi)) + 1
        if o == 1 and lo == hi + 1 and a and b and a.chrom == b.chrom:
            cost += (b.ts + ov - a.te - 1) * GAP_EXTEND
        else:
            cost += max(0, o) * GAP_EXTEND
    return cost + (GAP_OPEN - GAP_EXTEND if cost > 0 else 0)


QLEN = [0]


def best_path(g, blocks, prev):
    """Cheapest start->end path over the blocks; returns [Block] or []. prev = (chrom, target start, source start) of the
    previous lifted gene, for Liftoff's synteny preference among equal costs."""
    if not blocks: return []
    QLEN[0] = g['end'] - g['start'] + 1
    ex = merged(g['leaves'])
    exr = {r: ex_rel(g, ex, r) for r in (False, True)}
    bl = sorted(blocks, key=lambda b: (b.aln, b.qs))
    heads = {}
    for i, b in enumerate(bl): heads.setdefault(b.aln, i)
    succ = collections.defaultdict(list)
    for i in range(len(bl) - 1):
        if bl[i].aln == bl[i + 1].aln: succ[i].append(i + 1)
    for h in heads.values():
        to = bl[h]
        for i, fr in enumerate(bl):
            if fr.aln == to.aln or fr.qe >= to.qe or fr.rev != to.rev or fr.chrom != to.chrom: continue
            if to.ts < fr.te or (to.te - fr.ts) > DIST * (to.qe - fr.qs): continue
            succ[i].append(h)

    def syn(b):
        if prev is None: return (0, 0)
        return (b.chrom != prev[0], abs((g['start'] - prev[2]) - (b.ts - b.qs - prev[1])))

    nw = [node_w(b, exr[b.rev]) for b in bl]
    best = {}
    for h in heads.values():
        b = bl[h]
        best[h] = (edge_w(None, b, exr[b.rev]) + nw[h], syn(b), None)
    order = sorted(range(len(bl)), key=lambda i: bl[i].qe)
    end = None
    for i in order:
        if i not in best: continue
        c, s, _ = best[i]
        if not succ[i]:
            cand = (c + edge_w(bl[i], None, exr[bl[i].rev]), s, i)
            if end is None or cand[:2] < end[:2]: end = cand
        for j in succ[i]:
            cand = (c + edge_w(bl[i], bl[j], exr[bl[i].rev]) + nw[j], s, i)
            if j not in best or cand[:2] < best[j][:2]: best[j] = cand
    path, i = [], end[2]
    while i is not None:
        path.append(i); i = best[i][2]
    path = [Block(*(getattr(bl[i], k) for k in Block.__slots__)) for i in reversed(path)]
    for a, b in zip(path, path[1:]):  # trim_path_boundaries
        ov = max(0, a.qe - b.qs + 1)
        b.qs += ov; b.ts += ov
    return path


def lift_leaves(g, path):
    """Liftoff convert_all_children_coords -> ({leaf index: (start, end)} 1-based, coverage, identity)."""
    rev = path[0].rev
    total = mis = ins = dele = 0
    out = {}

    def conv(r):
        t, k = 0, 0
        for n, b in enumerate(path):
            if b.qs <= r <= b.qe: t, k = b.ts + r - b.qs, n
        return t, k

    for leaf in g['leaves']:
        total += leaf['end'] - leaf['start'] + 1
        rs, re_ = sorted((rel(g, leaf['start'], rev), rel(g, leaf['end'], rev)))
        ns = ne = -1
        for b in path:
            if rs <= b.qe:
                ns = rs if rs >= b.qs else (b.qs if b.qs < re_ else -1)
                break
        for n, b in enumerate(path):
            if re_ <= b.qe:
                if re_ >= b.qs: ne = re_
                elif n > 0 and path[n - 1].qe > rs: ne = path[n - 1].qe
                break
        else:
            if path[-1].qe < re_ and path[-1].qe > rs: ne = path[-1].qe
        if ns == -1 or ne == -1:
            dele += leaf['end'] - leaf['start'] + 1
            continue
        (ts, ks), (te, ke) = conv(ns), conv(ne)
        dele += sum(path[n].qs - path[n - 1].qe - 1 for n in range(ks + 1, ke + 1)) + (ns - rs) + (re_ - ne)
        ins += sum(path[n].ts - path[n - 1].te - 1 for n in range(ks + 1, ke + 1))
        mis += sum(1 for b in path for m in b.mm if rs <= m <= re_)
        out[leaf['i']] = (min(ts, te) + 1, max(ts, te) + 1)
    alen = total + ins
    return out, (total - dele) / total, (alen - ins - mis - dele) / alen


# ---------- whole run ----------
def run(cmd, **kw):
    if kw.get('stderr') is subprocess.DEVNULL: kw['stderr'] = subprocess.PIPE   # kept for the failure message
    r = subprocess.run(cmd, **kw)
    if r.returncode: sys.exit(f'minilift: failed: {" ".join(cmd)}' + (''.join('\n' + l for l in r.stderr.decode(errors='replace').splitlines()[-5:]) if r.stderr else ''))
    return r


def gene_blocks(genes, src_fa, tgt_fa, threads, d, index=None):  # Liftoff: each gene's span aligned on its own
    reg = os.path.join(d, 'genes.regions')
    with open(reg, 'w') as fh:
        for g in genes: fh.write(f"{g['chrom']}:{g['start']}-{g['end']}\n")
    seqs = run(['samtools', 'faidx', '-r', reg, src_fa], capture_output=True, text=True).stdout.split('>')[1:]
    assert len(seqs) == len(genes), 'samtools faidx returned a different number of sequences'
    fa = os.path.join(d, 'genes.fa')
    with open(fa, 'w') as fh:
        for g, s in zip(genes, seqs): fh.write('>' + g['id'] + '\n' + s.split('\n', 1)[1])
    paf = os.path.join(d, 'genes.paf')
    if index and not os.path.exists(index):  # index build is ~80 % of a whole-genome run: build once, reuse
        run(['minimap2', '-t', str(threads), '-d', f'{index}.tmp.{os.getpid()}', tgt_fa], stderr=subprocess.DEVNULL)
        os.replace(f'{index}.tmp.{os.getpid()}', index)
    run(['minimap2', '-t', str(threads), '-o', paf] + MM2 + [index or tgt_fa, fa], stderr=subprocess.DEVNULL)
    return paf_blocks(paf)


def lift(src_fa, gff, tgt_fa, out_gff, threads=4, min_cov=0.5, min_id=0.5, keep=None, wga=None, index=None):
    genes, kids = read_gff3(gff)
    if not genes: sys.exit('minilift: no top-level features with ID in ' + gff)
    d = keep or tempfile.mkdtemp(prefix='minilift.')
    os.makedirs(d, exist_ok=True)
    if wga: blocks = transmap_blocks(genes, wga)
    else: blocks = gene_blocks(genes, src_fa, tgt_fa, threads, d, index)

    def place(g, prev, banned):
        bl = [b for b in blocks.get(g['id'], []) if b.aln not in banned]
        path = best_path(g, bl, prev)
        if not path: return None
        ex, cov, ident = lift_leaves(g, path)
        if not ex or cov < min_cov or ident < min_id: return None
        s, e = min(x[0] for x in ex.values()), max(x[1] for x in ex.values())
        strand = flip(g['strand']) if path[0].rev else g['strand']
        return dict(chrom=path[0].chrom, start=s, end=e, strand=strand, ex=ex, cov=cov, ident=ident)

    order = sorted(genes, key=lambda g: (g['chrom'], g['start']))
    res, prev = {}, None
    for g in order:
        p = place(g, prev, set())
        if p:
            res[g['id']] = p
            prev = (p['chrom'], p['start'] - 1, g['start'])  # Liftoff: previous lifted gene's target / source start
    gid = {g['id']: g for g in genes}

    def src_overlap(a, b):
        A, B = gid[a], gid[b]
        return A['chrom'] == B['chrom'] and A['strand'] == B['strand'] and min(A['end'], B['end']) >= max(A['start'], B['start'])

    def clashes(i, p, frac):
        for j, q in res.items():
            if j == i or q['chrom'] != p['chrom'] or q['strand'] != p['strand'] or src_overlap(i, j): continue
            o = min(p['end'], q['end']) - max(p['start'], q['start']) + 1
            if o > 0 and o / (min(p['end'] - p['start'], q['end'] - q['start']) + 1) > frac: yield j

    tries = collections.Counter()
    todo = {i for i in res for _ in clashes(i, res[i], MAX_OVERLAP)}
    while todo:
        loser = set()
        for i in sorted(todo):
            if i not in res: continue
            for j in clashes(i, res[i], MAX_OVERLAP):
                a, b = res[i], res[j]
                lose = j if (a['ident'], -(a['end'] - a['start'])) > (b['ident'], -(b['end'] - b['start'])) else i
                loser.add(lose)
        todo = set()
        for i in sorted(loser):  # sorted: a set's order changes between runs
            p_old = res.pop(i, None)
            tries[i] += 1
            if p_old is None or tries[i] > 10: continue
            spans = {}  # Liftoff remove_alignments_with_overlap: drop whole alignments touching a placed gene
            for b in blocks.get(i, []):
                s = spans.setdefault(b.aln, [b.chrom, b.ts + 1, b.te + 1, flip(gid[i]['strand']) if b.rev else gid[i]['strand']])
                s[1], s[2] = min(s[1], b.ts + 1), max(s[2], b.te + 1)
            banned = {n for n, (c, s, e, st) in spans.items() if any(clashes(i, dict(chrom=c, start=s, end=e, strand=st), 0))}
            p = place(gid[i], None, banned)
            if p: res[i] = p; todo.add(i)

    unmapped = [g['id'] for g in genes if g['id'] not in res]
    with open(out_gff, 'w') as fh:
        fh.write('##gff-version 3\n')
        for g in order:
            p = res.get(g['id'])
            if not p: continue
            span = {}

            def walk(x):  # parents span their lifted leaves
                if x['i'] in p['ex']: span[x['i']] = p['ex'][x['i']]; return span[x['i']]
                got = [walk(c) for c in kids.get(x['id'], [])] if x['id'] else []
                got = [v for v in got if v]
                if got: span[x['i']] = (min(v[0] for v in got), max(v[1] for v in got))
                return span.get(x['i'])

            walk(g)
            for x in [g] + [f for f in sorted(feats_of(g, kids), key=lambda f: f['i'])]:
                if x['i'] not in span: continue
                a = x['attrs'] + (f";coverage={p['cov']:.3f};sequence_ID={p['ident']:.3f}" if x is g else '')
                fh.write('\t'.join([p['chrom'], 'minilift_tm' if wga else 'minilift', x['type'], str(span[x['i']][0]), str(span[x['i']][1]), '.',
                                    p['strand'], x['phase'], a]) + '\n')
    with open(out_gff + '.unmapped.txt', 'w') as fh: fh.write(''.join(u + '\n' for u in unmapped))
    if keep is None: shutil.rmtree(d, ignore_errors=True)   # gene spans + PAF of the whole annotation: not left in $TMPDIR
    print(f'minilift: {len(res)} of {len(genes)} genes lifted, {len(unmapped)} unmapped' + (f'; intermediates in {d}' if keep else ''), file=sys.stderr)
    return res


def flip(strand):
    return {'+': '-', '-': '+'}.get(strand, strand)


def feats_of(g, kids):
    out, stack = [], list(kids.get(g['id'], []))
    while stack:
        x = stack.pop(); out.append(x)
        if x['id']: stack += kids.get(x['id'], [])
    return out


# ---------- compare two lifted annotations ----------
def chains(path):
    genes, kids = read_gff3(path)
    out = {}
    for g in genes:
        if 'partial_mapping=True' in g['attrs'] or 'low_identity=True' in g['attrs']: continue  # Liftoff: below -a / -s
        gid = g['id'].rsplit('_', 1)[0] if re.search(r'_\d+$', g['id']) and 'extra_copy_number' in g['attrs'] else g['id']
        tx = {}
        for t in kids.get(g['id'], []):
            ex = sorted((e['start'], e['end']) for e in kids.get(t['id'], []) if e['type'] == 'exon')
            if ex: tx[t['id']] = tuple(ex)
        out.setdefault(gid, (g['chrom'], g['start'], g['end'], g['strand'], tx))
    return out


def compare(a_path, b_path):
    A, B = chains(a_path), chains(b_path)
    both = set(A) & set(B)
    same_place = [g for g in both if A[g][0] == B[g][0] and A[g][3] == B[g][3] and min(A[g][2], B[g][2]) >= max(A[g][1], B[g][1])]
    tx = ex_same = intron_same = 0
    for g in same_place:
        for t, ea in A[g][4].items():
            eb = B[g][4].get(t)
            if eb is None: continue
            tx += 1
            ex_same += ea == eb
            intron_same += [(x[1], y[0]) for x, y in zip(ea, ea[1:])] == [(x[1], y[0]) for x, y in zip(eb, eb[1:])]
    print(f'genes lifted   A {len(A)}  B {len(B)}  both {len(both)}  only A {len(set(A) - set(B))}  only B {len(set(B) - set(A))}')
    print(f'same place     {len(same_place)} of {len(both)} ({len(same_place) / max(1, len(both)):.4f})')
    print(f'transcripts    {tx} at the same place: identical exons {ex_same} ({ex_same / max(1, tx):.4f}), '
          f'identical intron chain {intron_same} ({intron_same / max(1, tx):.4f})')
    return dict(both=len(both), same=len(same_place), tx=tx, ex_same=ex_same, intron_same=intron_same,
                only_a=sorted(set(A) - set(B)), only_b=sorted(set(B) - set(A)),
                elsewhere=sorted(both - set(same_place)))


# ---------- self-check ----------
def selftest():
    import random
    rnd = random.Random(7)
    seq = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    up, e1, intr, e2, down = seq(3000), seq(300), seq(2000), seq(400), seq(3000)
    src = up + e1 + intr + e2 + down
    s1, s2 = len(up) + 1, len(up) + len(e1) + len(intr) + 1
    tgt = seq(5000) + up + e1 + intr[:1000] + seq(50) + intr[1000:] + e2 + down  # 50-base insertion in the intron
    d = tempfile.mkdtemp(prefix='minilift_selftest.')
    open(f'{d}/src.fa', 'w').write('>s\n' + src + '\n'); open(f'{d}/tgt.fa', 'w').write('>t\n' + tgt + '\n')
    run(['samtools', 'faidx', f'{d}/src.fa'])
    g = ('s\tx\tgene\t{0}\t{1}\t.\t+\t.\tID=G\ns\tx\tmRNA\t{0}\t{1}\t.\t+\t.\tID=T;Parent=G\n'
         's\tx\texon\t{0}\t{2}\t.\t+\t.\tID=E1;Parent=T\ns\tx\texon\t{3}\t{1}\t.\t+\t.\tID=E2;Parent=T\n')
    open(f'{d}/a.gff3', 'w').write(g.format(s1, s2 + len(e2) - 1, s1 + len(e1) - 1, s2))
    lift(f'{d}/src.fa', f'{d}/a.gff3', f'{d}/tgt.fa', f'{d}/out.gff3', threads=1, keep=d)
    ex = [l.split('\t') for l in open(f'{d}/out.gff3') if '\texon\t' in l]
    got = sorted((int(x[3]), int(x[4])) for x in ex)
    want = [(5000 + s1, 5000 + s1 + len(e1) - 1), (5050 + s2, 5050 + s2 + len(e2) - 1)]
    assert got == want, (got, want)
    run(['minimap2', '-cx', 'asm10', '--eqx', '-o', f'{d}/wga.paf', f'{d}/tgt.fa', f'{d}/src.fa'], stderr=subprocess.DEVNULL)
    lift(None, f'{d}/a.gff3', None, f'{d}/tm.gff3', keep=d, wga=f'{d}/wga.paf')
    exons = lambda path: sorted((int(x[3]), int(x[4]), x[6]) for x in (l.split('\t') for l in open(path)) if len(x) > 8 and x[2] == 'exon')
    assert [e[:2] for e in exons(f'{d}/tm.gff3')] == want, ('transmap', exons(f'{d}/tm.gff3'), want)
    rc = lambda x: x[::-1].translate(str.maketrans('ACGT', 'TGCA'))  # target = reverse complement: gene must flip strand
    open(f'{d}/tgt.fa', 'w').write('>t\n' + rc(tgt) + '\n')
    run(['minimap2', '-cx', 'asm10', '--eqx', '-o', f'{d}/wga.paf', f'{d}/tgt.fa', f'{d}/src.fa'], stderr=subprocess.DEVNULL)
    lift(None, f'{d}/a.gff3', None, f'{d}/tm.gff3', keep=d, wga=f'{d}/wga.paf')
    lift(f'{d}/src.fa', f'{d}/a.gff3', f'{d}/tgt.fa', f'{d}/out.gff3', threads=1, keep=d)
    T = len(tgt)
    want_rc = sorted((T + 1 - e, T + 1 - s, '-') for s, e in want)
    assert exons(f'{d}/tm.gff3') == want_rc, ('transmap, reverse', exons(f'{d}/tm.gff3'), want_rc)
    assert exons(f'{d}/out.gff3') == want_rc, ('lift, reverse', exons(f'{d}/out.gff3'), want_rc)
    shutil.rmtree(d, ignore_errors=True)
    print('minilift selftest: OK (lift and transmap)', got)


if __name__ == '__main__':
    a = sys.argv[1:]
    if not a or a[0] not in ('lift', 'transmap', 'compare', 'selftest'): sys.exit(__doc__)
    if a[0] == 'selftest': selftest()
    elif a[0] == 'compare': compare(a[1], a[2])
    elif a[0] == 'transmap':
        opt = {k: v for k, v in zip(a[4::2], a[5::2])}
        lift(None, a[1], None, a[3], min_cov=float(opt.get('-a', 0.5)), min_id=float(opt.get('-s', 0.5)), keep=opt.get('--keep'), wga=a[2])
    else:
        opt = {k: v for k, v in zip(a[5::2], a[6::2])}
        lift(a[1], a[2], a[3], a[4], threads=int(opt.get('--threads', 4)), min_cov=float(opt.get('-a', 0.5)),
             min_id=float(opt.get('-s', 0.5)), keep=opt.get('--keep'), index=opt.get('--index'))

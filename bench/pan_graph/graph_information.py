#!/usr/bin/env python3
"""What a seqwish family graph keeps of its inputs (2026-12-09, reviewer: "the graph loses information").

    graph_information.py GRAPH_DIR [GRAPH_DIR...]     (each holds loci.fa, loci.paf, graph.gfa of gene_graph.build)
    graph_information.py --selftest

Per graph, one line:
  seqs_exact      input sequences that their path spells back base for base
  aln_kept        identical aligned base pairs of loci.paf that lie on the same graph base (same direction)
  aln_mismatch    aligned columns of loci.paf with different bases (per identical pair; never on one graph base)
  added           pairs of bases of two different sequences on one graph base that no alignment of loci.paf joins
                  (joined through other sequences), as a share of all such pairs
  folded          path bases on a graph base that the SAME path visits more than once (a copy folded onto itself)
  folded_exon     the same, over exon bases of the transcripts in tx.gtf only
  private         path bases on a graph base no other path visits (sequence the builder aligned to nothing)
  introns         distinct introns per copy over the transcripts of tx.gtf; an intron = (graph base of the last exon
                  base, graph base of the first base of the next exon), which is the edge `vg rna` adds
  intron_touched  introns with an end on a graph base their own copy visits more than once
  intron_merged   introns that share their pair of graph bases with another intron of the same copy
  intron_lost     introns whose two graph bases follow each other somewhere on their own copy (not a junction then)
  direct_in_graph pairs of introns of two copies that one record of loci.paf lays on each other, both ends: share the
                  graph gives the same pair of graph bases (count of such pairs = direct_pairs)
  graph_pairs     pairs of introns of two copies on the same pair of graph bases
  nodes_only      sequences whose node SET (order and repeats dropped) is shared with another sequence
"""
import sys, os, re, collections
import numpy as np
COMP = str.maketrans('ACGTN', 'TGCAN')

def fasta(path):
    S, n = {}, None
    for l in open(path):
        if l[0] == '>': n = l[1:].split()[0]; S[n] = []
        else: S[n].append(l.strip().upper())
    return {k: ''.join(v) for k, v in S.items()}

def junctions(d, gb):
    """Introns of the transcripts in tx.gtf as pairs of graph bases (last exon base, first base of the next exon)."""
    T = collections.defaultdict(list); gtf = os.path.join(d, 'tx.gtf')
    for l in open(gtf) if os.path.exists(gtf) else ():
        c = l.split('\t')
        if c[0] in gb: T[(c[0], c[8])].append((int(c[3]) - 1, int(c[4])))
    I = collections.defaultdict(set)                            # copy -> {(donor base, acceptor base)}, positions on the copy
    for (tag, _), ex in T.items():
        ex.sort(); I[tag].update((a[1] - 1, b[0]) for a, b in zip(ex, ex[1:]) if b[0] > a[1])
    key, touched, merged, lost = {}, 0, 0, 0
    for tag, S in I.items():
        g = gb[tag]; a = np.abs(g); c = np.bincount(a); n = collections.Counter()
        for d_, a_ in S: key[(tag, d_, a_)] = (int(g[d_]), int(g[a_])); n[key[(tag, d_, a_)]] += 1
        for d_, a_ in S:
            x, y = key[(tag, d_, a_)]; i = np.flatnonzero(g[:-1] == x)
            touched += bool(c[abs(x)] > 1 or c[abs(y)] > 1); merged += n[(x, y)] > 1; lost += bool((g[i + 1] == y).any())
    by = collections.Counter(key.values()); own = collections.Counter((t, k) for (t, _, _), k in key.items())
    graph_pairs = (sum(v * v for v in by.values()) - sum(v * v for v in own.values())) // 2
    B = {t: np.array(sorted({x for da in S for x in da})) for t, S in I.items()}   # intron boundary positions per copy
    direct = set()                                              # pairs of introns of two copies that one alignment record lays on each other
    for l in open(os.path.join(d, 'loci.paf')):
        c = l.split('\t'); q, t = c[0], c[5]
        if c[4] == '-' or q == t or q not in I or t not in I: continue   # copies lie on their gene's strand; a reverse hit carries no junction
        qi, ti, qm, tm = int(c[2]), int(c[7]), {}, {}
        for n, op in re.findall(r'(\d+)([MIDNX=])', next(x[5:] for x in c[12:] if x.startswith('cg:Z:'))):
            n = int(n)
            if op in 'M=X':
                for x in B[q][np.searchsorted(B[q], qi):np.searchsorted(B[q], qi + n)]: qm[int(x)] = ti + int(x) - qi
                for x in B[t][np.searchsorted(B[t], ti):np.searchsorted(B[t], ti + n)]: tm[int(x)] = qi + int(x) - ti
            if op in 'M=XI': qi += n
            if op in 'M=XDN': ti += n
        direct.update(((q, d_, a_), (t, qm[d_], qm[a_])) for d_, a_ in I[q] if d_ in qm and a_ in qm and (qm[d_], qm[a_]) in I[t])
    return dict(introns=len(key), intron_touched=touched, intron_merged=merged, intron_lost=lost, graph_pairs=graph_pairs,
                direct_pairs=len(direct), direct_in_graph=sum(key[a] == key[b] for a, b in direct))

def measure(d):
    seqs = fasta(os.path.join(d, 'loci.fa')); node, off, P, total = {}, {}, {}, 0
    for l in open(os.path.join(d, 'graph.gfa')):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': node[c[1]] = c[2].upper(); off[c[1]] = total; total += len(c[2])
        elif c[0] == 'P' and c[1] in seqs: P[c[1]] = c[2].split(',')
    gb, exact, sets = {}, 0, collections.Counter()              # gb: per sequence, signed graph base (+ forward, - reverse) per position
    for n, steps in P.items():
        parts, spell = [], []
        for s in steps:
            i, fw = s[:-1], s[-1] == '+'; a = np.arange(off[i] + 1, off[i] + 1 + len(node[i]))
            parts.append(a if fw else -a[::-1]); spell.append(node[i] if fw else node[i].translate(COMP)[::-1])
        gb[n] = np.concatenate(parts); exact += ''.join(spell) == seqs[n]; sets[frozenset(x[:-1] for x in steps)] += 1
    kept = match = mismatch = direct = 0; start, at = {}, 0
    for n in gb: start[n] = at; at += len(gb[n])
    pair, keys = None, []                                       # a pair's lines are consecutive in loci.paf (one minimap2 run per pair)
    def flush():
        nonlocal direct, keys
        if keys: direct += len(np.unique(np.concatenate(keys)))
        keys = []
    for l in open(os.path.join(d, 'loci.paf')):
        c = l.split('\t'); q, t, minus = c[0], c[5], c[4] == '-'
        if q not in gb or t not in gb: continue
        if (q, t) != pair: flush(); pair = (q, t)
        cg = next(x[5:] for x in c[12:] if x.startswith('cg:Z:')).strip()
        Q = np.frombuffer((seqs[q].translate(COMP)[::-1] if minus else seqs[q]).encode(), 'u1')
        G = -gb[q][::-1] if minus else gb[q]                    # the query as the alignment reads it
        T = np.frombuffer(seqs[t].encode(), 'u1')
        qi, ti = (len(Q) - int(c[3]) if minus else int(c[2])), int(c[7])
        for n, op in re.findall(r'(\d+)([MIDNX=])', cg):
            n = int(n)
            if op in 'M=X':
                same = Q[qi:qi + n] == T[ti:ti + n]; on = same & (G[qi:qi + n] == gb[t][ti:ti + n])
                match += int(same.sum()); mismatch += int((~same).sum()); kept += int(on.sum())
                if q != t:
                    k = np.flatnonzero(on).astype(np.int64)
                    keys.append((start[q] + (len(Q) - 1 - (qi + k) if minus else qi + k)) * at + start[t] + ti + k)
            if op in 'M=XI': qi += n
            if op in 'M=XDN': ti += n
    flush()
    allv = np.bincount(np.abs(np.concatenate(list(gb.values()))), minlength=total + 1).astype(np.int64)
    own2 = folded = private = exon = exon_folded = 0; bases = sum(map(len, gb.values()))
    ex = collections.defaultdict(lambda: np.zeros(0, bool)); gtf = os.path.join(d, 'tx.gtf')
    for l in open(gtf) if os.path.exists(gtf) else ():          # exon bases of every transcript laid on the sequence
        c = l.split('\t')
        if c[0] in gb:
            if not len(ex[c[0]]): ex[c[0]] = np.zeros(len(gb[c[0]]), bool)
            ex[c[0]][int(c[3]) - 1:int(c[4])] = True
    for n, g in gb.items():
        a = np.abs(g); c = np.bincount(a, minlength=total + 1).astype(np.int64); own2 += int((c * c).sum())
        folded += int((c[a] > 1).sum()); private += int((allv[a] == 1).sum())
        if len(ex[n]): exon += int(ex[n].sum()); exon_folded += int((c[a] > 1)[ex[n]].sum())
    cross = (int((allv * allv).sum()) - own2) // 2              # pairs of bases of two different sequences on one graph base
    return dict(**junctions(d, gb), graph=os.path.basename(d.rstrip('/')), seqs=len(seqs), seqs_exact=exact, graph_bp=total, path_bp=bases,
                aln_match=match, aln_kept=kept, aln_mismatch=mismatch, cross_pairs=cross, added=cross - direct,
                folded=folded, private=private, exon=exon, exon_folded=exon_folded, nodes_only=sum(v for v in sets.values() if v > 1))

def selftest():
    import tempfile
    d = tempfile.mkdtemp(); w = lambda n, s: open(os.path.join(d, n), 'w').write(s)
    w('loci.fa', '>a\nACGTACGT\n>b\nACGTTCGT\n>c\nTTTT\n')        # a and b differ at one base; c aligns to nothing
    w('tx.gtf', ''.join(f'{t}\tpan\texon\t{a}\t{b}\t.\t+\t.\ttranscript_id "{t}|x";\n' for t in 'ab' for a, b in ((1, 2), (6, 8))))
    w('loci.paf', 'a\t8\t0\t8\t+\tb\t8\t0\t8\t7\t8\t60\tcg:Z:8M\n')
    w('graph.gfa', 'S\t1\tACGT\nS\t2\tA\nS\t3\tT\nS\t4\tCGT\nS\t5\tTTTT\nP\ta\t1+,2+,4+\t*\nP\tb\t1+,3+,4+\t*\nP\tc\t5+\t*\n')
    r = measure(d)
    assert (r['seqs_exact'], r['aln_match'], r['aln_kept'], r['aln_mismatch']) == (3, 7, 7, 1), r
    assert (r['cross_pairs'], r['added'], r['folded'], r['private'], r['nodes_only']) == (7, 0, 0, 6, 0), r
    assert [r[k] for k in ('introns', 'intron_touched', 'intron_merged', 'intron_lost', 'graph_pairs', 'direct_pairs', 'direct_in_graph')] == [2, 0, 0, 0, 1, 1, 1], r
    w('graph.gfa', 'S\t1\tACGT\nS\t5\tTTTT\nP\ta\t1+,1+\t*\nP\tb\t1+,5-\t*\nP\tc\t5+\t*\n')   # a folded; b's second half is c reversed (b no longer spelled)
    r = measure(d); assert (r['seqs_exact'], r['folded'], r['aln_kept']) == (2, 8, 4), r
    assert (r['intron_touched'], r['direct_pairs'], r['direct_in_graph']) == (1, 1, 0), r
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    rows = [measure(d) for d in sys.argv[1:]]; f = lambda a, b: f'{a / b:.4f}' if b else 'na'
    print('graph\tseqs\tseqs_exact\tgraph_bp\tpath_bp\taln_kept\taln_mismatch\tadded\tfolded\tfolded_exon\tprivate\tnodes_only\tintrons\tintron_touched\tintron_merged\tintron_lost\tdirect_pairs\tdirect_in_graph\tgraph_pairs')
    for r in rows:
        print('\t'.join(map(str, [r['graph'], r['seqs'], r['seqs_exact'], r['graph_bp'], r['path_bp'], f(r['aln_kept'], r['aln_match']),
              f(r['aln_mismatch'], r['aln_match']), f(r['added'], r['cross_pairs']), f(r['folded'], r['path_bp']), f(r['exon_folded'], r['exon']),
              f(r['private'], r['path_bp']), r['nodes_only'], r['introns'], r['intron_touched'],
              r['intron_merged'], r['intron_lost'], r['direct_pairs'], r['direct_in_graph'], r['graph_pairs']])))

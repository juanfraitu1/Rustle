#!/usr/bin/env python3
"""Row 2018: place a flagged cluster's sequence in the reference and see whether its reads become assignable.

    place_reassign.py reps  CALLS.tsv SUB.gtf MASKED.bam MOVED.names OUT_PREFIX [GENOME.fa]
    place_reassign.py score CALLS.tsv SUB.gtf MASKED.bam HIDDEN.tsv MOVED_ORIG.bam REPS.tsv NEW.bam [CLASSES.tsv]
    place_reassign.py pool  SCORE.txt [SCORE.txt ...]       AUC removed-copy clusters v null clusters on two per-cluster features

CALLS.tsv = linked_divergence.py --calls (clusters of reads with linked differences, in groups that took a removed copy's
reads = pos, or none = null). reps: per cluster the read of median length, in its own orientation -> OUT_PREFIX.fa (contig
PLACED_i), OUT_PREFIX.tsv (contig, group, locus, read), and OUT_PREFIX.names = every read with a primary on a called locus
of SUB.gtf plus MOVED.names (the reads of the removed copies): the reads to align again to reference + contigs.
score (the contig's own read is never counted): per cluster, of its reads / of the locus's other reads / of all reads of
the removed copy it mostly holds (origin as missing_real.py: primary on the full reference with >= half its bases in the
copy's span), how many now have their primary on the contig, and how many of those lead every other alignment by > 10 ms.
Register 2020: reps with GENOME.fa writes, per cluster, the locus's own genomic sequence (span +- 200) with the cluster's
linked sites written in, in place of a read; and a read counts as on the contig only when its primary there is strictly
ahead of every other alignment on ms (PLACE_STRICT=0 restores register 2018's count)."""
import sys, os, re, csv, statistics, collections
csv.field_size_limit(1 << 40)

def owner(blocks, spans):      # as bench/o2_families/missing_real.py
    tot = sum(b - a for a, b in blocks); ov = collections.Counter()
    for a, b in blocks:
        for s, e, n in spans:
            if s < b and a < e: ov[n] += min(b, e) - max(a, s)
    n = max(ov, key=lambda k: (ov[k], k), default=None)
    return n if n is not None and 2 * ov[n] >= tot else None
assert owner([(0, 10), (20, 30)], [(0, 12, 'a'), (25, 40, 'b')]) == 'a' and owner([(0, 10)], [(8, 20, 'a')]) is None

def median_read(lens):
    """{read: length} -> the read of median length (lower middle, ties by name)"""
    v = sorted(lens.items(), key=lambda t: (t[1], t[0])); return v[(len(v) - 1) // 2][0]
assert median_read({'a': 5, 'b': 9, 'c': 7}) == 'c' and median_read({'a': 5, 'b': 9}) == 'a'

def edited(seq, start, sites):
    """seq = reference from 0-based `start`; sites = dump tokens (1-based position, S + base | I + inserted bases before the
    position | D + length) -> the sequence with them written in (register 2020). Tokens outside seq, and a token that
    overlaps one already applied further right, are left out."""
    import re
    ev = []
    for t in sites:
        m = re.match(r'(\d+)([SID])(\w+)$', t)
        if m: p = int(m.group(1)) - 1 - start; ev.append((p, m.group(2), m.group(3)))
    out = list(seq); lim = len(out) + 1
    for p, k, v in sorted(ev, reverse=True):
        n = int(v) if k == 'D' else 1 if k == 'S' else 0
        if p < 0 or p + n > len(out) or p + n > lim: continue
        if k == 'S': out[p] = v
        elif k == 'D': del out[p:p + n]
        else: out[p:p] = list(v)
        lim = p
    return ''.join(out)
assert edited('ACGTACGT', 100, ['103SA', '105IGG', '107D2', '999ST']) == 'ACATGGAC' and edited('ACGT', 0, ['2D2', '3SA']) == 'ACAT'   # the overlapped deletion is left out

def loci_spans(gtf, want):
    sp = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'transcript':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            if g in want: s = sp.get(g); sp[g] = (f[0], min(int(f[3]) - 1, s[1]) if s else int(f[3]) - 1, max(int(f[4]), s[2]) if s else int(f[4]))
    return sp

def locus_reads(bam, sp):
    """primaries of BAM by called locus (>= half of the aligned bases inside the locus span)"""
    import pysam
    B = pysam.AlignmentFile(bam); out = collections.defaultdict(dict)
    for g, (c, a, b) in sp.items():
        for r in B.fetch(c, a, b):
            if r.is_secondary or r.is_supplementary: continue
            if owner(r.get_blocks(), [(a, b, g)]): out[g][r.query_name] = r
    return out

def main():
    import pysam
    mode, calls, gtf, masked = sys.argv[1:5]
    C = list(csv.DictReader(open(calls), delimiter='\t')); sp = loci_spans(gtf, {r['locus'] for r in C})
    assert all(r['locus'] in sp for r in C), 'a called locus is not in the GTF'
    LR = locus_reads(masked, sp)
    if mode == 'reps':
        moved, out = sys.argv[5:7]; names = {l.strip() for l in open(moved)}
        F = pysam.FastaFile(sys.argv[7]) if len(sys.argv) > 7 else None      # with a genome: the contig is the locus with the cluster's linked sites written in
        with open(out + '.fa', 'w') as fa, open(out + '.tsv', 'w') as t:
            t.write('contig\tgroup\tlocus\tread\tlength\n')
            for i, r in enumerate(C):
                rec = {q: LR[r['locus']][q] for q in r['read_names'].split(',') if q in LR[r['locus']]}
                names |= set(LR[r['locus']])
                if not rec: continue
                if F:
                    c, lo, hi = sp[r['locus']]; lo = max(0, lo - 200); hi = min(F.get_reference_length(c), hi + 200)
                    x = edited(F.fetch(c, lo, hi).upper(), lo, [t for t in r['sites'].split(',') if t])
                    fa.write(f'>PLACED_{i}\n{x}\n'); t.write(f'PLACED_{i}\t{r["group"]}\t{r["locus"]}\t.\t{len(x)}\n'); continue
                q = median_read({k: v.query_length for k, v in rec.items()}); x = rec[q]
                fa.write(f'>PLACED_{i}\n{x.get_forward_sequence()}\n'); t.write(f'PLACED_{i}\t{r["group"]}\t{r["locus"]}\t{q}\t{x.query_length}\n')
        open(out + '.names', 'w').write('\n'.join(sorted(names)) + '\n'); return
    hidden, orig, reps, new = sys.argv[5:9]; klass = {}
    if len(sys.argv) > 9: klass = {(r['group'], r['reads']): r['class'] for r in csv.DictReader(open(sys.argv[9]), delimiter='\t')}
    spans = collections.defaultdict(list)
    for r in csv.DictReader(open(hidden), delimiter='\t'): spans[r['chrom']].append((int(r['start']) - 1, int(r['end']), r['copy']))
    origin = {}
    for r in pysam.AlignmentFile(orig):
        if r.is_unmapped or r.is_supplementary or r.is_secondary: continue
        c = owner(r.get_blocks(), spans.get(r.reference_name, ()))
        if c: origin[r.query_name] = c
    byc = collections.defaultdict(set)
    for q, c in origin.items(): byc[c].add(q)
    prim, best_other = {}, collections.defaultdict(lambda: -1)
    for r in pysam.AlignmentFile(new):
        if r.is_unmapped or r.is_supplementary: continue
        if r.is_secondary: best_other[r.query_name] = max(best_other[r.query_name], r.get_tag('ms'))
        else: prim[r.query_name] = (r.reference_name, r.get_tag('ms'))
    R = {r['contig']: r for r in csv.DictReader(open(reps), delimiter='\t')}; idx = {(r['group'], r['locus'], r['read_names']): i for i, r in enumerate(C)}
    on = lambda qs, k: [q for q in qs if prim.get(q, ('',))[0] == k and (os.environ.get('PLACE_STRICT', '1') == '0' or prim[q][1] > best_other[q])]      # register 2020: a tie with another place is not a move
    clear = lambda qs: sum(prim[q][1] - best_other[q] > 10 for q in qs)
    print('contig\tkind\tclass\tgroup\tcluster reads\ton the contig\tof those lead > 10 ms\town share\tremoved copy reads\ton the contig\tlocus other reads\ton the contig')
    T = collections.defaultdict(collections.Counter)
    KC = collections.defaultdict(set)      # removed copy -> its contigs (a copy can be in several clusters: its reads are counted once)
    for i, r in enumerate(C):
        k = f'PLACED_{i}'
        if k not in R: continue
        rep = R[k]['read']; S = [q for q in r['read_names'].split(',') if q != rep and q in prim]
        oc = collections.Counter(origin[q] for q in S if q in origin); top, n = (oc.most_common(1) or [(None, 0)])[0]; own = n / max(1, len(S))
        kind = 'null' if r['kind'] == 'null' else 'pos, removed copy' if own >= 0.8 else 'pos, other cluster'
        cop = [q for q in byc.get(top, ()) if q != rep and q in prim] if own >= 0.8 else []
        oth = [q for q in LR[r['locus']] if q not in set(r['read_names'].split(',')) and q in prim and q not in origin]
        a, b, c = on(S, k), on(cop, k), on(oth, k); cl = klass.get((r['group'], r['reads']), '.')
        if own >= 0.8 and r['kind'] != 'null': KC[top].add((k, rep))
        print(k, kind, cl, r['group'], len(S), len(a), clear(a), f'{own:.2f}', len(cop), len(b), len(oth), len(c), sep='\t')
        for key in (kind, kind + ' / ' + cl) if kind == 'null' else (kind,):
            t = T[key]; t['n'] += 1; t['S'] += len(S); t['a'] += len(a); t['cl'] += clear(a); t['cop'] += len(cop); t['b'] += len(b); t['oth'] += len(oth); t['c'] += len(c)
            t['half'] += (len(c) + len(a)) >= 0.25 * max(1, len(S) + len(oth))
    tot = got = ok = 0
    for c, ks in KC.items():
        qs = [q for q in byc[c] if q in prim and q not in {x[1] for x in ks}]; g = sum(prim[q][0] in {x[0] for x in ks} for q in qs)
        tot += len(qs); got += g; ok += g >= 0.7 * max(1, len(qs))
    print(f'\nREMOVED COPIES\t{len(KC)} copies with a cluster of their own\treads on a contig of the copy {got} of {tot} ({got / max(1, tot):.3f})\tcopies with >= 70% of their reads there {ok}')
    print('\nPOOLED\tclusters\tcluster reads on the contig\tof those lead > 10 ms\tremoved copy reads on the contig\tlocus other reads on the contig\tclusters whose contig takes >= 25% of the locus')
    for key in sorted(T):
        t = T[key]; f = lambda x, y: f'{t[x]} of {t[y]} ({t[x] / t[y]:.3f})' if t[y] else 'NA'
        print(key, t['n'], f('a', 'S'), f('cl', 'a'), f('b', 'cop'), f('c', 'oth'), t['half'], sep='\t')

def auc(pos, neg):
    """share of (pos, neg) pairs with pos > neg, ties half"""
    return sum((x > y) + 0.5 * (x == y) for x in pos for y in neg) / max(1, len(pos) * len(neg))
assert auc([2, 3], [1, 2]) == 0.875

def pool(files):
    """per-cluster rows of several score outputs -> does what the contig does to the locus tell a removed copy from the rest?"""
    F = collections.defaultdict(lambda: ([], []))
    for p in files:
        for l in open(p):
            f = l.rstrip('\n').split('\t')
            if not f[0].startswith('PLACED_'): continue
            k = 'copy' if f[1] == 'pos, removed copy' else 'null' if f[1] == 'null' else None
            if k is None or int(f[5]) == 0: continue
            F[k][0].append(-int(f[11]) / max(1, int(f[10]))); F[k][1].append(int(f[6]) / int(f[5]))
    print(f'clusters with reads on their contig: removed copy {len(F["copy"][0])}, null {len(F["null"][0])}')
    print(f'AUC removed copy v null: fewer of the locus\'s other reads taken {auc(F["copy"][0], F["null"][0]):.3f}; larger share of its reads leading by > 10 ms {auc(F["copy"][1], F["null"][1]):.3f}')

if __name__ == '__main__':
    if sys.argv[1] == 'pool': pool(sys.argv[2:])
    else: main()

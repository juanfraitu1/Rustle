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

def owner(blocks, spans):      # as bench/copies_families/missing_real.py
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

def window(starts, ends, sites, pad=500):
    """the stretch of genome a contig is cut from: the cluster's linked sites (1-based) and the span of its reads' alignments
    (5th percentile of the starts to 95th of the ends: one read that runs on does not stretch it), + pad. Register 2073,
    development: cut at the sites +- 5 kb, a contig held 2 of a transcript's 11 exons and the models on it were pieces."""
    s, e = sorted(starts), sorted(ends); lo, hi = min(sites) - 1, max(sites)
    if s: lo = min(lo, s[int(0.05 * (len(s) - 1))]); hi = max(hi, e[-1 - int(0.05 * (len(e) - 1))])
    return max(0, lo - pad), hi + pad
assert window([100] * 39 + [5], [900] * 39 + [5000], [400, 500], 10) == (90, 910) and window([], [], [400, 500], 10) == (389, 510)   # one read in forty that runs on is left out

def loci_spans(gtf, want):
    """{locus: (chrom, start0, end)} of the wanted loci: read_class.loci_of, the one reader of locus spans (2026-12-05)"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools')); from read_class import loci_of
    return {g: v for g, v in loci_of(gtf).items() if g in want}

def locus_reads(bam, sp, names=False):
    """primaries of BAM by called locus (>= half of the aligned bases inside the locus span); names=True keeps no record
    (a caller that only asks which reads: a locus with 400,000 reads otherwise holds 400,000 alignment records)"""
    import pysam
    B = pysam.AlignmentFile(bam); out = collections.defaultdict(dict)
    for g, (c, a, b) in sp.items():
        for r in B.fetch(c, a, b):
            if r.is_secondary or r.is_supplementary: continue
            if owner(r.get_blocks(), [(a, b, g)]): out[g][r.query_name] = True if names else r
    return out

def read_places(bam):
    """-> {read: {reference: best ms of the read there}}, {read: reference of its primary}"""
    import pysam
    ms, prim = collections.defaultdict(dict), {}
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_supplementary: continue
        d = ms[r.query_name]; m = r.get_tag('ms'); d[r.reference_name] = max(m, d.get(r.reference_name, -1))
        if not r.is_secondary: prim[r.query_name] = r.reference_name
    return ms, prim

def lead_on(d, k, sib):
    """d {reference: ms} of one read, k a contig, sib = the contigs of k's locus (k included): the read's ms on k minus its
    best ms on anything that is no contig of that locus; None when the read has no alignment on k or fits a sibling contig
    better. A read is ON k when this is > 0: the contigs of one locus are near copies of each other and are not rivals
    (register 2020, development)."""
    if k not in d or any(d[c] > d[k] for c in sib if c in d): return None
    return d[k] - max((m for c, m in d.items() if c not in sib), default=-1)
assert lead_on({'K': 9, 'chr1': 5}, 'K', {'K'}) == 4 and lead_on({'K': 9, 'K2': 9, 'chr1': 9}, 'K', {'K', 'K2'}) == 0 and lead_on({'K': 8, 'K2': 9}, 'K', {'K', 'K2'}) is None and lead_on({'chr1': 5}, 'K', {'K'}) is None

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
                if F:      # around the cluster's own sites: a group's reads can be read at a place far from the locus that names it
                    toks = [t for t in (r.get('rep_sites') or r['sites']).split(',') if t]; ps = [int(re.match(r'\d+', t).group()) for t in toks]
                    if not ps: continue
                    c = sp[r['locus']][0]; lo, hi = window([x.reference_start for x in rec.values() if x.reference_name == c], [x.reference_end for x in rec.values() if x.reference_name == c], ps); hi = min(F.get_reference_length(c), hi)
                    x = edited(F.fetch(c, lo, hi).upper(), lo, toks)
                    fa.write(f'>PLACED_{i}\n{x}\n'); t.write(f'PLACED_{i}\t{r["group"]}\t{r["locus"]}\t.\t{len(x)}\n'); continue
                q = median_read({k: v.query_length for k, v in rec.items()}); x = rec[q]
                fa.write(f'>PLACED_{i}\n{x.get_forward_sequence()}\n'); t.write(f'PLACED_{i}\t{r["group"]}\t{r["locus"]}\t{q}\t{x.query_length}\n')
        open(out + '.names', 'w').write('\n'.join(sorted(names)) + '\n')
        with open(out + '.bed', 'w') as w: w.writelines(f'{c}\t{lo}\t{hi}\t{g}\n' for g, (c, lo, hi) in sorted(sp.items(), key=lambda t: t[1]))          # the called loci: their reads can be fetched by region
        return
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
    R = {r['contig']: r for r in csv.DictReader(open(reps), delimiter='\t')}; MS, prim = read_places(new)
    sibs = collections.defaultdict(set)
    for k, r in R.items(): sibs[r['locus']].add(k)
    lead = lambda q, k: lead_on(MS[q], k, sibs[R[k]['locus']]) if q in MS else None
    on = lambda qs, k: [q for q in qs if (lead(q, k) or 0) > 0]; clear = lambda qs, k: sum(lead(q, k) > 10 for q in qs)
    print('contig\tkind\tclass\tgroup\tcluster reads\ton the contig\tof those lead > 10 ms\town share\tremoved copy reads\ton the contig\tlocus other reads\ton the contig')
    T = collections.defaultdict(collections.Counter)
    KC = collections.defaultdict(set)      # removed copy -> its contigs (a copy can be in several clusters: its reads are counted once)
    for i, r in enumerate(C):
        k = f'PLACED_{i}'
        if k not in R: continue
        rep = R[k]['read']; S = [q for q in r['read_names'].split(',') if q != rep and q in prim]
        oc = collections.Counter(origin[q] for q in S if q in origin); top, n = (oc.most_common(1) or [(None, 0)])[0]; own = n / max(1, len(S))
        hasorg = any(q in origin for q in LR[r['locus']]) or bool(oc)      # the kind comes from the truth, not from the calls table (truth-free calls carry none)
        kind = 'pos, removed copy' if own >= 0.8 else 'pos, other cluster' if hasorg else 'null'
        cop = [q for q in byc.get(top, ()) if q != rep and q in prim] if own >= 0.8 else []
        oth = [q for q in LR[r['locus']] if q not in set(r['read_names'].split(',')) and q in prim and q not in origin]
        a, b, c = on(S, k), on(cop, k), on(oth, k); cl = klass.get((r['group'], r['reads']), '.')
        if own >= 0.8: KC[top].add((k, rep))
        print(k, kind, cl, r['group'], len(S), len(a), clear(a, k), f'{own:.2f}', len(cop), len(b), len(oth), len(c), sep='\t')
        for key in (kind, kind + ' / ' + cl) if kind == 'null' else (kind,):
            t = T[key]; t['n'] += 1; t['S'] += len(S); t['a'] += len(a); t['cl'] += clear(a, k); t['cop'] += len(cop); t['b'] += len(b); t['oth'] += len(oth); t['c'] += len(c)
            t['half'] += (len(c) + len(a)) >= 0.25 * max(1, len(S) + len(oth))
    tot = got = ok = 0
    for c, ks in KC.items():
        qs = [q for q in byc[c] if q in prim and q not in {x[1] for x in ks}]; g = sum(any((lead(q, x[0]) or 0) > 0 for x in ks) for q in qs)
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

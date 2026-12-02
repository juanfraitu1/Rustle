#!/usr/bin/env python3
"""Per spliced primary read: are its introns the annotation's (register 1976)?

    junction_exact.py ANNOT.gff[.gz] name=X.bam [...]      (--selftest)
    junction_exact.py ANNOT.gff[.gz] name=X.gtf [...]      the assembled spliced chains instead of the reads

An intron is exact when the annotation has the same donor and acceptor on that contig; near = not exact, both ends
within 10 bp of an annotated splice site (a junction moved by read errors); else far (new, or an alignment artefact).
Prints per BAM: spliced reads, share with every intron exact, and the introns by class. Strand is not used.
Per GTF, each distinct spliced chain gets one class: annotated (a whole annotated chain); part (a contiguous run of one,
i.e. a transcript cut short); known_introns (every intron annotated, the combination is not); near (some intron near,
none far); far."""
import sys, re, gzip, bisect, collections

def klass(c, a, b, exact, sites):
    if (c, a, b) in exact: return 'exact'
    def near(p):
        s = sites.get(c, ()); i = bisect.bisect_left(s, p - 10)
        return i < len(s) and s[i] <= p + 10
    return 'near' if near(a) and near(b) else 'far'

def chain_class(c, ch, exact, sites, whole, at):
    if (c, ch) in whole: return 'annotated'
    k = [klass(c, a, b, exact, sites) for a, b in ch]
    if 'far' in k: return 'far'
    if 'near' in k: return 'near'
    return 'part' if any(w[i:i + len(ch)] == ch for w, i in at.get((c,) + ch[0], ())) else 'known_introns'

def load(annot):                                                # -> exact introns, splice sites, whole chains, intron -> chains, transcript spans
    ex = collections.defaultdict(list)
    for l in (gzip.open(annot, 'rt') if annot.endswith('.gz') else open(annot)):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = re.search(r'Parent=([^;\n]+)', f[8])
            if t: ex[(f[0], t.group(1), f[6])].append((int(f[3]) - 1, int(f[4])))
    exact = set(); sites = collections.defaultdict(set); whole = set(); at = collections.defaultdict(list); spans = []
    for (c, _, strand), e in ex.items():
        e.sort(); w = tuple((a, b) for (_, a), (b, _) in zip(e, e[1:])); spans.append((c, e[0][0], e[-1][1], strand))
        if not w or (c, w) in whole: continue
        whole.add((c, w))
        for i, (a, b) in enumerate(w): exact.add((c, a, b)); sites[c].update((a, b)); at[(c, a, b)].append((w, i))
    return exact, {c: sorted(v) for c, v in sites.items()}, whole, at, spans

def selftest():
    exact = {('c', 100, 200)}; sites = {'c': [100, 200]}
    assert [klass('c', *x, exact, sites) for x in ((100, 200), (104, 195), (100, 400), (111, 200))] == ['exact', 'near', 'far', 'far']
    w = ((100, 200), (300, 400), (500, 600)); ex3 = set(('c',) + x for x in w); s3 = {'c': [100, 200, 300, 400, 500, 600]}
    at = {('c',) + x: [(w, i)] for i, x in enumerate(w)}; cc = lambda ch: chain_class('c', ch, ex3, s3, {('c', w)}, at)
    assert [cc(w), cc(w[1:]), cc((w[0], w[2])), cc((w[0], (303, 400))), cc((w[0], (300, 900)))] == ['annotated', 'part', 'known_introns', 'near', 'far']
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    import pysam
    exact, sites, whole, at, _ = load(sys.argv[1])
    gtfs = [x for x in sys.argv[2:] if x.endswith('.gtf')]
    if gtfs: print('assembly\tspliced_chains\tannotated\tpart\tknown_introns\tnear\tfar')
    for arg in gtfs:
        name, gtf = arg.split('=', 1); T = collections.defaultdict(list)
        for l in open(gtf):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon': T[(f[0], re.search(r'transcript_id "([^"]+)"', f[8]).group(1))].append((int(f[3]) - 1, int(f[4])))
        C = set()
        for (c, _), e in T.items():
            e.sort()
            if len(e) > 1: C.add((c, tuple((a, b) for (_, a), (b, _) in zip(e, e[1:]))))
        n = collections.Counter(chain_class(c, ch, exact, sites, whole, at) for c, ch in C); t = max(1, len(C))
        print(name, len(C), *(f'{n[k]} ({n[k] / t:.3f})' for k in ('annotated', 'part', 'known_introns', 'near', 'far')), sep='\t')
    if len(gtfs) == len(sys.argv[2:]): sys.exit()
    print('bam\tprimary_reads\tspliced\tall_introns_exact\tintrons\texact\tnear\tfar')
    for arg in sys.argv[2:]:
        if arg in gtfs: continue
        name, bam = arg.split('=', 1); n = collections.Counter()
        for r in pysam.AlignmentFile(bam):
            if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
            n['reads'] += 1; pos = r.reference_start; k = []
            for op, ln in r.cigartuples:
                if op == 3: k.append(klass(r.reference_name, pos, pos + ln, exact, sites))
                if op in (0, 2, 3, 7, 8): pos += ln
            if k: n['spliced'] += 1; n['all'] += all(x == 'exact' for x in k); n.update(k); n['introns'] += len(k)
        sp, it = max(1, n['spliced']), max(1, n['introns'])
        print(name, n['reads'], n['spliced'], f"{n['all'] / sp:.4f}", n['introns'], f"{n['exact'] / it:.4f}", f"{n['near'] / it:.4f}", f"{n['far'] / it:.4f}", sep='\t')

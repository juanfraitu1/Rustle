#!/usr/bin/env python3
"""Unspliced relatives of spliced genes, read off the reads, that the assembler writes no model for (register 1995;
driver: RUSTLE_UNSPLICED_RELATIVES=1 in `all`).

    unspliced_relatives.py IN.gtf BAM AS_TABLE OUT.gtf [THREADS]   |   unspliced_relatives.py --selftest

A SIGNATURE read has an unspliced primary alignment while another of its alignments is spliced through an intron of a
multi-exon transcript of IN.gtf: spliced-mRNA sequence that the genome holds in one piece at the primary's place.
NAME (2026-11-29): called "processed copies" at first; on mouse they are (whole copy aligned to the gene at 0.99 identity), on
gorilla half are diverged or partial relatives, so the tag says only what the reads guarantee: a relative of a spliced gene.
Candidates = reads with an unspliced primary and a spliced best rival (AS_TABLE), their primaries merged by overlap into places.
OUT.gtf = IN.gtf + one single-exon transcript per place that holds >= MIN_SIG signature reads and where IN.gtf has no model
(ids UR_<contig>_<start>, unspliced_relative "1", reads = the place's reads, signature_reads; strand = most of its reads; ends =
the supported ends of tools/end_choice.py).
Row 1995, eight libraries: such places are annotated as a single-exon gene 0.30-0.59 of the time (HG002 0.10) against
0.003-0.12 for places without a signature read; the assembler's own single-exon models 0.21-0.73. 20-490 places per library.
The driver runs `utilities unspliced-relatives` (src/gtf_filters.rs, same bytes; register 2570)."""
import bisect, collections, multiprocessing, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import oneread, one_read_loci as OL, end_choice, eq_classes

MIN_SIG = 2
_G = {}

def _scan(contig):
    import pysam
    out = []
    for r in pysam.AlignmentFile(_G['bam']).fetch(contig):
        if r.is_unmapped or r.is_supplementary or r.query_name not in _G['names']: continue
        if not r.is_secondary: out.append((r.query_name, 'P', contig, r.reference_start, r.reference_end, eq_classes.tx_strand(r)))
        elif 'N' in r.cigarstring:
            g = next((_G['introns'][(contig, i)] for i in OL.read_chain(r) if (contig, i) in _G['introns']), None)   # the gene the read is spliced like
            if g is not None: out.append((r.query_name, 'S', contig, 0, 0, g))
    return out

def index(iv):
    d = collections.defaultdict(list)
    for c, a, b, tag in iv: d[c].append((a, b, tag))
    return {c: (sorted(v), [x[0] for x in sorted(v)], max(b - a for a, b, _ in v)) for c, v in d.items()}

def hits(ix, c, a, b):
    if c not in ix: return []
    v, st, mx = ix[c]; i = bisect.bisect_right(st, b) - 1; out = []
    while i >= 0 and st[i] >= a - mx:
        if v[i][1] > a: out.append(v[i])
        i -= 1
    return out

def classify(ix_mono, ix_exon, c, a, b):
    L = b - a
    if any(min(b, y) - max(a, x) >= 0.5 * L for x, y, _ in hits(ix_mono, c, a, b)): return 'single-exon model'
    if any(min(b, y) - max(a, x) >= 0.8 * L for x, y, _ in hits(ix_exon, c, a, b)): return 'inside an exon of a spliced model'
    if hits(ix_exon, c, a, b) or hits(ix_mono, c, a, b): return 'partly on a model'
    return 'nothing'

def load(gtf):
    import re
    mono, exon, introns = [], [], {}
    for c, s, ex, lines in oneread.models(gtf).values():
        if len(ex) == 1: mono.append((c, ex[0][0], ex[0][1], 0))
        else:
            g = re.search(r'gene_id "([^"]+)"', lines[0]).group(1); exon.extend((c, a, b, 0) for a, b in ex)
            for i in oneread.chain(ex): introns.setdefault((c, i), g)
    return index(mono), index(exon), introns

def candidates(table):
    """names of the reads with an unspliced primary and a spliced best rival -> {name: primary ms - rival ms}"""
    lead = {}
    for l in open(table):
        if l[0] == '#': continue
        f = l.split('\t')
        if f[11] != 'NA' and f[12] != 'NA' and f[10] == '0' and f[13] == '1': lead[f[0]] = int(f[8]) - int(f[12])
    return lead

def places(records):
    """records of _scan -> (signature read names, [[contig, start, end, [(name, start, end, strand)]]]) merged by overlap"""
    sig = {r[0]: r[5] for r in records if r[1] == 'S'}; out = []       # read -> the gene its spliced alignment follows
    for q, k, c, a, b, s in sorted((r for r in records if r[1] == 'P'), key=lambda r: (r[2], r[3], r[4])):
        if out and out[-1][0] == c and a < out[-1][2]: out[-1][2] = max(out[-1][2], b); out[-1][3].append((q, a, b, s))
        else: out.append([c, a, b, [(q, a, b, s)]])
    return sig, out

def scan(bam, names, introns, threads):
    import pysam
    _G.update(bam=bam, names=names, introns=introns)
    with multiprocessing.get_context('fork').Pool(int(threads)) as pool: return [x for v in pool.map(_scan, list(pysam.AlignmentFile(bam).references), chunksize=1) for x in v]

def main(gtf, bam, table, out, threads=4):
    am, ae, introns = load(gtf); lead = candidates(table); sig, P = places(scan(bam, set(lead), introns, threads)); n = 0
    with open(out + '.tmp', 'w') as o:
        o.write(open(gtf).read())
        for c, a, b, rs in P:
            ns = sum(q in sig for q, *_ in rs)
            if ns < MIN_SIG or classify(am, ae, c, a, b) != 'nothing': continue
            s = collections.Counter(x[3] for x in rs).most_common(1)[0][0]
            x, y = (end_choice.supported([r[1] for r in rs], -1), end_choice.supported([r[2] for r in rs], 1)) if len(rs) >= 2 else (a, b)
            if y - x < 50: x, y = a, b
            par, k = collections.Counter(sig[q] for q, *_ in rs if q in sig).most_common(1)[0]
            n += 1; att = f'gene_id "UR_{c}_{x + 1}"; transcript_id "UR_{c}_{x + 1}"; reads "{len(rs)}"; signature_reads "{ns}"; unspliced_relative "1"; relative_of "{par}"; relative_reads "{k}";'
            o.write(f'{c}\tRustle\ttranscript\t{x + 1}\t{y}\t.\t{s}\t.\t{att}\n{c}\tRustle\texon\t{x + 1}\t{y}\t.\t{s}\t.\t{att}\n')
    os.replace(out + '.tmp', out)
    print(f'{n} single-exon models for unspliced relatives (places with >= {MIN_SIG} signature reads and no model) of {len(P)} places; candidate reads {len(lead)}, with the signature {len(sig)}')

def selftest():
    R = [('a', 'P', 'c', 100, 900, '+'), ('b', 'P', 'c', 150, 950, '+'), ('c', 'P', 'c', 5000, 5600, '-'), ('a', 'S', 'c', 0, 0, '.'), ('b', 'S', 'c', 0, 0, '.')]
    sig, P = places(R); assert set(sig) == {'a', 'b'} and [(p[0], p[1], p[2], len(p[3])) for p in P] == [('c', 100, 950, 2), ('c', 5000, 5600, 1)]
    mono = index([('c', 4000, 6000, 0)]); exon = index([('c', 0, 50, 0)])
    assert classify(mono, exon, 'c', 100, 950) == 'nothing' and classify(mono, exon, 'c', 5000, 5600) == 'single-exon model' and classify(mono, index([('c', 0, 2000, 0)]), 'c', 100, 950) == 'inside an exon of a spliced model'
    print('unspliced_relatives selftest ok')

if __name__ == '__main__': selftest() if sys.argv[1:] == ['--selftest'] else main(*sys.argv[1:])

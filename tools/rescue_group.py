#!/usr/bin/env python3
"""rescue_group.py COPIES_GTF BAM OUT_GTF OUT_TSV [THREADS]

The group of each rescued transcript (register rows 2591 / 2592). A transcript of the one-read rescue (`multicopy_rescue`)
says "this locus is expressed"; on five individuals that is true in 0.64-0.81 of the cases, while "this locus or an assembled
locus its reads also align to" is true in 0.92-0.96. This writes that group: attribute `rescue_group "GENE,GENE"` on the
transcript line ("." = its reads align to no other assembled locus) and OUT_TSV with one row per rescued transcript.

Group = the assembled, not rescued loci under the other alignments of the reads that show a junction of the transcript
(per read: its other records, primary first, then by `ms`, at most six; at most 20 reads per transcript), as measured."""
import sys, re, bisect, subprocess, collections
CAPR, CAPC = 20, 6
A = lambda s, k: (re.search(k + r' "([^"]*)"', s) or [None, ''])[1]
def span(pos, cig):
    return pos + sum(int(n) for n, o in re.findall(r'(\d+)([MIDNSHP=X])', cig) if o in 'MDN=X')
def others(recs, c, s):
    """the other records of a read placed at (c, s): primary first, then by ms, at most CAPC"""
    L = [x for x in recs if x[0] == c and x[1] == s][:1]
    return sorted([x for x in recs if not L or x is not L[0]], key=lambda x: (not x[4], -x[3]))[:CAPC] if L else []
def index(loci):
    for v in loci.values(): v.sort()
    mx = {c: max(e - s for s, e, _ in v) for c, v in loci.items()}
    def at(c, s, e):
        v = loci.get(c, []); return {g for a, b, g in v[bisect.bisect_left(v, (s - mx.get(c, 0),)):] if a < e and b > s}
    return at
def selfcheck():
    at = index({'c': [(10, 20, 'A'), (15, 400, 'B'), (500, 600, 'C')]})
    assert at('c', 19, 30) == {'A', 'B'} and at('c', 450, 500) == set() and at('x', 1, 2) == set()
    r = [('c', 5, 9, 50, True), ('c', 100, 200, 70, False), ('d', 1, 2, 90, False)]
    assert others(r, 'c', 100) == [r[0], r[2]] and others(r, 'c', 7) == [] and span(10, '5M3N2I4D1S') == 22
def main(gtf, bam, out_gtf, out_tsv, threads='4'):
    import pysam
    selfcheck()
    lines = open(gtf).read().split('\n'); loci = collections.defaultdict(list); R = collections.OrderedDict()
    for i, l in enumerate(lines):
        f = l.split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        t = A(f[8], 'transcript_id')
        if f[2] == 'transcript':
            if 'multicopy_rescue' in f[8]: R[t] = {'i': i, 'c': f[0], 'g': A(f[8], 'gene_id'), 'ex': []}
            else: loci[f[0]].append((int(f[3]) - 1, int(f[4]), A(f[8], 'gene_id')))
        elif t in R: R[t]['ex'].append((int(f[3]) - 1, int(f[4])))
    at = index(loci); b = pysam.AlignmentFile(bam); sup = {}
    for t, d in R.items():
        d['ex'].sort(); want = {(x[1], y[0]) for x, y in zip(d['ex'], d['ex'][1:])}; sup[t] = []
        if not want or d['c'] not in b.references: continue
        for a in b.fetch(d['c'], d['ex'][0][0], d['ex'][-1][1]):
            if a.flag & 0x804: continue
            pos = a.reference_start
            for op, n in a.cigartuples:
                if op == 3 and (pos, pos + n) in want: sup[t].append((a.query_name, a.reference_start)); break
                if op in (0, 2, 3, 7, 8): pos += n
            if len(sup[t]) >= CAPR: break
    names = sorted({r for v in sup.values() for r, _ in v}); recs = collections.defaultdict(list)
    if names:
        p = subprocess.Popen(['samtools', 'view', '-@', str(threads), '-N', '/dev/stdin', bam], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
        import threading; threading.Thread(target=lambda: (p.stdin.write('\n'.join(names) + '\n'), p.stdin.close()), daemon=True).start()
        for l in p.stdout:
            f = l.split('\t', 12)
            if int(f[1]) & 0x804: continue
            m = re.search(r'\tms:i:(-?\d+)', l)
            recs[f[0]].append((f[2], int(f[3]) - 1, span(int(f[3]) - 1, f[5]), int(m.group(1)) if m else 0, not int(f[1]) & 0x100))
        if p.wait() != 0: sys.exit('rescue_group: samtools view failed')
    sizes = []
    with open(out_tsv + '.tmp', 'w') as fh:
        fh.write('transcript\tgene\treads\tgroup_loci\tgroup\n')
        for t, d in R.items():
            grp = set()
            for r, s in sup[t]:
                for o in others(recs.get(r, []), d['c'], s): grp |= at(*o[:3])
            grp.discard(d['g']); g = ','.join(sorted(grp)) or '.'; sizes.append(len(grp))
            lines[d['i']] = lines[d['i']].rstrip().rstrip(';') + f'; rescue_group "{g}";'
            fh.write(f'{t}\t{d["g"]}\t{len(sup[t])}\t{len(grp)}\t{g}\n')
    open(out_gtf + '.tmp', 'w').write('\n'.join(lines))
    import os; os.replace(out_tsv + '.tmp', out_tsv); os.replace(out_gtf + '.tmp', out_gtf)
    print(f'rescue_group: {len(R)} rescued transcripts, {sum(1 for s in sizes if s)} with another assembled locus in their group, {sum(1 for s in sizes if s > 2)} with more than two -> {out_tsv}')
if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == '--selfcheck': selfcheck(); print('ok'); sys.exit(0)
    if len(sys.argv) not in (5, 6): sys.exit(__doc__)
    main(*sys.argv[1:])

"""count tables and models of the other tools in one shape. strand IN.gtf BAM OUT.gtf | counts GTF SETDIR OUT LIB... | flair GTF QUANT OUT.gtf OUT | isoquant DIR OUT.gtf OUT LIB..."""
import collections, glob, os, re, sys
at = lambda s, k: (re.search(k + r' "([^"]*)"', s) or [0, ''])[1]
def models(p, flair=False):
    T = {}
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t, g = at(f[8], 'transcript_id'), at(f[8], 'gene_id'); t = f'{t}_{g}' if flair else t; r = T.setdefault(t, [f[0], f[6], g, []]); assert r[0] == f[0], t; r[3].append((int(f[3]), int(f[4])))
    for r in T.values(): r[3].sort()
    return T
def write(T, p):
    with open(p, 'w') as o:
        for t, (c, s, g, E) in T.items():
            for k, (a, b) in [('transcript', (E[0][0], E[-1][1]))] + [('exon', e) for e in E]: o.write(f'{c}\tm\t{k}\t{a}\t{b}\t.\t{s}\t.\tgene_id "{g}"; transcript_id "{t}";\n')
def table(T, C, L, p):
    with open(p, 'w') as o:
        o.write('\t'.join(['transcript_id', 'gene_id', *L]) + '\n')
        for t, r in T.items(): o.write('\t'.join([t, r[2], *(f'{C[l].get(t, 0):.6g}' for l in L)]) + '\n')
    print(p, len(T), 'models', {l: round(sum(C[l].values())) for l in L})
def strand(i, bam, o):
    import pysam
    T = models(i); b = pysam.AlignmentFile(bam); n = 0
    for t in list(T):
        c, s, g, E = T[t]
        if s in '+-': continue
        v = collections.Counter('-' if a.is_reverse else '+' for a in b.fetch(c, E[0][0] - 1, E[-1][1]) if not (a.is_secondary or a.is_supplementary) and 'N' not in a.cigarstring); n += 1
        if v['+'] == v['-']: del T[t]
        else: T[t][1] = max(v, key=v.get)
    write(T, o); print(len(T), 'models,', n, 'without a strand')
def st_counts(T, files, rl):   # prepDE: coverage x transcript length / mean read length
    C = {}
    for l, p in files.items():
        C[l] = {}
        for x in open(p):
            f = x.split('\t')
            if len(f) > 8 and f[2] == 'transcript': t = at(f[8], 'transcript_id'); C[l][t] = float(at(f[8], 'cov') or 0) * sum(b - a + 1 for a, b in T[t][3]) / rl[l] if t in T else 0
    return C
def meanlen(p):
    n = s = 0
    for i, l in enumerate(open(p)):
        if i % 4 == 1: n += 1; s += len(l) - 1
        if n == 200000: break
    return s / n
def quant(p):
    f = open(p); h = next(f).rstrip('\n').split('\t')[1:]; C = {x.replace('-', '_'): {} for x in h}
    for l in f:
        if l.startswith('__'): continue
        x = l.rstrip('\n').split('\t')
        for k, v in zip(C, x[1:]): C[k][x[0]] = float(v)
    return C
if __name__ == '__main__':
    k, a = sys.argv[1], sys.argv[2:]
    if k == 'strand': strand(*a)
    elif k == 'counts': T = models(a[0]); L = a[3:]; table(T, st_counts(T, {l: f'{a[1]}/st_e/{l}.gtf' for l in L}, {l: meanlen(f'{a[1]}/lib/{l}.fastq') for l in L}), L, a[2])
    elif k == 'flair': T = models(a[0], True); C = quant(a[1]); assert set().union(*C.values()) <= set(T); write(T, a[2]); table(T, C, list(C), a[3])
    elif k == 'isoquant':
        T = models(a[0] + '/x.transcript_models.gtf'); L = a[3:]; C = {}
        for p in sorted(glob.glob(a[0] + '/x.discovered_transcript*grouped*counts.tsv')): C.update({k: v for k, v in quant(p).items() if k in L})
        assert set(L) <= set(C), (sorted(C), glob.glob(a[0] + '/*')); write(T, a[1]); table(T, C, L, a[2])

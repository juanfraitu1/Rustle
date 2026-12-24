"""tools_norm.py DIR ARM BAM [REPLICATES,...]: one assembly of 07_tools (ARM = st_u st_g fl_u fl_g iq_u iq_g) -> DIR/ARM.norm.gtf, the form the scorers read:
transcript and exon lines, the tool's own abundance as `reads`. A model without a strand (StringTie: unspliced ones) gets the strand of
the unspliced primary reads on it (the reads are oriented by their poly(A) tail), else SQANTI3 could not score it.
With REPLICATES (the pooled assembly) also DIR/ARM.counts.tsv: transcript_id, gene_id, one column per replicate.   tools_norm.py --selftest"""
import collections, os, re, sys

def attr(s, k): m = re.search(k + r' "([^"]*)"', s); return m[1] if m else None
def read(path, flair):
    T = {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        t = attr(f[8], 'transcript_id'); g = attr(f[8], 'gene_id') or ''; t = f'{t}_{g}' if flair else t     # FLAIR's count table names an isoform ID_GENE
        r = T.setdefault((f[0], t), dict(s=f[6], g=g, e=[], tpm=0.0))
        if f[2] == 'exon': r['e'].append((int(f[3]), int(f[4])))
        elif attr(f[8], 'TPM'): r['tpm'] = float(attr(f[8], 'TPM'))
    return T
def table(path):   # {id: {column: value}}
    with open(path) as f:
        h = next(f).rstrip('\n').split('\t')[1:]; return h, {x[0]: dict(zip(h, map(float, x[1:]))) for x in (l.rstrip('\n').split('\t') for l in f if not l.startswith('__'))}
def orient(T, bam):
    import pysam
    b = pysam.AlignmentFile(bam); n = collections.Counter()
    for (c, _), r in T.items():
        N = b.get_reference_length(c)
        if r['e'][-1][1] > N: r['e'][-1] = (r['e'][-1][0], N); n['clipped to the contig'] += 1     # IsoQuant --polya_trimmed ends a model one base after the read
        if r['s'] in '+-': continue
        v = collections.Counter('-' if a.is_reverse else '+' for a in b.fetch(c, r['e'][0][0] - 1, r['e'][-1][1]) if not (a.is_secondary or a.is_supplementary) and 'N' not in a.cigarstring)
        if v['+'] != v['-']: r['s'] = max(v, key=v.get); n['oriented'] += 1
        else: n['left out'] += 1
    return dict(n)
def main(d, arm, bam, reps=()):
    tool = arm[:2]; path = {'st': f'{d}/{arm}.gtf', 'fl': f'{d}/{arm}.isoforms.gtf', 'iq': f'{d}/{arm}/x/x.transcript_models.gtf'}[tool]
    T = read(path, tool == 'fl'); ids = {t for _, t in T}; assert len(ids) == len(T), f'{arm}: an id on two contigs'
    for r in T.values(): r['e'].sort()
    n = orient(T, bam); C = {}
    if tool == 'fl': h, C = table(f'{d}/{arm}.quant.counts.tsv'); C = {t: {c.replace('-', '_'): v for c, v in x.items()} for t, x in C.items()}
    elif tool == 'iq': h, C = table(f'{d}/{arm}/x/x.discovered_transcript_' + ('grouped_file_name_' if reps else '') + 'counts.tsv')
    elif reps: C = collections.defaultdict(dict); [C[t].__setitem__(r, x['tpm']) for r in reps if os.path.exists(f'{d}/{arm}.{r}.gtf') for (_, t), x in read(f'{d}/{arm}.{r}.gtf', False).items()]   # none yet on the first pass: they are made from the .norm.gtf
    amount = lambda t, r: sum(C.get(t, {}).values()) if C else r['tpm']
    have = len(ids & set(C)); assert not C or have > .5 * len(ids), f'{arm}: only {have} of {len(ids)} models in the count table'
    with open(f'{d}/{arm}.norm.gtf', 'w') as o:
        for (c, t), r in T.items():
            for k, (a, b) in [('transcript', (r['e'][0][0], r['e'][-1][1]))] + [('exon', e) for e in r['e']]:
                o.write(f'{c}\t{tool}\t{k}\t{a}\t{b}\t.\t{r["s"]}\t.\tgene_id "{r["g"]}"; transcript_id "{t}";' + (f' reads "{amount(t, r)}";' if k == 'transcript' else '') + '\n')
    if reps and C:
        with open(f'{d}/{arm}.counts.tsv', 'w') as o:
            o.write('\t'.join(['transcript_id', 'gene_id', *reps]) + '\n')
            for (_, t), r in T.items(): o.write('\t'.join([t, r['g'], *(str(C.get(t, {}).get(x, 0.0)) for x in reps)]) + '\n')
    print(arm, len(T), 'models;', have if C else '-', 'with a count;', 'repaired:', n)
def selftest():
    import tempfile
    d = tempfile.mkdtemp(); globals()['orient'] = lambda T, b: {}
    ex = lambda t, g, *e: ''.join(f'c\tx\t{k}\t{a}\t{b}\t.\t+\t.\ttranscript_id "{t}"; gene_id "{g}";\n' for k, a, b in [('transcript', e[0][0], e[-1][1]), *(('exon', a, b) for a, b in e)])
    open(d + '/fl_u.isoforms.gtf', 'w').write(ex('t1', 'g1', (1, 5), (9, 12)) + ex('t2', 'g1', (1, 5))); open(d + '/fl_u.quant.counts.tsv', 'w').write('ID\th1-1\twtc1\nt1_g1\t3\t4\nt2_g1\t1\t0\n')
    main(d, 'fl_u', None, ('wtc1', 'h1_1')); l = open(d + '/fl_u.counts.tsv').read().split('\n'); assert l[1] == 't1_g1\tg1\t4.0\t3.0', l
    g = open(d + '/fl_u.norm.gtf').read().split('\n'); assert g[0].endswith('transcript_id "t1_g1"; reads "7.0";') and len(g) == 6, g
    print('selftest ok')
if __name__ == '__main__': selftest() if sys.argv[1:] == ['--selftest'] else main(*sys.argv[1:4], sys.argv[4].split(',') if len(sys.argv) > 4 else ())

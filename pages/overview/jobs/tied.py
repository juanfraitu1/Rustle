#!/usr/bin/env python3
"""tied.py SET OUT.json [THREADS]: what exact ties add, as sets (for the UpSet plots, the ideogram and the isoform-by-copies grid of the tab Overview).
SET = a line of RUN/sets.txt (../../performance/jobs/ties/sets.sh); RUN = $TIES_RUN. Rules on, one run on primaries only, one with exact ties.
copies: an isoform = reported intron chains linked by a read that fits them equally well (same read, equal ms, another place). For each isoform at two or more places:
        places reported with ties x places reported from primaries only. Nothing is compared by exon lengths: the reads make the link.
extra:  loci found only with ties (definition of loci.py), human on CHM13: position, and whether half of their exon bases lie in a segmental duplication (SEDEF); the same share for all other loci.
sim:    spliced transcripts with >= 2 reads, all of them tied (bin "every read tied" of score.py): the set of runs and tools that report the exact introns. `tied.py --selftest`"""
import bisect, collections, json, os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f'{H}/../../performance/jobs/ties')
CIG = re.compile(r'(\d+)([MDN=X])'); MS = re.compile(r'\tms:i:(-?\d+)')
BEST_CMD = ['awk', '-F\t', '!/^#/&&$4>1&&$7==$8{print $1"\t"$7}']     # reads with an exact tie and their best score
def introns(pos, cig):
    o = []; q = pos
    for n, k in CIG.findall(cig):
        n = int(n)
        if k == 'N': o.append((q, q + n))
        q += n
    return tuple(o)
def chains(p, keep):
    import gzip; D = collections.defaultdict(list); T = re.compile(r'transcript_id "([^"]+)"')
    with (gzip.open if p.endswith('.gz') else open)(p, 'rt') as h:
        for l in h:
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon' and (keep == '-' or f[0].startswith(keep)): D[T.search(f[8])[1], f[0], f[6]].append((int(f[3]) - 1, int(f[4])))
    o = {}
    for (t, c, s), e in D.items():
        e.sort(); x = tuple((a[1], b[0]) for a, b in zip(e, e[1:]) if b[0] > a[1])
        if x: o[t] = (c, s, x)
    return o
def groups(links):
    P = {}
    def r(x):
        while P.setdefault(x, x) != x: P[x] = P[P[x]]; x = P[x]
        return x
    for l in links:
        for y in l[1:]: P[r(y)] = r(l[0])
        r(l[0])
    G = collections.defaultdict(list); [G[r(x)].append(x) for x in list(P)]; return list(G.values())
def covered(ex, B):      # bases of the exons inside merged intervals B = (starts, ends)
    n = 0
    for a, b in ex:
        i = max(0, bisect.bisect_right(B[0], a) - 1)
        while i < len(B[0]) and B[0][i] < b: n += max(0, min(b, B[1][i]) - max(a, B[0][i])); i += 1
    return n
def merge(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return [x[0] for x in o], [x[1] for x in o]
if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert introns(5, '3S10=1X2I4N3M2D') == ((16, 20),); assert sorted(map(len, groups([(1, 2), (2, 3), (4, 5)]))) == [2, 3]; assert covered([(0, 10), (20, 30)], merge([(5, 8), (7, 25)])) == 10; print('ok'); sys.exit()
    N = os.environ['TIES_RUN']; n, out = sys.argv[1:3]; th = sys.argv[3] if len(sys.argv) > 3 else '8'
    _, kind, bam, fa, truth, keep, pri, own = next(l.rstrip('\n').split('|') for l in open(f'{N}/sets.txt') if l.startswith(n + '|'))
    R = dict(set=n, kind=kind); CP, CO = ({(c, s, x) for c, s, x in chains(p, keep).values()} for p in (pri, own))
    BEST = {}
    for l in subprocess.Popen(BEST_CMD + [bam + '.as_table.tsv'], stdout=subprocess.PIPE, text=True).stdout: q, m = l.split('\t'); BEST[q] = int(m)
    nf = f'{out}.names'; open(nf, 'w').write('\n'.join(BEST) + '\n'); at = collections.defaultdict(set)
    p = subprocess.Popen(['samtools', 'view', '-@', th, '-F', '0x804', '-N', nf, bam], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for l in p.stdout:
        f = l.split('\t', 11); m = MS.search('\t' + f[11])
        if m and int(m[1]) == BEST[f[0]]:
            x = introns(int(f[3]) - 1, f[5])
            if x: at[f[0]].add((f[2], '-' if int(f[1]) & 16 else '+', x))
    assert p.wait() == 0; os.remove(nf); reads = collections.Counter(c for v in at.values() for c in v)
    G = [g for g in groups([sorted(k for k in v if k in CO or k in CP) for v in at.values() if sum(k in CO or k in CP for k in v)]) if len(g) > 1]
    R['tied_reads'] = len(BEST); R['tied_spliced'] = len(at); g = collections.Counter((sum(x in CO for x in v), sum(x in CP for x in v)) for v in G); R['copies'] = sorted([*k, v] for k, v in g.items())
    # candidates for the drawing: two places, both reported with ties, one from primaries only
    R['pairs'] = sorted(([min(reads[x] for x in v), len(v[0][2]), [[x[0], x[1], x[2][0][0], x[2][-1][1], x in CP, x in CO, reads[x]] for x in v]] for v in G if len(v) == 2 and sum(x in CP for x in v) == 1 and all(x in CO for x in v)), key=lambda x: (-x[0], str(x)))[:40]
    sd = f'{fa}.sedef.bed'
    if os.path.exists(sd):
        sys.argv = ['loci.py', '--selftest']
        src = open(f'{H}/../../performance/jobs/ties/loci.py').read().split("if sys.argv[1:] ==")[0]; ns = {'__file__': f'{H}/loci.py'}; exec(src, ns)   # its functions, not its run
        Dp, Do = ns['load'](pri, keep), ns['load'](own, keep); Ep = ns['Exons'](Dp); L = ns['cluster'](Do); by = collections.defaultdict(list)
        for l in open(sd):
            f = l.split('\t')
            if not f[1].isdigit(): continue   # header
            by[f[0]].append((int(f[1]), int(f[2]))); by[f[3]].append((int(f[4]), int(f[5])))
        M = {c: merge(v) for c, v in by.items()}; X, oth = [], [0, 0]
        for x in L:
            m = merge(x[5]); e = list(zip(*m)); s = covered(e, M.get(x[0], ([], []))) >= .5 * sum(b - a for a, b in e)
            if Ep.hit(x[0], x[1], x[5]): oth[0] += s; oth[1] += 1
            else: X.append([x[0], x[2], x[3], int(s)])
        R['extra'] = X; R['other_in_sd'] = oth
    if kind == 'sim':
        rows = [l.rstrip('\n').split('\t') for l in open(os.path.dirname(truth) + '/truth.tsv')][1:]; C = chains(truth, keep); tot, td = collections.Counter(), collections.Counter()
        for l in open(bam + '.as_table.tsv'):
            if l[0] != 't': continue
            f = l.split('\t'); i = int(f[0][1:].split('.')[0]); tot[i] += 1; td[i] += int(f[3]) > 1 and f[6] == f[7]
        T = {C[r[0]] for i, r in enumerate(rows) if r[0] in C and tot[i] >= 2 and td[i] == tot[i]}
        g = dict(x.split('=', 1) for l in open(os.environ['SETS_TSV']) if l.startswith(n + '\t') for x in l.rstrip('\n').split('\t')[9].split(','))
        A = dict(primary=CP, ties=CO, **{t: {c for v in ('primary', 'secondary') if f'{t}.{v}' in g for c in chains(g[f'{t}.{v}'], keep).values()} for t in ('FLAIR', 'IsoQuant', 'StringTie')})   # with or without the tool's own switch for multimappers
        R['sim'] = dict(transcripts=len(T), sets=[[sorted(k), v] for k, v in collections.Counter(frozenset(a for a in A if t in A[a]) for t in T).items()])
    json.dump(R, open(out, 'w')); print(n, R['tied_reads'], R['tied_spliced'], R['copies'], R.get('sim'), len(R.get('extra', [])), R.get('other_in_sd'), *R['pairs'][:15], sep='\n ')

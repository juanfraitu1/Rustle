#!/usr/bin/env python3
"""locus.py OUT.json: the read tracks of the tab Overview, human testis A119b on CHM13. For each NAME=chrom:start-end (a locus that only the run with ties reports):
every place where the reads of that locus fit equally well, with the annotated genes there, the reads (primary or tied there; blocks), and the transcripts of both runs."""
import collections, gzip, json, os, re, subprocess, sys
from tied import BEST_CMD, CIG, MS
W = '/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/comparison'; BAM = f'{W}/bam/A119b.bam'; REF = os.path.expanduser('~/work/jfim/rustle_data/analysis/benchmark_collapse/A119b.chm13v2.0_RefSeq.gtf.gz')
PICK = dict(SSX4='chrX:47811053-47820967', CFC1='chr2:131026688-131031891', BPY2='chrY:24221349-24245333', PRSS40='chr2:131004894-131016168')
def view(*a): return [l.split('\t', 11) for l in subprocess.run(['samtools', 'view', '-F', '0x804', *a], capture_output=True, text=True, check=True).stdout.splitlines()]
def blocks(pos, cig):     # exon blocks: deletions inside an exon are filled
    o = [[pos, pos]]
    for n, k in CIG.findall(cig):
        n = int(n)
        if k == 'N': o.append([o[-1][1] + n] * 2)
        else: o[-1][1] += n
    return o
def models(p, key, regs):
    D = collections.defaultdict(list)
    with (gzip.open if p.endswith('.gz') else open)(p, 'rt') as h:
        for l in h:
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon' and any(f[0] == c and int(f[3]) < b and int(f[4]) > a for c, a, b in regs): g = re.search('gene_name "([^"]+)"', f[8]) or re.search('gene_id "([^"]+)"', f[8]) or re.search('transcript_id "([^"]+)"', f[8]); D[f[0], f[6], re.search('transcript_id "([^"]+)"', f[8])[1], g[1]].append([int(f[3]) - 1, int(f[4])])
    return [(c, s, g, sorted(e)) for (c, s, _, g), e in D.items()]
best = {}
for l in subprocess.Popen(BEST_CMD + [BAM + '.as_table.tsv'], stdout=subprocess.PIPE, text=True).stdout: q, m = l.split('\t'); best[q] = int(m)
out = []
for name, r in PICK.items():
    Q = {f[0] for f in view(BAM, r) if f[0] in best and int(MS.search('\t' + f[11])[1]) == best[f[0]]}; nf = sys.argv[1] + '.names'; open(nf, 'w').write('\n'.join(Q) + '\n')
    A = [f for f in view('-@', '16', '-N', nf, BAM) if int(MS.search('\t' + f[11])[1]) == best[f[0]]]; os.remove(nf); P = []     # every place where they tie
    for c, a, b in sorted((f[2], int(f[3]) - 1, blocks(int(f[3]) - 1, f[5])[-1][1]) for f in A):
        if P and P[-1][0] == c and a < P[-1][2]: P[-1][2] = max(P[-1][2], b); P[-1][3] += 1
        else: P.append([c, a, b, 1])
    P = [p for p in P if p[3] >= .3 * len(Q)]; regs = [(c, a - 300, b + 300) for c, a, b, _ in P]; G = [models(REF, 0, regs), models(f'{W}/runs/A119b/pri/x.final.gtf', 0, regs), models(f'{W}/runs/A119b/def/x.final.gtf', 0, regs)]; pl = []
    for c, a, b in regs:
        R = []
        for f in view(BAM, f'{c}:{a + 1}-{b}'):
            sec = int(f[1]) & 256; t = f[0] in best; m = int(MS.search('\t' + f[11])[1])
            if sec and not (t and m == best[f[0]]): continue
            B = blocks(int(f[3]) - 1, f[5]); R.append([f[0], ('tie' if t else 'own') if not sec else 'sec', '-' if int(f[1]) & 16 else '+', B])
        inside = lambda M: [[s, g, e] for k, s, g, e in M if k == c and e[0][0] < b and e[-1][1] > a]
        pl.append(dict(chrom=c, start=a, end=b, ref=inside(G[0]), primary=inside(G[1]), ties=inside(G[2]), reads=R))
    out.append(dict(name=name, tied=len(Q), places=pl)); print(name, len(Q), [(p['chrom'], p['start'], p['end'], sorted({g for _, g, _ in p['ref']}), dict(collections.Counter(x[1] for x in p['reads'])), len(p['primary']), len(p['ties']), [(s, len(e), e[0][0], e[-1][1]) for s, _, e in p['ties']]) for p in pl], sep='\n  ')
json.dump(out, open(sys.argv[1], 'w'), separators=(',', ':'))

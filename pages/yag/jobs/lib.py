"""Libraries, genes and the molecule rule shared by the jobs."""
import sys, os, csv, collections
W = '/anvme/workspace/v138da13-rustle'; A = W + '/reads_targeted_yag_PRJNA911852/asm'; O = W + '/yag_depth_2026-12-29'
_a, sys.argv = sys.argv, ['x', '--selftest']; sys.path[:0] = [A, A + '/..']
import score as S, yag_check as Y
sys.argv = _a; union, chain = Y.union, S.chain
FA = lambda sp: os.path.expanduser('~/data/chm13/chm13v2.0.fa') if sp == 'HSA' else f'{W}/genomes/{sp}/{sp}.fa'
TARGETED = 'HSA_A119c HSA_A014a GGO_2006-91 PTR_9423-1 PTR_8720-2 PPA_5013 PAB_1991-51 PPY_3405'.split()
UNTARGETED = dict(HSA='HSA/A119b.t2t_slim.bam', GGO='GGO/GGO_slim.bam', PTR='PTR/PTR_SRR22306524_slim.bam', PPA='PPA/PPA_SRR22306523_slim.bam', PAB='PAB/PAB_slim.bam', PPY='PPY/PPY_slim.bam')
PAIR = dict(PTR='PTR_8720-2', PPA='PPA_5013', PAB='PAB_1991-51', PPY='PPY_3405')   # same animal in both libraries
BAM = {**{n: f'{A}/{n}/x.bam' for n in TARGETED}, **{t + '_untargeted': f'{W}/reads/{b}' for t, b in UNTARGETED.items()}}
def genes(sp):
    if sp == 'HSA':
        y, raw = Y.load(os.path.expanduser('~/data/denovo_eval/chm13v2.0_gencode.genes.gff3'), W + '/r2567_intron_gene_map/chm13.exons.gff3'); return y, S.merge(raw)
    gff = os.path.expanduser('~/data/denovo_eval/GGO_genomic.gff') if sp == 'GGO' else f'{W}/genomes/{sp}/{sp}_genomic.gff'; y, G = Y.load(gff, None)
    # yag_check.py's list lacks the ape pseudogenes ("...-like" of other families) and BPY2 ("testis-specific basic protein Y 2"): added from row 2596's list
    bio = {}
    for f in Y.lines(gff, y):
        if f[2] in ('gene', 'pseudogene'): d = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x); bio[d['Name']] = d.get('gene_biotype')
    for g in G.values(): g['ex'] = [tuple(x) for x in g['ex']]
    for r in csv.DictReader(open(f'{W}/r2596_yag_groups/v2/{sp}/y.genes.tsv'), delimiter='\t'):
        ex = [tuple(map(int, x.split('-'))) for x in r['exons'].split(',')]; n = r['gene'].split('@')[0]
        if not any(g['strand'] == r['strand'] and s < e2 and s2 < e for g in G.values() for s2, e2 in g['ex'] for s, e in ex):
            assert n not in G, n; G[n] = dict(group=r['family'], strand=r['strand'], biotype=bio.get(n), name=n, s=ex[0][0] + 1, e=ex[-1][1], ex=ex)
    return y, G
def molecules(X, t=3):
    """reads (introns, start, end) -> molecule number of each read; asm/molecules.py's rule: same introns, both ends within t of the commonest pair of ends"""
    by = collections.defaultdict(list); out = [0] * len(X); n = 0
    for i, (c, s, e) in enumerate(X): by[c].append((s, e, i))
    for v in by.values():
        c = collections.Counter((s, e) for s, e, _ in v); left = sorted(c, key=lambda k: (-c[k], k)); of = {}
        while left:
            s, e = left[0]
            for k in left:
                if abs(k[0] - s) <= t and abs(k[1] - e) <= t: of[k] = n
            left = [k for k in left if k not in of]; n += 1
        for s, e, i in v: out[i] = of[s, e]
    return out
assert molecules([((), 1, 100)] * 3 + [((), 3, 102), ((), 9, 100), (((5, 6),), 1, 100)]) == [0, 0, 0, 0, 1, 2]

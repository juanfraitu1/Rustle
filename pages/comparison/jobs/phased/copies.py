"""copies.py BASE HAP_TRUTH_DIR REF.fa BAM GFF3.gz OUT : the drawings of the phasing page -> tables/phased/copies.json   (after 5_both.sbatch; needs pysam)
BASE = 2_phase.sbatch's phase/dev/base (main.gtf and win.*.paf one folder up). OUT holds both.json. Group 1 / 2 = Rustle's haplotype 0 / 1; the parents are read only after the genes are chosen.
Rules set before looking (2026-12-29). Genes named by the annotated gene that shares most introns; names with a dot (clone names) are left out.
 split: 30 or more reads in each group, the drawn transcript = the gene's transcript with most phased reads, 4 to 8 phased sites in its exons, 4 to 12 exons; the three genes with the most equal groups, one per chromosome. Drawn: 8 random reads per group that cover two or more of the letters.
 spliced: introns whose use differs between the groups (call = 1), 20 or more reads across the place in each group; an intron has a broken splice site when exactly one parent has GT/GC..AG at its ends and the other has other letters there.
 Changed after the first look: ends that one parent lacks (a deletion) are counted apart; there the aligner writes the missing DNA as an intron, which is no splicing.
 Test over all called introns: the group that uses the intron more belongs to the parent with the intact site. Drawn: the three genes with the largest difference among the introns with a broken site.
 Changed 2027-01-02: a gene whose other splice site is more than 60 bases away is passed over, as its letters do not fit one drawing (CFLAR, 4 kb)."""
import collections, gzip, json, os, random, sys
def intact(d): return d[:2] in ('GT', 'GC') and d[2:] == 'AG'
def ends(get, s, e, strand):      # get(position) -> base; the intron's two first and two last bases on its strand
    b = [get(p) for p in (s, s + 1, e - 2, e - 1)]
    if None in b: return None
    return ''.join(b) if strand == '+' else ''.join({'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}.get(x, '-') for x in reversed(b))
def selftest():
    s = dict(zip(range(10), 'AGTCCCAGAA')); assert ends(s.get, 1, 8, '+') == 'GTAG' and intact('GTAG') and not intact('ATAG'); r = dict(zip(range(8), 'CTAAAAAC')); assert ends(r.get, 0, 8, '-') == 'GTAG' and ends(r.get, 0, 9, '-') is None; print('ok')
def main(base, truth, ref, bam, gff, out):
    import pysam; sys.path.insert(0, truth); import hap_truth as H
    fa = pysam.FastaFile(ref); up = os.path.dirname(base.rstrip('/')); tab = lambda f: (dict(zip(h, l.rstrip('\n').split('\t'))) for fh in [open(f)] for h in [next(fh).rstrip('\n').split('\t')] for l in fh)
    T = {}; tx = {}
    for l in open(up + '/main.gtf'):
        f = l.split('\t')
        if f[2] == 'exon': t = f[8].split('transcript_id "')[1].split('"')[0]; tx.setdefault(t, (f[0], f[6], []))[2].append((int(f[3]) - 1, int(f[4])))
    for v in tx.values(): v[2].sort()
    intr = lambda x: [(a[1], b[0]) for a, b in zip(x, x[1:])]
    known = collections.defaultdict(set); gene = {}; par = {}; ex = collections.defaultdict(list)
    for l in gzip.open(gff, 'rt'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        if f[2] == 'gene': gene[a['ID']] = a.get('gene_name', a['ID'])
        elif f[2] == 'transcript': par[a['ID']] = a['Parent']
        elif f[2] == 'exon': ex[a['Parent']].append((f[0] + f[6], int(f[3]) - 1, int(f[4])))
    for t, x in ex.items():
        x.sort()
        for a, b in zip(x, x[1:]): known[a[0], a[2], b[1]].add(gene[par[t]])
    G = {r['gene']: r for r in tab(base + '/x.hap.genes.tsv')}; txs = collections.defaultdict(list)
    for r in tab(base + '/x.hap.transcripts.tsv'): txs[r['gene']].append(r)
    def name(g):
        c = collections.Counter(n for r in txs[g] for i in intr(tx[r['transcript']][2]) for n in known.get((r['chrom'] + r['strand'], *i), ()))
        return min(c, key=lambda n: (-c[n], n)) if c else None
    S = collections.defaultdict(list)
    for l in open(base + '/x.hap.vcf'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        if f[6] != 'PASS' or not f[7].endswith('HAP'): continue
        v = f[9].split(':'); hc = list(map(int, v[3].split(','))); S[f[7].split('GENE=')[1].split(';')[0]].append(dict(p=int(f[1]) - 1, ref=f[3], alt=f[4], h=[f[4] if x == '1' else f[3] for x in v[0].split('|')], hc=hc))
    P = [H.chunks(up + '/win.mat.paf'), H.chunks(up + '/win.pat.paf')]; lo = {}
    for l in open(base + '/x.hap.callable.bed'): c, a, b, g = l.split(); lo[g] = min(lo.get(g, 10**12), int(a))
    def parent(g, p):      # the mother's and the father's base at a reference position
        c = G[g]['chrom']; w0 = max(0, lo[g] - H.FLANK); b = [H.base(x.get(f'{g}|{c}|{w0}', ()), p - w0) for x in P]; return [fa.fetch(c, p, p + 1).upper() if x == '=' else x for x in b]
    def owner(g):          # which parent group 1 belongs to by the bases: 0 mother, 1 father, None undecided
        n = [0, 0]
        for s in S[g]:
            b = parent(g, s['p'])
            if None in b or b[0] == b[1]: continue
            for i in (0, 1): n[i] += b[i] == s['h'][0] and b[1 - i] == s['h'][1]
        return None if n[0] == n[1] else int(n[1] > n[0])
    def exonic(t, p): return any(a <= p < b for a, b in tx[t][2])
    def reads(c, a, b, ids, want):       # reads of the picture: the base at every site
        o = {}
        with pysam.AlignmentFile(bam) as B:
            for r in B.fetch(c, a, b):
                if r.query_name not in ids or r.is_secondary or r.is_supplementary: continue
                q = {p: i for i, p in r.get_aligned_pairs(matches_only=True) if p in want}; o[r.query_name] = [r.query_sequence[q[p]] if p in q else None for p in want]
        return o
    def assigned(gs):
        o = collections.defaultdict(lambda: ([], []))
        with gzip.open(base + '/x.hap.reads.tsv.gz', 'rt') as f:
            next(f)
            for l in f:
                g, r, h = l.rstrip('\n').split('\t')
                if g in gs: o[g][int(h)].append(r)
        return o
    n = collections.Counter()
    # split
    cand = []
    for g, r in G.items():
        k = (int(r['haplotype0_reads']), int(r['haplotype1_reads']))
        if min(k) < 30: continue
        t = max(txs[g], key=lambda x: (int(x['haplotype0_reads']) + int(x['haplotype1_reads']), x['transcript']), default=None)
        if not t: continue
        t = t['transcript']; s = [x for x in S[g] if exonic(t, x['p'])]
        if not 4 <= len(s) <= 8 or not 4 <= len(tx[t][2]) <= 12: continue
        m = name(g)
        if m and '.' not in m: cand.append((abs(k[0] - k[1]) / sum(k), -sum(k), g, t, m, k))
    n['split candidates'] = len(cand); split = []; chroms = set()
    for d, _, g, t, m, k in sorted(cand):
        if G[g]['chrom'] in chroms: continue
        chroms.add(G[g]['chrom']); split.append(dict(gene=m, id=g, chrom=G[g]['chrom'], strand=tx[t][1], exons=tx[t][2], groups=k, sites=[x for x in S[g] if exonic(t, x['p'])]))
        if len(split) == 3: break
    A = assigned({x['id'] for x in split}); R = random.Random(3050)
    for x in split:
        want = [s['p'] for s in x['sites']]; ids = {r: h for h in (0, 1) for r in A[x['id']][h]}; o = reads(x['chrom'], x['exons'][0][0], x['exons'][-1][1], ids, want)
        for s in x['sites']: s['parents'] = parent(x['id'], s['p'])
        x['owner'] = owner(x['id']); x['reads'] = [dict(h=h, b=o[r]) for h in (0, 1) for r in sorted(R.sample(sorted(k for k in o if ids[k] == h and sum(b is not None for b in o[k]) > 1), 8))]
    # spliced
    J = list(tab(base + '/x.hap.junctions.tsv')); strand = {g: r[0]['strand'] for g, r in txs.items() if r}
    J = [j for j in J if strand.get(j['gene']) in ('+', '-')]
    def refends(j, i, k): c = j['chrom']; return ends(lambda p: fa.fetch(c, p, p + 1).upper(), int(j['intron_start']) + i, int(j['intron_end']) + k, strand[j['gene']])
    off = max((sum(intact(refends(j, i, k) or '----') for j in J[::200]), i, k) for i in (-1, 0, 1) for k in (-1, 0, 1)); n['offset'] = off
    test = []
    for j in J:
        g = j['gene']; s, e = int(j['intron_start']) + off[1], int(j['intron_end']) + off[2]; call = j['call'] == '1'
        if min(int(j['spanning0']), int(j['spanning1'])) < 20: continue
        two = [ends(lambda p, i=i: parent(g, p)[i], s, e, strand[g]) for i in (0, 1)]; n['tested', call] += 1
        if None in two: n['no parent sequence', call] += 1; continue
        w = [intact(x) for x in two]
        if w[0] == w[1]: continue
        if '-' in ''.join(two): n['deletion in one parent', call] += 1; continue
        n['broken in one parent', call] += 1; own = owner(g)
        if own is None: n['owner undecided', call] += 1; continue
        u = [int(j[f'used{i}']) / int(j[f'spanning{i}']) for i in (0, 1)]; u = u if own == 0 else u[::-1]      # mother's, father's copy
        n['right direction', call] += (u[0] > u[1]) == w[0]
        test.append(dict(gene=g, intron=(s, e), use=[round(x, 3) for x in u], reads=[(int(j[f'used{i}']), int(j[f'spanning{i}'])) for i in ((0, 1) if own == 0 else (1, 0))], site=two, call=call))
    per = json.load(open(out + '/both.genes.json')); differ = {l.split('\t')[6] for l in open(base + '/dump.tsv') if l.startswith('truth')}; rest = [g for g in G if g not in per]
    n['genes'], n['not split'], n['not split, no letter differs'] = len(G), len(rest), sum(g not in differ for g in rest)
    n['genes with a called intron'] = len({j['gene'] for j in J if j['call'] == '1'}); spliced = []
    for x in sorted((x for x in test if x['call']), key=lambda x: (-abs(x['use'][0] - x['use'][1]), x['gene'], x['intron'])):
        m = name(x['gene'])
        if not m or '.' in m or any(y['gene'] == m for y in spliced): continue
        g = x['gene']; own = owner(g)
        js = [dict(intron=(int(j['intron_start']) + off[1], int(j['intron_end']) + off[2]), n=[(int(j[f'used{i}']), int(j[f'spanning{i}'])) for i in ((0, 1) if own == 0 else (1, 0))]) for j in J if j['gene'] == g]
        s, e = x['intron']; lost = x['use'].index(min(x['use'])); alt = max((j for j in js if (j['intron'][0] == s) != (j['intron'][1] == e)), key=lambda j: j['n'][lost][0] / max(1, j['n'][lost][1]))      # what the copy with the broken site does instead
        k = int(alt['intron'][0] == s); a, b = sorted((x['intron'][k], alt['intron'][k]))
        if b - a > 60: n['other site too far to draw'] += 1; continue
        at = list(range(a - 8, b + 8)); let = [[parent(g, p)[i] for p in at] for i in (0, 1)]; assert not {None, '-'} & set(let[0] + let[1])
        cut = [x['intron'][k] - a + 8, alt['intron'][k] - a + 8]; right = k == 1       # letters before the cut are exon (left end of the intron) or intron (right end)
        if strand[g] == '-': let = [[c.translate(H.COMP) for c in reversed(v)] for v in let]; cut = [len(at) - c for c in cut]; right = not right
        spliced.append(dict(x, gene=m, id=g, chrom=G[g]['chrom'], strand=strand[g], groups=[int(G[g][f'haplotype{i}_reads']) for i in ((0, 1) if own == 0 else (1, 0))],
                            alt=alt, letters=[''.join(v) for v in let], cuts=cut, acceptor=right))
        if len(spliced) == 3: break
    json.dump(dict(both=json.load(open(out + '/both.json')), counts={str(k): v for k, v in n.items()}, split=split, spliced=spliced, broken=[x for x in test if x['call']]), open(out + '/copies.json', 'w'), indent=None)
    for k, v in n.items(): print(k, v)
    for x in split: print(x['gene'], x['id'], x['groups'], 'owner', x['owner'], [(s['h'], s['parents'], s['hc']) for s in x['sites']])
    for x in spliced: print(x['gene'], x['id'], x['intron'], x['use'], x['reads'], x['site'], x['alt'], x['letters'], x['cuts'], x['acceptor'])
if __name__ == '__main__': selftest() if sys.argv[1:] == ['selftest'] else main(*sys.argv[1:])

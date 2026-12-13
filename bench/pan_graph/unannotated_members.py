#!/usr/bin/env python3
"""Row 2316: expressed unannotated family members. A transcribed locus with no gene of the annotation on either
strand, which the family layers put in a family with a named member, is reported with that family.

    unannotated_members.py run PREFIX GENOME.fa OUT --annot A --hgnc HGNC.txt --paralogs PARALOGS.tsv
                           [--heldout B | --leave-one-out] [--repeats BED] [--threads N]
    unannotated_members.py report OUT.stats.tsv [...]        pooled counts and the registered shares
    unannotated_members.py --selftest

PREFIX = a pipeline run after `all` and `proteins` (PREFIX.copies.gtf, PREFIX.fam.copies.tsv,
PREFIX.proteins.pf.union.copies.tsv). An annotation is a GFF3 with gene / pseudogene lines and exon lines carrying
`gene=` (RefSeq, Liftoff), or `cat:BED:MAP.tsv` (CAT consensus as 13-column bed, gene name in column 13; MAP = bed
contig <tab> genome contig). minimap2 on PATH, pysam and numpy in the Python.
Writes OUT.tsv (one line per expressed locus that is unannotated in A, or in a family; columns below) and
OUT.stats.tsv (counts). Definitions: docs/PREREG_unannotated_members_2026-12-10.md.
  locus      assembled gene with a transcript that has reads of its own (not `homology_only`)
  family     the gene-family row (union of the multi-copy family and the protein tier) sharing most exon bases
  call       unannotated + family of >= 2 rows + at least one member on a gene with an approved HGNC symbol
  nearest    best `minimap2 -x asm20` hit of the locus's transcript among the named members' genes, with identity
             (`.` = a relative only the protein tier reaches)
  baseline   the same alignment against every named gene of A, best gene wins
--heldout B: a call is judged where B has a gene with an HGNC symbol on the locus. --leave-one-out: every locus on a
named gene g is treated as unannotated; g's symbol is taken out of the members and out of the baseline's targets.
shortcut: names are HGNC symbols, so a species whose annotation carries no human symbols has no named member; give a
symbol table for another clade before using it there."""
import sys, os, re, gzip, csv, bisect, subprocess, collections, statistics

BIN = 100000
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

class Index:                                                    # intervals by contig, half-open
    def __init__(self): self.b = collections.defaultdict(list)
    def add(self, c, s, e, x):
        for k in range(s // BIN, (e - 1) // BIN + 1): self.b[c, k].append((s, e, x))
    def hits(self, c, s, e):                                    # -> {(start, end, object)} overlapping
        return {h for k in range(s // BIN, (e - 1) // BIN + 1) for h in self.b.get((c, k), ()) if h[0] < e and s < h[1]}

class Gene:
    __slots__ = ('name', 'chrom', 'strand', 'start', 'end', 'tx', 'desc', 'n')
    def __init__(self, name, chrom, strand, start, end, desc=''):
        self.name, self.chrom, self.strand, self.start, self.end, self.tx, self.desc, self.n = name, chrom, strand, start, end, collections.defaultdict(list), desc, 0
    def longest(self):
        return max(self.tx.values(), key=lambda ex: (sum(e - s for s, e in ex), ex)) if self.tx else None

def read_annotation(spec):                                      # -> [Gene]
    if spec.startswith('cat:'):
        _, bed, mp = spec.split(':'); m = dict(l.split('\t')[:2] for l in open(mp)); raw = collections.defaultdict(list)
        for l in open(bed):
            f = l.rstrip('\n').split('\t')
            if f[0] not in m: continue
            s = int(f[1]); ex = [(s + int(o), s + int(o) + int(z)) for o, z in zip(f[11].rstrip(',').split(','), f[10].rstrip(',').split(','))]
            raw[m[f[0]], f[5], f[12]].append((s, int(f[2]), f[3], ex))
        out = []
        for (c, strand, name), T in raw.items():                # transcripts of one name that overlap = one gene
            T.sort(); g = None
            for s, e, t, ex in T:
                if g is None or s >= g.end: g = Gene(name, c, strand, s, e); out.append(g)
                g.end = max(g.end, e); g.tx[t] = ex
        return out
    out, by = [], collections.defaultdict(list)
    for l in (gzip.open(spec, 'rt') if spec.endswith('.gz') else open(spec)):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        if f[2] in ('gene', 'pseudogene'):
            n = re.search(r'(?:^|;)gene=([^;]+)', f[8]) or re.search(r'(?:^|;)Name=([^;]+)', f[8])
            if not n: continue
            d = re.search(r'(?:^|;)description=([^;]+)', f[8])
            g = Gene(n.group(1), f[0], f[6], int(f[3]) - 1, int(f[4]), d.group(1) if d else ''); out.append(g); by[f[0], g.name].append(g)
        elif f[2] == 'exon':
            n = re.search(r'(?:^|;)gene=([^;]+)', f[8]); t = re.search(r'(?:^|;)transcript_id=([^;]+)', f[8]) or re.search(r'(?:^|;)Parent=([^;]+)', f[8])
            if not n or not t: continue
            s, e = int(f[3]) - 1, int(f[4])
            for g in by.get((f[0], n.group(1)), ()):
                if g.strand == f[6] and g.start <= s and e <= g.end: g.tx[t.group(1)].append((s, e)); break
    return out

class Names:                                                    # HGNC symbols and what is related to what
    def __init__(self, hgnc, paralogs):
        self.groups, self.ens, self.par = {}, {}, collections.defaultdict(set)
        for r in csv.DictReader(open(hgnc), delimiter='\t'):
            self.groups[r['symbol']] = {g for g in r['gene_group_id'].split('|') if g}; self.ens[r['symbol']] = r['ensembl_gene_id']
        for r in csv.reader(open(paralogs), delimiter='\t'):
            if len(r) > 1 and r[1] and not r[0].startswith('Gene'):
                x, y = r[0].split('.')[0], r[1].split('.')[0]; self.par[x].add(y); self.par[y].add(x)
    def named(self, s): return s in self.groups
    def related(self, a, b):
        return a == b or bool(self.groups[a] & self.groups[b]) or (self.ens[b] in self.par.get(self.ens[a], ()) if self.ens[a] and self.ens[b] else False)
    def universe(self, symbols):                                # counts of the visible named genes -> has_relative(symbol)
        n = collections.Counter(symbols); by_group = collections.defaultdict(set); ens = {self.ens[s] for s in n if self.ens[s]}
        for s in n:
            for g in self.groups[s]: by_group[g].add(s)
        def has(s, own=0):                                      # own = genes of this symbol that are the locus itself
            return n[s] > own or any(by_group[g] - {s} for g in self.groups[s]) or bool(self.par.get(self.ens[s], set()) & ens)
        return has

def merged(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]

def overlap(a, b):                                              # bases shared by two exon lists (each merged)
    return sum(max(0, min(e, f) - max(s, t)) for s, e in a for t, f in b)

class Repeats:
    def __init__(self, bed):
        import numpy as np
        raw = collections.defaultdict(list)
        for l in open(bed):
            f = l.split('\t', 3); raw[f[0]].append((int(f[1]), int(f[2])))
        self.s, self.cum = {}, {}
        for c, iv in raw.items():
            m = merged(iv); self.s[c] = (np.array([x[0] for x in m]), np.array([x[1] for x in m]))
            self.cum[c] = np.concatenate([[0], np.cumsum(self.s[c][1] - self.s[c][0])])
        self.np = np
    def covered(self, c, a, b):                                 # repeat bases in [a, b)
        if c not in self.s: return 0
        S, E = self.s[c]; i = int(self.np.searchsorted(E, a, 'right')); j = int(self.np.searchsorted(S, b, 'left'))
        if j <= i: return 0
        return int(self.cum[c][j] - self.cum[c][i]) - max(0, a - int(S[i])) - max(0, int(E[j - 1]) - b)
    def share(self, c, ex):
        return sum(self.covered(c, s, e) for s, e in ex) / max(1, sum(e - s for s, e in ex))

def read_loci(gtf):                                             # -> {gene_id: locus dict} of the transcripts with reads of their own
    T, E = {}, collections.defaultdict(list)
    for l in open(gtf):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'exon': E[t].append((int(f[3]) - 1, int(f[4]))); continue
        st = re.search(r'copies_status "([^"]+)"', f[8]); r = re.search(r'(?:^|; )reads "([0-9.]+)"', f[8])
        if st and st.group(1) == 'homology_only': continue
        T[t] = (re.search(r'gene_id "([^"]+)"', f[8]).group(1), f[0], f[6], float(r.group(1)) if r else 0.0)
    L = {}
    for t, (g, c, strand, r) in T.items():
        if not E[t]: continue
        x = L.setdefault(g, {'id': g, 'chrom': c, 'strand': strand, 'reads': 0.0, 'tx': []}); x['reads'] += r; x['tx'].append((r, sorted(E[t])))
    for x in L.values():
        x['exons'] = merged(e for _, ex in x['tx'] for e in ex); x['start'], x['end'] = x['exons'][0][0], x['exons'][-1][1]
        x['rep'] = max(x['tx'], key=lambda v: (v[0], sum(e - s for s, e in v[1])))[1]; x['spliced'] = any(len(ex) > 1 for _, ex in x['tx'])
    return L

def family_rows(prefix):                                       # -> [(family, contig, strand, exons, tier)], exon index of the rows
    """The gene-family table plus the rows of the multi-copy families it lacks (loci without a protein of their own),
    each in the gene family most rows of its multi-copy family are in. Tier: `multi-copy` = overlaps a row of the stage."""
    ex = lambda v: [tuple(int(x) for x in p.split('-')) for p in v.split(',')]
    U = [(f[0], f[1], f[2], ex(f[3])) for f in (l.rstrip('\n').split('\t') for l in list(open(prefix + '.proteins.pf.union.copies.tsv'))[1:])]
    ST = [(f[0], f[3], f[7], ex(f[9])) for f in (l.rstrip('\n').split('\t') for l in list(open(prefix + '.fam.copies.tsv'))[1:])]
    ux = Index()
    for k, r in enumerate(U):
        for s, e in r[3]: ux.add(r[1], s, e, k)
    to, hit, staged = collections.defaultdict(collections.Counter), {}, set()
    for i, r in enumerate(ST):
        h = {k for s, e in r[3] for _, _, k in ux.hits(r[1], s, e) if U[k][2] == r[2]}; hit[i] = h; staged |= h
        for k in h: to[r[0]][U[k][0]] += 1
    rows = [(r[0], r[1], r[2], r[3], 'multi-copy' if k in staged else 'protein') for k, r in enumerate(U)]
    rows += [(to[r[0]].most_common(1)[0][0] if to[r[0]] else r[0], r[1], r[2], r[3], 'multi-copy') for i, r in enumerate(ST) if not hit[i]]
    rx = Index()
    for k, r in enumerate(rows):
        for s, e in r[3]: rx.add(r[1], s, e, k)
    return rows, rx

def best_gene(ix, c, strand, exons):                            # gene of an exon index with the most shared exon bases on strand
    n = collections.Counter()
    for s, e in exons:
        for a, b, g in ix.hits(c, s, e):
            if g.strand == strand: n[g] += min(e, b) - max(s, a)
    return max(n, key=lambda g: (n[g], -g.n)) if n else None

def exon_index(genes):
    ix = Index()
    for k, g in enumerate(genes):
        g.n = k
        for s, e in merged(x for ex in g.tx.values() for x in ex) or [(g.start, g.end)]: ix.add(g.chrom, s, e, g)
    return ix

def spliced_seq(fa, c, strand, ex):
    s = ''.join(fa.fetch(c, a, b) for a, b in ex).upper()
    return s if strand == '+' else s.translate(COMP)[::-1]

def align(q, t, threads):                                       # -> {query: [(score, target, identity)] best first}
    r = subprocess.run(['minimap2', '-c', '-x', 'asm20', '-N', '50', '-p', '0.1', '-t', str(threads), t, q], capture_output=True, text=True)
    if r.returncode: sys.exit('minimap2 failed: ' + r.stderr[-300:])
    H = collections.defaultdict(list)
    for l in r.stdout.splitlines():
        f = l.split('\t'); a = next((int(x[5:]) for x in f[12:] if x.startswith('AS:i:')), 0)
        if f[4] == '+': H[f[0]].append((a, f[5], int(f[9]) / max(1, int(f[10]))))
    return {k: sorted(v, reverse=True) for k, v in H.items()}

def right(N, truth, members):                                   # -> (related to >= half of the named members, related to any)
    k = sum(N.related(truth, m) for m in members)
    return 2 * k >= len(members) and k > 0, k > 0

def run(a):
    import pysam
    opt = lambda k, d=None: a[a.index(k) + 1] if k in a else d
    prefix, genome, out = a[0], a[1], a[2]; loo = '--leave-one-out' in a; threads = int(opt('--threads', 8))
    N = Names(opt('--hgnc'), opt('--paralogs')); V = read_annotation(opt('--annot')); H = read_annotation(opt('--heldout')) if opt('--heldout') else None
    rep = Repeats(opt('--repeats')) if opt('--repeats') else None; fa = pysam.FastaFile(genome)
    vx = exon_index(V); span = Index()
    for g in V: span.add(g.chrom, g.start, g.end, g)
    hx = exon_index(H) if H else None
    L = read_loci(prefix + '.copies.gtf')
    rows, rx = family_rows(prefix); size = collections.Counter(r[0] for r in rows); fam_rows = collections.defaultdict(list)
    for k, r in enumerate(rows):
        g = best_gene(vx, r[1], r[2], r[3])
        fam_rows[r[0]].append((k, r[0], r[1], r[2], r[3], g.name if g is not None and N.named(g.name) else None, r[4]))
    recs = {x[0]: x for v in fam_rows.values() for x in v}
    has_rel = N.universe([g.name for g in V if N.named(g.name)])
    todo = []
    for x in L.values():
        x['gene'] = best_gene(vx, x['chrom'], x['strand'], x['exons']); x['annotated'] = bool(span.hits(x['chrom'], x['start'], x['end']))
        n = collections.Counter()
        for s, e in x['exons']:
            for p, q, k in rx.hits(x['chrom'], s, e):
                if recs[k][3] == x['strand']: n[k] += overlap([(s, e)], recs[k][4])
        x['rows'] = set(n); x['fam'] = recs[max(n, key=lambda k: (n[k], -k))] if n else None
        if x['fam'] is not None and size[x['fam'][1]] < 2: x['fam'] = None
        g = x['gene']; x['own'] = g.name if loo and g is not None and N.named(g.name) else None
        x['unit'] = (x['own'] is not None) if loo else not x['annotated']        # the loci the test is about
        x['members'] = [] if x['fam'] is None else [r[5] for r in fam_rows[x['fam'][1]] if r[0] not in x['rows'] and r[5] and r[5] != x['own']]
        x['call'] = x['unit'] and bool(x['members'])
        t = best_gene(hx, x['chrom'], x['strand'], x['exons']) if hx else None
        x['truth'] = x['own'] if loo else (t.name if t is not None and N.named(t.name) else None)
        x['rep_share'] = rep.share(x['chrom'], x['exons']) if rep else float('nan')
        if x['unit']: todo.append(x)
    named = [g for g in V if N.named(g.name) and g.tx]
    q, t = out + '.q.fa', out + '.t.fa'
    with open(t, 'w') as f:
        for k, g in enumerate(named): f.write(f'>{k}\n{spliced_seq(fa, g.chrom, g.strand, merged(g.longest()))}\n')
    with open(q, 'w') as f:
        for x in todo: f.write(f'>{x["id"]}\n{spliced_seq(fa, x["chrom"], x["strand"], x["rep"])}\n')
    A = align(q, t, threads) if todo else {}
    for x in todo:
        here = {g.n for _, _, g in span.hits(x['chrom'], x['start'], x['end'])}          # a gene lying on the locus is not a relative found by alignment
        hits = [(s, named[int(k)].name, i) for s, k, i in A.get(x['id'], ()) if named[int(k)].name != x['own'] and named[int(k)].n not in here]
        x['base'] = hits[0][1] if hits else None
        inf = [h for h in hits if h[1] in set(x['members'])]; x['near'] = (inf[0][1], inf[0][2]) if inf else ('.', None)
    S = collections.Counter(); S['loci'] = len(L); S['units'] = len(todo)
    with open(out + '.tsv.tmp', 'w') as f:
        f.write('locus\tchrom\tstart\tend\tstrand\tspliced\treads\trepeat_share\tannotated_gene\tfamily\tfamily_rows\ttier\tnamed_members\tnames\tnearest_named\tidentity\tcall\theldout_symbol\tname_right\tbaseline_gene\tbaseline_right\n')
        for x in sorted(L.values(), key=lambda v: (v['chrom'], v['start'])):
            if not x['unit'] and x['fam'] is None: continue
            fam = x['fam']; mem = x['members']; tr = x['truth']
            rj = right(N, tr, mem) if x['call'] and tr else None; bj = N.related(tr, x['base']) if x['unit'] and tr and x.get('base') else None
            if x['call']:
                S['calls'] += 1; S['calls_spliced' if x['spliced'] else 'calls_unspliced'] += 1; S['calls_' + fam[6]] += 1
                S['calls_repeat_dominated'] += x['rep_share'] >= 0.5
                if tr: S['judged'] += 1; S['right'] += rj[0]; S['right_any'] += rj[1]
            if x['unit'] and tr:
                S['units_with_symbol'] += 1
                if x.get('base'): S['base_judged'] += 1; S['base_right'] += bj
                if has_rel(tr, 1 if loo else 0):
                    S['members_truth'] += 1; S['returned'] += x['call']; S['returned_right'] += bool(rj and rj[0]); S['base_returned'] += bool(x.get('base')); S['base_returned_right'] += bool(bj)
            top = ','.join(k for k, _ in collections.Counter(mem).most_common(3)) or '.'
            near = x.get('near', ('.', None)); g = x['gene']
            f.write('\t'.join(str(v) for v in (x['id'], x['chrom'], x['start'] + 1, x['end'], x['strand'], int(x['spliced']), f'{x["reads"]:g}', f'{x["rep_share"]:.3f}',
                    g.name if g is not None else ('.' if not x['annotated'] else 'other_strand_or_intron'), fam[1] if fam else '.', size[fam[1]] if fam else 0, fam[6] if fam else '.',
                    len(mem), top, near[0], '.' if near[1] is None else f'{near[1]:.3f}', int(x['call']), tr or '.',
                    '.' if rj is None else int(rj[0]), x.get('base') or '.', '.' if bj is None else int(bj))) + '\n')
    os.replace(out + '.tsv.tmp', out + '.tsv')
    with open(out + '.stats.tsv', 'w') as f:
        for k in ('loci', 'units', 'calls', 'calls_spliced', 'calls_unspliced', 'calls_multi-copy', 'calls_protein', 'calls_repeat_dominated', 'judged', 'right', 'right_any',
                  'units_with_symbol', 'base_judged', 'base_right', 'members_truth', 'returned', 'returned_right', 'base_returned', 'base_returned_right'): f.write(f'{k}\t{S[k]}\n')
    print(out, dict(S))

def report(paths):
    T = collections.Counter()
    for p in paths:
        for l in open(p):
            k, v = l.split('\t'); T[k] += int(v)
    d = lambda x, y: f'{T[x]} / {T[y]} = {T[x] / T[y]:.3f}' if T[y] else f'{T[x]} / 0'
    print('calls', T['calls'], 'of', T['units'], 'units; repeat-dominated', d('calls_repeat_dominated', 'calls'))
    print('precision of the family name     ', d('right', 'judged'), ' (related to any member:', d('right_any', 'judged') + ')')
    print('baseline precision               ', d('base_right', 'base_judged'))
    print('returned with the right name     ', d('returned_right', 'members_truth'), ' (returned:', d('returned', 'members_truth') + ')')
    print('baseline returned with right name', d('base_returned_right', 'members_truth'))

def selftest():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        h, p = os.path.join(d, 'h'), os.path.join(d, 'p')
        open(h, 'w').write('symbol\tgene_group_id\tensembl_gene_id\nA1\t7\tE1\nA2\t7|9\tE2\nB1\t\tE3\nB2\t\tE4\nC1\t\t\n')
        open(p, 'w').write('Gene stable ID\tHuman paralogue gene stable ID\nE3\tE4\nE1\t\n')
        N = Names(h, p)
    assert N.related('A1', 'A2') and N.related('B2', 'B1') and not N.related('A1', 'B1') and not N.related('C1', 'A1') and N.named('C1') and not N.named('LOC1')
    assert right(N, 'A1', ['A2', 'B1']) == (True, True) and right(N, 'A1', ['A2', 'B1', 'B2']) == (False, True) and right(N, 'C1', ['A1']) == (False, False)
    has = N.universe(['A1', 'B1', 'B2', 'C1']); assert has('A2') and has('B1') and not has('C1', 1) and has('C1') and not has('A1', 1)
    assert merged([(5, 9), (1, 3), (3, 4), (8, 12)]) == [(1, 4), (5, 12)] and overlap([(0, 10)], [(5, 20), (-3, 1)]) == 6
    ix = Index(); g = Gene('A1', 'c', '+', 0, 300000); g.tx['t'] = [(10, 20), (250000, 250100)]; o = Gene('B1', 'c', '-', 0, 50); o.tx['t'] = [(0, 50)]
    for x in exon_index([g, o]).hits('c', 15, 30): assert x[2] in (g, o)
    e = exon_index([g, o]); assert best_gene(e, 'c', '+', [(15, 30)]) is g and best_gene(e, 'c', '-', [(15, 30)]) is o and best_gene(e, 'c', '+', [(30, 40)]) is None
    with tempfile.TemporaryDirectory() as d:
        b = os.path.join(d, 'r.bed'); open(b, 'w').write('c\t10\t20\tL\nc\t15\t30\tS\nc\t100\t110\tL\n'); R = Repeats(b)
        assert [R.covered('c', *x) for x in ((0, 200), (12, 18), (25, 105), (30, 100), (0, 5))] == [30, 6, 10, 0, 0] and R.share('c', [(0, 20), (100, 120)]) == 0.5 and R.covered('z', 0, 9) == 0
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif sys.argv[1] == 'run': run(sys.argv[2:])
    elif sys.argv[1] == 'report': report(sys.argv[2:])
    else: sys.exit(__doc__)

#!/usr/bin/env python3
"""PSVs of a family as bubbles of its variation graph, coloured by copy; reads assigned by the colours they carry (row 2133).

  psv_colors.py sites GRAPH.gfa [PLACES.tsv]              -> one line per fixed bubble: flank nodes, allele sequence = places
  psv_colors.py calls GRAPH.gfa READS.gaf [PLACES.tsv]    -> read, called place, places it beats
  psv_colors.py --selftest
  (the test of row 2133 runs through bench/o2_truth/fixed_sites.py with FS_GRAPH=1; seqwish, minimap2, GraphAligner on PATH)

GRAPH.gfa: one path per copy (seqwish output, the graphs of gene_graph.py / family_splicing.py / blocks_units.py famgraph).
PLACES.tsv: path <tab> place; several paths of one place are its haplotypes. Without it every path is its own place.
A SITE is a substitution bubble: flank nodes a, b with single nodes x between them on the paths (a, x, b), all x of one
length. A path going from a to b directly or through several nodes carries no allele there: insertions and deletions
are never read (row 2111: a read lacking an exon looks like the copy whose model lacks it).
Two filters are on by default (row 2133 amendment V: 1.59 x the reads of the anchor form at the same number of wrong calls on
133 unseen families; without them three times the wrong calls): a site must be an ultrabubble of `vg snarls` (vg on PATH;
PSV_VG=0 turns it off) and a site on a node that one path visits twice, a folded repeat, is not read (PSV_UNFOLDED=0).
A place is known at a site with >= PSV_MINHAP paths there (default 1) and constant when they agree; a site is FIXED when
two constant places differ. The call rule is fixed_sites.call(): the one place that wins against every place it shares a
fixed site with, on >= 2 sites.
shortcut: two neighbouring substitutions give one bubble per neighbour allele, so site counts run high; chop the graph
to 1 bp nodes and key by position if counts are ever quoted against a column method.
shortcut: a read base that matches no allele goes to the allele GraphAligner chose; read the base from the GAF cs tag
if error-tolerant calls on noisy reads are wanted."""
import sys, os, re, subprocess, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'o2_truth'))
FLIP = {'+': '-', '-': '+', '>': '<', '<': '>'}

def gfa(path):                                                  # -> {node: sequence}, {path: [(node, '+' or '-')]}
    seq, P = {}, {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'S': seq[f[1]] = f[2]
        elif f[0] == 'P': P[f[1]] = [(x[:-1], x[-1]) for x in f[2].split(',')]
    return seq, P

def triples(walk):
    """(a, x, b) of a walk, each turned to one orientation of its flank pair so both strands give the same site"""
    for a, x, b in zip(walk, walk[1:], walk[2:]):
        r = ((b[0], FLIP[b[1]]), (x[0], FLIP[x[1]]), (a[0], FLIP[a[1]]))
        yield (a, x, b) if (a, b) <= (r[0], r[2]) else r

def ultrabubbles(g):
    """the flank pairs of vg's own ultrabubbles (`vg snarls`; row 2133 amendment V); PSV_VG=0: None = no such filter"""
    if os.environ.get('PSV_VG') == '0': return None
    import json
    sn = subprocess.run(['vg', 'snarls', g], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True).stdout
    out = set(); side = lambda v: (str(v['node_id']), '-' if v.get('backward') else '+')
    for l in subprocess.run(['vg', 'view', '-Rj', '-'], input=sn, stdout=subprocess.PIPE, check=True).stdout.decode().splitlines():
        j = json.loads(l)
        if j.get('type') == 1:
            a, b = side(j['start']), side(j['end']); r = ((b[0], FLIP[b[1]]), (a[0], FLIP[a[1]])); out.add((a, b) if (a, b) <= r else r)
    return out

def site_colors(seq, paths, place=None, unfolded=os.environ.get('PSV_UNFOLDED') != '0', snarls=None):
    """-> {(a, b): {place: Counter(allele node)}}, equal-length alleles only. unfolded (row 2133 amendment): no site on a
    node that one path visits twice: there the graph has folded a repeat and a bubble mixes its units"""
    col = collections.defaultdict(lambda: collections.defaultdict(collections.Counter)); twice = set()
    for n, w in paths.items():
        if unfolded: twice |= {x for x, k in collections.Counter(x for x, _ in w).items() if k > 1}
        for a, x, b in triples(w): col[(a, b)][(place or {}).get(n, n)][x] += 1
    return {k: pb for k, pb in col.items() if len({len(seq[x[0]]) for v in pb.values() for x in v}) == 1 and (snarls is None or k in snarls)
            and not ({k[0][0], k[1][0]} | {x[0] for v in pb.values() for x in v}) & twice}

def read_alleles(gaf, sites):                                   # -> {read: {site: allele node}}, the alignment with the most matches per read
    best = {}
    for l in open(gaf):
        f = l.split('\t')
        if l[0] == '@' or f[5] == '*': continue                    # vg giraffe: header lines, unaligned reads
        if f[0] not in best or int(f[9]) > best[f[0]][0]: best[f[0]] = (int(f[9]), f[5])
    R = {}
    for q, (_, p) in best.items():
        w = [(n, '+' if o == '>' else '-') for o, n in re.findall(r'([<>])([^<>]+)', p)]
        R[q] = {(a, b): x for a, x, b in triples(w) if (a, b) in sites}
    return R

def build(fa, d, threads=str(os.cpu_count() or 4)):             # all against all, the best record per ordered pair -> D/graph.gfa
    raw = subprocess.run(['minimap2', '-cx', 'asm20', '-X', '-N', '100000', '-p', '0.1', '-t', threads, fa, fa], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True, text=True).stdout
    best = {}
    for l in raw.splitlines():
        f = l.split('\t')
        if (f[0], f[5]) not in best or int(f[9]) > int(best[(f[0], f[5])].split('\t')[9]): best[(f[0], f[5])] = l
    open(f'{d}/graph.paf', 'w').write(''.join(l + '\n' for l in best.values()))
    subprocess.run(['seqwish', '-t', threads, '-s', os.path.abspath(fa), '-p', 'graph.paf', '-g', 'graph.gfa'], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)   # its temporary files go to the working directory
    return f'{d}/graph.gfa'

def align(g, reads, gaf, threads=str(os.cpu_count() or 4)):
    """reads onto the graph -> GAF in the graph file's node names. PSV_ALIGNER=giraffe (row 2133 amendment W): vg giraffe's
    long-read mode (one alignment per read) in place of GraphAligner"""
    if os.environ.get('PSV_ALIGNER') == 'giraffe':
        x = gaf + '.idx'
        subprocess.run(['vg', 'autoindex', '--workflow', 'lr-giraffe', '-g', g, '-p', x, '-t', threads], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        with open(gaf, 'w') as o: subprocess.run(['vg', 'giraffe', '-b', 'hifi', '--named-coordinates', '-Z', x + '.giraffe.gbz', '-f', reads, '-o', 'gaf', '-t', threads], stdout=o, stderr=subprocess.DEVNULL, check=True)
        return gaf
    subprocess.run(['GraphAligner', '-g', g, '-f', reads, '-a', gaf, '-x', 'vg', '-t', threads], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    return gaf

def main(cmd, g, *rest):
    import fixed_sites as FS
    seq, paths = gfa(g); pl = rest[-1] if rest and (cmd == 'sites' or len(rest) == 2) else None
    place = dict(l.rstrip('\n').split('\t')[:2] for l in open(pl)) if pl else None
    fixed = FS.fixed_of(site_colors(seq, paths, place, snarls=ultrabubbles(g)), int(os.environ.get('PSV_MINHAP', 1)))[0]
    if cmd == 'sites':
        for (a, b), pb in sorted(fixed.items()):
            by = collections.defaultdict(list)
            for p, x in pb.items(): by[x].append(p)
            print(a[0] + a[1], b[0] + b[1], *(f"{seq[x[0]]}{'' if x[1] == '+' else '(rc)'}={','.join(sorted(v))}" for x, v in sorted(by.items())), sep='\t')
    elif cmd == 'calls':
        for q, cols in read_alleles(rest[0], fixed).items():
            p, beat = FS.call(cols, fixed)
            if p is not None: print(q, p, ','.join(beat), sep='\t')
    else: sys.exit(__doc__)

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        import tempfile, fixed_sites as FS
        with tempfile.TemporaryDirectory() as d:
            # c1 ACGTA / c2 ACCTA / c3 AC-TA (deletion) ; second site T/G further on ; c4 walks the graph backwards
            open(d + '/g.gfa', 'w').write('S\t1\tAC\nS\t2\tG\nS\t3\tC\nS\t4\tTA\nS\t5\tT\nS\t6\tG\nS\t7\tCC\n'
                'P\tc1\t1+,2+,4+,5+,7+\t*\nP\tc2\t1+,3+,4+,6+,7+\t*\nP\tc3\t1+,4+,5+,7+\t*\nP\tc4\t7-,6-,4-,3-,1-\t*\n')
            open(d + '/r.gaf', 'w').write('r1\t9\t0\t9\t+\t>1>2>4>5>7\t9\t0\t9\t9\t9\t60\nr2\t9\t0\t9\t+\t<7<6<4<3<1\t9\t0\t9\t9\t9\t60\n'
                'r2\t9\t0\t5\t+\t>1>2>4\t9\t0\t5\t5\t5\t60\nr3\t8\t0\t8\t+\t>1>4>5>7\t8\t0\t8\t8\t8\t60\n')
            seq, paths = gfa(d + '/g.gfa'); col = site_colors(seq, paths); fixed = FS.fixed_of(col, 1)[0]
            s1, s2 = (('1', '+'), ('4', '+')), (('4', '+'), ('7', '+'))
            assert set(fixed) == {s1, s2}, fixed
            assert fixed[s1] == {'c1': ('2', '+'), 'c2': ('3', '+'), 'c4': ('3', '+')} and 'c3' not in fixed[s1]       # the deletion is not an allele; the reverse path is read
            assert fixed[s2] == {'c1': ('5', '+'), 'c3': ('5', '+'), 'c2': ('6', '+'), 'c4': ('6', '+')}
            R = read_alleles(d + '/r.gaf', fixed)
            assert R['r1'] == {s1: ('2', '+'), s2: ('5', '+')} and R['r2'] == {s1: ('3', '+'), s2: ('6', '+')} and R['r3'] == {s2: ('5', '+')}
            assert FS.call(R['r1'], fixed) == ('c1', ('c2', 'c4'))                       # c1 alone carries G then T; c3 never differs from it at a site
            assert FS.call(R['r3'], fixed) == (None, ())                                # one site: under the support bar
            hap = site_colors(seq, paths, {'c1': 'X', 'c3': 'X', 'c2': 'Y', 'c4': 'Y'})
            assert set(FS.fixed_of(hap, 2)[0]) == {s2}                                  # site 1: place X is seen on one haplotype only
            fold = dict(paths, c5=[('4', '+'), ('5', '+'), ('7', '+'), ('4', '+'), ('6', '+'), ('7', '+')])   # c5 walks the second bubble twice: a folded repeat
            assert s2 in site_colors(seq, fold, unfolded=False) and not site_colors(seq, fold, unfolded=True)   # node 4 flanks both sites
            assert set(site_colors(seq, paths, snarls={s2})) == {s2}
            seq['3'] = 'CC'; assert set(site_colors(seq, paths)) >= {s2} and s1 not in site_colors(seq, paths)   # unequal alleles: not a site
        print('selftest ok')
    elif len(a) >= 2: main(*a)
    else: sys.exit(__doc__)

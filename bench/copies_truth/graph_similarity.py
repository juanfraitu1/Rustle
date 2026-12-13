#!/usr/bin/env python3
"""Does the similarity + coverage definition of row 2021 carry over to a family's variation graph? (register 2022)

    graph_similarity.py NAME.loci.fa COPIES.tsv GENOME.fa OUT_PREFIX [REPEATS.bed]     (pixi env `graph`: minimap2, seqwish; pysam)

NAME.loci.fa = family_graph.py's member loci (whole loci, introns included, header name|chr:start-end|strand). As many CONTROL
loci are drawn (seed 2022) from the other families of COPIES.tsv; members (M) and controls (C) go into ONE graph built as
family_graph.py builds it (minimap2 -cx asm20 -X, seqwish -k 19), repeat bases as N when the BED is given.
Per locus: GRAPH COVERAGE = share of its non-N bases on nodes another locus's path also walks. Per pair: shared bases over the
shorter locus, from the graph (nodes both paths walk) and from the pairwise alignments; ALIKE = pair_similarity.similar on either.
Writes OUT_PREFIX.{fa,paf,gfa,loci.tsv,pairs.tsv,json}."""
import sys, os, json, random, subprocess, collections, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pair_similarity import similar, union_len
BINS = 120

def walk(gfa):
    """GFA -> node lengths, node N-ness, path -> [node ids]."""
    ln = {}; isn = {}; paths = {}
    for l in open(gfa):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'S': ln[f[1]] = len(f[2]); isn[f[1]] = f[2].upper().count('N') * 2 > len(f[2])
        elif f[0] == 'P': paths[f[1]] = [x[:-1] for x in f[2].split(',')]
    return ln, isn, paths

def measures(ln, isn, paths):
    on = collections.defaultdict(set)
    for p, st in paths.items():
        for n in st: on[n].add(p)
    cov = {}; strip = {}; pair = collections.Counter(); L = {}
    for p, st in paths.items():
        L[p] = sum(ln[n] for n in st if not isn[n]); cov[p] = sum(ln[n] for n in st if not isn[n] and len(on[n]) > 1) / max(1, L[p])
        tot = sum(ln[n] for n in st); b = [[0, 0] for _ in range(BINS)]; x = 0   # depth strip: mean number of OTHER paths on the node, per bin of the path
        for n in st:
            k = min(BINS - 1, int((x + ln[n] / 2) * BINS / tot)); b[k][0] += ln[n] * (len(on[n]) - 1) * (not isn[n]); b[k][1] += ln[n]; x += ln[n]
            if not isn[n]:
                for q in on[n]:
                    if q != p: pair[(p, q)] += ln[n]
        strip[p] = [round(s / w, 2) if w else 0 for s, w in b]
    return L, cov, strip, pair

def main(loci_fa, copies, genome, out, repeats=None):
    import pysam, csv, bisect
    from lookalike import mask
    from place_classes import merged
    rp = collections.defaultdict(list)
    if repeats:
        for l in open(repeats): f = l.split('\t'); rp[f[0]].append((int(f[1]), int(f[2])))
    rp = {c: merged(v) for c, v in rp.items()}; rs = {c: [a for a, _ in v] for c, v in rp.items()}
    rc = str.maketrans('ACGTN', 'TGCAN'); fa = pysam.FastaFile(genome); mem = []
    for l in open(loci_fa):
        if l[0] == '>': nm, reg, st = l[1:].strip().split('|'); c, se = reg.rsplit(':', 1); s, e = se.split('-'); mem.append((nm, c, int(s) - 1, int(e), st))
    rows = list(csv.DictReader(open(copies), delimiter='\t')); mine = {(c, s) for _, c, s, _, _ in mem}
    fam = next((r['family_id'] for r in rows if (r['chrom'], int(r['start'])) in mine), None)
    pool = [r for r in rows if r['family_id'] != fam and int(r['end']) - int(r['start']) >= 500]; random.seed(2022)
    ctl = [(f"ctl{i + 1}", r['chrom'], int(r['start']), int(r['end']), r['strand']) for i, r in enumerate(random.sample(pool, min(len(pool), len(mem))))]
    ids = {}
    with open(out + '.fa', 'w') as w:
        for k, grp in (('M', mem), ('C', ctl)):
            for i, (nm, c, s, e, st) in enumerate(grp):
                seq = mask(fa.fetch(c, s, e).upper(), s, rs.get(c, []), rp.get(c, []))
                if st == '-': seq = seq.translate(rc)[::-1]
                ids[f'{k}{i}'] = (nm, f'{c}:{s + 1}-{e}', st); w.write(f'>{k}{i}\n{seq}\n')
    sh = lambda c: subprocess.run(c, shell=True, check=True)
    sh(f"minimap2 -cx asm20 -X -t 8 {out}.fa {out}.fa > {out}.paf 2> {out}.mm.log"); sh(f"seqwish -s {out}.fa -p {out}.paf -g {out}.gfa -t 8 -k 19 > {out}.seqwish.log 2>&1")
    ln, isn, paths = walk(out + '.gfa'); L, cov, strip, pair = measures(ln, isn, paths)
    iv = collections.defaultdict(list)
    for l in open(out + '.paf'):
        f = l.split('\t', 10)
        if f[0] != f[5]: a, b = sorted((f[0], f[5])); iv[(a, b)].append((int(f[2]), int(f[3])) if f[0] == a else (int(f[7]), int(f[8])))
    C = collections.Counter(); P = []
    with open(out + '.pairs.tsv', 'w') as w:
        w.write('a\tb\tkind\tgraph_shared\talign_shared\tshorter\talike_graph\talike_align\n'); k = sorted(paths)
        for i, a in enumerate(k):
            for b in k[i + 1:]:
                g = min(pair[(a, b)], pair[(b, a)]); al = union_len(iv.get((a, b), [])); m = min(L[a], L[b]); kind = ''.join(sorted(a[0] + b[0]))
                ag, aa = similar(g, L[a], L[b]), similar(al, L[a], L[b]); C[(kind, ag, aa)] += 1; P.append((a, b, round(g / max(1, m), 3)))
                w.write(f'{a}\t{b}\t{kind}\t{g}\t{al}\t{m}\t{int(ag)}\t{int(aa)}\n')
    with open(out + '.loci.tsv', 'w') as w:
        w.write('id\tkind\tname\tregion\tstrand\tbases\tgraph_coverage\n')
        for p in sorted(paths): w.write(f'{p}\t{p[0]}\t' + '\t'.join(ids[p]) + f'\t{L[p]}\t{cov[p]:.3f}\n')
    M = [cov[p] for p in paths if p[0] == 'M']; Cc = [cov[p] for p in paths if p[0] == 'C']
    S = {'members': len(M), 'controls': len(Cc), 'seq_bp': sum(sum(ln[n] for n in st) for st in paths.values()), 'graph_bp': sum(ln.values()),
         'member_cov': sorted(round(x, 3) for x in M), 'control_cov': sorted(round(x, 3) for x in Cc),
         'pairs': {f'{k}|graph{int(g)}|align{int(a)}': n for (k, g, a), n in C.items()},
         'loci': {p: {'name': ids[p][0], 'region': ids[p][1], 'bases': L[p], 'cov': round(cov[p], 3), 'strip': strip[p]} for p in sorted(paths)}, 'pair_share': P}
    json.dump(S, open(out + '.json', 'w'))
    f = lambda v, t: sum(x >= t for x in v) / max(1, len(v)); agree = sum(n for (k, g, a), n in C.items() if g == a) / max(1, sum(C.values()))
    mm = sum(n for (k, g, a), n in C.items() if k == 'MM'); mg = sum(n for (k, g, a), n in C.items() if k == 'MM' and g)
    print(os.path.basename(out), len(M), S['seq_bp'], S['graph_bp'], f"{statistics.median(M):.3f}" if M else 'NA', f"{f(M, 0.3):.3f}", f"{statistics.median(Cc):.3f}" if Cc else 'NA', f"{f(Cc, 0.3):.3f}", f"{mg}/{mm}", f"{agree:.3f}", sep='\t')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        import tempfile
        d = tempfile.mkdtemp(); open(d + '/g.gfa', 'w').write('S\t1\tACGT\nS\t2\tAC\nS\t3\tNNNN\nS\t4\tGG\nP\tM0\t1+,2+,3+\t*\nP\tM1\t1+,4+\t*\nP\tC0\t4-\t*\n')
        ln, isn, paths = walk(d + '/g.gfa'); L, cov, strip, pair = measures(ln, isn, paths)
        assert L == {'M0': 6, 'M1': 6, 'C0': 2} and abs(cov['M0'] - 4 / 6) < 1e-9 and cov['M1'] == 1 and pair[('M0', 'M1')] == 4 and pair[('C0', 'M1')] == 2 and pair[('M0', 'C0')] == 0
        print('graph_similarity selftest ok')
    else: main(*sys.argv[1:6])

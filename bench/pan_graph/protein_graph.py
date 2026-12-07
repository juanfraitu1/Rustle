#!/usr/bin/env python3
"""Row 2195: a variation graph over the PROTEINS of a protein family, tied back to the genome.

    protein_graph.py PF.all.tsv PF.faa PROT.gtf OUT_DIR [--min 3] [--max 80] [--genome GENOME.fa]      (python with pyabpoa; pysam for --genome)
    protein_graph.py recruit PF.all.tsv PF.faa PF.sw.tsv OUT.all.tsv [--min 2] [--max 80]     (row 2198; + parasail)
    protein_graph.py holdout PF.all.tsv PF.faa PROT.gtf GENOME.fa OUT_DIR VG_BINARY [--max-cases 300]   (row 2200)
    protein_graph.py --selftest

PF.all.tsv / PF.faa = bench/pan_graph/protein_families.py; PROT.gtf = OUT.gtf of tools/transcript_proteins.py (CDS lines).
Per protein family of --min to --max units: the members' proteins are aligned by partial order alignment (abPOA, amino
acids); a node = one residue in one alignment column; a member = a path. Writes OUT_DIR/FAMILY.gfa (S node residue,
L, P) and OUT_DIR/FAMILY.codons.tsv (node, member, residue index, chrom, strand, genomic start0 of the codon's first
base): the bridge to the DNA graphs. With --genome also OUT_DIR/FAMILY.codon.gfa: the same graph in NUCLEOTIDES, a
node = one codon in one alignment column, a path = a member's coding sequence, named transcript|chrom:start-end:strand.
It is an ordinary variation graph (odgi / vg load it): the members' coding sequences aligned by their proteins, which
is how old members that do not align as DNA get into one graph. Prints per family: members, kind (inside one RNA family / several / genes outside
any), and each member's share of residues on a node it shares with another member (median, minimum).
recruit (row 2198): does the GRAPH find members the pairwise rule misses? A protein outside a family that has any exact
alignment to a member (a row of PF.sw.tsv) is aligned to its best member and read against the family's graph through
that member: a position agrees when ANY member carries the protein's residue in that column (a node of the graph). It
joins when agreeing positions are >= 50 % of the alignment and the alignment covers >= 35 % of the longer of the two
(the pairwise rule with identity to one protein replaced by a node of the graph). OUT.all.tsv = PF.all.tsv with the
joined families.
shortcut: a codon split by an intron is given by its first base only."""
import sys, os, re, collections, statistics


def graph(names, rows):
    """aligned rows (equal length, '-' = gap) -> nodes {(col, aa): id}, paths {name: [id]}, shared share per name"""
    nodes, paths, use = {}, {}, collections.Counter()
    for n, r in zip(names, rows):
        paths[n] = [nodes.setdefault((i, c), len(nodes) + 1) for i, c in enumerate(r) if c != '-']
        use.update(set(paths[n]))
    return nodes, paths, {n: sum(use[x] > 1 for x in p) / max(1, len(p)) for n, p in paths.items()}


def codon_starts(cds, strand, n):
    """genomic start0 of the first base of codons 0..n-1; cds = [(start0, end)]"""
    pos = [x for s, e in sorted(cds) for x in range(s, e)]
    if strand == '-': pos.reverse()
    return [pos[3 * i] if 3 * i < len(pos) else -1 for i in range(n)]


def agree(tq, tr, r0, col, cols):
    """traceback rows (candidate, member), member start index, member residue -> column, column -> residues"""
    n = 0; j = r0
    for x, y in zip(tq, tr):
        if x != '-' and y != '-' and x in cols[col[j]]: n += 1
        if y != '-': j += 1
    return n


def recruit(a):
    import pyabpoa, parasail
    opt = dict(zip(a[4::2], a[5::2])); lo, hi = int(opt.get('--min', 2)), int(opt.get('--max', 80))
    L = list(open(a[0])); T = [l.rstrip('\n').split('\t') for l in L[1:]]; fam = collections.defaultdict(list); of = {}
    for u, f, t, *_ in T: fam[f].append(t); of[t] = f
    seq, k = collections.defaultdict(str), None
    for l in open(a[1]):
        if l[0] == '>': k = l[1:].strip()
        else: seq[k] += l.strip().replace('.', 'X').replace('*', 'X')
    cand = collections.defaultdict(dict)                         # family -> outside protein -> (weight, member)
    for l in open(a[2]):
        q, s2, pid, n, ql, sl = l.split('\t')
        if q in of and s2 in of and of[q] != of[s2] and lo <= len(fam[of[q]]) <= hi:
            w = float(pid) * int(n)
            if w > cand[of[q]].get(s2, (0,))[0]: cand[of[q]][s2] = (w, q)
    par = {f: f for f in fam}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    tried = joined = 0
    for f, C in cand.items():
        names = fam[f]; rows = pyabpoa.msa_aligner(is_aa=True).msa([seq[t] for t in names], out_cons=False, out_msa=True).msa_seq
        col = {t: [i for i, c in enumerate(r) if c != '-'] for t, r in zip(names, rows)}; cols = collections.defaultdict(set)
        for r in rows:
            for i, c in enumerate(r):
                if c != '-': cols[i].add(c)
        for s2, (_, q) in C.items():
            r = parasail.sw_trace_striped_sat(seq[s2], seq[q], 11, 1, parasail.blosum62); tq, tr = r.traceback.query, r.traceback.ref
            r0 = r.end_ref + 1 - sum(c != '-' for c in tr); tried += 1
            if agree(tq, tr, r0, col[q], cols) >= 0.5 * len(tq) and len(tq) >= 0.35 * max(len(seq[s2]), len(seq[q])): par[find(of[s2])] = find(f); joined += 1
    with open(a[3] + '.tmp', 'w') as o:
        o.write(L[0]); o.writelines('\t'.join([x[0], find(x[1])] + x[2:]) + '\n' for x in T)
    os.replace(a[3] + '.tmp', a[3]); n = collections.Counter(find(x[1]) for x in T)
    print(f'recruit: outside proteins read against a family graph {tried}, joined {joined}; families of two or more {sum(v > 1 for v in n.values())} (largest {max(n.values())})')


def cds_seq(fa, where, cds, n):
    c, st = where[n]; d = ''.join(fa.fetch(c, x, y) for x, y in sorted(cds[n])).upper()
    return d.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1] if st == '-' else d


def codon_gfa(path, names, rows, where, cds, fa):
    """the family graph in nucleotides: node = a codon in an alignment column, path = a member's coding sequence"""
    cn, cp = {}, {}
    for n, r in zip(names, rows):
        d = cds_seq(fa, where, cds, n); cols = [i for i, ch in enumerate(r) if ch != '-']; cod = [d[3 * i:3 * i + 3] for i in range(len(cols))]
        assert all(len(x) == 3 for x in cod), (n, len(d), len(cols))
        cp[n] = [cn.setdefault((i, x), len(cn) + 1) for i, x in zip(cols, cod)]
    with open(path, 'w') as o:
        o.write('H\tVN:Z:1.0\n'); o.writelines(f'S\t{i}\t{x}\n' for (_, x), i in cn.items())
        o.writelines(f'L\t{x}\t+\t{y}\t+\t0M\n' for x, y in sorted({e for q in cp.values() for e in zip(q, q[1:])}))
        for n, q in cp.items():
            c, st = where[n]; o.write(f"P\t{n}|{c}:{min(x for x, _ in cds[n])}-{max(y for _, y in cds[n])}:{st}\t{','.join(f'{x}+' for x in q)}\t*\n")


def holdout(a):
    """row 2200: can vg place a member's coding sequence on its family's codon graph built WITHOUT it?
    holdout PF.all.tsv PF.faa PROT.gtf GENOME.fa OUT_DIR VG [--max-cases 300]; prints one line per held-out member."""
    import pyabpoa, pysam, subprocess, json, random
    tab, faa, pg, genome, out, vg = a[:6]; opt = dict(zip(a[6::2], a[7::2])); cap = int(opt.get('--max-cases', 300)); os.makedirs(out, exist_ok=True)
    fam = collections.defaultdict(list)
    for l in list(open(tab))[1:]:
        u, f, t = l.split('\t')[:3]; fam[f].append((u, t))
    seq, k = collections.defaultdict(str), None
    for l in open(faa):
        if l[0] == '>': k = l[1:].strip()
        else: seq[k] += l.strip()
    cases = [(f, u, t) for f, v in sorted(fam.items()) if 3 <= len(v) <= 20 for u, t in v]; random.Random(2200).shuffle(cases); cases = cases[:cap]
    want = {t for f, _, _ in cases for _, t in fam[f]}; cds = collections.defaultdict(list); where = {}
    for l in open(pg):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'CDS':
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            if t in want: cds[t].append((int(f[3]) - 1, int(f[4]))); where[t] = (f[0], f[6])
    fa = pysam.FastaFile(genome); sh = lambda c: subprocess.run(c, shell=True, check=True, capture_output=True, text=True).stdout
    print('family\tmember\tkind\tcds_bases\tmatched_bases\tmatched_share')
    for i, (f, u, t) in enumerate(cases):
        rest = [x for _, x in fam[f] if x != t]; rows = pyabpoa.msa_aligner(is_aa=True).msa([seq[x] for x in rest], out_cons=False, out_msa=True).msa_seq
        p = f'{out}/c{i}'; codon_gfa(p + '.gfa', rest, rows, where, cds, fa); q = cds_seq(fa, where, cds, t)[:3 * len(seq[t])]
        try:
            sh(f'{vg} convert -g {p}.gfa -p > {p}.vg && {vg} index -x {p}.xg -g {p}.gcsa -k 11 {p}.vg 2>/dev/null')
            js = sh(f'{vg} map -s {q} -x {p}.xg -g {p}.gcsa -j 2>/dev/null').strip().splitlines()
            m = sum(int(e.get('from_length', 0)) for al in js[:1] for mp in json.loads(al).get('path', {}).get('mapping', []) for e in mp.get('edit', []) if e.get('from_length') == e.get('to_length') and 'sequence' not in e)
        except subprocess.CalledProcessError: m = -1
        for x in ('.gfa', '.vg', '.xg', '.gcsa', '.gcsa.lcp'):
            if os.path.exists(p + x): os.remove(p + x)
        print(f"{f}\t{t}\t{'stage copy' if u.startswith('MCL') else 'gene outside the stage families'}\t{len(q)}\t{m}\t{max(m, 0) / max(1, len(q)):.3f}", flush=True)


def main(a):
    if a == ['--selftest']:
        nd, p, sh = graph(['a', 'b', 'c'], ['MKT-A', 'MKTLA', 'MRT-G']); assert len(nd) == 7 and sh['a'] == 1.0 and abs(sh['c'] - 0.5) < 1e-9 and len(p['b']) == 5
        assert codon_starts([(10, 16)], '+', 2) == [10, 13] and codon_starts([(10, 13), (20, 23)], '-', 2) == [22, 12]
        assert agree('MKV-A', 'MRVLG', 2, [0, 1, 2, 3, 4, 5, 6], {2: {'M'}, 3: {'R', 'K'}, 4: {'V'}, 5: {'L'}, 6: {'G'}}) == 3
        print('protein_graph selftest ok'); return
    if a[0] == 'recruit': return recruit(a[1:])
    if a[0] == 'holdout': return holdout(a[1:])
    import pyabpoa
    opt = dict(zip(a[4::2], a[5::2])); lo, hi = int(opt.get('--min', 3)), int(opt.get('--max', 80)); os.makedirs(a[3], exist_ok=True)
    fa = None
    if '--genome' in opt: import pysam; fa = pysam.FastaFile(opt['--genome'])
    fam = collections.defaultdict(list)
    for l in list(open(a[0]))[1:]:
        u, f, t = l.split('\t')[:3]; fam[f].append((u, t))
    seq, k = collections.defaultdict(str), None
    for l in open(a[1]):
        if l[0] == '>': k = l[1:].strip()
        else: seq[k] += l.strip()
    want = {t for v in fam.values() if lo <= len(v) <= hi for _, t in v}; cds = collections.defaultdict(list); where = {}
    for l in open(a[2]):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'CDS':
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            if t in want: cds[t].append((int(f[3]) - 1, int(f[4]))); where[t] = (f[0], f[6])
    print('family\tmembers\tkind\tnodes\tmedian_shared\tmin_shared')
    for f, v in sorted(fam.items()):
        if not lo <= len(v) <= hi: continue
        names = [t for _, t in v]; rows = pyabpoa.msa_aligner(is_aa=True).msa([seq[t] for t in names], out_cons=False, out_msa=True).msa_seq
        nodes, paths, sh = graph(names, rows); fs = {u.split('|')[0] for u, _ in v}; g = 'gene' in fs; fs.discard('gene')
        kind = 'genes outside any RNA family' if not fs else 'several RNA families' if len(fs) > 1 else 'one RNA family plus genes' if g else 'inside one RNA family'
        tag = re.sub(r'[^A-Za-z0-9_.-]', '_', f)
        with open(f'{a[3]}/{tag}.gfa', 'w') as o:
            o.write('H\tVN:Z:1.0\n'); o.writelines(f'S\t{i}\t{c}\n' for (_, c), i in nodes.items())
            o.writelines(f'L\t{x}\t+\t{y}\t+\t0M\n' for x, y in sorted({e for p in paths.values() for e in zip(p, p[1:])}))
            o.writelines(f"P\t{n}\t{','.join(f'{x}+' for x in p)}\t*\n" for n, p in paths.items())
        if fa: codon_gfa(f'{a[3]}/{tag}.codon.gfa', names, rows, where, cds, fa)
        with open(f'{a[3]}/{tag}.codons.tsv', 'w') as o:
            o.write('node\tmember\tresidue\tchrom\tstrand\tcodon_start0\n')
            for n, p in paths.items():
                c, s = where.get(n, ('.', '.')); st = codon_starts(cds.get(n, []), s, len(p))
                o.writelines(f'{x}\t{n}\t{i}\t{c}\t{s}\t{st[i]}\n' for i, x in enumerate(p))
        print(f'{f}\t{len(v)}\t{kind}\t{len(nodes)}\t{statistics.median(sh.values()):.3f}\t{min(sh.values()):.3f}')


if __name__ == '__main__': main(sys.argv[1:])

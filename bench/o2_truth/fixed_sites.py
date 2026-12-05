#!/usr/bin/env python3
"""Fixed copy differences against haplotype differences, from a panel of assemblies (row 2111).

  fixed_sites.py run REFS.txt CP_DIR FAM_DIR OUT F1,F2,... [TARGET=PLACE_TABLE ...]
  fixed_sites.py --selftest

REFS.txt: name fasta copies.tsv gtf ... (the table of row 2101). CP_DIR holds NAME.on.CHM13.cp.tsv. A place = a CHM13 copy.
Per family every copy model's spliced sequence (17 references) and every read of FAM_DIR/F/reads.fa is aligned to one
anchor (the family's longest CHM13 copy); a site = an anchor column (substitutions and deletions; insertions are not read).
A place is KNOWN at a site with >= MINHAP haplotypes there and CONSTANT when they all carry one base. A site is FIXED for
two places when both are constant and differ. A read's call = the one place that wins against every place it shares a
fixed site with (see call()). Writes OUT/calls.CHM13.tsv and OUT/calls.TARGET.tsv: read, called copy, copies it beats.
"""
import sys, os, re, collections, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pan_graph'))
MINHAP, MINSUP = 8, 2
SUBS_ONLY = os.environ.get('FS_SUBS_ONLY') == '1'      # row 2111 follow-up: deletions are not read as sites
PURE = float(os.environ.get('FS_PURE', 0))             # row 2133 amendment X: the winner needs this share of the sites that tell it from each rival (a mosaic read gets no call)
GRAPH = os.environ.get('FS_GRAPH') == '1'              # row 2133: sites = substitution bubbles of the family's variation graph (no anchor)

def fixed_of(col, minhap=MINHAP):
    """col {site: {place: Counter(base)}} -> (fixed {site: {constant place: base}}, variable, haplotype only, thin, places known)"""
    fixed = {}; nvar = nhap = nthin = 0; known = set()
    for c, pb in col.items():
        if len({b for v in pb.values() for b in v}) < 2: continue
        nvar += 1; kn = {p: v for p, v in pb.items() if sum(v.values()) >= minhap}; known |= set(kn)
        const = {p: next(iter(v)) for p, v in kn.items() if len(v) == 1}
        if len(set(const.values())) >= 2: fixed[c] = const
        elif any(len(v) > 1 for v in kn.values()): nhap += 1
        else: nthin += 1
    return fixed, nvar, nhap, nthin, known

def cs_cols(start, cs):
    """minimap2 cs string -> {anchor column: query base}; a deleted column reads '-'; insertions are skipped"""
    d = {}; p = start
    for op, a in re.findall(r'([:*+\-~])([0-9a-z]+)', cs):
        if op == ':':
            for i in range(int(a)): d[p + i] = '='
            p += int(a)
        elif op == '*': d[p] = a[1].upper(); p += 1
        elif op == '-':
            if not SUBS_ONLY:
                for i in range(len(a)): d[p + i] = '-'
            p += len(a)
    return d

def call(cols, fixed):
    """cols {column: read base ('=' = the anchor's)}; fixed {column: {place: base}} (constant places only, >= 2 bases).
    -> (place, places beaten) or (None, ()): the place must win (more fixed sites its way) against every place it can be
    compared with, be supported at >= MINSUP sites, and be the only such place"""
    w = collections.defaultdict(collections.Counter); sup = collections.Counter()
    for c, pb in fixed.items():
        b = cols.get(c)
        if b is None: continue
        yes = [p for p, x in pb.items() if x == b]; no = [p for p, x in pb.items() if x != b]
        if not yes or not no: continue
        for p in yes:
            sup[p] += 1
            for q in no: w[p][q] += 1
    ok = [p for p in sup if sup[p] >= MINSUP and all(w[p][q] > w[q][p] and w[p][q] >= PURE * (w[p][q] + w[q][p]) for q in set(w[p]) | {q for q in w if p in w[q]})]
    return (ok[0], tuple(sorted(w[ok[0]]))) if len(ok) == 1 else (None, ())

def paf(anchor, query, out):
    with open(out, 'w') as o: subprocess.run(['minimap2', '-cx', 'asm20', '--cs', '--secondary=no', '-t', '4', anchor, query], stdout=o, stderr=subprocess.DEVNULL, check=True)
    best = {}
    for l in open(out):
        f = l.rstrip('\n').split('\t'); cs = next((x[5:] for x in f[12:] if x.startswith('cs:Z:')), None)
        if cs and (f[0] not in best or int(f[9]) > best[f[0]][0]): best[f[0]] = (int(f[9]), int(f[7]), cs)
    return {q: cs_cols(s, cs) for q, (_, s, cs) in best.items()}

def run(refs, cpdir, famdir, out, fams, *targets):
    import pysam, own_genome_sim as O
    os.makedirs(out, exist_ok=True); REF = [l.split()[:4] for l in open(refs) if l.strip()]
    tmap = {'CHM13': None}
    for t in targets:
        n, p = t.split('=', 1); tmap[n] = {f[0]: f[3] for f in (l.rstrip('\n').split('\t') for l in list(open(p))[1:]) if f[2] == 'RIGHT' and f[5] == 'copy'}
    W = {n: open(f'{out}/calls.{n}.tsv', 'w') for n in tmap}; fams = fams.split(',')
    SEQ = collections.defaultdict(dict)                                  # family -> {(ref, copy, place): sequence}
    for n, fa, cop, gtf in REF:
        F = pysam.FastaFile(fa); R = O.read_copies(cop); ex = {g: (c, b) for c, v in O.gtf_blocks(gtf).items() for _, _, g, b in v}
        pl = {g: g for g in R} if n == 'CHM13' else {f[0]: f[3] for f in (l.rstrip('\n').split('\t') for l in list(open(f'{cpdir}/{n}.on.CHM13.cp.tsv'))[1:]) if f[2] == 'RIGHT' and f[5] == 'copy'}
        for g, v in R.items():
            if v[0] in fams and g in pl and g in ex:
                s = ''.join(F.fetch(ex[g][0], a, b) for a, b in ex[g][1]).upper()
                SEQ[v[0]][(n, g, pl[g])] = s.translate(O.COMP)[::-1] if v[4] == '-' else s
    print('family', 'places', 'places_known', 'sites_variable', 'sites_fixed', 'sites_haplotype_only', 'sites_thin', 'reads', 'reads_at_a_fixed_site', 'reads_called', sep='\t')
    tot = collections.Counter()
    for fam in fams:
        S = SEQ[fam]; chm = {k: s for k, s in S.items() if k[0] == 'CHM13'}
        if not chm: print(fam, 'no CHM13 copy'); continue
        d = f'{out}/{fam}'; os.makedirs(d, exist_ok=True); ak = max(chm, key=lambda k: len(chm[k]))
        open(f'{d}/anchor.fa', 'w').write(f'>{ak[1]}\n{S[ak]}\n')
        with open(f'{d}/copies.fa', 'w') as o:
            for i, (k, s) in enumerate(S.items()): o.write(f'>{i}\n{s}\n')
        keys = list(S)
        open(f'{d}/places.paths.tsv', 'w').write(''.join(f'{i}\t{k[2]}\t{k[0]}\t{k[1]}\n' for i, k in enumerate(keys)))   # path of copies.fa -> place, reference, copy model (PLACES.tsv of psv_colors.py)
        if GRAPH:
            import psv_colors as PC
            g = f'{d}/graph.gfa' if os.path.exists(f'{d}/graph.gfa') else PC.build(f'{d}/copies.fa', d)     # a graph already there is reused
            seq, paths = PC.gfa(g); col = PC.site_colors(seq, paths, {str(i): k[2] for i, k in enumerate(keys)}, snarls=PC.ultrabubbles(g))
        else:
            C = paf(f'{d}/anchor.fa', f'{d}/copies.fa', f'{d}/copies.paf')
            col = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))   # column -> place -> bases
            for i, cols in C.items():
                for c, b in cols.items(): col[c][keys[int(i)][2]][b] += 1
        fixed, nvar, nhap, nthin, known = fixed_of(col)
        with open(f'{d}/places.tsv', 'w') as o:           # place, copy models placed there, fixed sites where it is constant
            for pl, n in collections.Counter(k[2] for k in keys).items(): o.write(f'{pl}\t{n}\t{sum(pl in v for v in fixed.values())}\n')
        Rd = PC.read_alleles(f'{d}/reads.gaf' if os.path.exists(f'{d}/reads.gaf') else PC.align(f'{d}/graph.gfa', f'{famdir}/{fam}/reads.fa', f'{d}/reads.gaf'), fixed) if GRAPH else paf(f'{d}/anchor.fa', f'{famdir}/{fam}/reads.fa', f'{d}/reads.paf'); nat = ncall = 0
        ids = dict(l.split() for l in open(f'{famdir}/{fam}/ids.tsv')) if os.path.exists(f'{famdir}/{fam}/ids.tsv') else {}   # pools rename reads
        for q, cols in Rd.items():
            q = ids.get(q, q)
            nat += any(c in cols for c in fixed); p, beat = call(cols, fixed)
            if p is None: continue
            ncall += 1
            for n, m in tmap.items():
                g = p if m is None else m.get(p); bt = beat if m is None else [m[x] for x in beat if x in m]
                W[n].write(f'{q}\t{g or "."}\t{",".join(bt)}\n')
        row = (len({k[2] for k in keys}), len(known), nvar, len(fixed), nhap, nthin, len(Rd), nat, ncall); tot.update(dict(zip('abcdefghi', row)))
        print(fam, *row, sep='\t')
    print('all', *[tot[x] for x in 'abcdefghi'], sep='\t')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert cs_cols(10, ':3*ag:2-tt+cc:1') == {10: '=', 11: '=', 12: '=', 13: 'G', 14: '=', 15: '=', 16: '-', 17: '-', 18: '='}
        fx = {1: {'X': '=', 'Y': 'G'}, 2: {'X': '=', 'Y': 'T'}, 3: {'X': 'C', 'Z': '='}}
        assert call({1: 'G', 2: 'T', 3: 'C'}, fx) == ('Y', ('X',))                    # X has one supporting site only (under MINSUP)
        two = {1: {'X': '=', 'Y': 'G'}, 2: {'X': '=', 'Y': 'G'}, 3: {'Z': '=', 'V': 'C'}, 4: {'Z': '=', 'V': 'C'}}
        assert call({1: '=', 2: '=', 3: '=', 4: '='}, two) == (None, ())              # X and Z both win and never meet: no call
        assert call({1: '=', 2: '=', 3: 'C'}, fx) == ('X', ('Y', 'Z'))
        assert call({1: '=', 2: 'T'}, fx) == (None, ()) and call({1: '='}, fx) == (None, ())   # a draw; one site is under MINSUP
        assert call({1: 'G', 2: 'T'}, fx) == ('Y', ('X',))
        mix = {i: {'X': '=', 'Y': 'G'} for i in range(10)}; rd = {i: 'G' if i < 7 else '=' for i in range(10)}
        assert call(rd, mix) == ('Y', ('X',))
        globals()['PURE'] = 0.9; assert call(rd, mix) == (None, ()) and call({i: 'G' for i in range(10)}, mix) == ('Y', ('X',)); globals()['PURE'] = 0.0
        c2 = {1: {'X': collections.Counter('A' * 8), 'Y': collections.Counter('G' * 8)}, 2: {'X': collections.Counter('A' * 7 + 'C'), 'Y': collections.Counter('G' * 8)}, 3: {'X': collections.Counter('AA'), 'Y': collections.Counter('GG')}}
        assert fixed_of(c2) == ({1: {'X': 'A', 'Y': 'G'}}, 3, 1, 1, {'X', 'Y'})
        print('selftest ok')
    elif a and a[0] == 'run': run(*a[1:])
    else: sys.exit(__doc__)

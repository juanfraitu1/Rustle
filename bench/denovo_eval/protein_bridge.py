#!/usr/bin/env python3
"""Rows 2296 / 2297: a translated search as the bridge from the protein tier to loci without a protein of their own
(docs/PREREG_protein_bridge_2026-12-10.md). A bench script; no stage of the pipeline is touched.

    protein_bridge.py prep PROT.gtf PF_PREFIX STAGE.copies.tsv OUT    -> OUT.bare.gtf (transcripts of bare loci), OUT.query.faa (proteins + reversed)
        then: gffread -w OUT.bare.fa -g GENOME OUT.bare.gtf; miniprot -S OUT.bare.fa OUT.query.faa > OUT.paf
    protein_bridge.py table PROT.gtf PF_PREFIX UNION.copies.tsv OUT.paf COVER OUT.copies.tsv
    protein_bridge.py parents UNION.copies.tsv BRIDGE.copies.tsv RELATIONS.tsv      (human on CHM13: bar B4)
    protein_bridge.py targets UNION.copies.tsv BRIDGE.copies.tsv PAIRS.tsv          (level A: row 2295's target pairs joined)
    protein_bridge.py verdict TABLE.tsv CANDIDATE                                  (TABLE.tsv: sample arm truth hit unrelated largest parents_ok parents_all)
    protein_bridge.py --selftest

Bare locus = a gene_id of PROT.gtf with no transcript holding a protein unit and no row in the stage table.
Link = the best-scoring protein on any transcript of the bare locus (transcript strand), aligned over COVER of the
protein or more, with a score above the floor = the best score any REVERSED protein reaches under the same rule.
Added after row 2297 and not tested on the samples: when no reversed protein reaches COVER, the floor is the best
reversed score at any cover (row 2297 ran mouse heart with a floor of 0).
The bare locus gets one row in the family of that protein's unit; nothing else in the union table changes."""
import sys, os, csv, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
REV = 'rev_'


def read_gtf(path):                                             # -> {tid: (gene, chrom, strand, [(s, e) 0-based half-open])}
    T = {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = f[8].split('transcript_id "')[1].split('"')[0]; g = f[8].split('gene_id "')[1].split('"')[0]
            T.setdefault(t, (g, f[0], f[6], []))[3].append((int(f[3]) - 1, int(f[4])))
    return T

def rowkey(c, s, ex): return (c, s, ','.join(f'{a}-{b}' for a, b in sorted(ex)))

def units(pf):                                                  # -> {transcript: unit}, {unit: representative transcript}
    unit = dict(l.rstrip('\n').split('\t')[:2] for l in open(pf + '.units.tsv'))
    rep = {f[0]: f[2] for f in (l.rstrip('\n').split('\t') for l in list(open(pf + '.all.tsv'))[1:])}
    return unit, rep

def bare_loci(T, unit, stage_ids):                              # {gene: [tid]} of the loci that have no unit and no stage row
    by = collections.defaultdict(list)
    for t, v in T.items(): by[v[0]].append(t)
    return {g: ts for g, ts in by.items() if g not in stage_ids and not any(t in unit or t in stage_ids for t in ts)}

def prep(gtf, pf, stage, out):
    T = read_gtf(gtf); unit, rep = units(pf)
    S = list(csv.DictReader(open(stage), delimiter='\t')); ids = {r['gene_id'] for r in S} | {r['tid'] for r in S}
    B = bare_loci(T, unit, ids); keep = {t for ts in B.values() for t in ts}
    with open(out + '.bare.gtf', 'w') as o:
        for l in open(gtf):
            f = l.split('\t')
            if len(f) > 8 and f[2] in ('transcript', 'exon') and f[8].split('transcript_id "')[1].split('"')[0] in keep: o.write(l)
    n = 0
    with open(out + '.query.faa', 'w') as o:
        name = seq = None
        def flush():
            nonlocal n
            if name and seq: s = ''.join(seq).rstrip('*'); o.write(f'>{name}\n{s}\n>{REV}{name}\n{s[::-1]}\n'); n += 1
        for l in open(pf + '.faa'):
            if l[0] == '>': flush(); name = l[1:].split()[0]; seq = []
            else: seq.append(l.strip())
        flush()
    print(f'loci {len({v[0] for v in T.values()})}, bare {len(B)} ({len(keep)} transcripts), proteins {n}')

def best_links(paf_lines, T, cover):                            # -> {bare gene: (score, protein)}, floor
    real = {}; floor = low = 0
    for l in paf_lines:
        f = l.rstrip('\n').split('\t')
        if len(f) < 12 or f[5] not in T: continue
        g, _, strand, _ = T[f[5]]
        if strand in '+-' and f[4] != '+': continue             # transcripts are in their own orientation
        sc = next((int(x[5:]) for x in f[12:] if x.startswith('AS:i:')), 0); rev = f[0].startswith(REV)
        if rev: low = max(low, sc)
        if (int(f[3]) - int(f[2])) / int(f[1]) < cover: continue
        if rev: floor = max(floor, sc)
        elif sc > real.get(g, (0, ''))[0]: real[g] = (sc, f[0])
    floor = floor or low                                        # no reversed protein over the cover: the best reversed score at any cover
    return {g: v for g, v in real.items() if v[0] > floor}, floor

def table(gtf, pf, union, paf, cover, out):
    T = read_gtf(gtf); unit, rep = units(pf); L, floor = best_links(open(paf), T, float(cover))
    rows = [l.rstrip('\n').split('\t') for l in list(open(union))[1:]]; fam = {tuple(r[1:4]): r[0] for r in rows}
    by = collections.defaultdict(list)
    for t, v in T.items(): by[v[0]].append(t)
    n = new = 0
    with open(out, 'w') as o:
        o.write('family_id\tchrom\tstrand\texons\n'); o.writelines('\t'.join(r) + '\n' for r in rows)
        for g, (sc, p) in sorted(L.items()):
            pk = rowkey(*T[p][1:]) if p in T else None
            if pk is None: continue
            f = fam.get(pk)
            if f is None: f = 'B' + p; o.write('\t'.join((f,) + pk) + '\n'); fam[pk] = f; new += 1   # the protein's locus was in no family
            t = max(by[g], key=lambda t: sum(b - a for a, b in T[t][3])); o.write('\t'.join((f,) + rowkey(*T[t][1:])) + '\n'); n += 1
    print(f'cover {cover}: floor {floor} (best reversed protein), bare loci attached {n}, protein loci newly in a family {new}')

def catalog_pairs(path, species='human'):
    import famtruth as F
    G = F.genes_from_argv(['--species', species] if species != 'human' else [], species); idx = F.exon_index(G)
    return {(x, y) for v in F.load_catalog(path, G, idx)[0].values() for i, x in enumerate(sorted(v)) for y in sorted(v)[i + 1:]}

def parents(union, bridge, relations):                          # genes newly attached that have a listed parent in the table: with it / all
    par = collections.defaultdict(set)
    for r in csv.DictReader(open(relations), delimiter='\t'):
        if r['relation'] == 'pseudogene_of': par[r['gene_a']].add(r['gene_b']); par[r['gene_b']].add(r['gene_a'])
    u, b = catalog_pairs(union), catalog_pairs(bridge); new = b - u; present = {g for p in b for g in p}
    old = {g for p in u for g in p}; got = collections.defaultdict(set)
    for x, y in new: got[x].add(y); got[y].add(x)
    att = [g for g in got if g not in old and par[g] & present]
    print(f'{sum(1 for g in att if got[g] & par[g])}\t{len(att)}')

def targets(union, bridge, pairs):
    u, b = catalog_pairs(union), catalog_pairs(bridge); c = collections.Counter()
    for r in csv.DictReader(open(pairs), delimiter='\t'):
        if r['frames'] == 'one own protein, one none' and r['bin'] not in ('>= 0.90', '0.80-0.90'):
            p = tuple(sorted((r['gene_a'], r['gene_b']))); c[r['group'], 'all'] += 1; c[r['group'], 'joined'] += p in b and p not in u
    for g in ('truth', 'pseudogene'): print(f"target pairs, {g}: joined {c[g, 'joined']} of {c[g, 'all']}")

def bars(R, cand, base='union'):                                # R: {sample: {arm: (truth, hit, unrelated, largest, parents ok, parents all)}}
    b1 = low = b2 = b3 = 0; b4 = []; lines = ['sample\trecall union > candidate\tunrelated\tlargest family\tattached with their listed parent']
    for s in sorted(R):
        u, c = R[s][base], R[s][cand]; d = c[1] / c[0] - u[1] / u[0]; b1 += d >= 0.005 - 1e-9; low += d < -1e-9
        b2 += c[2] > 1.10 * u[2]; b3 += c[3] > 1.10 * u[3]
        if c[5] >= 20: b4.append(c[4] / c[5])
        lines.append(f'{s}\t{u[1] / u[0]:.3f} > {c[1] / c[0]:.3f}\t{u[2]} > {c[2]}\t{u[3]} > {c[3]}\t{c[4]} of {c[5]}')
    res = dict(B1=b1 >= 7 and not low, B2=not b2, B3=not b3, B4=bool(b4) and min(b4) >= 0.70)
    ok = lambda k: 'HOLDS' if res[k] else 'FAILS'
    lines += [f'B1 recall +0.005 on {b1} of {len(R)} samples, lower on {low}: {ok("B1")}', f'B2 unrelated false pairs above 1.10 x on {b2}: {ok("B2")}',
              f'B3 largest family above 1.10 x on {b3}: {ok("B3")}',
              f'B4 attached loci with their listed parent, samples with 20 or more: {", ".join(f"{x:.3f}" for x in b4) or "none"}: {ok("B4")}']
    return res, lines

def verdict(path, cand):
    R = collections.defaultdict(dict)
    for f in csv.reader(open(path), delimiter='\t'): R[f[0]][f[1]] = tuple(int(x) for x in f[2:8])
    print('\n'.join(bars(R, cand)[1]))

def selftest():
    T = {'b1': ('B', 'c', '+', [(0, 300)]), 'b2': ('B', 'c', '+', [(0, 100), (200, 900)]), 'n1': ('N', 'c', '-', [(0, 500)]), 'p1': ('P', 'c', '+', [(5000, 5600)]), 's1': ('S', 'c', '+', [(9000, 9500)])}
    assert set(bare_loci(T, {'p1': 'u'}, {'S'})) == {'B', 'N'}
    paf = ['q\t200\t0\t150\t+\tb2\t800\t0\t450\t100\t150\t0\tAS:i:400', 'q2\t200\t0\t190\t+\tb1\t300\t0\t300\t90\t190\t0\tAS:i:300',
           'q\t200\t0\t60\t+\tb1\t300\t0\t180\t50\t60\t0\tAS:i:900',        # covers 0.30 of the protein: out
           'q\t200\t0\t180\t-\tn1\t500\t0\t500\t90\t180\t0\tAS:i:500',      # wrong strand: out
           'rev_q\t200\t0\t120\t+\tn1\t500\t0\t360\t30\t120\t0\tAS:i:310']
    L, floor = best_links(paf, T, 0.5); assert floor == 310 and L == {'B': (400, 'q')}, (L, floor)
    assert best_links(paf, T, 0.25)[0] == {'B': (900, 'q')}
    assert best_links(paf[:4] + ['rev_q\t200\t0\t40\t+\tn1\t500\t0\t120\t30\t40\t0\tAS:i:350'], T, 0.5) == ({'B': (400, 'q')}, 350)   # fallback floor
    R = {f's{i}': {'union': (1000, 500, 10, 50, 0, 0), 'c': (1000, 506, 11, 50, 18, 20)} for i in range(8)}
    assert bars(R, 'c')[0] == dict(B1=True, B2=True, B3=True, B4=True)
    R['s0']['c'] = (1000, 499, 12, 60, 10, 20); assert bars(R, 'c')[0] == dict(B1=False, B2=False, B3=False, B4=False)
    print('protein_bridge selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]; cmds = dict(prep=(prep, 4), table=(table, 6), parents=(parents, 3), targets=(targets, 3), verdict=(verdict, 2))
    if a == ['--selftest']: selftest()
    elif a and a[0] in cmds and len(a) - 1 == cmds[a[0]][1]: cmds[a[0]][0](*a[1:])
    else: sys.exit(__doc__)

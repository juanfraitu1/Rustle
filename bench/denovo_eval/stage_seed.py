#!/usr/bin/env python3
"""Rows 2293 / 2294: smaller minimap2 seeds for the family stage's all-against-all (docs/PREREG_stage_seed_2026-12-10.md).

    stage_seed.py kmers                                   expected exact k-mers in a 1,200-base sequence, by identity and k
    stage_seed.py row [--species S] SAMPLE ARM PAIRSCORE.txt STAGE.tsv STAGE.hits UNION.hits SECONDS [DEFAULT_STAGE.hits DEFAULT_UNION.hits]   one table line (the scorer's environment)
    stage_seed.py gained DEFAULT.copies.tsv ARM.copies.tsv RELATIONS.tsv     links an arm adds, by the truth classes of row 2021 (human)
    stage_seed.py verdict TABLE.tsv [CANDIDATE=k15w10]    D1-D4 against arm `default`
    stage_seed.py --selftest
Table columns: sample, arm, truth pairs, stage hits, union hits, stage hits duplicated within primates (human only),
largest stage family (rows), seconds, stage hits gained over the default, of them in the default's union hits. Unrelated false pairs come from
short_proteins.py row (row 2290's count) and are joined by sample and arm in `verdict` (TABLE.unrelated.tsv)."""
import sys, os, re, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
KW = ((19, 10), (15, 10), (13, 7), (11, 5)); IDENT = (0.9, 0.8, 0.7, 0.6); LEN = 1200

def expected(k, p, n=LEN): return (n - k + 1) * p ** k        # exact k-mers shared, mismatches independent

def kmers():
    print('k\tw\t' + '\t'.join(f'{int(100 * p)} %' for p in IDENT) + '\texpected minimizers at 80 % (x 2 / (w + 1))')
    for k, w in KW: print(f'{k}\t{w}\t' + '\t'.join(f'{expected(k, p):.1f}' for p in IDENT) + f'\t{expected(k, 0.8) * 2 / (w + 1):.1f}')

def pairs_of(path, col=(2, 3)): return {tuple(sorted(l.rstrip('\n').split('\t')[i] for i in col)) for l in open(path) if l.strip()}

def largest(table): return max(collections.Counter(r['family_id'] for r in csv.DictReader(open(table), delimiter='\t')).values(), default=0)

def row(sample, arm, wide, stage, shits, uhits, seconds, dshits=None, duhits=None):
    truth = int(re.search(r'genes (\d+)', next(l for l in open(wide) if l.startswith('#'))).group(1))
    sh, uh = pairs_of(shits, (0, 1)), pairs_of(uhits, (0, 1)); wp = '.'; a = sys.argv
    if '--species' not in a:                                    # the age split needs the human Compara ancestors
        import famtruth as F
        G = F.load_genes(); P = F.need(F.PARALOGS, 'DENOVO_PARALOGS'); prim = {tuple(sorted(p)) for p in F.truth_pairs(G, P, F.levels('primates'))[0]}
        wp = sum(p in prim for p in sh)
    new = sh - pairs_of(dshits, (0, 1)) if dshits else set(); had = len(new & pairs_of(duhits, (0, 1))) if duhits else 0
    print('\t'.join(map(str, (sample, arm, truth, len(sh), len(uh), wp, largest(stage), seconds, len(new), had))))

def klass(rel, x, y): return rel.get((min(x, y), max(x, y)), 'no listed relation')

def gained(default, arm, relations):
    import famtruth as F
    G = F.load_genes(); idx = F.exon_index(G); rel = {}
    order = ('paralog_recent', 'same_source', 'pseudogene_of', 'paralog_older', 'readthrough')
    for r in csv.DictReader(open(relations), delimiter='\t'):
        k = (min(r['gene_a'], r['gene_b']), max(r['gene_a'], r['gene_b']))
        if k not in rel or order.index(r['relation']) < order.index(rel[k]): rel[k] = r['relation']
    def P(path): return {(x, y) for v in F.load_catalog(path, G, idx)[0].values() for i, x in enumerate(sorted(v)) for y in sorted(v)[i + 1:]}
    d, a = P(default), P(arm); new = a - d; c = collections.Counter(); nc = collections.Counter()
    for x, y in new:
        k = klass(rel, x, y); c[k] += 1; nc[k] += G[x]['biotype'] != 'protein_coding' or G[y]['biotype'] != 'protein_coding'
    print(f'gene pairs in one stage family: default {len(d)}, arm {len(a)}, gained {len(new)}, lost {len(d - a)}')
    print('class of gained pair\tpairs\twith a gene that is not protein-coding')
    for k in order + ('no listed relation',): print(f'{k}\t{c[k]}\t{nc[k]}')

def verdict(path, cand='k15w10'):
    T = {(r[0], r[1]): r for r in csv.reader(open(path), delimiter='\t') if r}; U = {}
    for r in csv.reader(open(path.replace('.tsv', '.unrelated.tsv')), delimiter='\t'): U[r[0], r[1]] = int(r[6])   # short_proteins.py row: 7th column = unrelated, recount
    S = sorted({s for s, a in T if a == cand and (s, 'default') in T}); out = bars(T, U, S, cand)
    for l in out[1]: print(l)
    return out[0]

def bars(T, U, S, cand):
    lines = ['sample\ttruth\tstage recall default\tcandidate\tunrelated ratio\tlargest ratio\ttwo-tier recall default\tcandidate\tgained stage hits\tof them in the default two tiers']; d1 = d4 = low = bad2 = bad3 = 0
    for s in S:
        d, c = T[s, 'default'], T[s, cand]; truth = int(d[2])
        rd, rc = int(d[3]) / truth, int(c[3]) / truth; ud, uc = int(d[4]) / truth, int(c[4]) / truth
        u = U[s, cand] / max(1, U[s, 'default']); g = int(c[6]) / max(1, int(d[6]))
        d1 += rc - rd >= 0.020 - 1e-9; low += rc < rd - 1e-9; bad2 += u > 1.10; bad3 += g > 1.10; d4 += uc - ud >= 0.005 - 1e-9
        lines.append(f'{s}\t{truth}\t{rd:.3f}\t{rc:.3f}\t{u:.2f}\t{g:.2f}\t{ud:.3f}\t{uc:.3f}\t{c[8]}\t{c[9]}')
    ok = lambda b: 'HOLDS' if b else 'FAILS'; n = len(S)
    res = dict(D1=d1 >= 7 and not low, D2=not bad2, D3=not bad3, D4=d4 >= 7)
    lines += [f'D1 stage recall +0.020 on {d1} of {n} samples, lower on {low}: {ok(res["D1"])}', f'D2 unrelated false pairs above 1.10 x on {bad2}: {ok(res["D2"])}',
              f'D3 largest family above 1.10 x on {bad3}: {ok(res["D3"])}', f'D4 two-tier recall +0.005 on {d4} of {n}: {ok(res["D4"])}']
    return res, lines

def selftest():
    assert abs(expected(19, 1.0) - 1182) < 1e-9 and abs(expected(15, 0.8) - 1186 * 0.8 ** 15) < 1e-9 and expected(19, 0.7) < 2 < expected(11, 0.7)
    assert klass({('a', 'b'): 'pseudogene_of'}, 'b', 'a') == 'pseudogene_of' and klass({}, 'a', 'b') == 'no listed relation'
    mk = lambda s, a, sh, uh, big, truth: [s, a, str(truth), str(sh), str(uh), '.', str(big), '9', '0', '0']
    T = {}; U = {}
    for i in range(8):
        s = f's{i}'; T[s, 'default'] = mk(s, 'default', 50, 80, 100, 100); T[s, 'c'] = mk(s, 'c', 53 if i < 7 else 50, 81 if i < 7 else 80, 105, 100); U[s, 'default'] = 100; U[s, 'c'] = 108
    S = [f's{i}' for i in range(8)]; assert bars(T, U, S, 'c')[0] == dict(D1=True, D2=True, D3=True, D4=True)
    T['s7', 'c'][3] = '49'; U['s0', 'c'] = 111; T['s1', 'c'][6] = '111'; T['s2', 'c'][4] = '80'; T['s3', 'c'][4] = '80'
    assert bars(T, U, S, 'c')[0] == dict(D1=False, D2=False, D3=False, D4=False)
    print('selftest ok')

if __name__ == '__main__':
    a = [x for i, x in enumerate(sys.argv[1:]) if not x.startswith('--') and sys.argv[i] != '--species']
    if sys.argv[1:] == ['--selftest']: selftest()
    elif a[:1] == ['kmers']: kmers()
    elif a[:1] == ['row']: row(*a[1:10])
    elif a[:1] == ['gained']: gained(*a[1:4])
    elif a[:1] == ['verdict']: verdict(*a[1:3])
    else: sys.exit(__doc__)

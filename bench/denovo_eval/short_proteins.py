#!/usr/bin/env python3
"""Rows 2290 / 2291: unrelated pairs recounted, and the bars of the short-protein rule (docs/PREREG_short_proteins_strict_2026-12-10.md).

    short_proteins.py row [pairscore's species flags] SAMPLE ARM PAIRSCORE.txt FALSE.tsv PF.all.tsv PF.faa   -> one table line
    short_proteins.py verdict TABLE.tsv            S1-S3 of arm `strict` against arm `default`, arm `plain` beside
    short_proteins.py dev MISSED_PAIRS.tsv NAME=HITS.tsv ...      level A: the pairs missed for a short protein, found per arm
    short_proteins.py families NAME=FAMDUMP.tsv ...               known pairs found per named family and arm
    short_proteins.py --selftest
(env as pairscore.py; FALSE.tsv = its PAIRSCORE_FALSEDUMP of the same table)

Recount of `unrelated` (row 2290): a false coding pair is related when the two genes are Ensembl paralogs at ANY level
(any pair of their Ensembl ids in the paralogue table), or share an HGNC gene group, looked up by Ensembl id AND by
symbol; unrelated otherwise. The scorer's own flag (5th column of the dump: any level, HGNC by Ensembl id, same name) is
printed beside it. Olfactory receptor pairs among the unrelated are counted by name (OR1A1, Olfr1, Or1a1)."""
import sys, os, re, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OLF = re.compile(r'^(OR\d+[A-Z]+\d+|Olfr\d+|Or\d+[a-z]+\d+)')
FAMS = ('DEFB', 'SPANXN', 'MT', 'LCE', 'SPRR', 'HMGN')


def pick(txt, table):                                           # the scorer's line for one table -> (truth, pred, hit, false, related)
    truth = None
    for l in open(txt):
        if l.startswith('#'): truth = int(re.search(r'genes (\d+)', l).group(1)); continue
        f = l.rstrip('\n').split('\t')
        if f[0] != 'run' and os.path.basename(f[0]) == os.path.basename(table): return truth, int(f[1]), int(f[3]), int(f[4]), int(f[5])
    sys.exit(f'short_proteins: no line for {table} in {txt}')


def recount(rows, ens, anyp, by_ens, by_sym):
    """rows: (gene x, gene y, name x, name y, scorer flag) -> (scorer unrelated, recount unrelated, olfactory among them, stems)"""
    a = b = o = 0; stems = collections.Counter()
    for x, y, nx, ny, flag in rows:
        a += flag == '0'
        ex, ey = ens.get(x, ()), ens.get(y, ())
        gx = set().union(by_sym.get(nx, set()), *(by_ens.get(e, set()) for e in ex)); gy = set().union(by_sym.get(ny, set()), *(by_ens.get(e, set()) for e in ey))
        if gx & gy or any((min(p, q), max(p, q)) in anyp for p in ex for q in ey): continue
        b += 1; olf = bool(OLF.match(nx) and OLF.match(ny)); o += olf
        if not olf: stems['/'.join(sorted({re.sub(r'[\d.-]+[A-Za-z]?\d*$', '', n)[:6] for n in (nx, ny)}))] += 1
    return a, b, o, stems


def cmd_row(a):
    import famtruth as F
    species = a[a.index('--species') + 1] if '--species' in a else 'human'
    pos = [x for i, x in enumerate(a) if not x.startswith('--') and a[i - 1] not in F.SPECIES_FLAGS + ('--paralogs',)]
    sample, arm, txt, false, pfall, faa = pos
    G = F.genes_from_argv(a, species); P = F.need(a[a.index('--paralogs') + 1] if '--paralogs' in a else F.PARALOGS, 'DENOVO_PARALOGS or --paralogs')
    anyp = set()
    for r in csv.reader(F._open(P), delimiter='\t'):
        if len(r) < 2 or r[0].startswith('Gene'): continue
        x, y = r[0].split('.')[0], r[1].split('.')[0]
        if x and y: anyp.add((min(x, y), max(x, y)))
    by_ens = collections.defaultdict(set); by_sym = collections.defaultdict(set); hg = os.environ.get('DENOVO_HGNC')
    if hg:
        for r in csv.DictReader(open(hg), delimiter='\t'):
            for g in r['gene_group_id'].split('|'):
                if g: by_sym[r['symbol']].add(g); by_ens[r['ensembl_gene_id']].add(g)
    rows = [l.rstrip('\n').split('\t') for l in open(false)]
    ens = {g: {e.split('.')[0] for e in G[g]['ens']} for r in rows for g in r[:2] if g in G}
    table = re.sub(r'\.false\.tsv$', '', os.path.basename(false)).split('.', 1)[1]      # the dump is PREFIX.<table name>.false.tsv
    truth, pred, hit, nfalse, rel = pick(txt, table)
    assert nfalse == len(rows), (nfalse, len(rows))
    sc, re_, olf, stems = recount(rows, ens, anyp, by_ens, by_sym)
    assert sc == nfalse - rel, (sc, nfalse, rel)
    fam = collections.Counter(l.split('\t')[1] for l in list(open(pfall))[1:]); prot = sum(l[0] == '>' for l in open(faa))
    print('\t'.join(map(str, (sample, arm, truth, hit, pred, sc, re_, olf, max(fam.values()), prot, '; '.join(f'{k} {v}' for k, v in stems.most_common(6))))))


def verdict(T):
    """T: {sample: {arm: (truth, hit, pred, scorer unrelated, recount unrelated, olfactory, largest, proteins)}} -> lines, (S1, S2, S3)"""
    out = ['sample\trecall default > strict (plain)\tfound\tunrelated default > strict (x; plain x)\tlargest family default > strict (plain)\tproteins default > strict\tolfactory among unrelated default / strict']
    low = up = 0; s2 = []; s3 = []
    for s, A in T.items():
        d, n, p = A['default'], A['strict'], A.get('plain')
        rd, rn = d[1] / max(1, d[0]), n[1] / max(1, n[0]); low += rn < rd; up += rn - rd >= 0.010
        if n[4] > 1.10 * d[4]: s2.append(s)
        if n[6] > 1.10 * d[6]: s3.append(s)
        out.append(f"{s}\t{rd:.3f} > {rn:.3f} ({p[1] / max(1, p[0]):.3f})\t{d[1]} > {n[1]} ({p[1]})\t{d[4]} > {n[4]} ({n[4] / max(1, d[4]):.2f}; {p[4] / max(1, d[4]):.2f})\t{d[6]} > {n[6]} ({p[6]})\t{d[7]} > {n[7]}\t{d[5]} / {n[5]}" if p else
                   f"{s}\t{rd:.3f} > {rn:.3f}\t{d[1]} > {n[1]}\t{d[4]} > {n[4]} ({n[4] / max(1, d[4]):.2f})\t{d[6]} > {n[6]}\t{d[7]} > {n[7]}\t{d[5]} / {n[5]}")
    ok = (low == 0 and up >= 6, not s2, not s3)
    out.append(f"S1 recall lower on {low}, higher by 0.010 or more on {up} of {len(T)} (bar: none lower, six higher): {'HOLDS' if ok[0] else 'FAILS'}")
    out.append(f"S2 unrelated false pairs above 1.10 x the default's on: {', '.join(s2) or 'none'}: {'HOLDS' if ok[1] else 'FAILS'}")
    out.append(f"S3 largest protein family above 1.10 x the default's on: {', '.join(s3) or 'none'}: {'HOLDS' if ok[2] else 'FAILS'}")
    return out, ok


def cmd_verdict(path):
    T = collections.OrderedDict()
    for l in open(path):
        f = l.rstrip('\n').split('\t'); T.setdefault(f[0], {})[f[1]] = tuple(map(int, f[2:10]))
    print('\n'.join(verdict(T)[0]))


def cmd_dev(missed, specs):
    M = [tuple(sorted(r[:2])) for r in csv.reader(open(missed), delimiter='\t') if len(r) > 3 and r[3].startswith('no open frame')]
    print(f'pairs missed at level A for a protein under 100 amino acids: {len(M)}')
    for s in specs:
        n, h = s.split('=', 1); H = {tuple(sorted(l.rstrip('\n').split('\t')[2:4])) for l in open(h)}
        print(f'  {n}: found {sum(p in H for p in M)}')


def fam_key(k):
    k = k.upper(); return k if k in FAMS else None


def cmd_families(specs):
    R = collections.OrderedDict()
    for s in specs:
        n, p = s.split('=', 1); R[n] = collections.Counter()
        for l in list(open(p))[1:]:
            f = l.rstrip('\n').split('\t'); k = fam_key(f[0])
            if k: R[n][k, 'hit'] += int(f[1]); R[n][k, 'truth'] += int(f[1]) + int(f[2])
    print('run\t' + '\t'.join(FAMS))
    for n, c in R.items(): print(n + '\t' + '\t'.join(f"{c[k, 'hit']} of {c[k, 'truth']}" for k in FAMS))


def selftest():
    import tempfile
    assert OLF.match('OR4F21') and OLF.match('Olfr1') and OLF.match('Or1a1') and not OLF.match('ORC1') and not OLF.match('ORAI1')
    ens = {'a': {'E1'}, 'b': {'E2'}, 'c': {'E3'}, 'd': {'E4'}}
    rows = [('a', 'b', 'A1', 'B1', '0'), ('a', 'c', 'A1', 'C1', '0'), ('c', 'd', 'OR1A1', 'OR2B2', '0'), ('b', 'd', 'B1', 'D1', '1'), ('a', 'd', 'A1', 'D1', '0')]
    sc, rc, olf, st = recount(rows, ens, {('E1', 'E2')}, {'E1': {'g'}}, {'D1': {'g'}})
    assert (sc, rc, olf) == (4, 3, 1), (sc, rc, olf)          # a-b paralogs, a-d one group by id and by symbol; a-c, c-d, b-d stay unrelated
    assert fam_key('Defb') == 'DEFB' and fam_key('DEFB/SPAG') is None
    with tempfile.TemporaryDirectory() as d:
        open(d + '/t.txt', 'w').write('# level x: truth pairs among expressed protein-coding genes 100 (universe 5)\nrun\tpred\n/p/a.tsv\t50\t0\t40\t10\t7\n/p/b.tsv\t60\t0\t45\t15\t9\n')
        assert pick(d + '/t.txt', '/q/b.tsv') == (100, 60, 45, 15, 9)
    base = (100, 80, 500, 20, 20, 0, 50, 900); T = {f's{i}': {'default': base, 'strict': (100, 82, 520, 21, 21, 0, 52, 950), 'plain': (100, 85, 600, 40, 40, 0, 70, 950)} for i in range(6)}
    assert verdict(T)[1] == (True, True, True)
    T['s6'] = {'default': base, 'strict': (100, 79, 500, 23, 23, 0, 56, 950)}; assert verdict(T)[1] == (False, False, False)
    print('short_proteins selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] == 'row': cmd_row(a[1:])
    elif len(a) == 2 and a[0] == 'verdict': cmd_verdict(a[1])
    elif len(a) >= 3 and a[0] == 'dev': cmd_dev(a[1], a[2:])
    elif len(a) >= 2 and a[0] == 'families': cmd_families(a[1:])
    else: sys.exit(__doc__)

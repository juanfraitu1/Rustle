#!/usr/bin/env python3
"""reduce.py score | mm | prev OLD_BUILD_DIR : the large files of the scoring runs -> the small tables build/build.py reads (../../tables).
score : $PAGES_RUNS/score/STEM (3a_score.sbatch, 3b_fair.sbatch) -> tables/score/STEM: the small text tables as they are, the gffcompare summaries
        (cmp.stats, the tool's install path taken out of the command line) and sqanti.json = the counts of SQANTI3's x_classification.txt files
        (structural category x mono / multi-exon; function sqc of the former build.py) + transcripts dropped by rustle chain-eval prep.
mm    : $PAGES_RUNS/mm/{a1,or} (3c_mm_score.sh, 3d_mm_sets.sbatch) -> tables/mm/{a1,or}: the tables as they are + flx.json (fl_extra of the former mm_tab.py).
prev  : one-off, already done: the build folder of 2026-12-08 -> tables/prev = what build.py checks every NON-Rustle number against (S.json, cmp.stats)
        and the other tools' SQANTI3 counts against CAT (cat_sqanti/STEM.json, from 2d_tools_sqanti_cat.sbatch). Redo only when another tool is rerun.
The class-code counts (tables/classes/counts.json) come from agg.py."""
import sys, os, re, csv, json, shutil, collections
J = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T = J + '/../tables'
IDS = [l.split('\t')[0] for l in open(J + '/samples.tsv')]
def sqc(p):
    n = collections.Counter()
    for r in csv.DictReader(open(p), delimiter='\t'): n[r['structural_category'] + ('|mono' if r['exons'] == '1' else '|multi')] += 1
    return dict(n)
def put(src, dst): os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.copyfile(src, dst)
def stats(src, dst):
    t = re.sub(r'^#\S*/gffcompare ', '#gffcompare ', open(src).read(), flags=re.M); assert '/home/' not in t and t.count('Summary for dataset') == (4 if '/g4/' in src else 5), src   # g4: no bambu
    os.makedirs(os.path.dirname(dst), exist_ok=True); open(dst, 'w').write(t)
def dump(x, dst): os.makedirs(os.path.dirname(dst), exist_ok=True); json.dump(x, open(dst, 'w'))
def fl_extra(D):
    """isoforms FLAIR --allow_paralogs keeps and plain FLAIR does not (same first pass, so a name match is the same isoform), and how many
    of them lie on the same strand over a plain-FLAIR isoform: the switch's gain at a locus FLAIR already models v at a new place"""
    def load(f):
        out = {}
        for l in open(f):
            t = l.rstrip('\n').split('\t'); out[t[3]] = (t[0], t[5], int(t[1]), int(t[2]))
        return out
    a, b = load(f'{D}/fl.isoforms.bed'), load(f'{D}/fl_par.isoforms.bed')
    assert set(a) <= set(b), (D, 'plain FLAIR has isoforms the switched-on run lacks')   # the switch only adds read counts
    from bisect import bisect_left
    by = {}
    for c, st, s, e in a.values(): by.setdefault((c, st), []).append((s, e))
    span = {k: (sorted(v), max(e - s for s, e in v)) for k, v in by.items()}
    def over(c, st, s, e):
        if (c, st) not in span: return False
        v, w = span[(c, st)]
        return any(S < e and s < E for S, E in v[bisect_left(v, (s - w, 0)):bisect_left(v, (e, 0))])
    x = [b[k] for k in b if k not in a]
    return dict(n=len(x), same=sum(over(*r) for r in x), plain=len(a))
mode = sys.argv[1]
if mode == 'score':
    R = os.environ['PAGES_RUNS'] + '/score/'
    for sid in IDS:
        d, o = R + sid, T + '/score/' + sid; assert os.path.exists(d + '/done'), d + ': not scored'
        for f in ('tab1.txt', 'fair.tab.txt', 'guided.txt', 'union.txt', 'gcheck.txt', 'def.loci.txt', 'cat/tab1.txt', 'cat/fair.tab.txt'): put(d + '/' + f, o + '/' + f)
        if os.path.exists(d + '/iqcut.txt'): put(d + '/iqcut.txt', o + '/iqcut.txt')
        for g in ('g1', 'g2', 'g3', 'g4', 'cat/g1', 'cat/g3'): stats('%s/%s/cmp.stats' % (d, g), '%s/%s/cmp.stats' % (o, g))
        A = ('rustle_primary', 'rustle_default', 'rustle_guided')
        dump(dict(a={a: sqc('%s/sqanti/%s/x_classification.txt' % (d, a)) for a in A}, c={a: sqc('%s/sqanti/cat/%s/x_classification.txt' % (d, a)) for a in A[:2]},
                  dropped={a: int(re.search(r'dropped (\d+)', open('%s/sqanti/%s.prep.log' % (d, a)).read()).group(1)) for a in A}), o + '/sqanti.json')
        open(o + '/done', 'w').close(); print('score', sid, flush=True)
elif mode == 'mm':
    for n in ('a1', 'or'):
        d, o = os.environ['PAGES_RUNS'] + '/mm/' + n, T + '/mm/' + n
        for f in ('copies.tsv', 'chains.tsv', 'whole.txt', 'sets.json'): put(d + '/' + f, o + '/' + f)
        dump(fl_extra(d), o + '/flx.json'); print('mm', n, flush=True)
elif mode == 'prev':
    P = sys.argv[2]; o = T + '/prev'
    dump(json.loads(re.search(r'const S=(\[.*\]);\n', open(P + '/page/comparison.html').read()).group(1)), o + '/S.json')
    for sid in IDS:
        for g in ('g1', 'g2', 'g3'): stats('%s/score/%s/%s/cmp.stats' % (P, sid, g), '%s/score/%s/%s/cmp.stats' % (o, sid, g))
        for g in ('g1', 'g3'): stats('%s/cat/score/%s/%s/cmp.stats' % (P, sid, g), '%s/cat/%s/%s/cmp.stats' % (o, sid, g))
        assert os.path.exists('%s/cat/sqanti/%s/done' % (P, sid)), sid
        dump({a: sqc('%s/cat/sqanti/%s/%s/x_classification.txt' % (P, sid, a)) for a in ('stringtie', 'flair', 'isoquant')}, '%s/cat_sqanti/%s.json' % (o, sid)); print('prev', sid, flush=True)
else: sys.exit(__doc__)

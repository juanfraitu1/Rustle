"""Gene trees: which genes recover the accepted tree (S4, U1).  score_A.py OUT/A  -> genes.tree.tsv, printed summary"""
import sys, re, csv, collections, statistics as st
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from pars import clades, TRUE, T

d = sys.argv[1] if __name__ == "__main__" else None
def parse(s):
    """rooted at macaque: clades (as sets without MFA) and the length of the branch above"""
    st_, out, last = [], [], None
    for tok in re.findall(r'[(),]|[^(),]+', s.strip().rstrip(';')):
        if tok == '(': st_.append([])
        elif tok == ')': x = frozenset().union(*st_.pop()); out.append([x, None]); (st_[-1].append(x) if st_ else None); last = out[-1]
        elif tok == ',': last = None
        elif tok.split(':')[0] in T: st_[-1].append(frozenset([tok.split(':')[0]])); last = None
        elif last is not None: last[1] = float(tok.split(':')[1])
    full = frozenset(T); r = {}
    for x, b in out:
        if 'MFA' in x: x = full - x
        if 1 < len(x) < 7: r[x] = b or 0
    return r
acc = clades(TRUE[1])


def main():
    names = [l.strip() for l in open(d + '/genes.names')]; trees = [parse(l) for l in open(d + '/genes.treefile')]
    assert len(names) == len(trees), (len(names), len(trees))
    info = {r['gene']: r for r in csv.DictReader(open(d + '/pars.genes.tsv'), delimiter='\t')}
    H, P, B, G = 'HSA', 'PTR', 'PPA', 'GGO'
    tri = {'human+chimp': frozenset([H, P, B]), 'human+gorilla': frozenset([H, G]), 'chimp+gorilla': frozenset([P, B, G])}
    rows = []
    for n, t in zip(names, trees):
        k = [a for a, c in tri.items() if c in t]; k = k[0] if k else 'none'
        rows.append((n, info[n]['chrom'], int(info[n]['informative_sites']), int(info[n]['columns']), int(set(t) == set(acc)), k, t[tri[k]] if k != 'none' else '', int(info[n]['accepted_among_best']), int(info[n]['trees_tied_best'])))
    with open(d + '/genes.tree.tsv', 'w') as f:
        print('gene', 'chrom', 'informative_sites', 'columns', 'ml_is_accepted', 'trio', 'trio_branch', 'mp_accepted_among_best', 'mp_trees_tied', sep='\t', file=f)
        for r in rows: print(*r, sep='\t', file=f)
    for lab, rr in (('every gene tree', rows), ('resolved (branch longer than 1e-5)', [r for r in rows if r[6] != '' and r[6] > 1e-5])):
        c = collections.Counter(r[5] for r in rr); s = sum(c[k] for k in tri)
        print('S4', lab, dict(c), {k: round(c[k] / s, 3) for k in tri}, 'ratio of the two others', round(min(c['human+gorilla'], c['chimp+gorilla']) / max(c['human+gorilla'], c['chimp+gorilla']), 3))
    num = lambda c: int(c[3:]) if c[3:].isdigit() else 23
    res = {}
    for half, ok in (('odd', 1), ('even', 0)):
        x = sorted((r for r in rows if num(r[1]) % 2 == ok), key=lambda r: r[2]); q = [x[i * len(x) // 5:(i + 1) * len(x) // 5] for i in range(5)]
        res[half] = [(len(g), g[0][2], g[-1][2], round(sum(r[4] for r in g) / len(g), 3)) for g in q]; print('U1', half, 'chromosomes: genes, informative sites from-to, share accepted tree', res[half])
    print('U1 even: top / bottom fifth', round(res['even'][4][3] / max(res['even'][0][3], 1e-9), 2)); print('all genes with accepted tree', sum(r[4] for r in rows), len(rows))


if __name__ == '__main__': main()

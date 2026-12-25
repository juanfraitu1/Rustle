#!/usr/bin/env python3
"""Row 2607. score.py near TAG (reads with another place within 10 ms, per locus) | score.py sim TAG | score.py wtc | --selftest   -> out/TAG.json, out/TAG.loci.tsv"""
import sys, os, re, json, collections, itertools
import numpy as np
from sim import gtf, chain, key
J = os.environ['PAGES_RUNS'] + '/quant'; H = os.path.dirname(os.path.abspath(__file__))   # J: run/ and out/; H: samples.tsv
SET = {'P': [('Rustle', 'rP/x.final.gtf', 'attr'), ('Rustle counted', 'rP/x.final.gtf', 'rP.counts.tsv'), ('StringTie', 'st.gtf', 'attr'), ('FLAIR', 'flP.isoforms.gtf', 'flP.quant'), ('IsoQuant', 'iqP/x/x.transcript_models.gtf', 'iqP/x/x.discovered_transcript_tpm.tsv')],
       'M': [('Rustle', 'rM/x.final.gtf', 'attr'), ('Rustle counted', 'rM/x.final.gtf', 'rM.counts.tsv'), ('StringTie', 'st.gtf', 'attr'), ('FLAIR', 'flM.isoforms.gtf', 'flM.quant'), ('IsoQuant', 'iqM/x/x.transcript_models.gtf', 'iqM/x/x.discovered_transcript_tpm.tsv')]}

class Loci:
    """annotated genes; at() names the gene of a model: most shared introns, else the gene holding >= half of its exon bases (same strand; '.' = either)"""
    def __init__(s, T):
        s.intr = collections.defaultdict(set); s.bins = collections.defaultdict(set); ex = collections.defaultdict(list); s.keys = collections.defaultdict(set)
        for t, (c, st, g, e) in T.items():
            for a in chain(e): s.intr[c, st, a].add(g)
            ex[g, c, st] += e
        s.ex = {}
        for (g, c, st), e in ex.items():
            m = []
            for a, b in sorted(e):
                if m and a <= m[-1][1]: m[-1][1] = max(b, m[-1][1])
                else: m.append([a, b])
            s.ex[g, c, st] = m
            for k in range(m[0][0] >> 16, (m[-1][1] >> 16) + 1): s.bins[c, k].add((g, st))
    def at(s, c, st, e):
        n = collections.Counter(g for x in ('+-' if st == '.' else st) for a in chain(e) for g in s.intr.get((c, x, a), ())); L = sum(b - a for a, b in e); best = (0, 0, '')
        cand = {(g, x) for k in range(e[0][0] >> 16, (e[-1][1] >> 16) + 1) for g, x in s.bins.get((c, k), ()) if st in ('.', x)}
        for g, x in cand:
            o = sum(max(0, min(b, y) - max(a, z)) for a, b in e for z, y in s.ex[g, c, x])
            if n[g] or 2 * o >= L: best = max(best, (n[g], o, g))
        return best[2] or None

def models(d, path, how):
    """-> [(contig, strand, exons, TPM)] of one tool, its own abundance scaled to 1e6"""
    T = gtf(f'{d}/{path}'); A = {}
    if how == 'attr':
        for l in open(f'{d}/{path}'):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'transcript': m = re.search(r'TPM "([^"]+)"', f[8]); A[re.search(r'transcript_id "([^"]+)"', f[8]).group(1)] = float(m.group(1)) if m else 0.0
    else:
        import glob
        p = f'{d}/{how}' if how.endswith('.tsv') else next(x for x in sorted(glob.glob(f'{d}/{how}*')) if 'count' in x and x.endswith('.tsv'))
        for l in open(p):
            f = l.rstrip('\n').split('\t')
            try: A[f[0]] = float(f[2 if how.startswith('r') else 1])          # Rustle's table: transcript, gene, count
            except (ValueError, IndexError): continue
        if not how.endswith('.tsv'): A = {**A, **{k.rsplit('_', 1)[0]: v for k, v in A.items()}}          # FLAIR names an isoform ID_GENE in its table and ID in the GTF
    miss = sum(t not in A for t in T); V = [(c, s, e, A.get(t, 0.0)) for t, (c, s, g, e) in T.items()]; tot = sum(v[3] for v in V)
    return [(c, s, e, x / tot * 1e6) for c, s, e, x in V], miss, len(T)

def measures(t, e, boot=0, big=None):
    """t true, e estimated TPM of the EXPRESSED items"""
    from scipy.stats import spearmanr
    f = (e > 0) & (big if big is not None else t > 0); k = float(np.median(e[f] / t[f])) if f.any() else 1.0; rs = np.abs(e / k - t) / t
    q = e > 0; r = np.abs(e - t) / t; lt, le = np.log2(t + 1), np.log2(e + 1)
    o = dict(n=len(t), scale=k, within20rel=int((rs <= .2).sum()), quantified=int(q.sum()), within20=int((r <= .2).sum()), within2x=int((q & (e <= 2 * t) & (2 * e >= t)).sum()), SCC=float(spearmanr(t, e).correlation), MRD=float(np.median(r)),
             NRMSE=float(np.sqrt(np.mean((e - t) ** 2)) / np.std(t)), SCC_reported=float(spearmanr(t[q], e[q]).correlation), MRD_reported=float(np.median(r[q])))
    if boot:
        g = np.random.default_rng(1); B = [(q[i].mean(), (r[i] <= .2).mean(), np.median(r[i]), (rs[i] <= .2).mean()) for i in (g.integers(0, len(t), len(t)) for _ in range(boot))]; o['ci'] = {k: [float(x) for x in np.percentile([b[j] for b in B], [2.5, 97.5])] for j, k in enumerate(('quantified', 'within20', 'MRD', 'within20rel'))}
    return o

def near(tag):
    import pysam, multiprocessing as mp
    b = f'{J}/run/{tag}/x.bam'
    with mp.Pool(36) as p: R = p.map(near1, [(b, c) for c in pysam.AlignmentFile(b).references])
    P, S = {}, {}
    for x, y in R:
        P.update(x)
        for q, m in y.items(): S[q] = max(m, S.get(q, -1))
    G = [l.split('\t')[1] for l in list(open(f'{J}/run/{tag}/truth.tsv'))[1:]]; n = collections.Counter(); k = collections.Counter(); wrong = 0
    for q, m in P.items():
        if q[0] == 'n': continue          # noise: no transcript made it
        g = G[int(q[1:].split('.')[0])]; n[g] += 1; k[g] += S.get(q, -10**9) >= m - 10
    open(f'{J}/run/{tag}/near.tsv', 'w').writelines(f'{g}\t{n[g]}\t{k[g]}\n' for g in sorted(n)); print(tag, 'mapped', len(P), 'near-tied', sum(k.values()), 'loci with >= half near-tied', sum(2 * k[g] >= n[g] for g in n))
def near1(a):
    import pysam
    P, S = {}, {}
    for r in pysam.AlignmentFile(a[0]).fetch(a[1]):
        if r.is_supplementary: continue
        q, m = r.query_name, r.get_tag('ms')
        if r.is_secondary: S[q] = max(m, S.get(q, -1))
        else: P[q] = m
    return P, S

def sim_(tag, nomt=False):
    ref, fa = next(os.path.expandvars(l.rstrip('\n')).split('\t')[3:1:-1] for l in open(H + '/samples.tsv') if l.startswith(tag + '\t')); MT = {f[0] for f in (l.split('\t') for l in open(fa + '.fai')) if 14000 < int(f[1]) < 19000} if nomt else set()
    if nomt: assert len(MT) >= 1, 'no mitochondrial contig'
    d = f'{J}/run/{tag}'; T = gtf(ref); L = Loci(T)
    tr = [l.rstrip('\n').split('\t') for l in list(open(d + '/truth.tsv'))[1:]]; allr = sum(int(x[3]) for x in tr); tr = [x for x in tr if T[x[0]][0] not in MT]; N = sum(int(x[3]) for x in tr); gt = collections.Counter(); tt = {}; iso = collections.Counter()
    for t, g, k, n, *_ in tr:
        gt[g] += int(n) / N * 1e6; iso[g] += 1
        if k != 'mono': tt[k] = int(n) / N * 1e6
    nr = {l.split('\t')[0]: (int(l.split('\t')[1]), int(l.split('\t')[2])) for l in open(d + '/near.tsv')}; sim = {g for g, (a, b) in nr.items() if 2 * b >= a}
    genes = sorted(gt); t = np.array([gt[g] for g in genes]); keys = sorted(tt); u = np.array([tt[k] for k in keys]); out = dict(tag=tag, reads=N, mito_share=1 - N / allr, mito=sorted(MT), loci=len(genes), spliced=len(keys), similar=sum(g in sim for g in genes), settings={}); cols = {}
    masks = dict(similar=np.array([g in sim for g in genes]), unique=np.array([g not in sim for g in genes]), iso1=np.array([iso[g] == 1 for g in genes]), iso2_4=np.array([2 <= iso[g] <= 4 for g in genes]), iso5=np.array([iso[g] >= 5 for g in genes]))
    for a, b, n in ((1, 2, 'r1_2'), (3, 10, 'r3_10'), (11, 100, 'r11_100'), (101, 10**9, 'r101')): c = np.rint(t * N / 1e6); masks[n] = (c >= a) & (c <= b)
    for s, tools in SET.items():
        for name, p, how in tools:
            if not os.path.exists(f'{d}/{p}'): print(tag, s, name, 'MISSING'); continue
            M, miss, nm = models(d, p, how); M = [m for m in M if m[0] not in MT]; z = sum(m[3] for m in M); M = [(c, st, e, x / z * 1e6) for c, st, e, x in M]; eg = collections.Counter(); et = collections.Counter(); off = 0.0
            for c, st, e, x in M:
                g = L.at(c, st, e)
                if g is None: off += x
                else: eg[g] += x
                ch = chain(e)
                if ch: et[key(c, st, ch)] += x
            e = np.array([eg[g] for g in genes]); v = np.array([et[k] for k in keys]); un = sum(x for g, x in eg.items() if g not in gt)
            r = dict(models=nm, without_abundance=miss, locus=measures(t, e, 500, t * N / 1e6 >= 20), transcript=measures(u, v, 200, u * N / 1e6 >= 20), misplaced=float((np.abs(e - t).sum() + un + off) / 2e6), on_unexpressed=un / 1e6, on_no_locus=off / 1e6, chains_reported=len(et), chains_true=sum(k in tt and x > 0 for k, x in et.items()))
            r['by'] = {k: dict(measures(t[m], e[m] / r['locus']['scale']), sum_true=float(t[m].sum()), sum_est=float(e[m].sum())) for k, m in masks.items() if m.sum() >= 20}
            out['settings'].setdefault(s, {})[name] = r; cols[f'{name}.{s}'] = e
            print(tag, 'nomt' if nomt else 'all', s, name, nm, 'no abundance', miss, '| loci q', r['locus']['quantified'], 'of', len(t), 'w20', r['locus']['within20'], 'rel', r['locus']['within20rel'], 'x%.2f' % r['locus']['scale'], 'SCC %.3f MRD %.3f' % (r['locus']['SCC'], r['locus']['MRD']), 'misplaced %.4f' % r['misplaced'], '| tx q', r['transcript']['quantified'], 'of', len(u), 'w20', r['transcript']['within20'], 'rel', r['transcript']['within20rel'], 'SCC %.3f' % r['transcript']['SCC'], flush=True)
    os.makedirs(J + '/out', exist_ok=True); sfx = '.nomt' if nomt else ''; json.dump(out, open(f'{J}/out/{tag}{sfx}.json', 'w'))
    with open(f'{J}/out/{tag}{sfx}.loci.tsv', 'w') as w:
        w.write('\t'.join(['gene', 'similar', 'isoforms', 'true'] + list(cols)) + '\n')
        for i, g in enumerate(genes): w.write('\t'.join([g, str(int(g in sim)), str(iso[g]), f'{t[i]:.2f}'] + [f'{cols[k][i]:.2f}' for k in cols]) + '\n')

def selftest():
    T = {'a': ['c', '+', 'A', [(0, 100), (200, 300)]], 'b': ['c', '+', 'B', [(1000, 1100), (1200, 1300)]], 'm': ['c', '-', 'M', [(0, 300)]]}; L = Loci(T)
    assert L.at('c', '+', [(50, 100), (200, 250)]) == 'A' and L.at('c', '-', [(10, 90)]) == 'M' and L.at('c', '+', [(1010, 1050)]) == 'B' and L.at('c', '+', [(5000, 5100)]) is None and L.at('c', '.', [(1010, 1050)]) == 'B'
    assert L.at('c', '+', [(0, 100), (200, 300), (1000, 1100)]) == 'A' and L.at('c', '-', [(1010, 1050)]) is None      # a read-through model goes to one locus; the other strand is no locus
    m = measures(np.array([100., 100, 100, 100]), np.array([110., 0, 190, 300])); assert (m['quantified'], m['within20'], m['within2x']) == (3, 1, 2) and abs(m['MRD'] - .95) < 1e-9
    print('score selftest ok')
if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '--selftest': selftest()
    elif a[0] == 'near': near(a[1])
    elif a[0] == 'sim': sim_(a[1], 'nomt' in a)

#!/usr/bin/env python3
"""Families compared between samples (register 2588), on loci, families and read-only sequences defined ONCE on the pooled reads.

    rustle_pipeline.sh all --bam a.bam,b.bam,... --samples a,b,... --fasta G --out PREFIX      the pooled run
    rustle_pipeline.sh placed --bam PREFIX.pooled.bam --fasta G --out PREFIX                   optional: sequences the genome lacks
    RUSTLE_COPIES_CLUSTERS=1 rustle_pipeline.sh copies --bam PREFIX.pooled.bam --fasta G --out PREFIX
    family_compare.py PREFIX design.tsv OUT_DIR [--contrast B:A] [--bin DIR] [--threads N]
    family_compare.py --selftest

design.tsv = the one of tools/diff_usage.py, with the BAM: `sample condition bam [covariate ...]` (say `donor`). Numbers enter as
numbers. Every sample's BAM is counted on the pooled loci by the rule of tools/family_expression.py (each read once).
OUT_DIR/counts.tsv   family_id level unit loci, one column of reads per sample; level = family / group / read_only (PLACED_i: reads
                     carry it, the genome lacks it: a copy OR an allele). `unresolved` reads are in the family row only
OUT_DIR/family.tsv   per family: log2 fold change of reads per million (B over A), p, FDR. log2 CPM on condition + covariates,
                     variance shrunk as in limma. Tested: >= 10 reads in >= 2 samples. call = FDR <= 0.05 and |log2| >= 1
OUT_DIR/shares.tsv   per group / read-only sequence: its share of the family, B against A (the fit of tools/usage_test.py; covariates
                     do not enter). Tested: >= 5 reads in >= 2 samples, family >= 10 resolved reads in every sample.
                     call = FDR <= 0.05 and |difference| >= 0.1. `seen_in` = samples with a read of it
A read-only sequence seen in one person alone is a difference of genotype, not of expression: read `seen_in` before `call`."""
import sys, os, argparse, collections, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import family_expression as X, usage_test as U, diff_usage as D

def die(m): sys.exit('family_compare: ' + m)

def design_matrix(samples, B, covn, cov):
    """intercept, condition (1 = B), covariates: numbers as numbers, anything else one column per further category"""
    cols = [np.ones(len(samples)), np.array([float(s in B) for s in samples])]
    for i, _ in enumerate(covn):
        v = [cov[s][i] for s in samples]
        try: cols.append(np.array([float(x) for x in v]))
        except ValueError: cols += [np.array([float(x == k) for x in v]) for k in sorted(set(v))[1:]]
    M = np.column_stack(cols)
    if np.linalg.matrix_rank(M) < M.shape[1]: die('the covariates and the condition cannot be told apart in this design')
    if len(samples) <= M.shape[1]: die(f'{len(samples)} samples leave no degree of freedom for {M.shape[1]} terms: replicates are needed')
    return M

def moderated(x, total, M):
    """-> log2 fold (column 1 of M), p: least squares on log2 CPM, variances squeezed to a common prior (limma)"""
    y = np.log2((x + 0.5) / (total + 1) * 1e6); inv = np.linalg.inv(M.T @ M); b = y @ M @ inv
    df = M.shape[0] - M.shape[1]; post, df0 = U.squeeze_var(((y - b @ M.T) ** 2).sum(1) / df, df)
    return b[:, 1], 2 * stats.t.sf(np.abs(b[:, 1]) / np.sqrt(post * inv[1, 1]), df + df0)

def count_sample(job):
    s, bam, prefix, out, bins, threads, placed = job; p = f'{out}/samples/{s}'
    def run(log, *cmd):
        with open(log, 'w') as f:
            if subprocess.run(list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT).returncode: raise RuntimeError(f'{s}: {os.path.basename(cmd[0])} failed (see {log})')
    tab = bam + '.as_table.tsv'
    if not os.path.exists(tab) or os.path.getmtime(tab) < os.path.getmtime(bam):
        tab = p + '.as_table.tsv'; run(p + '.as_table.log', f'{bins}/as_table', '--bam', bam, '--out', tab)
    run(p + '.ties.log', f'{bins}/bam_tables', 'tie-table', prefix + '.multicopy.gtf', bam, tab, p + '.copies.ties.tsv.gz', '--threads', threads)
    run(p + '.read_class.log', f'{bins}/bam_tables', 'read-class', prefix + '.copies.gtf', bam, p + '.copies.ties.tsv.gz', p + '.copies', '--threads', threads)
    *data, _, near = X.load(p, prefix + '.copies.cluster_loci.tsv', prefix + '.copies.copies.tsv', placed, prefix + '.multicopy.gtf', bam)
    return X.count(*data) + (near,)

def compare(units, x, total, M, A, B, out, samples):
    """units [(family, level, unit, loci)], x reads (units x samples) -> family.tsv, shares.tsv; the two numbers of calls and of units tested"""
    n = []
    fam = np.array([u[1] == 'family' for u in units]); ok = np.flatnonzero(fam & ((x >= 10).sum(1) >= 2))
    with open(out + '/family.tsv', 'w') as w:
        w.write('family_id\tlog2_fold\tpval\tFDR\tcall\n'); c = 0
        if len(ok) > 1:
            f, p = moderated(x[ok], total, M); q = U.bh(p)
            for j in np.argsort(p, kind='stable'):
                k = q[j] <= 0.05 and abs(f[j]) >= 1; c += k
                w.write(f"{units[ok[j]][0]}\t{f[j]:.4f}\t{p[j]:.4g}\t{q[j]:.4g}\t{'yes' if k else 'no'}\n")
    n += [c, len(ok)]
    ok = np.flatnonzero(~fam & ((x >= 5).sum(1) >= 2)); fs = [units[i][0] for i in ok]
    if len(ok):     # families with two units or more, and enough resolved reads in every sample
        gi, tot = U.gene_sums(fs, x[ok]); ok = ok[((np.bincount(gi) >= 2) & (tot.min(1) >= 10))[gi]]; fs = [units[i][0] for i in ok]
    with open(out + '/shares.tsv', 'w') as w:
        w.write('family_id\tlevel\tunit\tloci\tshare_A\tshare_B\tshare_difference\tpval\tFDR\tcall\tseen_in\n'); c = 0
        if len(ok) > 1:
            gi, tot = U.gene_sums(fs, x[ok]); _, _, _, _, p, d = U.fit(x[ok], gi, tot, A, B); q = U.bh(p); sh = x[ok] / tot[gi]
            for j in np.argsort(p, kind='stable'):
                k = q[j] <= 0.05 and abs(d[j]) >= 0.1; c += k; u = units[ok[j]]
                w.write(f"{u[0]}\t{u[1]}\t{u[2]}\t{u[3]}\t{sh[j, A].mean():.4f}\t{sh[j, B].mean():.4f}\t{d[j]:.4f}\t{p[j]:.4g}\t{q[j]:.4g}\t{'yes' if k else 'no'}\t"
                        + ','.join(s for s, v in zip(samples, x[ok[j]]) if v) + '\n')
    return n + [c, len(ok)]

def selftest():
    import tempfile
    r = np.random.default_rng(1); S = [f's{i}' for i in range(6)]; A, B = [0, 1, 2], [3, 4, 5]; units, x = [], []
    for f in range(60):
        lam = 200 * np.exp(r.normal(0, .1, 6)); lam[3:] *= 4 if f < 5 else 1; s = np.full(6, .5); s[3:] = .85 if 5 <= f < 10 else .5
        a, b = r.poisson(lam * s), r.poisson(lam * (1 - s))
        units += [(f'F{f}', 'family', '.', '.'), (f'F{f}', 'group', f'F{f}.G1', 'l'), (f'F{f}', 'read_only', f'P{f}', 'l')]; x += [a + b, a, b]
    M = design_matrix(S, {'s3', 's4', 's5'}, ['donor'], {s: ['uvw'[i % 3]] for i, s in enumerate(S)}); assert M.shape == (6, 4)
    with tempfile.TemporaryDirectory() as d:
        compare(units, np.array(x, float), np.full(6, 1e6), M, A, B, d, S)
        got = lambda n: {l.split('\t')[0] for l in open(f'{d}/{n}.tsv') if '\tyes' in l}
        assert got('family') == {f'F{i}' for i in range(5)}, got('family')
        assert got('shares') == {f'F{i}' for i in range(5, 10)}, got('shares')
    print('family_compare: selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('prefix'); a.add_argument('design'); a.add_argument('out'); a.add_argument('--contrast'); a.add_argument('--threads', type=int, default=8)
    a.add_argument('--bin', default=os.environ.get('RUSTLE_BIN') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'target', 'release')); a = a.parse_args()
    P = a.prefix
    for f in ('multicopy.gtf', 'copies.gtf', 'copies.copies.tsv', 'copies.cluster_loci.tsv'):
        if not os.path.exists(f'{P}.{f}'): die(f'missing {P}.{f} (run stage copies on the pooled BAM with RUSTLE_COPIES_CLUSTERS=1)')
    names = [l.split()[0] for l in open(a.design) if l.strip() and l[0] != '#'][1:]
    cond, bam, covn, cov = D.read_design(a.design, names)
    if not bam: die('the design needs the bam column')
    cb, ca = a.contrast.split(':') if a.contrast and a.contrast.count(':') == 1 else (list(cond)[1::-1] if len(cond) == 2 and not a.contrast else die('name the contrast: --contrast B:A'))
    if not {ca, cb} <= set(cond) or ca == cb: die(f'the contrast must name two of the conditions ({", ".join(cond)})')
    S = [s for s in names if s in cond[ca] + cond[cb]]; M = design_matrix(S, cond[cb], covn, cov)      # before the counting: a design that cannot be fitted stops here
    placed = P + '.placed' if os.path.exists(P + '.placed.tsv') and os.path.exists(P + '.placed.reads.tsv.gz') else None
    if placed and os.path.getmtime(placed + '.tsv') < os.path.getmtime(P + '.gtf'): die(f'{placed}.tsv is older than {P}.gtf (another assembly): run placed again')
    os.makedirs(a.out + '/samples', exist_ok=True)
    with ThreadPoolExecutor(min(len(S), 4)) as pool:
        try: res = list(pool.map(count_sample, [(s, bam[s], P, a.out, a.bin, max(1, a.threads // min(len(S), 4)), placed) for s in S]))
        except RuntimeError as e: die(str(e))
    near = res[0][4]; loci = collections.defaultdict(set); fams = set()
    for F, G, L, _, _ in res:
        fams |= set(F)
        for g in set(G) | set(L): loci[g] |= L.get(g, set())
    units, x = [], []
    for f in sorted(fams):
        units.append((f, 'family', '.', '.')); x.append([r[0][f]['reads'] if f in r[0] else 0 for r in res]); i = 0
        gs = {g: [r[1][g]['reads'] if g in r[1] else 0 for r in res] for g in loci if g[0] == f}
        for g in sorted(gs, key=lambda g: (-sum(gs[g]), g[1])):
            new = g[1] in near; i += not new; x.append(gs[g])
            units.append((f, 'read_only', g[1], near[g[1]]) if new else (f, 'group', f'{f}.G{i}', ','.join(sorted(loci[g]))))
    x = np.array(x, float).reshape(len(units), len(S)); total = np.array([r[3] for r in res], float)
    with open(a.out + '/counts.tsv', 'w') as w:
        w.write('family_id\tlevel\tunit\tloci\t' + '\t'.join(S) + '\n')
        w.write('.\ttotal\t.\t.\t' + '\t'.join(f'{v:.0f}' for v in total) + '\n')
        for u, v in zip(units, x): w.write('\t'.join(u) + '\t' + '\t'.join(f'{k:.0f}' for k in v) + '\n')
    n = compare(units, x, total, M, [S.index(s) for s in cond[ca]], [S.index(s) for s in cond[cb]], a.out, S)
    print(f"family_compare: {cb} against {ca}, {len(S)} samples: {n[0]} of {n[1]} families change, {n[2]} of {n[3]} groups / read-only sequences change their share; "
          f"{sum(u[1] == 'read_only' for u in units)} read-only sequences -> {a.out}/")

if __name__ == '__main__': main()

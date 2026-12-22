"""Row 2499: the paper's Challenge 2 measures (Supplementary Data 8 / 9 / 10 / 11), = github HEAD 943d9cc with normalize on and
low_thres 0.5 for the ground-truth measures; checked on the IsoTools submission (v1_paper.py)."""
import numpy as np, pandas as pd
from scipy import stats
from itertools import combinations
import statsmodels.api as sm

def norm(a): a = np.asarray(a, float); return a / a.sum() * 1e6

def truth_scores(t, e, thr=0.5):
    """t, e over the transcripts the method reports that are in the truth (inner join); TPM."""
    t = np.asarray(t, float); e = np.asarray(e, float); k = t >= thr; t, e = norm(t[k]), norm(e[k])
    g, l = np.log2(t + 1), np.log2(e + 1)
    return dict(n=int(k.sum()), SCC=stats.spearmanr(g, l).correlation, MRD=np.median(np.abs(g - l) / g),
                NRMSE=np.sqrt(np.mean((l - g) ** 2)) / np.std(g))

def entropy(a, I=100):
    a = pd.Series(np.asarray(a, float)).dropna(); P = pd.cut(a, I).value_counts(sort=False).values / len(a); P = P[P != 0]
    return -np.mean(np.log(P) * P)

def cm(B, K):
    return np.vstack([((B[:, i] <= K) & (B[:, j] <= K)) | ((B[:, i] > K) & (B[:, j] > K)) for i, j in combinations(range(B.shape[1]), 2)]).mean()

def replicate_scores(A):
    """A: transcripts x replicates of ONE sample (TPM). IM, ACVC, CM, ACC, RE as in Supplementary Data 8."""
    A0 = np.asarray(A, float); A = A0[A0.mean(1) >= 1]; L = np.log2(A + 1)   # low_thres 1 on the mean: reproduces IsoTools IM / CM (V1)
    mu = L.mean(1); m = mu.copy(); m[m == 0] = 1; cv = L.std(1) / m
    z = sm.nonparametric.lowess(cv, mu, return_sorted=True, delta=0.01 * (mu.max() - mu.min()))   # shortcut: delta speeds lowess (n ~ 60k); IsoTools ACVC still within 0.002
    z = z[(z[:, 0] >= 0) & (z[:, 0] <= 10)]
    Ks = [i * 0.1 for i in range(100)]
    return dict(n=len(A), IM=np.sqrt(np.mean(cv ** 2)), ACVC=np.trapz(z[:, 1], z[:, 0]), CM=cm(A, 1),
                ACC=np.trapz([cm(L, K) for K in Ks], Ks), RE=np.mean([entropy(A[:, i]) for i in range(A.shape[1])]))

def mixing_scores(mix, h1, de, a=0.54):
    """Cell mixing (ratio undisclosed): per replicate i, expected = a * H1_i + (1 - a) * DE_i, observed = mix_i; truth >= 1, both renormalised,
    log2 measures, mean over the 3 replicates. This form and a = 0.54 reproduce IsoTools' published row within 0.011 (a 0.50-0.58 all within 0.012)."""
    rs = [truth_scores(a * h1[:, i] + (1 - a) * de[:, i], mix[:, i], thr=1) for i in range(mix.shape[1])]
    return {k: float(np.mean([r[k] for r in rs])) for k in rs[0]}

if __name__ == '__main__':
    t = np.array([1., 2, 4, 8, 16]); r = truth_scores(t, t); assert abs(r['SCC'] - 1) < 1e-9 and r['MRD'] == 0 and r['NRMSE'] == 0
    A = np.tile(np.array([[0.], [5], [50]]), (1, 3)); r = replicate_scores(A); assert r['IM'] < 1e-12 and r['CM'] == 1, r
    print('selftest ok')

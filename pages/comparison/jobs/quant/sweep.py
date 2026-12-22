"""sweep.py: draw() of r2600_ms_error_sweep/sweep.py, the one function sim.py uses (copied unchanged)"""
import numpy as np
def draw(seq, rate, seed):
    """one read; the molecule and the error positions depend on the seed only, so a lower rate's errors are a subset"""
    r = np.random.default_rng(seed); n = len(seq); a = 0
    if r.random() >= 0.7 and n > 500: a = int(r.integers(0, n - 499))
    i, j = (int(x) for x in r.integers(0, 21, 2))
    s = seq[a + i:n - j] if n - a > 180 else seq[a:]
    u, k, b = r.random(len(s)), r.random(len(s)), r.integers(0, 4, len(s)); o, p = [], 0
    for x in np.flatnonzero(u < rate):
        o.append(s[p:x]); p = x + 1
        if k[x] < 0.4: o.append([y for y in 'ACGT' if y != s[x]][b[x] % 3])
        elif k[x] < 0.7: o.append(s[x] + 'ACGT'[b[x]])
    return ''.join(o) + s[p:]

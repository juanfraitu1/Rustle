"""Typical error of the spike-ins in each LRGASP library, the measure of the Quantification tab (same as wtc.py `off`): per replicate one scale factor per tool
(median amount / truth over the spike-ins it finds), then the median of |amount - truth| / truth over them; mean of the three replicates. `common` = only the
spike-ins that all four tools of that mode find in that replicate. -> quant.spike_error.json. Stops when the share found differs from quant.B.json."""
import json, numpy as np, pandas as pd, quant_score as score
truth = pd.read_csv(score.DATA + '/figdata/Challenge2_Figures_Data/SIRV-set4_data/raw_data/IsoTools_WTC11_cDNA_PacBio.tsv', sep='\t').set_index('ID').truth.astype(float); assert len(truth) == 176   # as spike_score.py
def off(t, e): k = np.median(e / t); return float(np.median(np.abs(e / k - t) / t))
B = json.load(open(score.OUT + '/quant.B.json'))['pet']; out = {}
size = {'SIRV': 69, 'Long SIRV': 15, 'ERCC': 92}
for s, p in score.S.items():
    X = {lab: [score.keyed(f'{p}{r}', arm)[0].reindex(truth.index).fillna(0) for r in (1, 2, 3)] for arm, lab in score.ARMS}
    for g in ('', ', guided'):
        L = [l for l in X if l.endswith(', guided') == bool(g)]; com = [np.all([X[l][r].values > 0 for l in L], 0) for r in range(3)]
        for l in L:
            f = [x.values > 0 for x in X[l]]; n = np.mean([v.sum() for v in f]); assert abs(n - sum(size[k] * v for k, v in B[l][s].items())) < 1e-6, (l, s, n)
            out.setdefault(l, {})[s] = dict(found=float(n), off=float(np.mean([off(truth.values[m], x.values[m]) for x, m in zip(X[l], f)])),
                                            common=float(np.mean([off(truth.values[m], x.values[m]) for x, m in zip(X[l], com)])), n_common=float(np.mean([m.sum() for m in com])))
json.dump(out, open(score.OUT + '/quant.spike_error.json', 'w'), indent=1)
for l, d in out.items(): print(l, {s: {k: round(v, 3) for k, v in x.items()} for s, x in d.items()})

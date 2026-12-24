"""Amount of the 176 spike-ins against the amount put in (truth column of the consortium's Challenge 2 figure data) -> quant.spikes.json.
Both sides scaled to 1e6 over the spike-ins scored, log2(x + 1), a spike-in without an estimate = 0; per sample, mean of the three replicates.
`common` = only the spike-ins every arm of that mode estimates in that sample: a gap that closes there is assembly, not quantification."""
import json, os, numpy as np, pandas as pd, scipy.stats as st, quant_score as score
truth = pd.read_csv(score.DATA + '/figdata/Challenge2_Figures_Data/SIRV-set4_data/raw_data/IsoTools_WTC11_cDNA_PacBio.tsv', sep='\t').set_index('ID').truth.astype(float); assert len(truth) == 176
def m(est, ids):
    t, e = truth.reindex(ids).values, est.reindex(ids).fillna(0).values; t, e = t / t.sum() * 1e6, e / e.sum() * 1e6; g, l = np.log2(t + 1), np.log2(e + 1)
    return dict(n=len(ids), SCC=float(st.spearmanr(g, l).correlation), MRD=float(np.median(np.abs(g - l) / g)), NRMSE=float(np.sqrt(np.mean((l - g) ** 2)) / np.std(g)))
est = {'each': {}, 'pooled': {}}
for arm, lab in score.ARMS:
    each = {s: pd.DataFrame({r: score.keyed(f'{p}{r}', arm)[0] for r in (1, 2, 3)}).fillna(0).mean(axis=1) for s, p in score.S.items()}
    score.keyed('pooled', arm); km = score.keyed.keymap
    c = pd.read_csv(f"{score.folder('pooled', arm)}/{arm}.counts.tsv", sep='\t').set_index('transcript_id').drop(columns='gene_id'); c = c / c.sum() * 1e6
    c = c[c.index.isin(km)]; c = c.groupby(c.index.map(km)).sum()
    for s, p in score.S.items(): est['each'].setdefault(s, {})[lab] = each[s]; est['pooled'].setdefault(s, {})[lab] = c[[f'{p}{i}' for i in (1, 2, 3)]].mean(axis=1)
out = {}
for mode, d in est.items():
    for s, e in d.items():
        common = [i for i in truth.index if all(x.get(i, 0) > 0 for x in e.values())]
        for lab, x in e.items(): out.setdefault(mode, {}).setdefault(lab, {})[s] = {'found': int((x.reindex(truth.index).fillna(0) > 0).sum()), 'all': m(x, truth.index), 'common': m(x, common)}
json.dump(out, open(score.OUT + '/quant.spikes.json', 'w'), indent=1)
for mode in out:
    for lab, v in out[mode].items(): print(mode, lab, *(f"{s}: found {x['found']} SCC {x['all']['SCC']:.3f} | {x['common']['n']} common {x['common']['SCC']:.3f}" for s, x in v.items()), sep='; ')

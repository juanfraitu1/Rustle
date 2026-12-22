"""Row 2499 amendment 4: the pooled multi-sample arm. counts.tsv (per-replicate reads, em-ends) -> TPM per replicate -> keys
(FSM reference id / intron chain, as score.py) -> replicate, cell-mixing and PET measures. -> quant.pooled.json"""
import json, numpy as np, pandas as pd, qp, quant_score as score
DATA, RUN, OUT = score.DATA, score.RUN, score.OUT
S = {'WTC11': 'wtc', 'H1-mix': 'mix', 'H1-hESC': 'h1_', 'H1-DE': 'de'}
res = {'replicates': {}, 'mixing': {}, 'pet': {}}
sirv = open(f'{DATA}/qref/sirv_ids.txt').read().split(); ercc = open(f'{DATA}/qref/ercc_ids.txt').read().split()
for arm, lab in score.ARMS if hasattr(score, 'ARMS') else (('u', 'Rustle'), ('g', 'Rustle, guided')):
    score.keyed('pooled', arm); km = score.keyed.keymap
    c = pd.read_csv(f'{RUN}/run/pooled/{arm}.counts.tsv', sep='\t').set_index('transcript_id').drop(columns='gene_id')
    c = c / c.sum() * 1e6                                   # TPM per replicate (count-based, as Rustle's own TPM)
    c = c[c.index.isin(km)]; c = c.groupby(c.index.map(km)).sum()
    M = {}
    for s, p in S.items():
        M[s] = c[[f'{p}{i}' for i in (1, 2, 3)]]
        res['replicates'].setdefault(lab, {})[s] = score.f(qp.replicate_scores(M[s].values))
        on = lambda col, ids: float(np.mean([M[s][col].get(i, 0) > 0 for i in ids]))
        cols = M[s].columns
        res['pet'].setdefault(lab, {})[s] = {'SIRV': float(np.mean([on(x, [i for i in sirv if not score.LONG.fullmatch(i)]) for x in cols])),
            'Long SIRV': float(np.mean([on(x, [i for i in sirv if score.LONG.fullmatch(i)]) for x in cols])), 'ERCC': float(np.mean([on(x, ercc) for x in cols]))}
    res['mixing'][lab] = {f'a={a}': score.f(qp.mixing_scores(M['H1-mix'].values, M['H1-hESC'].values, M['H1-DE'].values, a)) for a in (0.5, 0.54, 0.58)}
json.dump(res, open(OUT + '/quant.pooled.json', 'w'), indent=1); print(json.dumps(res, indent=1))

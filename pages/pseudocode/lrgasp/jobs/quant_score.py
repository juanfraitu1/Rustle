"""Row 2499: the per-transcript amounts of the four tools scored with qp.py (the paper's Challenge 2 measures). -> quant.B.json
Keys: FSM reference id (SQANTI3 associated_transcript); real data also the intron chain of non-FSM spliced models."""
import re, json, os, collections, numpy as np, pandas as pd, qp, c1score
DATA = os.environ['LRGASP_DATA']; RUN = os.environ['LRGASP_RUN']; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
LONG = re.compile(r'SIRV\d{1,2}00\d')

# amount of a model = the tool's own, scaled to 1e6 per sample: Rustle's TPM (counted from the BAM; its `reads` are whole-chain reads only,
# far too low on abundant single-exon models), for the others what tools_norm.py wrote as reads

ARMS = c1score.ARMS; S = {'WTC11': 'wtc', 'H1-mix': 'mix', 'H1-hESC': 'h1_', 'H1-DE': 'de'}
def folder(run, arm): return f'{RUN}/tools/{run}' if '_' in arm else f'{RUN}/run/{run}'
def keyed(run, arm, chains=True):
    gtf = f'{folder(run, arm)}/{arm}.norm.gtf' if '_' in arm else f'{RUN}/run/{run}/{arm}/x.' + ('final' if arm == 'u' else 'guided') + '.gtf'
    tpm, ex, bad = {}, collections.OrderedDict(), set()
    for l in open(gtf):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        k = (f[0], re.search(r'transcript_id "([^"]*)"', f[8])[1])
        if f[2] == 'transcript':
            m = re.search(r'TPM "([^"]*)"', f[8]) or re.search(r'reads "([^"]*)"', f[8]); tpm[k] = float(m[1]) if m else 0.0
        elif f[2] == 'exon':
            if f[6] not in '+-' or int(f[4]) < int(f[3]): bad.add(k)
            ex.setdefault(k, [f[6], []])[1].append((int(f[3]), int(f[4])))
    tot = sum(tpm.values()); tpm = {k: v / tot * 1e6 for k, v in tpm.items()}
    ids = [k for k in ex if k not in bad]; name = {f't{i + 1}': k for i, k in enumerate(ids)}   # the numbering of rustle chain-eval prep
    cl = pd.read_csv(f'{folder(run, arm)}/sq_{arm}/x_classification.txt', sep='\t', usecols=['isoform', 'chrom', 'structural_category', 'associated_transcript'])
    assert len(cl) == len(ids), (run, arm, len(cl), len(ids))
    out = collections.Counter(); n_fsm = 0; keymap = {}
    for i, c, cat, a in cl.itertuples(index=False):
        k = name[i]; assert k[0] == c
        if cat == 'full-splice_match': key = a; n_fsm += 1
        elif chains:
            s, e = ex[k]; e = sorted(e)
            key = f'{c}:{s}:' + ','.join(f'{e[j][1]}-{e[j + 1][0]}' for j in range(len(e) - 1)) if len(e) > 1 else None
        else: key = None
        if key is not None: out[key] += tpm[k]; keymap[k[1]] = key
    keyed.keymap = keymap
    return pd.Series(out, dtype=float), len(ids), n_fsm

def truth(sp):
    t = pd.read_csv(f'{DATA}/x/' + ('hs_GENCODE38' if sp == 'human' else 'mm_M27') + '.basic_annotation.counts.tsv', sep='\t')
    t.columns = ['id', 'counts', 'tpm']; return t.set_index('id').tpm

def f(d): return {k: float(v) for k, v in d.items()}
def main():
  res = {'sim': {}, 'replicates': {}, 'mixing': {}, 'pet': {}}
  for run, sp in (('hsim', 'human'), ('msim', 'mouse')):
      t = truth(sp)
      for arm, lab in ARMS:
          e, n, nf = keyed(run, arm, chains=False); j = pd.DataFrame({'e': e}).join(t.rename('t'), how='inner')
          r = f(qp.truth_scores(j.t, j.e)); a = t[t >= .5].to_frame('t').join(e.rename('e')).fillna(0)
          r['all_truth'] = f(qp.truth_scores(a.t, a.e)); r['models'] = n; r['fsm'] = nf; r['truth_expressed'] = int((t >= .5).sum())
          res['sim'].setdefault(sp, {})[lab] = r
  sirv = open(f'{DATA}/qref/sirv_ids.txt').read().split(); ercc = open(f'{DATA}/qref/ercc_ids.txt').read().split()
  for arm, lab in ARMS:
      M = {}
      for s, p in S.items():
          runs = [f'{p}{i}' for i in (1, 2, 3)]
          cols = {r: keyed(r, arm)[0] for r in runs}; M[s] = pd.DataFrame(cols).fillna(0)
          res['replicates'].setdefault(lab, {})[s] = f(qp.replicate_scores(M[s].values))
          on = lambda c, ids: float(np.mean([c.get(i, 0) > 0 for i in ids]))
          res['pet'].setdefault(lab, {})[s] = {'SIRV': np.mean([on(cols[r], [i for i in sirv if not LONG.fullmatch(i)]) for r in runs]),
                                               'Long SIRV': np.mean([on(cols[r], [i for i in sirv if LONG.fullmatch(i)]) for r in runs]),
                                               'ERCC': np.mean([on(cols[r], ercc) for r in runs])}
      if all(s in M for s in ('H1-mix', 'H1-hESC', 'H1-DE')):
          ids = M['H1-mix'].index.union(M['H1-hESC'].index).union(M['H1-DE'].index)
          X = {s: M[s].reindex(ids).fillna(0).values for s in ('H1-mix', 'H1-hESC', 'H1-DE')}
          res['mixing'][lab] = {f'a={a}': f(qp.mixing_scores(X['H1-mix'], X['H1-hESC'], X['H1-DE'], a)) for a in (0.5, 0.54, 0.58)}
  res['pet'] = {k: {s: f(v) for s, v in d.items()} for k, d in res['pet'].items()}
  json.dump(res, open(OUT + '/quant.B.json', 'w'), indent=1); print(json.dumps(res, indent=1))

if __name__ == '__main__':
  main()

#!/usr/bin/env python3
"""2_tables.py RUNS OUT_DIR : tables/step.json from RUNS/SAMPLE/{effect.json,ledger.tsv} (1_score.sbatch)."""
import csv, json, os, sys
RUNS, OUT = sys.argv[1:]
BINS = ((0, 0), (1, 2), (3, 4), (5, 9), (10, 19), (20, 10 ** 9)); ARMS = ('off', 'on', 'FLAIR', 'IsoQuant', 'StringTie')
S = {}
for n in sorted(os.listdir(RUNS)):
    if not os.path.isfile(f'{RUNS}/{n}/ledger.tsv'): continue
    R = list(csv.DictReader(open(f'{RUNS}/{n}/ledger.tsv'), delimiter='\t')); R = [r for r in R if int(r['exons']) > 1]   # spliced genes only
    S[n] = dict(effect=json.load(open(f'{RUNS}/{n}/effect.json')),
                bins=[dict(genes=len(q), **{a: sum(r[a][0] in 'Fc' for r in q) for a in ARMS}) for a0, b0 in BINS for q in [[r for r in R if a0 <= int(r['full']) <= b0]]])
    assert not any(r['off'][0] in 'Fc' and r['on'][0] not in 'Fc' for r in R), 'the step lost a gene'
assert len(S) == 12, len(S)
json.dump(S, open(f'{OUT}/step.json', 'w'), indent=0)

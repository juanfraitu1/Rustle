"""Row 2504 step 0: row 2413 collect.py, Rustle rows from the frac01 runs (isoform fraction 0.01, snap/COMMIT) -> results_c1.json"""
#!/usr/bin/env python3
"""Row 2413: every cDNA-PacBio pipeline of LRGASP Challenge 1 (published per-transcript tables), the Challenge 3 entries on mouse ES and Rustle's arms,
all through score.py -> results.json. Also checks the port against the published summary tables (spike-ins, simulation)."""
import csv, glob, gzip, json, os, sys
import os; DATA = os.environ['LRGASP_DATA']; RUN = os.environ['LRGASP_RUN']; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import c1score as score
J = DATA; J2 = RUN; E = J + '/eval/'; F = J + '/fig/Challenge1_Figures_Data/'
TOOLS = [  # name, data (LO = long reads only, LS = long + short), uses the annotation, folder, codes in the figure data: WTC11 / ES, simulation
    ('Bambu', 'LO', True, 'Bambu_challenge1_evaluation/Bambu_cDNA_PacBio_LRGASP_submission', 'pipeline4', 'pipeline2'),
    ('FLAIR', 'LO', True, 'Brooks_challenge1_evaluation/Brooks_Lab_cDNA_Pacbio_LRGASP_submission', 'pipeline9', 'pipeline5'),
    ('FLAIR + short', 'LS', True, 'Brooks_challenge1_evaluation/Brooks_Lab_cDNA_Pacbio_LS_LRGASP_submission', 'pipeline10', 'pipeline6'),
    ('IsoQuant', 'LO', True, 'SPBU_challenge1_evaluation/SPBU_cDNA_PacBio_LRGASP_submission', 'pipeline31', 'pipeline15'),
    ('IsoTools', 'LO', True, 'IsoTools_challenge1_evaluation/IsoTools_cDNA_PacBio_LRGASP_submission', 'pipeline19', 'pipeline9'),
    ('Mandalorion', 'LO', True, 'Mandalorion_challenge1_evaluation/Mandalorion_cDNA_PacBio_LRGASP_submission', 'pipeline20', 'pipeline11'),
    ('TALON', 'LO', True, 'TALON_LAPA_challenge1_evaluation/TALON_LAPA_cDNA_PacBio_LRGASP_submission', 'pipeline41', 'pipeline19'),
    ('TALON + short', 'LS', True, 'TALON_LAPA_challenge1_evaluation/TALON_LAPA_cDNA_PacBio_LS_LRGASP_submission', 'pipeline42', 'pipeline20'),
    ('LyRic', 'LO', False, 'CRG_challenge1_evaluation/CRG_cDNA_PacBio_LRGASP_submission', 'pipeline16', 'pipeline8'),
    ('Iso_IB', 'LO', True, 'NIEHS_challenge1_evaluation/NIEHS_IB_LRGASP_submission', 'pipeline23', 'pipeline12'),
    ('Spectra', 'LO', True, 'Spectra_challenge1_evaluation/Spectra_cDNA_PacBio_LRGASP_submission', 'pipeline34', 'pipeline16')]
C3 = [('Bambu, no annotation', 'LO', 'Bambu_challenge3_evaluation/Bambu_cDNA_PacBio_LRGASP_submission'), ('StringTie2 + IsoQuant, no annotation', 'LO', 'SPBU_challenge3_evaluation/SPBU_cDNA_PacBio_LRGASP_submission'),
      ('rnaSPAdes, long + short', 'LS', 'SPBU_challenge3_evaluation/SPBU_cDNA_PacBio-LS_LRGASP_submission')]
RUSTLE = [('Rustle', 'u', False), ('Rustle, guided', 'g', True)]
def sample_dir(folder, s):
    ds = [d for d in glob.glob(E + folder + '/*/') if ('sim' in d.split('/')[-2].lower()) == s.endswith('sim')]
    key = {'wtc': 'wtc11', 'es': 'es', 'hsim': 'human', 'msim': 'mouse'}[s]
    hit = [d for d in ds if key in d.split('/')[-2].lower().replace('h1_mix', '').replace('h1mix', '').replace('simulated', '').replace('simulation', '').replace('humansim', 'human').replace('mousesim', 'mouse').replace('human_wtc11', 'wtc11').replace('mouse_es', 'es').replace('spectra', '')
           or (s == 'hsim' and 'human' in d.split('/')[-2].lower()) or (s == 'msim' and 'mouse' in d.split('/')[-2].lower())]
    hit = [d for d in hit if 'h1' not in d.split('/')[-2].lower()]
    assert len(hit) == 1, (folder, s, hit, ds); return hit[0]
def sim_truth(sp):
    pre = {'hsim': 'hs_GENCODE38', 'msim': 'mm_M27'}[sp]; tpm = {}
    for l in gzip.open(f'{J}/sim/{pre}.basic_annotation.counts.tsv.gz', 'rt'):
        f = l.split('\t')
        if l[0] != '#': tpm[f[0]] = float(f[2])
    return tpm, [l.strip() for l in gzip.open(f'{J}/sim/{pre}.basic_annotation.novel_isoforms.tsv.gz', 'rt') if l.strip()]
def published(path):
    rows = list(csv.reader(open(path))); h = rows[0]; assert len(h) == len(rows[1]) - 1
    return {p: {r[0]: r[i + 1] for r in rows[1:]} for i, p in enumerate(h)}
def close(a, b): return b in ('NaN', 'NA', '') or a is None or abs(a - float(b)) <= 0.011
out = {'wtc': {}, 'es': {}, 'hsim': {}, 'msim': {}}; meta = {}; bad = []; checks = 0
for s in ('wtc', 'es'):
    pub = {k: published(F + f"{'WTC11' if s == 'wtc' else 'ES'}_results/{'WTC11' if s == 'wtc' else 'ES'}.{k}SIRVS_metrics.csv") for k in ('spliced', 'unspliced')}
    for name, data, ann, folder, code, _ in TOOLS:
        rows = score.load(sample_dir(folder, s) + 'models_classification.txt'); m = {'classes': score.classes(rows), 'spikes': score.spikes(rows)}; out[s][name] = m; meta[name] = {'data': data, 'annotation': ann, 'entry': 'Challenge 1'}
        for k, kk in (('spliced', 'spliced'), ('unspliced', 'long')):
            for a, b in (('sensitivity', 'Sensitivity'), ('precision', 'Precision'), ('redundancy', 'Redundancy')):
                checks += 1
                if not close(m['spikes'][kk][a], pub[k][code][b]): bad.append((s, name, k, a, m['spikes'][kk][a], pub[k][code][b]))
for name, data, folder in C3:
    rows = score.load(E + folder + '/mouse_ES/models_classification.challenge1.txt'); out['es'][name] = {'classes': score.classes(rows), 'spikes': score.spikes(rows)}; meta[name] = {'data': data, 'annotation': False, 'entry': 'Challenge 3'}
for s in ('hsim', 'msim'):
    tpm, novel = sim_truth(s); sp = 'human' if s == 'hsim' else 'mouse'
    pk, pn = published(F + f'Simulations/{sp}_simulation_comparison.totsim0_metrics.csv'), published(F + f'Simulations/{sp}_simulation_comparison.novelsim_metrics.csv')
    codes = {r['Tool'] + r['Data_Category']: r['pipelineCode'] for r in csv.DictReader(open(F + f'Simulations/{sp}_simulation.code.txt')) if r['Platform'] == 'PacBio'}
    for name, data, ann, folder, _, code in TOOLS:
        rows = score.load(sample_dir(folder, s) + 'models_classification.txt'); m = score.simulation(rows, tpm, novel); out[s][name] = {'sim': m, 'models': len(rows)}
        if s == 'hsim':
            for a, p in ((m['known']['sensitivity'], pk[code]['Sensitivity']), (m['novel']['sensitivity'], pn[code]['Sensitivity'])):
                checks += 1
                if not close(a, p): bad.append((s, name, a, p))
for name, arm, ann in RUSTLE:
    meta[name] = {'data': 'LO', 'annotation': ann, 'entry': 'this work'}
    for s in out:
        c = f"{J2}/c1/{s}/sq_{arm}{ {'wtc': '_cage', 'es': '_mm10'}.get(s, '2' if arm == 'g' else '') }/x_classification.txt"   # the CAGE file of the published tables (bar V1); guided arm = x.guided.gtf
        if not os.path.exists(c): print('missing', c, file=sys.stderr); continue
        rows = score.load(c)
        if s.endswith('sim'): tpm, novel = sim_truth(s); out[s][name] = {'sim': score.simulation(rows, tpm, novel), 'models': len(rows)}
        else: out[s][name] = {'classes': score.classes(rows), 'spikes': score.spikes(rows)}
json.dump({'meta': meta, 'results': out}, open(OUT + '/results_c1.json', 'w'), indent=1)
print(f'port against the published summary tables: {checks - len(bad)} of {checks} values agree'); [print('  differs', b) for b in bad[:20]]
for s in ('wtc', 'es'):
    print(f'== {s}: tool, models, FSM ISM NIC NNC, RM share of FSM, SRTM share, SNTM share | spliced SIRV sens prec F1 | long sens prec')
    for n, m in out[s].items():
        c, k = m['classes'], m['spikes']; print(f"{n:38s} {c['models']:7d} {c['FSM']:6d} {c['ISM']:6d} {c['NIC']:6d} {c['NNC']:6d}  {c['RM_share_fsm']} {c['SRTM_share']} {c['SNTM_share']} | {k['spliced']['sensitivity']} {k['spliced']['precision']} {k['spliced']['F1']} | {k['long']['sensitivity']} {k['long']['precision']}")
for s in ('hsim', 'msim'):
    print(f'== {s}: tool, models, known sens / precision(all) | novel sens / precision among non-known models')
    for n, m in out[s].items():
        q = m['sim']; print(f"{n:38s} {m['models']:7d} {q['known']['sensitivity']} {q['all']['precision']} | {q['novel']['sensitivity']} {q['novel']['precision_novel']}")

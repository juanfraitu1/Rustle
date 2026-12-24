#!/usr/bin/env python3
"""Challenge 1 measures of Rustle, StringTie, FLAIR and IsoQuant, without and with the annotation -> results_c1.json.
The consortium's per-transcript tables of its cDNA-PacBio submissions are read to check the port against the published summary tables;
the FLAIR and IsoQuant teams' own ones are kept as `submitted`, to compare the recipes of 07_tools with their authors' settings."""
import csv, glob, gzip, json, os, sys
import os; DATA = os.environ['LRGASP_DATA']; RUN = os.environ['LRGASP_RUN']; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import c1score as score
J = DATA; E = J + '/eval/'; F = J + '/fig/Challenge1_Figures_Data/'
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
out = {'wtc': {}, 'es': {}, 'hsim': {}, 'msim': {}}; submitted = {s: {} for s in out}; bad = []; checks = 0
for s in ('wtc', 'es'):
    pub = {k: published(F + f"{'WTC11' if s == 'wtc' else 'ES'}_results/{'WTC11' if s == 'wtc' else 'ES'}.{k}SIRVS_metrics.csv") for k in ('spliced', 'unspliced')}
    for name, data, ann, folder, code, _ in TOOLS:
        rows = score.load(sample_dir(folder, s) + 'models_classification.txt'); m = {'classes': score.classes(rows), 'spikes': score.spikes(rows)}
        if name in ('FLAIR', 'IsoQuant'): submitted[s][name] = m
        for k, kk in (('spliced', 'spliced'), ('unspliced', 'long')):
            for a, b in (('sensitivity', 'Sensitivity'), ('precision', 'Precision'), ('redundancy', 'Redundancy')):
                checks += 1
                if not close(m['spikes'][kk][a], pub[k][code][b]): bad.append((s, name, k, a, m['spikes'][kk][a], pub[k][code][b]))
for s in ('hsim', 'msim'):
    tpm, novel = sim_truth(s); sp = 'human' if s == 'hsim' else 'mouse'
    pk, pn = published(F + f'Simulations/{sp}_simulation_comparison.totsim0_metrics.csv'), published(F + f'Simulations/{sp}_simulation_comparison.novelsim_metrics.csv')
    codes = {r['Tool'] + r['Data_Category']: r['pipelineCode'] for r in csv.DictReader(open(F + f'Simulations/{sp}_simulation.code.txt')) if r['Platform'] == 'PacBio'}
    for name, data, ann, folder, _, code in TOOLS:
        rows = score.load(sample_dir(folder, s) + 'models_classification.txt'); m = score.simulation(rows, tpm, novel)
        if name in ('FLAIR', 'IsoQuant'): submitted[s][name] = {'sim': m, 'models': len(rows)}
        if s == 'hsim':
            for a, p in ((m['known']['sensitivity'], pk[code]['Sensitivity']), (m['novel']['sensitivity'], pn[code]['Sensitivity'])):
                checks += 1
                if not close(a, p): bad.append((s, name, a, p))
for arm, name in score.ARMS:
    for s in out:
        rows = score.load(score.c1_table(RUN, s, arm))
        if s.endswith('sim'): tpm, novel = sim_truth(s); out[s][name] = {'sim': score.simulation(rows, tpm, novel), 'models': len(rows)}
        else: out[s][name] = {'classes': score.classes(rows), 'spikes': score.spikes(rows)}
json.dump({'results': out, 'submitted': submitted}, open(OUT + '/results_c1.json', 'w'), indent=1)
print(f'port against the published summary tables: {checks - len(bad)} of {checks} values agree'); [print('  differs', b) for b in bad[:20]]
for s in ('wtc', 'es'):
    print(f'== {s}: tool, models, FSM ISM NIC NNC, RM share of FSM, SRTM share, SNTM share | spliced SIRV sens prec F1 | long sens prec')
    for n, m in out[s].items():
        c, k = m['classes'], m['spikes']; print(f"{n:38s} {c['models']:7d} {c['FSM']:6d} {c['ISM']:6d} {c['NIC']:6d} {c['NNC']:6d}  {c['RM_share_fsm']} {c['SRTM_share']} {c['SNTM_share']} | {k['spliced']['sensitivity']} {k['spliced']['precision']} {k['spliced']['F1']} | {k['long']['sensitivity']} {k['long']['precision']}")
for s in ('hsim', 'msim'):
    print(f'== {s}: tool, models, known sens / precision(all) | novel sens / precision among non-known models')
    for n, m in out[s].items():
        q = m['sim']; print(f"{n:38s} {m['models']:7d} {q['known']['sensitivity']} {q['all']['precision']} | {q['novel']['sensitivity']} {q['novel']['precision_novel']}")

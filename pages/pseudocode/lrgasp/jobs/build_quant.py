"""Row 2499: the Quantification section of the LRGASP page, from quant.B.json (TPM = reads / sum reads, = the fixed driver),
quant.A.json (TPM as written before the fix), quant.pooled.json (one pooled assembly) and the paper's Supplementary Data 8-11
(cDNA-PacBio rows). -> quant_section.html"""
import json, os, pandas as pd
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables'); SUPP = os.environ['LRGASP_DATA'] + '/supp'
A = json.load(open(T + '/quant.A.json')); B = json.load(open(T + '/quant.B.json'))
P = json.load(open(T + '/quant.pooled.json')) if os.path.exists(T + '/quant.pooled.json') else None
def sup(m, sh):
    d = pd.read_excel(f'{SUPP}/M{m}.xlsx', sheet_name=sh); return d[(d['Library Preparation'] == 'cDNA') & (d['Sequencing Platforms'] == 'PacBio')]
f2 = lambda v: f'{v:.2f}'; f3 = lambda v: f'{v:.3f}'
def table(head, rows):   # rows: (name, cells, is_rustle)
    h = ''.join(f'<th>{x}</th>' for x in head)
    b = ''.join(f'<tr class="{"rustle" if r else "other"}"><th>{n}</th>' + ''.join(f'<td>{c}</td>' for c in cs) + '</tr>' for n, cs, r in rows)
    return f'<div class="scroll"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'
SAMP = ['WTC11', 'H1-mix', 'H1-hESC', 'H1-DE']
# simulation (SD11); Bambu has two entries: both shown
s = sup(14, 'Simulation Metrics'); rows = []
for t, g in s.groupby('Tools', sort=False):
    for j, (_, r) in enumerate(g.groupby('Samples')):
        pass
sim = {}
for _, r in s.iterrows(): sim.setdefault(r.Tools, {}).setdefault(r.Samples, []).append((r.SCC, r.MRD, r.NRMSE))
simrows = []
for t, d in sim.items():
    for k in range(len(d['human'])):
        nm = t if len(d['human']) == 1 else f'{t} (entry {k + 1})'
        h, m = d['human'][k], d['mouse'][k]; simrows.append((h[0], (nm, [f3(h[0]), f3(h[1]), f3(h[2]), f3(m[0]), f3(m[1]), f3(m[2])], False)))
for lab in ('Rustle', 'Rustle, guided'):
    h, m = B['sim']['human'][lab], B['sim']['mouse'][lab]
    simrows.append((h['SCC'], (lab, [f3(h['SCC']), f3(h['MRD']), f3(h['NRMSE']), f3(m['SCC']), f3(m['MRD']), f3(m['NRMSE'])], True)))
simrows = [r for _, r in sorted(simrows, key=lambda x: -x[0])]
simt = table(['Pipeline', 'Human SCC ↑', 'Human MRD ↓', 'Human NRMSE ↓', 'Mouse SCC ↑', 'Mouse MRD ↓', 'Mouse NRMSE ↓'], simrows)
# replicate measures (SD8): Bambu = the entry with all four samples (the second rows of H1-mix / WTC11)
r8 = sup(11, 'RNA-Seq Data'); rep = {}
for _, r in r8.iterrows(): rep.setdefault(r.Tools, {}).setdefault(r.Samples, []).append((r.Irreproducibility, r.ACVC, r.Consistency, r.ACC))
def reprows(meas):   # meas index 0 IM, 1 ACVC, 2 CM, 3 ACC
    fm = f3 if meas in (0, 2) else f2; out = []
    for t, d in rep.items(): out.append((t, [fm(d[s][-1][meas]) if s in d else '–' for s in SAMP], False))
    key = ['IM', 'ACVC', 'CM', 'ACC'][meas]
    for lab in ('Rustle', 'Rustle, guided'):
        out.append((f'{lab}, each replicate assembled', [fm(B['replicates'][lab][s][key]) for s in SAMP], True))
        if P: out.append((f'{lab}, one pooled assembly', [fm(P['replicates'][lab][s][key]) for s in SAMP], True))
    return out
imt = table(['Pipeline'] + [f'{s} IM ↓' for s in SAMP], reprows(0)); cmt = table(['Pipeline'] + [f'{s} CM ↑' for s in SAMP], reprows(2))
act = table(['Pipeline'] + [f'{s} ACVC ↓' for s in SAMP], reprows(1)); acct = table(['Pipeline'] + [f'{s} ACC ↑' for s in SAMP], reprows(3))
# cell mixing (SD9)
c9 = sup(12, 'Cell mixing'); mixrows = [(r.Tools, [f3(r.SCC), f3(r.MRD), f3(r.NRMSE)], False) for _, r in c9.iterrows()]
for lab in ('Rustle', 'Rustle, guided'):
    x = B['mixing'][lab]['a=0.54']; mixrows.append((f'{lab}, each replicate assembled', [f3(x['SCC']), f3(x['MRD']), f3(x['NRMSE'])], True))
    if P: x = P['mixing'][lab]['a=0.54']; mixrows.append((f'{lab}, one pooled assembly', [f3(x['SCC']), f3(x['MRD']), f3(x['NRMSE'])], True))
mixrows.sort(key=lambda r: -float(r[1][0])); mixt = table(['Pipeline', 'SCC ↑', 'MRD ↓', 'NRMSE ↓'], mixrows)
# PET (SD10): mean over the four samples
pet = {}
for sh, k in (('SIRV_PET_metric', 'SIRV'), ('Long_SIRV_PET_metric', 'Long SIRV'), ('ERCC_PET_metric', 'ERCC')):
    d = sup(13, sh)
    for t, g in d.groupby('Tools'): pet.setdefault(t, {})[k] = (g.PET.min(), g.PET.max())
rng = lambda a, b: f2(a) if abs(a - b) < 0.005 else f'{f2(a)}–{f2(b)}'
petrows = [(t, [rng(*v[k]) for k in ('SIRV', 'Long SIRV', 'ERCC')], False) for t, v in pet.items()]
for lab in ('Rustle', 'Rustle, guided'):
    for nm, src in ((f'{lab}, each replicate assembled', B), (f'{lab}, one pooled assembly', P)):
        if src is None: continue
        v = src['pet'][lab]; petrows.append((nm, [rng(min(v[s][k] for s in SAMP), max(v[s][k] for s in SAMP)) for k in ('SIRV', 'Long SIRV', 'ERCC')], True))
pett = table(['Pipeline', '69 SIRVs', '15 long SIRVs', '92 ERCCs'], petrows)
json.dump({'simt': simt, 'imt': imt, 'cmt': cmt, 'act': act, 'acct': acct, 'mixt': mixt, 'pett': pett}, open(T + '/quant_tables.json', 'w'))
print('ok', {k: len(v) for k, v in locals().items() if k.endswith('t') and isinstance(v, str)})

#!/usr/bin/env python3
"""Row 2413: the 50 loci annotated by hand by GENCODE on the LRGASP reads (WTC11), at the level of exact intron chains.
Truth: fig data `ID_UJC_manual_human/LIB.ID_UJC.tsv` (multi-exon chains; known = the chain is an FSM of GENCODE v39). Published pipelines: the
presence table `presence_absence.GENCODE_loci_2.csv`. A GTF of ours: chains from its SQANTI3 junction table; "in the loci" = on the contig
and overlapping the span of a truth chain.   manual.py [NAME=JUNCTIONS.txt ...] -> manual.json"""
import csv, json, os, re, sys, collections
import os; DATA = os.environ['LRGASP_DATA']; RUN = os.environ['LRGASP_RUN']; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import c1score as score
J = DATA; F = J + '/fig/Challenge1_Figures_Data/'; G = F + 'GENCODE_manualAnnot/'
CH = re.compile(r'(chr[^_]+_[+-](?:_\d+_\d+){2,})$')      # a chain of two or more introns... one intron has 2 numbers: {1,} would also take the rounded single-exon ids
def truth(lib):
    t = {}
    for l in open(G + f'ID_UJC_manual_human/{lib}.ID_UJC.tsv'):
        iso, i = l.rstrip('\n').split('\t')
        m = CH.search(i)
        if iso != 'isoform' and m: t[m.group(1)] = i.startswith('FSM')
    return t
def span(chain): f = chain.split('_'); return f[0], int(f[2]), int(f[-1])
def measure(have, t):
    """have = the tool's distinct multi-exon chains in the loci"""
    kn = {c for c in t if t[c]}; hit = have & set(t); r = lambda a, b: round(a / b, 4) if b else None
    return {'truth': len(t), 'truth_known': len(kn), 'truth_novel': len(t) - len(kn), 'chains_in_loci': len(have), 'found': len(hit), 'found_known': len(hit & kn), 'found_novel': len(hit - kn),
            'sensitivity': r(len(hit), len(t)), 'sensitivity_known': r(len(hit & kn), len(kn)), 'sensitivity_novel': r(len(hit - kn), len(t) - len(kn)), 'precision': r(len(hit), len(have))}
def in_loci(chains, t):
    sp = collections.defaultdict(list)
    for c in t: k, a, b = span(c); sp[k].append((a, b))
    out = set()
    for c in chains:
        if not CH.fullmatch(c): continue
        k, a, b = span(c)
        if any(a <= y and x <= b for x, y in sp.get(k, ())): out.add(c)
    return out
rows = list(csv.reader(open(G + 'presence_absence.GENCODE_loci_2.csv'))); col = {p: i for i, p in enumerate(rows[0])}
code = {x['pipelineCode']: x for x in csv.DictReader(open(F + 'WTC11_results/WTC11.code_updated.txt'))}; out = {}
NAME = {'Bambu': 'Bambu', 'FLAIR': 'FLAIR', 'IsoQuant': 'IsoQuant', 'IsoTools': 'IsoTools', 'Mandalorion': 'Mandalorion', 'TALON_LAPA': 'TALON', 'Lyric*': 'LyRic', 'Lyric': 'LyRic', 'LyRic': 'LyRic', 'Iso_IB': 'Iso_IB', 'Spectra': 'Spectra'}
for p, x in code.items():
    lib = x['Library_Preps'] + '_' + x['Platform']
    if p not in col or not os.path.exists(G + f'ID_UJC_manual_human/{lib}.ID_UJC.tsv'): continue
    have = {CH.search(r[0]).group(1) for r in rows[1:] if r[col[p]] == '1' and CH.search(r[0])}; m = measure(have, truth(lib)); m['library'] = lib; m['tool'] = x['Tool'] + (' + short' if x['Data_Category'] == 'LS' else '')
    if lib == 'cDNA_PacBio': out[NAME.get(x['Tool'], x['Tool']) + (' + short' if x['Data_Category'] == 'LS' else '')] = m
    if x['Tool'].startswith('StringTie'): out['_control_published ' + lib] = m
for a in sys.argv[1:]:
    n, path = a.split('=', 1); lib = 'dRNA_ONT' if n.startswith('_control') else 'cDNA_PacBio'; t = truth(lib); m = measure(in_loci(set(score.chains(path).values()), t), t); m['library'] = lib; out[n] = m
json.dump(out, open(OUT + '/manual504.json', 'w'), indent=1)
for n, m in out.items(): print(f"{n:34s} {m['library']:12s} truth {m['truth']} (known {m['truth_known']}), chains in loci {m['chains_in_loci']:4d}, found {m['found']:3d} = {m['sensitivity']}, known {m['sensitivity_known']}, novel {m['found_novel']} = {m['sensitivity_novel']}, precision {m['precision']}")

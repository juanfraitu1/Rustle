#!/usr/bin/env python3
"""Row 2413: the 50 loci annotated by hand by GENCODE on the LRGASP reads (WTC11), at the level of exact intron chains.
Truth: fig data `ID_UJC_manual_human/LIB.ID_UJC.tsv` (multi-exon chains; known = the chain is an FSM of GENCODE v39). An assembly: chains from
its SQANTI3 junction table; "in the loci" = on the contig and overlapping the span of a truth chain. -> manual504.json"""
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
t = truth('cDNA_PacBio'); out = {n: measure(in_loci(set(score.chains(score.c1_table(RUN, 'wtc', a, 'junctions')).values()), t), t) for a, n in score.ARMS}
json.dump(out, open(OUT + '/manual504.json', 'w'), indent=1)
for n, m in out.items(): print(f"{n:20s} truth {m['truth']} (known {m['truth_known']}), chains in loci {m['chains_in_loci']:4d}, found {m['found']:3d} = {m['sensitivity']}, known {m['found_known']}, novel {m['found_novel']}, precision {m['precision']}")

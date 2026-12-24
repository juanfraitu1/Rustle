#!/usr/bin/env python3
"""yag_sets.py a1|or : who finds what at the Y-ampliconic genes, item by item (user 2026-12-14: does Rustle find more loci / more isoforms the others lack or get wrong?).
Runs yag_chains.py unchanged and reads the modelled copies 3c_mm_score.sh wrote (copies.sets.tsv, of the same `rustle pair-score --tools` run as copies.tsv). Arms compared = each tool with its switch on.
Writes N/sets.json: copies (modelled = a spliced transcript mapped to the copy) and exact RefSeq transcripts, each as: Rustle total, gained by default seeding over
primary only, found by Rustle and no other tool, found by another tool and not Rustle; for the RefSeq transcripts Rustle has and tool X lacks: X has another
chain sharing an intron with it (a different transcript there) or nothing."""
import sys, os, json, runpy, io, contextlib
O = os.path.dirname(os.path.abspath(__file__)); n = sys.argv[1]; A = os.environ['PAGES_RUNS']; D = f'{A}/mm/{n}'; J = os.path.dirname(O)
s = {'a1': 'A119b', 'or': 'OR6737'}[n]
row = lambda p: next(os.path.expandvars(l.rstrip('\n')).split('\t') for l in open(p) if l.split('\t')[0] == s)
REF = row(f'{J}/samples.tsv')[4]; ST = row(f'{J}/tools.tsv')[1]
arms = [f'Rustle_primary={A}/runs/{s}/pri/x.final.gtf', f'Rustle_default={A}/runs/{s}/def/x.final.gtf', f'StringTie={ST}', f'FLAIR_paralogs={D}/fl_par.isoforms.gtf', f'IsoQuant_secondary={D}/iq_sec/x/x.transcript_models.gtf']
def run(script, argv, cwd):
    old = sys.argv, os.getcwd(); sys.argv = [script] + argv; os.chdir(cwd); sys.path.insert(0, cwd)
    try:
        with contextlib.redirect_stdout(io.StringIO()) as o: g = runpy.run_path(script)
    finally: sys.argv = old[0]; os.chdir(old[1])
    return g, o.getvalue()
cop = {a.split('=')[0]: set() for a in arms}; cfam = {}
for l in list(open(f'{D}/copies.sets.tsv'))[1:]:
    f, g, lab = l.rstrip('\n').split('\t'); cfam[g] = f
    if lab in cop: cop[lab].add(g)
g2, out2 = run(f'{O}/yag_chains.py', [REF, f'{D}/yag.genes.tsv'] + arms, O)
got, truth, fam, chains = g2['got'], g2['truth'], g2['fam'], g2['chains']
allc = {a.split('=')[0]: set(chains(a.split('=', 1)[1])) for a in arms[2:]}
OTH = ['StringTie', 'FLAIR_paralogs', 'IsoQuant_secondary']
def block(S, famof):
    R, P = S['Rustle_default'], S['Rustle_primary']; others = set().union(*(S[o] for o in OTH)); gained = R - P
    byfam = lambda x: dict(sorted(__import__('collections').Counter(famof(i) for i in x).items()))
    return dict(rustle=len(R), primary=len(P), gained=len(gained), lost=len(P - R), gained_fam=byfam(gained), gained_also={o: len(gained & S[o]) for o in OTH}, gained_no_other=len(gained - others),
                only_rustle=len(R - others), only_rustle_fam=byfam(R - others), missed=len(others - R), missed_fam=byfam(others - R), missed_by={o: len(S[o] - R) for o in OTH},
                tools={o: len(S[o]) for o in OTH}, rustle_not_tool={o: len(R - S[o]) for o in OTH})
B = dict(sample=s, copies=block(cop, lambda x: cfam[x]), chains=block(got, lambda c: fam[truth[c]]))
intr = {o: {(c[0], i) for c in allc[o] for i in c[1:]} for o in OTH}
B['chains']['tool_lacks'] = {o: dict(different_chain_there=sum(any((c[0], i) in intr[o] for i in c[1:]) for c in got['Rustle_default'] - got[o]),
                                    nothing_there=sum(not any((c[0], i) in intr[o] for i in c[1:]) for c in got['Rustle_default'] - got[o])) for o in OTH}
json.dump(B, open(f'{D}/sets.json', 'w'), indent=1); print(json.dumps(B, indent=1))

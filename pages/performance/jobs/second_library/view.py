"""second_library.tsv: Rustle's PREFIX.final.gtf with one library and with a second one, spliced transcripts by their introns, by each annotation"""
import sys; from score_prom import *
G={'testis':W+'genomes/MMU/MMU.ref.gtf'}; GEN='es testis cortex adrenal'.split(); LR='wtc h1_1 de1'.split(); C={}
def k(p):
    if p not in C: C[p]=keys(p)
    return C[p]
R=[(x,y,sp) for a,b,sp in PAIR for x,y in ((a,b),(b,a))]+[('testis','es',0),('es','testis',0),('cortex','adrenal',0),('adrenal','cortex',0),('wtc','h1_1',0),('h1_1','wtc',0),('de1','wtc',0)]
print('# library\tsecond library\tannotation\treported, one library\tright\treported, two\tright')
for n,p,sp in R:
    one,two=[set(pk(f'view/{n}.{m}/x.final.gtf')) for m in ('one','two')]
    if n in GEN: one,two=[{x for x in v if x.startswith('chr')} for v in (one,two)]
    if n in LR: one,two=[{x for x in v if not x.startswith(('SIRV','ERCC'))} for v in (one,two)]
    A=[('RefSeq',open(f'{P}lab/{n}.set').read().split('\t')[4]),('CAT',CAT+sp+'.gtf')] if sp else [('GENCODE',G['testis'] if n in GEN else W+'pages_runs_2026-12-23b/lrgasp/data/qref/v38_sirvs.gtf')]
    for a,f in A: q=k(f); print(n,p,a,len(one),len(one&q),len(two),len(two&q),sep='\t',flush=True)

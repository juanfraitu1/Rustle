"""spliced transcripts right / reported / to find, with the bar for an unannotated transcript as published and at 2 reads -> threshold.json  |  threshold.py OUT.json, from jobs/quant with PAGES_RUNS set"""
import json,sys,os
R=os.path.dirname(os.environ['PAGES_RUNS'])
from sim import gtf,chain,key
F={'Rustle':'rP/x.final.gtf','StringTie':'st.gtf','FLAIR':'flP.isoforms.gtf','IsoQuant':'iqP/x/x.transcript_models.gtf'};o={}
for t in 'HSA GGO PTR PPA PPY PAB'.split():
    d=f'{R}/comparison/quant/run/{t}';A={x[2] for x in (l.split('\t') for l in list(open(d+'/truth.tsv'))[1:]) if x[2]!='mono'};B=A|set(open(d+'/rare2.txt').read().split());o[t]={'to_find':[len(A),len(B)],'tools':{}}
    for k,p in F.items(): S={key(c,s,chain(e)) for c,s,_,e in gtf(f'{d}/{p}').values() if chain(e)};o[t]['tools'][k]=[len(S),len(S&A),len(S&B)]
json.dump(o,open(sys.argv[1],'w'),indent=1)

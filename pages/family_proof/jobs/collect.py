#!/usr/bin/env python3
"""collect.py OUT.json : every number of the page from the run folder (row 2662); run inside it"""
import collections,csv,json,sys
o={'f1':json.load(open('f1.json')),'f3':json.load(open('f3.json')),'lm':json.load(open('lm2.json'))}
def curve(tab,fams):
    P=[l.rstrip('\n').split('\t') for l in open(tab)]; f={d['chrom']:d['cluster_id'] for d in csv.DictReader(open(fams),delimiter='\t')}; d=collections.defaultdict(lambda:[0,0])
    for a,b,k,_ in P: d[int(k)][0]+=1; d[int(k)][1]+=a in f and f[a]==f.get(b)
    return d
a=curve('pairs.tsv','P.fam.clusters.tsv')
for k,v in curve('pairs2.tsv','Q10.fam.clusters.tsv').items(): a[k]=[a[k][0]+v[0],a[k][1]+v[1]]
o['curve']={'asm10':sorted([k,*v] for k,v in a.items()),'asm20':sorted([k,*v] for k,v in curve('pairs2.tsv','Q20.fam.clusters.tsv').items())}
o['f2']={}
for s in ('a1','hg'):
    r=[l.rstrip('\n').split('\t') for l in open(f'f2/{s}.score') if l[0]!='#'][1:]; n=[float(x[6]) for x in r[1:]]; assert len(n)==20
    o['f2'][s]={'hit':int(r[0][3]),'false':int(r[0][4]),'kin':int(r[0][5]),'precision':float(r[0][6]),'recall':float(r[0][7]),'null':sum(n)/20,'null_max':max(n)}
json.dump(o,open(sys.argv[1],'w'),separators=(',',':'))

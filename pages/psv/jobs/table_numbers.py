"""table_numbers.py PAGE.json HG_TRUTH.tsv : the numbers typed into the page's text, for either score (checked: on the ms run of 22 Dec 2026 it gives every published one)"""
import json,sys
for lab,pj,real in ((sys.argv[1],sys.argv[1],sys.argv[2]),):
    D=json.load(open(pj));print('=====',lab)
    for p in('splice_hq','splice'):
        for s in 'ABH':
            d=D['sweep'][p+'|'+s];nt=[100*x['ok']/x['n'] for x in d];sm=[100*(x['bands']['1-3'][1]+x['bands']['4-10'][1])/(x['bands']['1-3'][0]+x['bands']['4-10'][0]) for x in d]
            gain=[100*(x['fix'][0]-x['brk'][0])/x['n'] for x in d]
            print(p,s,'nt worst<=1%% %.2f | gap1-10 worst<=1%% %.2f | psv gain max %.3f (15%%: %+.2f) | ties eq worst %.2f | in tied worst %.2f'%(min(nt[:4]),min(sm[:4]),max(gain),gain[7],min(100*x['teq']/x['tied'] for x in d[:4]),min(100*x['tin']/x['tied'] for x in d[:4])),'gains',[round(g,2) for g in gain],'| <0 n',[x['bands']['<0'][0] for x in d][:3],'<0 right %.0f%%'%(100*d[2]['bands']['<0'][1]/max(1,d[2]['bands']['<0'][0])),'tied',d[2]['tied'],'in',round(100*d[2]['tin']/d[2]['tied'],1))
    T=[l.rstrip('\n').split('\t') for l in list(open(real))[1:]];T=[(int(a),f,int(m),int(n),float(w)) for a,f,m,n,w in T]
    t=[x for x in T if x[0]==0];n=sum(x[3] for x in t);e=sum(x[3] for x in t if x[2]==0)
    nt=[x for x in T if x[0]!=0];W=lambda c:sum(x[4] for x in nt if c(x));N=lambda c:sum(x[3] for x in nt if c(x))
    print('sampled',sum(x[3] for x in T),'ties',n,'equal %.2f%%'%(100*e/n),'| not tied: judged weighted %.0f one fits P %.0f R %.0f -> right %.3f%%'%(W(lambda x:x[1]!='unjudged'),W(lambda x:x[1]=='P'),W(lambda x:x[1]=='R'),100*W(lambda x:x[1]=='P')/W(lambda x:x[1] in 'PR')),'both sampled',N(lambda x:x[1]=='both'),'unjudged share %.2f'%(W(lambda x:x[1]=='unjudged')/W(lambda x:1)),
      '| fix %.1f (n %d) broken %.1f (n %d)'%(W(lambda x:x[1]=='R' and x[2]>=1),N(lambda x:x[1]=='R' and x[2]>=1),W(lambda x:x[1]=='P' and x[2]>=1),N(lambda x:x[1]=='P' and x[2]>=1)),'| gap 1-10 right %.1f%%'%(100*W(lambda x:x[1]=='P' and 1<=x[0]<=10)/W(lambda x:x[1] in 'PR' and 1<=x[0]<=10)),'| plotted',sum(v[2] for v in D['votes']))
    print({k:{b:round(100*v/sum(g.values()),2) for b,v in g.items()} for k,g in D['gaps'].items()})

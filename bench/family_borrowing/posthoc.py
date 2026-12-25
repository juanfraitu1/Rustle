"""POST HOC, no verdict: the same errors at deep targets only (less noise in the truth), and by the number of relatives."""
import json,numpy as np
U=[u for u in json.load(open('units.json')) if u['alt'] and u['lib'] not in('A119b','OR6737_devcheck')]
def p(n,V):
    for d in('3','5','10'):
        e=np.array([u['err'][d] for u in V]).mean(0);print(n,len(V),'units',d,'reads own %.4f all-genes %.4f family %.4f | family/all-genes %.3f family/own %.3f'%(*e[:3],e[2]/e[1],e[2]/e[0]))
p('>= 300 reads',[u for u in U if u['n']>=300]);p('60-299 reads',[u for u in U if u['n']<300]);p('1 relative',[u for u in U if u['rel']==1]);p('4+ relatives',[u for u in U if u['rel']>=4])
w=np.mean([u['err']['5'][2]<u['err']['5'][1] for u in U]);print('share of copies where family beats all-genes at 5 reads %.3f'%w,'beats own %.3f'%np.mean([u['err']['5'][2]<u['err']['5'][0] for u in U]))

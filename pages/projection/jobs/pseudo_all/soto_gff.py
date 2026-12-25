"""soto_gff.py CAT.bed OUT.gff3: coding + unprocessed pseudogene genes of CAT v4 (bigGenePred bed) as GFF3"""
import sys; from collections import defaultdict
keep={'protein_coding','unprocessed_pseudogene','transcribed_unprocessed_pseudogene','translated_unprocessed_pseudogene'}
G=defaultdict(list)
for l in open(sys.argv[1]):
    f=l.rstrip('\n').split('\t')
    if f[19] in keep: G[f[18]].append(f)
o=open(sys.argv[2],'w'); o.write('##gff-version 3\n'); n=0
for g,ts in sorted(G.items(),key=lambda x:(x[1][0][0],int(x[1][0][1]))):
    assert len({(t[0],t[5]) for t in ts})==1,g
    c,s=ts[0][0],ts[0][5]; w=lambda k,a,b,at:o.write('\t'.join([c,'CAT',k,str(a),str(b),'.',s,'.',at])+'\n')
    w('gene',min(int(t[1]) for t in ts)+1,max(int(t[2]) for t in ts),f'ID={g};Name={ts[0][12]};gene_name={ts[0][12]};gene_biotype={ts[0][19]}')
    for i,t in enumerate(ts):
        x=f'{g}.t{i}'; w('transcript',int(t[1])+1,int(t[2]),f'ID={x};Parent={g}'); n+=1
        for q,p in zip(t[10].strip(',').split(','),t[11].strip(',').split(',')): a=int(t[1])+int(p); w('exon',a+1,a+int(q),f'Parent={x}')
print(len(G),'genes',n,'transcripts')

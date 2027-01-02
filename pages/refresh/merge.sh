#!/bin/bash
# merge.sh quant|bridges|sd|phasing|steps|usage: results of a refresh that no job writes itself -> the tables of the page (called by refresh.py)
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; R=$W/pages_runs; D=$R/rest; CP=$R/code/pages; cd $R
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1
case $1 in
quant)
echo "## quant"; python3 - <<'E'
import json,glob,os,csv,collections
t='code/pages/comparison/tables/quant/'; b=os.path.expanduser('~/Rustle/pages/comparison/tables/quant/'); o='comparison/quant/out/'; L=lambda p:json.load(open(p))
def walk(a,c,p=''):
    if isinstance(a,dict) and isinstance(c,dict):
        for k in sorted(set(a)|set(c)): yield from walk(a.get(k),c.get(k),p+'/'+k)
    elif a!=c: yield p,a,c
for name in('agree.json','whole.json','whole_own.json','threshold.json'):
    old=L(b+name); new={}
    if name=='agree.json':
        for f in glob.glob(o+'agree.*.json'): new[os.path.basename(f)[6:-5]]=L(f)
    elif name=='threshold.json': new=L(o+name)
    else:
        for f in glob.glob(o+name[:-5]+'.*.json'): new.update(L(f))
    assert set(new)==set(old),(name,set(new)^set(old)); new={k:new[k] for k in old}; d=list(walk(old,new)); x=[q for q in d if 'Rustle' not in q[0]]
    raw=open(b+name).read(); open(t+name,'w').write(json.dumps(new,indent=1 if raw[:3].startswith('{\n ') else None)+('\n' if raw.endswith('\n') else '')); print(name,'changed',len(d),'not Rustle',len(x),[(p,str(a)[:40],str(c)[:40]) for p,a,c in x[:3]])
for f in ['wtc.json']+sorted(os.path.basename(x) for x in glob.glob(b+'*.json') if os.path.basename(x)[:3] in('HSA','GGO','PTR','PPA','PPY','PAB')):
    d=list(walk(L(b+f),L(t+f))); x=[q for q in d if 'Rustle' not in q[0]]; print(f,'changed',len(d),'not Rustle',len(x),[(p,str(a)[:40],str(c)[:40]) for p,a,c in x[:2]])
rows=[l.rstrip('\n') for l in open(os.path.expanduser('~/Rustle/pages/performance/tables/sqanti.tsv'))]; new={}; out=[]; used=set()
for l in rows:
    f=l.split('\t')
    if l[0]!='#' and f[1]=='rustle':
        if f[0] not in new: new[f[0]]=collections.Counter(r['structural_category'] for r in csv.DictReader(open(f'comparison/score/{f[0]}/sqanti/rustle_primary_final/x_classification.txt'),delimiter='\t') if int(r['exons'])>1)
        used.add((f[0],f[2])); f[3]=str(new[f[0]][f[2]]); l='\t'.join(f)
    out.append(l)
print('sqanti samples',len(new),'categories missing in the table',[(i,k) for i in new for k in new[i] if (i,k) not in used]); open('code/pages/performance/tables/sqanti.tsv','w').write('\n'.join(out)+'\n')
E
;;
bridges)
echo "## bridges"; ( cd rules_run/rules; { head -1 $HOME/Rustle/pages/pseudocode/rules/tables/bridges.tsv; for s in dme mmu dre es heart OR6737; do printf '%s\t%s\n' $s "$(grep -hoE '[0-9]+ bridge transcripts kept|bridge transcripts kept[^0-9]*[0-9]+' $s/base.log | grep -oE '[0-9]+' | head -1)"; done; } > $CP/pseudocode/rules/tables/bridges.tsv )
;;
sd)
echo "## SD genes"; python3 $CP/soto/jobs/older_tables.py $D/sd $CP/soto/tables/truth/data80.json $CP/soto/tables; cp $D/sd/spectrum.tsv $D/sd/yag.tsv $CP/soto/tables/older/; ( . $W/r1662_edgemiss/env.sh; mkdir -p $D/meaning; cd $W/r2619_soto_family_meaning; python3 $CP/soto/jobs/family_meaning/analyze.py $D/meaning > $D/meaning/log 2>&1; echo "meaning exit $?" )
;;
phasing)
echo "## phasing"; P=$W/r2568_phased_tools_isophase_hapiso; C=$D/phase/collect; N=$D/phase/dev; rm -rf $C; mkdir -p $C/{I,H,sex_hg/I,sex_a1/I}; ln -s $N/judge $N/judge20 $C/; cp -r $N/pj $C/pj; cp $P/pj/hgx.* $P/pj/a1x.* $C/pj/
for c in $P/I/chr*; do case ${c##*/} in chr11|chr14) ;; *) ln -s $c $C/I/;; esac; done; cp $N/tools/I.conv.txt $C/I/isophase20.conv.txt; for s in hg a1; do ln -s $P/sex_$s/I/isophase.conv.txt $C/sex_$s/I/; done
ln -s $N/H/hg $C/H/hg; ln -s $P/H/hgx $P/H/a1x $C/H/; cat $N/panel.tsv <(awk -F'\t' 'NR>1&&$2!="hg"' $P/panel.tsv) > $C/panel.tsv; cp $P/attempted.py $C/
( cd $C && python3 attempted.py > attempted.json && cat attempted.json && PHASED_RUN=$C PHASED_TOOLS=$W/r2501_phased_fresh_hg03050 python3 $CP/comparison/jobs/phased/collect.py > results.json && cp results.json $CP/comparison/tables/phased/ && python3 $CP/comparison/jobs/phased/tables.py $D/phase $D/missed/new/missed.tsv $CP/comparison/tables/phased ) || echo "phasing FAILED"
;;
steps)
echo "## steps"; S=$R/rules_run/steps; T=$CP/pseudocode/steps/tables; sub() { sed "s#$R/rules_run#\$PAGE_RUN#g; s#$R/code#\$PAGE_CODE#g; s#$W#\$DATA#g" "$1"; }
{ sub $S/all.log; sub $S/proteins.log; } > $T/driver.log.txt; sub $S/dna.txt > $T/dna.txt; sub $S/union.wide.txt > $T/union.wide.txt; for s in A119b OR6737; do cp $S/fair_$s/score.txt $T/fair.$s.txt; done; cp $S/all/g.copies.copies.tsv $S/all/g.copies.families.tsv $T/; cp code/COMMIT $CP/pseudocode/rules/jobs/COMMIT
;;
usage)
mkdir -p $CP/usage/tables; for f in $R/usage/tables/*.json; do cp $f $CP/usage/tables/; done; cp $R/usage2/junc.json $CP/usage/tables/junctions.json; cp $R/usage2/sims.json $CP/usage/tables/species.json; ls $CP/usage/tables
;;
*) echo "merge.sh: no part $1"; exit 2;; esac

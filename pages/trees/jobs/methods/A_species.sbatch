#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 08:00:00 -J tc_A -p singlenode -o %x.%j.out
set -uo pipefail; . ~/trees_check/jobs/env.sh; O=$H/out/A; mkdir -p $O; D=/dev/shm/tcA.$$; mkdir -p $D/g $D/c; trap 'rm -rf $D' EXIT; cd $D
t() { echo "$1 $SECONDS s"; }
python3 $H/jobs/pars.py $RUN/ape_loci $RUN/chosen.gtf $O/pars || exit 1; t pars
# genes with all eight species, and one concatenated alignment per chromosome
python3 - $RUN $D <<'P'
import sys,glob,os,re,collections
sys.path.insert(0, os.path.expanduser('~/trees_check/jobs')); from pars import read,T
run,d=sys.argv[1:]
chrom={m.group(1):l.split('\t')[0] for l in open(run+'/chosen.gtf') if '\ttranscript\t' in l for m in [re.search('transcript_id "([^"]+)"',l)]}
cat=collections.defaultdict(lambda:{t:[] for t in T}); n8=0
for p in sorted(glob.glob(run+'/ape_loci/*.aln')):
    a={k:v.upper() for k,v in read(p).items()}; n=len(next(iter(a.values()))); g=os.path.basename(p)[:-4]
    if len(a)==8:
        n8+=1; open(f'{d}/g/{g}.fa','w').write(''.join(f'>{t}\n{a[t]}\n' for t in T))
    for t in T: cat[chrom[g]][t].append(a.get(t,'-'*n))
for c,x in cat.items(): open(f'{d}/c/{c}.fa','w').write(''.join(f'>{t}\n{"".join(x[t])}\n' for t in T))
print('genes with 8 species',n8)
P
t split
for c in $(seq 1 22) X; do echo chr$c; done | xargs -P 12 -I{} iqtree3 -s c/{}.fa -m GTR+F+G4 -B 1000 -T 6 -o MFA --prefix c/{} -redo --quiet
for c in $(seq 1 22) X; do echo -e "chr$c\t$(cat c/chr$c.contree)"; done > $O/chrom.ml.tsv; t chrom
cp $RUN/apes.concat.fa all.fa
for m in JC K80 HKY+F GTR+F GTR+F+G4 GTR+F+R4; do iqtree3 -s all.fa -m $m -T 12 -o MFA --prefix m.$m -redo --quiet & done; wait
for m in JC K80 HKY+F GTR+F GTR+F+G4 GTR+F+R4; do cp m.$m.treefile m.$m.iqtree $O/; done; t models
mpboot -s c/chr21.fa -pre mp21 > /dev/null 2>&1; grep -iE "score|parsimony" mp21.log | tail -3 > $O/mpboot.chr21.txt; t mpboot
iqtree3 -S g -m MFP -mset HKY,TN,GTR -mrate E,G,I -B 1000 -T 72 --prefix genes -redo --quiet; cp genes.treefile genes.best_model.nex $O/; gzip -f $O/genes.best_model.nex
awk -F'\t' '$2=="DNA" && $NF ~ /\.fa$/{sub(/\.fa$/,"",$NF); print $NF}' genes.iqtree > $O/genes.names
cp genes.iqtree $O/; t genetrees
astral4 -t 72 -u 2 --root MFA -o $O/astral.tre $O/genes.treefile > $O/astral.log 2>&1; t astral
iqtree3 -te m.GTR+F+G4.treefile --gcf $O/genes.treefile --prefix $O/gcf -redo --quiet; t gcf
$RS - $O <<'P'
suppressMessages(library(ape)); O<-commandArgs(TRUE)[1]; x<-read.dna("all.fa","fasta")
for(m in c("raw","K80")){tr<-root(nj(dist.dna(x,m,pairwise.deletion=TRUE)),"MFA",resolve.root=TRUE); write.tree(tr,file.path(O,paste0("nj.",m,".nwk")))}
P
t nj

#!/bin/bash -l
#SBATCH -J p_genomes -N1 -p singlenode -t 3:00:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; set -euo pipefail
D=${PROJECTION_DIR:?}; cd $D
export PATH=~/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH
( cd dl; sed 's#\./.*/#./#; s#8-t2t-apes-2023v2.hal#apes8.hal#' 8-t2t-apes-2023v2.hal.md5 > hal.md5; cat hal.md5; md5sum -c hal.md5 )
ap() { apptainer exec -B ${BIND:?} cat.sif "$@"; }
ap halStats dl/apes8.hal
for p in human:hs1 PTR:GCA_028858775.2 GGO:GCA_029281585.2 PAB:GCA_028885655.2; do t=${p%%:*}; g=${p#*:}
 ( ap hal2fasta dl/apes8.hal $g > in/$t.fa; samtools faidx in/$t.fa; cut -f1,2 in/$t.fa.fai > in/$t.sizes ) & done; wait
# is each sequence the same in the assembly version that RefSeq annotates?
python3 - <<'P'
import hashlib, os
W=os.environ["APE_GENOMES"]   # TAG/TAG.fa = the assembly RefSeq annotates
def md(fa):
    d={};n=None
    for l in open(fa,'rb'):
        if l[:1]==b'>': n=l[1:].split()[0].decode(); d[n]=[hashlib.md5(),0]
        else: s=l.strip().upper(); d[n][0].update(s); d[n][1]+=len(s)
    return {k:(v[0].hexdigest(),v[1]) for k,v in d.items()}
with open('in/contigs.tsv','w') as o:
    for t in ('PTR','GGO','PAB'):
        a=md(f'in/{t}.fa'); b={v:k for k,v in md(f'{W}/{t}/{t}.fa').items()}
        for k,v in a.items(): print(t,k,v[1],b.get(v,'-'),sep='\t',file=o)
P
cat in/contigs.tsv; echo GENOMES_DONE

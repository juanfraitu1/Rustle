#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 06:00:00 -J rest_phase -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29b/rest/log/%x.%j.out
# phase.sbatch dev|hg|kb|ppy|pab|ppa : haplotypes of one sample at the defaults, the sensitive setting, the higher cap and both (rows 2501, 2332, 2577),
# judged against the parents' or own haplotype assemblies inside the default run's callable spans.  Reports, truth script and groups as in those rows.
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; R=$W/pages_runs_2026-12-29b; D=$R/rest; . $W/r1662_edgemiss/env.sh; set -u; for v in $(env | grep -o '^RUSTLE_[A-Z0-9_]*'); do unset $v; done
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1; s=$1; B=$R/bin/rustle; F=$W/r2501_phased_fresh_hg03050; Z=$F/frozen/repo/bench/copies_families; G=$W/genomes; CH=$W/home_moved/data/chm13/chm13v2.0.fa
auto() { cut -f1 $1.fai | grep -v -x -e "$2" -e "$3" -e "$4" | paste -sd,; }; skip=
case $s in
dev) bam=$F/pri.bam fa=$CH mat=$F/data/HG03050_mat_hprc_r2_v1.0.1.fa.gz pat=$F/data/HG03050_pat_hprc_r2_v1.0.1.fa.gz gr="fresh:$(seq -f 'chr%.0f' 1 22 | paste -sd,)"; run=$D/hg03050;;
hg) n=HG002_kinnex.t2t bam=$W/reads/HSA/HG002_kinnex.t2t_p01.bam fa=$CH mat=$W/r1776_hg002_room/mat.mmi pat=$W/r1776_hg002_room/pat.mmi gr="fresh:$(seq -f 'chr%.0f' 1 15 | paste -sd,);seen:chr16,chr17,chr18,chr19,chr20,chr21,chr22;X:chrX" skip="chrX:0-2394410,chrX:153925834-154259566";;
kb) n=GGO_KB3781_fib_mm bam=$W/reads/GGO/GGO_KB3781_fib_mm_p01.bam fa=$G/GGO/GGO.fa mat=$W/o2contested/haps/KB3781.mat.mmi pat=$W/o2contested/haps/KB3781.pat.mmi gr="seen:NC_073224.2,NC_086017.1,NC_086018.1,$(seq -s, -f 'NC_0732%.0f.2' 27 46)";;
ppy) n=PPY_AG05252_fib_mm bam=$W/reads/PPY/PPY_AG05252_fib_mm_p01.bam fa=$G/PPY/PPY.fa mat=$G/PPY/haps/pri.mmi pat=$G/PPY/haps/alt.mmi gr="fresh:$(auto $G/PPY/PPY.fa NC_072396.2 NC_072397.2 NC_001646.1)";;
pab) n=PAB_AG06213_fib_mm bam=$W/reads/PAB/PAB_AG06213_fib_mm_p01.bam fa=$G/PAB/PAB.fa mat=$G/PAB/haps/pri.mmi pat=$G/PAB/haps/alt.mmi gr="fresh:$(auto $G/PAB/PAB.fa NC_072008.2 NC_072009.2 NC_002083.1)";;
ppa) n=PPA_PR00251_fib_mm bam=$W/reads/PPA/PPA_PR00251_fib_mm_p01.bam fa=$G/PPA/PPA.fa mat=$G/PPA/haps/mat.mmi pat=$G/PPA/haps/pat.mmi gr="fresh:$(auto $G/PPA/PPA.fa NC_073272.2 NC_073273.2 NC_001644.1)";;
*) exit 2;; esac
[ $s = dev ] || run=$D/fam/$s/base; o=$D/phase/$s; mkdir -p $o/{base,sens,cap,both}; cd $o
if [ $s = dev ]; then awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/' $run/x.final.gtf > main.gtf; else cp $run/x.final.gtf main.gtf; fi; [ -s main.gtf ] && [ -s $run/x.fam.loci.tsv ] || { echo "$s inputs FAILED"; exit 1; }
rep() { local a=$1; shift; $B hap-phase report main.gtf $bam $o/$a/x 18 --fam $run/x.fam.loci.tsv --fasta $fa --extra "$@" > $a/x.log 2>&1 || echo "$s $a FAILED: $(tail -2 $a/x.log)"; echo "$s $a $SECONDS s: $(tail -1 $a/x.log | cut -c1-250)"; }
S="--min-alt 4 --share-lo 0.15 --keep-clean-third"
rep base & rep sens $S & rep cap --cap 20000 & rep both --cap 20000 $S & wait
[ -s base/x.hap.callable.bed ] || { echo "$s no callable spans FAILED"; exit 1; }
python3 $Z/hap_truth.py windows base/x.hap.callable.bed $fa > windows.fa || { echo "$s windows FAILED"; exit 1; }
for h in mat pat; do minimap2 -c --cs -x asm5 -t 72 ${!h} windows.fa 2> win.$h.log > win.$h.paf || { echo "$s win $h FAILED"; exit 1; }; done; echo "$s aligned $SECONDS s"
judge() { HAP_TRUTH_DUMP=$1/dump.tsv python3 $Z/hap_truth.py sites win.mat.paf win.pat.paf $2 base/x.hap.callable.bed "$gr" "$skip" > $1/sites.txt 2> $1/sites.err || echo "$s $1 judge FAILED: $(tail -1 $1/sites.err)"; }
for a in base sens; do judge $a $a/x.hap.vcf & done
for a in cap both; do ( python3 $W/r2577_haplotypes_recall/in_windows.py $a/x.hap.vcf base/x.hap.callable.bed > $a/in.vcf 2> $a/in.txt; judge $a $a/in.vcf ) & done; wait
for a in sens cap both; do echo "$s base $a: $(python3 $W/r2577_haplotypes_recall/m_score.py base/dump.tsv $a/dump.tsv)"; done; echo finished

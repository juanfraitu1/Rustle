#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 24:00:00
# usage: sbatch -J TAG 2a_tools.sbatch STEM [REGION]   ($PAGES_DATA/reads/TAG/STEM.bam -> $PAGES_DATA/apetools/STEM[.REGION]/, the paths tools.tsv names)
# StringTie, FLAIR and IsoQuant (the Rustle arm of the original job is 1_rustle.sbatch here), each de novo and guided, recipes of benchmark_collapse / r1622 / r1646.
# One guide for every guided arm: RefSeq with 5/16 of the transcripts hidden (guide_proto.py split, GUIDE_HIDE=tx).
# env FASTA / REF override the genome and the RefSeq GTF (gorilla lives outside genomes/TAG).
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; W=$PAGES_DATA; t=$SLURM_JOB_NAME; n=$1; R=${2:-}; D=$W/apetools/$n${R:+.$R}; S=$J/lib
export PATH=$FLAIR_PATH:$PAGES_PATH:$PATH GUIDE_HIDE=tx
BAM=$W/reads/$t/$n.bam; FA=${FASTA:-$W/genomes/$t/$t.fa}; REF=${REF:-$D/refseq.gtf}; IQ=$ISOQUANT_TOML
mkdir -p $D $TMPDIR/fl_tmp/dn $TMPDIR/fl_tmp/gd || exit 1; cd $D
[ -s $REF ] || python3 $S/refseq_gff2gtf.py $W/genomes/$t/${t}_genomic.gff $REF || exit 1
if [ -n "$R" ]; then samtools view -@ 8 -b -o $TMPDIR/sub.bam $BAM $R && samtools index $TMPDIR/sub.bam || exit 1; BAM=$TMPDIR/sub.bam; fi
python3 $S/guide_proto.py split $REF $D/g || exit 1; G=$D/g.guide.gtf
sed 's/transcript_id "/transcript_id "T./' $G > $D/g.guide.iq.gtf
run() { local s=$SECONDS; "${@:2}" > $D/$1.log 2>&1; echo "$1 exit $? $((SECONDS-s)) s"; }
iq() { run $1 pixi run --manifest-path $IQ isoquant -d pacbio_ccs --bam $BAM --reference $FA -o $D/$1 -p x -t 18 "${@:2}"; }
fl_dn() { flair collapse -q $D/flair.bed -g $FA -r $TMPDIR/reads.fastq -o $D/fl_dn -t 18 --trust_ends --temp_dir $TMPDIR/fl_tmp/dn; }
fl_gd() { flair correct -q $D/flair.bed -f $G -o $D/fl_c -t 18 && flair collapse -q $D/fl_c_all_corrected.bed -g $FA -r $TMPDIR/reads.fastq -f $G -o $D/fl_gd -t 18 --trust_ends --temp_dir $TMPDIR/fl_tmp/gd; }
# phase 1: StringTie both arms, guide support, FLAIR inputs
run st_dn stringtie -L -p 8 -o $D/st_dn.gtf $BAM &
run st_gd stringtie -L -p 8 -G $G -o $D/st_gd.gtf $BAM &
run support python3 $S/guide_proto.py support $BAM $G $D/support.tsv &
run fastq samtools fastq -@ 8 -F 0x900 -0 $TMPDIR/reads.fastq $BAM &
run bam2bed $RUSTLE_BIN/rustle bam-to-bed12 $BAM $D/flair.bed &
wait
# phase 2: IsoQuant and FLAIR, both arms
iq iq_dn & iq iq_gd --genedb $D/g.guide.iq.gtf & run fl_dn fl_dn & run fl_gd fl_gd &
wait; rm -rf $TMPDIR/reads.fastq $TMPDIR/fl_tmp
bad=0; declare -A P=([st_dn]=st_dn.gtf [st_gd]=st_gd.gtf [fl_dn]=fl_dn.isoforms.gtf [fl_gd]=fl_gd.isoforms.gtf [iq_dn]=iq_dn/x/x.transcript_models.gtf [iq_gd]=iq_gd/x/x.transcript_models.gtf)
for a in st_dn st_gd fl_dn fl_gd iq_dn iq_gd; do
  c=$(awk -F'\t' '$3=="transcript"' $D/${P[$a]} 2>/dev/null | wc -l); [ "$c" -gt 0 ] || { bad=1; echo "EMPTY $a"; }
  echo "$a $c transcripts; $(python3 $S/curve.py $REF $D/${P[$a]} $D/${P[$a]} $D/${P[$a]} 2>&1 | head -2 | tr '\n' ' ')"
done
echo "guide marks: st_gd reference_id $(grep -c reference_id $D/st_gd.gtf), iq_gd T. ids $(grep -c 'transcript_id "T\.' $D/iq_gd/x/x.transcript_models.gtf), fl_gd lines with guide ids $(cut -f4 $D/fl_gd.isoforms.bed | grep -cE '^(NM|NR|XM|XR)_')"
python3 $S/guide_proto.py score $REF $D/g $D/support.tsv "StringTie -G=$D/st_gd.gtf" "FLAIR guided=$D/fl_gd.isoforms.gtf" "IsoQuant guided=$D/iq_gd/x/x.transcript_models.gtf"
echo "done bad=$bad $SECONDS s"; exit $bad

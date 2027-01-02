#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 06:00:00
# usage: sbatch -J NAME -o OUTDIR/job.%j.out truth.sbatch PREFIX BAM FASTA MAT.mmi PAT.mmi SCRIPTS OUTDIR SITES.tsv [DEV.sites.tsv]
# SITES = site_cause.py's table of this sample (its MISKEYED calls are left out); DEV.sites.tsv = the development sample's, same genome only.
# PREREG docs/PREREG_crosscopy_splicing_2026-11-18.md (r1803), test C: the reads on the member loci of LARGE and SAME calls
# (PREFIX.fam.psi.tsv), every record of each from BAM, their origin on the individual's haplotypes (repaired rule, no cap,
# tie split), then the score. SCRIPTS = the directory holding tools/ and bench/ (the frozen snapshot for a judging sample).
set -uo pipefail
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
export NT_REPAIR=1 NT_CAP=100000000 NT_THREADS=72
p=$1; bam=$2; fa=$3; mat=$4; pat=$5; S=$6; d=$7; T=$S/bench/o2_truth; C=$S/bench/crosscopy
mkdir -p $d && cd $d || exit 1
python3 $C/origin.py loci $p.fam.psi.tsv loci.bed; echo "loci $? $(wc -l < loci.bed) member loci"
samtools view -@ 16 -L loci.bed $bam | cut -f1 | sort -u -T $TMPDIR > names.txt; echo "names ${PIPESTATUS[0]} $(wc -l < names.txt) reads $SECONDS s"
samtools view -@ 32 -b -N names.txt -o sel.bam $bam; echo "sel.bam $? $SECONDS s"
python3 $T/neutral_truth.py score $fa $mat $pat truth sel.bam > truth.out 2>&1; echo "truth $? $SECONDS s"; head -3 truth.out
: > read_family.tsv   # tie_split.py uses it only to label its summary
python3 $T/tie_split.py truth/reads.tsv truth/reads.fa truth/placements.fa $mat $pat read_family.tsv tie_split.tsv > split.out 2>&1; echo "tie split $? $SECONDS s"; tail -1 split.out
python3 $C/origin.py score $p.fam.psi.tsv $p.fam.exonmap.columns.tsv $p.fam.loci.gff3 $p.psi.introns.tsv sel.bam truth/reads.tsv tie_split.tsv C $8 ${9:-} > C.txt 2> C.err; echo "score $? $SECONDS s"
wc -l C.txt C.err C.reads.tsv C.calls.tsv

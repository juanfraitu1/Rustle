#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 03:00:00 -J se_steps -o /anvme/workspace/v138da13-rustle/step_effect_2027-01-02/log/%x.%j.out
# steps.sbatch : family genes with a spliced transcript after every step (ledger.py of row 2605, as 5_spliced.sbatch of the Family tab, plus the arm primaries only)
W=/anvme/workspace/v138da13-rustle; O=$W/step_effect_2027-01-02; R=$W/pages_runs_2026-12-29c; J=$O/code/pages/family/jobs
. $W/r1662_edgemiss/env.sh; . $W/r2642_dna_family_wise/truth.sh; export PATH=$HOME/.pixi/bin:$PATH DENOVO_GGO_GFF PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$W/r2609_mono_primed_contig_end/code/bench/denovo_eval NP=60
mkdir -p $O/ledger; cd $J
for n in A119b HG002_kinnex.t2t OR6737 GGO_KB3781_fib_mm; do g=$R/rest/famscore/gtf/$n
  python3 spliced.py $R/comparison/runs/$n/pri/x.final.gtf $O/ledger/$n.pri.gtf
  unset LEDGER_REFSEQ; case $n in OR6737) r=$HOME/work/jfim/rustle_data/analysis/benchmark_collapse/GGO.GCF_029281585.2_RefSeq.gtf.gz;; GGO*) r=$W/apetools/GGO.refseq.gtf;; *) r=;; esac
  if [ -n "$r" ]; then [[ $r != *.gz ]] || { zcat $r > $O/ledger/$n.ref.gtf; r=$O/ledger/$n.ref.gtf; }; export LEDGER_REFSEQ=$r; fi
  python3 $W/r2605_family_members/ledger.py $R/comparison/bam/$n.bam $O/ledger/$n.tsv pri=$O/ledger/$n.pri.gtf off=$g/off.gtf dna=$g/dna.gtf on=$g/on.gtf 2> $O/ledger/$n.err; echo "$n exit $? $SECONDS s"
done; echo finished

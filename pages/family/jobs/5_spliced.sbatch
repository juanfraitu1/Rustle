#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 02:00:00 -J fam_spliced
# sbatch -o OUT/%x.%j.out 5_spliced.sbatch OUT : step.json, after.json and loci.json from transcripts with two or more exons only. Nothing is assembled again:
# RUN = the page run (default: the one of 28 Dec 2026): off = its main assemblies (comparison/runs), default step = rest/members/SAMPLE.gtf (rustle family-members),
# family-wise = rest/fam/SHORT/dna, families before it = rest/fam/SHORT/base (HOWTO.txt), each through spliced.py.
set -uo pipefail
O=$1; H=${SLURM_SUBMIT_DIR:-$PWD}; W=/anvme/workspace/v138da13-rustle; . $W/r1662_edgemiss/env.sh; . $W/r2642_dna_family_wise/truth.sh; export PATH=$HOME/.pixi/bin:$PATH DENOVO_GGO_GFF PYTHONDONTWRITEBYTECODE=1
RUN=${RUN:-$W/pages_runs_2026-12-29b}; export PAGES_RUNS=$RUN/comparison PAGES_DATA=$W PYTHONPATH=$W/r2609_mono_primed_contig_end/code/bench/denovo_eval; C=$PAGES_RUNS; F=$RUN/rest; mkdir -p $O/{gtf,score,step,tables}
row() { awk -F'\t' -v n=$2 '$1==n' $H/../../comparison/jobs/$1 | envsubst '$PAGES_DATA $PAGES_RUNS $HOME'; }
sp() { python3 $H/spliced.py "$1" "$2" || echo "FAILED $1"; }
for n in $(cut -f1 $H/../../comparison/jobs/samples.tsv); do
  IFS=$'\t' read _ t b _ REF _ < <(row samples.tsv $n); IFS=$'\t' read _ ST _ < <(row tools.tsv $n)
  X=$C/fair/$n; [ $n = A119b ] && X=$C/mm/a1; [ $n = OR6737 ] && X=$C/mm/or; g=$O/gtf/$n; mkdir -p $g $O/step/$n
  S=; case $n in A119b) S=a1 q=human;; HG002_kinnex.t2t) S=hg q=human;; OR6737) S=or q=gorilla;; GGO_KB3781_fib_mm) S=kb q=gorilla;; esac
  sp $C/runs/$n/def/x.final.gtf $g/off.gtf & sp $F/members/$n.gtf $g/lab.gtf & sp $REF $g/ref.gtf & sp $ST $g/st.gtf & sp $X/fl_par.isoforms.gtf $g/fl.gtf & sp $X/iq_sec/x/x.transcript_models.gtf $g/iq.gtf &
  [ -z "$S" ] || { sp $F/fam/$S/dna/x.final.gtf $g/dna.gtf & sp $F/fam/$S/dna/truth.gtf $g/truth.gtf & }; wait; cat $g/off.gtf $g/lab.gtf > $g/on.gtf
  python3 $H/effect.py $g/on.gtf $g/ref.gtf $O/step/$n/effect.json &
  unset LEDGER_REFSEQ; if [ $t != HSA ]; then r=$REF; [[ $r != *.gz ]] || { zcat $r > $g/whole.gtf; r=$g/whole.gtf; }; export LEDGER_REFSEQ=$r; fi
  A=(off=$g/off.gtf); if [ -n "$S" ]; then s=$O/score/$n; mkdir -p $s; A+=(dna=$g/dna.gtf); python3 $H/effect.py $g/dna.gtf $g/ref.gtf $s/effect.json &
    for a in base:$F/fam/$S/base/x.fam.copies.tsv after:$F/fam/$S/dna/x.fam.copies.tsv; do k=${a%%:*}; awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="n_exon")c=i; if(!c)exit 1} NR==1||$c>1' ${a#*:} > $g/$k.tsv && $RUN/bin/rustle pair-score --species $q --gtf $g/truth.gtf $g/$k.tsv > $s/$k.score 2>&1 || echo "FAILED pairs $n $k"; done; fi
  NP=60 python3 $W/r2605_family_members/ledger.py $b $O/step/$n/ledger.tsv "${A[@]}" on=$g/on.gtf StringTie=$g/st.gtf FLAIR=$g/fl.gtf IsoQuant=$g/iq.gtf 2> $O/step/$n/ledger.err; echo "$n ledger exit $? $SECONDS s"; wait
  [ -z "$S" ] || cp $O/step/$n/ledger.tsv $s/; rm -f $g/whole.gtf
done
python3 $H/2_tables.py $O/step $O/tables; echo "step exit $?"; python3 $H/4_after.py $O/score $O/tables/after.json; echo "after exit $?"
g=$O/gtf/A119b; python3 $H/3_loci.py $O/score/A119b/ledger.tsv $C/bam/A119b.bam $g/dna.gtf $g/on.gtf $g/fl.gtf $g/iq.gtf $g/st.gtf $g/after.tsv $HOME/data/chm13/chm13v2.0.fa $O/tables/loci.json; echo "loci exit $?"
python3 $H/7_families.py $C/bam/A119b.bam $g/dna.gtf $g/after.tsv $O/tables/families.json > $O/families.txt; echo "families exit $?"
python3 $H/6_similarity.py $F/members $F/fam $O/tables/similarity.json > $O/similarity.txt; echo "similarity exit $?"
python3 $H/typed.py $F/fam/a1/dna/x.final.gtf $C/bam/A119b.bam; echo "typed exit $?"; echo finished

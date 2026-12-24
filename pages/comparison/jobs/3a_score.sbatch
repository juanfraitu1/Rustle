#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00
# usage: sbatch -J STEM 3a_score.sbatch
# Everything the page needs from the Rustle runs ($PAGES_RUNS/runs/STEM/{pri,def}, 1_rustle.sbatch), scored as the page of 2026-12-08 was
# (score.sbatch, nobambu.sbatch, cat/score.sbatch, cat/sqanti.sbatch there; extra.sbatch + pools/pool.sbatch of artifact_refresh_2026-12-01), with
# def/x.final.gtf where those used tie/ or sec/. Other tools' GTFs are the same files. Output: $PAGES_RUNS/score/STEM/ (RefSeq) and score/STEM/cat/ (CAT).
#   tab1.txt, def.tab.txt : distinct chains / matches, sensitivity over the union WITHOUT bambu (views primary only, default seeding)
#   guided.txt, union.txt : guided view (union without bambu)      gcheck.txt : every tool with and without the guide, chains outside the guide by class (lib/gcheck.py)
#   g1 g2 g3              : gffcompare, same five datasets as before (bambu default is the last one and is cut off by build.py); g3 = def
#   def.loci.txt          : new loci of the default-seeding run (seeded_loci.py)       iqcut.txt : Rustle cut to IsoQuant's correct count (two samples)
#   sqanti/ARM, sqanti/cat/ARM : SQANTI3 6.1 of rustle_primary (pri/x.gtf), rustle_default (def/x.gtf), rustle_guided (RefSeq only);
#                            *_final = the same two on x.final.gtf (not on the page; kept for a switch)
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; A=$PAGES_RUNS; CR=$A/cat/ref; n=$SLURM_JOB_NAME; F=$J/lib
SP=$SQANTI_BIN; BASEPATH=$PATH
export PATH=$PAGES_PATH:$PATH
IFS=$'\t' read _ t b fa REF g < <(row samples.tsv $n)
IFS=$'\t' read _ ST FL IQ BD STG FLG IQGP IQG BG SUP < <(row tools.tsv $n)
BD=${BD%.gtf}.default.gtf; BG=${BG%.gtf}.default.gtf; CREF=$CR/$t.gtf; D=$A/runs/$n; O=$A/score/$n
[ -e $D/done ] && [ -s $BD ] && [ -s $BG ] && [ -s $CREF ] && [ -s $CR/$t.genes.gtf ] || { echo "missing input"; exit 1; }
rm -rf $O; mkdir -p $O/cat $O/sqanti/cat; cd $F
if [[ $REF == *.gz ]]; then zcat $REF > $TMPDIR/ref.gtf; else cp $REF $TMPDIR/ref.gtf; fi
for r in "$REF $O" "$CREF $O/cat"; do set -- $r
  python3 $PL/score.py $1 Rustle=$D/pri/x.final.gtf StringTie=$ST FLAIR=$FL IsoQuant=$IQ > $2/tab1.txt &
  python3 $PL/score.py $1 Rustle_def=$D/def/x.final.gtf Rustle_pri=$D/pri/x.final.gtf StringTie=$ST FLAIR=$FL IsoQuant=$IQ > $2/def.tab.txt &
done
pt=(); ptf=(); [ "$IQGP" != - ] && { pt=("IsoQuant guided pt=$IQGP"); ptf=($IQGP); }
python3 $PL/guide.py score $REF $g $SUP "ours de novo=$D/pri/x.final.gtf" "ours guided=$D/pri/x.guided.gtf" "StringTie -G=$STG" "FLAIR guided=$FLG" ${pt[@]+"${pt[@]}"} "IsoQuant guided default=$IQG" "bambu guided=$BG" > $O/guided.txt 2> $O/guided.err &
iqg=$IQG; [ "$IQGP" != - ] && iqg=$IQGP   # the IsoQuant guided arm the page shows
python3 $F/gcheck.py $REF $g "Rustle=$D/pri/x.final.gtf" "Rustle guided=$D/pri/x.guided.gtf" "StringTie=$ST" "StringTie -G=$STG" "FLAIR=$FL" "FLAIR guided=$FLG" "IsoQuant=$IQ" "IsoQuant guided=$iqg" > $O/gcheck.txt 2> $O/gcheck.err &
python3 $PL/guide.py union $REF $g $D/pri/x.guided.gtf $STG $FLG ${ptf[@]+"${ptf[@]}"} $IQG > $O/union.txt 2> $O/union.err &
python3 $F/seeded_loci.py $REF $D/def/x.final.gtf $D/pri/x.final.gtf $ST $FL $O/def.loci.tsv > $O/def.loci.txt 2> $O/def.loci.err &
case $n in OR6737|A119b) python3 $F/iqcut.py $REF $D/pri/x.final.gtf $IQ > $O/iqcut.txt 2> $O/iqcut.err & ;; esac
gc() { d=$1; r=$2; shift 2; mkdir -p $d; ln -s $r $d/ref.gtf; for kv in "$@"; do ln -s ${kv#*=} $d/${kv%%=*}.gtf; done; (cd $d && gffcompare -r ref.gtf -o cmp $(ls *.gtf | grep -v '^ref.gtf$' | sort -r) > log 2>&1); }
for r in "$TMPDIR/ref.gtf $O" "$CREF $O/cat"; do set -- $r
  gc $2/g1 $1 rustle=$D/pri/x.final.gtf stringtie=$ST flair=$FL isoquant=$IQ bambu=$BD &
  gc $2/g3 $1 rustle_default_seeding=$D/def/x.final.gtf stringtie=$ST flair=$FL isoquant=$IQ bambu=$BD &
done
gc $O/g2 $TMPDIR/ref.gtf rustle_guided=$D/pri/x.guided.gtf stringtie_G=$STG flair_guided=$FLG isoquant_guided=$IQG bambu_guided=$BG &
one() { S=$1; python3 $PL/prep.py $3 $S/$2.in.gtf 2> $S/$2.prep.log && (cd $S && PATH=$SP:$BASEPATH sqanti3_qc.py --isoforms $S/$2.in.gtf --refGTF $4 --refFasta $fa --report skip -t 7 -d $S/$2 -o x > $S/$2.log 2>&1); echo "$S/$2 exit $? $SECONDS s"; rm -f $S/$2.in.gtf; }
for r in "$TMPDIR/ref.gtf $O/sqanti" "$CR/$t.genes.gtf $O/sqanti/cat"; do set -- $r
  one $2 rustle_primary $D/pri/x.gtf $1 & one $2 rustle_default $D/def/x.gtf $1 & one $2 rustle_primary_final $D/pri/x.final.gtf $1 & one $2 rustle_default_final $D/def/x.final.gtf $1 &
done
one $O/sqanti rustle_guided $D/pri/x.guided.gtf $TMPDIR/ref.gtf &
wait; cat $O/tab1.txt $O/def.tab.txt $O/cat/tab1.txt $O/cat/def.tab.txt $O/union.txt $O/def.loci.txt; grep -A3 "^arm" $O/guided.txt
ok=1; for x in tab1 def.tab cat/tab1 cat/def.tab union guided gcheck def.loci; do [ -s $O/$x.txt ] || { echo "EMPTY $x"; ok=0; }; done
case $n in OR6737|A119b) [ -s $O/iqcut.txt ] || { echo "EMPTY iqcut"; ok=0; };; esac
for x in g1 g2 g3 cat/g1 cat/g3; do [ "$(grep -c 'Summary for dataset' $O/$x/cmp.stats)" = 5 ] || { echo "BAD $x"; ok=0; }; done
[ "$(ls $O/sqanti/*/x_classification.txt | wc -l)" = 5 ] && [ "$(ls $O/sqanti/cat/*/x_classification.txt | wc -l)" = 4 ] || { echo "BAD sqanti"; ok=0; }
[ $ok = 1 ] && touch $O/done; echo "end $SECONDS s ok=$ok"

#!/bin/bash
# 3c_mm_score.sh a1|or (run from jobs/; 2b_tools_mm.sbatch ends with it; rerun it alone after new Rustle runs): Y-ampliconic families copy by copy (toolcompare.py), exact RefSeq chains at those genes (yag_chains.py), whole-sample table (score.py)
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; O=$J/lib; n=$1; A=$PAGES_RUNS; D=$A/mm/$n
[ -z "$RUSTLE_ENV" ] || source $RUSTLE_ENV; export PATH=$PAGES_PATH:$PATH RUSTLE_REPO; : "${DENOVO_GGO_GFF:?gorilla RefSeq GFF3 (GGO_genomic.gff)}"; export DENOVO_GGO_GFF
case $n in a1) s=A119b; sp=human; y=chrY;; or) s=OR6737; sp=gorilla; y=NC_073248.2;; esac
IFS=$'\t' read _ t b fa REF g < <(row samples.tsv $s)
IFS=$'\t' read _ ST FL IQ _ < <(row tools.tsv $s)
arms=("Rustle_primary=$A/runs/$s/pri/x.final.gtf" "Rustle_default=$A/runs/$s/def/x.final.gtf" "StringTie=$ST" "FLAIR=$D/fl.isoforms.gtf" "FLAIR_paralogs=$D/fl_par.isoforms.gtf" "IsoQuant=$IQ" "IsoQuant_secondary=$D/iq_sec/x/x.transcript_models.gtf")
for a in "${arms[@]}"; do [ -s "${a#*=}" ] || { echo "MISSING $a"; exit 1; }; done
python3 $O/yag_genes.py $sp $REF $y > $D/yag.genes.tsv || exit 1
# copies.tsv holds the Y-ampliconic families only, so its ALL row is theirs (human: protein-coding CAT copies by symbol, as famtruth.YAGS)
if [ $sp = gorilla ]; then awk -F'\t' 'BEGIN{print "target\tclass\tgene"} {print $1"\tyag\t"$2}' $D/yag.genes.tsv > $D/targets.tsv
else (cd $RUSTLE_REPO/bench/denovo_eval && python3 -c "
import re, famtruth as F
print('target\tclass\tgene')
for g, d in F.load_cat().items():
    for k, p in F.YAGS.items():
        if re.match(p, d['name']) and d['biotype'] == 'protein_coding': print(k, 'yag', g, sep='\t')") > $D/targets.tsv; fi
[ "$(wc -l < $D/targets.tsv)" -gt 5 ] || { echo "BAD targets"; exit 1; }; tg=(--targets $D/targets.tsv)
(cd $RUSTLE_REPO/bench/denovo_eval && python3 toolcompare.py --species $sp ${tg[@]+"${tg[@]}"} "${arms[@]}") > $D/copies.tsv 2> $D/copies.err
python3 $O/yag_chains.py $REF $D/yag.genes.tsv "${arms[@]}" > $D/chains.tsv
(cd $O && python3 score.py $REF "${arms[@]}" "-FLAIR_page=$FL") > $D/whole.txt
cat $D/copies.tsv $D/chains.tsv $D/whole.txt

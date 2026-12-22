#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 0:15:00 -J soto_tab
# Step 2: every table of ../tables that depends on a Rustle run, from the assemblies of step 1 (about 2 min after the assemblies exist).
# sbatch 2_tables.sbatch [OUTDIR]   (default ../tables; submit from this folder)
set -euo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${SOTO_CONFIG:-$here/config.sh}"; export PYTHONDONTWRITEBYTECODE=1
out=$(realpath -m "${1:-$here/../tables}"); T=$here/../tables/truth; mkdir -p "$out"; for f in a1/x.final.gtf hg/x.final.gtf a1pri/x.final.gtf a1pri/x.gtf a1pri/x.polish_reasons.tsv; do [ -s "$RUN/$f" ] || { echo "missing $RUN/$f"; exit 1; }; done
bash "$here/reduce.sh" "$out" > "$out/reduce.log" 2>&1 &
arms=(Rustle_primary=$RUN/a1pri/x.final.gtf Rustle_today=$RUN/a1/x.final.gtf StringTie=$STRINGTIE_GTF FLAIR=$FLAIR_GTF FLAIR_paralogs=$FLAIR_PARALOGS_GTF IsoQuant=$ISOQUANT_GTF IsoQuant_secondary=$ISOQUANT_SECONDARY_GTF)
# family copies with a spliced transcript, per tool (toolcompare.py of the Rustle repository), and single-exon copies (sexcopies.py)
for s in compara random hand; do (cd "$RUSTLE/bench/denovo_eval"; python3 toolcompare.py --species human --targets "$T/t_$s.tsv" "${arms[@]}" > "$out/copies.$s.tsv") & python3 "$here/sexcopies.py" "$T/t_$s.tsv" "${arms[@]}" > "$out/sex.$s.tsv" & done
# why Rustle lacks a single-exon copy another tool models (the label Rustle_default_1218 is the name sexledger.py expects for the default run)
python3 "$here/sexledger.py" "$T/t_compara.tsv" "$RUN/a1pri/x" "Rustle_default_1218=$RUN/a1/x.final.gtf" "${arms[@]:2}" > "$out/ledger.tsv" 2> "$out/ledger.err" &
# per family gene: reads by direction and found / not found per tool (numbers quoted in the text: 784 of 807 ...)
NP=24 python3 "$here/ledger.py" "$BAM_A119B" "$out/reads.tsv" "default=$RUN/a1pri/x.final.gtf" "with=$RUN/a1/x.final.gtf" "${arms[@]:2}" &
# whole-sample RefSeq rows of the Multicopy tab
for a in a1pri:primary a1:default; do ( d=$RUN/gffcompare_${a#*:}; mkdir -p "$d"; cd "$d"; ln -sf "$RUN/${a%:*}/x.final.gtf" q.gtf; gffcompare -r "$REFSEQ_GTF" -o gc q.gtf > log 2>&1; grep -v "^#" gc.stats > "$out/gffcompare.${a#*:}.stats" ) & done
wait; echo "all done $SECONDS s"; tail -qn1 "$out"/copies.*.tsv "$out"/sex.*.tsv; cat "$out/ledger.err" "$out/cells.tsv"; python3 "$here/total.py" "$out/reads.tsv"; grep -h "Transcript level\|Matching transcripts\|Missed loci\|Intron level" "$out"/gffcompare.*.stats

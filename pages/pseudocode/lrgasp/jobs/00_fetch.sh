#!/bin/bash
# 00_fetch.sh: public LRGASP files (consortium site named in the paper's Data availability) and the ENCODE cDNA-PacBio replicates, into $LRGASP_DATA.
# NOT fetched here, placed by hand for the published page (see HOWTO): fig/Challenge1_Figures_Data, sim/ (simulated reads, truth, counts),
# supp/M11-M14.xlsx (paper Supplementary Data 8-11), x/ (simulation counts), qref/ (v38_sirvs.gtf, sirv_ids.txt, ercc_ids.txt),
# the unpacked ref/grch38.fa, ref/grcm39.fa, ref/v38.gtf, ref/vM27.gtf, ref/mouse.refTSS_v3.1.mm10.bed, and the WTC11 / mouse ES reads of 01_map.sbatch.
B=https://cgl.gi.ucsc.edu/data/LRGASP; cd "${LRGASP_DATA:?}" && mkdir -p ref eval sub reads
g() { [ -s "$2" ] || { curl -sfL --retry 3 -o "$2.part" "$1" && mv "$2.part" "$2"; } || echo "FAILED $1"; }
for f in lrgasp_grch38_sirvs.fasta.gz lrgasp_grcm39_sirvs.fasta.gz lrgasp_gencode_v38_sirvs.gtf.gz lrgasp_gencode_vM27_sirvs.gtf.gz lrgasp_sirvs4.gtf.gz; do g $B/data/references/$f ref/$f; done
for f in CAGE_WTC11.all_reps.bed QuantSeq_ES.all_reps.bed QuantSeq_WTC11.all_reps.bed human.refTSS_v3.1.hg38.bed mouse.refTSS_v3.1.mm39.bed polyA.list.txt lrgasp_gencode_v39_annotation_sirvs.human.gtf lrgasp_gencode_vM28_sirvs.mouse.gtf; do g $B/data/references/updated_references/$f ref/$f; done
for s in WTC11:wtc11 ES:es; do for r in 1 2 3; do g $B/data/references/updated_references/coverage_${s%:*}/${s#*:}_rep${r}SJ.out.tab ref/${s#*:}_rep${r}SJ.out.tab; done; done
for t in Bambu Brooks CRG IsoTools JHU_Pertea Mandalorion NIEHS Ritchie SPBU Spectra TALON_LAPA; do g $B/results/Challenge1/${t}_challenge1_evaluation.tar.gz eval/$t.c1.tar.gz; done   # unpack each into eval/
for t in Bambu Birol SPBU; do g $B/results/Challenge3/${t}_challenge3_evaluation.tar.gz eval/$t.c3.tar.gz; done
g $B/submissions/IsoTools.tar.gz sub/IsoTools.tar.gz   # unpack into sub/ (check of the scoring port)
# WTC11 reps 1-3, H1-mix 1-3, H1-hESC 1-3, H1-DE 1-3 (LRGASP data matrix)
for a in ENCFF563QZR ENCFF370NFS ENCFF245IPA ENCFF525JUC ENCFF743MYM ENCFF372YUA ENCFF853OFP ENCFF400BQQ ENCFF436GKZ ENCFF712CBL ENCFF731HST ENCFF235QXW; do g https://www.encodeproject.org/files/$a/@@download/$a.fastq.gz reads/$a.fastq.gz; done
echo "done $SECONDS s"; du -sh ref eval sub reads

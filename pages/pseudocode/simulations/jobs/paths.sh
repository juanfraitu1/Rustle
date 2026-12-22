# paths.sh SET: sourced after config.sh; reads the sets.tsv line of SET and fills in the defaults under $RUN/other/SET.
IFS=$'\t' read -r n BAM FA REF KEEP GP SUP ST IQ FL STG IQG FLG < <(row "$1"); [ -n "${BAM:-}" ] || { echo "no line for $1 in $SETS"; exit 2; }
O=$RUN/other/$n; d() { [ "$1" = - ] && echo "$2" || echo "$1"; }
GP=$(d $GP $O/g); SUP=$(d $SUP $O/support.tsv)
ST=$(d $ST $O/st_dn.gtf); IQ=$(d $IQ $O/iq_dn/x/x.transcript_models.gtf); FL=$(d $FL $O/fl_dn.isoforms.gtf)
STG=$(d $STG $O/st_gd.gtf); IQG=$(d $IQG $O/iq_gd/x/x.transcript_models.gtf); FLG=$(d $FLG $O/fl_gd.isoforms.gtf)

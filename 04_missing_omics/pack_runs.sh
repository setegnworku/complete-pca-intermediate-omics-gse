#!/usr/bin/bash
# Read-only packer for the missing-omics runs of data sets 11-20 (10-70% missing). Runs on the cluster that holds the runs:
#   ssh <cluster> 'bash -s' < pack_runs.sh > pack.tar.gz
# (with two clusters: one package per cluster, each unpacked into its own folder; collect_ds11to20.py reads them all).
# It writes nothing in the work directory: it copies into a temporary folder, streams a tar.gz to stdout and deletes the folder.
# Contents, for every FINISHED run of data sets 11-20 (result file nngblup_rep<r>_<tag>.txt exists):
#   ebv/<tag>_EBV_NonLinear.txt       JWAS posterior means (copied as is)
#   result_files/<tag>.txt            JWAS result file (copied as is)
#   manifest.csv                      tag, md5 of both files, complete rows / columns of MCMC_samples_EBV_NonLinear.txt,
#                                     the log that wrote the result (RESULT_WRITTEN line), job, julia_exit, wall_sec,
#                                     peak_rss_kB, node, ARM3_PR_SCALING line (scaled complete PCA only)
#   tbv/data<r>_tbv_m.txt, md5_inputs.txt   true omics-mediated BV of data sets 11-20 and md5 of the masks used
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
# -----------------------------------------------------------
set -u
B=$WORK
J=$B/jwas_experiment
T=$(mktemp -d)
mkdir -p $T/ebv $T/result_files $T/tbv
echo "tag,ebv_md5,result_md5,trace_rows,trace_cols,log,job,julia_exit,wall_sec,peak_rss_kB,node,pr_scaling" > $T/manifest.csv
for f in $(ls $J/results | grep -E "^nngblup_rep(1[1-9]|20)_feat.*\.txt$"); do
  t=${f#nngblup_}; t=${t%.txt}; d=$J/results/mcmc_$t
  cp -p $J/results/$f $T/result_files/$t.txt
  cp -p $d/EBV_NonLinear.txt $T/ebv/${t}_EBV_NonLinear.txt
  tr=$(awk -F, 'NR==1{nc=NF} NR>1 && NF==nc{n++} END{print n+0 "," nc}' $d/MCMC_samples_EBV_NonLinear.txt)
  L=""; for l in $(grep -l "RESULT_WRITTEN: .*results/$f\$" $J/logs/*.out 2>/dev/null); do grep -q "julia_exit=0" $l && L=$l; done
  if [ -n "$L" ]; then
    job=$(basename $L .out); job=${job##*_}
    ex=$(grep -o "julia_exit=[0-9]*" $L | tail -1 | cut -d= -f2)
    ws=$(grep -o "wall_sec=[0-9]*" $L | tail -1 | cut -d= -f2)
    rss=$(grep -o "peak_rss_kB=[0-9]*" $L | tail -1 | cut -d= -f2)
    nd=$(grep -o "^node=[^ ]*" $L | head -1 | cut -d= -f2)
    sc=$(grep -o "ARM3_PR_SCALING p_orig=[0-9]* r=[0-9]* scale=[0-9.eE+-]*" $L | head -1 | sed "s/ARM3_PR_SCALING //; s/ /;/g")
  else job=""; ex=""; ws=""; rss=""; nd=""; sc=""; fi
  echo "$t,$(md5sum < $T/ebv/${t}_EBV_NonLinear.txt | cut -c1-32),$(md5sum < $T/result_files/$t.txt | cut -c1-32),$tr,$(basename "$L"),$job,$ex,$ws,$rss,$nd,$sc" >> $T/manifest.csv
done
for r in 11 12 13 14 15 16 17 18 19 20; do cp -p $B/pca_experiment/data/data$r/tbv_m.txt $T/tbv/data${r}_tbv_m.txt; done
( cd $T/tbv && md5sum *.txt; cd $J/masks && md5sum $(ls | grep -E "^missingIndex\.rep(1[1-9]|20)\.pct0\.[0-9][0-9]z\.txt$") ) > $T/md5_inputs.txt
hostname > $T/host.txt
tar -czf - -C $T .
rm -rf $T

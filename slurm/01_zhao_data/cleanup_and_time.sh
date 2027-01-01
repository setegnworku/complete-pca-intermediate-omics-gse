#!/bin/bash
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
# -----------------------------------------------------------
# After a benchmark job: keep only EBV_NonLinear.txt in its MCMC folder (plus the result txt),
# remove the temporary GRM csv, and append SLURM timing/memory to results/slurm_timings.txt.
# Usage: bash cleanup_and_time.sh <jobid> <featureset>
source /etc/profile 2>/dev/null; B=$WORK/runtime_benchmark/results
J=$1; F=$2
D=$B/mcmc_rep1_feat${F}_pct0.00
sleep 60; /usr/bin/sacct -j $J -n -P --format=JobID,JobName,State,Elapsed,ElapsedRaw,MaxRSS,NodeList,Start,End >> $B/slurm_timings.txt
if [ -f "$D/EBV_NonLinear.txt" ] && [ -f "$B/nngblup_rep1_feat${F}_pct0.00.txt" ]; then
  du -sh "$D" | sed "s/^/before_cleanup /" >> $B/cleanup_log.txt
  find "$D" -type f ! -name EBV_NonLinear.txt -delete
  find "$D" -mindepth 1 -type d -empty -delete
  rm -f "$B/GRM_data1_feat${F}.csv"
  echo "cleaned $F (job $J) $(date)" >> $B/cleanup_log.txt
else
  echo "NOT cleaned $F (job $J): EBV_NonLinear.txt or result file missing $(date)" >> $B/cleanup_log.txt
fi

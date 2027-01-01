#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
#SBATCH --cpus-per-task=4
#SBATCH --time=72:00:00
#SBATCH -o ../logs/%x_%j.out
#SBATCH -e ../logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
JULIA=${JULIA:-$HOME/julia-1.6.7/bin/julia}       # Julia 1.6.7
# -----------------------------------------------------------
# Scaled complete PCA (Table 4, 50% and 70% missing): as run_missing_obs.slurm (md5 46569be7) but runs nngblup_features_pr.jl (PC-node G and R x p/r)
# and uses its '_pr' output names. Original header:
# COPY FOR THE SECOND CLUSTER: identical to run_missing_obs_pr.slurm except the partition (node given with -w).
# NN-MM with nngblup_features.jl (unchanged copy, md5 cc2668b4) on complete PCA from the individuals with omics
# (pca/obs<pctstring>, made by pca_observed.jl). The PC scores of the masked training individuals are missing and are
# sampled by JWAS, as the omics were in the earlier original-feature runs. Same settings as those runs: 4 threads,
# 5,000 iterations, seed 123, fixed variances, no burn-in, thin 1.
# Memory: GNU time is not installed on this node, so the resident memory of the julia process is sampled every 15 s
# (../logs/mem_<jobname>_<jobid>.txt: seconds since start, RSS in kB) and the peak is printed at the end.
# After a successful run only EBV_NonLinear.txt and MCMC_samples_EBV_NonLinear.txt are kept in the MCMC folder.
# Role "smoke": the result file and the MCMC folder are moved to results/smoke/, so they cannot be taken for a full run.
# Usage, from $WORK/jwas_experiment/scripts:
#   sbatch -J <name> run_missing_obs_pr.slurm <rep> <pctstring> <chain_length> <smoke|full>
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
B=$WORK/jwas_experiment
REP=$1; PCT=$2; CHAIN=$3; ROLE=$4; FS=obs$PCT
MEMLOG=$B/logs/mem_${SLURM_JOB_NAME}_${SLURM_JOBID}.txt
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID rep=$REP featureset=$FS pct=$PCT chain=$CHAIN role=$ROLE start=$(date)"
T0=$(date +%s)
$JULIA --project=$B/JWASenv16 $B/scripts/nngblup_features_pr.jl "$REP" "$FS" "$CHAIN" "$PCT" &
pid=$!
peak=0
while kill -0 $pid 2>/dev/null; do
  rss=$(ps -o rss= -p $pid 2>/dev/null | tr -d ' ')
  if [ -n "$rss" ]; then
    echo "$(( $(date +%s) - T0 )) $rss" >> "$MEMLOG"
    [ "$rss" -gt "$peak" ] && peak=$rss
  fi
  sleep 15
done
wait $pid
status=$?
echo "julia_exit=$status end=$(date) wall_sec=$(( $(date +%s) - T0 )) peak_rss_kB=$peak (sampled every 15 s)"
D=$B/results/mcmc_rep${REP}_feat${FS}_pr_pct${PCT}
R=$B/results/nngblup_rep${REP}_feat${FS}_pr_pct${PCT}.txt
if [ $status -eq 0 ] && [ -f "$R" ] && [ -f "$D/MCMC_samples_EBV_NonLinear.txt" ]; then
  echo "before_cleanup $(du -sh "$D" | cut -f1) $(ls "$D" | wc -l) files"
  find "$D" -type f ! -name EBV_NonLinear.txt ! -name MCMC_samples_EBV_NonLinear.txt -delete
  rm -f "$B/data/GRM_data${REP}_feat${FS}_pr.csv"
  echo "after_cleanup $(du -sh "$D" | cut -f1)"
  if [ "$ROLE" = smoke ]; then
    mkdir -p "$B/results/smoke"
    mv "$R" "$D" "$B/results/smoke/"
    echo "smoke outputs moved to $B/results/smoke/"
  fi
else
  echo "NOT_CLEANED (result file or trace missing)"
fi

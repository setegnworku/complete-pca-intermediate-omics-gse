#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
#SBATCH --cpus-per-task=2
#SBATCH --time=01:00:00
#SBATCH -o ../logs/%x_%j.out
#SBATCH -e ../logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
JULIA=${JULIA:-$HOME/julia-1.6.7/bin/julia}       # Julia 1.6.7
# -----------------------------------------------------------
# As run_prep_obs.slurm (md5 01af4436), but ONE job loops over
# data sets 1-10, so it needs one CPU slot only (the per-user CPU limit is reached). pca_observed.jl (md5 7dce58d1) unchanged.
# Usage, from $WORK/jwas_experiment/scripts:
#   sbatch -J obsprep70 run_prep_obs_all.slurm 0.70z      (the paper uses 10, 30, 50 and 70% only)
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
B=$WORK
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID levels=$* start=$(date)"
fail=0
for r in 1 2 3 4 5 6 7 8 9 10; do
  $JULIA $B/jwas_experiment/scripts/pca_observed.jl $B $r "$@"
  s=$?; echo "data$r julia_exit=$s"; [ $s -ne 0 ] && fail=1
done
echo "all_done fail=$fail end=$(date)"

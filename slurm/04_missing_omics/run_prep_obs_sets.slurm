#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH -o ../logs/%x_%j.out
#SBATCH -e ../logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
JULIA=${JULIA:-$HOME/julia-1.6.7/bin/julia}       # Julia 1.6.7
# -----------------------------------------------------------
# Data sets 11-20: as run_prep_obs_all.slurm, but with the data sets given as the first argument (comma-separated) instead of
# the fixed loop over 1-10. pca_observed.jl (md5 7dce58d1) unchanged: PCA from the individuals with omics, all nonzero PCs,
# masked rows written as NaN, checks in check_obs.csv.
# Usage, from $WORK/jwas_experiment/scripts:
#   sbatch -J obsprep_ds11to20 run_prep_obs_sets.slurm 11,12,13,14,15,16,17,18,19,20 0.10z 0.30z 0.50z 0.70z
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
B=$WORK
SETS=$1; shift
[ "$(md5sum < $B/jwas_experiment/scripts/pca_observed.jl | cut -c1-8)" = 7dce58d1 ] || { echo "pca_observed.jl md5 is not 7dce58d1"; exit 1; }
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID sets=$SETS levels=$* start=$(date)"
fail=0
for r in ${SETS//,/ }; do
  $JULIA $B/jwas_experiment/scripts/pca_observed.jl $B $r "$@"
  s=$?; echo "data$r julia_exit=$s"; [ $s -ne 0 ] && fail=1
done
echo "all_done fail=$fail end=$(date)"

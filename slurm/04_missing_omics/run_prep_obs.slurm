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
# PCA from the individuals with omics (pca_observed.jl) for one data set and the given missing levels.
# Usage, from $WORK/jwas_experiment/scripts:
#   sbatch -J obsprep<rep> run_prep_obs.slurm <rep> <pctstring> [<pctstring> ...]
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
B=$WORK
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID args=$* start=$(date)"
$JULIA $B/jwas_experiment/scripts/pca_observed.jl $B "$@"
echo "julia_exit=$? end=$(date)"

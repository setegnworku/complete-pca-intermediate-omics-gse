#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
##SBATCH -w <node>   # the benchmark pinned all five runs to one node; set a node name and remove one '#'
#SBATCH --cpus-per-task=4
#SBATCH --time=30:00:00
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
JULIA=${JULIA:-$HOME/julia-1.6.7/bin/julia}       # Julia 1.6.7
# -----------------------------------------------------------
# Runtime benchmark for Paper 1: one replicate, complete omics (pct 0.00), same script/env/chain as the
# original runs, all on one node. Usage: sbatch -J <name> --mem=<M> run_bench.slurm <rep> <featureset> <chain>
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID start=$(date +%s) $(date)"
$JULIA --project=$WORK/jwas_experiment/JWASenv16 nngblup_features_bench.jl "$1" "$2" "$3" 0.00
echo "end=$(date +%s) $(date)"

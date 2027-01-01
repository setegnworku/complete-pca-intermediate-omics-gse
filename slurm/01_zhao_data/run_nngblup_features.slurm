#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
#SBATCH -J jwas_nngblup_feat
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH -o jwas_output_%j.out
#SBATCH -e jwas_error_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
JULIA=${JULIA:-$HOME/julia-1.6.7/bin/julia}       # Julia 1.6.7
# -----------------------------------------------------------

# Usage: sbatch run_nngblup_features.slurm <rep> <featureset> <chain_length> [pctstring]
#   featureset : "full" or one of "25","50","75","95","100" (selects pca/<featureset>)
#   e.g. sbatch run_nngblup_features.slurm 1 full 5000
#        sbatch run_nngblup_features.slurm 1 25   5000

export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

SCRIPT_DIR="$SLURM_SUBMIT_DIR"
JWAS_DIR="$SCRIPT_DIR/.."

mkdir -p "$JWAS_DIR/results"

JULIA_BIN="$JULIA"

echo "Job ID: $SLURM_JOBID"
echo "Running on: $SLURMD_NODENAME"
echo "CPUs per task: $SLURM_CPUS_PER_TASK"
echo "julia binary: $JULIA_BIN ($($JULIA_BIN --version))"
echo "Started at: $(date)"
echo

REP="$1"
FEATURESET="$2"
CHAIN="$3"
PCT="${4:-0.00}"

echo "Starting nngblup_features.jl (rep=$REP featureset=$FEATURESET chain=$CHAIN pct=$PCT)..."
stdbuf -oL -eL "$JULIA_BIN" --project="$JWAS_DIR/JWASenv16" "$SCRIPT_DIR/nngblup_features.jl" "$REP" "$FEATURESET" "$CHAIN" "$PCT"

echo "Finished at: $(date)"

#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
#SBATCH --cpus-per-task=4
#SBATCH --time=48:00:00
#SBATCH -o ../logs/%x_%j.out
#SBATCH -e ../logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
JULIA=${JULIA:-$HOME/julia-1.6.7/bin/julia}       # Julia 1.6.7
# -----------------------------------------------------------
# Paper 1, NN-MM on data sets 11-20 of Zhao et al. (2022): the same script (nngblup_features.jl, unchanged copy),
# Julia environment, settings (4 threads, 5,000 iterations, seed 123, fixed variances) as data sets 1-10.
# After a successful run, only EBV_NonLinear.txt and MCMC_samples_EBV_NonLinear.txt are kept in the MCMC folder
# (the per-node sample files are deleted to save disk), and the temporary GRM csv is removed.
# Usage, from $WORK/jwas_experiment/scripts:
#   sbatch -J z<rep>_<featureset> --mem=<M> run_zhao20.slurm <rep> <featureset> <chain_length>
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
B=$WORK/jwas_experiment
REP=$1; FS=$2; CHAIN=$3
TIMER=""; [ -x /usr/bin/time ] && TIMER="/usr/bin/time -v"   # GNU time is not installed on every cluster
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID rep=$REP featureset=$FS chain=$CHAIN start=$(date)"
$TIMER $JULIA --project=$B/JWASenv16 $B/scripts/nngblup_features.jl "$REP" "$FS" "$CHAIN" 0.00
status=$?
echo "julia_exit=$status end=$(date)"
D=$B/results/mcmc_rep${REP}_feat${FS}_pct0.00
R=$B/results/nngblup_rep${REP}_feat${FS}_pct0.00.txt
if [ $status -eq 0 ] && [ -f "$R" ] && [ -f "$D/MCMC_samples_EBV_NonLinear.txt" ]; then
  echo "before_cleanup $(du -sh "$D" | cut -f1) $(ls "$D" | wc -l) files"
  find "$D" -type f ! -name EBV_NonLinear.txt ! -name MCMC_samples_EBV_NonLinear.txt -delete
  rm -f "$B/data/GRM_data${REP}_feat${FS}.csv"
  echo "after_cleanup $(du -sh "$D" | cut -f1)"
else
  echo "NOT_CLEANED (result file or trace missing)"
fi

#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=48:00:00
#SBATCH -o ../logs/%x_%j.out
#SBATCH -e ../logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
BARLEY_DATA=${BARLEY_DATA:-$HOME/barley_guo2023}  # Mendeley deposit of Guo et al. (doi:10.17632/s3s4ft92wj.1)
BLUPF90=${BLUPF90:-blupf90+}                      # BLUPF90+ (version 2.63 was used)
# -----------------------------------------------------------
# Truncated PCA, barley (Table 3; copy of run_step.slurm with GNU time added). Runs the given steps in order:
#   sbatch -J p31_FS run_p31.slurm FS prep pc95:fixed pc75:fixed pc50:fixed
# Each step: "prep", or "<scenario>:<fixed|reml>" (masking g = Guo's MGBLUPg). Table 3 uses mode fixed only.
source $HOME/miniconda3/etc/profile.d/conda.sh   # CLUSTER-SPECIFIC: R 4.3.1 and BLUPF90 environment
conda activate Rconda   # CLUSTER-SPECIFIC: R 4.3.1 and BLUPF90 environment
export LD_LIBRARY_PATH=$HOME/miniconda3/envs/blupf90env/lib:$LD_LIBRARY_PATH   # CLUSTER-SPECIFIC: R 4.3.1 and BLUPF90 environment
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
BASE=$WORK/barley_truncation
cd $BASE/code
T=$1; shift
for STEP in "$@"; do
  if [ "$STEP" = prep ]; then
    /usr/bin/time -v -o $BASE/logs/time_${T}_prep.txt Rscript barley_p31.R prep $T $BASE/results $BARLEY_DATA $BLUPF90
  else
    S=${STEP%%:*}; V=${STEP##*:}
    /usr/bin/time -v -o $BASE/logs/time_${T}_${S}_${V}.txt Rscript barley_p31.R scenario $T $BASE/results $BARLEY_DATA $BLUPF90 $S g $V
  fi
  echo "== $T $STEP exit=$? $(grep -h 'Elapsed (wall\|Maximum resident' $BASE/logs/time_${T}_*${STEP%%:*}*${STEP##*:}*.txt 2>/dev/null | tr '\n' ' ')"
done

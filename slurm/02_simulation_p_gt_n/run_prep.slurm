#!/bin/bash
#SBATCH --partition=<partition>                 # CLUSTER-SPECIFIC: partition
##SBATCH --exclude=<node>                      # CLUSTER-SPECIFIC (the runs avoided one node)
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
# Table 2 populations: simulate one population (AlphaSimR devel 2.1.0.9023, commit 96d589f0) and prepare the NN-MM
# inputs (original features and complete PCA), for a list of P:SEED pairs run one after the other.
# 400 training + 100 validation animals, 2 CPUs, GNU time; the md5 of each saved population (subsample.rds) is printed.
# Seeds: ../../02_simulation_p_gt_n/seeds.csv (seed = replicate number). The paper uses p = 500, 1,000, 1,500 and 2,000.
# A third step that is not used in the paper was removed.
# Usage: sbatch -J sp_prep run_prep.slurm 500:1 500:2 500:3 1000:1 ...
set -uo pipefail
BASE=${BASE:-$HOME/complete-pca-work/p_gt_n}                                   # CLUSTER-SPECIFIC: work directory
CODE=${CODE:-$HOME/complete-pca-intermediate-omics-gse/02_simulation_p_gt_n}       # CLUSTER-SPECIFIC: this repository
ASR=${ASR:-$HOME/R/asr_devel}                    # CLUSTER-SPECIFIC: R library with AlphaSimR 2.1.0.9023 (commit 96d589f0)
RS=${RS:-Rscript}                                # CLUSTER-SPECIFIC: R 4.3.1
mkdir -p $BASE/logs
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
cd $CODE
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID start=$(date)"
lscpu | grep "Model name"
FAIL=0
for PS in "$@"; do
  P=${PS%%:*}; SEED=${PS##*:}
  POP=$BASE/pop/p$P/seed$SEED; DAT=$BASE/data/p$P/seed$SEED; RES=$BASE/results/p$P/seed$SEED
  mkdir -p $POP $DAT $RES
  echo "== p=$P seed=$SEED $(date)"
  R_LIBS=$ASR $RS -e 'cat("AlphaSimR", as.character(packageVersion("AlphaSimR")), "\n")' > $POP/alphasimr_version.txt
  if R_LIBS=$ASR /usr/bin/time -v $RS simulate_c3.R $POP $SEED $P 400 100 > $POP/simulate.log 2> $POP/simulate.time \
     && /usr/bin/time -v -o $BASE/logs/time_prep_p${P}_seed$SEED.txt $RS prep_c3.R $POP/subsample.rds $DAT; then
    tail -n 1 $POP/simulate.log; md5sum $POP/subsample.rds
  else
    echo "FAILED p=$P seed=$SEED"; FAIL=1
  fi
done
echo "end=$(date)"
exit $FAIL

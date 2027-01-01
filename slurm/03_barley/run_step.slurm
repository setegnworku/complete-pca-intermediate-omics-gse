#!/usr/bin/bash -l
#SBATCH -p <partition>                         # CLUSTER-SPECIFIC: partition
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
BARLEY_DATA=${BARLEY_DATA:-$HOME/barley_guo2023}  # Mendeley deposit of Guo et al. (doi:10.17632/s3s4ft92wj.1)
BLUPF90=${BLUPF90:-blupf90+}                      # BLUPF90+ (version 2.63 was used)
# -----------------------------------------------------------
# Usage: sbatch -J <name> run_step.slurm prep <trait>
#        sbatch -J <name> run_step.slurm scenario <trait> <full|pc_complete|pc99> <g|gm>
# Table 3 uses the scenarios full and pc_complete with masking g (Guo's MGBLUPg) only.
source $HOME/miniconda3/etc/profile.d/conda.sh   # CLUSTER-SPECIFIC: R 4.3.1 and BLUPF90 environment
conda activate Rconda   # CLUSTER-SPECIFIC: R 4.3.1 and BLUPF90 environment
export LD_LIBRARY_PATH=$HOME/miniconda3/envs/blupf90env/lib:$LD_LIBRARY_PATH   # CLUSTER-SPECIFIC: R 4.3.1 and BLUPF90 environment
BASE=$WORK/barley
cd $BASE/code
Rscript barley_corrected.R "$1" "$2" $BASE/results $BARLEY_DATA $BLUPF90 ${3:-} ${4:-}

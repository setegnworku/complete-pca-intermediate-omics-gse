#!/bin/bash
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
# -----------------------------------------------------------
# Submits the NN-MM runs of data sets 1-10 x five representations, complete omics records, 5,000 iterations.
# Data sets 11-20, and a rerun of data set 2 with complete PCA, were submitted later with submit_lanes.sh.
# featureset: full = 1,200 original features; 100 = complete PCA; 95 / 75 / 50 = truncated PCA.
# Finished runs (result file present) are skipped. Run pca_reduce.jl first.
cd $WORK/jwas_experiment/scripts
for r in 1 2 3 4 5 6 7 8 9 10; do
  for fs in full 100 95 75 50; do
    f=$WORK/jwas_experiment/results/nngblup_rep${r}_feat${fs}_pct0.00.txt
    [ -f "$f" ] && continue
    sbatch --cpus-per-task=4 --mem=180G run_nngblup_features.slurm $r $fs 5000 0.00
  done
done

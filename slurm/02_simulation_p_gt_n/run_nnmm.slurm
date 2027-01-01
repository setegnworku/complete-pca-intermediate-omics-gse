#!/bin/bash
#SBATCH --cpus-per-task=4
#SBATCH --time=3-00:00:00
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
JULIA=${JULIA:-$HOME/julia-1.6.7/bin/julia}       # Julia 1.6.7
# -----------------------------------------------------------
# Table 2: JWAS NN-MM on one input (original features or complete PCA) of one population, under GNU time
# (wall-clock time and peak memory = maximum resident set size, written to $OUT/run.time).
# A final step that is not used in the paper was removed; the accuracy is in the result file written by nngblup_c3.jl.
# Notes on the version that ran:
#   (1) every folder has a p level (data|results/p<P>/seed<S>);
#   (2) p and a ROLE are arguments. ROLE is part of the output folder and of the label:
#         timed = replicate 1, run alone on the node (sbatch --exclusive); its wall time and peak RSS are reported;
#         acc   = replicates 2-3, may share a node; used for accuracy only, their times are never reported;
#         test  = short test runs (200 iterations) used only to estimate time and memory before the full runs;
#   (3) 4 CPUs by default (C4 used 2): JULIA_NUM_THREADS = OPENBLAS_NUM_THREADS = SLURM_CPUS_PER_TASK, and
#       nngblup_c3.jl sets BLAS.set_num_threads from SLURM_CPUS_PER_TASK, as before;
#   (4) the node's CPU model and the CPUs Slurm gave the job are recorded;
#   (5) added 2026-12-22, when the timed lane moved from <node1> to <node2> without --exclusive: every 5 min the
#       node's load average and its running jobs (count*user:CPUs) are appended to $OUT/node_load.txt, so each timed run
#       can be shown to have been alone on the node, or not.
# nngblup_c3.jl: JWAS 1.0.0 BayesNN, NN-GBLUP with H, identity activation
# ("linear"), variance components fixed at the simulated values (vc.csv), single precision (JWAS default), seed 123,
# burn-in 0, every iteration saved, posterior mean, a_r subtracted from y; the progress monitor (one line every 60 s with
# the number of lines in the first node's sample file); removal of the per-node sample files afterwards.
#   <rep> = full   : the p original features (p nodes)
#   <rep> = pca100 : the complete PCs (500 columns: 499 nonzero PCs plus one zero-variance column)
# Usage: sbatch -J <name> -p <partition> -w <node> --mem=<mem> [--exclusive] run_nnmm.slurm <p> <seed> <full|pca100> <chain> <timed|acc|test>
BASE=${BASE:-$HOME/complete-pca-work/p_gt_n}                                   # CLUSTER-SPECIFIC: work directory
CODE=${CODE:-$HOME/complete-pca-intermediate-omics-gse/02_simulation_p_gt_n}       # CLUSTER-SPECIFIC: this repository
JL=${JL:-$JULIA}                                          # CLUSTER-SPECIFIC: Julia 1.6.7
P=$1; SEED=$2; REP=$3; CHAIN=$4; ROLE=$5
case $ROLE in timed|acc|test) ;; *) echo "ROLE must be timed, acc or test"; exit 2;; esac
DAT=$BASE/data/p$P/seed$SEED; RES=$BASE/results/p$P/seed$SEED
LABEL=sp_p${P}_s${SEED}_${REP}_it${CHAIN}_${ROLE}
ND=nnmm_${REP}_it${CHAIN}_${ROLE}; OUT=$RES/$ND
[ -f $DAT/$REP/omics.txt ] || { echo "no data: $DAT/$REP"; exit 3; }
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
mkdir -p $OUT
cd $CODE
echo "node=$SLURMD_NODENAME job=$SLURM_JOBID p=$P seed=$SEED rep=$REP chain=$CHAIN role=$ROLE cpus=$SLURM_CPUS_PER_TASK node_cpus_allocated=${SLURM_JOB_CPUS_PER_NODE:-NA} start=$(date)"
lscpu | grep "Model name"
echo "start $(date +%s)" > $OUT/progress.txt
( while sleep 60; do f=$OUT/mcmc_$LABEL/MCMC_samples_EBV_gene1.txt
    [ -f $f ] && echo "$(date +%s) $(wc -l < $f)" >> $OUT/progress.txt; done ) &
MON=$!
( while :; do echo "$(date +%s) load=$(cut -d' ' -f1-3 /proc/loadavg | tr ' ' ',') jobs=$(squeue -w $SLURMD_NODENAME -h -t RUNNING -o '%u:%C' 2>/dev/null | sort | uniq -c | awk '{printf "%s*%s ",$1,$2}')" >> $OUT/node_load.txt
    sleep 300; done ) &
LOADMON=$!
/usr/bin/time -v -o $OUT/run.time $JL --project=$CODE/../environment \
    nngblup_c3.jl $DAT/$REP $DAT/vc.csv $LABEL $CHAIN $OUT > $OUT/run.log 2>&1
echo "jwas exit=$? $(grep -h 'Elapsed (wall\|Maximum resident' $OUT/run.time | tr '\n' ' ')"
kill $MON $LOADMON 2>/dev/null
echo "end_jwas $(date +%s)" >> $OUT/progress.txt
du -sh $OUT/mcmc_$LABEL 2>/dev/null | sed "s/^/mcmc folder before clean-up: /"
find $OUT -path "*mcmc_${LABEL}*" -type f -name "*gene*" -delete   # per-node sample files only
rm -f $OUT/GRM_$LABEL.csv
echo "end=$(date)"

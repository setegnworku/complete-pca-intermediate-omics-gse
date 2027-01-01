#!/bin/bash
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
# -----------------------------------------------------------
# The cluster did not schedule memory (SelectTypeParameters=CR_CORE, AllocMem=0), so the number of NN-MM runs
# per node is controlled with "lanes": each lane is one job name, pinned to one node, with --dependency=singleton, so
# the jobs of a lane run one after another. Peak memory per run (data set 1 benchmark): full 171, complete (100) 140,
# 95% 80, 75% 49, 50% 19 GiB. Lanes are chosen so that the peaks on a node stay below its memory.
# Usage, on the cluster: bash submit_lanes.sh <lane> <partition> <node> <rep>:<featureset> [<rep>:<featureset> ...]
# e.g. bash submit_lanes.sh zA highmem <node> 11:full 11:100 14:full
cd $WORK/jwas_experiment/scripts
declare -A MEM=( [full]=190G [100]=160G [95]=100G [75]=64G [50]=32G )
lane=$1; part=$2; node=$3; shift 3
for job in "$@"; do
  r=${job%%:*}; fs=${job##*:}
  f=$WORK/jwas_experiment/results/nngblup_rep${r}_feat${fs}_pct0.00.txt
  [ -f "$f" ] && { echo "skip $job (done)"; continue; }
  sbatch -J $lane -p $part -w $node --mem=${MEM[$fs]} --dependency=singleton --comment="rep${r}_feat${fs}" \
         run_zhao20.slurm $r $fs 5000
done

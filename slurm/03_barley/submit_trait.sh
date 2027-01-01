#!/bin/bash
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
# -----------------------------------------------------------
# Submit one trait: prep (GBLUP, corrected phenotypes), then MGBLUP scenarios after prep succeeds.
# Usage: bash submit_trait.sh <trait> [scenario:masking ...]   default: full:g pc_complete:g pc99:g full:gm
# Table 3 uses full:g and pc_complete:g only.
cd $WORK/barley/code; mkdir -p logs
T=$1; shift
SC=${@:-full:g pc_complete:g pc99:g full:gm}
P=$(sbatch --parsable -J ${T}_prep run_step.slurm prep $T)
echo "prep $T -> $P"
for s in $SC; do
  J=$(sbatch --parsable --dependency=afterok:$P -J ${T}_${s/:/_} run_step.slurm scenario $T ${s%%:*} ${s##*:})
  echo "scenario $s -> $J"
done

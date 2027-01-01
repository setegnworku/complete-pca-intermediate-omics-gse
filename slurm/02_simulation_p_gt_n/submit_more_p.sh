#!/bin/bash
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
NODE_T=${NODE_T:-node1}; PART_T=${PART_T:-batch}           # node and partition of the timed runs (the node of the p <= 1,500 timed runs)
NODE_A=${NODE_A:-node2}; PART_A=${PART_A:-highmem}         # node and partition of the accuracy runs (replicates 2-3)
WAIT_FOR=${WAIT_FOR:-}                            # colon-separated job ids that must end before the timed chain starts
                                                  # (own jobs on NODE_T), so that each timed run is alone on the node
# -----------------------------------------------------------
# Table 2, p = 2,000: the original-feature runs. submit_full.sh had submitted them, but they were cancelled when p was reduced
# to 500-1,500; this script submitted them again when p = 2,000 was added back. Populations (seeds 1-3), data and
# the complete-PCA accuracy runs of replicates 2-3 (submit_full.sh, lane 3) already existed. Same run_nnmm.slurm, arguments
# and --mem as submit_full.sh:
#   timed (seed 1): NODE_T, one afterany chain (original features, then complete PCA), started after WAIT_FOR; --cpus-per-task=4,
#         without --exclusive (the per-user CPU limit was below the node size): node_load.txt shows whether other jobs ran
#         beside it (none did).
#   acc   (seeds 2, 3, original features): NODE_A, two lanes; times of accuracy runs are never reported.
# A partial folder of an earlier cancelled run is moved aside (not deleted) so that the new run starts in an empty folder.
# Job ids: ../logs/jobs_more_p.csv. Lines for a p value that is not in the paper were removed.
# Usage (on the cluster): cd $WORK/p_gt_n/code && DRY=1 bash submit_more_p.sh   (checks, prints the sbatch lines)
#                         cd $WORK/p_gt_n/code && bash submit_more_p.sh         (submits)
set -uo pipefail
cd $WORK/p_gt_n/code || exit 1
DRY=${DRY:-0}
BASE=$WORK/p_gt_n
LOG=../logs/jobs_more_p.csv
fail() { echo "STOP: $*; nothing submitted"; exit 1; }

# 1. checks (nothing is changed before all pass)
bash -n run_nnmm.slurm || fail "run_nnmm.slurm syntax"
for s in 1 2 3; do
  for rep in full pca100; do [ -f $BASE/data/p2000/seed$s/$rep/omics.txt ] || fail "no data p2000 seed$s $rep"; done
  [ -f $BASE/data/p2000/seed$s/vc.csv ] || fail "no vc.csv p2000 seed$s"
done
[ -e $LOG ] && fail "$LOG exists (already submitted?)"

# name seed rep role node partition mem
PLAN="spT_2000_full 1 full timed $NODE_T $PART_T 220G
spT_2000_pca100 1 pca100 timed $NODE_T $PART_T 20G
spA_2000_full_s2 2 full acc $NODE_A $PART_A 220G
spA_2000_full_s3 3 full acc $NODE_A $PART_A 220G"
MOVES=""
while read name s rep role node part mem; do
  f=$BASE/results/p2000/seed$s/nnmm_${rep}_it5000_${role}
  if [ -e $f ]; then
    grep -qs "^end_jwas" $f/progress.txt && fail "a finished run exists in $f (end_jwas in progress.txt)"
    [ -e $f.cancelled ] && fail "$f.cancelled exists"
    MOVES="$MOVES $f"
  fi
done <<< "$PLAN"
echo "checks passed (partial folders to move aside:${MOVES:- none})"

# 2. move partial folders aside, then submit
for f in $MOVES; do
  if [ $DRY = 1 ]; then echo "DRY: mv $f $f.cancelled"; else mv $f $f.cancelled || fail "mv failed"; fi
done
[ $DRY = 1 ] || echo "jobid,name,p,seed,rep,role,node,mem,dependency" > $LOG
sub() { # name seed rep role node partition mem dependency
  local name=$1 seed=$2 rep=$3 role=$4 node=$5 part=$6 mem=$7 dep=$8
  local d=""; [ -n "$dep" ] && d="--dependency=$dep"
  local id
  if [ $DRY = 1 ]; then
    echo "DRY: sbatch --parsable -J $name -p $part -w $node --mem=$mem --cpus-per-task=4 $d run_nnmm.slurm 2000 $seed $rep 5000 $role" >&2
    id=DRY_$name
  else
    id=$(sbatch --parsable -J $name -p $part -w $node --mem=$mem --cpus-per-task=4 $d run_nnmm.slurm 2000 $seed $rep 5000 $role < /dev/null)
    [ -n "$id" ] || { echo "SUBMIT FAILED at $name; jobs before it are in $LOG" >&2; exit 1; }
    echo "$id,$name,2000,$seed,$rep,$role,$node,$mem,$dep" >> $LOG
  fi
  echo $id
}
prevT=""
while read name s rep role node part mem; do
  if [ $role = timed ]; then
    dep=${prevT:+afterany:$prevT}; [ -z "$dep" ] && [ -n "$WAIT_FOR" ] && dep="afterany:$WAIT_FOR"
    prevT=$(sub $name $s $rep $role $node $part $mem "$dep") || exit 1
  else
    sub $name $s $rep $role $node $part $mem "" > /dev/null || exit 1
  fi
done <<< "$PLAN"
[ $DRY = 1 ] && { echo "DRY: 4 jobs would be submitted"; exit 0; }
echo "submitted $(($(wc -l < $LOG) - 1)) jobs"
